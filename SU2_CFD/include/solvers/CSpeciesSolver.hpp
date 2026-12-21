/*!
 * \file CSpeciesSolver.hpp
 * \brief Headers of the CSpeciesSolver class
 * \author T. Kattmann.
 * \version 8.6.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */

#pragma once

#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../variables/CSpeciesVariable.hpp"
#include "CScalarSolver.hpp"
#include "../../../Common/include/linear_algebra/CPreconditioner.hpp"
#include "../../../Common/include/linear_algebra/CMatrixVectorProduct.hpp"

#include <memory>

/*!
 * \brief Main class for defining the species transport solver.
 * \author T. Kattmann.
 * \ingroup Scalar_Transport
 */
class CSpeciesSolver : public CScalarSolver<CSpeciesVariable> {
 protected:
  std::vector<std::unique_ptr<CSysMatrix<su2mixedfloat>>> SpeciesJacobians; /*!< \brief Species components of Jacobian. */
  std::unique_ptr<CPreconditioner<su2mixedfloat>> DecoupledPreconditioner; /*!< \brief Per-species preconditioner. */
  std::unique_ptr<CDiagonalCouplingProduct<su2mixedfloat>> CouplingProduct; /*!< \brief Product with scalar couplings. */
  CSysVector<su2double> ScalarLinSysRes; /*!< \brief One species component of LinSysRes. */
  CSysVector<su2double> ScalarLinSysSol; /*!< \brief Solution of the system of one species. */
  CSysSolve<su2mixedfloat> ScalarSystem; /*!< \brief Linear solver of the system of one species. */
  bool decoupledActive = false;          /*!< \brief Whether the current linear system is solved per species. */
  bool scalarCouplings = false;          /*!< \brief Whether the blocks between points are diagonal. */
  bool decoupledReported = false;        /*!< \brief Whether the preconditioned coupled solve was reported. */
  unsigned short Inlet_Position;             /*!< \brief Column index for scalar variables in inlet files. */
  vector<su2activematrix> Inlet_SpeciesVars; /*!< \brief Species variables at inlet profiles. */
  vector<su2activematrix> Wall_SpeciesVars; /*!< \brief Species variables at  profiles. */
  vector<su2matrix<su2double>> CustomBoundaryScalar;

  /*!
   * \brief Resolve the compile-time parameters of CScalarFlux_Species and run one of this solver's
   *        boundaries through the shared boundary flux pass.
   * \param[in] opt - Flags of the boundary, from one of ScalarFluxOptions' named constructors.
   */
  void BoundaryFlux(CGeometry* geometry, CSolver** solver_container, CConfig* config, const ScalarFluxOptions& opt,
                    unsigned short val_marker);

 public:
  /*!
   * \brief Constructor of the class.
   */
  CSpeciesSolver();

  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  CSpeciesSolver(CGeometry* geometry, CConfig* config, const CSolver* flow_solver, unsigned short iMesh);

  /*!
   * \brief For Cantera species, solve one species at a time if all blocks of Jacobian are diagonal, otherwise
   *        solve the coupled system with one scalar preconditioner per species.
   * \param[out] residual - Largest residual of the linear solves.
   * \return Largest number of linear iterations.
   */
  unsigned long SolveLinearSystem(CGeometry* geometry, const CConfig* config, su2double& residual) override;

  /*!
   * \brief Evaluate the Cantera chemistry of a point and store its source terms and heat release.
   * \return The species block of the chemical source Jacobian, or nullptr if it is not computed.
   */
  const su2double* ComputeChemistry(CFluidModel* fluid_model, const CVariable* flowNodes, unsigned long iPoint);

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_iter - Current external iteration number.
   * \param[in] val_update_geo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int val_iter, bool val_update_geo) final;

  void Initialize(CGeometry* geometry, CConfig* config, unsigned short iMesh, unsigned short nVar);

  /*!
   * \brief Restart residual and compute gradients.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] Output - boolean to determine whether to print output.
   */
  void Preprocessing(CGeometry* geometry, CSolver** solver_container, CConfig* config, unsigned short iMesh,
                     unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) override;

  /*!
   * \brief Compute the spatial integration using the CScalarFlux_Species edge kernel, which
   *        computes and writes both the convective and the diffusive term of every edge.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Unused, kept only for the boundary conditions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void Upwind_Residual(CGeometry* geometry, CSolver** solver_container, CNumerics** numerics_container,
                       CConfig* config, unsigned short iMesh) override;

  /*!
   * \brief Impose the inlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Inlet(CGeometry* geometry, CSolver** solver_container, CNumerics* conv_numerics, CNumerics* visc_numerics,
                CConfig* config, unsigned short val_marker) override;

  /*!
   * \brief Store of a set of provided inlet profile values at a vertex.
   * \param[in] val_inlet - vector containing the inlet values for the current vertex.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   */
  void SetInletAtVertex(const su2double* val_inlet, unsigned short iMarker, unsigned long iVertex) override;

  /*!
   * \brief Get the set of values imposed at an inlet.
   * \param[in] iMarker - Index of the surface marker.
   * \param[in] iVertex - Vertex of the marker <i>iMarker</i> where the inlet is being set.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in,out] val_inlet - vector returning the inlet values for the current vertex.
   * \return Value of the face area at the vertex.
   */
  su2double GetInletAtVertex(unsigned short iMarker, unsigned long iVertex,
                             const CGeometry* geometry, su2double* val_inlet) const override;

  /*!
   * \brief Set a uniform inlet profile
   *
   * The values at the inlet are set to match the values specified for
   * inlets in the configuration file.
   *
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMarker - Surface marker where the coefficient is computed.
   */
  void SetUniformInlet(const CConfig* config, unsigned short iMarker) final;

  /*!
   * \brief Impose the outlet boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Outlet(CGeometry* geometry, CSolver** solver_container, CNumerics* conv_numerics, CNumerics* visc_numerics,
                 CConfig* config, unsigned short val_marker) final;

  /*!
   * \brief Impose the far-field boundary condition, via the CScalarFlux_Species edge kernel.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] visc_numerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Far_Field(CGeometry* geometry, CSolver** solver_container, CNumerics* conv_numerics,
                    CNumerics* visc_numerics, CConfig* config, unsigned short val_marker) final;

  /*!
   * \brief Impose the isothermal wall Dirichlet boundary condition (value).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Isothermal_Wall(CGeometry* geometry, CSolver** solver_container,
                          CNumerics* conv_numerics, CNumerics* visc_numerics,
                          CConfig* config, unsigned short val_marker) override;

  /*!
   * \brief Impose the heat flux Neumann wall boundary condition (flux).
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_HeatFlux_Wall(CGeometry* geometry, CSolver** solver_container,
                        CNumerics* conv_numerics, CNumerics* visc_numerics,
                        CConfig* config, unsigned short val_marker) override;

  /*!
   * \brief Generic wall boundary condition implementation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Wall_Generic(CGeometry* geometry, CSolver** solver_container,
                       CConfig* config, unsigned short val_marker);

  /*--- Note that BC_Sym_Plane, BC_HeatFlux_Wall, BC_Isothermal_Wall are all treated as zero-flux BC for the
   * mass-factions, which can be fulfilled by no additional residual contribution on these nodes.
   * If a specified mass-fractions flux (like BC_HeatFlux_Wall) or a constant mass-fraction on the boundary
   * (like BC_Isothermal_Wall) are implemented the respective CHeatSolver implementations can act as a  starting
   * point ---*/

  /*!
   * \brief Source term computation for axisymmetric flow.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Container for description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void Source_Residual(CGeometry* geometry, CSolver** solver_container, CNumerics** numerics_container, CConfig* config,
                       unsigned short iMesh) override;

  /*!
   * \brief Set the initial condition for the Species transport problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] TimeIter - Time iteration.
   */
  void SetInitialCondition(CGeometry **geometry,
                           CSolver ***solver_container,
                           CConfig *config,
                           unsigned long TimeIter) override;

  /*!
   * \brief Impose the fluid interface (sliding mesh) boundary condition, via the
   *        CScalarFlux_Species edge kernel. The convective term is a per-donor weighted average,
   *        computed in the same pass that fills the ghost row of each donor; the diffusive term is
   *        computed once per vertex, after the donor loop, from the interior point's own
   *        diffusivity mirrored into the ghost row, so both sides of the edge diffuse with it.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] visc_numerics - Unused, kept only for the boundary condition dispatch.
   * \param[in] config - Definition of the particular problem.
   */
  void BC_Fluid_Interface(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                          CNumerics *visc_numerics, CConfig *config) final;

  /*!
   * \brief Set custom boundary scalar values from Python.
   * \param[in] val_marker - Boundary marker index
   * \param[in] val_vertex - Boundary vertex index
   * \param[in] val_customBoundaryScalar - Vector of scalar values
   */
  inline void SetCustomBoundaryScalar(unsigned short val_marker, unsigned long val_vertex,
                                      vector<passivedouble> val_customBoundaryScalar) final {
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      CustomBoundaryScalar[val_marker](val_vertex, iVar) = val_customBoundaryScalar[iVar];
    }
  }

};
