/*!
 * \file CTurbSolver.hpp
 * \brief Headers of the CTurbSolver class
 * \author A. Bueno.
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

#include "CScalarSolver.hpp"
#include "../variables/CTurbVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

/*!
 * \class CTurbSolver
 * \brief Main class for defining the turbulence model solver.
 * \ingroup Turbulence_Model
 * \author A. Bueno.
 */
class CTurbSolver : public CScalarSolver<CTurbVariable> {
protected:

  vector<string> restartFieldNames;  /*!< \brief Restart fields in solution order for the active turbulence model. */
  vector<string> otherModelFieldNames; /*!< \brief Fields of the other model (SA <-> SST) that can be converted. */
  vector<int> conversionColumns; /*!< \brief Columns of these fields in Restart_Data, empty without a conversion. */
  vector<su2activematrix> Inlet_TurbVars;  /*!< \brief Turbulence variables at inlet profiles */

  /*!
   * \brief Work space of ShearLayerAdaptedLengthScale. Declare one per thread outside the loop over points, so that
   *        its capacity is reused and no memory is allocated per point.
   */
  struct ShearLayerWorkspace {
    vector<array<su2double, MAXNDIM>> projected;                /*!< \brief Projected control volume vertices. */
    vector<array<unsigned long, N_POINTS_QUADRILATERAL>> faces; /*!< \brief Sorted nodes of the visited faces. */
  };

  /*!
   * \brief Shear-layer-adapted subgrid length-scale of the EDDES models, Delta_SLA = Delta_omega * F_KH(<VTM>).
   * \note Shur et al., An Enhanced Version of DES with Rapid Transition from RANS to LES in Separated Flows,
   *       Flow Turbulence Combust 95, 2015, Eqs. (1)-(6). Delta_omega is computed on the vertices of the median-dual
   *       control volume of the point, so it applies to any type of grid.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] iPoint - Point index.
   * \param[in] vorticity - Vorticity vector at the point.
   * \param[in] shielded - True in the RANS region (f_d < 0.99), where F_KH is set to 1 (Eq. 6).
   * \param[in,out] workspace - Reusable work space of the calling thread.
   * \return Delta_SLA, or the maximum edge length where the vorticity vanishes.
   */
  su2double ShearLayerAdaptedLengthScale(const CGeometry* geometry, unsigned long iPoint, const su2double* vorticity,
                                         bool shielded, ShearLayerWorkspace& workspace) const;

  /*!
   * \brief Validate the state kept on nodes when a restart file lacks a turbulence field.
   * \param[in] restart_filename - Name of the restart file being loaded.
   */
  virtual void ValidateMissingRestartFields(const string&) const {}

  /*!
   * \brief Set conversionColumns for RESTART_TURB_CONVERSION= YES and print which conversion runs, or why none runs.
   *        Empty if the option is off, if the file has a field of the model of this run (all SA_OPTIONS share Nu_Tilde,
   *        all SST_OPTIONS share the other two), if it lacks a field of the other model, or in adjoint runs.
   * \param[in] config - Definition of the particular problem.
   */
  void SetConversionColumns(const CConfig* config);

  /*!
   * \brief Set the turbulence variables from a restart of the other model (SA <-> SST) with the same eddy viscosity,
   *        from the primitives, strain rate and vorticity of the restarted flow and the wall distance. The compressible
   *        total energy gets the k of this run instead of the k of the file, so p and T stay those of the file.
   *        Called by all threads.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ConvertOtherModelRestart(CGeometry* geometry, CSolver** solver, CConfig* config);

  /*!
   * \brief Set the turbulence variables of one point from the values of the other model.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] flowNodes - Flow variables, with the primitives, strain rate and vorticity of the restarted flow.
   * \param[in] iPoint - Point index.
   * \param[in] fileValues - Values of otherModelFieldNames in the restart file.
   */
  virtual void ConvertOtherModelPoint(const CGeometry*, const CVariable*, unsigned long, const su2double*) {}

public:
  /*!
   * \brief Destructor of the class.
   */
  ~CTurbSolver() override;

  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] flow_solver - Flow solver the boundary ghost states mirror.
   */
  CTurbSolver(CGeometry* geometry, CConfig *config, const CSolver* flow_solver, bool conservative);

  /*!
   * \brief The turbulence (and transition) variables span orders of magnitude and have units, so their limiters
   *        use an epsilon relative to the free-stream values.
   */
  inline const su2double* GetLimiterReference() const override { return Solution_Inf; }


  /*!
   * \brief Impose via the residual the Euler wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_TurboRiemann(CGeometry *geometry,
                       CSolver **solver_container,
                       CNumerics *conv_numerics,
                       CNumerics *visc_numerics,
                       CConfig *config,
                       unsigned short val_marker) final;

  /*!
   * \brief Impose via the residual the Euler wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Giles(CGeometry *geometry,
                CSolver **solver_container,
                CNumerics *conv_numerics,
                CNumerics *visc_numerics,
                CConfig *config,
                unsigned short val_marker) final;

  /*!
   * \brief Load a solution from a restart file.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver - Container vector with all of the solvers.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_iter - Current external iteration number.
   * \param[in] val_update_geo - Flag for updating coords and grid velocity.
   */
  void LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int val_iter, bool val_update_geo) override;

  /*!
   * \brief Impose fixed values to turbulence quantities.
   * \details Turbulence quantities are set to far-field values in an upstream half-plane
   * in order to keep them from decaying.
   */
  void Impose_Fixed_Values(const CGeometry *geometry, const CConfig *config) final;

  /*!
   * \brief Set custom turbulence variables at the vertex of an inlet.
   * \param[in] iMarker - Marker identifier.
   * \param[in] iVertex - Vertex identifier.
   * \param[in] iDim - Index of the turbulence variable (i.e. k is 0 in SST)
   * \param[in] val_turb_var - Value of the turbulence variable to be used.
   */
  inline void SetInlet_TurbVar(unsigned short val_marker,
                               unsigned long val_vertex,
                               unsigned short val_dim,
                               su2double val_turb_var) final {
    /*--- Since this call can be accessed indirectly using python, do some error
     * checking to prevent segmentation faults ---*/
    if (val_marker >= nMarker)
      SU2_MPI::Error("Out-of-bounds marker index used on inlet.", CURRENT_FUNCTION);
    else if (val_vertex >= nVertex[val_marker])
      SU2_MPI::Error("Out-of-bounds vertex index used on inlet.", CURRENT_FUNCTION);
    else if (val_dim >= nVar)
      SU2_MPI::Error("Out-of-bounds index used for inlet turbulence variable.", CURRENT_FUNCTION);
    else
      Inlet_TurbVars[val_marker][val_vertex][val_dim] = val_turb_var;
  }

  /*!
   * \brief Register additional In- or Outputs for RANS.
   * \param[in] input - Boolean whether In- or Output should be registered.
   * \param[in] config - The particular config.
   * \returns The number of extra variables.
   */
  unsigned long RegisterSolutionExtra(bool input, const CConfig* config) final;

  /*!
   * \brief Compute a suitable under-relaxation parameter to limit the change in the solution variables over
   * a nonlinear iteration for stability.
   * \param[in] allowableRatio - Maximum percentage update in variable per iteration.
   */
  void ComputeUnderRelaxationFactorHelper(CSolver** solver_container, su2double allowableRatio);
};
