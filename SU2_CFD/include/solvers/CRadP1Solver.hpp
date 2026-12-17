/*!
 * \file CRadP1Solver.hpp
 * \brief Declaration and inlines of the class to compute a P1 radiation problem.
 * \author Ruben Sanchez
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

#include "CRadSolver.hpp"

class CRadP1Solver final: public CRadSolver {
private:

protected:

  su2double Temperature_Inf;      /*!< \brief Temperature at the infinity. */
  vector<su2double> Marker_HF_Rad; /*!< \brief Integrated radiative heat flux for each marker of the config file. */
  vector<su2double> Marker_Theta;  /*!< \brief Factor eps/(2*(2-eps)) of the Marshak condition for each marker. */
  vector<su2double> Marker_Twall;  /*!< \brief Isothermal temperature from the config file for each marker. */
  su2double Total_HF_Rad = 0.0;    /*!< \brief Integrated radiative heat flux over all markers. */

  /*!
   * \brief Integrate the radiative heat flux over every marker with a Marshak or far-field condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void Compute_Boundary_HeatFlux(const CGeometry *geometry, CSolver **solver_container, const CConfig *config);

  /*!
   * \brief Impose the Marshak boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Marshak(CGeometry *geometry, CSolver **solver_container, CConfig *config, unsigned short val_marker);

public:
  /*!
   * \brief Constructor of the class.
   */
  CRadP1Solver(void);

  /*!
   * \overload
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] FluidModel
   */
  CRadP1Solver(CGeometry *geometry, CConfig *config);

  /*!
   * \brief Destructor of the class.
   */
  ~CRadP1Solver(void) override;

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
  void Preprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                     unsigned short iMesh, unsigned short iRKStep, unsigned short RunTime_EqSystem,
                     bool Output) override;

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void Postprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                      unsigned short iMesh) override;


  /*!
   * \brief Update the solution using an implicit solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   */
  void ImplicitEuler_Iteration(CGeometry *geometry, CSolver **solver_container,
                               CConfig *config) override;

  /*!
   * \brief Compute the viscous residuals for the turbulent equation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKStep - Current step of the Runge-Kutta iteration.
   */
  void Viscous_Residual(CGeometry *geometry, CSolver **solver_container, CNumerics **numerics_container,
                        CConfig *config, unsigned short iMesh, unsigned short iRKStep) override ;

  /*!
   * \brief Source term computation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   */
  void Source_Residual(CGeometry *geometry, CSolver **solver_container,  CNumerics **numerics_container,
                       CConfig *config, unsigned short iMesh) override ;

  /*!
   * \brief Impose the Marshak BC on Heatflux wall boundaries.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_HeatFlux_Wall(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                        CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) override {
      BC_Marshak(geometry, solver_container, config, val_marker);
  }

  /*!
   * \brief Impose an isothermal wall boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Isothermal_Wall(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                          CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) override;

  /*!
   * \brief Impose the Far Field boundary condition.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  void BC_Far_Field(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                    CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) override;

  /*!
   * \brief Impose the Marshak BC on inlet boundaries.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  inline void BC_Inlet(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                       CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) override {
    BC_Marshak(geometry, solver_container, config, val_marker);
  }


  /*!
   * \brief Impose the Marshak BC on outlet boundaries.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] conv_numerics - Description of the numerical method.
   * \param[in] visc_numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  inline void BC_Outlet(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                        CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) override {
    BC_Marshak(geometry, solver_container, config, val_marker);
  }

  /*!
   * \brief Impose via the Marshak BC on Euler walls.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  inline void BC_Euler_Wall(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                            CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) override {
    BC_Marshak(geometry, solver_container, config, val_marker);
  }

  /*!
  * \brief Impose the Marshak BC on sliding interfaces.
  * \param[in] geometry - Geometrical definition of the problem.
  * \param[in] solver_container - Container vector with all the solutions.
  * \param[in] conv_numerics - Description of the numerical method.
  * \param[in] visc_numerics - Description of the numerical method.
  * \param[in] config - Definition of the particular problem.
  */
  inline void BC_Fluid_Interface(CGeometry *geometry, CSolver **solver_container,
                                 CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config) override {
    for (unsigned short iMarker = 0; iMarker < config->GetnMarker_All(); iMarker++) {
      if (config->GetMarker_All_KindBC(iMarker) == FLUID_INTERFACE) {
        BC_Marshak(geometry, solver_container, config, iMarker);
      }
    }
  }

  /*!
   * \brief Impose the Marshak BC on conjugate heat interfaces.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_marker - Surface marker where the boundary condition is applied.
   */
  inline void BC_ConjugateHeat_Interface(CGeometry *geometry, CSolver **solver_container,
                                         CNumerics *numerics, CConfig *config,
                                         unsigned short val_marker) override {
    BC_Marshak(geometry, solver_container, config, val_marker);
  }

  /*!
   * \brief Compute the time step for solving the Radiation P1 equation.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] Iteration - Index of the current iteration.
   */
  void SetTime_Step(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                    unsigned short iMesh, unsigned long Iteration) override;

  /*!
   * \brief Set the freestream temperature.
   * \param[in] Value of freestream temperature.
   */
  inline void SetTemperature_Inf(const su2double t_inf) override {Temperature_Inf = t_inf;}


  /*!
   * \brief Get the temperature value at infinity.
   * \return Value of the temperature at infinity.
   */
  inline su2double GetTemperature_Inf(void) const { return Temperature_Inf; }

  /*!
   * \brief Get the boundary temperature that the radiation boundary conditions use at a vertex: the config or
   *        python temperature on isothermal walls, the free-stream temperature on far-field markers, and the flow
   *        temperature at the node otherwise.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] flow_nodes - Variables of the flow solver.
   * \param[in] iMarker - Marker index.
   * \param[in] iVertex - Vertex index.
   */
  inline su2double GetBoundaryTemperature_Rad(const CGeometry *geometry, const CConfig *config,
                                              const CVariable *flow_nodes, unsigned short iMarker,
                                              unsigned long iVertex) const override {
    switch (config->GetMarker_All_KindBC(iMarker)) {
      case ISOTHERMAL:
        if (config->GetMarker_All_PyCustom(iMarker))
          return geometry->GetCustomBoundaryTemperature(iMarker, iVertex) / config->GetTemperature_Ref();
        return Marker_Twall[iMarker];
      case FAR_FIELD:
        return Temperature_Inf;
      default:
        return flow_nodes->GetTemperature(geometry->vertex[iMarker][iVertex]->GetNode());
    }
  }

  /*!
   * \brief Get the factor Theta = eps/(2*(2-eps)) of the Marshak condition on a marker.
   * \param[in] iMarker - Marker index.
   */
  inline su2double GetBoundaryTheta_Rad(unsigned short iMarker) const override { return Marker_Theta[iMarker]; }

  /*!
   * \brief Get the radiative heat flux of the Marshak condition at a boundary vertex, Theta*(G - 4*sigma*T_b^4).
   * \note Positive when the boundary absorbs heat.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] flow_nodes - Variables of the flow solver.
   * \param[in] iMarker - Marker index.
   * \param[in] iVertex - Vertex index.
   */
  inline su2double GetBoundaryHeatFlux_Rad(const CGeometry *geometry, const CConfig *config,
                                           const CVariable *flow_nodes, unsigned short iMarker,
                                           unsigned long iVertex) const override {
    const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
    const su2double Tb = GetBoundaryTemperature_Rad(geometry, config, flow_nodes, iMarker, iVertex);
    return Marker_Theta[iMarker] * (nodes->GetSolution(iPoint, 0) - 4.0 * STEFAN_BOLTZMANN * pow(Tb, 4.0));
  }

  /*!
   * \brief Check if the P1 model applies a radiative boundary condition on a kind of marker.
   * \param[in] kind_bc - Kind of boundary condition.
   */
  static bool RadiativeBoundary(unsigned short kind_bc) {
    switch (kind_bc) {
      case ISOTHERMAL: case HEAT_FLUX: case CHT_WALL_INTERFACE: case FAR_FIELD:
      case INLET_FLOW: case OUTLET_FLOW: case EULER_WALL: case FLUID_INTERFACE:
        return true;
      default:
        return false;
    }
  }

  /*!
   * \brief Get the integrated radiative heat flux into a marker, positive when the marker absorbs heat.
   * \param[in] iMarker_CfgFile - Index of the marker in the config file.
   */
  inline su2double GetMarker_HeatFlux_Rad(unsigned short iMarker_CfgFile) const override {
    return Marker_HF_Rad[iMarker_CfgFile];
  }

  /*!
   * \brief Get the integrated radiative heat flux over all markers, positive when they absorb heat.
   */
  inline su2double GetTotal_HeatFlux_Rad() const override { return Total_HF_Rad; }

};
