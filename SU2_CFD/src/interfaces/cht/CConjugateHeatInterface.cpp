/*!
 * \file CConjugateHeatInterface.cpp
 * \brief Declaration and inlines of the class to transfer temperature and heatflux
 *        density for conjugate heat interfaces between structure and fluid zones.
 * \author O. Burghardt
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

#include "../../../include/interfaces/cht/CConjugateHeatInterface.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../include/solvers/CRadP1Solver.hpp"

CConjugateHeatInterface::CConjugateHeatInterface(unsigned short val_nVar, unsigned short val_nConst) :
  CInterface(val_nVar, val_nConst) {
}

void CConjugateHeatInterface::GetDonor_Variable(CSolver *donor_solution, CGeometry *donor_geometry,
                                                const CConfig *donor_config, unsigned long Marker_Donor,
                                                unsigned long Vertex_Donor, unsigned long Point_Donor) {

  /*--- Compute distance of donor point to PointNormal for T-gradient/heatflux computation ---*/
  const auto nDim = donor_geometry->GetnDim();
  const auto Coord = donor_geometry->nodes->GetCoord(Point_Donor);
  const auto PointNormal = donor_geometry->vertex[Marker_Donor][Vertex_Donor]->GetNormal_Neighbor();
  const auto Coord_Normal = donor_geometry->nodes->GetCoord(PointNormal);

  su2double Edge_Vector[MAXNDIM] = {0.0};
  GeometryToolbox::Distance(nDim, Coord_Normal, Coord, Edge_Vector);
  const su2double dist = GeometryToolbox::Norm(nDim, Edge_Vector);

  /*--- Retrieve temperature solution and its gradient ---*/

  const su2double Twall   = donor_solution->GetNodes()->GetTemperature(Point_Donor);
  const su2double Tnormal = donor_solution->GetNodes()->GetTemperature(PointNormal);

  const su2double dTdn = (Twall - Tnormal)/dist;
  // TODO: Check if these improve accuracy, if needed at all
  //    const auto Normal = donor_geometry->vertex[Marker_Donor][Vertex_Donor]->GetNormal();
  //    su2double Area = GeometryToolbox::Norm(nDim, Normal);
  //    for (iDim = 0; iDim < nDim; iDim++) {
  //      dTdn += (Twall - Tnormal)/dist * (Edge_Vector[iDim]/dist) * (Normal[iDim]/Area);
  //    }

  /*--- Calculate the heat flux density (temperature gradient times thermal conductivity) and
        thermal conductivity divided by distance. ---*/
  su2double thermal_conductivity = 0.0;
  su2double heat_flux_density = 0.0;
  su2double conductivity_over_dist = 0.0;

  const bool compressible_flow = (donor_config->GetKind_Regime() == ENUM_REGIME::COMPRESSIBLE);
  const bool incompressible_flow = (donor_config->GetKind_Regime() == ENUM_REGIME::INCOMPRESSIBLE) &&
                                   (donor_config->GetEnergy_Equation() || (donor_config->GetKind_FluidModel() == ENUM_FLUIDMODEL::FLUID_FLAMELET));

  if (compressible_flow) {

    const su2double thermal_conductivityND = donor_solution->GetNodes()->GetThermalConductivity(Point_Donor);
    heat_flux_density = thermal_conductivityND*dTdn;

    if ((donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
        (donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

      thermal_conductivity   = thermal_conductivityND*donor_config->GetViscosity_Ref();
      conductivity_over_dist = thermal_conductivity/dist;
    }
  }
  else if (incompressible_flow) {

    const auto iPoint = donor_geometry->vertex[Marker_Donor][Vertex_Donor]->GetNode();

    const su2double thermal_conductivityND  = donor_solution->GetNodes()->GetThermalConductivity(iPoint);
    heat_flux_density       = thermal_conductivityND*dTdn;

    if ((donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
        (donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

      switch (donor_config->GetKind_ConductivityModel()) {

        case CONDUCTIVITYMODEL::CONSTANT:
        case CONDUCTIVITYMODEL::FLAMELET:
        case CONDUCTIVITYMODEL::CANTERA:
        case CONDUCTIVITYMODEL::COOLPROP:
          thermal_conductivity = thermal_conductivityND*donor_config->GetThermal_Conductivity_Ref();
          break;
        case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
          thermal_conductivity = thermal_conductivityND*donor_config->GetGas_Constant_Ref()
                                 *donor_config->GetViscosity_Ref();
          break;
        case CONDUCTIVITYMODEL::POLYNOMIAL:
          SU2_MPI::Error("Polynomial Conductivity model not implemented for CHT interface.", CURRENT_FUNCTION);
          break;
      }

      conductivity_over_dist  = thermal_conductivity/dist;
    }
  }
  else if (donor_config->GetHeatProblem()) {

    /*--- Heat solver stand-alone case ---*/

    const su2double thermal_diffusivity = donor_config->GetThermalDiffusivity();
    heat_flux_density = thermal_diffusivity*dTdn;


    if ((donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
        (donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

      /*--- Apply contact resistance to solid-to-solid heat transfer boundary ---*/
      const su2double rho_cp_solid = donor_config->GetSpecific_Heat_Cp()*donor_config->GetMaterialDensity(0);
      thermal_conductivity = thermal_diffusivity * rho_cp_solid;
      conductivity_over_dist  = thermal_conductivity/(dist + thermal_conductivity * ContactResistance);
    }
  }

  /*--- With a radiation model, the fluid side wall also absorbs the radiative heat flux of the Marshak
   *    condition, q = Theta*(G - 4*sigma*Tw^4). The heat that leaves the solid is the conductive flux minus q.
   *    For the Robin coupling, q is linearized in the wall temperature with h_rad = 16*Theta*sigma*Tw^3, so the
   *    solid sees (k/d + h_rad)*(T - Tn') with Tn' = (k/d*Tn + q + h_rad*Tw)/(k/d + h_rad). ---*/
  su2double Tnormal_dim = Tnormal*donor_config->GetTemperature_Ref();
  const auto* rad_solver = donor_solution->GetRadSolver();
  if (rad_solver != nullptr) {
    const su2double rad_flux_density = rad_solver->GetBoundaryHeatFlux_Rad(
        donor_geometry, donor_config, donor_solution->GetNodes(), Marker_Donor, Vertex_Donor);
    heat_flux_density -= rad_flux_density;

    if (conductivity_over_dist > 0.0) {
      const su2double Twall_dim = Twall*donor_config->GetTemperature_Ref();
      const su2double q_rad = rad_flux_density*donor_config->GetHeat_Flux_Ref();
      const su2double h_rad = 16.0*rad_solver->GetBoundaryTheta_Rad(Marker_Donor)*STEFAN_BOLTZMANN*pow(Twall_dim, 3.0);
      Tnormal_dim = (conductivity_over_dist*Tnormal_dim + q_rad + h_rad*Twall_dim)/(conductivity_over_dist + h_rad);
      conductivity_over_dist += h_rad;
    }
  }

  /*--- Set the conjugate heat variables that are transferred by default ---*/

  Donor_Variable[0] = Twall*donor_config->GetTemperature_Ref();
  Donor_Variable[1] = heat_flux_density*donor_config->GetHeat_Flux_Ref();

  /*--- We only need these for the Robin BC option ---*/

  if ((donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
      (donor_config->GetKind_CHT_Coupling() == CHT_COUPLING::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

    Donor_Variable[2] = conductivity_over_dist;
    Donor_Variable[3] = Tnormal_dim;
  }

}

void CConjugateHeatInterface::SetTarget_Variable(CSolver *target_solution, CGeometry *target_geometry,
                                                 const CConfig *target_config, unsigned long Marker_Target,
                                                 unsigned long Vertex_Target, unsigned long Point_Target) {

  target_solution->SetConjugateHeatVariable(Marker_Target, Vertex_Target, 0,
                                            target_config->GetRelaxation_Factor_CHT(), Target_Variable[0]);
  target_solution->SetConjugateHeatVariable(Marker_Target, Vertex_Target, 1,
                                            target_config->GetRelaxation_Factor_CHT(), Target_Variable[1]);

  if ((target_config->GetKind_CHT_Coupling() == CHT_COUPLING::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
      (target_config->GetKind_CHT_Coupling() == CHT_COUPLING::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

    target_solution->SetConjugateHeatVariable(Marker_Target, Vertex_Target, 2,
                                              target_config->GetRelaxation_Factor_CHT(), Target_Variable[2]);
    target_solution->SetConjugateHeatVariable(Marker_Target, Vertex_Target, 3,
                                              target_config->GetRelaxation_Factor_CHT(), Target_Variable[3]);
  }
}
