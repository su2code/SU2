/*!
 * \file CIncNSVariable.cpp
 * \brief Definition of the variable classes for incompressible flow.
 * \author F. Palacios, T. Economon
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

#include "../../include/variables/CIncNSVariable.hpp"
#include "../../include/fluid/CFluidModel.hpp"

CIncNSVariable::CIncNSVariable(su2double pressure, const su2double *velocity, su2double enthalpy,
                               unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig *config) :
                               CIncEulerVariable(pressure, velocity, enthalpy, npoint, ndim, nvar, config),
                               Energy(config->GetEnergy_Equation()) {

  inv_TimeScale = config->GetModVel_FreeStream() / config->GetRefLength();

  Vorticity.resize(nPoint,3) = su2double(0.0);
  StrainMag.resize(nPoint) = su2double(0.0);
  Tau_Wall.resize(nPoint) = su2double(-1.0);
  DES_LengthScale.resize(nPoint) = su2double(0.0);
  lesMode.resize(nPoint) = su2double(0.0);
  /*--- Full upwinding, which is 1 for NTS and 0 for FD. ---*/
  if (config->GetKind_RoeLowDiss() != NO_ROELOWDISS) {
    Roe_Dissipation.resize(nPoint) = su2double((config->GetKind_RoeLowDiss() == NTS) ? 1.0 : 0.0);
  }
  Max_Lambda_Visc.resize(nPoint);
  if (config->GetKind_FluidModel() == FLUID_CANTERA) MassDiffusivity.resize(nPoint, config->GetnSpecies() + 1) = su2double(0.0);
  /*--- Allocate memory for the AuxVar and its gradient. See e.g. CIncEulerSolver::Source_Residual:
   * Axisymmetric: total-viscosity * y-vel / y-coord
   * Streamwise Periodic: eddy viscosity (mu_t) ---*/
  if (config->GetAxisymmetric() ||
      (config->GetStreamwise_Periodic_Temperature() && (config->GetKind_Turb_Model() != TURB_MODEL::NONE))) {
    nAuxVar = 1;
    AuxVar.resize(nPoint,nAuxVar) = su2double(0.0);
    Grad_AuxVar.resize(nPoint,nAuxVar,nDim);
  }
}

void CIncNSVariable::SetRoe_Dissipation_NTS(unsigned long iPoint, su2double val_delta, su2double val_const_DES) {

  AD::StartPreacc();
  AD::SetPreaccIn(Vorticity[iPoint], 3);
  AD::SetPreaccIn(StrainMag(iPoint));
  AD::SetPreaccIn(val_delta);
  AD::SetPreaccIn(val_const_DES);
  AD::SetPreaccIn(Primitive(iPoint, indices.Density()));
  AD::SetPreaccIn(Primitive(iPoint, indices.LaminarViscosity()));
  AD::SetPreaccIn(Primitive(iPoint, indices.EddyViscosity()));

  const su2double nu = GetLaminarViscosity(iPoint) / GetDensity(iPoint);
  const su2double nu_t = GetEddyViscosity(iPoint) / GetDensity(iPoint);

  Roe_Dissipation(iPoint) = RoeDissipationNTS(Vorticity[iPoint], StrainMag(iPoint), val_delta, val_const_DES, nu, nu_t,
                                              inv_TimeScale);

  AD::SetPreaccOut(Roe_Dissipation(iPoint));
  AD::EndPreacc();
}

void CIncNSVariable::SetRoe_Dissipation_FD(unsigned long iPoint, su2double val_wall_dist) {

  AD::StartPreacc();
  AD::SetPreaccIn(Gradient_Primitive[iPoint], nPrimVarGrad, nDim);
  AD::SetPreaccIn(val_wall_dist);
  AD::SetPreaccIn(Primitive(iPoint, indices.Density()));
  AD::SetPreaccIn(Primitive(iPoint, indices.LaminarViscosity()));
  AD::SetPreaccIn(Primitive(iPoint, indices.EddyViscosity()));

  const su2double nu = GetLaminarViscosity(iPoint) / GetDensity(iPoint);
  const su2double nu_t = GetEddyViscosity(iPoint) / GetDensity(iPoint);

  Roe_Dissipation(iPoint) = RoeDissipationFD(Gradient_Primitive[iPoint], indices.Velocity(), nDim, val_wall_dist, nu, nu_t);

  AD::SetPreaccOut(Roe_Dissipation(iPoint));
  AD::EndPreacc();
}

bool CIncNSVariable::SetPrimVar(unsigned long iPoint, su2double eddy_visc, su2double turb_ke, CFluidModel *FluidModel, const su2double *scalar) {

  /*--- Pressure, temperature and density, the solution is reverted if the state is not physical. ---*/

  const bool physical = SetThermodynamicState(iPoint, FluidModel, scalar);

  /*--- Set the value of the velocity and velocity^2 (requires density) ---*/

  SetVelocity(iPoint);

  /*--- Set laminar viscosity ---*/

  SetLaminarViscosity(iPoint, FluidModel->GetLaminarViscosity());

  /*--- Set eddy viscosity locally and in the fluid model. ---*/

  SetEddyViscosity(iPoint, eddy_visc);
  FluidModel->SetEddyViscosity(eddy_visc);

  /*--- Set thermal conductivity (effective value if RANS). ---*/

  SetThermalConductivity(iPoint, FluidModel->GetThermalConductivity());

  /*--- Set specific heats ---*/

  SetSpecificHeatCp(iPoint, FluidModel->GetCp());
  SetSpecificHeatCv(iPoint, FluidModel->GetCv());

  /*--- Set enthalpy ---*/

  SetEnthalpy(iPoint, FluidModel->GetEnthalpy());

  return physical;

}
