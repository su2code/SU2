/*!
 * \file CNSVariable.cpp
 * \brief Definition of the solution fields.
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

#include "../../include/variables/CNSVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../include/fluid/CFluidModel.hpp"

CNSVariable::CNSVariable(su2double density, const su2double *velocity, su2double energy,
                         unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig *config) :
                         CEulerVariable(density,velocity,energy,npoint,ndim,nvar,config) {

  inv_TimeScale = config->GetModVel_FreeStream() / config->GetRefLength();

  Vorticity.resize(nPoint,3) = su2double(0.0);
  StrainMag.resize(nPoint) = su2double(0.0);
  Tau_Wall.resize(nPoint) = su2double(-1.0);
  DES_LengthScale.resize(nPoint) = su2double(0.0);
  lesMode.resize(nPoint) = su2double(0.0);
  Roe_Dissipation.resize(nPoint) = su2double(0.0);
  Vortex_Tilting.resize(nPoint) = su2double(0.0);
  Max_Lambda_Visc.resize(nPoint) = su2double(0.0);

}

void CNSVariable::SetRoe_Dissipation_NTS(unsigned long iPoint,
                                         su2double val_delta,
                                         su2double val_const_DES){

  AD::StartPreacc();
  AD::SetPreaccIn(Vorticity[iPoint], 3);
  AD::SetPreaccIn(StrainMag(iPoint));
  AD::SetPreaccIn(val_delta);
  AD::SetPreaccIn(val_const_DES);
  /*--- Density ---*/
  AD::SetPreaccIn(Solution(iPoint,0));
  /*--- Laminar viscosity --- */
  AD::SetPreaccIn(Primitive(iPoint, indices.LaminarViscosity()));
  /*--- Eddy viscosity ---*/
  AD::SetPreaccIn(Primitive(iPoint, indices.EddyViscosity()));

  const su2double nu = GetLaminarViscosity(iPoint)/GetDensity(iPoint);
  const su2double nu_t = GetEddyViscosity(iPoint)/GetDensity(iPoint);

  Roe_Dissipation(iPoint) = RoeDissipationNTS(Vorticity[iPoint], StrainMag(iPoint), val_delta, val_const_DES, nu, nu_t,
                                              inv_TimeScale);

  AD::SetPreaccOut(Roe_Dissipation(iPoint));
  AD::EndPreacc();

}

void CNSVariable::SetRoe_Dissipation_FD(unsigned long iPoint, su2double val_wall_dist){

  AD::StartPreacc();
  AD::SetPreaccIn(Gradient_Primitive[iPoint], nVar, nDim);
  AD::SetPreaccIn(val_wall_dist);
  /*--- Eddy viscosity ---*/
  AD::SetPreaccIn(Primitive(iPoint, indices.EddyViscosity()));
  /*--- Laminar viscosity --- */
  AD::SetPreaccIn(Primitive(iPoint, indices.LaminarViscosity()));
  /*--- Density; GetDensity reads from Solution (not Primitive) at index 0 ---*/
  AD::SetPreaccIn(Solution(iPoint, 0));

  const su2double nu = GetLaminarViscosity(iPoint)/GetDensity(iPoint);
  const su2double nu_t = GetEddyViscosity(iPoint)/GetDensity(iPoint);

  Roe_Dissipation(iPoint) = RoeDissipationFD(Gradient_Primitive[iPoint], indices.Velocity(), nDim, val_wall_dist, nu, nu_t);

  AD::SetPreaccOut(Roe_Dissipation(iPoint));
  AD::EndPreacc();
}

bool CNSVariable::SetPrimVar(unsigned long iPoint, su2double eddy_visc, su2double turb_ke, CFluidModel *FluidModel) {

  bool RightVol = true;

  SetVelocity(iPoint); // Computes velocity and velocity^2
  su2double density      = GetDensity(iPoint);
  su2double staticEnergy = GetEnergy(iPoint)-0.5*Velocity2(iPoint) - turb_ke;

  /*--- Check will be moved inside fluid model plus error description strings ---*/

  FluidModel->SetTDState_rhoe(density, staticEnergy);

  bool check_dens  = SetDensity(iPoint);
  bool check_press = SetPressure(iPoint, FluidModel->GetPressure());
  bool check_sos   = SetSoundSpeed(iPoint, FluidModel->GetSoundSpeed2());
  bool check_temp  = SetTemperature(iPoint, FluidModel->GetTemperature());

  /*--- Check that the solution has a physical meaning ---*/

  if (check_dens || check_press || check_sos  || check_temp) {

    /*--- Copy the old solution ---*/

    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      Solution(iPoint,iVar) = Solution_Old(iPoint,iVar);

    /*--- Recompute the primitive variables ---*/

    SetVelocity(iPoint); // Computes velocity and velocity^2
    density      = GetDensity(iPoint);
    staticEnergy = GetEnergy(iPoint)-0.5*Velocity2(iPoint) - turb_ke;

    /*--- Check will be moved inside fluid model plus error description strings ---*/

    FluidModel->SetTDState_rhoe(density, staticEnergy);

    SetDensity(iPoint);
    SetPressure(iPoint, FluidModel->GetPressure());
    SetSoundSpeed(iPoint, FluidModel->GetSoundSpeed2());
    SetTemperature(iPoint, FluidModel->GetTemperature());

    RightVol = false;

  }

  /*--- Set enthalpy ---*/

  SetEnthalpy(iPoint); // Requires pressure computation.

  /*--- Set laminar viscosity ---*/

  SetLaminarViscosity(iPoint, FluidModel->GetLaminarViscosity());

  /*--- Set eddy viscosity ---*/

  SetEddyViscosity(iPoint, eddy_visc);

  /*--- Set thermal conductivity ---*/

  SetThermalConductivity(iPoint, FluidModel->GetThermalConductivity());

  /*--- Set specific heat ---*/

  SetSpecificHeatCp(iPoint, FluidModel->GetCp());

  /*--- Set look-up variables in case of data-driven fluid model ---*/
  if (DataDrivenFluid) {
    SetDataExtrapolation(iPoint, FluidModel->GetExtrapolation());
    SetEntropy(iPoint, FluidModel->GetEntropy());
  }

  return RightVol;
}

void CNSVariable::SetSecondaryVar(unsigned long iPoint, CFluidModel *FluidModel) {
  if (nSecondaryVar == 0) return;

  /*--- Compute secondary thermodynamic properties (partial derivatives...) ---*/

  SetdPdrho_e( iPoint, FluidModel->GetdPdrho_e() );
  SetdPde_rho( iPoint, FluidModel->GetdPde_rho() );

  SetdTdrho_e( iPoint, FluidModel->GetdTdrho_e() );
  SetdTde_rho( iPoint, FluidModel->GetdTde_rho() );

  /*--- Compute secondary thermo-physical properties (partial derivatives...) ---*/

  Setdmudrho_T( iPoint, FluidModel->Getdmudrho_T() );
  SetdmudT_rho( iPoint, FluidModel->GetdmudT_rho() );

  Setdktdrho_T( iPoint, FluidModel->Getdktdrho_T() );
  SetdktdT_rho( iPoint, FluidModel->GetdktdT_rho() );

}
