/*!
 * \file CNEMOGas.cpp
 * \brief Source of the nonequilibrium gas model.
 * \author C. Garbacz, W. Maier, S. R. Copeland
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

#include "../../include/fluid/CNEMOGas.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

CNEMOGas::CNEMOGas(const CConfig* config, unsigned short val_nDim): CFluidModel(){

  nSpecies = config->GetnSpecies();
  nDim     = val_nDim;

  MassFrac.resize(nSpecies,0.0);
  MolarMass.resize(nSpecies,0.0);
  MolarFractions.resize(nSpecies,0.0);
  rhos.resize(nSpecies,0.0);
  Cvtrs.resize(nSpecies,0.0);
  Cvves.resize(nSpecies,0.0);
  eves.resize(nSpecies,0.0);
  hs.resize(2*nSpecies,0.0);
  ws.resize(nSpecies,0.0);
  DiffusionCoeff.resize(nSpecies,0.0);
  Enthalpy_Formation.resize(nSpecies,0.0);
  Ref_Temperature.resize(nSpecies,0.0);
  temperatures.resize(nEnergyEq,0.0);
  energies.resize(nEnergyEq,0.0);
  ThermalConductivities.resize(nEnergyEq,0.0);
  ChargeSpecies.resize(nSpecies,0.0);

  gas_model            = config->GetGasModel();
  Kind_TransCoeffModel = config->GetKind_TransCoeffModel();

  frozen               = config->GetFrozen();
  ionization           = config->GetIonization();
}

void CNEMOGas::SetTDStatePTTv(su2double val_pressure, const su2double *val_massfrac,
                              su2double val_temperature, su2double val_temperature_ve){

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    MassFrac[iSpecies] = val_massfrac[iSpecies];
  Pressure = val_pressure;
  T        = val_temperature;
  Tve      = val_temperature_ve;

  su2double denom = 0.0;

  /*--- Calculate mixture density from supplied primitive quantities ---*/
  for (iSpecies = 0; iSpecies < nEl; iSpecies++)
    denom += MassFrac[iSpecies] * (Ru/MolarMass[iSpecies]) * Tve;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++)
    denom += MassFrac[iSpecies] * (Ru/MolarMass[iSpecies]) * T;
  Density = Pressure / denom;

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++){
    rhos[iSpecies]     = MassFrac[iSpecies]*Density;
    MassFrac[iSpecies] = rhos[iSpecies]/Density;
  }
}

su2double CNEMOGas::ComputeSoundSpeed(){

  su2double conc    = 0.0;
  su2double rhoCvtr = 0.0;
  Density = 0.0;

  auto& Cvtrs = GetSpeciesCvTraRot();

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    Density+=rhos[iSpecies];

  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++){
    conc += rhos[iSpecies]/MolarMass[iSpecies];
    rhoCvtr += rhos[iSpecies] * Cvtrs[iSpecies];
  }
  SoundSpeed2 = (1.0 + Ru/rhoCvtr*conc) * Pressure/Density;

 return(sqrt(SoundSpeed2));
}

su2double CNEMOGas::ComputePressure(){

  su2double P = 0.0;

  for (iSpecies = 0; iSpecies < nEl; iSpecies++)
    P += rhos[iSpecies] * Ru/MolarMass[iSpecies] * Tve;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++)
    P += rhos[iSpecies] * Ru/MolarMass[iSpecies] * T;

  Pressure = P;

  return P;

}

su2double CNEMOGas::ComputeGasConstant(){

  su2double Mass = 0.0;

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    Mass += MassFrac[iSpecies] * MolarMass[iSpecies];
  GasConstant = Ru / Mass;

  return GasConstant;
}

su2double CNEMOGas::ComputeGamma(){

  /*--- Extract Values ---*/
  rhoCvtr = ComputerhoCvtr();

  /*--- Gamma Computation (heavy species only, consistent with ComputeSoundSpeed) ---*/
  su2double rhoR = 0.0;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++)
    rhoR += rhos[iSpecies] * Ru / MolarMass[iSpecies];

  gamma = rhoR / rhoCvtr + 1.0;

  return gamma;

}

su2double CNEMOGas::ComputerhoCvve() {

    Cvves = ComputeSpeciesCvVibEle(Tve);

    rhoCvve = 0.0;
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
      rhoCvve += rhos[iSpecies]*Cvves[iSpecies];

    return rhoCvve;
}

void CNEMOGas::ComputedPdU(const su2double *V, const vector<su2double>& val_eves, su2double *val_dPdU){

  if (val_dPdU == nullptr) {
    SU2_MPI::Error("Array dPdU not allocated!", CURRENT_FUNCTION);
  }

  /*--- Necessary indexes to assess primitive variables ---*/
  const unsigned long RHOS_INDEX    = 0;
  const unsigned long T_INDEX       = nSpecies;
  const unsigned long TVE_INDEX     = nSpecies + 1;
  const unsigned long VEL_INDEX     = nSpecies + 2;
  const unsigned long RHOCVTR_INDEX = nSpecies + nDim + 6;
  const unsigned long RHOCVVE_INDEX = nSpecies + nDim + 7;

  /*--- Extract variables from current primitive state V ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    rhos[iSpecies] = V[RHOS_INDEX + iSpecies];

  const su2double rho_el = (nEl > 0) ? rhos[0] : 0.0;

  Cvtrs              = GetSpeciesCvTraRot();
  Enthalpy_Formation = GetSpeciesFormationEnthalpy();
  Ref_Temperature    = GetRefTemperature();

  /*--- Rename for convenience ---*/
  const su2double rhoCvtr = V[RHOCVTR_INDEX];
  const su2double rhoCvve = V[RHOCVVE_INDEX];
  T   = V[T_INDEX];
  Tve = V[TVE_INDEX];

  /*--- Pre-compute useful quantities ---*/
  su2double sqvel = 0.0;
  su2double conc  = 0.0;
  for (iDim = 0; iDim < nDim; iDim++)
    sqvel += V[VEL_INDEX + iDim] * V[VEL_INDEX + iDim];
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
    conc += rhos[iSpecies] / MolarMass[iSpecies];
  }

  /*--- Species density derivatives (heavy species span [nEl, nSpecies)) ---*/
  su2double ef = 0.0;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
<<<<<<< HEAD
    ef = Enthalpy_Formation[iSpecies] - Ru/MolarMass[iSpecies]*Ref_Temperature[iSpecies];
    val_dPdU[iSpecies] = T*Ru/MolarMass[iSpecies] + Ru*conc/rhoCvtr *
                         (-Cvtrs[iSpecies]*(T-Ref_Temperature[iSpecies]) -
                         ef + 0.5*sqvel);
=======
    ef = Enthalpy_Formation[iSpecies] - Ru / MolarMass[iSpecies] * Ref_Temperature[iSpecies];
    val_dPdU[iSpecies] = T * Ru / MolarMass[iSpecies] +
                         Ru * conc / rhoCvtr * (-Cvtrs[iSpecies] * (T - Ref_Temperature[iSpecies]) - ef + 0.5 * sqvel);
>>>>>>> origin/develop
  }

  if (nEl > 0) {
    val_dPdU[0] = Ru * conc / rhoCvtr * (0.5 * sqvel) + Ru / MolarMass[0] * Tve;
    if (rhoCvve != 0.0) {
      for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
        val_dPdU[iSpecies] -= rho_el * Ru / MolarMass[0] * val_eves[iSpecies] / rhoCvve;
      }
      val_dPdU[0] -= rho_el * Ru / MolarMass[0] * val_eves[0] / rhoCvve;
    }
<<<<<<< HEAD
    ef = Enthalpy_Formation[0] - Ru/MolarMass[0]*Ref_Temperature[0];
    val_dPdU[0] = Ru*conc/rhoCvtr * (-ef + 0.5*sqvel) + Ru/MolarMass[0]*Tve
                - rho_el*Ru/MolarMass[0] * (3.0/2.0*Ru/MolarMass[0]*Tve)/rhoCvve;
=======
>>>>>>> origin/develop
  }

  /*--- Momentum derivatives ---*/
  for (iDim = 0; iDim < nDim; iDim++)
    val_dPdU[nSpecies+iDim] = -conc*Ru*V[VEL_INDEX+iDim]/rhoCvtr;

  /*--- Total energy derivative ---*/
  val_dPdU[nSpecies+nDim]   = conc*Ru / rhoCvtr;

  /*--- Vib.-el energy derivative ---*/
<<<<<<< HEAD
  val_dPdU[nSpecies+nDim+1] = -val_dPdU[nSpecies+nDim];
  if (rhoCvve != 0.) val_dPdU[nSpecies+nDim+1] += rho_el*Ru/MolarMass[0]*1.0/rhoCvve;
=======
  val_dPdU[nSpecies + nDim + 1] = -val_dPdU[nSpecies + nDim];
  if (nEl > 0 && rhoCvve != 0.0) {
    val_dPdU[nSpecies + nDim + 1] += rho_el * Ru / MolarMass[0] / rhoCvve;
  }
>>>>>>> origin/develop

}

void CNEMOGas::ComputedTdU(const su2double *V, su2double *val_dTdU){

  /*--- Necessary indexes to assess primitive variables ---*/
  const unsigned long T_INDEX       = nSpecies;
  const unsigned long VEL_INDEX     = nSpecies+2;
  const unsigned long RHOCVTR_INDEX = nSpecies+nDim+6;

  /*--- Rename for convenience ---*/
  T                 = V[T_INDEX];
  su2double rhoCvtr = V[RHOCVTR_INDEX];

  Cvtrs              = GetSpeciesCvTraRot();
  Enthalpy_Formation = GetSpeciesFormationEnthalpy();
  Ref_Temperature    = GetRefTemperature();

  /*--- Calculate supporting quantities ---*/
  const su2double v2 = GeometryToolbox::SquaredNorm(nDim, &V[VEL_INDEX]);
  su2double ef = 0.0;
  /*--- Species density derivatives ---*/
  for (iSpecies = 0; iSpecies < nEl; iSpecies++) {
    val_dTdU[iSpecies] = (0.5 * v2) / rhoCvtr;
  }
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
<<<<<<< HEAD
    ef    = Enthalpy_Formation[iSpecies] - Ru/MolarMass[iSpecies]*Ref_Temperature[iSpecies];
    val_dTdU[iSpecies]   = (-ef + 0.5*v2 + Cvtrs[iSpecies]*(Ref_Temperature[iSpecies]-T)) / rhoCvtr;
=======
    su2double ef = Enthalpy_Formation[iSpecies] - Ru / MolarMass[iSpecies] * Ref_Temperature[iSpecies];
    val_dTdU[iSpecies] = (-ef + 0.5 * v2 + Cvtrs[iSpecies] * (Ref_Temperature[iSpecies] - T)) / rhoCvtr;
>>>>>>> origin/develop
  }

  // Electrons
  if (ionization){
    ef = Enthalpy_Formation[0] - Ru/MolarMass[0]*Ref_Temperature[0];
    val_dTdU[0] = (-ef + 0.5*v2)/rhoCvtr;
  }

  /*--- Momentum derivatives ---*/
  for (iDim = 0; iDim < nDim; iDim++)
    val_dTdU[nSpecies+iDim] = -V[VEL_INDEX+iDim] / V[RHOCVTR_INDEX];

  /*--- Energy derivatives ---*/
  val_dTdU[nSpecies+nDim]   =  1.0 / V[RHOCVTR_INDEX];
  val_dTdU[nSpecies+nDim+1] = -1.0 / V[RHOCVTR_INDEX];

}

void CNEMOGas::ComputedTvedU(const su2double *V, const vector<su2double>& val_eves, su2double *val_dTvedU){

  /*--- Necessary indexes to assess primitive variables ---*/
  const unsigned long RHOCVVE_INDEX = nSpecies + nDim + 7;

  /*--- Rename for convenience ---*/
  const su2double rhoCvve = V[RHOCVVE_INDEX];

  /*--- Momentum and total energy derivatives ---*/
  for (iDim = 0; iDim < nDim; iDim++)
    val_dTvedU[nSpecies + iDim] = 0.0;
  val_dTvedU[nSpecies + nDim] = 0.0;

  if (rhoCvve == 0.0) {
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
      val_dTvedU[iSpecies] = 0.0;
    val_dTvedU[nSpecies + nDim + 1] = 0.0;
    return;
  }

  /*--- Species density derivatives ---*/
<<<<<<< HEAD
  if(rhoCvve == 0.) {
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) 
      val_dTvedU[iSpecies] = 0.0;
  } else {
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) 
      val_dTvedU[iSpecies] = -val_eves[iSpecies]/rhoCvve;
=======
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    val_dTvedU[iSpecies] = -val_eves[iSpecies] / rhoCvve;
>>>>>>> origin/develop
  }

<<<<<<< HEAD
  /*--- Energy derivatives ---*/
  val_dTvedU[nSpecies+nDim]   = 0.0;
  if (rhoCvve == 0.) val_dTvedU[nSpecies+nDim+1] = 0.0;
  else val_dTvedU[nSpecies+nDim+1] = 1.0 / rhoCvve;
=======
  /*--- Vib.-el energy derivative ---*/
  val_dTvedU[nSpecies + nDim + 1] = 1.0 / rhoCvve;
>>>>>>> origin/develop

}
