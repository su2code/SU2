/*!
 * \file CFluidCantera.cpp
 * \brief Defines the multicomponent incompressible Ideal Gas model for reacting flows.
 * \author T. Economon, Cristopher Morales Ubal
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

#include "../../include/fluid/CFluidCantera.hpp"

#include <algorithm>
#include <numeric>
#include <cmath>

#ifdef HAVE_CANTERA
#include <cantera/core.h>
#include <cantera/kinetics/Reaction.h>

#include <span>
#include <type_traits>

#if defined(CODI_REVERSE_TYPE) || defined(CODI_FORWARD_TYPE)
/*--- The AD builds of SU2 link the AD build of Cantera (subprojects/cantera_ad), whose floating point type must be
 *    su2double, such that the derivatives of the properties computed by Cantera are recorded on SU2's tape. ---*/
#if !__has_include(<cantera/base/ct_typedefs.h>)
#error "The AD build of SU2 with Cantera requires the AD build of Cantera (subprojects/cantera_ad)."
#else
static_assert(std::is_same_v<CanteraDouble, su2double>,
              "The floating point type of the AD build of Cantera (CanteraDouble) must be su2double. "
              "Cantera_AD uses codi::RealReverse, i.e. SU2 must use -Dcodi-tape=JacobianLinear without OpenMP.");
#endif
#endif

using namespace Cantera;

namespace {
/*!
 * \brief Passes an array of all mechanism species to Cantera. Cantera 3 takes pointers, Cantera 4 (which the AD build
 *        of Cantera is based on) takes spans, this converts to either so that the calls below compile with both.
 */
template <class T>
class SpeciesArray {
  std::vector<T>& values;

 public:
  explicit SpeciesArray(std::vector<T>& v) : values(v) {}
  operator T*() const { return values.data(); }
  operator std::span<T>() const { return std::span<T>(values); }
  operator std::span<const T>() const { return std::span<const T>(values); }
};

template <class T>
SpeciesArray<T> Array(std::vector<T>& v) {
  return SpeciesArray<T>(v);
}

std::shared_ptr<Solution> LoadSolution(const CConfig* config) {
  try {
    return newSolution(config->GetChemical_MechanismFile(), config->GetPhase_Name(), config->GetTransport_Model());
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error during initialization: ") + error.what(), CURRENT_FUNCTION);
    return nullptr;
  }
}

std::vector<su2double> GetMolarMasses(Solution& solution) {
  std::vector<su2double> molarMasses(solution.thermo()->nSpecies());
  solution.thermo()->getMolecularWeights(Array(molarMasses));
  return molarMasses;
}
}  // namespace

CFluidCantera::CFluidCantera(su2double value_pressure_operating, const CConfig* config)
    : CFluidModel(),
      n_species_mixture(config->GetnSpecies() + 1),
      Pressure_Thermodynamic(value_pressure_operating),
      Prandtl_Turb_Number(config->GetPrandtl_Turb()),
      turbulent_conductivity(config->GetKind_ConductivityModel_Turb() == CONDUCTIVITYMODEL_TURB::CONSTANT_PRANDTL),
      Schmidt_Turb_Number(config->GetSchmidt_Number_Turbulent()),
      Transport_Model(config->GetTransport_Model()),
      Chemical_MechanismFile(config->GetChemical_MechanismFile()),
      Phase_Name(config->GetPhase_Name()),
      Combustion(config->GetCanteraCombustion()),
      Chemistry_Min_Temperature(config->GetCantera_DC_Min_Temp()),
      Correction_Velocity(config->GetCantera_Correction_Velocity()),
      sol(LoadSolution(config)),
      molarMasses(GetMolarMasses(*sol)) {
  try {
    const auto& thermo = *sol->thermo();
    const size_t nSpeciesMechanism = thermo.nSpecies();

    massFractions.assign(nSpeciesMechanism, 0.0);
    massDiffusivity.assign(nSpeciesMechanism, 0.0);
    netProductionRates.assign(nSpeciesMechanism, 0.0);
    destructionRates.assign(nSpeciesMechanism, 0.0);
    enthalpiesSpecies.assign(nSpeciesMechanism, 0.0);
    specificHeatSpecies.assign(nSpeciesMechanism, 0.0);
    /*--- Moderate extrapolation of the thermodynamic polynomials is allowed beyond the range of the data. ---*/
    minTemperature = 0.5 * SU2_TYPE::GetValue(thermo.minTemp());
    maxTemperature = 2.0 * SU2_TYPE::GetValue(thermo.maxTemp());

    speciesIndices.resize(n_species_mixture);
    if (config->GetnCantera_SpeciesNames() == 0) {
      if (n_species_mixture != nSpeciesMechanism) {
        SU2_MPI::Error("Without CANTERA_SPECIES_NAMES all " + to_string(nSpeciesMechanism) + " species of phase '" +
                           Phase_Name + "' in " + Chemical_MechanismFile + " are transported, which requires " +
                           to_string(nSpeciesMechanism - 1) + " entries in SPECIES_INIT.",
                       CURRENT_FUNCTION);
      }
      std::iota(speciesIndices.begin(), speciesIndices.end(), size_t(0));
    }
    for (size_t iVar = 0; iVar < config->GetnCantera_SpeciesNames(); iVar++) {
      const string name = config->GetChemical_GasComposition(iVar);
      const size_t index = thermo.speciesIndex(name);
      if (index == npos) {
        SU2_MPI::Error("Species '" + name + "' of CANTERA_SPECIES_NAMES is not part of phase '" + Phase_Name +
                           "' in " + Chemical_MechanismFile + ".",
                       CURRENT_FUNCTION);
      }
      if (std::find(speciesIndices.begin(), speciesIndices.begin() + iVar, index) != speciesIndices.begin() + iVar) {
        SU2_MPI::Error("Species '" + name + "' appears more than once in CANTERA_SPECIES_NAMES.", CURRENT_FUNCTION);
      }
      speciesIndices[iVar] = index;
    }

    if (SU2_MPI::GetRank() == MASTER_NODE && n_species_mixture < nSpeciesMechanism) {
      std::vector<bool> transported(nSpeciesMechanism, false);
      for (const auto k : speciesIndices) transported[k] = true;
      string excluded;
      for (size_t k = 0; k < nSpeciesMechanism; k++) {
        if (!transported[k]) excluded += (excluded.empty() ? "" : ", ") + thermo.speciesName(k);
      }
      cout << "WARNING: " << nSpeciesMechanism - n_species_mixture << " species of phase '" << Phase_Name
           << "' are not in CANTERA_SPECIES_NAMES and are not transported (zero mass fraction, no source terms): "
           << excluded << "." << endl;
    }

    chemicalSourceTerm.assign(n_species_mixture, 0.0);
    chemicalSourceJacobian.assign(n_species_mixture, 0.0);
    enthalpyFormation.assign(n_species_mixture, 0.0);
    if (Combustion) SetEnthalpyFormation();
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error during initialization: ") + error.what(), CURRENT_FUNCTION);
  }
}

void CFluidCantera::SetEnthalpyFormation() {
  sol->thermo()->setState_TP(STD_REF_TEMP, Pressure_Thermodynamic);
  sol->thermo()->getEnthalpy_RT_ref(Array(enthalpiesSpecies));
  for (size_t iVar = 0; iVar < n_species_mixture; iVar++) {
    const size_t k = speciesIndices[iVar];
    enthalpyFormation[iVar] = GasConstant * STD_REF_TEMP * enthalpiesSpecies[k] / molarMasses[k];
  }
}

void CFluidCantera::ComputeChemicalSourceTerm() {
  if (Temperature < Chemistry_Min_Temperature) {
    std::fill(chemicalSourceTerm.begin(), chemicalSourceTerm.end(), 0.0);
    std::fill(chemicalSourceJacobian.begin(), chemicalSourceJacobian.end(), 0.0);
    Heat_Release = 0.0;
    return;
  }
  try {
    sol->kinetics()->getNetProductionRates(Array(netProductionRates));
    /*--- The destruction rates are only needed for the Jacobian, which is not differentiated. ---*/
    const bool wasActive = AD::BeginPassive();
    sol->kinetics()->getDestructionRates(Array(destructionRates));
    AD::EndPassive(wasActive);
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in the kinetics evaluation: ") + error.what(), CURRENT_FUNCTION);
  }
  Heat_Release = 0.0;
  for (size_t iVar = 0; iVar < n_species_mixture; iVar++) {
    const size_t k = speciesIndices[iVar];
    chemicalSourceTerm[iVar] = molarMasses[k] * netProductionRates[k];
    /*--- The destruction rate is taken proportional to the mass fraction; the derivative is w.r.t. rho*Y. ---*/
    chemicalSourceJacobian[iVar] =
        -SU2_TYPE::GetValue(molarMasses[k]) * SU2_TYPE::GetValue(destructionRates[k]) /
        (SU2_TYPE::GetValue(Density) * std::max(SU2_TYPE::GetValue(massFractions[k]), 1e-10));
    Heat_Release -= enthalpyFormation[iVar] * chemicalSourceTerm[iVar];
  }
}

void CFluidCantera::GetEnthalpyDiffusivity(su2double* enthalpy_diffusions) const {
  UpdateDiffusivity();
  sol->thermo()->getEnthalpy_RT_ref(Array(enthalpiesSpecies));
  const su2double RT = GasConstant * Temperature;
  const size_t last = speciesIndices[n_species_mixture - 1];
  /*--- With the correction velocity every species enthalpy is taken relative to the mixture enthalpy. ---*/
  const su2double h_ref = Correction_Velocity ? Enthalpy : su2double(0.0);
  const su2double h_last = RT * enthalpiesSpecies[last] / molarMasses[last] - h_ref;
  for (size_t iVar = 0; iVar < n_species_mixture - 1; iVar++) {
    const size_t k = speciesIndices[iVar];
    const su2double h_k = RT * enthalpiesSpecies[k] / molarMasses[k] - h_ref;
    enthalpy_diffusions[iVar] = Density * (h_k * massDiffusivity[k] - h_last * massDiffusivity[last]) +
                                Mu_Turb * (h_k - h_last) / Schmidt_Turb_Number;
  }
}

void CFluidCantera::GetGradEnthalpyDiffusivity(su2double* grad_enthalpy_diffusions) const {
  UpdateDiffusivity();
  sol->thermo()->getCp_R_ref(Array(specificHeatSpecies));
  const size_t last = speciesIndices[n_species_mixture - 1];
  const su2double cp_ref = Correction_Velocity ? Cp : su2double(0.0);
  const su2double cp_last = GasConstant * specificHeatSpecies[last] / molarMasses[last] - cp_ref;
  for (size_t iVar = 0; iVar < n_species_mixture - 1; iVar++) {
    const size_t k = speciesIndices[iVar];
    const su2double cp_k = GasConstant * specificHeatSpecies[k] / molarMasses[k] - cp_ref;
    grad_enthalpy_diffusions[iVar] = Density * (cp_k * massDiffusivity[k] - cp_last * massDiffusivity[last]) +
                                     Mu_Turb * (cp_k - cp_last) / Schmidt_Turb_Number;
  }
}

void CFluidCantera::SetMassFractions(const su2double* val_scalars) {
  su2double scalarsSum = 0.0;
  std::fill(massFractions.begin(), massFractions.end(), 0.0);
  for (size_t iScalar = 0; iScalar < n_species_mixture - 1; iScalar++) {
    massFractions[speciesIndices[iScalar]] = val_scalars[iScalar];
    scalarsSum += val_scalars[iScalar];
  }
  massFractions[speciesIndices[n_species_mixture - 1]] = 1.0 - scalarsSum;
}

void CFluidCantera::SetThermoState(su2double val_temperature) {
  auto& thermo = *sol->thermo();
  thermo.setState_TP(val_temperature, Pressure_Thermodynamic);
  Temperature = val_temperature;
  Density = thermo.density();
  Enthalpy = thermo.enthalpy_mass();
  Cp = thermo.cp_mass();
  Cv = thermo.cv_mass();
  transportValid = false;
  diffusivityValid = false;
}

void CFluidCantera::UpdateTransport() const {
  if (transportValid) return;
  try {
    laminarViscosity = sol->transport()->viscosity();
    laminarConductivity = sol->transport()->thermalConductivity();
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in the transport evaluation: ") + error.what(), CURRENT_FUNCTION);
  }
  transportValid = true;
}

void CFluidCantera::UpdateDiffusivity() const {
  if (diffusivityValid) return;
  try {
    sol->transport()->getMixDiffCoeffsMass(Array(massDiffusivity));
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in the diffusivity evaluation: ") + error.what(), CURRENT_FUNCTION);
  }
  diffusivityValid = true;
}

void CFluidCantera::SetTDState_T(const su2double val_temperature, const su2double* val_scalars) {
  SetMassFractions(val_scalars);
  try {
    sol->thermo()->setMassFractions(Array(massFractions));
    SetThermoState(val_temperature);
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in SetTDState_T: ") + error.what(), CURRENT_FUNCTION);
  }
}

void CFluidCantera::SetTDState_h(const su2double val_enthalpy, const su2double* val_scalars) {
  SolveTDState_h(val_enthalpy, 0.0, val_scalars);
}

bool CFluidCantera::SolveTDState_h(const su2double val_enthalpy, const su2double val_temperature_guess,
                                   const su2double* val_scalars) {
  SetMassFractions(val_scalars);
  const double enthalpy = SU2_TYPE::GetValue(val_enthalpy);
  double temperature = SU2_TYPE::GetValue(val_temperature_guess);
  bool converged = false;

  auto& thermo = *sol->thermo();
  const double pressure = SU2_TYPE::GetValue(Pressure_Thermodynamic);
  auto enthalpyMass = [&]() { return SU2_TYPE::GetValue(thermo.enthalpy_mass()); };
  auto cpMass = [&]() { return SU2_TYPE::GetValue(thermo.cp_mass()); };

  /*--- The Newton iterations are not recorded (AD build), the derivatives of the converged temperature are
   *    recorded below. ---*/
  const bool wasActive = AD::BeginPassive();
  try {
    thermo.setMassFractions(Array(massFractions));

    /*--- Without a guess, start from a single Newton step at the reference temperature. ---*/
    if (!(temperature > 0.0)) {
      thermo.setState_TP(STD_REF_TEMP, pressure);
      temperature = STD_REF_TEMP + (enthalpy - enthalpyMass()) / cpMass();
    }
    temperature = std::clamp(temperature, minTemperature, maxTemperature);

    /*--- Newton-Raphson on temperature, kept inside the temperature bounds. ---*/
    auto temperatureStep = [&](const double temp_iter) {
      thermo.setState_TP(temp_iter, pressure);
      return (enthalpy - enthalpyMass()) / cpMass();
    };
    converged = SolveTemperatureNewton(temperatureStep, minTemperature, maxTemperature, temperature);
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in SolveTDState_h: ") + error.what(), CURRENT_FUNCTION);
  }
  AD::EndPassive(wasActive);

  try {
    su2double activeTemperature = temperature;
    if (wasActive) {
      /*--- Set the composition again, now with its derivatives. One Newton step from the converged temperature
       *    T* gives T = T* + (h - h(T*,Y)) / cp(T*,Y), whose derivatives dT/dh = 1/cp and dT/dY = -(dh/dY)/cp
       *    are those of the exact inverse h(T,Y) = h. An unconverged temperature is not differentiated. ---*/
      thermo.setMassFractions(Array(massFractions));
      if (converged) {
        thermo.setState_TP(temperature, Pressure_Thermodynamic);
        activeTemperature += (val_enthalpy - thermo.enthalpy_mass()) / thermo.cp_mass();
      }
    }
    SetThermoState(activeTemperature);
  } catch (const CanteraError& error) {
    SU2_MPI::Error(string("Cantera error in SolveTDState_h: ") + error.what(), CURRENT_FUNCTION);
  }
  return converged;
}

#else
CFluidCantera::CFluidCantera(su2double value_pressure_operating, const CConfig* config) {
  SU2_MPI::Error(
      "FLUID_CANTERA requires SU2 to be compiled with Cantera (-Denable-cantera=true). "
      "The forward mode (direct differentiation) build does not support Cantera.",
      CURRENT_FUNCTION);
}
#endif
