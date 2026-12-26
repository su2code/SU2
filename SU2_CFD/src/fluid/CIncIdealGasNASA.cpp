/*!
 * \file CIncIdealGasNASA.cpp
 * \brief Source of the ideal gas with NASA 9-coefficient polynomial model.
 * \author E. L. Gevard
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

#include "../../include/fluid/CIncIdealGasNASA.hpp"

CIncIdealGasNASA::CIncIdealGasNASA(su2double val_gas_constant, su2double val_operating_pressure, su2double val_Temperature_Ref)
    : CFluidModel()
{
  /*--- In the incompressible ideal gas model, the thermodynamic pressure is decoupled
  from the governing equations and held constant. The density is therefore only a
  function of temperature variations. We also use a molecular weight (g/mol) and the
  universal gas constant to compute the specific gas constant for the fluid. The gas
  is incompressible, so Cp = Cv (gamma = 1). ---*/

  Gas_Constant = val_gas_constant;
  Pressure = val_operating_pressure;
  Gamma = 1.0;
  Std_Ref_Temp_ND = val_Temperature_Ref;
}

void CIncIdealGasNASA::SetNonDimCoefficients(CConfig* config, su2double Temperature_Ref)
{
  const auto& cp_poly_options = config->GetCpPolynomialParsedOptions();
  const auto* cp_coeffs = cp_poly_options.coefficients;
  /*--- Iterate each range of temperature ---*/
  for(int iRange = 0; iRange < cp_poly_options.n_ranges; iRange++) {
    /*--- Iterate from a1 to a7 and non-dim. ---*/
    const int iStart = iRange * N_NASA_COEFFS;
    for(int iVar = 0; iVar < N_NASA_COEFFS - 2; iVar++)
      config->SetCp_PolyCoeffND(
        cp_coeffs[iStart + iVar] * pow(Temperature_Ref, iVar - 2), 
        iStart + iVar);

    /*--- Non-dim. b1 (enthalpy) and b2 (entropy) ---*/
    const su2double b1 = (cp_coeffs[iStart + 7] + cp_coeffs[iStart + 1] 
      * log(Temperature_Ref)) / Temperature_Ref;
    const su2double b2 = (cp_coeffs[iStart + 8] + cp_coeffs[iStart + 2] 
      * log(Temperature_Ref));

    config->SetCp_PolyCoeffND(b1, iStart + 7); 
    config->SetCp_PolyCoeffND(b2, iStart + 8); 
  }
  /*--- Non-dim. of temperature limits is done in SetCpModel by passing reference temperature---*/
}

void CIncIdealGasNASA::SetCpModel(const CConfig* config, su2double val_Temperature_Ref)
{
  const auto& cp_poly_options = config->GetCpPolynomialParsedOptions();
  
  coeffs_.resize(cp_poly_options.n_coeffs);

  for (int i = 0; i < cp_poly_options.n_coeffs; ++i) {
      /*--- Note that we use cp = dh/dt here. Multiplying the coefficients
      by the gas constant of this model gives mass-specific Cp. ---*/
      coeffs_[i] = config->GetCp_PolyCoeffND(i) * Gas_Constant; 
  }
  
  /*--- Non-dimensional limits of the provided ranges. ---*/
  limits_.resize(cp_poly_options.n_ranges + 1);
  for (int i = 0; i <= cp_poly_options.n_ranges; i++) {
    limits_[i] = cp_poly_options.temperature_limits[i] / val_Temperature_Ref;
  }
  /*--- Precompute reference enthalpy for sensible enthalpy (incompressible) ---*/
  ComputeCaloricProperties(Std_Ref_Temp_ND, Cp, Enthalpy_Ref);
}


void CIncIdealGasNASA::SetTDState_T(su2double t, const su2double *val_scalars)
{
  /*--- The EoS only depends upon temperature. ---*/
  Temperature = t;
  Density = Pressure / (Temperature * Gas_Constant);

  ComputeCaloricProperties(Temperature, Cp, Enthalpy);
  Enthalpy -= Enthalpy_Ref;

  Cv = Cp / Gamma;
}


void CIncIdealGasNASA::SetTDState_h(su2double val_enthalpy, const su2double* val_scalars) 
{
  SolveTDState_h(val_enthalpy, 0.0, val_scalars);
}

bool CIncIdealGasNASA::SolveTDState_h(su2double val_enthalpy, su2double val_temperature_guess,
                      const su2double* val_scalars) {
  Enthalpy = val_enthalpy;
  /*--- The guess is passive, the converged temperature does not depend on it. ---*/
  su2double temperature = (val_temperature_guess > 0.0) ? SU2_TYPE::GetValue(val_temperature_guess)
                                                        : Std_Ref_Temp_ND;
  su2double Cp_iter = 0.0;
  /*--- Newton step from Cp and the enthalpy evaluated from the coefficients at a temperature. ---*/
  auto temperatureStep = [&](const su2double& temp_iter) {
    su2double Enthalpy_iter = 0.0;
    ComputeCaloricProperties(temp_iter, Cp_iter, Enthalpy_iter);
    /*--- ComputeCaloricProperties computes enthalpy from NASA's reference point, while Enthalpy uses
    enthalpy at Std_Ref_Temp_ND as reference, thus, it is necessary to shift Enthalpy_iter by Enthalpy_Ref ---*/
    return su2double((Enthalpy - (Enthalpy_iter - Enthalpy_Ref)) / Cp_iter);
  };

  const bool converged = SolveTemperatureNewton(temperatureStep, limits_[0], limits_.back(), temperature);

  Temperature = temperature;
  Cp = Cp_iter;
  Density = Pressure / (Temperature * Gas_Constant);
  Cv = Cp / Gamma;
  return converged;
}
  

void CIncIdealGasNASA::ComputeCaloricProperties(su2double t, su2double& cp, su2double& h)
{
  /*--- Offset the starting index of the coefficients for current range ---*/
  const auto* coeff = coeffs_.data() + GetRangeIndex(t); 
  const su2double inv_t = 1.0 / t;

  /*--- T^-2 and T^-1 terms -> a1, a2 ---*/
  cp = coeff[0] * inv_t * inv_t + coeff[1] * inv_t;

  h = -coeff[0] * inv_t + coeff[1] * log(t) + coeff[7]; /*--- coeff[7] = b1 = enthalpy integration constant ---*/

  /*--- T^0 to T^4 terms -> a3 to a7 ---*/
  su2double t_power = 1.0;

  /*--- Only computes a reference enthalpy, without the integration constant ---*/
  for (unsigned short iCoeff = 2; iCoeff < 7; iCoeff++) {
    cp += coeff[iCoeff] * t_power;

    h += (coeff[iCoeff] * t_power * t) / (iCoeff - 1);

    t_power *= t;
  }
}