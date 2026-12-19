/*!
 * \file CIdealGasNASA_tests.cpp
 * \brief Unit tests for the ideal gas with NASA 9-coefficient polynomial model.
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

#include "catch.hpp"

#include "../../../SU2_CFD/include/fluid/CIdealGasNASA.hpp"
#include "../../../SU2_CFD/include/fluid/CFluidModel.hpp"

#include <cmath>
#include <sstream>
#include <iostream>

void SetupNASAConfig(CConfig* config, su2double Temperature_ref, su2double GasConstant_ref) {
  config->SetTemperature_Ref(Temperature_ref);
  config->SetGas_Constant_Ref(GasConstant_ref);
  config->SetGas_ConstantND(config->GetGas_Constant() / config->GetGas_Constant_Ref());

  const auto& cp_poly_options = config->GetCpPolynomialParsedOptions();
  const auto* Coeffs = cp_poly_options.coefficients;
  /*--- Iterate each range of temperature ---*/
  for (int iRange = 0; iRange < cp_poly_options.n_ranges; iRange++) {
    /*--- Iterate from a1 to a7 and non-dim. ---*/
    const int iStart = iRange * N_NASA_COEFFS;
    for (int iVar = 0; iVar < N_NASA_COEFFS - 2; iVar++)
      config->SetCp_PolyCoeffND(Coeffs[iStart + iVar] * pow(Temperature_ref, iVar - 2), iStart + iVar);

    /*--- Non-dim. b1 (enthalpy) and b2 (entropy) ---*/
    const su2double b1 = (Coeffs[iStart + 7] + Coeffs[iStart + 1] * log(Temperature_ref)) / Temperature_ref;
    const su2double b2 = (Coeffs[iStart + 8] + Coeffs[iStart + 2] * log(Temperature_ref));

    config->SetCp_PolyCoeffND(b1, iStart + 7);
    config->SetCp_PolyCoeffND(b2, iStart + 8);
  }
}

void CheckNASAInc(CConfig* config, su2double T, su2double p_TD, su2double expected_cp, su2double expected_h) {
  const su2double T_ref = config->GetInc_Temperature_Ref();
  const su2double rho_ref = config->GetInc_Density_Ref();
  const su2double h_ref = pow(config->GetInc_Velocity_Ref(), 2);
  const su2double p_ref = rho_ref * h_ref;
  const su2double GasConstant_ref = h_ref / T_ref;

  CIdealGasNASA* fluid_model =
      new CIdealGasNASA(config->GetGas_Constant() / GasConstant_ref, p_TD / p_ref, STD_REF_TEMP / T_ref);
  SetupNASAConfig(config, T_ref, GasConstant_ref);
  fluid_model->SetCpModel(config, T_ref);

  const su2double T_nd = T / T_ref;

  /*--- Check primary state evaluation from temperature ---*/
  fluid_model->SetTDState_T(T_nd);
  const su2double Enthalpy_nd = fluid_model->GetEnthalpy();
  const su2double Cp_nd = fluid_model->GetCp();
  const su2double expected_rho = p_TD / (config->GetGas_Constant() * T);

  CHECK((GasConstant_ref * Cp_nd) == Approx(expected_cp).epsilon(1e-4));
  CHECK((h_ref * Enthalpy_nd) == Approx(expected_h).epsilon(1e-4));
  CHECK((rho_ref * fluid_model->GetDensity()) == Approx(expected_rho).epsilon(1e-6));

  /*--- Check consistency of reverse look-up (h -> T) ---*/
  fluid_model->SolveTDState_h(Enthalpy_nd, 0.0);
  CHECK(fluid_model->GetTemperature() == Approx(T_nd).margin(1e-4));
  CHECK(fluid_model->GetCp() == Approx(Cp_nd).epsilon(1e-4));

  /*--- Check internal consistency dh/dT == Cp via central finite differences ---*/
  const su2double delta_T = 1e-4 * T_nd;
  fluid_model->SetTDState_T(T_nd + delta_T);
  const su2double h_plus = fluid_model->GetEnthalpy();
  fluid_model->SetTDState_T(T_nd - delta_T);
  const su2double h_minus = fluid_model->GetEnthalpy();
  const su2double dh_dT_FD = (h_plus - h_minus) / (2.0 * delta_T);
  CHECK(Cp_nd == Approx(dh_dT_FD).epsilon(1e-6));

  /*--- Check temperature clamping on out-of-range enthalpies ---*/
  const auto& limits = config->GetCpPolynomialParsedOptions().temperature_limits;
  const int last_limit = config->GetCpPolynomialParsedOptions().n_ranges;
  fluid_model->SolveTDState_h(-1e12, 0.0);
  CHECK(fluid_model->GetTemperature() == Approx(limits[0] / T_ref));
  fluid_model->SolveTDState_h(1e12, 0.0);
  CHECK(fluid_model->GetTemperature() == Approx(limits[last_limit] / T_ref));

  delete fluid_model;
}

TEST_CASE("Test case for NASA polynomial: incompressible, dimensional, air", "[Polynomial_Gas]") {
  std::stringstream config_options;

  /*--- Set up configuration ----*/
  config_options << "SOLVER= INC_NAVIER_STOKES" << std::endl;
  config_options << "GAS_CONSTANT= 287.058" << std::endl;
  config_options << "INC_DENSITY_MODEL= VARIABLE" << std::endl;
  config_options << "FLUID_MODEL= INC_IDEAL_GAS_POLY" << std::endl;
  config_options << "CP_NASA= YES" << std::endl;
  config_options << "CP_POLYCOEFFS= (1.009950160e4, -1.968275610e2, 5.009155110, -5.761013730e-3, 1.066859930e-5,";
  config_options << "-7.940297970e-9, 2.185231910e-12, -1.767967310e2, -3.921504225, \\" << std::endl;
  config_options << "2.415214430e5, -1.257874600e3, 5.144558670, -2.138541790e-4, 7.065227840e-8,";
  config_options << "-1.071483490e-11, 6.577800150e-16, 6.462263190e3, -8.147411905)" << std::endl;
  config_options << "TEMPERATURE_LIMITS_NASA= (200.0, 1000.0, 6000.0007)" << std::endl;

  CConfig* config = new CConfig(config_options, SU2_COMPONENT::SU2_CFD, false);

  /*--- Run checks ---*/
  CheckNASAInc(config, 1500.0, 101325.0, 1211.0, 1337.77e3);

  delete config;
}

TEST_CASE("Test case for NASA polynomial: incompressible, dimensionless, air", "[Polynomial_Gas]") {
  std::stringstream config_options;

  /*--- Set up configuration ----*/
  config_options << "SOLVER= INC_NAVIER_STOKES" << std::endl;
  config_options << "GAS_CONSTANT= 287.058" << std::endl;
  config_options << "INC_DENSITY_MODEL= VARIABLE" << std::endl;
  config_options << "INC_NONDIM= REFERENCE_VALUES" << std::endl;
  config_options << "INC_DENSITY_REF= 1.5" << std::endl;
  config_options << "INC_VELOCITY_REF= 20.0" << std::endl;
  config_options << "INC_TEMPERATURE_REF= 320.0" << std::endl;
  config_options << "FLUID_MODEL= INC_IDEAL_GAS_POLY" << std::endl;
  config_options << "CP_NASA= YES" << std::endl;
  config_options << "CP_POLYCOEFFS= (1.009950160e4, -1.968275610e2, 5.009155110, -5.761013730e-3, 1.066859930e-5,";
  config_options << "-7.940297970e-9, 2.185231910e-12, -1.767967310e2, -3.921504225)" << std::endl;
  config_options << "TEMPERATURE_LIMITS_NASA= (200.0, 1000.0007)" << std::endl;

  CConfig* config = new CConfig(config_options, SU2_COMPONENT::SU2_CFD, false);

  /*--- Run checks ---*/
  CheckNASAInc(config, 500.0, 101325.0, 1029.56, 204.8e3);

  delete config;
}
