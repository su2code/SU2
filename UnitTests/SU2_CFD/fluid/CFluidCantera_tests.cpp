/*!
 * \file CFluidCantera_tests.cpp
 * \brief Unit tests for Cantera fluid model.
 * \author C.Morales Ubal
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

#include <cmath>
#include <sstream>
#include <vector>

#ifdef HAVE_CANTERA
#include "../../../SU2_CFD/include/fluid/CFluidCantera.hpp"
#include <cantera/core.h>

using namespace Cantera;

TEST_CASE("Fluid_Cantera", "[Multicomponent_flow]") {
  /*--- Cantera fluid model unit test cases. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera.cfg", val_software, true);

  /*--- Create Cantera fluid model. ---*/
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  /*--- Set state using the scalars of the config file and the temperature. ---*/
  const su2double* scalar = config.GetSpecies_Init();
  const su2double Temperature = 300.0;
  fluid.SetTDState_T(Temperature, scalar);

  /*--- Check values for density and heat capacity. ---*/

  su2double density = fluid.GetDensity();
  su2double cp = fluid.GetCp();
  CHECK(density == Approx(0.924236));
  CHECK(cp == Approx(1277.91));
}
TEST_CASE("Fluid_Cantera_Combustion", "[Reacting_flow]") {
  /*--- Cantera fluid model unit test cases. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera.cfg", val_software, true);

  /*--- Create Cantera fluid model. ---*/
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  /*--- Set state using the scalars of the config file and the temperature. ---*/
  const su2double* scalar = config.GetSpecies_Init();
  const su2double Temperature = 1900.0;
  fluid.SetTDState_T(Temperature, scalar);

  /*--- Compute chemical source terms. ---*/
  fluid.ComputeChemicalSourceTerm();

  /*--- Check values for source terms. ---*/

  su2double sourceTerm_H2 = fluid.GetChemicalSourceTerm(0);
  su2double sourceTerm_O2 = fluid.GetChemicalSourceTerm(1);
  CHECK(sourceTerm_H2 == Approx(-0.13633797171426));
  CHECK(sourceTerm_O2 == Approx(-2.16321066087493));
}
TEST_CASE("Fluid_Cantera_LargeMechanism", "[Multicomponent_flow]") {
  /*--- Three transported species in a mechanism with more species than the transported set. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera_gri30.cfg", val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  const su2double* scalar = config.GetSpecies_Init();
  fluid.SetTDState_T(300.0, scalar);
  const su2double density = fluid.GetDensity();
  CHECK(density > 1.0);
  CHECK(density < 1.4);
  CHECK(fluid.GetMassDiffusivity(0) > 0.0);
  CHECK(fluid.GetLaminarViscosity() > 0.0);

  /*--- Temperature recovered from the enthalpy of a given state. ---*/

  fluid.SetTDState_T(1500.0, scalar);
  const su2double enthalpy = fluid.GetEnthalpy();
  CHECK(fluid.SolveTDState_h(enthalpy, 0.0, scalar));
  CHECK(fluid.GetTemperature() == Approx(1500.0).margin(1e-4));

  /*--- The result does not depend on the temperature guess. ---*/

  CHECK(fluid.SolveTDState_h(enthalpy, 1490.0, scalar));
  CHECK(fluid.GetTemperature() == Approx(1500.0).margin(1e-4));
  CHECK(fluid.SolveTDState_h(enthalpy, 5.0, scalar));
  CHECK(fluid.GetTemperature() == Approx(1500.0).margin(1e-4));

  /*--- An enthalpy outside the range of the thermodynamic data is reported. ---*/

  CHECK_FALSE(fluid.SolveTDState_h(1e12, 0.0, scalar));
}
TEST_CASE("Fluid_Cantera_SourceTerm", "[Reacting_flow]") {
  /*--- Chemical source terms of the one-step methane mechanism. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4.cfg", val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  const su2double temperature = 1800.0;
  su2double scalar[4] = {0.2226, 0.05, 0.0446, 0.05};
  fluid.SetTDState_T(temperature, scalar);
  fluid.ComputeChemicalSourceTerm();

  /*--- Reactants are consumed, products are formed. ---*/

  CHECK(fluid.GetChemicalSourceTerm(0) < 0.0);
  CHECK(fluid.GetChemicalSourceTerm(1) > 0.0);
  CHECK(fluid.GetChemicalSourceTerm(2) < 0.0);
  CHECK(fluid.GetChemicalSourceTerm(3) > 0.0);

  /*--- Below CANTERA_DC_MIN_TEMP (500 K by default) the chemistry is skipped. ---*/

  fluid.SetTDState_T(400.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  for (int iVar = 0; iVar < 4; iVar++) CHECK(fluid.GetChemicalSourceTerm(iVar) == 0.0);
  CHECK(fluid.GetHeatRelease() == 0.0);

  fluid.SetTDState_T(600.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  CHECK(fluid.GetChemicalSourceTerm(2) != 0.0);
}
TEST_CASE("Fluid_Cantera_Equilibrium", "[Reacting_flow]") {
  /*--- Equilibrium of a lean (phi 0.8) CH4/air mixture at the enthalpy of the unburnt gas. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4.cfg", val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  su2double scalar[4] = {0.222598, 0.0, 0.044642, 0.0};
  fluid.SetTDState_T(300.0, scalar);
  const su2double enthalpy = fluid.GetEnthalpy();

  REQUIRE(fluid.SetTDState_Equilibrium_h(enthalpy, scalar));
  CHECK(fluid.GetEnthalpy() == Approx(enthalpy).margin(1e-3));
  CHECK(fluid.GetTemperature() == Approx(2016.33).epsilon(1e-5));
  CHECK(scalar[2] == Approx(0.0).margin(1e-12));
  CHECK(scalar[3] == Approx(0.1224615).epsilon(1e-5));
  CHECK(scalar[1] == Approx(0.1002588).epsilon(1e-5));
}
TEST_CASE("Fluid_Cantera_Equilibrium_Subset", "[Reacting_flow]") {
  /*--- Repeated equilibrium with 5 transported species of GRI-Mech 3.0 conserves the elements. ---*/

  std::stringstream options(
      "SOLVER= INC_NAVIER_STOKES\nINC_DENSITY_MODEL= VARIABLE\nINC_ENERGY_EQUATION= YES\nINC_NONDIM= DIMENSIONAL\n"
      "FLUID_MODEL= FLUID_CANTERA\nCONDUCTIVITY_MODEL= CANTERA\nVISCOSITY_MODEL= CANTERA\n"
      "DIFFUSIVITY_MODEL= CANTERA\nCANTERA_COMBUSTION= YES\nFLAME_INIT_METHOD= SPARK\n"
      "CANTERA_MECHANISM_FILE= gri30.yaml\nCANTERA_PHASE_NAME= gri30\n"
      "CANTERA_SPECIES_NAMES= O2, H2O, CH4, CO2, N2\nKIND_SCALAR_MODEL= SPECIES_TRANSPORT\n"
      "SPECIES_INIT= 0.222598, 0.0, 0.044642, 0.0\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  su2double scalar[4] = {0.222598, 0.0, 0.044642, 0.0};
  fluid.SetTDState_T(300.0, scalar);
  const su2double enthalpy = fluid.GetEnthalpy();

  /*--- Mass fractions of O, H and C, the remainder is N. ---*/
  auto elements = [](const su2double* y) {
    constexpr passivedouble O = 15.999, H = 1.008, C = 12.011;
    const passivedouble y_O2 = SU2_TYPE::GetValue(y[0]), y_H2O = SU2_TYPE::GetValue(y[1]);
    const passivedouble y_CH4 = SU2_TYPE::GetValue(y[2]), y_CO2 = SU2_TYPE::GetValue(y[3]);
    return std::vector<passivedouble>{y_O2 + y_H2O * O / (2 * H + O) + y_CO2 * 2 * O / (C + 2 * O),
                                      y_H2O * 2 * H / (2 * H + O) + y_CH4 * 4 * H / (C + 4 * H),
                                      y_CH4 * C / (C + 4 * H) + y_CO2 * C / (C + 2 * O)};
  };
  const auto initial = elements(scalar);

  for (int iCall = 0; iCall < 50; iCall++) REQUIRE(fluid.SetTDState_Equilibrium_h(enthalpy, scalar));
  const auto final = elements(scalar);
  for (size_t i = 0; i < initial.size(); i++) CHECK(final[i] == Approx(initial[i]).epsilon(1e-6));
  CHECK(fluid.GetEnthalpy() == Approx(enthalpy).margin(1e-3));
  CHECK(fluid.GetTemperature() > 2000.0);

  /*--- An unreachable enthalpy is reported. ---*/
  CHECK_FALSE(fluid.SetTDState_Equilibrium_h(1e12, scalar));
}
TEST_CASE("Fluid_Cantera_FullSourceJacobian", "[Reacting_flow]") {
  /*--- The species block matches a central finite difference of the source terms at constant enthalpy and density.
   * ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4.cfg", val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  su2double scalar[4] = {0.2226, 0.05, 0.0446, 0.05};
  fluid.SetTDState_T(1800.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  const su2double* block = fluid.GetChemicalSourceJacobianBlock();
  REQUIRE(block != nullptr);

  auto sol = newSolution("one_step_ch4.yaml", "ch4_one_step", "none");
  auto& thermo = *sol->thermo();
  const passivedouble enthalpy = SU2_TYPE::GetValue(fluid.GetEnthalpy());
  const passivedouble density = SU2_TYPE::GetValue(fluid.GetDensity());
  const passivedouble pressure = SU2_TYPE::GetValue(config.GetPressure_Thermodynamic());

  auto source = [&](int jVar, passivedouble delta) {
    std::vector<double> y(5), rates(5);
    y[4] = 1.0;
    for (int iVar = 0; iVar < 4; iVar++) {
      y[iVar] = SU2_TYPE::GetValue(scalar[iVar]) + (iVar == jVar ? delta : 0.0);
      y[4] -= y[iVar];
    }
    thermo.setMassFractions(y.data());
    thermo.setState_HP(enthalpy, pressure, 1e-12);
    thermo.setState_TD(thermo.temperature(), density);
    sol->kinetics()->getNetProductionRates(rates.data());
    for (int iVar = 0; iVar < 5; iVar++) rates[iVar] *= thermo.molecularWeight(iVar);
    return rates;
  };

  const passivedouble delta = 1e-5;
  for (int jVar = 0; jVar < 4; jVar++) {
    const auto plus = source(jVar, delta), minus = source(jVar, -delta);
    for (int iVar = 0; iVar < 4; iVar++) {
      CAPTURE(iVar, jVar);
      const passivedouble slope = (plus[iVar] - minus[iVar]) / (2 * delta * density);
      CHECK(slope != 0.0);
      CHECK(SU2_TYPE::GetValue(block[iVar * 4 + jVar]) == Approx(slope).epsilon(1e-4));
    }
  }

  /*--- Below CANTERA_DC_MIN_TEMP the block is zero. ---*/

  fluid.SetTDState_T(400.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  CHECK(fluid.GetChemicalSourceJacobianBlock()[0] == 0.0);
}
#endif
