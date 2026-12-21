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
TEST_CASE("Fluid_Cantera_SourceJacobian", "[Reacting_flow]") {
  /*--- Diagonal chemical source Jacobian of the one-step methane mechanism. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4.cfg", val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  const su2double temperature = 1800.0;
  su2double scalar[4] = {0.2226, 0.05, 0.0446, 0.05};
  fluid.SetTDState_T(temperature, scalar);
  fluid.ComputeChemicalSourceTerm();

  const su2double source_O2 = fluid.GetChemicalSourceTerm(0);
  const su2double source_CH4 = fluid.GetChemicalSourceTerm(2);
  CHECK(source_CH4 < 0.0);

  /*--- Reactants are consumed, so their Jacobian is negative; products have no sink. ---*/

  CHECK(fluid.GetChemicalSourceJacobian(0) < 0.0);
  CHECK(fluid.GetChemicalSourceJacobian(1) == 0.0);
  CHECK(fluid.GetChemicalSourceJacobian(2) < 0.0);
  CHECK(fluid.GetChemicalSourceJacobian(3) == 0.0);

  /*--- The rate is first order in CH4. The finite difference also contains the density change from moving N2
   *    into CH4, which the Jacobian (at fixed density) does not, hence the tolerance. ---*/

  const su2double delta = 1e-6;
  scalar[2] += delta;
  fluid.SetTDState_T(temperature, scalar);
  fluid.ComputeChemicalSourceTerm();
  const su2double slope_CH4 = (fluid.GetChemicalSourceTerm(2) - source_CH4) / delta;
  CHECK(fluid.GetChemicalSourceJacobian(2) * fluid.GetDensity() == Approx(slope_CH4).epsilon(0.1));
  CHECK(source_O2 < 0.0);

  /*--- Below CANTERA_DC_MIN_TEMP (500 K by default) the chemistry is skipped. ---*/

  scalar[2] -= delta;
  fluid.SetTDState_T(400.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  for (int iVar = 0; iVar < 4; iVar++) {
    CHECK(fluid.GetChemicalSourceTerm(iVar) == 0.0);
    CHECK(fluid.GetChemicalSourceJacobian(iVar) == 0.0);
  }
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
TEST_CASE("Fluid_Cantera_FullSourceJacobian", "[Reacting_flow]") {
  /*--- Species block of the one-step methane mechanism at constant enthalpy and density. The reference values
   *    agree with a finite difference of the source terms to 5e-7. ---*/

  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4_full_jacobian.cfg", val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  su2double scalar[4] = {0.2226, 0.05, 0.0446, 0.05};
  fluid.SetTDState_T(1800.0, scalar);
  fluid.ComputeChemicalSourceTerm();

  const su2double* block = fluid.GetChemicalSourceJacobianBlock();
  REQUIRE(block != nullptr);
  CHECK(block[0 * 4 + 0] == Approx(-20919.8170634154).epsilon(1e-6));
  CHECK(block[0 * 4 + 1] == Approx(-196057.4453072184).epsilon(1e-6));
  CHECK(block[1 * 4 + 2] == Approx(101791.2879050894).epsilon(1e-6));
  CHECK(block[2 * 4 + 2] == Approx(-45324.3861188274).epsilon(1e-6));
  CHECK(block[3 * 4 + 3] == Approx(102530.3342295213).epsilon(1e-6));

  /*--- Without an update the block is not available; below CANTERA_DC_MIN_TEMP it is zero. ---*/

  fluid.SetChemicalSourceJacobianUpdate(false);
  fluid.ComputeChemicalSourceTerm();
  CHECK(fluid.GetChemicalSourceJacobianBlock() == nullptr);
  fluid.SetTDState_T(400.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  REQUIRE(fluid.GetChemicalSourceJacobianBlock() != nullptr);
  CHECK(fluid.GetChemicalSourceJacobianBlock()[0] == 0.0);
  fluid.SetChemicalSourceJacobianUpdate(true);

  /*--- The diagonal model has no block. ---*/

  CConfig config_diag("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4.cfg", val_software, true);
  CFluidCantera fluid_diag(config_diag.GetPressure_Thermodynamic(), &config_diag);
  CHECK(fluid_diag.GetChemicalSourceJacobianBlock() == nullptr);
}
#endif
