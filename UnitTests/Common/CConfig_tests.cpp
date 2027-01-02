/*!
 * \file CConfig_tests.cpp
 * \brief Unit tests for option defaults that depend on other options.
 * \author SU2 Contributors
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
#include <sstream>
#include <string>
#include "../../Common/include/CConfig.hpp"

namespace {

/*--- Minimal incompressible case on a box mesh, the options under test are appended to it. ---*/
const std::string base_options =
    "SOLVER= INC_NAVIER_STOKES\n"
    "MESH_FORMAT= BOX\n"
    "MESH_BOX_SIZE= 5,5,5\n"
    "MESH_BOX_LENGTH= 1,1,1\n"
    "MESH_BOX_OFFSET= 0,0,0\n"
    "MARKER_HEATFLUX= (y_minus, 0.0, y_plus, 0.0)\n"
    "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)\n"
    "INC_DENSITY_INIT= 1.1766\n"
    "INC_TEMPERATURE_INIT= 300.0\n"
    "VISCOSITY_MODEL= CONSTANT_VISCOSITY\n";

INIT_OPTION_INC GetInitOptionInc(const std::string& options) {
  std::stringstream ss(base_options + options);
  auto* orig_buf = std::cout.rdbuf(nullptr);
  CConfig config(ss, SU2_COMPONENT::SU2_CFD, false);
  std::cout.rdbuf(orig_buf);
  return config.GetKind_InitOption_Inc();
}

const std::string ideal_gas_options =
    "INC_DENSITY_MODEL= VARIABLE\n"
    "INC_ENERGY_EQUATION= YES\n"
    "FLUID_MODEL= INC_IDEAL_GAS\n";

const std::string mixture_options =
    "INC_DENSITY_MODEL= VARIABLE\n"
    "INC_ENERGY_EQUATION= YES\n"
    "FLUID_MODEL= FLUID_MIXTURE\n"
    "KIND_SCALAR_MODEL= SPECIES_TRANSPORT\n"
    "SPECIES_INIT= 1.0\n"
    "MOLECULAR_WEIGHT= 28.96, 16.043\n"
    "SPECIFIC_HEAT_CP= 1009.39, 2225.0\n"
    "MARKER_SPECIES_STRONG_BC= (x_minus)\n"
    "MU_CONSTANT= 1.8551e-05, 1.1e-05\n"
    "PRANDTL_LAM= 0.72, 0.72\n"
    "PRANDTL_TURB= 0.9, 0.9\n"
    "DIFFUSIVITY_CONSTANT= 1.0e-05\n";

/*--- Solid heat conduction on a rectangle mesh, used by the HEAT_SOURCE check. ---*/
const std::string heat_equation_options =
    "SOLVER= HEAT_EQUATION\n"
    "INC_NONDIM= DIMENSIONAL\n"
    "MESH_FORMAT= RECTANGLE\n"
    "MESH_BOX_SIZE= 5,5,0\n"
    "MESH_BOX_LENGTH= 1,1,0\n"
    "MARKER_ISOTHERMAL= (x_minus, 300.0, x_plus, 300.0)\n"
    "MARKER_HEATFLUX= (y_minus, 0.0, y_plus, 0.0)\n";

/*--- The incompressible case above with a heat transfer wall instead of the upper heat flux wall. ---*/
std::string HeatTransferWallOptions() {
  auto options = base_options;
  const std::string wall = ", y_plus, 0.0";
  options.erase(options.find(wall), wall.size());
  return options + "MARKER_HEATTRANSFER= (y_plus, 10.0, 300.0)\n";
}

/*--- Builds a config with the output left on, so that the message of SU2_MPI::Error reaches the runner. ---*/
void BuildConfig(const std::string& options) {
  std::stringstream ss(options);
  CConfig config(ss, SU2_COMPONENT::SU2_CFD, false);
}

}  // namespace

/*--- Hidden tests, SU2_MPI::Error aborts the process. check_config_errors.py runs each one on its own and checks
 * that it fails with the expected message. ---*/

TEST_CASE("HEAT_SOURCE options are rejected", "[.HeatSourceRemoved]") {
  BuildConfig(heat_equation_options + "HEAT_SOURCE= YES\n");
  /*--- Returning is a successful exit, which check_config_errors.py treats as a failure. ---*/
  SUCCEED("HEAT_SOURCE was not rejected");
}

TEST_CASE("HEAT_SOURCE options are rejected with a radiation model", "[.HeatSourceRemovedRadiation]") {
  BuildConfig(base_options + ideal_gas_options + "RADIATION_MODEL= P1\nHEAT_SOURCE_VAL= 1e6\n");
  SUCCEED("HEAT_SOURCE_VAL was not rejected");
}

TEST_CASE("MARKER_OUTLET_BACKFLOW rejects a negative total temperature", "[.OutletBackflowNegativeTemperature]") {
  BuildConfig(
      "SOLVER= EULER\nMESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= 5,5,0\nMESH_BOX_LENGTH= 1,1,0\n"
      "MARKER_EULER= (x_minus, y_minus, y_plus)\nMARKER_OUTLET= (x_plus, 101325)\n"
      "MARKER_OUTLET_BACKFLOW= (x_plus, -1, 0, 0, 0, 0)\n");
  SUCCEED("A negative MARKER_OUTLET_BACKFLOW total temperature was not rejected");
}

TEST_CASE("NEMO Navier Stokes discrete adjoint is rejected", "[.NemoNavierStokesDiscreteAdjoint]") {
  BuildConfig(
      "SOLVER= NEMO_NAVIER_STOKES\n"
      "MATH_PROBLEM= DISCRETE_ADJOINT\n"
      "GAS_MODEL= AIR-5\n"
      "GAS_COMPOSITION= (0.77, 0.23, 0.0, 0.0, 0.0)\n"
      "FLUID_MODEL= SU2_NONEQ\n"
      "MESH_FORMAT= BOX\n"
      "MESH_BOX_SIZE= 4,4,4\n"
      "MESH_BOX_LENGTH= 1,1,1\n"
      "MESH_BOX_OFFSET= 0,0,0\n");
  SUCCEED("NEMO_NAVIER_STOKES with MATH_PROBLEM= DISCRETE_ADJOINT was not rejected");
}

/*--- RESTART_TURB_CONVERSION is rejected where the conversion would be wrong. Adjoint runs, the default of AD builds,
      never convert. ---*/
const std::string rans_conversion_options =
    "SOLVER= RANS\n"
    "MATH_PROBLEM= DIRECT\n"
    "MESH_FORMAT= BOX\n"
    "MESH_BOX_SIZE= 5,5,5\n"
    "MESH_BOX_LENGTH= 1,1,1\n"
    "MESH_BOX_OFFSET= 0,0,0\n"
    "MARKER_HEATFLUX= (y_minus, 0.0, y_plus, 0.0)\n"
    "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)\n"
    "REYNOLDS_NUMBER= 1e6\n"
    "RESTART_TURB_CONVERSION= YES\n";
const std::string deform_options = "KIND_TURB_MODEL= SST\nDEFORM_MESH= YES\nMARKER_DEFORM_MESH= (y_minus)\n";
const std::string rough_options = "KIND_TURB_MODEL= SA\nWALL_ROUGHNESS= (y_minus, 1e-5)\n";

TEST_CASE("RESTART_TURB_CONVERSION is rejected with species transport", "[.TurbConversionSpecies]") {
  auto inc_rans_options = base_options;
  inc_rans_options.replace(inc_rans_options.find("INC_NAVIER_STOKES"), 17, "INC_RANS");
  BuildConfig(inc_rans_options + mixture_options +
              "MATH_PROBLEM= DIRECT\nKIND_TURB_MODEL= SST\nRESTART_SOL= YES\nRESTART_TURB_CONVERSION= YES\n");
  SUCCEED("RESTART_TURB_CONVERSION was not rejected");
}

TEST_CASE("RESTART_TURB_CONVERSION is rejected with mesh deformation", "[.TurbConversionDeform]") {
  BuildConfig(rans_conversion_options + deform_options + "RESTART_SOL= YES\n");
  SUCCEED("RESTART_TURB_CONVERSION was not rejected");
}

TEST_CASE("RESTART_TURB_CONVERSION is rejected with SA and rough walls", "[.TurbConversionRough]") {
  BuildConfig(rans_conversion_options + rough_options + "RESTART_SOL= YES\n");
  SUCCEED("RESTART_TURB_CONVERSION was not rejected");
}

TEST_CASE("RESTART_TURB_CONVERSION without a restart is not rejected", "[Config]") {
  /*--- The option has no effect then, so the settings rejected above are accepted with a warning. ---*/
  for (const auto& model : {rough_options, deform_options}) {
    INFO(model);
    std::stringstream ss(rans_conversion_options + model + "RESTART_SOL= NO\n");
    std::ostringstream output;
    auto* orig_buf = std::cout.rdbuf(output.rdbuf());
    CConfig config(ss, SU2_COMPONENT::SU2_CFD, false);
    std::cout.rdbuf(orig_buf);
    CHECK(config.GetRestart_Turb_Conversion());
    CHECK_FALSE(config.GetRestart());
    if (SU2_MPI::GetRank() == MASTER_NODE)
      CHECK(output.str().find("RESTART_TURB_CONVERSION has no effect") != std::string::npos);
  }
}

TEST_CASE("Heat transfer walls are rejected with radiation", "[.HeatTransferWallRadiation]") {
  BuildConfig(HeatTransferWallOptions() + ideal_gas_options + "RADIATION_MODEL= P1\n");
  SUCCEED("MARKER_HEATTRANSFER with RADIATION_MODEL was not rejected");
}

TEST_CASE("Heat transfer walls are rejected with weakly coupled heat", "[.HeatTransferWallWeaklyCoupledHeat]") {
  BuildConfig(HeatTransferWallOptions() + "WEAKLY_COUPLED_HEAT_EQUATION= YES\n");
  SUCCEED("MARKER_HEATTRANSFER with WEAKLY_COUPLED_HEAT_EQUATION was not rejected");
}

TEST_CASE("Heat transfer walls are rejected by the pressure-based solver", "[.HeatTransferWallPressureBased]") {
  /*--- AD builds solve the discrete adjoint by default, which this solver rejects first. ---*/
  BuildConfig(HeatTransferWallOptions() + "MATH_PROBLEM= DIRECT\nKIND_INCOMP_SYSTEM= PRESSURE_BASED\n");
  SUCCEED("MARKER_HEATTRANSFER with KIND_INCOMP_SYSTEM= PRESSURE_BASED was not rejected");
}

TEST_CASE("Cantera combustion rejects the flame front ignition", "[.CanteraFlameFront]") {
  BuildConfig(base_options +
              "INC_DENSITY_MODEL= VARIABLE\nFLUID_MODEL= FLUID_CANTERA\nCANTERA_COMBUSTION= YES\n"
              "KIND_SCALAR_MODEL= SPECIES_TRANSPORT\nSPECIES_INIT= 1.0\nFLAME_INIT_METHOD= FLAME_FRONT\n");
  SUCCEED("FLAME_FRONT was not rejected");
}

TEST_CASE("Cantera spark requires the energy equation", "[.CanteraSparkNoEnergy]") {
  BuildConfig(base_options +
              "INC_DENSITY_MODEL= VARIABLE\nFLUID_MODEL= FLUID_CANTERA\nCANTERA_COMBUSTION= YES\n"
              "KIND_SCALAR_MODEL= SPECIES_TRANSPORT\nSPECIES_INIT= 1.0\nFLAME_INIT_METHOD= SPARK\n");
  SUCCEED("The spark without energy equation was not rejected");
}

TEST_CASE("Iteration counter of the spark ignition", "[Config]") {
  auto ignition_iter = [](const std::string& options) {
    std::stringstream ss(base_options + "MATH_PROBLEM= DIRECT\n" + options);
    auto* orig_buf = std::cout.rdbuf(nullptr);
    CConfig config(ss, SU2_COMPONENT::SU2_CFD, false);
    std::cout.rdbuf(orig_buf);
    config.SetTimeIter(1);
    config.SetOuterIter(2);
    config.SetInnerIter(3);
    return config.GetIgnitionIter();
  };
  const std::string unsteady =
      "TIME_DOMAIN= YES\nTIME_MARCHING= DUAL_TIME_STEPPING-1ST_ORDER\nTIME_STEP= 0.1\nTIME_ITER= 10\n";
  CHECK(ignition_iter(unsteady) == 1);
  CHECK(ignition_iter(unsteady + "MULTIZONE= YES\n") == 1);
  CHECK(ignition_iter("MULTIZONE= YES\n") == 2);
  CHECK(ignition_iter("") == 3);
}

TEST_CASE("INIT_OPTION_INC defaults", "[Config]") {
  /*--- Without the option each fluid model keeps the density it used before INIT_OPTION_INC existed. ---*/

  CHECK(GetInitOptionInc(ideal_gas_options) == INIT_OPTION_INC::DENSITY_INIT);
  CHECK(GetInitOptionInc(mixture_options) == INIT_OPTION_INC::OPERATING_PRESSURE);
  CHECK(GetInitOptionInc("INC_DENSITY_MODEL= CONSTANT\n") == INIT_OPTION_INC::DENSITY_INIT);

  /*--- An explicit setting overrides the default. ---*/

  CHECK(GetInitOptionInc(ideal_gas_options + "INIT_OPTION_INC= OPERATING_PRESSURE\n") ==
        INIT_OPTION_INC::OPERATING_PRESSURE);
  CHECK(GetInitOptionInc(ideal_gas_options + "INIT_OPTION_INC= DENSITY_INIT\n") == INIT_OPTION_INC::DENSITY_INIT);
}

TEST_CASE("Supported multigrid levels are retained", "[Config][MultigridLimits]") {
  for (const auto levels : {0, 10}) {
    std::stringstream options(base_options + "MGLEVEL= " + std::to_string(levels) + "\n");
    CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
    CHECK(config.GetnMGLevels() == levels);
  }
}

TEST_CASE("Excessive multigrid levels are rejected", "[.MultigridLimitError]") {
  std::stringstream options(base_options + "MGLEVEL= 11\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
  FAIL("An unsupported multigrid hierarchy was accepted.");
}

TEST_CASE("Streamwise periodic Rotation support", "[.StreamwisePeriodicSupportRotation]") {
  auto base = base_options;
  const std::string custom = "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)";
  base.replace(base.find(custom), custom.size(), "MARKER_CUSTOM= (z_minus)\nMARKER_SYM= (z_plus)");
  std::stringstream options(base +
                            "INC_NONDIM= DIMENSIONAL\nKIND_STREAMWISE_PERIODIC= PRESSURE_DROP\n"
                            "INC_ENERGY_EQUATION= YES\nSTREAMWISE_PERIODIC_TEMPERATURE= YES\n"
                            "MARKER_PERIODIC= (x_minus,x_plus, 0,0,0, 90,0,0, 1,0,0)\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
}

TEST_CASE("Streamwise periodic TinyRotation support", "[.StreamwisePeriodicSupportTinyRotation]") {
  auto base = base_options;
  const std::string custom = "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)";
  base.replace(base.find(custom), custom.size(), "MARKER_CUSTOM= (z_minus)\nMARKER_SYM= (z_plus)");
  std::stringstream options(base +
                            "INC_NONDIM= DIMENSIONAL\nKIND_STREAMWISE_PERIODIC= PRESSURE_DROP\n"
                            "INC_ENERGY_EQUATION= YES\nSTREAMWISE_PERIODIC_TEMPERATURE= YES\n"
                            "MARKER_PERIODIC= (x_minus,x_plus, 0,0,0, 1e-12,0,0, 1,0,0)\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
}

TEST_CASE("Streamwise periodic Zero support", "[.StreamwisePeriodicSupportZero]") {
  auto base = base_options;
  const std::string custom = "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)";
  base.replace(base.find(custom), custom.size(), "MARKER_CUSTOM= (z_minus)\nMARKER_SYM= (z_plus)");
  std::stringstream options(base +
                            "INC_NONDIM= DIMENSIONAL\nKIND_STREAMWISE_PERIODIC= PRESSURE_DROP\n"
                            "INC_ENERGY_EQUATION= YES\nSTREAMWISE_PERIODIC_TEMPERATURE= YES\n"
                            "MARKER_PERIODIC= (x_minus,x_plus, 0,0,0, 0,0,0, 0,0,0)\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
}

TEST_CASE("Streamwise periodic Convection support", "[.StreamwisePeriodicSupportConvection]") {
  auto base = base_options;
  const std::string custom = "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)";
  base.replace(base.find(custom), custom.size(), "MARKER_CUSTOM= (z_minus)");
  std::stringstream options(
      base +
      "INC_NONDIM= DIMENSIONAL\nKIND_STREAMWISE_PERIODIC= PRESSURE_DROP\n"
      "INC_ENERGY_EQUATION= YES\nSTREAMWISE_PERIODIC_TEMPERATURE= YES\n"
      "MARKER_PERIODIC= (x_minus,x_plus, 0,0,0, 0,0,0, 1,0,0)\nMARKER_HEATTRANSFER= (z_plus,1,300)\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
}

TEST_CASE("Streamwise periodic CHT support", "[.StreamwisePeriodicSupportCHT]") {
  auto base = base_options;
  const std::string custom = "MARKER_CUSTOM= (x_minus, x_plus, z_plus, z_minus)";
  base.replace(base.find(custom), custom.size(), "MARKER_CUSTOM= (z_minus)");
  std::stringstream options(base +
                            "INC_NONDIM= DIMENSIONAL\nKIND_STREAMWISE_PERIODIC= PRESSURE_DROP\n"
                            "INC_ENERGY_EQUATION= YES\nSTREAMWISE_PERIODIC_TEMPERATURE= YES\n"
                            "MARKER_PERIODIC= (x_minus,x_plus, 0,0,0, 0,0,0, 1,0,0)\nMARKER_CHT_INTERFACE= (z_plus)\n");
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
}

TEST_CASE("HLLC and AUSM SLAU Jacobian options are independent", "[Config][HLLCOptions]") {
  for (const auto accurate : {false, true}) {
    for (const auto exactHLLC : {false, true}) {
      std::stringstream options(base_options + "USE_ACCURATE_FLUX_JACOBIANS= " + (accurate ? "YES" : "NO") +
                                "\nUSE_EXACT_HLLC_JACOBIANS= " + (exactHLLC ? "YES" : "NO") + "\n");
      CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
      CHECK(config.GetUse_Accurate_Jacobians() == accurate);
      CHECK(config.GetUse_Exact_HLLC_Jacobians() == exactHLLC);
    }
  }
  std::stringstream options(base_options);
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
  CHECK_FALSE(config.GetUse_Accurate_Jacobians());
  CHECK_FALSE(config.GetUse_Exact_HLLC_Jacobians());
}
