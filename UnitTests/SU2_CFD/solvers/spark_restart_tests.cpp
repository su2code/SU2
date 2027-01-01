/*!
 * \file spark_restart_tests.cpp
 * \brief Spark ignition of Cantera combustion when restarting an unsteady case.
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

#ifdef HAVE_CANTERA
#include <cstdio>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include "../../UnitQuadTestCase.hpp"

TEST_CASE("Loading an unsteady restart does not apply the spark", "[Restart]") {
  /*--- The spark covers the mesh, either only at time iteration 0 or only at the restart iteration. ---*/
  const int restart_iter = 5;
  const int spark_iter = GENERATE(0, 5);
  CAPTURE(spark_iter);
  const std::string base = "spark_restart_" + std::to_string(SU2_MPI::GetSize());

  UnitQuadTestCase test;
  test.config_options =
      "SOLVER= INC_NAVIER_STOKES\nINC_NONDIM= DIMENSIONAL\nINC_DENSITY_MODEL= VARIABLE\n"
      "INC_ENERGY_EQUATION= YES\nINC_TEMPERATURE_INIT= 300\nINC_VELOCITY_INIT= (1,0,0)\n"
      "FLUID_MODEL= FLUID_CANTERA\nCONDUCTIVITY_MODEL= CANTERA\nVISCOSITY_MODEL= CANTERA\n"
      "DIFFUSIVITY_MODEL= CANTERA\nCANTERA_COMBUSTION= YES\nCANTERA_MECHANISM_FILE= one_step_ch4.yaml\n"
      "CANTERA_PHASE_NAME= ch4_one_step\nCANTERA_SPECIES_NAMES= O2, H2O, CH4, CO2, N2\n"
      "KIND_SCALAR_MODEL= SPECIES_TRANSPORT\nSPECIES_INIT= 0.222598, 0.0, 0.044642, 0.0\n"
      "CONV_NUM_METHOD_FLOW= FDS\nMESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= (5,5,5)\n"
      "MARKER_HEATFLUX= (y_minus,0,y_plus,0)\nMARKER_FAR= (x_minus,x_plus)\n"
      "TIME_DOMAIN= YES\nTIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER\nTIME_STEP= 0.1\nTIME_ITER= 10\n"
      "RESTART_SOL= YES\nREAD_BINARY_RESTART= NO\nFLAME_INIT_METHOD= SPARK\n";
  test.AddOption("RESTART_ITER= " + std::to_string(restart_iter));
  test.AddOption("SOLUTION_FILENAME= " + base);
  test.AddOption("SPARK_INIT= (0.5, 0.5, 0.0, 10.0, " + std::to_string(spark_iter) + ", 0)");
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* config = test.config.get();
  auto* geometry = test.geometry.get();
  auto* flow = test.solver[FLOW_SOL];
  /*--- UnitQuadTestCase owns only the flow solver. ---*/
  std::unique_ptr<CSolver> species(test.solver[SPECIES_SOL]);

  const passivedouble species_init[] = {0.222598, 0.0, 0.044642, 0.0};
  const passivedouble enthalpy_init = SU2_TYPE::GetValue(flow->GetNodes()->GetSolution(0, 3));
  auto file_enthalpy = [&](int iter) { return enthalpy_init + 1000.0 * iter; };
  auto file_name = [&](int iter) { return base + "_0000" + std::to_string(iter) + ".csv"; };

  const bool master = SU2_MPI::GetRank() == MASTER_NODE;
  if (master) {
    for (const int iter : {restart_iter - 2, restart_iter - 1}) {
      std::ofstream file(file_name(iter));
      file.precision(16);
      file << "PointID,x,y,Pressure,Velocity_x,Velocity_y,Enthalpy";
      for (auto iVar = 0u; iVar < species->GetnVar(); ++iVar) file << ",Species_" << config->GetSpecies_Label(iVar);
      file << '\n';
      for (auto p = 0ul; p < geometry->GetGlobal_nPointDomain(); ++p) {
        file << p << ',' << (p % 5) * 0.25 << ',' << (p / 5) * 0.25 << ",0,1,0," << file_enthalpy(iter);
        for (const auto y : species_init) file << ',' << y;
        file << '\n';
      }
    }
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Same calls as in the driver: load the oldest file, then set the initial condition. ---*/
  flow->LoadRestart(&geometry, &test.solver, config, restart_iter - 2, true);
  species->LoadRestart(&geometry, &test.solver, config, restart_iter - 2, true);
  config->SetTimeIter(restart_iter);
  flow->SetInitialCondition(&geometry, &test.solver, config, restart_iter);
  species->SetInitialCondition(&geometry, &test.solver, config, restart_iter);

  auto* nodes = flow->GetNodes();
  for (auto p = 0ul; p < geometry->GetnPointDomain(); ++p) {
    CHECK(SU2_TYPE::GetValue(nodes->GetSolution(p, 3)) == Approx(file_enthalpy(restart_iter - 1)));
    CHECK(SU2_TYPE::GetValue(nodes->GetSolution_time_n(p)[3]) == Approx(file_enthalpy(restart_iter - 1)));
    CHECK(SU2_TYPE::GetValue(nodes->GetSolution_time_n1(p)[3]) == Approx(file_enthalpy(restart_iter - 2)));
    for (auto iVar = 0u; iVar < species->GetnVar(); ++iVar) {
      CHECK(SU2_TYPE::GetValue(species->GetNodes()->GetSolution_time_n(p)[iVar]) == Approx(species_init[iVar]));
    }
  }

  /*--- The first time step ignites the mixture only if the spark is active at the restart iteration. ---*/
  flow->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
  for (auto p = 0ul; p < geometry->GetnPointDomain(); ++p) {
    const bool ignited = SU2_TYPE::GetValue(nodes->GetTemperature(p)) > 900.0;
    CHECK(ignited == (spark_iter == restart_iter));
  }

  /*--- Points where the equilibrium fails are reported once, and only while the spark is active. ---*/
  auto spark_output = [&]() {
    for (auto p = 0ul; p < geometry->GetnPoint(); ++p) nodes->SetSolution(p, 3, 1e12);
    std::stringstream output;
    auto* orig_buf = std::cout.rdbuf(output.rdbuf());
    flow->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
    std::cout.rdbuf(orig_buf);
    return output.str();
  };
  const auto expected = "equilibrium failed at " + std::to_string(geometry->GetGlobal_nPointDomain()) + " points";
  const bool reported = spark_output().find(expected) != std::string::npos;
  CHECK(reported == (master && spark_iter == restart_iter));
  CHECK(spark_output().find("equilibrium failed") == std::string::npos);

  SU2_MPI::Barrier(SU2_MPI::GetComm());
  if (master) {
    for (const int iter : {restart_iter - 2, restart_iter - 1}) std::remove(file_name(iter).c_str());
  }
}
#endif
