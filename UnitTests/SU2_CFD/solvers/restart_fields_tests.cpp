/*!
 * \file restart_fields_tests.cpp
 * \brief Unit tests for header-name-based restart loading and shared restart field definitions.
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
#include <cstdio>
#include <fstream>
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/solvers/CRestartFields.hpp"
#include "../../../SU2_CFD/include/solvers/CSolver.hpp"

TEST_CASE("Restart field name normalization and column lookup", "[RestartFields]") {
  CHECK(CSolver::NormalizeRestartFieldName(" \"Density\" ") == "Density");
  CHECK(CSolver::NormalizeRestartFieldName("Momentum_x") == "Momentum_x");
  CHECK(CSolver::NormalizeRestartFieldName("  \" Nu_Tilde \" ") == "Nu_Tilde");

  UnitQuadTestCase tc;
  tc.InitConfig();
  tc.InitGeometry();
  tc.InitSolver();
  auto* solver = tc.solver[FLOW_SOL];
  const auto nPt = tc.geometry->GetnPointDomain();

  const std::string csvPath = "test_restart_lookup.csv";
  {
    std::ofstream out(csvPath);
    out << "\"PointID\",\"Energy\",\"x\",\"Momentum_y\",\"Density\",\"Momentum_x\",\"y\",\"z\",\"Momentum_z\"\n";
    for (unsigned long i = 0; i < nPt; ++i) {
      out << i << "," << (10.0 + i) << ",0.0," << (2.0 + i) << "," << (1.0 + i) << "," << (3.0 + i)
          << ",0.0,0.0," << (4.0 + i) << "\n";
    }
  }

  solver->Read_SU2_Restart_ASCII(tc.geometry.get(), tc.config.get(), csvPath);
  std::remove(csvPath.c_str());

  CHECK(solver->FindRestartFieldIndex("PointID") == -1);
  CHECK(solver->FindRestartFieldIndex("Energy") == 0);
  CHECK(solver->FindRestartFieldIndex("x") == 1);
  CHECK(solver->FindRestartFieldIndex("Momentum_y") == 2);
  CHECK(solver->FindRestartFieldIndex("Density") == 3);
  CHECK(solver->FindRestartFieldIndex("Momentum_x") == 4);
  CHECK(solver->FindRestartFieldIndex("Momentum_z") == 7);
  CHECK(solver->FindRestartFieldIndex("Missing_Field") == -1);

  const auto flowHeaders = RestartFields::GetHeaders(RestartFields::GetFlowCompFields(3));
  const auto cols = solver->GetRestartFieldIndices(flowHeaders);
  REQUIRE(cols == std::vector<int>{3, 4, 2, 7, 0});

  solver->LoadRestartByFieldNames(tc.geometry.get(), csvPath, flowHeaders);
  for (unsigned long i = 0; i < nPt; ++i) {
    CHECK(solver->GetNodes()->GetSolution(i, 0) == Approx(1.0 + i));
    CHECK(solver->GetNodes()->GetSolution(i, 1) == Approx(3.0 + i));
    CHECK(solver->GetNodes()->GetSolution(i, 2) == Approx(2.0 + i));
    CHECK(solver->GetNodes()->GetSolution(i, 3) == Approx(4.0 + i));
    CHECK(solver->GetNodes()->GetSolution(i, 4) == Approx(10.0 + i));
  }
}

TEST_CASE("LoadRestartByFieldNames falls back to defaults for missing fields", "[RestartFields]") {
  UnitQuadTestCase tc;
  tc.InitConfig();
  tc.InitGeometry();
  tc.InitSolver();
  auto* solver = tc.solver[FLOW_SOL];
  const auto nPt = tc.geometry->GetnPointDomain();

  const std::string csvPath = "test_restart_missing.csv";
  {
    std::ofstream out(csvPath);
    out << "\"PointID\",\"x\",\"y\",\"z\",\"Extra\",\"Density\"\n";
    for (unsigned long i = 0; i < nPt; ++i) {
      out << i << ",0.0,0.0,0.0,99.0," << (2.5 + i) << "\n";
    }
  }

  solver->Read_SU2_Restart_ASCII(tc.geometry.get(), tc.config.get(), csvPath);
  std::remove(csvPath.c_str());

  const auto flowHeaders = RestartFields::GetHeaders(RestartFields::GetFlowCompFields(3));
  const std::vector<su2double> defaults = {1.0, 0.0, 0.0, 0.0, 42.0};
  solver->LoadRestartByFieldNames(tc.geometry.get(), csvPath, flowHeaders, defaults);

  for (unsigned long i = 0; i < nPt; ++i) {
    CHECK(solver->GetNodes()->GetSolution(i, 0) == Approx(2.5 + i));
    CHECK(solver->GetNodes()->GetSolution(i, 1) == Approx(0.0));
    CHECK(solver->GetNodes()->GetSolution(i, 4) == Approx(42.0));
  }
}

TEST_CASE("Centralized RestartFields definitions match solver layouts", "[RestartFields]") {
  const auto comp2d = RestartFields::GetHeaders(RestartFields::GetFlowCompFields(2));
  REQUIRE(comp2d == std::vector<std::string>{"Density", "Momentum_x", "Momentum_y", "Energy"});

  const auto comp3d = RestartFields::GetHeaders(RestartFields::GetFlowCompFields(3));
  REQUIRE(comp3d == std::vector<std::string>{"Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy"});

  UnitQuadTestCase tcSST;
  tcSST.SetOption("SOLVER= RANS");
  tcSST.AddOption("KIND_TURB_MODEL= SST");
  tcSST.InitConfig();
  const auto sstHeaders = RestartFields::GetHeaders(RestartFields::GetTurbFields(tcSST.config.get()));
  REQUIRE(sstHeaders == std::vector<std::string>{"Turb_Kin_Energy", "Omega"});

  UnitQuadTestCase tcSA;
  tcSA.SetOption("SOLVER= RANS");
  tcSA.AddOption("KIND_TURB_MODEL= SA");
  tcSA.InitConfig();
  const auto saHeaders = RestartFields::GetHeaders(RestartFields::GetTurbFields(tcSA.config.get()));
  REQUIRE(saHeaders == std::vector<std::string>{"Nu_Tilde"});
}
