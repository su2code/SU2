/*!
 * \file grid_velocity_restart_tests.cpp
 * \brief Grid velocities read from the restart files.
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
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#include <vector>
#include "../../../SU2_CFD/include/solvers/CBaselineSolver.hpp"
#include "../../UnitQuadTestCase.hpp"

namespace {
const std::vector<std::string> fields = {
    "x",      "y",        "z",        "Density", "Momentum_x",      "Momentum_y",      "Momentum_z",
    "Energy", "Nu_Tilde", "LM_gamma", "LM_Re_t", "Grid_Velocity_x", "Grid_Velocity_y", "Grid_Velocity_z"};

/*--- The mesh is the unit cube with 5 points per side. The grid velocity differs from point to point. ---*/
double GridVelocity(unsigned long iPoint, unsigned short iDim) { return 10.0 * (iDim + 1) + 0.01 * iPoint; }

std::vector<double> Row(unsigned long iPoint, const std::vector<double>& solution) {
  std::vector<double> row = {0.25 * (iPoint % 5), 0.25 * ((iPoint / 5) % 5), 0.25 * (iPoint / 25)};
  row.insert(row.end(), solution.begin(), solution.end());
  for (const auto other : {1e-4, 0.5, 600.0}) row.push_back(other);
  for (auto iDim = 0u; iDim < 3; ++iDim) row.push_back(GridVelocity(iPoint, iDim));
  return row;
}

void WriteBinary(const std::string& name, unsigned long nPoint, const std::vector<double>& solution) {
  std::ofstream file(name, std::ios::binary);
  const int header[] = {SU2_RESTART_MAGIC_NUMBER, static_cast<int>(fields.size()), static_cast<int>(nPoint),
                        static_cast<int>(sizeof(double)), 0};
  file.write(reinterpret_cast<const char*>(header), sizeof(header));
  for (const auto& field : fields) {
    char buffer[CGNS_STRING_SIZE] = {};
    std::copy(field.begin(), field.end(), buffer);
    file.write(buffer, sizeof(buffer));
  }
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    const auto row = Row(iPoint, solution);
    file.write(reinterpret_cast<const char*>(row.data()), row.size() * sizeof(double));
  }
}

void WriteASCII(const std::string& name, unsigned long nPoint, const std::vector<double>& solution) {
  std::ofstream file(name);
  file.precision(16);
  file << "\"PointID\"";
  for (const auto& field : fields) file << ",\"" << field << "\"";
  file << "\n";
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    file << iPoint;
    for (const auto value : Row(iPoint, solution)) file << ", " << value;
    file << "\n";
  }
}
}  // namespace

TEST_CASE("Grid velocities of a restart with a transition model", "[Restart]") {
  /*--- One file name for all ranks, different from the names of other runs in the same folder. ---*/
  unsigned long id = SU2_MPI::GetRank() == MASTER_NODE ? std::random_device{}() : 0;
  SU2_MPI::Bcast(&id, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
  const std::string base = "grid_velocity_restart_" + std::to_string(id);

  for (const bool binary : {true, false}) {
    INFO((binary ? "binary" : "ASCII") << " restart file");
    const std::string filename = base + (binary ? ".dat" : ".csv");

    UnitQuadTestCase test;
    test.SetOption("SOLVER= RANS");
    test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
    test.AddOption("KIND_TURB_MODEL= SA");
    test.AddOption("KIND_TRANS_MODEL= LM");
    test.AddOption("REYNOLDS_NUMBER= 1e6");
    test.AddOption("RESTART_SOL= YES");
    test.AddOption(std::string("READ_BINARY_RESTART= ") + (binary ? "YES" : "NO"));
    test.AddOption("SOLUTION_FILENAME= " + base);
    test.AddOption("MARKER_MOVING= ( y_minus )");
    test.AddOption("SURFACE_MOVEMENT= MOVING_WALL");
    test.AddOption("SURFACE_TRANSLATION_RATE= 1.0 0.0 0.0");
    test.InitConfig();
    test.InitGeometry(true);
    test.InitSolver();

    auto* solver = test.solver[FLOW_SOL];
    if (SU2_MPI::GetRank() == MASTER_NODE) {
      std::vector<double> solution;
      for (auto iVar = 0u; iVar < 5; ++iVar)
        solution.push_back(SU2_TYPE::GetValue(solver->GetNodes()->GetSolution(0, iVar)));
      const auto nPoint = test.geometry->GetGlobal_nPointDomain();
      if (binary)
        WriteBinary(filename, nPoint, solution);
      else
        WriteASCII(filename, nPoint, solution);
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());

    CGeometry* geometry[] = {test.geometry.get()};
    CSolver** solvers[] = {test.solver};
    auto* nodes = test.geometry->nodes;

    const auto checkGridVelocities = [&](CSolver& reader) {
      const su2double zero[3] = {0.0, 0.0, 0.0};
      for (auto iPoint = 0ul; iPoint < test.geometry->GetnPoint(); ++iPoint) nodes->SetGridVel(iPoint, zero);
      reader.LoadRestart(geometry, solvers, test.config.get(), 0, true);

      for (auto iPoint = 0ul; iPoint < test.geometry->GetnPoint(); ++iPoint) {
        for (auto iDim = 0u; iDim < 3; ++iDim) {
          CHECK(SU2_TYPE::GetValue(nodes->GetGridVel(iPoint)[iDim]) ==
                Approx(GridVelocity(nodes->GetGlobalIndex(iPoint), iDim)));
        }
      }
    };
    checkGridVelocities(*solver);

    /*--- SU2_SOL reads the same file with its own solver. ---*/
    test.config->SetiInst(INST_0);
    CBaselineSolver baselineSolver(test.geometry.get(), test.config.get());
    const auto names = baselineSolver.GetSolutionFields();
    REQUIRE(names.size() == fields.size() + 1);
    for (auto iField = 0ul; iField < fields.size(); ++iField) CHECK(names[iField + 1] == "\"" + fields[iField] + "\"");
    checkGridVelocities(baselineSolver);

    SU2_MPI::Barrier(SU2_MPI::GetComm());
    if (SU2_MPI::GetRank() == MASTER_NODE) std::remove(filename.c_str());
    delete test.solver[TURB_SOL];
    delete test.solver[TRANS_SOL];
  }
}
