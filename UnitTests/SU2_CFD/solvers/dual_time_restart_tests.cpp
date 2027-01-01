/*!
 * \file dual_time_restart_tests.cpp
 * \brief Restart of dual time cases with moving walls from binary files.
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
#include <string>
#include <vector>
#include "../../UnitQuadTestCase.hpp"

namespace {
/*--- The mesh is the unit cube with 5 points per side, each file stretches it by a different factor. ---*/
passivedouble FileCoord(int iter, unsigned long iPoint, unsigned short iDim) {
  const unsigned long index[] = {iPoint % 5, (iPoint / 5) % 5, iPoint / 25};
  return (1.0 + 0.1 * iter) * 0.25 * index[iDim];
}

void WriteBinaryRestart(const std::string& name, int iter, unsigned long nPoint, const std::vector<double>& solution) {
  const std::vector<std::string> fields = {"x",
                                           "y",
                                           "z",
                                           "Density",
                                           "Momentum_x",
                                           "Momentum_y",
                                           "Momentum_z",
                                           "Energy",
                                           "Grid_Velocity_x",
                                           "Grid_Velocity_y",
                                           "Grid_Velocity_z"};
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
    std::vector<double> row;
    for (auto iDim = 0u; iDim < 3; ++iDim) row.push_back(FileCoord(iter, iPoint, iDim));
    row.insert(row.end(), solution.begin(), solution.end());
    /*--- Files of older versions have the velocity of the moving wall as grid velocity. ---*/
    row.resize(fields.size(), 1.0);
    file.write(reinterpret_cast<const char*>(row.data()), row.size() * sizeof(double));
  }
}
}  // namespace

TEST_CASE("Dual time restart with a moving wall needs only binary files", "[Restart]") {
  const std::string base = "dual_time_restart_" + std::to_string(SU2_MPI::GetSize());
  const std::string file_n = base + "_00004.dat", file_n1 = base + "_00003.dat";

  UnitQuadTestCase test;
  test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
  test.AddOption("TIME_DOMAIN= YES");
  test.AddOption("TIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER");
  test.AddOption("TIME_STEP= 0.1");
  test.AddOption("TIME_ITER= 10");
  test.AddOption("RESTART_SOL= YES");
  test.AddOption("RESTART_ITER= 5");
  test.AddOption("READ_BINARY_RESTART= YES");
  test.AddOption("SOLUTION_FILENAME= " + base);
  test.AddOption("MARKER_MOVING= ( y_minus )");
  test.AddOption("SURFACE_MOVEMENT= MOVING_WALL");
  test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
  test.AddOption("SURFACE_TRANSLATION_RATE= 1.0 0.0 0.0");
  test.AddOption("SURFACE_ROTATION_RATE= 0.0 0.0 2.0");
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* solver = test.solver[FLOW_SOL];
  if (SU2_MPI::GetRank() == MASTER_NODE) {
    std::vector<double> solution;
    for (auto iVar = 0u; iVar < 5; ++iVar)
      solution.push_back(SU2_TYPE::GetValue(solver->GetNodes()->GetSolution(0, iVar)));
    const auto nPoint = test.geometry->GetGlobal_nPointDomain();
    WriteBinaryRestart(file_n, 4, nPoint, solution);
    WriteBinaryRestart(file_n1, 3, nPoint, solution);
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Same calls as in the driver: load the oldest file, then set the initial condition. ---*/
  CGeometry* geometry[] = {test.geometry.get()};
  CSolver** solvers[] = {test.solver};
  solver->LoadRestart(geometry, solvers, test.config.get(), 3, true);
  solver->SetInitialCondition(geometry, solvers, test.config.get(), 5);

  auto* nodes = test.geometry->nodes;
  for (auto iPoint = 0ul; iPoint < test.geometry->GetnPoint(); ++iPoint) {
    const auto iGlobal = nodes->GetGlobalIndex(iPoint);
    for (auto iDim = 0u; iDim < 3; ++iDim) {
      CHECK(SU2_TYPE::GetValue(nodes->GetCoord_n(iPoint)[iDim]) == Approx(FileCoord(4, iGlobal, iDim)));
      CHECK(SU2_TYPE::GetValue(nodes->GetCoord_n1(iPoint)[iDim]) == Approx(FileCoord(3, iGlobal, iDim)));
      /*--- Only the wall moves, not the mesh. ---*/
      CHECK(SU2_TYPE::GetValue(nodes->GetGridVel(iPoint)[iDim]) == 0.0);
    }
    /*--- The velocity of the wall belongs to the coordinates of the last file. ---*/
    if (FileCoord(0, iGlobal, 1) > 0.0) continue;
    CHECK(SU2_TYPE::GetValue(nodes->GetWallVel(iPoint)[0]) == Approx(1.0));
    CHECK(SU2_TYPE::GetValue(nodes->GetWallVel(iPoint)[1]) == Approx(2.0 * FileCoord(4, iGlobal, 0)));
  }

  SU2_MPI::Barrier(SU2_MPI::GetComm());
  if (SU2_MPI::GetRank() == MASTER_NODE) {
    std::remove(file_n.c_str());
    std::remove(file_n1.c_str());
  }
}
