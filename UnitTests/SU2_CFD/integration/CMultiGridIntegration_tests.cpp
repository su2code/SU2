/*!
 * \file CMultiGridIntegration_tests.cpp
 * \brief Unit tests for the multigrid integration.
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
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include "../../../SU2_CFD/include/drivers/CSinglezoneDriver.hpp"

namespace {
using State = std::vector<passivedouble>;
using Matrix = std::vector<State>;

/*--- Fine grid solution after one iteration of a Mach 3 flow that starts against a wall. With the explicit scheme only
 the multigrid correction uses MAX_UPDATE_FLOW. ---*/
Matrix OneIteration(const std::string& options, int mgLevel, const std::string& maxUpdate) {
  /*--- One file name for all ranks, different from the names of other runs in the same folder. ---*/
  unsigned long id = SU2_MPI::GetRank() == MASTER_NODE ? std::random_device{}() : 0;
  SU2_MPI::Bcast(&id, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
  const std::string base = "multigrid_correction_" + std::to_string(id);
  std::string cfg = base + ".cfg";
  if (SU2_MPI::GetRank() == MASTER_NODE) {
    std::ofstream(cfg) << options << "MACH_NUMBER= 3.0\nMESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= 9, 9, 0\n"
                       << "MARKER_EULER= (x_plus)\nMARKER_FAR= (x_minus, y_minus, y_plus)\n"
                       << "MUSCL_FLOW= NO\nTIME_DISCRE_FLOW= EULER_EXPLICIT\nCFL_NUMBER= 0.17\nITER= 1\n"
                       << "MGLEVEL= " << mgLevel << "\nMG_MIN_MESHSIZE= 1\nMG_CFL_SCALING= 1.0\nMG_PRE_SMOOTH= (1, 2)\n"
                       << "MG_SMOOTH_EARLY_EXIT= NO\nMG_DAMP_RESTRICTION= 1.0\nMG_DAMP_PROLONGATION= 1.0\n"
                       << "MAX_UPDATE_FLOW= " << maxUpdate << "\nOUTPUT_FILES= (NONE)\nCONV_FILENAME= " << base << "\n";
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  Matrix solution;
  auto* coutBuffer = std::cout.rdbuf(nullptr);
  {
    CSinglezoneDriver driver(&cfg[0], 1, SU2_MPI::GetComm());
    driver.Preprocess(0);
    driver.Run();
    const auto view = driver.Solution(FLOW_SOL);
    for (auto iPoint = 0ul; iPoint < driver.GetNumberNodes() - driver.GetNumberHaloNodes(); ++iPoint)
      solution.push_back(view.Get(iPoint));
    driver.Finalize();
  }
  std::cout.rdbuf(coutBuffer);

  if (SU2_MPI::GetRank() == MASTER_NODE) {
    std::remove(cfg.c_str());
    std::remove((base + ".csv").c_str());
  }
  return solution;
}

/*--- The correction is the difference between an iteration with and one without multigrid. It must be scaled down to
 MAX_UPDATE_FLOW where the limited quantities change by more, and kept elsewhere. ---*/
template <class RelativeChange>
void CheckCorrection(const std::string& options, const RelativeChange& relativeChange) {
  const passivedouble limit = 0.2;
  const auto smoothed = OneIteration(options, 0, "0.2");
  const auto unlimited = OneIteration(options, 1, "1e6");
  const auto limited = OneIteration(options, 1, "0.2");
  REQUIRE(unlimited.size() == smoothed.size());
  REQUIRE(limited.size() == smoothed.size());

  unsigned long nLimited = 0, nKept = 0;
  for (auto iPoint = 0ul; iPoint < smoothed.size(); ++iPoint) {
    const auto& U = smoothed[iPoint];
    const passivedouble change = relativeChange(U, unlimited[iPoint]);
    const passivedouble factor = change > limit ? limit / change : 1.0;
    nLimited += change > limit;
    nKept += change > 0.01 * limit && change < limit;
    CAPTURE(iPoint, change);
    for (auto iVar = 0ul; iVar < U.size(); ++iVar) {
      CAPTURE(iVar);
      CHECK(limited[iPoint][iVar] ==
            Approx(U[iVar] + factor * (unlimited[iPoint][iVar] - U[iVar])).epsilon(1e-8).margin(1e-10));
    }
  }
  CHECK(nLimited > 0);
  CHECK(nKept > 0);
}
}  // namespace

TEST_CASE("The multigrid correction respects MAX_UPDATE_FLOW", "[Multigrid][UnderRelaxation]") {
  /*--- Density and internal energy, rho e = rho E - |rho u|^2 / (2 rho), are limited. ---*/
  CheckCorrection("SOLVER= EULER\nCONV_NUM_METHOD_FLOW= ROE\n", [](const State& a, const State& b) {
    const auto e = [](const State& U) { return U[3] - 0.5 * (U[1] * U[1] + U[2] * U[2]) / U[0]; };
    return std::max(std::abs(b[0] - a[0]) / a[0], std::abs(e(b) - e(a)) / e(a));
  });
}

TEST_CASE("The multigrid correction respects MAX_UPDATE_FLOW for NEMO", "[Multigrid][NEMO][UnderRelaxation]") {
  /*--- The sum of the species density changes and the total energy are limited. Variables: 5 species densities, 2
   momentum components, total and vibrational energy. ---*/
  CheckCorrection(
      "SOLVER= NEMO_EULER\nCONV_NUM_METHOD_FLOW= AUSM\nFLUID_MODEL= SU2_NONEQ\nGAS_MODEL= AIR-5\n"
      "GAS_COMPOSITION= (0.77, 0.23, 0.0, 0.0, 0.0)\nFREESTREAM_PRESSURE= 1000.0\nFREESTREAM_TEMPERATURE= 300.0\n"
      "FREESTREAM_TEMPERATURE_VE= 300.0\n",
      [](const State& a, const State& b) {
        passivedouble rho = 0.0, change = 0.0;
        for (auto iSpecies = 0ul; iSpecies < 5; ++iSpecies) {
          rho += a[iSpecies];
          change += std::abs(b[iSpecies] - a[iSpecies]);
        }
        return std::max(change / rho, std::abs(b[7] - a[7]) / std::abs(a[7]));
      });
}
