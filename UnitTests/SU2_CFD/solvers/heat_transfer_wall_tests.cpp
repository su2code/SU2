/*!
 * \file heat_transfer_wall_tests.cpp
 * \brief Walls with a heat transfer coefficient.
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
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/integration/CIntegration.hpp"

/*--- The heat flux of the wall is h (T_infinity - T), with the temperature T of the wall node. Its derivatives are
 * compared with finite differences of the residual. ---*/

TEST_CASE("Jacobian of heat transfer walls", "[HeatTransferWall]") {
  UnitQuadTestCase test;
  test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
  test.SetOption("MARKER_CUSTOM= (x_plus, z_plus, z_minus)");
  test.AddOption("MARKER_HEATTRANSFER= (x_minus, 1000.0, 500.0)");
  test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
  test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* solver = test.solver[FLOW_SOL];
  auto* geometry = test.geometry.get();
  auto* config = test.config.get();
  auto* nodes = solver->GetNodes();
  const auto nDim = geometry->GetnDim();
  const unsigned nVar = nDim + 2;

  unsigned short wall = 0;
  while (wall < config->GetnMarker_All() && config->GetMarker_All_TagBound(wall) != "x_minus") ++wall;

  /*--- Use the node in the middle of the wall, only one rank owns it. ---*/
  long wallPoint = -1;
  for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
    const auto* coord = geometry->nodes->GetCoord(iPoint);
    if (fabs(coord[0]) < 1e-6 && fabs(coord[1] - 0.5) < 1e-6 && fabs(coord[2] - 0.5) < 1e-6) wallPoint = iPoint;
  }
  const int owned = wallPoint >= 0;
  int owners = 0;
  SU2_MPI::Allreduce(&owned, &owners, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(owners == 1);

  const auto wallEnergyResidual = [&]() {
    solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
    solver->LinSysRes.SetValZero();
    solver->Jacobian.SetValZero();
    if (wall < config->GetnMarker_All()) solver->BC_HeatTransfer_Wall(geometry, config, wall);
    return owned ? SU2_TYPE::GetValue(solver->LinSysRes(wallPoint, nDim + 1)) : 0.0;
  };

  wallEnergyResidual();
  double jacobian[5] = {};
  if (owned) {
    const auto* row = &solver->Jacobian.GetBlock(wallPoint, wallPoint)[(nDim + 1) * nVar];
    for (auto iVar = 0u; iVar < nVar; ++iVar) jacobian[iVar] = SU2_TYPE::GetValue(row[iVar]);
  }

  for (auto iVar = 0u; iVar < nVar; ++iVar) {
    INFO("iVar = " << iVar);
    const double step = iVar == 0 ? 1e-4 : 1.0;
    double residual[2] = {};
    const su2double value = owned ? nodes->GetSolution(wallPoint, iVar) : su2double(0.0);
    for (const auto side : {0, 1}) {
      if (owned) nodes->SetSolution(wallPoint, iVar, value + (side ? step : -step));
      residual[side] = wallEnergyResidual();
    }
    if (owned) {
      nodes->SetSolution(wallPoint, iVar, value);
      const double derivative = (residual[1] - residual[0]) / (2 * step);
      CHECK(jacobian[iVar] == Approx(derivative).epsilon(1e-4).margin(1e-6));
    }
  }
}

namespace {

struct TestIntegration : public CIntegration {
  using CIntegration::Space_Integration;
};

/*--- Records the wall conditions that the space integration applies. ---*/
struct WallRecorder : public CSolver {
  int heatFlux = 0, heatTransfer = 0;
  CVariable* GetBaseClassPointerToNodes() override { return nullptr; }
  void BC_HeatFlux_Wall(CGeometry*, CSolver**, CNumerics*, CNumerics*, CConfig*, unsigned short) override {
    ++heatFlux;
  }
  void BC_HeatTransfer_Wall(const CGeometry*, const CConfig*, const unsigned short) override { ++heatTransfer; }
};

}  // namespace

TEST_CASE("Turbulence, transition, and species have a condition on heat transfer walls", "[HeatTransferWall]") {
  UnitQuadTestCase test;
  test.SetOption("MARKER_HEATFLUX= (NONE)");
  test.SetOption("MARKER_CUSTOM= (x_plus, y_minus, y_plus, z_plus, z_minus)");
  test.AddOption("MARKER_HEATTRANSFER= (x_minus, 1000.0, 500.0)");
  test.InitConfig();
  test.InitGeometry(true);
  test.config->SetGlobalParam(MAIN_SOLVER::NAVIER_STOKES, RUNTIME_FLOW_SYS);

  /*--- Not all the ranks have a part of the wall. ---*/
  int walls = 0, globalWalls = 0;
  for (auto iMarker = 0u; iMarker < test.config->GetnMarker_All(); ++iMarker)
    walls += test.config->GetMarker_All_KindBC(iMarker) == HEAT_TRANSFER;
  SU2_MPI::Allreduce(&walls, &globalWalls, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalWalls > 0);

  WallRecorder solver;
  CSolver* solvers[MAX_SOLS] = {};
  for (auto& s : solvers) s = &solver;
  std::vector<CNumerics*> numerics(MAX_TERMS * omp_get_max_threads(), nullptr);

  for (const auto system : {RUNTIME_FLOW_SYS, RUNTIME_TURB_SYS, RUNTIME_TRANS_SYS, RUNTIME_SPECIES_SYS}) {
    INFO("system = " << system);
    solver.heatFlux = solver.heatTransfer = 0;
    TestIntegration().Space_Integration(test.geometry.get(), solvers, numerics.data(), test.config.get(), MESH_0, 0,
                                        system);
    CHECK(solver.heatFlux == (system == RUNTIME_FLOW_SYS ? 0 : walls));
    CHECK(solver.heatTransfer == (system == RUNTIME_FLOW_SYS ? walls : 0));
  }
}
