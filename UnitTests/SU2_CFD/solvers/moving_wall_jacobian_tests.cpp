/*!
 * \file moving_wall_jacobian_tests.cpp
 * \brief Jacobian of the energy equation on moving no-slip walls.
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
#include <string>
#include "../../UnitQuadTestCase.hpp"

/*--- The wall adds the work of the pressure and of the shear stress on the wall velocity to the energy equation.
 * The derivatives of this work are compared with finite differences of the residual. ---*/

TEST_CASE("Jacobian of the work on moving no-slip walls", "[MovingWall]") {
  for (const auto nDim : {2u, 3u}) {
    INFO("nDim = " << nDim);
    const std::string other = nDim == 2 ? "(x_plus, y_minus, y_plus)" : "(x_plus, y_minus, y_plus, z_minus, z_plus)";

    UnitQuadTestCase test;
    test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
    test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
    test.SetOption("MARKER_HEATFLUX= (x_minus, 0.0)");
    test.SetOption("MARKER_CUSTOM= " + other);
    test.SetOption("VISCOSITY_MODEL= CONSTANT_VISCOSITY");
    test.AddOption("MU_CONSTANT= 1.0");
    test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
    test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
    test.AddOption("GRID_MOVEMENT= STEADY_TRANSLATION");
    test.AddOption("TRANSLATION_RATE= 0.0 0.0 0.0");
    test.InitConfig();
    test.InitGeometry(true);
    test.InitSolver();

    auto* solver = test.solver[FLOW_SOL];
    auto* geometry = test.geometry.get();
    auto* config = test.config.get();
    auto* nodes = solver->GetNodes();
    const su2double wallVelocity[] = {0.5, 3.0, -2.0};

    unsigned short wall = 0;
    while (wall < config->GetnMarker_All() && config->GetMarker_All_TagBound(wall) != "x_minus") ++wall;

    /*--- The fluid at the wall moves with it. Use the node in the middle of the wall, only one rank owns it. ---*/
    long wallPoint = -1;
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
      const auto* coord = geometry->nodes->GetCoord(iPoint);
      bool middle = geometry->nodes->GetDomain(iPoint) && fabs(coord[0]) < 1e-6;
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        geometry->nodes->SetGridVel(iPoint, iDim, wallVelocity[iDim]);
        if (fabs(coord[0]) < 1e-6) nodes->SetSolution(iPoint, iDim + 1, nodes->GetDensity(iPoint) * wallVelocity[iDim]);
        if (iDim > 0) middle = middle && fabs(coord[iDim] - 0.5) < 1e-6;
      }
      if (middle) wallPoint = iPoint;
    }
    const int owned = wallPoint >= 0;
    int owners = 0;
    SU2_MPI::Allreduce(&owned, &owners, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
    REQUIRE(owners == 1);

    const auto wallEnergyResidual = [&]() {
      solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
      solver->LinSysRes.SetValZero();
      solver->Jacobian.SetValZero();
      if (wall < config->GetnMarker_All())
        solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, wall);
      return owned ? SU2_TYPE::GetValue(solver->LinSysRes(wallPoint, nDim + 1)) : 0.0;
    };

    wallEnergyResidual();
    double jacobian[5] = {};
    if (owned) {
      const auto* row = &solver->Jacobian.GetBlock(wallPoint, wallPoint)[(nDim + 1) * (nDim + 2)];
      for (auto iVar = 0u; iVar < nDim + 2; ++iVar) jacobian[iVar] = SU2_TYPE::GetValue(row[iVar]);
    }

    for (auto iVar = 0u; iVar < nDim + 2; ++iVar) {
      INFO("iVar = " << iVar);
      const double step = iVar == nDim + 1 ? 1.0 : 1e-3;
      double residual[2] = {};
      const su2double value = owned ? nodes->GetSolution(wallPoint, iVar) : su2double(0.0);
      for (const auto side : {0, 1}) {
        if (owned) nodes->SetSolution(wallPoint, iVar, value + (side ? step : -step));
        residual[side] = wallEnergyResidual();
      }
      if (owned) {
        nodes->SetSolution(wallPoint, iVar, value);
        CHECK(jacobian[iVar] == Approx((residual[1] - residual[0]) / (2 * step)).epsilon(1e-4));
      }
    }
  }
}
