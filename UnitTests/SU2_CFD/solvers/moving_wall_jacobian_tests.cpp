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
#include <algorithm>
#include <cmath>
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

/*--- The energy equation of a moving wall node after the full assembly of the edge fluxes (convective and viscous)
 * and of the wall boundary condition. The rows of the node and of all its neighbours in the Jacobian are compared with
 * central finite differences of the residual. The rows density, momentum and energy before the boundary condition are
 * compared too: they show how exact the flux Jacobians of the scheme are on this state. ---*/

namespace {
struct RowCheck {
  double maxD = 0, maxStepDiff = 0, maxExcess = 0;
  int informative = 0, entries = 0;
};
}  // namespace

TEST_CASE("Energy row of moving no-slip walls after the full assembly", "[MovingWall]") {
  for (const auto nDim : {2u, 3u}) {
    for (const bool rotation : {false, true}) {
      INFO("nDim = " << nDim << ", rotation = " << rotation);
      const std::string other = nDim == 2 ? "(x_plus, y_minus, y_plus)" : "(x_plus, y_minus, y_plus, z_minus, z_plus)";

      UnitQuadTestCase test;
      test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
      test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
      test.SetOption("MARKER_HEATFLUX= (x_minus, 0.0)");
      test.SetOption("MARKER_CUSTOM= " + other);
      test.SetOption("VISCOSITY_MODEL= CONSTANT_VISCOSITY");
      test.AddOption("MU_CONSTANT= 1e-3");
      test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
      test.AddOption("CONV_NUM_METHOD_FLOW= ROE");
      test.AddOption("MUSCL_FLOW= NO");
      test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
      if (rotation) {
        test.AddOption("GRID_MOVEMENT= ROTATING_FRAME");
        test.AddOption("MOTION_ORIGIN= -1.0 0.5 0.5");
        test.AddOption("ROTATION_RATE= 0.0 0.0 100.0");
      } else {
        test.AddOption("GRID_MOVEMENT= STEADY_TRANSLATION");
        test.AddOption("TRANSLATION_RATE= 30.0 80.0 -50.0");
      }
      test.InitConfig();
      test.InitGeometry(true);
      test.InitSolver();

      auto* solver = test.solver[FLOW_SOL];
      auto* geometry = test.geometry.get();
      auto* config = test.config.get();
      auto* nodes = solver->GetNodes();
      const auto nVar = nDim + 2;
      const su2double gamma = config->GetGamma();

      unsigned short wall = 0;
      while (wall < config->GetnMarker_All() && config->GetMarker_All_TagBound(wall) != "x_minus") ++wall;

      /*--- Grid velocity of the rigid motion, a smooth non-uniform state, the wall nodes moving with the wall. ---*/
      long wallPoint = -1;
      for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
        const auto* x = geometry->nodes->GetCoord(iPoint);
        su2double gridVel[3] = {30.0, 80.0, -50.0};
        if (rotation) {
          gridVel[0] = -100.0 * (x[1] - 0.5);
          gridVel[1] = 100.0 * (x[0] + 1.0);
          gridVel[2] = 0.0;
        }
        const bool onWall = fabs(x[0]) < 1e-6;
        const su2double z = nDim == 3 ? x[2] : 0.0;
        const su2double rho = solver->GetDensity_Inf() * (1.0 + 0.1 * x[0] + 0.05 * x[1] - 0.03 * z);
        const su2double p = solver->GetPressure_Inf() * (1.0 + 0.05 * x[0] - 0.04 * x[1] + 0.02 * z);
        su2double vel[3], vel2 = 0.0;
        for (auto iDim = 0u; iDim < nDim; ++iDim) {
          geometry->nodes->SetGridVel(iPoint, iDim, gridVel[iDim]);
          vel[iDim] = onWall ? gridVel[iDim]
                             : solver->GetVelocity_Inf(iDim) + 40.0 * x[0] * (iDim + 1.0) - 25.0 * x[1] + 10.0 * z;
          vel2 += vel[iDim] * vel[iDim];
        }
        nodes->SetSolution(iPoint, 0, rho);
        for (auto iDim = 0u; iDim < nDim; ++iDim) nodes->SetSolution(iPoint, iDim + 1, rho * vel[iDim]);
        nodes->SetSolution(iPoint, nDim + 1, p / (gamma - 1.0) + 0.5 * rho * vel2);

        bool middle = geometry->nodes->GetDomain(iPoint) && onWall;
        for (auto iDim = 1u; iDim < nDim; ++iDim) middle = middle && fabs(x[iDim] - 0.5) < 1e-6;
        if (middle) wallPoint = iPoint;
      }
      const int owned = wallPoint >= 0;
      int owners = 0;
      SU2_MPI::Allreduce(&owned, &owners, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
      REQUIRE(owners == 1);

      /*--- Global indices of the node and of its neighbours, from the rank that owns it. ---*/
      constexpr int maxCols = 32;
      long colsLocal[maxCols], cols[maxCols];
      for (auto& c : colsLocal) c = 0;
      int nColsLocal = 0, nCols = 0;
      if (owned) {
        colsLocal[nColsLocal++] = geometry->nodes->GetGlobalIndex(wallPoint) + 1;
        for (const auto jPoint : geometry->nodes->GetPoints(wallPoint))
          colsLocal[nColsLocal++] = geometry->nodes->GetGlobalIndex(jPoint) + 1;
      }
      SU2_MPI::Allreduce(&nColsLocal, &nCols, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(colsLocal, cols, maxCols, MPI_LONG, MPI_SUM, SU2_MPI::GetComm());
      REQUIRE(nCols <= maxCols);

      /*--- Local index of each column on this rank, halo points included. ---*/
      long local[maxCols];
      for (int c = 0; c < nCols; ++c) {
        local[c] = -1;
        for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint)
          if (long(geometry->nodes->GetGlobalIndex(iPoint)) == cols[c] - 1) local[c] = iPoint;
      }

      /*--- Residual rows of the wall node: before (0..nVar-1) and after (nVar) the wall boundary condition. ---*/
      double res[6], gridVel[3] = {};
      const auto assemble = [&]() {
        solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
        solver->LinSysRes.SetValZero();
        solver->Jacobian.SetValZero();
        solver->Upwind_Residual(geometry, test.solver, nullptr, config, MESH_0);
        for (auto iVar = 0u; iVar < nVar; ++iVar)
          res[iVar] = owned ? SU2_TYPE::GetValue(solver->LinSysRes(wallPoint, iVar)) : 0.0;
      };
      const auto applyWall = [&]() {
        if (wall < config->GetnMarker_All())
          solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, wall);
        res[nVar] = owned ? SU2_TYPE::GetValue(solver->LinSysRes(wallPoint, nDim + 1)) : 0.0;
      };

      /*--- Matrix entries: A[c][row][v], rows 0..nVar-1 before the wall BC, row nVar the energy row after it. ---*/
      double A[maxCols][6][5] = {};
      assemble();
      if (owned) {
        for (auto iDim = 0u; iDim < nDim; ++iDim)
          gridVel[iDim] = SU2_TYPE::GetValue(geometry->nodes->GetGridVel(wallPoint)[iDim]);
        for (int c = 0; c < nCols; ++c) {
          const auto* block = solver->Jacobian.GetBlock(wallPoint, local[c]);
          for (auto row = 0u; row < nVar; ++row)
            for (auto v = 0u; v < nVar; ++v) A[c][row][v] = block ? SU2_TYPE::GetValue(block[row * nVar + v]) : 0.0;
        }
      }
      applyWall();
      if (owned) {
        for (int c = 0; c < nCols; ++c) {
          const auto* block = solver->Jacobian.GetBlock(wallPoint, local[c]);
          for (auto v = 0u; v < nVar; ++v)
            A[c][nVar][v] = block ? SU2_TYPE::GetValue(block[(nDim + 1) * nVar + v]) : 0.0;
        }
      }
      double gridVel2 = 0.0;
      for (auto iDim = 0u; iDim < nDim; ++iDim) gridVel2 += gridVel[iDim] * gridVel[iDim];

      /*--- Central differences with steps h and h/2, every rank perturbs its copy of the point. ---*/
      double D[2][maxCols][6][5] = {};
      for (int c = 0; c < nCols; ++c) {
        const long jPoint = local[c];
        for (auto v = 0u; v < nVar; ++v) {
          su2double value = 0.0;
          double magnitude = 0.0;
          if (jPoint >= 0) value = nodes->GetSolution(jPoint, v);
          double valueLocal = jPoint >= 0 ? fabs(SU2_TYPE::GetValue(value)) : 0.0;
          SU2_MPI::Allreduce(&valueLocal, &magnitude, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
          for (int s = 0; s < 2; ++s) {
            const double step = 1e-5 * std::max(magnitude, 1.0) / (1 << s);
            double r[2][6] = {};
            for (const int side : {0, 1}) {
              if (jPoint >= 0) nodes->SetSolution(jPoint, v, value + (side ? step : -step));
              assemble();
              applyWall();
              for (auto row = 0u; row <= nVar; ++row) r[side][row] = res[row];
            }
            if (jPoint >= 0) nodes->SetSolution(jPoint, v, value);
            for (auto row = 0u; row <= nVar; ++row) D[s][c][row][v] = (r[1][row] - r[0][row]) / (2 * step);
          }
        }
      }
      if (!owned) continue;

      /*--- Bound for the energy row from the inexactness of the rows the row operation combines. ---*/
      RowCheck check;
      for (int c = 0; c < nCols; ++c)
        for (auto v = 0u; v < nVar; ++v) check.maxD = std::max(check.maxD, fabs(D[0][c][nVar][v]));
      for (int c = 0; c < nCols; ++c) {
        for (auto v = 0u; v < nVar; ++v) {
          const double d = D[0][c][nVar][v];
          const double gap = fabs(A[c][nVar][v] - d);
          double bound = fabs(A[c][nDim + 1][v] - D[0][c][nDim + 1][v]) + gridVel2 * fabs(A[c][0][v] - D[0][c][0][v]);
          for (auto iDim = 0u; iDim < nDim; ++iDim)
            bound += fabs(gridVel[iDim]) * fabs(A[c][iDim + 1][v] - D[0][c][iDim + 1][v]);
          check.entries++;
          if (fabs(d) > 1e-8 * check.maxD) {
            check.informative++;
            check.maxStepDiff = std::max(check.maxStepDiff, fabs(D[1][c][nVar][v] - d) / fabs(d));
          }
          check.maxExcess = std::max(check.maxExcess, gap - bound);
        }
      }
      /*--- The test sees the energy row, and the finite differences do not depend on the step. ---*/
      CHECK(check.informative > 0);
      CHECK(check.maxStepDiff < 0.01);
      /*--- With a uniform translation the energy row is an exact combination of the other rows, so its matrix is as
       *    exact as theirs. With a rotation the traction terms are approximated in the matrix (the residual is exact):
       *    the excess is about 7 % of the largest entry; the check guards against a regression. ---*/
      if (rotation) {
        CHECK(check.maxExcess <= 0.1 * check.maxD);
      } else {
        CHECK(check.maxExcess <= 1e-6 * check.maxD);
      }
    }
  }
}
