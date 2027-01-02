/*!
 * \file moving_wall_jacobian_tests.cpp
 * \brief Energy equation of moving no-slip walls: residual and Jacobian.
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
#include <limits>
#include <string>
#include "../../UnitQuadTestCase.hpp"

/*--- Uniform pressure and temperature, the gas moving rigidly with the grid: the ALE fluxes carry no mass, the momentum
 * flux is the pressure and the energy flux its work on the grid velocity. The energy equation of every wall node in the
 * frame of the wall is then zero, also where two walls meet. A translation, and a translation with a tiny rotation
 * (whose numerical dissipation is of the order of the rotation rate). ---*/

TEST_CASE("Energy residual of moving no-slip walls in a rigid motion", "[MovingWall]") {
  for (const auto nDim : {2u, 3u}) {
    for (const bool rotation : {false, true}) {
      for (const bool isothermal : {false, true}) {
        INFO("nDim = " << nDim << ", rotation = " << rotation << ", isothermal = " << isothermal);
        const std::string other = nDim == 2 ? "(x_plus, y_plus)" : "(x_plus, y_plus, z_minus, z_plus)";

        UnitQuadTestCase test;
        test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
        test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
        /*--- Isothermal walls at the free-stream temperature of the uniform state (288.15 K). ---*/
        test.SetOption(isothermal ? "MARKER_HEATFLUX= NONE" : "MARKER_HEATFLUX= (x_minus, 0.0, y_minus, 0.0)");
        if (isothermal) test.AddOption("MARKER_ISOTHERMAL= (x_minus, 288.15, y_minus, 288.15)");
        const auto wallKind = isothermal ? ISOTHERMAL : HEAT_FLUX;
        test.SetOption("MARKER_CUSTOM= " + other);
        test.SetOption("VISCOSITY_MODEL= CONSTANT_VISCOSITY");
        test.AddOption("MU_CONSTANT= 1e-3");
        test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
        test.AddOption("CONV_NUM_METHOD_FLOW= ROE");
        test.AddOption("MUSCL_FLOW= NO");
        test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
        const double omega = rotation ? 1e-6 : 0.0;
        if (rotation) {
          test.AddOption("GRID_MOVEMENT= ROTATING_FRAME");
          test.AddOption("MOTION_ORIGIN= -1.0 0.2 0.5");
          test.AddOption("ROTATION_RATE= 0.0 0.0 1e-6");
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
        const su2double gamma = config->GetGamma();
        const su2double rho = solver->GetDensity_Inf();
        const su2double p = solver->GetPressure_Inf();

        /*--- Grid velocity V + omega x (x - c), the gas moving with the grid everywhere. ---*/
        for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
          const auto* x = geometry->nodes->GetCoord(iPoint);
          const su2double gridVel[3] = {30.0 - omega * (x[1] - 0.2), 80.0 + omega * (x[0] + 1.0), -50.0};
          su2double vel2 = 0.0;
          nodes->SetSolution(iPoint, 0, rho);
          for (auto iDim = 0u; iDim < nDim; ++iDim) {
            geometry->nodes->SetGridVel(iPoint, iDim, gridVel[iDim]);
            nodes->SetSolution(iPoint, iDim + 1, rho * gridVel[iDim]);
            vel2 += gridVel[iDim] * gridVel[iDim];
          }
          nodes->SetSolution(iPoint, nDim + 1, p / (gamma - 1.0) + 0.5 * rho * vel2);
        }

        solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
        solver->LinSysRes.SetValZero();
        solver->Jacobian.SetValZero();
        solver->Upwind_Residual(geometry, test.solver, nullptr, config, MESH_0);
        for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
          if (config->GetMarker_All_KindBC(iMarker) != wallKind) continue;
          if (isothermal)
            solver->BC_Isothermal_Wall(geometry, test.solver, nullptr, nullptr, config, iMarker);
          else
            solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, iMarker);
        }

        /*--- Energy residual of the wall nodes, relative to the largest work of the pressure on a wall face. ---*/
        double scaleLocal = 0.0, scale = 0.0, errorLocal = 0.0, error = 0.0;
        int cornerLocal = 0, corners = 0;
        for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
          if (config->GetMarker_All_KindBC(iMarker) != wallKind) continue;
          for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
            const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
            if (!geometry->nodes->GetDomain(iPoint)) continue;
            const auto* normal = geometry->vertex[iMarker][iVertex]->GetNormal();
            const auto* gridVel = geometry->nodes->GetGridVel(iPoint);
            double work = 0.0;
            for (auto iDim = 0u; iDim < nDim; ++iDim) work += SU2_TYPE::GetValue(p * gridVel[iDim] * normal[iDim]);
            scaleLocal = std::max(scaleLocal, fabs(work));
            errorLocal = std::max(errorLocal, fabs(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, nDim + 1))));
            const auto* x = geometry->nodes->GetCoord(iPoint);
            if (fabs(x[0]) < 1e-6 && fabs(x[1]) < 1e-6) cornerLocal++;
          }
        }
        SU2_MPI::Allreduce(&scaleLocal, &scale, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&errorLocal, &error, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&cornerLocal, &corners, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());

        /*--- The corner nodes were seen (once per marker), the reference work is not zero. ---*/
        CHECK(corners == (nDim == 2 ? 2 : 10));
        CHECK(scale > 0.0);
        CHECK(error <= (rotation ? 1e-8 : 1e-10) * scale);
      }
    }
  }
}

/*--- The strong no-slip rows: on a moving wall the momentum of a wall node follows its density (m = rho v_g), so the
 * update of the implicit system keeps the node at its wall velocity. Checked on the system as it is solved, after the
 * pseudo-time term has been added to the diagonal. ---*/

TEST_CASE("Momentum rows of moving no-slip walls keep the wall velocity", "[MovingWall]") {
  for (const auto nDim : {2u, 3u}) {
    for (const bool rotation : {false, true}) {
      for (const bool isothermal : {false, true}) {
        INFO("nDim = " << nDim << ", rotation = " << rotation << ", isothermal = " << isothermal);
        const std::string other = nDim == 2 ? "(x_plus, y_plus)" : "(x_plus, y_plus, z_minus, z_plus)";

        UnitQuadTestCase test;
        test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
        test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
        /*--- Isothermal walls at the free-stream temperature of the uniform state (288.15 K). ---*/
        test.SetOption(isothermal ? "MARKER_HEATFLUX= NONE" : "MARKER_HEATFLUX= (x_minus, 0.0, y_minus, 0.0)");
        if (isothermal) test.AddOption("MARKER_ISOTHERMAL= (x_minus, 288.15, y_minus, 288.15)");
        const auto wallKind = isothermal ? ISOTHERMAL : HEAT_FLUX;
        test.SetOption("MARKER_CUSTOM= " + other);
        test.SetOption("VISCOSITY_MODEL= CONSTANT_VISCOSITY");
        test.AddOption("MU_CONSTANT= 1e-3");
        test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
        test.AddOption("CONV_NUM_METHOD_FLOW= ROE");
        test.AddOption("MUSCL_FLOW= NO");
        test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
        if (rotation) {
          test.AddOption("GRID_MOVEMENT= ROTATING_FRAME");
          test.AddOption("MOTION_ORIGIN= -1.0 0.2 0.5");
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
        const su2double gamma = config->GetGamma();

        /*--- Rigid-motion grid velocity, a smooth non-uniform state, the wall nodes moving with the wall. ---*/
        for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
          const auto* x = geometry->nodes->GetCoord(iPoint);
          su2double gridVel[3] = {30.0, 80.0, -50.0};
          if (rotation) {
            gridVel[0] = -100.0 * (x[1] - 0.2);
            gridVel[1] = 100.0 * (x[0] + 1.0);
            gridVel[2] = 0.0;
          }
          const bool onWall = fabs(x[0]) < 1e-6 || fabs(x[1]) < 1e-6;
          const su2double z = nDim == 3 ? x[2] : 0.0;
          const su2double rho = solver->GetDensity_Inf() * (1.0 + 0.1 * x[0] + 0.05 * x[1] - 0.03 * z);
          const su2double p = solver->GetPressure_Inf() * (1.0 + 0.05 * x[0] - 0.04 * x[1] + 0.02 * z);
          su2double vel2 = 0.0;
          nodes->SetSolution(iPoint, 0, rho);
          for (auto iDim = 0u; iDim < nDim; ++iDim) {
            geometry->nodes->SetGridVel(iPoint, iDim, gridVel[iDim]);
            const su2double vel = onWall ? gridVel[iDim] : gridVel[iDim] + 40.0 * x[0] * (iDim + 1.0) - 25.0 * x[1];
            nodes->SetSolution(iPoint, iDim + 1, rho * vel);
            vel2 += vel * vel;
          }
          nodes->SetSolution(iPoint, nDim + 1, p / (gamma - 1.0) + 0.5 * rho * vel2);
          nodes->SetDelta_Time(iPoint, 1e-4);
        }

        solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
        for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) nodes->SetDelta_Time(iPoint, 1e-4);
        solver->LinSysRes.SetValZero();
        solver->Jacobian.SetValZero();
        solver->Upwind_Residual(geometry, test.solver, nullptr, config, MESH_0);
        for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
          if (config->GetMarker_All_KindBC(iMarker) != wallKind) continue;
          if (isothermal)
            solver->BC_Isothermal_Wall(geometry, test.solver, nullptr, nullptr, config, iMarker);
          else
            solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, iMarker);
        }
        solver->PrepareImplicitIteration(geometry, test.solver, config);

        /*--- Each momentum row of each wall node: dm_d = (v_g)_d drho, nothing else. ---*/
        const auto nVar = nDim + 2;
        double maxRatioError = 0.0, maxOther = 0.0;
        int rows = 0;
        for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
          if (config->GetMarker_All_KindBC(iMarker) != wallKind) continue;
          for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
            const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
            if (!geometry->nodes->GetDomain(iPoint)) continue;
            const auto* gridVel = geometry->nodes->GetGridVel(iPoint);
            const double speed = SU2_TYPE::GetValue(GeometryToolbox::Norm(nDim, gridVel));
            const auto* diag = solver->Jacobian.GetBlock(iPoint, iPoint);
            for (auto iDim = 0u; iDim < nDim; ++iDim) {
              const auto row = iDim + 1;
              const double d = diag[row * nVar + row];
              const double ratio = diag[row * nVar] / d;
              maxRatioError = std::max(maxRatioError, fabs(ratio + SU2_TYPE::GetValue(gridVel[iDim])) / speed);
              for (auto v = 1u; v < nVar; ++v)
                if (v != row) maxOther = std::max(maxOther, fabs(double(diag[row * nVar + v])) / d);
              for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
                const auto* block = solver->Jacobian.GetBlock(iPoint, jPoint);
                for (auto v = 0u; v < nVar; ++v) maxOther = std::max(maxOther, fabs(double(block[row * nVar + v])) / d);
              }
              rows++;
            }
          }
        }
        int rowsAll = 0;
        double errAll = 0.0, otherAll = 0.0;
        SU2_MPI::Allreduce(&rows, &rowsAll, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&maxRatioError, &errAll, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&maxOther, &otherAll, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        CHECK(rowsAll > 0);
        /*--- The matrix may be stored in single precision (mixed-precision builds). ---*/
        CHECK(errAll <= 16 * std::numeric_limits<su2mixedfloat>::epsilon());
        CHECK(otherAll == 0.0);
      }
    }
  }
}

/*--- A wall node on a periodic boundary has a copy on each periodic face; BC_Periodic adds the diagonal blocks of the
 * copies and PrepareImplicitIteration the pseudo-time term of the total volume. The summed momentum rows must still
 * give dm = v_g drho, also for a pseudo-time term much larger than the 1 on the diagonal. ---*/

TEST_CASE("Momentum rows of moving no-slip walls on periodic boundaries", "[MovingWall]") {
  for (const auto nDim : {2u, 3u}) {
    INFO("nDim = " << nDim);
    UnitQuadTestCase test;
    test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
    test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
    test.SetOption("MARKER_HEATFLUX= (x_minus, 0.0)");
    test.SetOption(std::string("MARKER_CUSTOM= ") + (nDim == 2 ? "(x_plus)" : "(x_plus, z_minus, z_plus)"));
    test.AddOption("MARKER_PERIODIC= (y_minus, y_plus, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0)");
    test.SetOption("VISCOSITY_MODEL= CONSTANT_VISCOSITY");
    test.AddOption("MU_CONSTANT= 1e-3");
    test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
    test.AddOption("CONV_NUM_METHOD_FLOW= ROE");
    test.AddOption("MUSCL_FLOW= NO");
    test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
    test.AddOption("GRID_MOVEMENT= STEADY_TRANSLATION");
    test.AddOption("TRANSLATION_RATE= 30.0 80.0 -50.0");
    test.InitConfig();
    test.InitGeometry(true);
    auto* geometry = test.geometry.get();
    auto* config = test.config.get();
    for (auto iPeriodic = 1u; iPeriodic <= config->GetnMarker_Periodic() / 2; iPeriodic++)
      geometry->MatchPeriodic(config, iPeriodic);
    geometry->PreprocessPeriodicComms(geometry, config);
    geometry->UpdatePeriodicVolumes(config);
    test.InitSolver();

    auto* solver = test.solver[FLOW_SOL];
    auto* nodes = solver->GetNodes();
    const su2double gamma = config->GetGamma();
    const su2double gridVel[3] = {30.0, 80.0, -50.0};

    /*--- A smooth state periodic in y, the wall nodes moving with the wall, a small time step (V/dt >> 1). ---*/
    const auto setTimeStep = [&]() {
      for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) nodes->SetDelta_Time(iPoint, 1e-9);
    };
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
      const auto* x = geometry->nodes->GetCoord(iPoint);
      const bool onWall = fabs(x[0]) < 1e-6;
      const su2double rho = solver->GetDensity_Inf() * (1.0 + 0.1 * x[0]);
      const su2double p = solver->GetPressure_Inf() * (1.0 + 0.05 * x[0]);
      su2double vel2 = 0.0;
      nodes->SetSolution(iPoint, 0, rho);
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        geometry->nodes->SetGridVel(iPoint, iDim, gridVel[iDim]);
        const su2double vel = onWall ? gridVel[iDim] : gridVel[iDim] + 40.0 * x[0] * (iDim + 1.0);
        nodes->SetSolution(iPoint, iDim + 1, rho * vel);
        vel2 += vel * vel;
      }
      nodes->SetSolution(iPoint, nDim + 1, p / (gamma - 1.0) + 0.5 * rho * vel2);
    }
    setTimeStep();
    solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
    setTimeStep();
    solver->LinSysRes.SetValZero();
    solver->Jacobian.SetValZero();
    solver->Upwind_Residual(geometry, test.solver, nullptr, config, MESH_0);
    for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
      if (config->GetMarker_All_KindBC(iMarker) == HEAT_FLUX)
        solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, iMarker);
    }
    solver->BC_Periodic(geometry, test.solver, nullptr, config);
    solver->PrepareImplicitIteration(geometry, test.solver, config);

    /*--- At the wall nodes on the periodic faces that own the linear system rows: dm = v_g drho. ---*/
    const auto nVar = nDim + 2;
    double maxError = 0.0, largestTimeTerm = 0.0;
    int masterRows = 0;
    for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
      if (fabs(geometry->nodes->GetCoord(iPoint)[0]) > 1e-6 || !geometry->nodes->GetPeriodicBoundary(iPoint)) continue;
      const auto* diag = solver->Jacobian.GetBlock(iPoint, iPoint);
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        const auto row = iDim + 1;
        if (diag[row * nVar] == 0.0) continue;  // passive copy, its rows are fixed
        const double ratio =
            -double(diag[row * nVar]) / double(diag[row * nVar + row]) / SU2_TYPE::GetValue(gridVel[iDim]);
        maxError = std::max(maxError, fabs(ratio - 1.0));
        largestTimeTerm = std::max(largestTimeTerm, double(diag[row * nVar + row]));
        masterRows++;
      }
    }
    int masterRowsAll = 0;
    double maxErrorAll = 0.0, largestTimeTermAll = 0.0;
    SU2_MPI::Allreduce(&masterRows, &masterRowsAll, 1, MPI_INT, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&maxError, &maxErrorAll, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(&largestTimeTerm, &largestTimeTermAll, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    CHECK(masterRowsAll > 0);
    CHECK(largestTimeTermAll > 1e3);
    /*--- The matrix may be stored in single precision (mixed-precision builds). ---*/
    CHECK(maxErrorAll <= 16 * std::numeric_limits<su2mixedfloat>::epsilon());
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
      for (const bool transfer : {false, true}) {
        INFO("nDim = " << nDim << ", rotation = " << rotation << ", heat transfer = " << transfer);
        const std::string other =
            nDim == 2 ? "(x_plus, y_minus, y_plus)" : "(x_plus, y_minus, y_plus, z_minus, z_plus)";

        UnitQuadTestCase test;
        test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
        test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
        /*--- A heat-transfer wall with a large coefficient, so that its part of the energy row is well above the
         * tolerance. ---*/
        test.SetOption(transfer ? "MARKER_HEATFLUX= NONE" : "MARKER_HEATFLUX= (x_minus, 0.0)");
        if (transfer) test.AddOption("MARKER_HEATTRANSFER= (x_minus, 1e8, 250.0)");
        test.SetOption("MARKER_CUSTOM= " + other);
        test.SetOption("VISCOSITY_MODEL= CONSTANT_VISCOSITY");
        test.AddOption("MU_CONSTANT= 1e-3");
        test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
        test.AddOption("CONV_NUM_METHOD_FLOW= ROE");
        test.AddOption("MUSCL_FLOW= NO");
        test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
        if (rotation) {
          test.AddOption("GRID_MOVEMENT= ROTATING_FRAME");
          test.AddOption("MOTION_ORIGIN= -1.0 0.2 0.5");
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

        /*--- Grid velocity of the rigid motion (with a component normal to the wall at the tested node), a smooth
         *    non-uniform state, the wall nodes moving with the wall. ---*/
        long wallPoint = -1;
        for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
          const auto* x = geometry->nodes->GetCoord(iPoint);
          su2double gridVel[3] = {30.0, 80.0, -50.0};
          if (rotation) {
            gridVel[0] = -100.0 * (x[1] - 0.2);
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
          if (wall < config->GetnMarker_All()) {
            if (transfer)
              solver->BC_HeatTransfer_Wall(geometry, config, wall);
            else
              solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, wall);
          }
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
        /*--- The energy row is an exact combination of the other rows, so its matrix is as exact as theirs. ---*/
        CHECK(check.maxExcess <= 1e-6 * check.maxD);
      }
    }
  }
}
