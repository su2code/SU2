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

/*--- A wall that slides over a static mesh gives its velocity only to the no-slip condition. A uniform flow with the
 * velocity of the wall is then an exact solution on any mesh, also if the faces between the wall and the first interior
 * points are not parallel to the wall. The velocity of the wall can also have a part normal to the faces (corners with
 * other walls, curved walls). The wall then does no pressure work, because nothing crosses the faces. ---*/

TEST_CASE("Uniform flow over a wall that moves with it on an irregular static mesh", "[MovingWall]") {
  for (const auto nDim : {2u, 3u}) {
    for (const bool centered : {false, true}) {
      INFO("nDim = " << nDim << (centered ? ", JST" : ", ROE"));

      UnitQuadTestCase test;
      test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
      test.SetOption(std::string("MESH_FORMAT= ") + (nDim == 2 ? "RECTANGLE" : "BOX"));
      test.SetOption("MARKER_HEATFLUX= (y_minus, 0.0)");
      test.SetOption(std::string("MARKER_CUSTOM= ") +
                     (nDim == 2 ? "(x_minus, x_plus, y_plus)" : "(x_minus, x_plus, y_plus, z_minus, z_plus)"));
      test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
      test.AddOption(std::string("CONV_NUM_METHOD_FLOW= ") + (centered ? "JST" : "ROE"));
      test.AddOption("SURFACE_MOVEMENT= MOVING_WALL");
      test.AddOption("MARKER_MOVING= ( y_minus )");
      test.AddOption("SURFACE_TRANSLATION_RATE= 100.0 10.0 0.0");
      test.InitConfig();
      test.InitGeometry(true);

      auto* geometry = test.geometry.get();
      auto* config = test.config.get();

      /*--- Move the interior points by up to 0.2 of the spacing (0.25). ---*/
      for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
        su2double coord[3] = {0.0};
        bool interior = true;
        for (auto iDim = 0u; iDim < nDim; ++iDim) {
          coord[iDim] = geometry->nodes->GetCoord(iPoint, iDim);
          interior = interior && coord[iDim] > 0.1 && coord[iDim] < 0.9;
        }
        if (!interior) continue;
        const auto iGlobal = geometry->nodes->GetGlobalIndex(iPoint);
        for (auto iDim = 0u; iDim < nDim; ++iDim) coord[iDim] += 0.05 * sin(7.0 * iGlobal + 2.0 * iDim);
        geometry->nodes->SetCoord(iPoint, coord);
      }
      CGeometry* geometries[] = {geometry};
      CGeometry::UpdateGeometry(geometries, config);

      test.InitSolver();
      geometry->SetWallVelocity(config);

      const su2double velocity[3] = {100.0, 0.0, 0.0};
      auto* solver = test.solver[FLOW_SOL];
      auto* nodes = solver->GetNodes();
      const su2double density = nodes->GetSolution(0, 0), energy = nodes->GetSolution(0, nDim + 1);
      for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
        for (auto iDim = 0u; iDim < nDim; ++iDim) nodes->SetSolution(iPoint, iDim + 1, density * velocity[iDim]);
        nodes->SetSolution(iPoint, nDim + 1, energy);
      }

      /*--- Mass fluxes of the edges. The wall and the interior points do not touch open boundaries, the fluxes have to
       * cancel there. Compare with the mass flux through a face of a regular cell. ---*/
      solver->Preprocessing(geometry, test.solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);
      solver->LinSysRes.SetValZero();
      solver->Jacobian.SetValZero();
      if (centered)
        solver->Centered_Residual(geometry, test.solver, nullptr, config, MESH_0, 0);
      else
        solver->Upwind_Residual(geometry, test.solver, nullptr, config, MESH_0);

      const double faceFlux = SU2_TYPE::GetValue(density) * 100.0 * pow(0.25, nDim - 1);
      double maxResidual = 0.0;
      for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
        const auto* coord = geometry->nodes->GetCoord(iPoint);
        bool closed = coord[1] < 0.9;
        for (auto iDim = 0u; iDim < nDim; ++iDim)
          closed = closed && (iDim == 1 || (coord[iDim] > 0.1 && coord[iDim] < 0.9));
        if (closed) maxResidual = std::max(maxResidual, fabs(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, 0))));
      }
      CHECK(maxResidual / faceFlux < 1e-10);

      /*--- The no-slip condition uses the velocity of the wall. The heat flux is 0 and the flow is uniform, the wall
       * adds no energy. Compare with the work of the pressure on a wall that moves the mesh. ---*/
      solver->LinSysRes.SetValZero();
      const double work = SU2_TYPE::GetValue(nodes->GetPressure(0)) * 10.0 * pow(0.25, nDim - 1);
      for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
        if (config->GetMarker_All_TagBound(iMarker) != "y_minus") continue;
        for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex)
          nodes->SetSolution_Old(geometry->vertex[iMarker][iVertex]->GetNode(), 1, 0.0);
        solver->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, iMarker);
        for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
          const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (!geometry->nodes->GetDomain(iPoint)) continue;
          CHECK(SU2_TYPE::GetValue(nodes->GetSolution_Old(iPoint)[1] / density) == Approx(100.0));
          CHECK(fabs(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, nDim + 1))) / work < 1e-10);
        }
      }
    }
  }
}

/*--- A wall can slide over a mesh that deforms in time (fluid-structure). The velocity of the mesh is then part of the
 * velocity of the wall. If the mesh only deforms to follow a steady shape, it has no velocity. ---*/

TEST_CASE("Velocity of a wall that slides over a deforming mesh", "[MovingWall]") {
  for (const bool unsteady : {false, true}) {
    INFO((unsteady ? "unsteady" : "steady"));

    UnitQuadTestCase test;
    test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
    test.SetOption("MARKER_HEATFLUX= (y_minus, 0.0)");
    test.SetOption("MARKER_CUSTOM= (x_minus, x_plus, y_plus, z_minus, z_plus)");
    test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
    test.AddOption("SURFACE_MOVEMENT= MOVING_WALL");
    test.AddOption("MARKER_MOVING= ( y_minus )");
    test.AddOption("SURFACE_ROTATION_RATE= 0.0 0.0 2.0");
    test.AddOption("DEFORM_MESH= YES");
    if (unsteady) {
      test.AddOption("TIME_DOMAIN= YES");
      test.AddOption("TIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER");
      test.AddOption("TIME_STEP= 0.1");
      test.AddOption("TIME_ITER= 2");
    }
    test.InitConfig();
    test.InitGeometry(true);
    test.InitSolver();

    auto* geometry = test.geometry.get();
    auto* config = test.config.get();
    const su2double meshVelocity[3] = {3.0, 4.0, 5.0};
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) geometry->nodes->SetGridVel(iPoint, meshVelocity);
    geometry->SetWallVelocity(config);

    for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
      if (config->GetMarker_All_TagBound(iMarker) != "y_minus") continue;
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        const auto* coord = geometry->nodes->GetCoord(iPoint);
        const su2double expected[3] = {-2.0 * coord[1], 2.0 * coord[0], 0.0};
        for (auto iDim = 0u; iDim < 3; ++iDim)
          CHECK(SU2_TYPE::GetValue(geometry->nodes->GetWallVel(iPoint)[iDim]) ==
                Approx(SU2_TYPE::GetValue(expected[iDim] + (unsteady ? meshVelocity[iDim] : 0.0))));
      }
    }
  }
}
