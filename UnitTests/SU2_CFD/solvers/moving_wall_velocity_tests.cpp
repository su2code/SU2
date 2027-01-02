/*!
 * \file moving_wall_velocity_tests.cpp
 * \brief Velocity of walls with MOVING_WALL after all calls that change the mesh or the grid velocity.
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
#include <memory>
#include <string>
#include <vector>
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/drivers/CSinglezoneDriver.hpp"
#include "../../../SU2_CFD/include/iteration/CDiscAdjFluidIteration.hpp"
#include "../../../SU2_CFD/include/iteration/CFluidIteration.hpp"
#include "../../../SU2_CFD/include/numerics/elasticity/CFEALinearElasticity.hpp"

namespace {

/*--- The wall y = 0 turns with 2 rad/s around z. ---*/
void SetMovingWall(UnitQuadTestCase& test, bool unsteady) {
  test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
  test.SetOption("MARKER_HEATFLUX= (y_minus, 0.0)");
  test.SetOption("MARKER_CUSTOM= (x_minus, x_plus, y_plus, z_minus, z_plus)");
  test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
  test.AddOption("SURFACE_MOVEMENT= MOVING_WALL");
  test.AddOption("MARKER_MOVING= ( y_minus )");
  test.AddOption("SURFACE_ROTATION_RATE= 0.0 0.0 2.0");
  if (!unsteady) return;
  test.AddOption("TIME_DOMAIN= YES");
  test.AddOption("TIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER");
  test.AddOption("TIME_STEP= 0.1");
  test.AddOption("TIME_ITER= 2");
}

/*--- The velocity of the wall is the rotation at the current coordinates plus the given velocity, in the no-slip
 * condition and in the wall functions. The wall functions also need it at the point off the wall. ---*/
template <class Velocity>
void CheckWallVelocity(const UnitQuadTestCase& test, const Velocity& otherVelocity) {
  const auto* geometry = test.geometry.get();
  auto* nodes = geometry->nodes;
  for (auto iMarker = 0u; iMarker < test.config->GetnMarker_All(); ++iMarker) {
    if (test.config->GetMarker_All_TagBound(iMarker) != "y_minus") continue;
    const auto motion = geometry->GetWallMotion(test.config.get(), iMarker);
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      const auto neighbor = geometry->vertex[iMarker][iVertex]->GetNormal_Neighbor();
      const auto* other = otherVelocity(iPoint);
      for (const auto jPoint : {iPoint, neighbor}) {
        const auto* coord = nodes->GetCoord(jPoint);
        const su2double rotation[3] = {-2.0 * coord[1], 2.0 * coord[0], 0.0};
        su2double wallFunction[3] = {0.0};
        geometry->GetWallVelocityAtPoint(motion, iPoint, jPoint, wallFunction);
        for (auto iDim = 0u; iDim < 3; ++iDim) {
          const auto expected = Approx(SU2_TYPE::GetValue(rotation[iDim] + other[iDim])).margin(1e-12);
          if (jPoint == iPoint) CHECK(SU2_TYPE::GetValue(nodes->GetWallVel(iPoint)[iDim]) == expected);
          CHECK(SU2_TYPE::GetValue(wallFunction[iDim]) == expected);
        }
      }
    }
  }
}

double GlobalMax(double value) {
  double result = 0.0;
  SU2_MPI::Allreduce(&value, &result, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  return result;
}

}  // namespace

/*--- A wall can slide over a mesh that deforms in time (fluid-structure). The velocity of the mesh is then part of the
 * velocity of the wall. If the mesh only deforms to follow a steady shape, it has no velocity. ---*/

TEST_CASE("Velocity of a wall that slides over a deforming mesh", "[MovingWall]") {
  for (const bool unsteady : {false, true}) {
    INFO((unsteady ? "unsteady" : "steady"));
    UnitQuadTestCase test;
    SetMovingWall(test, unsteady);
    test.AddOption("DEFORM_MESH= YES");
    test.InitConfig();
    test.InitGeometry(true);
    test.InitSolver();

    auto* geometry = test.geometry.get();
    const su2double meshVelocity[3] = {3.0, 4.0, 5.0}, zero[3] = {0.0};
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) geometry->nodes->SetGridVel(iPoint, meshVelocity);
    geometry->SetWallVelocity(test.config.get());
    CheckWallVelocity(test, [&](unsigned long) { return unsteady ? meshVelocity : zero; });
    delete test.solver[MESH_SOL];
  }
}

/*--- On more than one rank the first layer of points next to the wall x = 0 is on another rank than the points on that
 * wall. That rank has the corner points as halo points, but not the wall x = 0. The wall functions use them. ---*/

TEST_CASE("Corner of a sliding wall with another wall", "[MovingWall]") {
  UnitQuadTestCase test;
  SetMovingWall(test, false);
  test.SetOption("MARKER_HEATFLUX= (x_minus, 0.0, y_minus, 0.0)");
  test.SetOption("MARKER_CUSTOM= (x_plus, y_plus, z_plus)");
  test.AddOption("MARKER_EULER= (z_minus)");
  test.SetOption("MARKER_MOVING= ( y_minus, z_minus )");
  test.SetOption("SURFACE_MOVEMENT= MOVING_WALL, MOVING_WALL");
  test.SetOption("SURFACE_ROTATION_RATE= 0.0 0.0 2.0 0.0 0.0 0.0");
  test.AddOption("SURFACE_TRANSLATION_RATE= 5.0 0.0 0.0 50.0 0.0 0.0");
  test.InitConfig();
  const int lastRank = SU2_MPI::GetSize() - 1;
  test.InitGeometry(true, [&](const su2double* coord) { return coord[0] < 1e-6 ? 0 : std::min(lastRank, 1); });
  test.InitSolver();

  /*--- The corner belongs to the wall x = 0, otherwise it would move through that wall. The slip wall z = 0 also
   * slides, this must not change the points it shares with the wall y = 0. ---*/
  auto* geometry = test.geometry.get();
  auto* nodes = geometry->nodes;
  geometry->SetWallVelocity(test.config.get());
  unsigned long nHaloCorner = 0;
  for (auto iMarker = 0u; iMarker < test.config->GetnMarker_All(); ++iMarker) {
    const auto& tag = test.config->GetMarker_All_TagBound(iMarker);
    if (tag != "y_minus" && tag != "z_minus") continue;
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      const auto* coord = nodes->GetCoord(iPoint);
      if (tag == "z_minus") {
        if (coord[1] > 1e-6) CHECK(SU2_TYPE::GetValue(nodes->GetWallVel(iPoint)[0]) == 0.0);
        continue;
      }
      const bool corner = coord[0] < 1e-6;
      nHaloCorner += corner && !nodes->GetDomain(iPoint);
      CHECK(SU2_TYPE::GetValue(nodes->GetWallVel(iPoint)[0]) == Approx(corner ? 0.0 : 5.0));
      CHECK(SU2_TYPE::GetValue(nodes->GetWallVel(iPoint)[1]) == Approx(SU2_TYPE::GetValue(2.0 * coord[0])));
    }
  }
  CHECK((GlobalMax(nHaloCorner) > 0.0) == (lastRank > 0));
}

TEST_CASE("The mesh solver updates the velocity of sliding walls", "[MovingWall]") {
  UnitQuadTestCase test;
  SetMovingWall(test, true);
  test.AddOption("DEFORM_MESH= YES");
  test.AddOption("MARKER_DEFORM_MESH= ( y_minus )");
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* geometry = test.geometry.get();
  auto* config = test.config.get();
  auto* solver = test.solver[MESH_SOL];

  /*--- Stretch the wall in x and move it in z, the other boundaries do not move. ---*/
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
    const auto* coord = geometry->nodes->GetCoord(iPoint);
    const su2double displacement[3] = {0.1 * coord[0], 0.0, 0.05};
    if (coord[1] < 1e-6) solver->GetNodes()->SetBound_Disp(iPoint, displacement);
  }

  std::vector<CNumerics*> numerics(MAX_TERMS * omp_get_max_threads(), nullptr);
  for (auto thread = 0; thread < omp_get_max_threads(); ++thread)
    numerics[FEA_TERM + thread * MAX_TERMS] = new CFEAMeshElasticity(3, 3, geometry->GetnElem(), config);
  CGeometry* geometries[] = {geometry};
  cout.rdbuf(nullptr);
  solver->DeformMesh(geometries, numerics.data(), config);
  cout.rdbuf(test.orig_buf);

  double maxVelocity = 0.0;
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint)
    if (geometry->nodes->GetCoord(iPoint)[1] < 1e-6)
      maxVelocity = std::max(maxVelocity, fabs(SU2_TYPE::GetValue(geometry->nodes->GetGridVel(iPoint)[2])));
  CHECK(GlobalMax(maxVelocity) == Approx(1.5 * 0.05 / 0.1).epsilon(1e-3));
  CheckWallVelocity(test, [&](unsigned long iPoint) { return geometry->nodes->GetGridVel(iPoint); });

  for (auto* term : numerics) delete term;
  delete solver;
}

/*--- The Python wrapper moves the mesh to its first position without giving it a velocity. ---*/

TEST_CASE("The first mesh position of the driver gives no velocity to sliding walls", "[MovingWall]") {
  struct Driver : public CSinglezoneDriver {
    using CSinglezoneDriver::CSinglezoneDriver;
    CGeometry* Geometry() const { return main_geometry; }
    CConfig* Config() const { return main_config; }
  };
  UnitQuadTestCase test;
  SetMovingWall(test, true);
  test.AddOption("DEFORM_MESH= YES");
  test.AddOption("MARKER_DEFORM_MESH= ( y_minus )");
  test.AddOption("CONV_NUM_METHOD_FLOW= ROE");
  test.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
  test.AddOption("CONV_FILENAME= moving_wall_driver");
  char file[] = "moving_wall_driver.cfg";
  if (SU2_MPI::GetRank() == MASTER_NODE) std::ofstream(file) << test.config_options;
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  cout.rdbuf(nullptr);
  auto driver = std::unique_ptr<Driver>(new Driver(file, 1, SU2_MPI::GetComm()));
  auto* geometry = driver->Geometry();
  const auto* config = driver->Config();
  unsigned short wall = config->GetnMarker_All();
  for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker)
    if (config->GetMarker_All_TagBound(iMarker) == "y_minus") wall = iMarker;

  /*--- Stretch the wall in x and move it in z, the other boundaries do not move. ---*/
  std::vector<double> oldZ;
  if (wall < config->GetnMarker_All()) {
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[wall]; ++iVertex) {
      const auto* coord = geometry->nodes->GetCoord(geometry->vertex[wall][iVertex]->GetNode());
      const auto x = SU2_TYPE::GetValue(coord[0]);
      oldZ.push_back(SU2_TYPE::GetValue(coord[2]));
      driver->SetMarkerCustomDisplacement(wall, iVertex, {0.1 * x, 0.0, 0.05});
    }
  }
  driver->SetInitialMesh();
  cout.rdbuf(test.orig_buf);

  double maxDisplacement = 0.0;
  if (wall < config->GetnMarker_All()) {
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[wall]; ++iVertex) {
      const auto iPoint = geometry->vertex[wall][iVertex]->GetNode();
      const auto x = SU2_TYPE::GetValue(geometry->nodes->GetCoord(iPoint, 0));
      const double expected[] = {0.0, 2.0 * x, 0.0};
      for (auto iDim = 0u; iDim < 3; ++iDim)
        CHECK(SU2_TYPE::GetValue(geometry->nodes->GetWallVel(iPoint)[iDim]) == Approx(expected[iDim]).margin(1e-6));
      const auto z = SU2_TYPE::GetValue(geometry->nodes->GetCoord(iPoint, 2));
      maxDisplacement = std::max(maxDisplacement, z - oldZ[iVertex]);
    }
  }
  CHECK(GlobalMax(maxDisplacement) == Approx(0.05).epsilon(1e-3));

  cout.rdbuf(nullptr);
  driver->Finalize();
  driver.reset();
  cout.rdbuf(test.orig_buf);
  if (SU2_MPI::GetRank() == MASTER_NODE)
    for (const auto* name : {"moving_wall_driver.cfg", "moving_wall_driver.csv", "moving_wall_driver.dat"})
      std::remove(name);
}

/*--- The gust is part of the grid velocity. The velocity of the flow solution does not include it, the wall needs it
 * with the same sign as the mesh, for any other motion of the mesh. ---*/

TEST_CASE("The velocity of sliding walls includes the wind gust", "[MovingWall]") {
  for (const std::string motion :
       {"GRID_MOVEMENT= NONE", "GRID_MOVEMENT= GUST", "GRID_MOVEMENT= RIGID_MOTION", "DEFORM_MESH= YES"}) {
    INFO(motion);
    UnitQuadTestCase test;
    SetMovingWall(test, true);
    test.AddOption(motion);
    test.AddOption("WIND_GUST= YES");
    test.AddOption("GUST_TYPE= TOP_HAT");
    test.AddOption("GUST_DIR= Y_DIR");
    test.AddOption("GUST_WAVELENGTH= 10.0");
    test.AddOption("GUST_AMPL= 7.0");
    test.AddOption("GUST_BEGIN_LOC= -1.0");
    test.InitConfig();
    CHECK(test.config->GetMoving_Mesh());
    test.InitGeometry(true);
    test.InitSolver();

    /*--- Velocity of the mesh without the gust. The rates of the wall are absolute, only on meshes that deform in time
     * they are relative to the mesh. ---*/
    const bool deforming = test.config->GetDeform_Mesh();
    const su2double meshVelocity[3] = {3.0, 4.0, 5.0};
    const su2double expected[3] = {deforming ? 3.0 : 0.0, deforming ? -3.0 : -7.0, deforming ? 5.0 : 0.0};
    auto* geometry = test.geometry.get();
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) geometry->nodes->SetGridVel(iPoint, meshVelocity);

    CGeometry* meshGeometry[] = {geometry};
    CGeometry** instGeometry[] = {meshGeometry};
    CGeometry*** zoneGeometry[] = {instGeometry};
    CSolver** meshSolver[] = {test.solver};
    CSolver*** instSolver[] = {meshSolver};
    CSolver**** zoneSolver[] = {instSolver};
    CConfig* zoneConfig[] = {test.config.get()};
    cout.rdbuf(nullptr);
    CFluidIteration(test.config.get())
        .Preprocess(nullptr, nullptr, zoneGeometry, zoneSolver, nullptr, zoneConfig, nullptr, nullptr, nullptr, 0, 0);
    cout.rdbuf(test.orig_buf);
    CheckWallVelocity(test, [&](unsigned long) { return expected; });

    /*--- Later updates, e.g. in the adjoint solver, do not lose the gust. ---*/
    geometry->SetWallVelocity(test.config.get());
    CheckWallVelocity(test, [&](unsigned long) { return expected; });
    if (deforming) delete test.solver[MESH_SOL];
  }
}

TEST_CASE("The discrete adjoint updates the velocity of sliding walls with the coordinates", "[MovingWall]") {
  UnitQuadTestCase test;
  SetMovingWall(test, false);
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* geometry = test.geometry.get();
  geometry->SetWallVelocity(test.config.get());
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint)
    geometry->nodes->SetCoord(iPoint, 0, 1.2 * geometry->nodes->GetCoord(iPoint, 0));

  CGeometry* meshGeometry[] = {geometry};
  CGeometry** instGeometry[] = {meshGeometry};
  CGeometry*** zoneGeometry[] = {instGeometry};
  CSolver** meshSolver[] = {test.solver};
  CSolver*** instSolver[] = {meshSolver};
  CSolver**** zoneSolver[] = {instSolver};
  CConfig* zoneConfig[] = {test.config.get()};
  /*--- The adjoint solver is only asked if it can use threads. ---*/
  test.solver[ADJFLOW_SOL] = test.solver[FLOW_SOL];
  CDiscAdjFluidIteration(test.config.get())
      .SetDependencies(zoneSolver, zoneGeometry, nullptr, zoneConfig, 0, 0, RECORDING::SOLUTION_AND_MESH);
  test.solver[ADJFLOW_SOL] = nullptr;

  const su2double zero[3] = {0.0};
  CheckWallVelocity(test, [&](unsigned long) { return zero; });
}

/*--- The adjoint treats the cell volumes of old time steps as constants, so the time term of a static mesh must not use
 * them. Compare the term with right and with wrong old volumes. ---*/

TEST_CASE("The dual time term of sliding walls uses only the current cell volume", "[MovingWall]") {
  for (const std::string kind : {"NAVIER_STOKES", "INC_NAVIER_STOKES", "RANS"}) {
    INFO(kind);
    UnitQuadTestCase test;
    SetMovingWall(test, true);
    test.SetOption("SOLVER= " + kind);
    if (kind == "RANS") test.AddOption("KIND_TURB_MODEL= SA");
    test.InitConfig();
    test.InitGeometry(true);
    test.InitSolver();

    auto* geometry = test.geometry.get();
    const auto nPoint = geometry->GetnPoint(), nPointDomain = geometry->GetnPointDomain();
    auto* solver = test.solver[kind == "RANS" ? TURB_SOL : FLOW_SOL];
    auto* nodes = solver->GetNodes();
    const auto nVar = solver->GetnVar();

    const auto scaleSolution = [&](double factor) {
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
        for (auto iVar = 0u; iVar < nVar; ++iVar)
          nodes->SetSolution(iPoint, iVar, factor * nodes->GetSolution(iPoint, iVar));
    };
    const auto timeTerm = [&](double oldVolumeFactor) {
      std::vector<su2double> volume(nPoint);
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
        volume[iPoint] = geometry->nodes->GetVolume(iPoint);
        geometry->nodes->SetVolume(iPoint, oldVolumeFactor * volume[iPoint]);
      }
      geometry->nodes->SetVolume_n();
      geometry->nodes->SetVolume_nM1();
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) geometry->nodes->SetVolume(iPoint, volume[iPoint]);

      solver->LinSysRes.SetValZero();
      solver->SetResidual_DualTime(geometry, test.solver, test.config.get(), 0, MESH_0,
                                   kind == "RANS" ? RUNTIME_TURB_SYS : RUNTIME_FLOW_SYS);
      std::vector<double> residual;
      for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint)
        for (auto iVar = 0u; iVar < nVar; ++iVar)
          residual.push_back(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, iVar)));
      return residual;
    };

    /*--- The solution changes between the two old time steps. ---*/
    scaleSolution(0.5);
    nodes->Set_Solution_time_n();
    nodes->Set_Solution_time_n1();
    scaleSolution(2.0);
    nodes->Set_Solution_time_n();

    /*--- The incompressible solver needs the density. ---*/
    test.solver[FLOW_SOL]->Preprocessing(geometry, test.solver, test.config.get(), MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS,
                                         false);

    const auto expected = timeTerm(1.0), result = timeTerm(2.0);
    double maxResidual = 0.0;
    for (auto i = 0ul; i < expected.size(); ++i) {
      maxResidual = std::max(maxResidual, fabs(expected[i]));
      CHECK(result[i] == Approx(expected[i]));
    }
    CHECK(GlobalMax(maxResidual) > 0.0);
    if (kind == "RANS") delete test.solver[TURB_SOL];
  }
}
