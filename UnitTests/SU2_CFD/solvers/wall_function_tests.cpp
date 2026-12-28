/*!
 * \file wall_function_tests.cpp
 * \brief Checks of the compressible wall functions.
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

TEST_CASE("Compressible wall functions keep the state of the wall nodes consistent", "[WallFunctions]") {
  /*--- Adiabatic and heated wall (W/m^2). ---*/
  const std::string heatFlux = GENERATE(std::string("0.0"), std::string("1e4"));
  CAPTURE(heatFlux);

  UnitQuadTestCase test;
  test.SetOption("SOLVER= RANS");
  test.SetOption("MARKER_HEATFLUX= ( y_minus, " + heatFlux + ", y_plus, 0.0 )");
  test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
  test.AddOption("KIND_TURB_MODEL= SA");
  test.AddOption("REF_DIMENSIONALIZATION= DIMENSIONAL");
  /*--- High viscosity, so that the y+ of this coarse mesh is in the range of the wall model. ---*/
  test.AddOption("MU_CONSTANT= 0.02");
  test.AddOption("MARKER_WALL_FUNCTIONS= ( y_minus, STANDARD_WALL_FUNCTION )");
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* solver = test.solver[FLOW_SOL];
  auto* nodes = solver->GetNodes();
  auto* geometry = test.geometry.get();
  const auto* config = test.config.get();

  /*--- Fluid at rest on the wall, free-stream elsewhere. ---*/
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
    if (geometry->nodes->GetCoord(iPoint, 1) > 1e-6) continue;
    const su2double density = nodes->GetSolution(iPoint, 0);
    su2double kineticEnergy = 0.0;
    for (auto iDim = 0u; iDim < 3; ++iDim) {
      kineticEnergy += 0.5 * pow(nodes->GetSolution(iPoint, iDim + 1), 2) / density;
      nodes->SetSolution(iPoint, iDim + 1, 0.0);
    }
    nodes->SetSolution(iPoint, 4, nodes->GetSolution(iPoint, 4) - kineticEnergy);
  }
  solver->Preprocessing(geometry, test.solver, test.config.get(), MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, false);

  /*--- The wall model was active, and p = rho R T still holds on the wall. ---*/
  unsigned long nActive = 0;
  for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
    if (config->GetMarker_All_TagBound(iMarker) != "y_minus") continue;
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      if (nodes->GetTau_Wall(iPoint) > 0.0) ++nActive;
      const su2double pressure =
          nodes->GetDensity(iPoint) * config->GetGas_ConstantND() * nodes->GetTemperature(iPoint);
      CHECK(SU2_TYPE::GetValue(nodes->GetPressure(iPoint)) == Approx(SU2_TYPE::GetValue(pressure)));
    }
  }
  unsigned long nActiveGlobal = 0;
  SU2_MPI::Allreduce(&nActive, &nActiveGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  CHECK(nActiveGlobal > 0);

  delete test.solver[TURB_SOL];
}
