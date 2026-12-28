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

/*!
 * \brief y+ as function of u+, eqs. 8 and 9 of Nichols and Nelson, AIAA J. 42(6), 2004.
 */
static double YPlusNicholsNelson(double uPlus, double gam, double beta) {
  const double kappa = 0.41, B = 5.5;
  const double Q = sqrt(beta * beta + 4 * gam);
  const double white = exp(kappa / sqrt(gam) * (asin((2 * gam * uPlus - beta) / Q) - asin(-beta / Q)) - kappa * B);
  const double ku = kappa * uPlus;
  return uPlus + white - exp(-kappa * B) * (1 + ku + pow(ku, 2) / 2 + pow(ku, 3) / 6);
}

TEST_CASE("Compressible wall functions keep the state of the wall nodes consistent", "[WallFunctions]") {
  /*--- Adiabatic and heated wall (W/m^2). With the largest flux, the start value of the friction velocity gives a
   *    negative wall temperature in the wall model. ---*/
  const std::string heatFlux = GENERATE(std::string("0.0"), std::string("1e4"), std::string("5e4"));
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

  const double gasConstant = SU2_TYPE::GetValue(config->GetGas_ConstantND());
  const double cp = 1.4 / 0.4 * gasConstant, prandtl = 0.72, viscosity = 0.02;
  const double recovery = pow(prandtl, 1.0 / 3.0);
  const double heating = std::stod(heatFlux);

  /*--- The wall model was active, and p = rho R T still holds on the wall. ---*/
  unsigned long nActive = 0;
  for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
    if (config->GetMarker_All_TagBound(iMarker) != "y_minus") continue;
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      const su2double pressure =
          nodes->GetDensity(iPoint) * config->GetGas_ConstantND() * nodes->GetTemperature(iPoint);
      CHECK(SU2_TYPE::GetValue(nodes->GetPressure(iPoint)) == Approx(SU2_TYPE::GetValue(pressure)));

      if (!geometry->nodes->GetDomain(iPoint) || nodes->GetTau_Wall(iPoint) <= 0.0) continue;
      ++nActive;

      /*--- Wall density and temperature of the model, from the definition of y+ (eq. 3) and p = rho R T. ---*/
      const auto jPoint = geometry->vertex[iMarker][iVertex]->GetNormal_Neighbor();
      const double dist = SU2_TYPE::GetValue(geometry->nodes->GetCoord(jPoint, 1));
      const double vel =
          hypot(SU2_TYPE::GetValue(nodes->GetVelocity(jPoint, 0)), SU2_TYPE::GetValue(nodes->GetVelocity(jPoint, 2)));
      const double uTau = SU2_TYPE::GetValue(solver->GetUTau(iMarker, iVertex));
      const double yPlus = SU2_TYPE::GetValue(solver->GetYPlus(iMarker, iVertex));
      const double densityWall = yPlus * viscosity / (uTau * dist);
      const double tauWall = densityWall * uTau * uTau;
      const double tempWall = SU2_TYPE::GetValue(nodes->GetPressure(jPoint)) / (gasConstant * densityWall);

      /*--- Eq. 10 with dimensions: friction and a flux into the fluid make the wall hotter than the fluid. ---*/
      const double tempNormal = SU2_TYPE::GetValue(nodes->GetTemperature(jPoint));
      CHECK(tempWall ==
            Approx(tempNormal + recovery * vel * vel / (2 * cp) + heating * prandtl * vel / (cp * tauWall)));

      /*--- In the paper the heat flux is positive when it goes from the fluid to the wall. ---*/
      const double gam = recovery * uTau * uTau / (2 * cp * tempWall);
      const double beta = -heating * prandtl / (cp * densityWall * tempWall * uTau);
      CHECK(yPlus == Approx(YPlusNicholsNelson(vel / uTau, gam, beta)));
    }
  }
  unsigned long nActiveGlobal = 0;
  SU2_MPI::Allreduce(&nActive, &nActiveGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  CHECK(nActiveGlobal > 0);

  delete test.solver[TURB_SOL];
}
