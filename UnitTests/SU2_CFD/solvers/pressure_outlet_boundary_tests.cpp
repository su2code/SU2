/*!
 * \file pressure_outlet_boundary_tests.cpp
 * \brief Pressure outlet classification and boundary Jacobian regression.
 * \version 8.5.0 "Harrier"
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
#include "pressure_outlet_test_utils.hpp"

namespace {
// BC_Outlet with an ideal gas, normal Mach number relative to the grid and pressure ratio to the interior.
// The extra options can add a backflow reservoir (MARKER_OUTLET_BACKFLOW) and select an unsteady run.
void IdealOutlet(unsigned short dim, double normalMach, double pressureRatio, bool moving, bool threaded = false,
                 double turbulentK = 0, const std::string& extraOptions = "") {
  CAPTURE(dim, normalMach, pressureRatio, moving, threaded, turbulentK, extraOptions);
  UnitQuadTestCase test;
  std::ostringstream options;
  options << std::setprecision(17) << OutletTestOptions(dim, 0, turbulentK, true, threaded ? "5,17,17" : "5,5,5")
          << "MARKER_EULER= (x_minus,"
          << "y_minus,y_plus" << (dim == 3 ? ",z_minus,z_plus" : "") << ")\nMARKER_MONITORING= (x_minus)\n"
          << "MARKER_OUTLET= (x_plus," << pressureRatio * OUTLET_TEST_P << ")\n";
  if (moving) options << "GRID_MOVEMENT= STEADY_TRANSLATION\nTRANSLATION_RATE= 500,240,0\n";
  options << extraOptions;
  test.config_options = options.str();
  test.InitConfig();
  test.InitGeometry();
  test.InitSolver();
  auto* solver = test.solver[FLOW_SOL];
  auto gas = MakeOutletTestGas(0);
  const double p = OUTLET_TEST_P, a = sqrt(1.4 * p / OUTLET_TEST_RHO);
  const su2double grid[3] = {moving ? 500. : 0., moving ? 240. : 0., 0.};
  // A tangential Mach number of 1.5 makes the total speed supersonic even when the normal one is subsonic; the grid
  // velocity separates the lab-frame speed from the normal speed relative to the grid.
  const su2double velocity[3] = {normalMach * a + grid[0], 1.5 * a + grid[1], 0};
  su2double state[5];
  OutletTestState(*gas, dim, velocity, turbulentK, state);
  SetOutletTestState(test, *gas, state, moving ? grid : nullptr, turbulentK);
  const auto marker = OutletTestMarker(*test.config, "x_plus");
  SU2_OMP_PARALLEL {
    OutletFluxProbe probe(dim, test.config.get());
    solver->BC_Outlet(test.geometry.get(), test.solver, &probe, nullptr, test.config.get(), marker);
  }
  // Independent ideal-gas reference: gamma=1.4 gives q+5a=constant and rho proportional to a^5.
  auto reference = [&](const su2double* u, su2double* out) {
    const su2double density = u[0], q = u[1] / density - grid[0];
    su2double v[3] = {};
    for (auto d = 0u; d < dim; ++d) v[d] = u[d + 1] / density;
    const su2double pressure = .4 * (u[dim + 1] - density * (.5 * GeometryToolbox::SquaredNorm(dim, v) + turbulentK));
    const su2double sound = sqrt(1.4 * pressure / density);
    if (q >= sound) {
      for (auto k = 0u; k < dim + 2u; ++k) out[k] = u[k];
      return;
    }
    const su2double boundarySound =
        fmax(sound * pow(pressureRatio * p / pressure, .4 / 2.8), (.4 * q + 2 * sound) / 2.4);
    out[0] = density * pow(boundarySound / sound, 5);
    v[0] += 5 * (sound - boundarySound);
    for (auto d = 0u; d < dim; ++d) out[d + 1] = out[0] * v[d];
    out[dim + 1] =
        out[0] * (boundarySound * boundarySound / .56 + .5 * GeometryToolbox::SquaredNorm(dim, v) + turbulentK);
  };
  // Full backflow and an invalid pressure use the steady fallback states; a reservoir supplies the backflow.
  su2double expected[5];
  const su2double outward[3] = {1, 0, 0};
  CEulerSolver::PressureOutletReservoir reservoir;
  const bool hasReservoir = OutletTestReservoir(*test.config, "x_plus", reservoir);
  // A direction that leaves the domain gives no inflow state: the outlet then works as without a reservoir.
  const bool usable = hasReservoir && reservoir.direction[0] <= 0;
  const bool fallback = pressureRatio <= 0 || (normalMach <= -1 && !usable);
  if (fallback || usable)
    CHECK(ExpectedSteadyOutletState(*gas, dim, state, outward, grid[0], pressureRatio * p, turbulentK, true, 1.4,
                                    expected, usable ? &reservoir : nullptr) == fallback);
  else
    reference(state, expected);
  unsigned long domainVertices = 0;
  for (auto vertex = 0ul; vertex < test.geometry->nVertex[marker]; ++vertex) {
    const auto point = test.geometry->vertex[marker][vertex]->GetNode();
    if (!test.geometry->nodes->GetDomain(point)) continue;
    ++domainVertices;
    for (auto row = 0u; row < dim + 2u; ++row)
      CHECK(SU2_TYPE::GetValue(solver->LinSysRes(point, row)) ==
            Approx(SU2_TYPE::GetValue(expected[row])).epsilon(1e-8).margin(1e-8));
    // Only the flux derivative with respect to the interior state (unit here) enters the implicit matrix.
    for (auto entry = 0u; entry < (dim + 2u) * (dim + 2u); ++entry)
      CHECK(solver->Jacobian.GetBlock(point, point)[entry] == (entry % (dim + 3) == 0 ? 1. : 0.));
  }
  std::string warnings;
  CHECK(CountOutletFallbacks(solver, test.config.get(), &warnings) == (fallback ? domainVertices : 0));
  // Steady and unsteady runs warn about a reservoir that backflow cannot use.
  const bool unused = hasReservoir && !usable && normalMach < 0;
  CHECK((warnings.find("MARKER_OUTLET_BACKFLOW state could not be built") != std::string::npos) == unused);
}
}  // namespace

TEST_CASE("Ordinary pressure outlet uses relative normal characteristics and the interior flux Jacobian",
          "[Pressure-outlet]") {
  for (auto dim : {2u, 3u})
    for (const auto moving : {false, true})
      for (const auto normalMach : {-.3, 0., .3, .99, 1.4})
        for (const auto ratio : {1., .95, 1.02, .001}) IdealOutlet(dim, normalMach, ratio, moving);
}

TEST_CASE("Ordinary pressure outlet uses the steady fallback states", "[Pressure-outlet]") {
  IdealOutlet(2, .3, 0, false);
  for (const auto ratio : {.95, 1.1}) IdealOutlet(2, -1.4, ratio, true);
}

TEST_CASE("Pressure outlet reconstruction is thread local", "[Pressure-outlet]") {
  IdealOutlet(3, .3, .95, true, true);
}

TEST_CASE("Ordinary pressure outlet takes backflow from the MARKER_OUTLET_BACKFLOW reservoir",
          "[Pressure-outlet][Outlet-backflow]") {
  // Reservoir about 7% above the interior pressure, near the interior temperature (186 K); zero direction: normal.
  const std::string reservoir = "MARKER_OUTLET_BACKFLOW= (x_plus, 190, 1600000, 0, 0, 0)\n";
  for (auto dim : {2u, 3u})
    for (const auto moving : {false, true})
      for (const auto normalMach : {-1.4, -.3, 0., .3})
        for (const auto ratio : {1., .95, 1.02}) IdealOutlet(dim, normalMach, ratio, moving, false, 0, reservoir);
  // The moving grid (500 m/s outward) outruns sound in the reservoir, which then enters at rest.
  IdealOutlet(3, -.3, 1.02, false, false, 1500, reservoir);
  IdealOutlet(3, -.3, .95, false, true, 0, reservoir);
  // A zero total pressure stands for the imposed outlet pressure at zero normal speed, also with the interior
  // tangential velocity (here supersonic).
  for (const std::string type : {"", "OUTLET_BACKFLOW_TYPE= (INTERIOR_TANGENTIAL)\n"})
    for (const auto normalMach : {-1.4, -.3, 0.})
      for (const auto ratio : {.95, 1.02})
        IdealOutlet(2, normalMach, ratio, false, false, 0,
                    "MARKER_OUTLET_BACKFLOW= (x_plus, 190, 0, 0, 0, 0)\n" + type);
  // Unsteady runs use the reservoir as well.
  const std::string unsteady = "TIME_DOMAIN= YES\nTIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER\nTIME_STEP= 1e-5\n";
  for (const auto normalMach : {-1.4, -.3}) IdealOutlet(2, normalMach, 1.02, false, false, 0, reservoir + unsteady);
}

TEST_CASE("Ordinary pressure outlet works as without a reservoir if the reservoir state cannot be built",
          "[Pressure-outlet][Outlet-backflow]") {
  const std::string outward = "MARKER_OUTLET_BACKFLOW= (x_plus, 190, 1600000, 1, 0, 0)\n";
  for (const auto normalMach : {-1.4, -.3, .3}) IdealOutlet(2, normalMach, .95, false, false, 0, outward);
  IdealOutlet(2, -.3, .95, false, false, 0,
              outward + "TIME_DOMAIN= YES\nTIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER\nTIME_STEP= 1e-5\n");
}

namespace {
// Sonic inflow from a reservoir in a nondimensional run. With gravity, its total pressure varies with height.
void NondimensionalReservoir(bool gravity) {
  CAPTURE(gravity);
  const double gamma = 1.4, R = 35.152, totalPressure = 1.6e6, totalTemperature = 190;
  UnitQuadTestCase test;
  std::string options = OutletTestOptions(2, 0);
  const std::string dimensional = "REF_DIMENSIONALIZATION= DIMENSIONAL";
  options.replace(options.find(dimensional), dimensional.size(), "REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE");
  test.config_options = options +
                        "MARKER_EULER= (x_minus,y_minus,y_plus)\nMARKER_MONITORING= (x_minus)\n"
                        "MARKER_OUTLET= (x_plus,1500000)\nMARKER_OUTLET_BACKFLOW= (x_plus,190,1600000,0,0,0)\n" +
                        (gravity ? "GRAVITY_FORCE= YES\n" : "");
  test.InitConfig();
  test.InitGeometry();
  test.InitSolver();
  auto* config = test.config.get();
  const su2double rhoRef = config->GetDensity_Ref(), uRef = config->GetVelocity_Ref(), pRef = config->GetPressure_Ref();
  REQUIRE(SU2_TYPE::GetValue(pRef) == Approx(OUTLET_TEST_P));
  REQUIRE(SU2_TYPE::GetValue(config->GetTemperature_Ref()) == Approx(OUTLET_TEST_P / OUTLET_TEST_RHO / R));

  // Interior flow at Mach 1.4 into the domain: the boundary takes the sonic state of the reservoir.
  const su2double rho = OUTLET_TEST_RHO / rhoRef, p = OUTLET_TEST_P / pRef, u = -1.4 * sqrt(gamma * p / rho);
  const su2double state[4] = {rho, rho * u, 0, p / (gamma - 1) + .5 * rho * u * u};
  CIdealGas gas(gamma, config->GetGas_ConstantND());
  SetOutletTestState(test, gas, state, nullptr, 0);
  auto* solver = test.solver[FLOW_SOL];
  const auto marker = OutletTestMarker(*config, "x_plus");
  OutletFluxProbe probe(2, config);
  solver->BC_Outlet(test.geometry.get(), test.solver, &probe, nullptr, config, marker);

  // Dimensional sonic state of a reservoir: T = T_t 2/(gamma+1), p = p_t (T/T_t)^(gamma/(gamma-1)).
  const double T = totalTemperature / 1.2, speed = sqrt(gamma * R * T);
  double highest = 0;
  for (auto vertex = 0ul; vertex < test.geometry->nVertex[marker]; ++vertex) {
    const auto point = test.geometry->vertex[marker][vertex]->GetNode();
    if (!test.geometry->nodes->GetDomain(point)) continue;
    const double height = SU2_TYPE::GetValue(test.geometry->nodes->GetCoord(point, 1));
    highest = std::max(highest, height);
    // Isothermal column at the free-stream state.
    const double column = gravity ? exp(-OUTLET_TEST_RHO * 9.80665 * height / OUTLET_TEST_P) : 1;
    const double pressure = totalPressure * column * pow(1 / 1.2, 3.5), density = pressure / (R * T);
    const auto* residual = solver->LinSysRes.GetBlock(point);
    CAPTURE(height);
    CHECK(SU2_TYPE::GetValue(residual[0] * rhoRef) == Approx(density).epsilon(1e-8));
    CHECK(SU2_TYPE::GetValue(residual[1] * rhoRef * uRef) == Approx(-density * speed).epsilon(1e-8));
    CHECK(SU2_TYPE::GetValue(residual[3] * pRef) ==
          Approx(pressure / (gamma - 1) + .5 * density * speed * speed).epsilon(1e-8));
  }
  CHECK(highest > .5);
}
}  // namespace

TEST_CASE("Backflow reservoir data is scaled by the reference values", "[Pressure-outlet][Outlet-backflow]") {
  NondimensionalReservoir(false);
}

TEST_CASE("Backflow reservoir pressure varies with height under gravity", "[Pressure-outlet][Outlet-backflow]") {
  NondimensionalReservoir(true);
}

TEST_CASE("Ordinary pressure outlet keeps the SST energy out of the EOS", "[Pressure-outlet]") {
  for (auto dim : {2u, 3u})
    for (auto mach : {-.3, .3, 1.4}) IdealOutlet(dim, mach, .95, true, false, 1500);
}
