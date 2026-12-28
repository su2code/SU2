/*!
 * \file boussinesq_source_tests.cpp
 * \brief Buoyancy source term of the Boussinesq approximation.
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
#include <vector>
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/numerics/flow/flow_sources.hpp"
#include "../../../SU2_CFD/include/variables/CIncNSVariable.hpp"

/*--- The buoyancy force per unit volume is -rho0 * beta * (T - T0) * g, where g is the gravity vector. It must be
 * the same for any heat capacity and any non-dimensionalization of the problem. ---*/
TEST_CASE("Boussinesq source is proportional to the temperature difference", "[BoussinesqSource]") {
  const auto* mesh = GENERATE("RECTANGLE", "BOX");
  const auto* nondim = GENERATE("DIMENSIONAL", "INITIAL_VALUES", "REFERENCE_VALUES");
  const su2double cp = GENERATE(1.0, 1004.7, 4182.0);
  CAPTURE(mesh, nondim, cp);

  const su2double rho0 = 1.2, beta = 3.0e-3, T0 = 320.0;

  UnitQuadTestCase test;
  test.config_options =
      "SOLVER= INC_NAVIER_STOKES\nINC_DENSITY_MODEL= BOUSSINESQ\nINC_ENERGY_EQUATION= YES\n"
      "INC_DENSITY_INIT= 1.2\nINC_TEMPERATURE_INIT= 320\nINC_VELOCITY_INIT= (5,0,0)\nTHERMAL_EXPANSION_COEFF= 3e-3\n"
      "INC_DENSITY_REF= 2\nINC_TEMPERATURE_REF= 280\nINC_VELOCITY_REF= 3\n"
      "VISCOSITY_MODEL= CONSTANT_VISCOSITY\nCONV_NUM_METHOD_FLOW= FDS\nTIME_DISCRE_FLOW= EULER_IMPLICIT\n"
      "MESH_BOX_SIZE= (3,3,3)\n";
  test.AddOption("MESH_FORMAT= " + std::string(mesh));
  test.AddOption("INC_NONDIM= " + std::string(nondim));
  test.AddOption("SPECIFIC_HEAT_CP= " + std::to_string(SU2_TYPE::GetValue(cp)));
  test.AddOption(std::string(mesh) == "BOX" ? "MARKER_FAR= (x_minus,x_plus,y_minus,y_plus,z_minus,z_plus)"
                                            : "MARKER_FAR= (x_minus,x_plus,y_minus,y_plus)");
  test.InitConfig();
  test.InitGeometry();
  test.InitSolver();

  auto* config = test.config.get();
  auto* geometry = test.geometry.get();
  auto* flow = test.solver[FLOW_SOL];
  auto* nodes = static_cast<CIncNSVariable*>(flow->GetNodes());
  const auto nDim = geometry->GetnDim();
  const auto nVar = flow->GetnVar();

  CSourceBoussinesq source(nDim, nVar, config);
  std::vector<CNumerics*> numerics(MAX_TERMS * omp_get_max_threads(), &source);

  /*--- Temperatures on both sides of T0, the enthalpy is relative to the standard reference temperature. ---*/

  const auto temperature = [&](unsigned long iPoint) -> su2double { return T0 - 8.0 + 2.5 * iPoint; };

  const auto compute_source = [&](su2double enthalpy_change) {
    for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
      const su2double enthalpy = cp * (temperature(iPoint) - STD_REF_TEMP) / config->GetEnergy_Ref();
      nodes->SetSolution(iPoint, nDim + 1, enthalpy + enthalpy_change);
      nodes->SetPrimVar(iPoint, 0.0, 0.0, flow->GetFluidModel(), nullptr);
    }
    flow->LinSysRes.SetValZero();
    flow->Jacobian.SetValZero();
    flow->Source_Residual(geometry, test.solver, numerics.data(), config, MESH_0);
  };

  compute_source(0.0);

  /*--- The residual is minus the integral of the force. ---*/

  const su2double momentum_ref = config->GetDensity_Ref() * pow(config->GetVelocity_Ref(), 2);

  for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
    CAPTURE(iPoint);
    const su2double force = rho0 * beta * (temperature(iPoint) - T0) * STANDARD_GRAVITY;
    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      const su2double expected = iVar == nDim ? -force * geometry->nodes->GetVolume(iPoint) : 0.0;
      CHECK(flow->LinSysRes(iPoint, iVar) * momentum_ref == Approx(expected).margin(1e-10));
    }
  }

  /*--- The source is linear in the enthalpy, one finite difference gives the exact Jacobian. ---*/

  const auto residual = flow->LinSysRes;
  const su2double step = cp / config->GetEnergy_Ref();
  compute_source(step);

  for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
    CAPTURE(iPoint);
    const auto* jacobian = flow->Jacobian.GetBlock(iPoint, iPoint);
    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      const su2double derivative = (flow->LinSysRes(iPoint, iVar) - residual(iPoint, iVar)) / step;
      for (auto jVar = 0u; jVar < nVar; ++jVar) {
        const su2double expected = jVar == nDim + 1u ? derivative : su2double(0.0);
        CHECK(jacobian[iVar * nVar + jVar] * step == Approx(expected * step).margin(1e-10));
      }
    }
  }
}
