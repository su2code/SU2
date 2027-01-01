/*!
 * \file sa_rough_wall_tests.cpp
 * \brief Rough wall condition of the Spalart-Allmaras model.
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
#include <utility>
#include <vector>
#include "../../UnitQuadTestCase.hpp"

/*--- At a rough wall nu_tilde has the gradient nu_tilde / (0.03 k_s) in the direction that points into the fluid.
 * Diffusion then transports nu_tilde out of the domain, and the residual of the wall point has to increase. ---*/

TEST_CASE("Rough wall condition of the SA model", "[SARoughWall]") {
  const std::string inc = "SOLVER= INC_RANS\nINC_DENSITY_INIT= 1.2\nINC_VELOCITY_INIT= (5,0,0)\nINC_NONDIM= ";
  const std::string comp = "SOLVER= RANS\nMACH_NUMBER= 0.2\nREYNOLDS_NUMBER= 1e4\nREF_DIMENSIONALIZATION= ";
  const std::string flow_options = GENERATE_COPY(inc + "DIMENSIONAL\n", inc + "INITIAL_VALUES\n",
                                                 comp + "DIMENSIONAL\n", comp + "FREESTREAM_PRESS_EQ_ONE\n");
  const bool negative_sa = GENERATE(false, true);
  CAPTURE(flow_options, negative_sa);

  const su2double roughness = 0.5, distance = 0.03 * roughness, sigma = 2.0 / 3.0;

  UnitQuadTestCase test;
  test.config_options = flow_options +
                        "KIND_TURB_MODEL= SA\nMESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= (5,5,5)\n"
                        "VISCOSITY_MODEL= CONSTANT_VISCOSITY\nMU_CONSTANT= 1e-3\n"
                        "MARKER_HEATFLUX= (y_minus, 0.0)\nWALL_ROUGHNESS= (y_minus, 0.5)\n"
                        "MARKER_CUSTOM= (x_minus, x_plus, y_plus)\nTIME_DISCRE_TURB= EULER_IMPLICIT\n" +
                        (negative_sa ? "SA_OPTIONS= NEGATIVE, WITHFT2\n" : "");
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* config = test.config.get();
  auto* geometry = test.geometry.get();
  auto* turb = test.solver[TURB_SOL];
  auto* nodes = turb->GetNodes();
  auto* flow_nodes = test.solver[FLOW_SOL]->GetNodes();
  config->SetGlobalParam(config->GetKind_Solver(), RUNTIME_TURB_SYS);

  /*--- Points of this rank that only have the rough wall as boundary, i.e. without the corners. ---*/
  unsigned short wall = 0;
  std::vector<unsigned long> points;
  for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); ++iMarker) {
    if (config->GetMarker_All_TagBound(iMarker) != "y_minus") continue;
    wall = iMarker;
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      if (geometry->nodes->GetDomain(iPoint) && fabs(geometry->nodes->GetCoord(iPoint, 0) - 0.5) < 0.4)
        points.push_back(iPoint);
    }
  }

  const su2double area = 0.25;
  const su2double nu = flow_nodes->GetLaminarViscosity(0) / flow_nodes->GetDensity(0);

  const auto wall_residual = [&](su2double nu_tilde) {
    for (const auto iPoint : points) nodes->SetSolution(iPoint, 0, nu_tilde);
    turb->LinSysRes.SetValZero();
    turb->Jacobian.SetValZero();
    if (!points.empty()) turb->BC_HeatFlux_Wall(geometry, test.solver, nullptr, nullptr, config, wall);
    return turb->LinSysRes;
  };

  SECTION("The wall flux balances the diffusion in the fluid") {
    /*--- The profile fulfills the wall condition. As nu_tilde << nu, its diffusive flux is the same at any height, thus
     * what enters the control volume of a wall point from the fluid has to leave through the wall. ---*/
    const su2double wall_value = 1e-6 * nu;
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint)
      nodes->SetSolution(iPoint, 0, wall_value * (1.0 + geometry->nodes->GetCoord(iPoint, 1) / distance));

    turb->LinSysRes.SetValZero();
    turb->Jacobian.SetValZero();
    turb->Upwind_Residual(geometry, test.solver, nullptr, config, MESH_0);
    const auto fluid = turb->LinSysRes;
    const auto residual = wall_residual(wall_value);

    for (const auto iPoint : points) {
      CHECK(fluid(iPoint, 0) < 0.0);
      CHECK(residual(iPoint, 0) / fluid(iPoint, 0) == Approx(-1.0).epsilon(1e-4));
    }
  }

  SECTION("Residual and Jacobian") {
    /*--- The residual is quadratic, central differences are exact. ---*/
    const su2double nu_tilde = 3.0 * nu, step = 0.1 * nu;
    const su2double flux = (nu + nu_tilde) / sigma * nu_tilde / distance;
    const auto upper = wall_residual(nu_tilde + step);
    const auto lower = wall_residual(nu_tilde - step);
    const auto residual = wall_residual(nu_tilde);

    for (const auto iPoint : points) {
      CHECK(residual(iPoint, 0) / (flux * area) == Approx(1.0));
      const su2double derivative = (upper(iPoint, 0) - lower(iPoint, 0)) / (2.0 * step);
      CHECK(*turb->Jacobian.GetBlock(iPoint, iPoint) / derivative == Approx(1.0));
    }
  }

  if (negative_sa) {
    SECTION("Negative values") {
      /*--- fn is 1/3 for nu_tilde = -2 nu and -0.6 for nu_tilde = -4 nu. The diffusion coefficient stays positive, and
       * the residual is negative, which moves nu_tilde towards 0. ---*/
      const std::vector<std::pair<su2double, su2double>> values = {{-2.0, 1.0 / 3.0}, {-4.0, 3.4}};
      for (const auto& value : values) {
        const su2double coefficient = value.second * nu / sigma / distance;
        const auto residual = wall_residual(value.first * nu);

        for (const auto iPoint : points) {
          CHECK(residual(iPoint, 0) / (coefficient * nu * area) == Approx(SU2_TYPE::GetValue(value.first)));
          CHECK(*turb->Jacobian.GetBlock(iPoint, iPoint) / (coefficient * area) == Approx(1.0));
        }
      }
    }
  }

  delete turb;
}
