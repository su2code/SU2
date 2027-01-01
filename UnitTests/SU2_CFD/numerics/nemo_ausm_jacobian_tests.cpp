/*!
 * \file nemo_ausm_jacobian_tests.cpp
 * \brief Jacobians of the NEMO AUSM+-up2 scheme.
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

#include "NEMOConvectionFixture.hpp"
#include "../../../SU2_CFD/include/numerics/NEMO/convection/ausm_slau.hpp"

TEST_CASE("The Jacobians of NEMO AUSM+-up2 agree with finite differences of the flux", "[NEMO][Jacobian]") {
  const su2double relStep = 1e-4;

  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "5.0");
    CUpwAUSMPLUSUP2_NEMO ausmPlusUp2(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());

    auto error = [&](su2double direction, const NEMOFaceState& upwind, const NEMOFaceState& downwind) -> su2double {
      /*--- With the opposite direction the two states also swap sides. ---*/
      return direction > 0 ? fixture.JacobianError(ausmPlusUp2, upwind, downwind, relStep)
                           : fixture.JacobianError(ausmPlusUp2, downwind, upwind, relStep);
    };

    for (const su2double direction : {1.0, -1.0}) {
      INFO("nDim = " << nDim << ", direction = " << direction);

      /*--- Supersonic flow normal to the face, the same direction on both sides: the Jacobians are exact. ---*/
      const NEMOFaceState fast_u = {5000.0, 900.0, 1200.0, fixture.Velocity(direction * 2200.0, 500.0)};
      const NEMOFaceState fast_d = {5600.0, 950.0, 1150.0, fixture.Velocity(direction * 2100.0, 650.0)};
      CHECK(error(direction, fast_u, fast_d) < 5e-5);

      /*--- Two streams that meet. The Jacobians are approximate, their error is about 0.35 here and can be larger on
       other faces. It is 0.6 or more if M_L and M_R are zero, swapped, or if one of them is missing. ---*/
      const NEMOFaceState meet_u = {10000.0, 1200.0, 1950.0, fixture.Velocity(direction * 1350.0, -150.0)};
      const NEMOFaceState meet_d = {6000.0, 2050.0, 1250.0, fixture.Velocity(direction * -450.0, -200.0)};
      CHECK(error(direction, meet_u, meet_d) < 0.48);
    }
  }
}

TEST_CASE("The NEMO AUSM+-up2 Jacobians include the pressure of faces along the flow", "[NEMO][Jacobian]") {
  /*--- Normal momentum flux with respect to the normal momentum of each point. With a small normal velocity and a large
   tangential one, the velocity term of the pressure flux gives most of it. ---*/
  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "5.0");
    CUpwAUSMPLUSUP2_NEMO ausmPlusUp2(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
    const auto nSpecies = fixture.nSpecies;
    const su2double area = GeometryToolbox::Norm(nDim, fixture.normal.data());
    std::vector<su2double> unitNormal(nDim);
    for (auto iDim = 0u; iDim < nDim; iDim++) unitNormal[iDim] = fixture.normal[iDim] / area;

    auto relativeError = [&](const NEMOFaceState& state_i, const NEMOFaceState& state_j, bool pointJ) -> su2double {
      const std::vector<su2double> U[2] = {fixture.Conservatives(state_i), fixture.Conservatives(state_j)};
      fixture.Tve_start[0] = state_i.temperature_ve;
      fixture.Tve_start[1] = state_j.temperature_ve;

      su2double analytic = 0.0, step = 0.0;
      {
        const auto residual = fixture.Evaluate(ausmPlusUp2, U[0], U[1]);
        const auto jacobian = pointJ ? residual.jacobian_j : residual.jacobian_i;
        for (auto iDim = 0u; iDim < nDim; iDim++)
          for (auto jDim = 0u; jDim < nDim; jDim++)
            analytic += unitNormal[iDim] * jacobian[nSpecies + iDim][nSpecies + jDim] * unitNormal[jDim];
        step = 1e-4 * fixture.nodes->GetDensity(pointJ) * fixture.nodes->GetSoundSpeed(pointJ);
      }

      su2double numeric = 0.0;
      for (const su2double sign : {1.0, -1.0}) {
        std::vector<su2double> V[2] = {U[0], U[1]};
        for (auto iDim = 0u; iDim < nDim; iDim++) V[pointJ][nSpecies + iDim] += sign * step * unitNormal[iDim];
        const auto residual = fixture.Evaluate(ausmPlusUp2, V[0], V[1]);
        for (auto iDim = 0u; iDim < nDim; iDim++)
          numeric += sign * residual.residual[nSpecies + iDim] * unitNormal[iDim] / (2.0 * step);
      }
      return std::fabs(analytic / numeric - 1.0);
    };

    for (const su2double direction : {1.0, -1.0}) {
      const std::pair<NEMOFaceState, NEMOFaceState> faces[] = {
          /*--- Hypersonic flow along the face, similar pressures. ---*/
          {{10000.0, 1000.0, 1100.0, fixture.Velocity(direction * 60.0, 2500.0)},
           {11000.0, 1050.0, 1150.0, fixture.Velocity(direction * 40.0, 2400.0)}},
          /*--- Large pressure difference, which has opposite signs for the two points. ---*/
          {{50000.0, 1000.0, 1100.0, fixture.Velocity(direction * 150.0, 600.0)},
           {10000.0, 1050.0, 1150.0, fixture.Velocity(direction * 150.0, 500.0)}}};
      for (const auto& face : faces) {
        for (const bool pointJ : {false, true}) {
          INFO("nDim = " << nDim << ", direction = " << direction << ", point j = " << pointJ);
          /*--- The error is about 0.2, from the terms that the Jacobians neglect. ---*/
          CHECK((direction > 0 ? relativeError(face.first, face.second, pointJ)
                               : relativeError(face.second, face.first, pointJ)) < 0.3);
        }
      }
    }
  }
}
