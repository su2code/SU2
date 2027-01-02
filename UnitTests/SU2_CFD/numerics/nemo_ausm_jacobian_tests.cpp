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

      /*--- A stream that slows down, subsonic normal to the face. The Jacobians are approximate, their error is about
       0.2 here and can be larger on other faces. It is above 0.3 if M_L or M_R is zero, and 0.8 without the pressure
       diffusion. ---*/
      const NEMOFaceState slow_u = {10000.0, 1200.0, 1300.0, fixture.Velocity(direction * 800.0, 500.0)};
      const NEMOFaceState slow_d = {10500.0, 1300.0, 1400.0, fixture.Velocity(direction * 200.0, 400.0)};
      CHECK(error(direction, slow_u, slow_d) < 0.3);

      /*--- Two streams that meet, as across a strong shock. The Jacobians are less accurate here, the error is about
       0.61. Without the pressure diffusion it is smaller, 0.35, because the terms that are still neglected (soundspeed,
       alpha and beta) have the opposite sign and cancel a part of it. This is only an upper limit for such a face, the
       other checks find the terms that are missing. ---*/
      const NEMOFaceState meet_u = {10000.0, 1200.0, 1950.0, fixture.Velocity(direction * 1350.0, -150.0)};
      const NEMOFaceState meet_d = {6000.0, 2050.0, 1250.0, fixture.Velocity(direction * -450.0, -200.0)};
      CHECK(error(direction, meet_u, meet_d) < 0.7);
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

TEST_CASE("The NEMO AUSM+-up2 Jacobians include the pressure diffusion of the mass flux", "[NEMO][Jacobian]") {
  for (const unsigned short nDim : {2, 3}) {
    for (const bool lowSpeed : {false, true}) {
      NEMOConvectionFixture fixture(nDim, lowSpeed ? "0.05" : "5.0");
      CUpwAUSMPLUSUP2_NEMO ausmPlusUp2(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad,
                                       fixture.config.get());
      const auto nSpecies = fixture.nSpecies;
      const su2double area = GeometryToolbox::Norm(nDim, fixture.normal.data());

      /*--- Relative error of the derivative of the mass flux, along a change dU of the variables of one point. ---*/
      auto relativeError = [&](const NEMOFaceState& state_i, const NEMOFaceState& state_j, bool pointJ,
                               const std::vector<su2double>& dU) -> su2double {
        const std::vector<su2double> U[2] = {fixture.Conservatives(state_i), fixture.Conservatives(state_j)};
        fixture.Tve_start[0] = state_i.temperature_ve;
        fixture.Tve_start[1] = state_j.temperature_ve;

        su2double analytic = 0.0, numeric = 0.0;
        {
          const auto residual = fixture.Evaluate(ausmPlusUp2, U[0], U[1]);
          const auto jacobian = pointJ ? residual.jacobian_j : residual.jacobian_i;
          for (auto iSpecies = 0u; iSpecies < nSpecies; iSpecies++)
            for (auto iVar = 0u; iVar < fixture.nVar; iVar++) analytic += jacobian[iSpecies][iVar] * dU[iVar];
        }
        for (const su2double sign : {1.0, -1.0}) {
          std::vector<su2double> V[2] = {U[0], U[1]};
          for (auto iVar = 0u; iVar < fixture.nVar; iVar++) V[pointJ][iVar] += sign * dU[iVar];
          const auto residual = fixture.Evaluate(ausmPlusUp2, V[0], V[1]);
          for (auto iSpecies = 0u; iSpecies < nSpecies; iSpecies++) numeric += 0.5 * sign * residual.residual[iSpecies];
        }
        return std::fabs(analytic / numeric - 1.0);
      };

      for (const su2double direction : {1.0, -1.0}) {
        for (const bool pointJ : {false, true}) {
          INFO("nDim = " << nDim << ", low speed = " << lowSpeed << ", direction = " << direction
                         << ", point j = " << pointJ);
          std::vector<su2double> dU(fixture.nVar, 0.0);

          /*--- The total energy changes only the pressure. For a flow along the face, nearly all of its effect on the
           mass flux comes from the pressure difference in the interface Mach number. This term grows like the inverse
           of a low freestream Mach number. ---*/
          const NEMOFaceState along_i = {10000.0, 1000.0, 1100.0,
                                         fixture.Velocity(direction * 20.0, lowSpeed ? 30.0 : 2500.0)};
          const NEMOFaceState along_j = {lowSpeed ? 10010.0 : 11000.0, 1050.0, 1150.0,
                                         fixture.Velocity(direction * 30.0, lowSpeed ? 40.0 : 2400.0)};
          dU[nSpecies + nDim] = 1.0;
          CHECK(relativeError(along_i, along_j, pointJ, dU) < 0.1);

          /*--- The normal momentum, for a stream that slows down. The error is about 0.2, from alpha and beta. It is
           larger if M_L and M_R are swapped. ---*/
          if (lowSpeed) continue;
          const NEMOFaceState fast = {10000.0, 1200.0, 1300.0, fixture.Velocity(direction * 900.0, 500.0)};
          const NEMOFaceState slow = {10000.0, 1300.0, 1400.0, fixture.Velocity(direction * 40.0, 400.0)};
          dU.assign(fixture.nVar, 0.0);
          for (auto iDim = 0u; iDim < nDim; iDim++) dU[nSpecies + iDim] = 1e-3 * fixture.normal[iDim] / area;
          CHECK((direction > 0 ? relativeError(fast, slow, pointJ, dU) : relativeError(slow, fast, pointJ, dU)) < 0.3);
        }
      }
    }
  }
}

TEST_CASE("The NEMO AUSM+-up2 Jacobians treat the three directions in the same way", "[NEMO][Jacobian]") {
  const unsigned short nDim = 3;
  NEMOConvectionFixture fixture(nDim, "5.0");
  CUpwAUSMPLUSUP2_NEMO ausmPlusUp2(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
  const auto nVar = fixture.nVar;
  const auto nSpecies = fixture.nSpecies;

  /*--- Move the components of a vector to the next axes. ---*/
  auto shift = [&](const std::vector<su2double>& vec, unsigned short nShift) {
    std::vector<su2double> shifted(nDim);
    for (auto iDim = 0u; iDim < nDim; iDim++) shifted[(iDim + nShift) % nDim] = vec[iDim];
    return shifted;
  };
  /*--- New position of a conservative variable. ---*/
  auto index = [&](unsigned short iVar, unsigned short nShift) -> unsigned short {
    const bool momentum = iVar >= nSpecies && iVar < nSpecies + nDim;
    return momentum ? nSpecies + (iVar - nSpecies + nShift) % nDim : iVar;
  };

  /*--- Faces along an axis and one that is not. The velocities have three different components. ---*/
  const std::vector<su2double> normals[] = {{0.5, 0.0, 0.0}, {0.2, 0.3, 0.6}};
  const std::pair<NEMOFaceState, NEMOFaceState> faces[] = {
      /*--- Supersonic normal to both faces, in the same direction: the Jacobians are exact. ---*/
      {{5000.0, 900.0, 1200.0, {2000.0, 1500.0, 1800.0}}, {5600.0, 950.0, 1150.0, {2100.0, 1400.0, 1700.0}}},
      /*--- Two streams that meet. ---*/
      {{10000.0, 1200.0, 1950.0, {500.0, 650.0, 300.0}}, {6000.0, 2050.0, 1250.0, {-250.0, 350.0, -400.0}}}};

  for (const auto& normal : normals) {
    for (const auto& face : faces) {
      const bool exact = &face == &faces[0];
      std::vector<su2double> reference;

      for (const unsigned short nShift : {0, 1, 2}) {
        INFO("normal = " << normal[0] << " " << normal[1] << " " << normal[2] << ", shift = " << nShift
                         << ", supersonic = " << exact);
        NEMOFaceState state_i = face.first, state_j = face.second;
        state_i.velocity = shift(state_i.velocity, nShift);
        state_j.velocity = shift(state_j.velocity, nShift);
        fixture.normal = shift(normal, nShift);
        if (exact) CHECK(fixture.JacobianError(ausmPlusUp2, state_i, state_j, 1e-4) < 5e-5);

        fixture.Tve_start[0] = state_i.temperature_ve;
        fixture.Tve_start[1] = state_j.temperature_ve;
        const auto residual =
            fixture.Evaluate(ausmPlusUp2, fixture.Conservatives(state_i), fixture.Conservatives(state_j));
        std::vector<su2double> jacobian;
        for (const auto* block : {residual.jacobian_i, residual.jacobian_j})
          for (auto iVar = 0u; iVar < nVar; iVar++)
            for (auto jVar = 0u; jVar < nVar; jVar++)
              jacobian.push_back(block[index(iVar, nShift)][index(jVar, nShift)]);

        if (nShift == 0) {
          reference = jacobian;
          continue;
        }
        /*--- Compare each row with its largest entry. ---*/
        su2double error = 0.0;
        for (auto iRow = 0u; iRow < 2u * nVar; iRow++) {
          su2double rowScale = 0.0, rowError = 0.0;
          for (auto jVar = 0u; jVar < nVar; jVar++) {
            rowScale = std::max(rowScale, std::fabs(reference[iRow * nVar + jVar]));
            rowError = std::max(rowError, std::fabs(jacobian[iRow * nVar + jVar] - reference[iRow * nVar + jVar]));
          }
          if (rowScale > 0.0)
            error = std::max(error, rowError / rowScale);
          else
            CHECK(rowError == 0.0);
        }
        CHECK(error < 1e-10);
      }
    }
  }
}
