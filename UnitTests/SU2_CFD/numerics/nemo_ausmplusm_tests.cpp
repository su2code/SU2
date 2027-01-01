/*!
 * \file nemo_ausmplusm_tests.cpp
 * \brief Consistency and symmetry of the NEMO AUSM+M flux.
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

namespace {
/*!
 * \brief Flux of AUSM+M and, for comparison, the physical flux of the left state.
 */
struct AUSMPlusMFlux {
  std::vector<su2double> numerical, physical;
  su2double scaleMomentum; /*!< \brief Pressure and momentum flux of the left state. */
};

bool IsMomentum(const NEMOConvectionFixture& fixture, unsigned long iVar) {
  const unsigned long firstMomentum = fixture.nSpecies;
  return iVar >= firstMomentum && iVar < firstMomentum + fixture.nDim;
}

AUSMPlusMFlux ComputeFlux(NEMOConvectionFixture& fixture, CNumerics& numerics, const NEMOFaceState& state_i,
                          const NEMOFaceState& state_j) {
  const auto nDim = fixture.nDim, nVar = fixture.nVar, nSpecies = fixture.nSpecies;
  const auto U_i = fixture.Conservatives(state_i);
  const auto U_j = fixture.Conservatives(state_j);
  fixture.Tve_start[0] = state_i.temperature_ve;
  fixture.Tve_start[1] = state_j.temperature_ve;

  AUSMPlusMFlux flux;
  const auto residual = fixture.Evaluate(numerics, U_i, U_j);
  flux.numerical.assign(residual.residual, residual.residual + nVar);

  const su2double volumeFlux = GeometryToolbox::DotProduct(nDim, state_i.velocity.data(), fixture.normal.data());
  const su2double pressure = fixture.nodes->GetPressure(0);
  for (auto iVar = 0u; iVar < nVar; iVar++) flux.physical.push_back(U_i[iVar] * volumeFlux);
  for (auto iDim = 0u; iDim < nDim; iDim++) flux.physical[nSpecies + iDim] += pressure * fixture.normal[iDim];
  flux.physical[nSpecies + nDim] += pressure * volumeFlux;

  const su2double area = GeometryToolbox::Norm(nDim, fixture.normal.data());
  flux.scaleMomentum =
      area * (pressure + fixture.nodes->GetDensity(0) * GeometryToolbox::SquaredNorm(nDim, state_i.velocity.data()));
  return flux;
}
}  // namespace

TEST_CASE("NEMO AUSM+M gives the physical flux for two equal states", "[NEMO][AUSMPLUSM]") {
  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "5.0");
    CUpwAUSMPLUSM_NEMO ausm(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());

    /*--- The velocity diffusion term is only active for sensors below 1, i.e. near shocks. ---*/
    for (const su2double sensor : {0.0, 0.5, 1.0}) {
      for (const su2double normalVel : {-450.0, 45.0, 450.0}) {
        fixture.sensor = sensor;
        const NEMOFaceState state = {20000.0, 2500.0, 2300.0, fixture.Velocity(normalVel, 200.0)};
        const auto flux = ComputeFlux(fixture, ausm, state, state);
        INFO("nDim = " << nDim << ", sensor = " << sensor << ", normal velocity = " << normalVel);
        for (auto iVar = 0u; iVar < fixture.nVar; iVar++) {
          const su2double scale = IsMomentum(fixture, iVar) ? flux.scaleMomentum : std::fabs(flux.physical[iVar]) + EPS;
          INFO("iVar = " << iVar);
          CHECK(std::fabs(flux.numerical[iVar] - flux.physical[iVar]) < 1e-10 * scale);
        }
      }
    }
  }
}

TEST_CASE("NEMO AUSM+M does not depend on the direction of the edge", "[NEMO][AUSMPLUSM]") {
  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "5.0");
    CUpwAUSMPLUSM_NEMO ausm(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
    const NEMOFaceState state_i = {20000.0, 2500.0, 2300.0, fixture.Velocity(450.0, 200.0)};
    const NEMOFaceState state_j = {26000.0, 2900.0, 2400.0, fixture.Velocity(300.0, 260.0)};

    for (const su2double sensor : {0.0, 0.5, 1.0}) {
      fixture.sensor = sensor;
      const auto forward = ComputeFlux(fixture, ausm, state_i, state_j);
      for (auto& component : fixture.normal) component = -component;
      const auto backward = ComputeFlux(fixture, ausm, state_j, state_i);
      for (auto& component : fixture.normal) component = -component;

      INFO("nDim = " << nDim << ", sensor = " << sensor);
      for (auto iVar = 0u; iVar < fixture.nVar; iVar++) {
        const su2double scale = IsMomentum(fixture, iVar) ? forward.scaleMomentum : std::fabs(forward.numerical[iVar]);
        INFO("iVar = " << iVar);
        CHECK(std::fabs(forward.numerical[iVar] + backward.numerical[iVar]) < 1e-10 * scale);
      }
    }
  }
}
