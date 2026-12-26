/*!
 * \file nemo_ausmplusm_tests.cpp
 * \brief Flux of the AUSM+M scheme of the NEMO solver.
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

#include "NEMOConvectionFixture.hpp"
#include "../../../SU2_CFD/include/numerics/NEMO/convection/ausm_slau.hpp"

TEST_CASE("The flux of NEMO AUSM+M does not depend on the orientation of the edge", "[NEMO]") {
  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "0.5");
    fixture.sensor = 0.6;
    CUpwAUSMPLUSM_NEMO scheme(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());

    for (const auto& faceCase : FaceCases(fixture)) {
      INFO("nDim = " << nDim << ", " << faceCase.name);
      const auto flux = fixture.Flux(scheme, faceCase.state_i, faceCase.state_j);
      for (auto& component : fixture.normal) component *= -1.0;
      const auto reversed = fixture.Flux(scheme, faceCase.state_j, faceCase.state_i);
      for (auto& component : fixture.normal) component *= -1.0;
      for (auto iVar = 0u; iVar < fixture.nVar; iVar++) {
        INFO("iVar = " << iVar);
        CHECK(SU2_TYPE::GetValue(reversed[iVar]) == Approx(-SU2_TYPE::GetValue(flux[iVar])).margin(1e-8));
      }
    }
  }
}

TEST_CASE("The mass flux of NEMO AUSM+M does not depend on the tangential velocity", "[NEMO]") {
  NEMOConvectionFixture fixture(2, "5.0");
  fixture.sensor = 0.6;
  CUpwAUSMPLUSM_NEMO scheme(2, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());

  const auto massFlux = [&](su2double tangentVel) {
    const auto flux = fixture.Flux(scheme, {9000.0, 1500.0, 1400.0, fixture.Velocity(900.0, tangentVel)},
                                   {11000.0, 1650.0, 1450.0, fixture.Velocity(650.0, tangentVel)});
    su2double sum = 0.0;
    for (auto iSpecies = 0u; iSpecies < fixture.nSpecies; iSpecies++) sum += flux[iSpecies];
    return SU2_TYPE::GetValue(sum);
  };
  CHECK(massFlux(1500.0) == Approx(massFlux(0.0)));
}

TEST_CASE("NEMO AUSM+M gives the hand-computed flux of two opposite streams", "[NEMO]") {
  /*--- The states are equal but for the sign of the velocity, hence the Mach numbers are m and -m, the split Mach
   * numbers cancel and there is no mass flux. Both split pressures are p = 0.25 (m + 1)^2 (2 - m) + 3/16 m (m^2 - 1)^2.
   * The momentum flux is P (1 + f0 (2 p - 1)) in the normal direction, plus the velocity diffusion
   * -g gamma P / a p^2 (u_j - u_i), where the difference of the velocities is -2 u_i. ---*/
  const double normalVel = 400.0, tangentVel = 700.0, pressure = 20000.0, machRef = 0.5, sensor = 0.6;
  NEMOConvectionFixture fixture(2, "0.5");
  fixture.sensor = sensor;
  CUpwAUSMPLUSM_NEMO scheme(2, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
  const auto flux = fixture.Flux(scheme, {pressure, 2500.0, 2300.0, fixture.Velocity(normalVel, tangentVel)},
                                 {pressure, 2500.0, 2300.0, fixture.Velocity(-normalVel, -tangentVel)});

  const double gamma = SU2_TYPE::GetValue(fixture.nodes->GetGamma(0));
  const double density = SU2_TYPE::GetValue(fixture.nodes->GetDensity(0));

  /*--- Critical speed of sound for the normal velocity. ---*/
  const double a2 = gamma * pressure / density;
  const double a = sqrt(2.0 / (gamma + 1.0) * a2 + (gamma - 1.0) / (gamma + 1.0) * normalVel * normalVel);
  REQUIRE(a > normalVel);
  const double m = normalVel / a;
  const double p = 0.25 * pow(m + 1.0, 2) * (2.0 - m) + 3.0 / 16.0 * m * pow(m * m - 1.0, 2);
  const double f0 = std::max(0.5 * (1.0 - cos(PI_NUMBER * m)), machRef * machRef);
  const double g = 0.5 * (1.0 + cos(PI_NUMBER * sensor));
  const double diffusion = 2.0 * g * gamma * pressure / a * p * p;

  /*--- The normal of the face is (0.3, 0.4), its area 0.5 and the tangent (-0.8, 0.6). ---*/
  const double fluxNormal = 0.5 * (pressure * (1.0 + f0 * (2.0 * p - 1.0)) + diffusion * normalVel);
  const double fluxTangent = 0.5 * diffusion * tangentVel;
  for (auto iSpecies = 0u; iSpecies < fixture.nSpecies; iSpecies++)
    CHECK(SU2_TYPE::GetValue(flux[iSpecies]) == Approx(0.0).margin(1e-8));
  CHECK(SU2_TYPE::GetValue(flux[fixture.nSpecies]) == Approx(0.6 * fluxNormal - 0.8 * fluxTangent).epsilon(1e-8));
  CHECK(SU2_TYPE::GetValue(flux[fixture.nSpecies + 1]) == Approx(0.8 * fluxNormal + 0.6 * fluxTangent).epsilon(1e-8));
}
