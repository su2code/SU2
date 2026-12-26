/*!
 * \file nemo_ausmplusm_tests.cpp
 * \brief Flux and Jacobians of the AUSM+M scheme of the NEMO solver.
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

TEST_CASE("The Jacobians of NEMO AUSM+M agree with finite differences of the flux", "[NEMO][Jacobian]") {
  /*--- The truncation error of the finite differences is below 5e-6 for all states. ---*/
  const su2double relStep = 1e-4, tolerance = 2e-5;

  /*--- With a supersonic MACH_NUMBER the scaling function f0 is always 1. ---*/
  for (const auto* mach : {"0.5", "5.0"}) {
    for (const unsigned short nDim : {2, 3}) {
      NEMOConvectionFixture fixture(nDim, mach);
      CUpwAUSMPLUSM_NEMO scheme(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());

      /*--- Add states for the terms that are only present in AUSM+M: the largest Mach number on either side of a
       * subsonic face, the lower limit of f0, a mass flux against the velocity, and supersonic streams that collide.
       * Also add streams at Mach 5, normal and almost tangential to the face. ---*/
      auto faceCases = FaceCases(fixture);
      const std::vector<NEMOFaceCase> extraCases = {
          {"subsonic compression, from i to j",
           {18000.0, 2300.0, 2250.0, fixture.Velocity(700.0, 200.0)},
           {26000.0, 2500.0, 2300.0, fixture.Velocity(300.0, 150.0)}},
          {"subsonic compression, from j to i",
           {26000.0, 2500.0, 2300.0, fixture.Velocity(-300.0, 150.0)},
           {18000.0, 2300.0, 2250.0, fixture.Velocity(-700.0, 200.0)}},
          {"low Mach number, one normal velocity is zero",
           {20000.0, 2500.0, 2300.0, fixture.Velocity(60.0, 30.0)},
           {19500.0, 2450.0, 2350.0, fixture.Velocity(0.0, 50.0)}},
          {"pressure jump against the velocity, from i to j",
           {10000.0, 2000.0, 1900.0, fixture.Velocity(30.0, 100.0)},
           {30000.0, 2300.0, 2200.0, fixture.Velocity(60.0, -100.0)}},
          {"pressure jump against the velocity, from j to i",
           {30000.0, 2300.0, 2200.0, fixture.Velocity(-60.0, -100.0)},
           {10000.0, 2000.0, 1900.0, fixture.Velocity(-30.0, 100.0)}},
          {"supersonic streams that collide, i is faster",
           {1000.0, 300.0, 300.0, fixture.Velocity(1900.0, 400.0)},
           {1200.0, 320.0, 310.0, fixture.Velocity(-1700.0, -300.0)}},
          {"supersonic streams that collide, j is faster",
           {1200.0, 320.0, 310.0, fixture.Velocity(1700.0, -300.0)},
           {1000.0, 300.0, 300.0, fixture.Velocity(-1900.0, 400.0)}},
          {"Mach 5 normal to the face, from i to j",
           {1000.0, 300.0, 300.0, fixture.Velocity(1850.0, 200.0)},
           {1200.0, 320.0, 310.0, fixture.Velocity(1800.0, 250.0)}},
          {"Mach 5 normal to the face, from j to i",
           {1200.0, 320.0, 310.0, fixture.Velocity(-1800.0, 250.0)},
           {1000.0, 300.0, 300.0, fixture.Velocity(-1850.0, 200.0)}},
          {"Mach 5 almost tangential to the face, from i to j",
           {5000.0, 1500.0, 1500.0, fixture.Velocity(300.0, 4100.0)},
           {5600.0, 1550.0, 1530.0, fixture.Velocity(390.0, 4000.0)}},
          {"Mach 5 almost tangential to the face, from j to i",
           {5600.0, 1550.0, 1530.0, fixture.Velocity(-390.0, 4000.0)},
           {5000.0, 1500.0, 1500.0, fixture.Velocity(-300.0, 4100.0)}},
      };
      faceCases.insert(faceCases.end(), extraCases.begin(), extraCases.end());

      /*--- Only velocity diffusion, both velocity and pressure diffusion, only pressure diffusion. ---*/
      for (const su2double sensor : {0.0, 0.6, 1.0}) {
        fixture.sensor = sensor;
        for (const auto& faceCase : faceCases) {
          INFO("MACH_NUMBER = " << mach << ", nDim = " << nDim << ", sensor = " << sensor << ", " << faceCase.name);
          CHECK(fixture.JacobianError(scheme, faceCase.state_i, faceCase.state_j, relStep) < tolerance);
        }
      }
    }
  }
}

TEST_CASE("The Jacobians of NEMO AUSM+M use the gamma of each state", "[NEMO][Jacobian]") {
  /*--- The gamma of the two states only differs if their composition does. ---*/
  NEMOConvectionFixture fixture(2, "0.5");
  fixture.sensor = 0.6;
  CUpwAUSMPLUSM_NEMO scheme(2, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
  const unsigned nSpecies = fixture.nSpecies;
  const auto nDim = fixture.nDim;
  const auto nVar = fixture.nVar;

  const su2double massFrac[2][5] = {{0.70, 0.15, 0.03, 0.02, 0.10}, {0.45, 0.03, 0.02, 0.25, 0.25}};
  const NEMOFaceState states[2] = {{20000.0, 2500.0, 2300.0, fixture.Velocity(450.0, 200.0)},
                                   {18000.0, 2400.0, 2350.0, fixture.Velocity(520.0, 150.0)}};

  std::vector<su2double> U[2];
  for (auto iPoint = 0u; iPoint < 2; iPoint++) {
    const auto& state = states[iPoint];
    fixture.fluidModel->SetTDStatePTTv(state.pressure, massFrac[iPoint], state.temperature, state.temperature_ve);
    const su2double rho = fixture.fluidModel->GetDensity();
    const auto& energies = fixture.fluidModel->ComputeMixtureEnergies();
    for (auto iSpecies = 0u; iSpecies < nSpecies; iSpecies++) U[iPoint].push_back(rho * massFrac[iPoint][iSpecies]);
    for (auto iDim = 0u; iDim < nDim; iDim++) U[iPoint].push_back(rho * state.velocity[iDim]);
    U[iPoint].push_back(rho * (energies[0] + 0.5 * GeometryToolbox::SquaredNorm(nDim, state.velocity.data())));
    U[iPoint].push_back(rho * energies[1]);
    fixture.Tve_start[iPoint] = state.temperature_ve;
  }

  /*--- Change of the flux for a relative change of the density, due to one species at a time. ---*/
  const su2double relStep = 1e-4;
  for (auto iPoint = 0u; iPoint < 2; iPoint++) {
    for (auto jSpecies = 0u; jSpecies < nSpecies; jSpecies++) {
      std::vector<su2double> analytic(nVar), numeric(nVar);
      const auto residual = fixture.Evaluate(scheme, U[0], U[1]);
      const su2double rho = fixture.nodes->GetDensity(iPoint), a = fixture.nodes->GetSoundSpeed(iPoint);
      const auto* const* jacobian = iPoint == 0 ? residual.jacobian_i : residual.jacobian_j;
      for (auto iVar = 0u; iVar < nVar; iVar++) analytic[iVar] = jacobian[iVar][jSpecies] * rho;

      for (const su2double sign : {1.0, -1.0}) {
        std::vector<su2double> Up[2] = {U[0], U[1]};
        Up[iPoint][jSpecies] += sign * relStep * rho;
        const auto perturbed = fixture.Evaluate(scheme, Up[0], Up[1]);
        for (auto iVar = 0u; iVar < nVar; iVar++) numeric[iVar] += sign * perturbed.residual[iVar] / (2.0 * relStep);
      }

      for (auto iVar = 0u; iVar < nVar; iVar++) {
        INFO("iPoint = " << iPoint << ", iVar = " << iVar << ", jSpecies = " << jSpecies);
        const su2double scale = (iVar < nSpecies) ? rho * a : (iVar < nSpecies + nDim) ? rho * a * a : rho * a * a * a;
        CHECK(SU2_TYPE::GetValue(analytic[iVar]) ==
              Approx(SU2_TYPE::GetValue(numeric[iVar])).margin(SU2_TYPE::GetValue(1e-5 * scale)));
      }
    }
  }
}
