/*!
 * \file nemo_ausmplusm_tests.cpp
 * \brief Consistency and symmetry of the NEMO AUSM+M flux, and its Jacobians.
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

TEST_CASE("NEMO AUSM+M preserves a stationary oblique shock", "[NEMO][AUSMPLUSM]") {
  /*--- The frozen gas has a constant gamma, hence the Rankine-Hugoniot relations of a perfect gas for the Mach number
   * normal to the shock. The tangential velocity and Tve do not change, and the flux is the same on both sides. ---*/
  const su2double pressure = 1000.0, temperature = 300.0, temperature_ve = 400.0, tangentVel = 1200.0;

  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "5.0");
    CUpwAUSMPLUSM_NEMO ausm(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
    fixture.fluidModel->SetTDStatePTTv(pressure, fixture.massFrac, temperature, temperature_ve);
    const su2double gamma = fixture.fluidModel->ComputeGamma();
    const su2double soundSpeed = fixture.fluidModel->ComputeSoundSpeed();

    for (const su2double mach : {1.5, 3.0}) {
      const su2double pressureRatio = 1.0 + 2.0 * gamma / (gamma + 1.0) * (mach * mach - 1.0);
      const su2double densityRatio = (gamma + 1.0) * mach * mach / ((gamma - 1.0) * mach * mach + 2.0);

      /*--- The flow goes from i to j or from j to i. ---*/
      for (const su2double direction : {1.0, -1.0}) {
        const su2double normalVel = direction * mach * soundSpeed;
        const NEMOFaceState upstream = {pressure, temperature, temperature_ve, fixture.Velocity(normalVel, tangentVel)};
        const NEMOFaceState downstream = {pressure * pressureRatio, temperature * pressureRatio / densityRatio,
                                          temperature_ve, fixture.Velocity(normalVel / densityRatio, tangentVel)};
        const auto& state_i = direction > 0.0 ? upstream : downstream;
        const auto& state_j = direction > 0.0 ? downstream : upstream;

        for (const su2double sensor : {0.0, 0.5, 1.0}) {
          fixture.sensor = sensor;
          const auto flux = ComputeFlux(fixture, ausm, state_i, state_j);
          INFO("nDim = " << nDim << ", Mach = " << mach << ", direction = " << direction << ", sensor = " << sensor);
          for (auto iVar = 0u; iVar < fixture.nVar; iVar++) {
            const su2double scale = IsMomentum(fixture, iVar) ? flux.scaleMomentum : std::fabs(flux.physical[iVar]);
            INFO("iVar = " << iVar);
            CHECK(std::fabs(flux.numerical[iVar] - flux.physical[iVar]) < 1e-9 * scale);
          }
        }
      }
    }
  }
}

TEST_CASE("NEMO AUSM+M gives the hand-computed flux of two opposite streams", "[NEMO][AUSMPLUSM]") {
  /*--- The states only differ in the sign of the velocity, hence their Mach numbers are m and -m. The split Mach
   * numbers cancel, there is no mass flux. Both split pressures are p = 0.25 (m + 1)^2 (2 - m) + 3/16 m (m^2 - 1)^2 and
   * f0 = 1, which gives the momentum flux 2 p P in the normal direction. There is no velocity diffusion for a sensor
   * of 1. ---*/
  const su2double normalVel = 400.0, tangentVel = 700.0, pressure = 20000.0;
  NEMOConvectionFixture fixture(2, "5.0");
  CUpwAUSMPLUSM_NEMO ausm(2, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
  const auto flux = ComputeFlux(fixture, ausm, {pressure, 2500.0, 2300.0, fixture.Velocity(normalVel, tangentVel)},
                                {pressure, 2500.0, 2300.0, fixture.Velocity(-normalVel, -tangentVel)});

  /*--- Speed of sound where the velocity normal to the face is sonic. ---*/
  const su2double gamma = fixture.nodes->GetGamma(0);
  const su2double soundSpeed2 = gamma * pressure / fixture.nodes->GetDensity(0);
  const su2double critical2 = (2.0 * soundSpeed2 + (gamma - 1.0) * normalVel * normalVel) / (gamma + 1.0);
  const su2double m = normalVel / sqrt(critical2);
  REQUIRE(m < 1.0);
  const su2double p = 0.25 * pow(m + 1.0, 2) * (2.0 - m) + 3.0 / 16.0 * m * pow(m * m - 1.0, 2);

  for (auto iVar = 0u; iVar < fixture.nVar; iVar++) {
    INFO("iVar = " << iVar);
    if (IsMomentum(fixture, iVar)) {
      const su2double expected = 2.0 * p * pressure * fixture.normal[iVar - fixture.nSpecies];
      CHECK(std::fabs(flux.numerical[iVar] - expected) < 1e-10 * flux.scaleMomentum);
    } else {
      CHECK(std::fabs(flux.numerical[iVar]) < 1e-10 * std::fabs(flux.physical[iVar]));
    }
  }
}

TEST_CASE("The Jacobians of NEMO AUSM+M agree with finite differences of the flux", "[NEMO][AUSMPLUSM][Jacobian]") {
  const su2double relStep = 1e-4, tolerance = 2e-5;

  /*--- With a supersonic MACH_NUMBER the scaling function f0 is always 1. ---*/
  for (const auto* mach : {"0.5", "5.0"}) {
    for (const unsigned short nDim : {2, 3}) {
      NEMOConvectionFixture fixture(nDim, mach);
      CUpwAUSMPLUSM_NEMO ausm(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
      const auto Velocity = [&](su2double normalVel, su2double tangentVel) {
        return fixture.Velocity(normalVel, tangentVel);
      };

      struct FaceCase {
        std::string name;
        NEMOFaceState state_i, state_j;
      };
      const std::vector<FaceCase> faceCases = {
          {"subsonic, j is faster",
           {20000.0, 2500.0, 2300.0, Velocity(450.0, 200.0)},
           {18000.0, 2400.0, 2350.0, Velocity(520.0, 150.0)}},
          {"subsonic, i is faster",
           {18000.0, 2300.0, 2250.0, Velocity(700.0, 200.0)},
           {26000.0, 2500.0, 2300.0, Velocity(300.0, 150.0)}},
          {"low Mach number, one normal velocity is zero",
           {20000.0, 2500.0, 2300.0, Velocity(60.0, 30.0)},
           {19500.0, 2450.0, 2350.0, Velocity(0.0, 50.0)}},
          {"mass flux against the velocity",
           {10000.0, 2000.0, 1900.0, Velocity(30.0, 100.0)},
           {30000.0, 2300.0, 2200.0, Velocity(60.0, -100.0)}},
          {"supersonic",
           {5000.0, 900.0, 1200.0, Velocity(2200.0, 500.0)},
           {5600.0, 950.0, 1150.0, Velocity(2100.0, 650.0)}},
          {"supersonic, almost tangential to the face",
           {5000.0, 1500.0, 1500.0, Velocity(300.0, 4100.0)},
           {5600.0, 1550.0, 1530.0, Velocity(390.0, 4000.0)}},
          {"supersonic to subsonic",
           {9000.0, 1500.0, 1400.0, Velocity(900.0, -300.0)},
           {11000.0, 1650.0, 1450.0, Velocity(650.0, -250.0)}},
          {"subsonic to supersonic",
           {11000.0, 1650.0, 1450.0, Velocity(480.0, 250.0)},
           {9000.0, 1500.0, 1400.0, Velocity(950.0, 300.0)}},
          {"strong shock",
           {1000.0, 300.0, 300.0, Velocity(1900.0, 400.0)},
           {33000.0, 1900.0, 800.0, Velocity(350.0, 400.0)}},
          {"strong expansion, streams that separate",
           {30000.0, 2000.0, 1800.0, Velocity(-300.0, 100.0)},
           {3000.0, 1000.0, 1500.0, Velocity(500.0, -200.0)}},
          {"supersonic streams that collide",
           {1000.0, 300.0, 300.0, Velocity(1900.0, 400.0)},
           {1200.0, 320.0, 310.0, Velocity(-1700.0, -300.0)}},
      };

      /*--- The same states with the flow in the opposite direction. ---*/
      const auto Opposite = [](NEMOFaceState state) {
        for (auto& component : state.velocity) component = -component;
        return state;
      };

      /*--- Only velocity diffusion, both velocity and pressure diffusion, only pressure diffusion. ---*/
      for (const su2double sensor : {0.0, 0.5, 1.0}) {
        fixture.sensor = sensor;
        for (const auto& face : faceCases) {
          INFO("MACH_NUMBER = " << mach << ", nDim = " << nDim << ", sensor = " << sensor << ", " << face.name);
          CHECK(fixture.JacobianError(ausm, face.state_i, face.state_j, relStep) < tolerance);
          CHECK(fixture.JacobianError(ausm, Opposite(face.state_j), Opposite(face.state_i), relStep) < tolerance);
        }
      }
    }
  }
}

TEST_CASE("The Jacobians of NEMO AUSM+M use the gamma of each state", "[NEMO][AUSMPLUSM][Jacobian]") {
  /*--- The gamma of the two states only differs if their composition does. ---*/
  NEMOConvectionFixture fixture(2, "0.5");
  fixture.sensor = 0.6;
  CUpwAUSMPLUSM_NEMO ausm(2, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());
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
      const auto residual = fixture.Evaluate(ausm, U[0], U[1]);
      const su2double rho = fixture.nodes->GetDensity(iPoint), a = fixture.nodes->GetSoundSpeed(iPoint);
      const auto* const* jacobian = iPoint == 0 ? residual.jacobian_i : residual.jacobian_j;
      for (auto iVar = 0u; iVar < nVar; iVar++) analytic[iVar] = jacobian[iVar][jSpecies] * rho;

      for (const su2double sign : {1.0, -1.0}) {
        std::vector<su2double> Up[2] = {U[0], U[1]};
        Up[iPoint][jSpecies] += sign * relStep * rho;
        const auto perturbed = fixture.Evaluate(ausm, Up[0], Up[1]);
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
