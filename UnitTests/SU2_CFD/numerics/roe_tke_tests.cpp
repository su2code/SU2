/*!
 * \file roe_tke_tests.cpp
 * \brief Roe eigenvector matrices with the turbulent kinetic energy of SST in the total energy.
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
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/common.hpp"
#include <cmath>
#include <memory>
#include <sstream>
#include "../../../SU2_CFD/include/numerics/flow/convection/roe.hpp"
#include "../../../SU2_CFD/include/numerics/flow/convection/fvs.hpp"

namespace {

constexpr su2double gammaSST = 1.4;

std::unique_ptr<CConfig> MakeConfig(bool implicit = true) {
  std::stringstream options;
  options << "SOLVER= EULER\nCONV_NUM_METHOD_FLOW= ROE\nENTROPY_FIX_COEFF= 0.0\nROE_KAPPA= 0.5\n";
  options << "TIME_DISCRE_FLOW= " << (implicit ? "EULER_IMPLICIT" : "EULER_EXPLICIT") << "\n";
  return std::make_unique<CConfig>(options, SU2_COMPONENT::SU2_CFD, false);
}

/*--- Primitive variables (T, u, v, [w], p, rho, h, c) of an ideal gas whose total energy contains k. ---*/
void Primitives(unsigned short nDim, su2double rho, const su2double* vel, su2double p, su2double k, su2double* V) {
  su2double q2 = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    V[iDim + 1] = vel[iDim];
    q2 += vel[iDim] * vel[iDim];
  }
  V[0] = p / (rho * 287.058);
  V[nDim + 1] = p;
  V[nDim + 2] = rho;
  V[nDim + 3] = gammaSST / (gammaSST - 1) * p / rho + 0.5 * q2 + k;
  V[nDim + 4] = sqrt(gammaSST * p / rho);
}

/*--- Secondary variables (dp/drho_e, dp/de_rho) of the ideal gas, for the general-gas schemes. ---*/
void Secondary(su2double rho, su2double p, su2double* S) {
  S[0] = p / rho;
  S[1] = (gammaSST - 1) * rho;
}

/*--- Common constructor for the schemes of the family. ---*/
template <class Scheme>
std::unique_ptr<CNumerics> MakeScheme(unsigned short nDim, unsigned short nVar, const CConfig* config) {
  return std::make_unique<Scheme>(nDim, nVar, config);
}
template <>
std::unique_ptr<CNumerics> MakeScheme<CUpwRoe_Flow>(unsigned short nDim, unsigned short nVar, const CConfig* config) {
  return std::make_unique<CUpwRoe_Flow>(nDim, nVar, config, false);
}

/*--- Roe flux between two states with the same pressure and normal velocity and different density, k and (with
 shear) tangential velocity. With the entropy fix off this is a contact discontinuity, whose exact (upwind) flux is
 the flux of the upstream state. ---*/
template <class Scheme>
void CheckContactWithTkeJump(const char* name, unsigned short nDim, const su2double* vel, bool implicit, bool shear) {
  auto config = MakeConfig(implicit);
  const unsigned short nVar = nDim + 2;
  auto numerics = MakeScheme<Scheme>(nDim, nVar, config.get());

  const su2double p = 1.0, rho_i = 1.4, rho_j = 0.7, k_i = 0.1, k_j = 0.3;
  const su2double n2[2] = {0.6, 0.8}, n3[3] = {2.0 / 7, 3.0 / 7, 6.0 / 7};
  const su2double* n = (nDim == 2) ? n2 : n3;
  const su2double t2[2] = {0.16, -0.12}, t3[3] = {0.15, -0.1, 0.0};  // tangential velocity jumps
  const su2double* t = (nDim == 2) ? t2 : t3;
  su2double vel_j[3] = {0.0};
  for (unsigned short iDim = 0; iDim < nDim; iDim++) vel_j[iDim] = vel[iDim] + (shear ? t[iDim] : 0.0);
  su2double Vi[10] = {0.0}, Vj[10] = {0.0}, Si[2], Sj[2];
  Primitives(nDim, rho_i, vel, p, k_i, Vi);
  Primitives(nDim, rho_j, vel_j, p, k_j, Vj);
  Secondary(rho_i, p, Si);
  Secondary(rho_j, p, Sj);
  numerics->SetPrimitive(Vi, Vj);
  numerics->SetSecondary(Si, Sj);
  numerics->SetNormal(n);
  numerics->SetTurbKineticEnergy(k_i, k_j);
  const auto res = numerics->ComputeResidual(config.get());

  su2double un = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; iDim++) un += vel[iDim] * n[iDim];
  const su2double rho_up = (un >= 0.0) ? rho_i : rho_j;
  const su2double* V_up = (un >= 0.0) ? Vi : Vj;

  CAPTURE(name, nDim, un, implicit, shear);
  CHECK(res.residual[0] == Approx(rho_up * un).margin(1e-12));
  for (unsigned short iDim = 0; iDim < nDim; iDim++)
    CHECK(res.residual[iDim + 1] == Approx(rho_up * V_up[iDim + 1] * un + p * n[iDim]).margin(1e-12));
  CHECK(res.residual[nVar - 1] == Approx(rho_up * V_up[nDim + 3] * un).margin(1e-12));
}

template <class Scheme>
void CheckContactsWithTkeJump(const char* name, bool implicit = true, bool shear = true) {
  const su2double zero[3] = {0.0, 0.0, 0.0}, moving[3] = {0.3, -0.1, 0.2}, reverse[3] = {-0.3, 0.1, -0.2};
  for (const unsigned short nDim : {2, 3}) {
    for (const auto* vel : {zero, moving, reverse}) {
      CheckContactWithTkeJump<Scheme>(name, nDim, vel, implicit, false);
      if (shear) CheckContactWithTkeJump<Scheme>(name, nDim, vel, implicit, true);
    }
  }
}

/*--- Vectorized primitive variables (T, u, v, [w], p, rho, h, c), same state as Primitives. ---*/
template <size_t nDim>
CCompressiblePrimitives<nDim, nDim + 5> SimdPrimitives(su2double rho, const su2double* vel, su2double p, su2double k) {
  su2double V[10] = {0.0};
  Primitives(nDim, rho, vel, p, k, V);
  CCompressiblePrimitives<nDim, nDim + 5> W;
  for (size_t iVar = 0; iVar < nDim + 5; ++iVar) W.all(iVar) = V[iVar];
  return W;
}

/*--- Vectorized P and P^-1: P * P^-1 = I, and the columns of P are eigenvectors of the convective Jacobian with
 k held fixed (A * P = P * Lambda). ---*/
template <size_t nDim>
void CheckSimdEigenvectors(su2double k) {
  constexpr size_t nVar = nDim + 2;
  const su2double vel[3] = {0.4, -0.3, 0.2}, n2[2] = {0.6, 0.8}, n3[3] = {2.0 / 7, 3.0 / 7, 6.0 / 7};
  const su2double* n = (nDim == 2) ? n2 : n3;
  VectorDbl<nDim> unitNormal;
  for (size_t iDim = 0; iDim < nDim; ++iDim) unitNormal(iDim) = n[iDim];

  const Double gam = gammaSST, tke = k;
  const auto V = SimdPrimitives<nDim>(1.1, vel, 0.9, k);
  const Double projVel = dot(V.velocity(), unitNormal);
  const auto P = pMatrix(gam, V.density(), V.velocity(), projVel, V.speedSound(), unitNormal, tke);
  const auto Pinv = pMatrixInv(gam, V.density(), V.velocity(), projVel, V.speedSound(), unitNormal, tke);
  const auto A =
      inviscidProjJac(gam, V.velocity(), compressibleConservatives(V).energy(), unitNormal, Double(1.0), tke);

  VectorDbl<nVar> lambda;
  for (size_t iDim = 0; iDim < nDim; ++iDim) lambda(iDim) = projVel;
  lambda(nDim) = projVel + V.speedSound();
  lambda(nDim + 1) = projVel - V.speedSound();

  for (size_t i = 0; i < nVar; ++i) {
    for (size_t j = 0; j < nVar; ++j) {
      Double PPinv = 0.0, AP = 0.0;
      for (size_t l = 0; l < nVar; ++l) {
        PPinv += P(i, l) * Pinv(l, j);
        AP += A(i, l) * P(l, j);
      }
      for (size_t lane = 0; lane < Double::Size; ++lane) {
        CAPTURE(nDim, k, i, j);
        CHECK(PPinv[lane] == Approx(i == j ? 1.0 : 0.0).margin(1e-11));
        CHECK(AP[lane] == Approx(P(i, j)[lane] * lambda(j)[lane]).epsilon(1e-11).margin(1e-10));
      }
    }
  }
}

/*--- Vectorized convective Jacobian against central differences of the convective flux with respect to the
 conservative variables, with k held fixed. ---*/
template <size_t nDim>
void CheckSimdConvectiveJacobian(su2double k) {
  constexpr size_t nVar = nDim + 2;
  const su2double vel[3] = {0.4, -0.3, 0.2}, n2[2] = {1.2, -0.7}, n3[3] = {1.0, 2.0, -0.5};  // area-weighted
  const su2double* n = (nDim == 2) ? n2 : n3;
  VectorDbl<nDim> normal;
  for (size_t iDim = 0; iDim < nDim; ++iDim) normal(iDim) = n[iDim];

  const Double gam = gammaSST, tke = k;
  const auto V = SimdPrimitives<nDim>(1.1, vel, 0.9, k);
  const auto U = compressibleConservatives(V);
  const auto jac = inviscidProjJac(gam, V.velocity(), U.energy(), normal, Double(1.0), tke);

  /*--- Flux of a conservative state, p = (gamma-1) (rho E - |rho u|^2 / (2 rho) - rho k) at fixed k. ---*/
  auto flux = [&](const CCompressibleConservatives<nDim>& W) {
    CCompressiblePrimitives<nDim, nDim + 5> Vw;
    Vw.all = Double(0.0);
    Vw.density() = W.density();
    Double q2 = 0.0;
    for (size_t iDim = 0; iDim < nDim; ++iDim) {
      Vw.velocity(iDim) = W.momentum(iDim) / W.density();
      q2 += Vw.velocity(iDim) * Vw.velocity(iDim);
    }
    Vw.pressure() = (gammaSST - 1) * (W.rhoEnergy() - W.density() * (0.5 * q2 + tke));
    Vw.enthalpy() = (W.rhoEnergy() + Vw.pressure()) / W.density();
    return inviscidProjFlux(Vw, W, normal);
  };

  const su2double h = 1e-6;
  for (size_t jVar = 0; jVar < nVar; ++jVar) {
    auto Up = U, Um = U;
    Up.all(jVar) += h;
    Um.all(jVar) -= h;
    const auto fp = flux(Up);
    const auto fm = flux(Um);
    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      for (size_t lane = 0; lane < Double::Size; ++lane) {
        CAPTURE(nDim, k, iVar, jVar);
        CHECK(jac(iVar, jVar)[lane] == Approx((fp(iVar)[lane] - fm(iVar)[lane]) / (2 * h)).margin(1e-7));
      }
    }
  }
}

}  // namespace

TEST_CASE("Roe schemes resolve a contact with a jump of k exactly", "[Roe][SST]") {
  CheckContactsWithTkeJump<CUpwRoe_Flow>("Roe");
  CheckContactsWithTkeJump<CUpwGeneralRoe_Flow>("general Roe", true);
  CheckContactsWithTkeJump<CUpwGeneralRoe_Flow>("general Roe", false);
  CheckContactsWithTkeJump<CUpwLMRoe_Flow>("LMRoe");
  /*--- L2Roe scales the tangential velocity jump at low Mach number (not upwind by design). ---*/
  CheckContactsWithTkeJump<CUpwL2Roe_Flow>("L2Roe", true, false);
}

TEST_CASE("Roe eigenvector matrices are inverse with k in the total energy", "[Roe][SST]") {
  auto config = MakeConfig();
  for (const unsigned short nDim : {2, 3}) {
    const unsigned short nVar = nDim + 2;
    CUpwRoe_Flow numerics(nDim, nVar, config.get(), false);
    const su2double velocity[3] = {0.4, -0.3, 0.2}, normal[3] = {2.0 / 7, 3.0 / 7, 6.0 / 7};
    const su2double n2[3] = {0.6, 0.8, 0.0};
    su2double P[5][5], Pinv[5][5];
    numerics.GetPMatrix(1.1, velocity, 1.2, nDim == 3 ? normal : n2, P, 0.3);
    numerics.GetPMatrix_inv(1.1, velocity, 1.2, nDim == 3 ? normal : n2, Pinv, 0.3);
    for (unsigned short i = 0; i < nVar; i++) {
      for (unsigned short j = 0; j < nVar; j++) {
        su2double prod = 0.0;
        for (unsigned short l = 0; l < nVar; l++) prod += P[i][l] * Pinv[l][j];
        CAPTURE(nDim, i, j);
        CHECK(prod == Approx(i == j ? 1.0 : 0.0).margin(1e-12));
      }
    }
  }
}

TEST_CASE("Roe does not dissipate a stationary contact with k in the total energy", "[Roe][SST]") {
  /*--- Zero velocity, same pressure and k on both sides, different density: a contact discontinuity at rest.
   The Roe flux must be the pressure only (no mass or energy flux) when the entropy fix is off. ---*/
  auto config = MakeConfig();
  constexpr unsigned short nDim = 2, nVar = nDim + 2;
  CUpwRoe_Flow numerics(nDim, nVar, config.get(), false);

  const su2double zero[2] = {0.0, 0.0}, p = 1.0, k = 0.2;
  su2double Vi[10] = {0.0}, Vj[10] = {0.0}, normal[2] = {0.6, 0.8};
  Primitives(nDim, 1.4, zero, p, k, Vi);
  Primitives(nDim, 0.7, zero, p, k, Vj);
  numerics.SetPrimitive(Vi, Vj);
  numerics.SetNormal(normal);
  numerics.SetTurbKineticEnergy(k, k);
  const auto res = numerics.ComputeResidual(config.get());

  CHECK(res.residual[0] == Approx(0.0).margin(1e-12));
  CHECK(res.residual[1] == Approx(p * normal[0]).epsilon(1e-12));
  CHECK(res.residual[2] == Approx(p * normal[1]).epsilon(1e-12));
  CHECK(res.residual[3] == Approx(0.0).margin(1e-12));
}

TEST_CASE("Turkel preserves contacts with SST energy", "[Roe][SST][Turkel]") {
  CheckContactsWithTkeJump<CUpwTurkel_Flow>("Turkel", true, false);
}

TEST_CASE("Scalar MSW advects a pure k jump without acoustic flux", "[MSW][SST]") {
  auto config = MakeConfig();
  for (const unsigned short dim : {2, 3}) {
    for (const su2double speed : {-0.2, 0.0, 0.2}) {
      CUpwMSW_Flow numerics(dim, dim + 2, config.get());
      su2double Vi[10] = {}, Vj[10] = {}, vel[3] = {speed, 0.0, 0.0}, normal[3] = {1.0, 0.0, 0.0};
      const su2double rho = 1.4, p = 1.0, ki = 0.1, kj = 3.0;
      Primitives(dim, rho, vel, p, ki, Vi);
      Primitives(dim, rho, vel, p, kj, Vj);
      numerics.SetPrimitive(Vi, Vj);
      numerics.SetTurbKineticEnergy(ki, kj);
      numerics.SetSensor(0.0, 0.0);
      numerics.SetNormal(normal);
      const auto res = numerics.ComputeResidual(config.get());
      CAPTURE(dim, speed);
      CHECK(res[0] == Approx(rho * speed).margin(1e-12));
      CHECK(res[1] == Approx(rho * speed * speed + p).margin(1e-12));
      for (unsigned short d = 1; d < dim; ++d) CHECK(res[d + 1] == Approx(0.0).margin(1e-12));
      const su2double h = gammaSST / (gammaSST - 1) * p / rho + 0.5 * speed * speed + (speed > 0 ? ki : kj);
      CHECK(res[dim + 1] == Approx(rho * speed * h).margin(1e-12));
    }
  }
}

TEST_CASE("JST enthalpy dissipation Jacobian holds k fixed", "[JST][SST]") {
  CCompressiblePrimitives<2, 6> V;
  V.all = Double(0.0);
  V.velocity(0) = 0.4;
  V.velocity(1) = -0.3;
  V.pressure() = 1.0;
  V.density() = 1.4;
  for (const su2double k : {0.0, 0.3, 10.0}) {
    V.enthalpy() = gammaSST / (gammaSST - 1) / 1.4 + 0.125 + k;
    MatrixDbl<4> jac;
    jac = Double(0.0);
    scalarDissipationJacobian(V, Double(gammaSST), Double(1.0), jac, Double(k));
    // Finite difference of rho*H = gammaSST*rhoE - (gammaSST-1)*(|rho*u|^2/(2*rho)+rho*k).
    const auto rhoH = [&](su2double rho) { return gammaSST * 7.0 - (gammaSST - 1) * (0.245 / rho + rho * k); };
    const su2double fd = (rhoH(1.4 + 1e-5) - rhoH(1.4 - 1e-5)) / 2e-5;
    for (size_t lane = 0; lane < Double::Size; ++lane) CHECK(jac(3, 0)[lane] == Approx(fd).margin(1e-9));
  }
}

TEST_CASE("Vectorized eigenvector matrices hold k fixed", "[Roe][SST]") {
  for (const su2double k : {0.0, 0.3, 10.0}) {
    CheckSimdEigenvectors<2>(k);
    CheckSimdEigenvectors<3>(k);
  }
}

TEST_CASE("Vectorized convective Jacobian holds k fixed", "[SST]") {
  for (const su2double k : {0.0, 0.3}) {
    CheckSimdConvectiveJacobian<2>(k);
    CheckSimdConvectiveJacobian<3>(k);
  }
}
