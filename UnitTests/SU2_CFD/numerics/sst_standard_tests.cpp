/*!
 * \file sst_standard_tests.cpp
 * \brief Exact production and -2/3 rho k stress of the standard (non-m) SST versions.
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
#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include "../../../SU2_CFD/include/variables/CEulerVariable.hpp"
#include "../../../SU2_CFD/include/numerics/turbulent/turb_sources.hpp"
#include "../../../SU2_CFD/include/numerics/flow/flow_diffusion.hpp"

namespace {

using SSTSource = CSourcePieceWise_TurbSST<CEulerVariable::CIndices<unsigned short>>;

std::unique_ptr<CConfig> MakeConfig(const std::string& sstOptions) {
  std::stringstream options;
  options << "SOLVER= RANS\nKIND_TURB_MODEL= SST\nREYNOLDS_NUMBER= 1e6\n"
          << "TIME_DISCRE_FLOW= EULER_EXPLICIT\nUQ_URLX= 0.0\n"
          << "SST_OPTIONS= " << sstOptions << "\n";
  return std::make_unique<CConfig>(options, SU2_COMPONENT::SU2_CFD, false);
}

/*--- SST constants in the order of CTurbSSTSolver. ---*/
void Constants(bool v1994, su2double* c) {
  const su2double base[8] = {0.85, 1.0, 0.5, 0.856, 0.075, 0.0828, 0.09, 0.31};
  for (int i = 0; i < 8; ++i) c[i] = base[i];
  if (v1994) {
    c[8] = c[4] / c[6] - c[2] * 0.41 * 0.41 / sqrt(c[6]);
    c[9] = c[5] / c[6] - c[3] * 0.41 * 0.41 / sqrt(c[6]);
    c[10] = 20.0;
  } else {
    c[8] = 5.0 / 9.0;
    c[9] = 0.44;
    c[10] = 10.0;
  }
}

/*--- 3D point with du_i/dx_j = {{0.3, 1.0, 0}, {0.2, -0.1, 0}, {0, 0, 0.4}}: div(u) = 0.6, S_ij S_ij = 0.98,
 StrainMag = sqrt(2 S_ij S_ij) = 1.4, vorticity (0, 0, -0.8). rho = 1.2, k = 0.5, omega = 2, mu_t = 0.3, so that
 rho k / mu_t = omega (= zeta with F2 = 0). By hand: P = mu_t (1.96 - 2/3 0.36) - 2/3 rho k div(u) = 0.276. ---*/
const su2double rho0 = 1.2, k0 = 0.5, omega0 = 2.0, muT0 = 0.3, div0 = 0.6, S2_0 = 1.96;

struct SourcePoint {
  su2double V[12] = {300.0, 10.0, 0.0, 0.0, 1.0e5, rho0, 0.0, 340.0, 1.0e-3, muT0, 0.0, 0.0};
  su2double turb[2] = {k0, omega0};
  su2double vorticity[3] = {0.0, 0.0, -0.8};
  su2activematrix primGrad, turbGrad;

  SourcePoint() : primGrad(12, 3), turbGrad(2, 3) {
    const su2double G[3][3] = {{0.3, 1.0, 0.0}, {0.2, -0.1, 0.0}, {0.0, 0.0, 0.4}};
    primGrad = su2double(0.0);
    turbGrad = su2double(0.0);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) primGrad(i + 1, j) = G[i][j];
  }

  /*--- Residual and Jacobian of the SST source with the given options. ---*/
  void Compute(const std::string& sstOptions, su2double* res, su2double* jac00, su2double* jac11) {
    const bool v1994 = sstOptions.find("V1994") != std::string::npos;
    auto config = MakeConfig(sstOptions);
    su2double constants[11];
    Constants(v1994, constants);
    SSTSource source(3, 2, constants, k0, omega0, config.get());
    source.SetPrimitive(V, nullptr);
    source.SetPrimVarGradient(CMatrixView<const su2double>(primGrad), nullptr);
    source.SetScalarVar(turb, nullptr);
    source.SetScalarVarGradient(CMatrixView<const su2double>(turbGrad), nullptr);
    source.SetVolume(1.0);
    source.SetDistance(1.0, 0.0);
    source.SetF1blending(1.0, 0.0);
    source.SetF2blending(0.0);
    source.SetVorticity(vorticity, nullptr);
    source.SetStrainMag(sqrt(S2_0), 0.0);
    source.SetCrossDiff(0.0);
    const auto out = source.ComputeResidual(config.get());
    res[0] = out.residual[0];
    res[1] = out.residual[1];
    *jac00 = out.jacobian_i[0][0];
    *jac11 = out.jacobian_i[1][1];
  }
};

}  // namespace

TEST_CASE("Standard SST production is exact and UQ does not subtract div(u)^2 twice", "[SST]") {
  SourcePoint point;
  const su2double prod = muT0 * (S2_0 - 2.0 / 3.0 * div0 * div0) - 2.0 / 3.0 * rho0 * k0 * div0;
  const su2double dk = 0.09 * rho0 * omega0 * k0;
  const su2double dw = 0.075 * rho0 * omega0 * omega0;

  for (const std::string version : {"V2003", "V1994"}) {
    su2double constants[11];
    Constants(version == "V1994", constants);
    /*--- gamma / nu_t P for both versions (no limiter is active at this point). ---*/
    const su2double pw = constants[8] * rho0 / muT0 * prod;

    su2double res[2], jac00, jac11;
    point.Compute(version, res, &jac00, &jac11);
    CAPTURE(version);
    CHECK(res[0] == Approx(prod - dk).epsilon(1e-12));
    CHECK(res[1] == Approx(pw - dw).epsilon(1e-12));
    CHECK(jac00 == Approx(-0.09 * omega0 - 2.0 / 3.0 * div0).epsilon(1e-12));
    /*--- zeta = omega, so the omega source has -2/3 alpha rho omega div(u), with derivative -2/3 alpha div(u). ---*/
    CHECK(jac11 == Approx(-2.0 * 0.075 * omega0 - 2.0 / 3.0 * constants[8] * div0).epsilon(1e-12));

    /*--- With UQ_URLX= 0 the perturbed Reynolds stress is the Boussinesq one, so UQ must give the same source. ---*/
    su2double resUQ[2], jacUQ, jac11UQ;
    point.Compute(version + ", UQ", resUQ, &jacUQ, &jac11UQ);
    CHECK(resUQ[0] == Approx(res[0]).epsilon(1e-10));
    CHECK(resUQ[1] == Approx(res[1]).epsilon(1e-10));
  }
}

TEST_CASE("Wall-function scaling does not scale the -2/3 rho k stress", "[SST]") {
  /*--- 2D edge with du/dy = 3 and mu = 0.1 (tau_xy = 0.3), rho = 1.2 and k = 0.5 (2/3 rho k = 0.4), normal (0, 2).
   The wall function asks for tau_w = 0.6, so the shear is scaled by 2 and the k stress is not:
   by hand, flux_x = 0.6 * 2 = 1.2 and flux_y = -0.4 * 2 = -0.8 (0 for the m version). ---*/
  su2double V[11] = {300.0, 0.0, 0.0, 1.0e5, 1.2, 0.0, 340.0, 0.01, 0.09, 0.0, 1000.0};
  su2activematrix grad(11, 2);
  grad = su2double(0.0);
  grad(1, 1) = 3.0;
  const su2double coord_i[2] = {0.0, 0.0}, coord_j[2] = {0.0, 1.0}, normal[2] = {0.0, 2.0};

  for (const bool standard : {true, false}) {
    auto config = MakeConfig(standard ? "V2003" : "V2003m");
    CAvgGrad_Flow numerics(2, 4, false, config.get());
    numerics.SetPrimitive(V, V);
    numerics.SetPrimVarGradient(CMatrixView<const su2double>(grad), CMatrixView<const su2double>(grad));
    numerics.SetTurbKineticEnergy(0.5, 0.5);
    numerics.SetCoord(coord_i, coord_j);
    numerics.SetNormal(normal);
    numerics.SetTau_Wall(0.6, -1.0);
    const auto out = numerics.ComputeResidual(config.get());
    CAPTURE(standard);
    CHECK(out.residual[1] == Approx(1.2).epsilon(1e-12));
    CHECK(out.residual[2] == Approx(standard ? -0.8 : 0.0).margin(1e-12));
  }
}

TEST_CASE("Flow Jacobian has the density part of the -2/3 rho k stress", "[SST]") {
  /*--- 2D edge with u = (10, 5), rho = 1.2, k_i = 0.4 and k_j = 0.6 (mean 0.5), normal (1, 2). The only difference
   between the standard and the m version is the k stress, -2/3 rho_avg k_avg in the normal stresses, with
   rho_avg = (rho_i + rho_j)/2. With k held fixed, by hand, for both i and j:
   - momentum row m, density column: -1/3 k_avg Normal[m], that is -1/6 and -1/3;
   - energy row, density column: -1/3 k_avg (u . Normal) from the stress, plus 1/3 k_avg (u . Normal) from the
     velocity part (du/drho = -u/(2 rho) at fixed momentum), so 0 in total. ---*/
  su2double V[11] = {300.0, 10.0, 5.0, 1.0e5, 1.2, 0.0, 340.0, 0.01, 0.09, 0.0, 1000.0};
  su2activematrix grad(11, 2);
  grad = su2double(0.0);
  grad(1, 1) = 3.0;
  const su2double coord_i[2] = {0.0, 0.0}, coord_j[2] = {0.0, 1.0}, normal[2] = {1.0, 2.0};
  const su2double kAvg = 0.5;

  su2double jac[2][2][4];  // [version][i or j][row], density column
  for (const bool standard : {true, false}) {
    auto config = MakeConfig(standard ? "V2003" : "V2003m");
    config->SetKind_TimeIntScheme(EULER_IMPLICIT);
    CAvgGrad_Flow numerics(2, 4, false, config.get());
    numerics.SetPrimitive(V, V);
    numerics.SetPrimVarGradient(CMatrixView<const su2double>(grad), CMatrixView<const su2double>(grad));
    numerics.SetTurbKineticEnergy(0.4, 0.6);
    numerics.SetCoord(coord_i, coord_j);
    numerics.SetNormal(normal);
    numerics.SetTau_Wall(-1.0, -1.0);
    const auto out = numerics.ComputeResidual(config.get());
    for (int iVar = 0; iVar < 4; ++iVar) {
      jac[standard][0][iVar] = out.jacobian_i[iVar][0];
      jac[standard][1][iVar] = out.jacobian_j[iVar][0];
    }
  }
  for (int side = 0; side < 2; ++side) {
    CAPTURE(side);
    CHECK(jac[true][side][0] - jac[false][side][0] == Approx(0.0).margin(1e-12));
    CHECK(jac[true][side][1] - jac[false][side][1] == Approx(-kAvg / 3.0 * normal[0]).epsilon(1e-12));
    CHECK(jac[true][side][2] - jac[false][side][2] == Approx(-kAvg / 3.0 * normal[1]).epsilon(1e-12));
    CHECK(jac[true][side][3] - jac[false][side][3] == Approx(0.0).margin(1e-8));
  }
}
