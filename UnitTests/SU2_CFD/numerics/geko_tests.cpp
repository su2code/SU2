/*!
 * \file geko_tests.cpp
 * \brief Unit tests of the GEKO model functions and corner stress.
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
#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include "../../../SU2_CFD/include/variables/CTurbSSTVariable.hpp"
#include "../../../SU2_CFD/include/numerics/turbulent/turb_geko.hpp"
#include "../../../SU2_CFD/include/numerics/flow/flow_diffusion.hpp"

namespace {

std::unique_ptr<CConfig> MakeConfig(const std::string& extra) {
  std::stringstream options;
  options << "SOLVER= RANS\nMATH_PROBLEM= DIRECT\nKIND_TURB_MODEL= SST\nREYNOLDS_NUMBER= 1e6\n"
          << "SST_OPTIONS= GEKO\n"
          << extra;
  return std::make_unique<CConfig>(options, SU2_COMPONENT::SU2_CFD, false);
}

/*--- Evaluates the functions at one point with k = 0.5, omega = 2, rho = 1.2 and mu = 1e-3. ---*/
struct Functions {
  su2double blend, sep, jet, mix, nw, cd;

  Functions(const std::string& extra, su2double dist, su2double strain, su2double vorticity, su2double gradKgradW) {
    auto config = MakeConfig(extra);
    const su2double constants[11] = {0.0};
    CTurbSSTVariable nodes(0.5, 2.0, 0.3, 1, 2, 2, constants, config.get());
    nodes.GetGradient()(0, 0, 0) = 1.0;
    nodes.GetGradient()(0, 1, 0) = gradKgradW;
    nodes.SetGEKOFunctions(0, 1e-3, dist, 1.2, strain, vorticity);
    blend = nodes.GetF1blending(0);
    cd = nodes.GetCrossDiff(0);
    sep = nodes.GetGEKOFunction(0, GEKO::F_SEP);
    jet = nodes.GetGEKOFunction(0, GEKO::F_JET);
    mix = nodes.GetGEKOFunction(0, GEKO::F_MIX);
    nw = nodes.GetGEKOFunction(0, GEKO::F_NW);
  }
};

const su2double yTildePlus = 0.5 / (2.0 * 0.41 * 1e-3 / 1.2);
const su2double fD = 1.0 / (1.0 + pow(yTildePlus / 15.0, 2));

}  // namespace

TEST_CASE("GEKO functions inside a boundary layer", "[GEKO]") {
  /*--- Close to the wall the shielding is 1, so C_MIX and C_JET have no effect. ---*/
  const su2double psi = 0.2454 * pow(1.75, -0.803) * 0.75;
  const Functions f("GEKO_COEFFICIENTS= (1.75, 0.5, 0.3, 1.0)\n", 1e-3, 1.0, 1.0, 1.0);
  CHECK(f.blend == Approx(1.0).epsilon(1e-12));
  CHECK(f.sep == Approx(1.0 + fD * psi).epsilon(1e-12));
  CHECK(f.mix == Approx(f.sep).epsilon(1e-12));

  /*--- C_SEP = 1 is the k-epsilon limit. ---*/
  const Functions ke("GEKO_COEFFICIENTS= (1.0, 1.0, 0.0, 1.0)\n", 1e-3, 1.0, 1.0, 1.0);
  CHECK(ke.sep == Approx(1.0).epsilon(1e-12));
  CHECK(ke.cd == Approx(2.0 * 1.2 / 1.17 / 2.0).epsilon(1e-12));
}

TEST_CASE("GEKO functions in free shear flow", "[GEKO]") {
  /*--- Far from walls the shielding is 0. F_JET is 1 for large and 0 for zero strain and vorticity. ---*/
  const std::string coeffs = "GEKO_COEFFICIENTS= (1.75, 0.5, 0.3, 1.0)\n";
  const Functions shear(coeffs, 1e6, 10.0, 10.0, 1.0);
  CHECK(shear.blend == Approx(0.0).margin(1e-12));
  CHECK(shear.jet == Approx(1.0).epsilon(1e-6));
  CHECK(shear.mix == Approx(1.3).epsilon(1e-6));

  const Functions rest(coeffs, 1e6, 0.0, 0.0, 1.0);
  CHECK(rest.jet == Approx(0.0).margin(1e-6));
  CHECK(rest.mix == Approx(1.17).epsilon(1e-6));
}

TEST_CASE("GEKO cross diffusion limiter", "[GEKO]") {
  const su2double nwPublished = 0.5 - (1.7 + 1.4 * 0.5) * fD;
  const std::string limit = "GEKO_LIMIT_CROSS_DIFFUSION= YES\n";

  /*--- Positive cross diffusion is never scaled. ---*/
  CHECK(Functions(limit, 1e6, 1.0, 1.0, 10.0).nw == Approx(1.0));

  /*--- By default negative cross diffusion is not limited. ---*/
  CHECK(Functions("", 1e6, 1.0, 1.0, -10.0).nw == Approx(nwPublished).epsilon(1e-12));

  /*--- The limiter scales by Destr / (2 |CD|), and is inactive for small cross diffusion. ---*/
  const Functions f(limit, 1e6, 1.0, 1.0, -10.0);
  const su2double destr = 0.083 * f.mix * 1.2 * 4.0;
  CHECK(f.nw == Approx(nwPublished * destr / (2.0 * fabs(f.cd))).epsilon(1e-12));
  CHECK(Functions(limit, 1e6, 1.0, 1.0, -1e-3).nw == Approx(nwPublished).epsilon(1e-12));
}

TEST_CASE("GEKO corner stress of the compressible viscous flux", "[GEKO]") {
  /*--- With du/dy = 3, tau_xy = mu 3 and |grad u| = 3: O_xy = 1, O_yx = -1 and the quadratic normal stresses are
   -/+ 0.6 C_CORNER mu_t du/dy, added to the linear shear stress. ---*/
  const su2double V[11] = {300.0, 0.0, 0.0, 1.0e5, 1.2, 0.0, 340.0, 0.01, 0.09, 0.0, 1000.0};
  su2activematrix grad(11, 2);
  grad = su2double(0.0);
  grad(1, 1) = 3.0;
  const su2double coord_i[2] = {0.0, 0.0}, coord_j[2] = {0.0, 1.0}, normal[2] = {0.0, 1.0};

  su2double flux[2][4];
  for (const int corner : {0, 1}) {
    auto config = MakeConfig("GEKO_C_CORNER= " + std::to_string(corner) + "\n");
    CAvgGrad_Flow numerics(2, 4, false, config.get());
    numerics.SetPrimitive(V, V);
    numerics.SetPrimVarGradient(CMatrixView<const su2double>(grad), CMatrixView<const su2double>(grad));
    numerics.SetTurbKineticEnergy(0.1, 0.1);
    numerics.SetCoord(coord_i, coord_j);
    numerics.SetNormal(normal);
    numerics.SetTau_Wall(-1.0, -1.0);
    const auto out = numerics.ComputeResidual(config.get());
    for (int iVar = 0; iVar < 4; ++iVar) flux[corner][iVar] = out.residual[iVar];
  }
  CHECK(flux[1][1] == Approx(flux[0][1]).epsilon(1e-12));
  CHECK(fabs(flux[1][2] - flux[0][2]) == Approx(0.6 * 0.09 * 3.0).epsilon(1e-12));
}
