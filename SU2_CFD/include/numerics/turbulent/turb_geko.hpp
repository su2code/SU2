/*!
 * \file turb_geko.hpp
 * \brief Constants of the generalized k-omega (GEKO) model, SST_OPTIONS= GEKO.
 * \note Menter and Matyushenko, "Generalized k-omega (GEKO) Two-Equation Turbulence Model",
 *       AIAA Journal 63(11), 2025. Equation numbers (MM:...) refer to this paper.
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

#pragma once

#include "../../../../Common/include/code_config.hpp"

namespace GEKO {

/*--- Main coefficients (MM: Table 3, Eq. 17). ---*/
constexpr passivedouble Cmu = 0.09;
constexpr passivedouble Comega2 = 0.083;
constexpr passivedouble sigmaKTilde = 1.0;
constexpr passivedouble sigmaOmegaTilde = 1.17;
constexpr passivedouble CRealize = 0.57735026918962576;

/*--- Auxiliary coefficients (MM: Table 4, Eq. 16). ---*/
constexpr passivedouble kappa = 0.41;
constexpr passivedouble CFbTurb = 2.0;
constexpr passivedouble CFbLam = 1.0;
constexpr passivedouble Aplus = 15.0;
constexpr passivedouble Cc1 = 1.7;
constexpr passivedouble Cc2 = 1.4;
constexpr passivedouble CPKlim = 10.0;

/*--- Curvature correction coefficients for two-equation models (Smirnov and Menter 2009). ---*/
constexpr passivedouble Cr1 = 1.0;
constexpr passivedouble Cr2 = 2.0;
constexpr passivedouble Cr3 = 1.0;

/*!
 * \brief Index of the calibration functions that CTurbSSTVariable stores for GEKO.
 */
enum FUNCTION : unsigned short { F_SEP, F_JET, F_MIX, F_NW, F_CURV, N_FUNCTIONS };

/*!
 * \brief Separation function psi of MM: Eq. A10, without the blending function.
 */
template <class T>
inline T Psi(T Csep) {
  return 0.2454 * pow(Csep, -0.803) * (Csep - 1.0);
}

/*!
 * \brief Diffusion multiplier 1/sigma_k of MM: Eq. A17, as SU2 multiplies muT by sigma.
 */
template <class T, class U>
inline T DiffusionK(T FBlend, U Csep) {
  return 1.0 / (sigmaKTilde * (1.0 + 0.25 * (Csep - 1.0) * FBlend));
}

/*!
 * \brief Diffusion multiplier 1/sigma_omega of MM: Eq. A18.
 */
template <class T, class U>
inline T DiffusionOmega(T FBlend, U Csep) {
  return 1.0 / (sigmaOmegaTilde * (1.0 + (Csep - 1.0) * FBlend));
}

/*!
 * \brief Production multiplier f_r = max(0, 1 + C_CURV (f~_r - 1)) of the curvature correction, f~_r in [0, 1.25].
 * \note DS_ij/Dt is approximated by the rotation of S at the turning rate of the streamline, u x a / |u|^2.
 */
template <class Vec, class Mat>
su2double CurvatureFactor(unsigned short nDim, const Vec& vel, const Mat& gradVel, su2double omega, su2double Ccurv) {
  su2double u[3] = {0.0}, gradU[3][3] = {{0.0}};
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    u[iDim] = vel[iDim];
    for (unsigned short jDim = 0; jDim < nDim; jDim++) gradU[iDim][jDim] = gradVel(iDim, jDim);
  }
  const su2double divU3 = (gradU[0][0] + gradU[1][1] + gradU[2][2]) / 3.0;

  su2double S[3][3], W[3][3], S2 = 0.0, W2 = 0.0;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      S[i][j] = 0.5 * (gradU[i][j] + gradU[j][i]) - (i == j) * divU3;
      W[i][j] = 0.5 * (gradU[i][j] - gradU[j][i]);
      S2 += 2.0 * S[i][j] * S[i][j];
      W2 += 2.0 * W[i][j] * W[i][j];
    }
  }
  const su2double Wmag = max(sqrt(W2), su2double(1e-16));

  /*--- Turning rate of the streamline, from the convective acceleration a_i = u_k du_i/dx_k. ---*/
  su2double a[3] = {0.0};
  for (int i = 0; i < 3; i++)
    for (int k = 0; k < 3; k++) a[i] += u[k] * gradU[i][k];
  const su2double u2 = max(u[0] * u[0] + u[1] * u[1] + u[2] * u[2], su2double(1e-16));
  const su2double omegaC[3] = {(u[1] * a[2] - u[2] * a[1]) / u2, (u[2] * a[0] - u[0] * a[2]) / u2,
                               (u[0] * a[1] - u[1] * a[0]) / u2};

  /*--- T_ij = (eps_imn S_jn + eps_jmn S_in) omegaC_m, then r~ = 2 W_ik S_jk T_ij / (W D^3). ---*/
  auto LeviCivita = [](int i, int j, int k) { return passivedouble((i - j) * (j - k) * (k - i) / 2); };
  su2double numerator = 0.0;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      su2double T_ij = 0.0;
      for (int m = 0; m < 3; m++)
        for (int n = 0; n < 3; n++) T_ij += (LeviCivita(i, m, n) * S[j][n] + LeviCivita(j, m, n) * S[i][n]) * omegaC[m];
      su2double WS_ij = 0.0;
      for (int k = 0; k < 3; k++) WS_ij += W[i][k] * S[j][k];
      numerator += 2.0 * WS_ij * T_ij;
    }
  }
  const su2double D = sqrt(max(S2, 0.09 * omega * omega));
  const su2double rTilde = numerator / max(Wmag * D * D * D, su2double(1e-16));
  const su2double rStar = sqrt(S2) / Wmag;

  const su2double fRot = (1.0 + Cr1) * 2.0 * rStar / (1.0 + rStar) * (1.0 - Cr3 * atan(Cr2 * rTilde)) - Cr1;
  const su2double fRotLim = max(su2double(0.0), min(fRot, su2double(1.25)));
  return max(su2double(0.0), 1.0 + Ccurv * (fRotLim - 1.0));
}

}  // namespace GEKO
