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

/*!
 * \brief Index of the calibration functions that CTurbSSTVariable stores for GEKO.
 */
enum FUNCTION : unsigned short { F_SEP, F_JET, F_MIX, F_NW, N_FUNCTIONS };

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

}  // namespace GEKO
