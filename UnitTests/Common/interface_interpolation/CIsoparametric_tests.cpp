/*!
 * \file CIsoparametric_tests.cpp
 * \brief Unit tests for the isoparametric interpolation.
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
#include "../../../Common/include/interface_interpolation/CIsoparametric.hpp"

TEST_CASE("Isoparametric line element reproduces points inside and outside of it", "[Interpolation]") {
  /*--- A line that is not aligned with an axis, both node orders. ---*/
  const su2double lines[][2][3] = {{{1.0, 2.0, 0.0}, {4.0, 6.0, 0.0}}, {{4.0, 6.0, 0.0}, {1.0, 2.0, 0.0}}};

  for (const auto& X : lines) {
    for (const su2double position : {-0.4, -0.1, 0.0, 0.3, 1.0, 1.1, 1.4}) {
      /*--- Move the target off the line as well, it is projected back. ---*/
      const su2double dx = X[1][0] - X[0][0], dy = X[1][1] - X[0][1];
      const su2double target[] = {X[0][0] + position * dx - 0.02 * dy, X[0][1] + position * dy + 0.02 * dx, 0.0};

      su2double isoparams[2] = {0.0};
      CHECK(CIsoparametric::LineIsoparameters(X, target, isoparams) == 0);
      CHECK(isoparams[0] == Approx(1.0 - position).margin(1e-12));
      CHECK(isoparams[1] == Approx(position).margin(1e-12));
    }
  }
}

TEST_CASE("Isoparametric line element limits the extrapolation", "[Interpolation]") {
  const su2double X[][3] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
  su2double isoparams[2] = {0.0};

  const su2double before[] = {-3.0, 0.0, 0.0}, past[] = {4.0, 0.0, 0.0};

  CHECK(CIsoparametric::LineIsoparameters(X, before, isoparams) == 1);
  CHECK(isoparams[0] == Approx(1.5));
  CHECK(isoparams[1] == Approx(-0.5));

  CHECK(CIsoparametric::LineIsoparameters(X, past, isoparams) == 1);
  CHECK(isoparams[0] == Approx(-0.5));
  CHECK(isoparams[1] == Approx(1.5));
}
