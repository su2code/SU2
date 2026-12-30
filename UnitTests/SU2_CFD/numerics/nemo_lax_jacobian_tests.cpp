/*!
 * \file nemo_lax_jacobian_tests.cpp
 * \brief Jacobians of the NEMO Lax-Friedrich scheme.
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
#include "../../../SU2_CFD/include/numerics/NEMO/convection/lax.hpp"

TEST_CASE("The Jacobians of NEMO Lax-Friedrich agree with finite differences of the flux", "[NEMO][Jacobian]") {
  /*--- The Jacobians neglect the derivative of the spectral radius and use the mean state, they are exact if both
   * states are equal. ---*/
  const su2double relStep = 1e-4, tolerance = 1e-5;

  for (const unsigned short nDim : {2, 3}) {
    NEMOConvectionFixture fixture(nDim, "5.0");
    CCentLax_NEMO lax(nDim, fixture.nVar, fixture.nPrimVar, fixture.nPrimVarGrad, fixture.config.get());

    const NEMOFaceState state = {20000.0, 2500.0, 2300.0, fixture.Velocity(450.0, 200.0)};
    INFO("nDim = " << nDim);
    CHECK(fixture.JacobianError(lax, state, state, relStep) < tolerance);
  }
}
