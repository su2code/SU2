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
#include "../../UnitQuadTestCase.hpp"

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

TEST_CASE("Isoparametric triangle element in a plane through the origin", "[Interpolation]") {
  const su2double triangles[][3][3] = {{{1.0, 1.0, 0.0}, {2.0, 1.0, 0.0}, {1.0, 2.0, 0.0}},
                                       {{0.3, 0.7, 0.0}, {0.4, 0.7, 0.0}, {0.3, 0.8, 0.0}},
                                       {{0.3, 0.7, 0.4}, {0.4, 0.7, 0.5}, {0.2, 0.8, 0.1}}};
  const su2double weights[][3] = {{0.5, 0.3, 0.2}, {1.2, -0.1, -0.1}, {-0.3, 0.6, 0.7}};

  for (const auto& X : triangles) {
    su2double normal[3] = {0.0};
    GeometryToolbox::TriangleNormal(X, normal);

    for (const auto& w : weights) {
      /*--- Move the target off the plane as well, it is projected back. ---*/
      su2double target[3] = {0.0};
      for (int i = 0; i < 3; ++i) target[i] = w[0] * X[0][i] + w[1] * X[1][i] + w[2] * X[2][i] + 0.1 * normal[i];

      su2double isoparams[3] = {0.0};
      CHECK(CIsoparametric::TriangleIsoparameters(X, target, isoparams) == 0);
      for (int i = 0; i < 3; ++i) CHECK(isoparams[i] == Approx(w[i]).margin(1e-10));
    }
  }
}

TEST_CASE("Isoparametric interpolation uses the element that contains the target", "[Interpolation]") {
  /*--- Straight interface with donor nodes at 0, 1, 2 and target nodes every 0.1. ---*/
  UnitQuadTestCase zones[2];
  const std::string sizes[] = {"3,3,3", "21,3,3"};
  CGeometry* mesh[2] = {nullptr};
  CGeometry** instance[2] = {&mesh[0], &mesh[1]};
  CGeometry*** geometry[2] = {&instance[0], &instance[1]};
  const CConfig* config[2] = {nullptr};

  for (int iZone = 0; iZone < 2; ++iZone) {
    zones[iZone].config_options =
        "SOLVER= EULER\nMESH_FORMAT= RECTANGLE\nMESH_BOX_LENGTH= 2,1,1\nMESH_BOX_SIZE= " + sizes[iZone] +
        "\nMARKER_EULER= (x_minus, x_plus, y_minus, y_plus)\nMARKER_ZONE_INTERFACE= (y_minus, y_minus)\n";
    zones[iZone].InitConfig();
    zones[iZone].InitGeometry();
    mesh[iZone] = zones[iZone].geometry.get();
    config[iZone] = zones[iZone].config.get();
  }

  const CIsoparametric interpolator(geometry, config, 0, 1);

  const auto marker = config[1]->FindInterfaceMarker(0);
  REQUIRE(marker >= 0);
  REQUIRE(mesh[1]->GetnVertex(marker) == 21);

  for (auto iVertex = 0ul; iVertex < mesh[1]->GetnVertex(marker); ++iVertex) {
    const auto x = mesh[1]->nodes->GetCoord(mesh[1]->vertex[marker][iVertex]->GetNode(), 0);
    const auto& donor = interpolator.targetVertices[marker][iVertex];
    INFO("Target at " << x);

    su2double xInterp = 0.0;
    for (auto iDonor = 0ul; iDonor < donor.nDonor(); ++iDonor) {
      CHECK(donor.coefficient[iDonor] >= 0.0);
      xInterp += donor.coefficient[iDonor] * mesh[0]->nodes->GetCoord(donor.globalPoint[iDonor], 0);
    }
    CHECK(xInterp == Approx(x).margin(1e-12));
  }
}
