/*!
 * \file CLookupTable_tests.cpp
 * \brief Unit tests for the lookup table.
 * \author N. Beishuizen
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

#include <array>
#include <random>
#include <sstream>
#include <stdio.h>
#include <vector>

#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/containers/CTrapezoidalMap.hpp"
#include "../../../Common/include/containers/CLookUpTable.hpp"
#include "../../../Common/include/containers/CFileReaderLUT.hpp"

TEST_CASE("LUTreader", "[tabulated chemistry]") {
  /*--- smaller and trivial lookup table ---*/

  CLookUpTable look_up_table("src/SU2/UnitTests/Common/containers/lookuptable.drg", "ProgressVariable", "EnthalpyTot");

  /*--- string names of the controlling variables ---*/

  string name_CV1 = "ProgressVariable";
  string name_CV2 = "EnthalpyTot";

  /*--- look up a single value for density ---*/

  su2double prog = 0.55;
  su2double enth = -0.5;
  string look_up_tag = "Density";
  unsigned long idx_tag = look_up_table.GetIndexOfVar(look_up_tag);
  su2double look_up_dat;
  look_up_table.LookUp_XY(idx_tag, &look_up_dat, prog, enth);
  CHECK(look_up_dat == Approx(1.02));

  /*--- look up a single value for viscosity ---*/

  prog = 0.6;
  enth = 0.9;
  look_up_tag = "Viscosity";
  idx_tag = look_up_table.GetIndexOfVar(look_up_tag);
  look_up_table.LookUp_XY(idx_tag, &look_up_dat, prog, enth);
  CHECK(look_up_dat == Approx(0.0000674286));

  /* find the table limits */

  auto limitsEnth = look_up_table.GetTableLimitsY();
  CHECK(SU2_TYPE::GetValue(*limitsEnth.first) == Approx(-1.0));
  CHECK(SU2_TYPE::GetValue(*limitsEnth.second) == Approx(1.0));

  auto limitsProgvar = look_up_table.GetTableLimitsX();
  CHECK(SU2_TYPE::GetValue(*limitsProgvar.first) == Approx(0.0));
  CHECK(SU2_TYPE::GetValue(*limitsProgvar.second) == Approx(1.0));

  /* lookup value outside of lookup table */

  prog = 1.10;
  enth = 1.1;
  look_up_tag = "Density";
  idx_tag = look_up_table.GetIndexOfVar(look_up_tag);
  look_up_table.LookUp_XY(idx_tag, &look_up_dat, prog, enth);
  CHECK(look_up_dat == Approx(1.1738796125));
}

TEST_CASE("LUTreader_3D", "[tabulated chemistry]") {
  /*--- smaller and trivial lookup table ---*/

  CLookUpTable look_up_table("src/SU2/UnitTests/Common/containers/lookuptable_3D.drg", "ProgressVariable",
                             "EnthalpyTot");

  /*--- string names of the controlling variables ---*/

  string name_CV1 = "ProgressVariable";
  string name_CV2 = "EnthalpyTot";

  /*--- look up a single value for density ---*/

  su2double prog = 0.55;
  su2double enth = -0.5;
  su2double mfrac = 0.5;
  string look_up_tag = "Density";
  unsigned long idx_tag = look_up_table.GetIndexOfVar(look_up_tag);
  su2double look_up_dat;
  look_up_table.LookUp_XYZ(idx_tag, &look_up_dat, prog, enth, mfrac);
  CHECK(look_up_dat == Approx(1.02));

  /*--- look up a single value for viscosity ---*/

  prog = 0.6;
  enth = 0.9;
  mfrac = 0.8;
  look_up_tag = "Viscosity";
  idx_tag = look_up_table.GetIndexOfVar(look_up_tag);
  look_up_table.LookUp_XYZ(idx_tag, &look_up_dat, prog, enth, mfrac);
  CHECK(look_up_dat == Approx(0.0000674286));

  /* find the table limits */

  auto limitsEnth = look_up_table.GetTableLimitsY();
  CHECK(SU2_TYPE::GetValue(*limitsEnth.first) == Approx(-1.0));
  CHECK(SU2_TYPE::GetValue(*limitsEnth.second) == Approx(1.0));

  auto limitsProgvar = look_up_table.GetTableLimitsX();
  CHECK(SU2_TYPE::GetValue(*limitsProgvar.first) == Approx(0.0));
  CHECK(SU2_TYPE::GetValue(*limitsProgvar.second) == Approx(1.0));

  /* lookup value outside of lookup table */

  prog = 1.10;
  enth = 1.1;
  mfrac = 2.0;
  look_up_tag = "Density";
  idx_tag = look_up_table.GetIndexOfVar(look_up_tag);
  look_up_table.LookUp_XYZ(idx_tag, &look_up_dat, prog, enth, mfrac);
  CHECK(look_up_dat == Approx(1.1738796125));
}

namespace {
/*!
 * \brief Structured table of nx by ny points split into triangles. The rows are displaced in y by
 * a tanh profile (shear), and the points are displaced randomly in x (jitter).
 */
struct TriangulatedTable {
  std::vector<su2double> x, y;
  std::vector<unsigned long> triangles;

  TriangulatedTable(unsigned long nx, unsigned long ny, passivedouble x_scale, passivedouble y_scale,
                    passivedouble shear, passivedouble jitter) {
    std::mt19937 gen(1);
    std::uniform_real_distribution<passivedouble> dist(-jitter, jitter);

    for (auto i = 0ul; i < nx; ++i) {
      for (auto j = 0ul; j < ny; ++j) {
        const bool boundary = i == 0 || i == nx - 1;
        const passivedouble s = passivedouble(i) / (nx - 1);
        x.push_back(x_scale * (s + (boundary ? 0.0 : dist(gen) / (nx - 1))));
        y.push_back(y_scale * (passivedouble(j) / (ny - 1) + shear * std::tanh(40 * (s - 0.5))));
      }
    }
    for (auto i = 0ul; i < nx - 1; ++i) {
      for (auto j = 0ul; j < ny - 1; ++j) {
        const auto p = i * ny + j;
        for (const auto q : {p, p + ny, p + ny + 1, p, p + ny + 1, p + 1}) triangles.push_back(q);
      }
    }
  }

  /*!
   * \brief Point with the given barycentric coordinates in a triangle.
   */
  std::array<su2double, 2> Point(unsigned long i_tri, const std::array<su2double, 3>& bary) const {
    std::array<su2double, 2> point = {0.0, 0.0};
    for (auto i = 0ul; i < 3; ++i) {
      point[0] += bary[i] * x[triangles[3 * i_tri + i]];
      point[1] += bary[i] * y[triangles[3 * i_tri + i]];
    }
    return point;
  }
};

void CheckTriangleSearch(const TriangulatedTable& table, passivedouble x_scale, passivedouble y_scale) {
  const auto n_triangles = table.triangles.size() / 3;
  CTrapezoidalMap map;
  REQUIRE(map.Build(table.x.size(), n_triangles, table.x.data(), table.y.data(), table.triangles.data()));

  unsigned long n_not_found = 0, n_wrong = 0;

  for (auto i_tri = 0ul; i_tri < n_triangles; ++i_tri) {
    /*--- Two interior points, one edge midpoint, and one vertex. ---*/
    const std::array<std::array<su2double, 3>, 4> queries = {
        {{0.3, 0.3, 0.4}, {0.9, 0.04, 0.06}, {0.5, 0.5, 0.0}, {1.0, 0.0, 0.0}}};

    for (auto i = 0ul; i < queries.size(); ++i) {
      const auto point = table.Point(i_tri, queries[i]);
      unsigned long id = n_triangles;
      std::array<su2double, 3> bary;
      if (!map.FindTriangle(point[0], point[1], id, bary)) {
        ++n_not_found;
        continue;
      }
      /*--- Vertices and edges are shared, only interior points have a unique triangle. ---*/
      if (i < 2 && id != i_tri) ++n_wrong;

      const auto found = table.Point(id, bary);
      if (std::abs(SU2_TYPE::GetValue(found[0] - point[0])) > 1e-9 * x_scale ||
          std::abs(SU2_TYPE::GetValue(found[1] - point[1])) > 1e-9 * y_scale) {
        ++n_wrong;
      }
    }
  }
  CHECK(n_not_found == 0);
  CHECK(n_wrong == 0);

  /*--- Points outside of the table. ---*/
  unsigned long id = 0;
  std::array<su2double, 3> bary;
  CHECK_FALSE(map.FindTriangle(0.5 * x_scale, 20 * y_scale, id, bary));
  CHECK_FALSE(map.FindTriangle(0.5 * x_scale, -20 * y_scale, id, bary));
  CHECK_FALSE(map.FindTriangle(-0.1 * x_scale, 0.5 * y_scale, id, bary));
  CHECK_FALSE(map.FindTriangle(1.1 * x_scale, 0.5 * y_scale, id, bary));
}
}  // namespace

TEST_CASE("Trapezoidal map triangle search", "[tabulated chemistry]") {
  SECTION("Structured table, edges span the bands") {
    CheckTriangleSearch(TriangulatedTable(20, 400, 1.0, 1.0, 0.0, 0.0), 1.0, 1.0);
  }
  SECTION("Steep edges") { CheckTriangleSearch(TriangulatedTable(60, 100, 1.0, 1.0, 10.0, 0.0), 1.0, 1.0); }
  SECTION("Unique x coordinates, edges end inside the bands") {
    CheckTriangleSearch(TriangulatedTable(20, 400, 1.0, 1.0, 0.0, 0.3), 1.0, 1.0);
  }
  SECTION("Dimensional pressure and enthalpy ranges") {
    CheckTriangleSearch(TriangulatedTable(20, 400, 1e5, 1e6, 0.0, 0.3), 1e5, 1e6);
  }
}
