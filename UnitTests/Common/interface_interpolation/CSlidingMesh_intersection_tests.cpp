/*!
 * \file CSlidingMesh_intersection_tests.cpp
 * \brief Intersection area of two triangles used by the 3D sliding mesh interpolation.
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
#include <cmath>
#include <vector>
#include "../../../Common/include/interface_interpolation/CSlidingMesh.hpp"

struct CSlidingMeshIntersectionTestAccess {
  static su2double Area2D(const su2double* P1, const su2double* P2, const su2double* P3, const su2double* Q1,
                          const su2double* Q2, const su2double* Q3) {
    return CSlidingMesh::ComputeIntersectionArea(P1, P2, P3, Q1, Q2, Q3);
  }
  static su2double Area3D(const su2double* A1, const su2double* A2, const su2double* A3, const su2double* B1,
                          const su2double* B2, const su2double* B3, const su2double* direction) {
    return CSlidingMesh::Compute_Triangle_Intersection(A1, A2, A3, B1, B2, B3, direction);
  }
};

namespace {

using Triangle = std::array<std::array<su2double, 2>, 3>;

su2double Area2D(const Triangle& p, const Triangle& q) {
  return CSlidingMeshIntersectionTestAccess::Area2D(p[0].data(), p[1].data(), p[2].data(), q[0].data(), q[1].data(),
                                                    q[2].data());
}

su2double TriangleArea(const Triangle& t) {
  return 0.5 * fabs((t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[1][1] - t[0][1]) * (t[2][0] - t[0][0]));
}

/*--- Triangulated patch of the unit square in the plane z = 0 (n x n cells, each split into two triangles, interior
 *    points optionally moved). The median-dual element of a vertex is built here from the faces, independently of the
 *    sliding mesh: per face, the triangles (vertex, edge midpoint, face centroid) and (vertex, face centroid, other
 *    edge midpoint). ---*/
struct Patch {
  std::vector<std::array<su2double, 2>> points;
  std::vector<std::array<unsigned long, 3>> faces;

  Patch(unsigned long n, bool skew) {
    auto id = [n](unsigned long i, unsigned long j) { return i * (n + 1) + j; };
    for (auto i = 0ul; i <= n; i++) {
      for (auto j = 0ul; j <= n; j++) {
        su2double x = su2double(i) / n, y = su2double(j) / n;
        if (skew && i > 0 && i < n && j > 0 && j < n) {
          x += 0.15 / n * std::sin(3.0 * i + 2.0 * j);
          y += 0.15 / n * std::cos(2.0 * i + 5.0 * j);
        }
        points.push_back({x, y});
      }
    }
    for (auto i = 0ul; i < n; i++) {
      for (auto j = 0ul; j < n; j++) {
        faces.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
        faces.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
      }
    }
  }

  /*--- The triangles that make up the median-dual element of vertex i. ---*/
  std::vector<Triangle> DualPieces(unsigned long i) const {
    std::vector<Triangle> pieces;
    for (const auto& f : faces) {
      for (auto k = 0u; k < 3; k++) {
        if (f[k] != i) continue;
        const auto& p = points[i];
        const auto& a = points[f[(k + 1) % 3]];
        const auto& b = points[f[(k + 2) % 3]];
        const std::array<su2double, 2> g = {(p[0] + a[0] + b[0]) / 3, (p[1] + a[1] + b[1]) / 3};
        const std::array<su2double, 2> m1 = {(p[0] + a[0]) / 2, (p[1] + a[1]) / 2};
        const std::array<su2double, 2> m2 = {(p[0] + b[0]) / 2, (p[1] + b[1]) / 2};
        pieces.push_back({p, m1, g});
        pieces.push_back({p, g, m2});
      }
    }
    return pieces;
  }

  su2double DualArea(unsigned long i) const {
    su2double area = 0.0;
    for (const auto& t : DualPieces(i)) area += TriangleArea(t);
    return area;
  }
};

}  // namespace

TEST_CASE("Sliding mesh triangle intersection area", "[Interpolation]") {
  const Triangle unit = {{{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}}};

  SECTION("Analytic pairs") {
    auto Check = [](const Triangle& p, const Triangle& q, double exact) {
      CHECK(SU2_TYPE::GetValue(Area2D(p, q)) == Approx(exact).epsilon(1e-14).margin(1e-15));
    };
    Check(unit, unit, 0.5);                                     // identical
    Check(unit, {{{0.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}}}, 0.5);   // other orientation
    Check({{{0.1, 0.1}, {0.3, 0.1}, {0.1, 0.3}}}, unit, 0.02);  // contained
    Check(unit, {{{0.1, 0.1}, {0.3, 0.1}, {0.1, 0.3}}}, 0.02);  // contains
    Check(unit, {{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}}}, 0.25);  // partial
    Check(unit, {{{1.0, 0.0}, {0.0, 1.0}, {1.0, 1.0}}}, 0.0);   // common edge
    Check(unit, {{{1.0, 0.0}, {2.0, 0.0}, {1.0, 1.0}}}, 0.0);   // common corner
    Check(unit, {{{2.0, 2.0}, {3.0, 2.0}, {2.0, 3.0}}}, 0.0);   // disjoint
    Check(unit, {{{0.0, 0.0}, {0.5, 0.5}, {1.0, 1.0}}}, 0.0);   // zero area
    /*--- Partial overlap whose polygon points, seen from the first one, lie on both sides of the negative x axis. ---*/
    Check({{{0.5, 1.0}, {-0.75, -0.25}, {-1.0, -0.25}}}, {{{0.5, 0.0}, {-0.5, 0.5}, {-0.5, -0.75}}}, 1.0 / 24);
  }

  SECTION("Triangles in a plane of any orientation") {
    /*--- The unit triangle and the partial overlap above, rotated into the plane normal to (1, 2, 2). ---*/
    const su2double e1[3] = {2.0 / 3, -2.0 / 3, 1.0 / 3}, e2[3] = {2.0 / 3, 1.0 / 3, -2.0 / 3};
    const su2double normal[3] = {1.0, 2.0, 2.0};
    auto To3D = [&](su2double u, su2double v, su2double* x) {
      for (auto iDim = 0u; iDim < 3; iDim++) x[iDim] = 0.5 + u * e1[iDim] + v * e2[iDim];
    };
    su2double a1[3], a2[3], a3[3], b1[3], b2[3], b3[3];
    To3D(0, 0, a1);
    To3D(1, 0, a2);
    To3D(0, 1, a3);
    To3D(0, 0, b1);
    To3D(1, 0, b2);
    To3D(1, 1, b3);
    CHECK(SU2_TYPE::GetValue(CSlidingMeshIntersectionTestAccess::Area3D(a1, a2, a3, b1, b2, b3, normal)) ==
          Approx(0.25).epsilon(1e-14));
  }

  SECTION("Dual elements intersected with themselves (identical and touching triangles)") {
    for (const bool skew : {false, true}) {
      const Patch patch(3, skew);
      for (auto i = 0ul; i < patch.points.size(); i++) {
        const auto pieces = patch.DualPieces(i);
        su2double area = 0.0;
        for (const auto& p : pieces)
          for (const auto& q : pieces) area += Area2D(p, q);
        CHECK(SU2_TYPE::GetValue(area) == Approx(SU2_TYPE::GetValue(patch.DualArea(i))).epsilon(1e-14));
      }
    }
  }

  SECTION("A triangle intersected with all dual elements of a patch that covers it") {
    const Patch patch(5, true);
    for (const Triangle& target :
         {Triangle{{{0.2, 0.3}, {0.7, 0.25}, {0.45, 0.8}}}, Triangle{{{0.05, 0.05}, {0.95, 0.1}, {0.5, 0.5}}}}) {
      su2double area = 0.0;
      for (auto i = 0ul; i < patch.points.size(); i++)
        for (const auto& q : patch.DualPieces(i)) area += Area2D(target, q);
      CHECK(SU2_TYPE::GetValue(area) == Approx(SU2_TYPE::GetValue(TriangleArea(target))).epsilon(1e-14));
    }
  }
}
