/*!
 * \file sliding_mesh_geometry_tests.cpp
 * \brief Unit tests for the geometric kernels of the sliding-mesh interpolation.
 * \version 8.6.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors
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

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

#include "../../../Common/include/interface_interpolation/sliding_mesh_geometry.hpp"

namespace {

using Point2 = std::array<double, 2>;

/*--- Independent reference for the area of the intersection of two triangles: candidate points
 * (contained vertices + edge/edge intersections) followed by a convex hull (monotone chain) and the
 * shoelace formula. Deliberately different from the kernel under test. ---*/
double Cross(const Point2& o, const Point2& a, const Point2& b) {
  return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

bool InsideTriangle(const Point2& p, const Point2* t) {
  const double area = Cross(t[0], t[1], t[2]);
  const double tol = 1e-14 * std::abs(area);
  const double s = (area > 0) ? 1.0 : -1.0;
  return s * Cross(t[0], t[1], p) >= -tol && s * Cross(t[1], t[2], p) >= -tol && s * Cross(t[2], t[0], p) >= -tol;
}

double ReferenceOverlap(const Point2* P, const Point2* Q) {
  std::vector<Point2> pts;
  for (int i = 0; i < 3; ++i) {
    if (InsideTriangle(P[i], Q)) pts.push_back(P[i]);
    if (InsideTriangle(Q[i], P)) pts.push_back(Q[i]);
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const Point2 &a = P[i], &b = P[(i + 1) % 3], &c = Q[j], &d = Q[(j + 1) % 3];
      const double den = (b[0] - a[0]) * (d[1] - c[1]) - (b[1] - a[1]) * (d[0] - c[0]);
      if (den == 0.0) continue;
      const double t = ((c[0] - a[0]) * (d[1] - c[1]) - (c[1] - a[1]) * (d[0] - c[0])) / den;
      const double u = ((c[0] - a[0]) * (b[1] - a[1]) - (c[1] - a[1]) * (b[0] - a[0])) / den;
      if (t >= 0 && t <= 1 && u >= 0 && u <= 1) pts.push_back({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])});
    }
  }
  if (pts.size() < 3) return 0.0;
  std::sort(pts.begin(), pts.end());
  std::vector<Point2> hull(2 * pts.size());
  size_t k = 0;
  for (size_t i = 0; i < pts.size(); ++i) {
    while (k >= 2 && Cross(hull[k - 2], hull[k - 1], pts[i]) <= 0) --k;
    hull[k++] = pts[i];
  }
  for (size_t i = pts.size() - 1, t = k + 1; i > 0; --i) {
    while (k >= t && Cross(hull[k - 2], hull[k - 1], pts[i - 1]) <= 0) --k;
    hull[k++] = pts[i - 1];
  }
  hull.resize(k - 1);
  double area = 0.0;
  for (size_t i = 0; i < hull.size(); ++i) {
    const auto& p = hull[i];
    const auto& q = hull[(i + 1) % hull.size()];
    area += p[0] * q[1] - q[0] * p[1];
  }
  return 0.5 * std::abs(area);
}

/*--- Overlap computed by the kernel under test, for triangles in the z = 0 plane. ---*/
double KernelOverlap(const Point2* P, const Point2* Q) {
  su2double p[3][3], q[3][3];
  for (int i = 0; i < 3; ++i) {
    p[i][0] = P[i][0], p[i][1] = P[i][1], p[i][2] = 0.0;
    q[i][0] = Q[i][0], q[i][1] = Q[i][1], q[i][2] = 0.0;
  }
  const su2double normal[3] = {0.0, 0.0, 1.0};
  return SU2_TYPE::GetValue(
      SlidingMeshGeometry::Compute_Triangle_Intersection(p[0], p[1], p[2], q[0], q[1], q[2], normal));
}

double TriangleArea(const Point2* T) { return 0.5 * std::abs(Cross(T[0], T[1], T[2])); }

}  // namespace

TEST_CASE("Sliding mesh: segment overlap length", "[SlidingMesh]") {
  using SlidingMeshGeometry::ComputeLineIntersectionLength;
  const su2double dir2[2] = {1.0, 0.0};
  const su2double a1[2] = {0.0, 0.0}, a2[2] = {2.0, 0.0};

  /*--- Identical, contained, partial, disjoint, reversed. ---*/
  const su2double b_same[2][2] = {{0.0, 0.0}, {2.0, 0.0}};
  const su2double b_in[2][2] = {{0.5, 0.0}, {1.0, 0.0}};
  const su2double b_part[2][2] = {{1.5, 0.0}, {3.0, 0.0}};
  const su2double b_out[2][2] = {{2.5, 0.0}, {3.0, 0.0}};
  const su2double b_rev[2][2] = {{3.0, 0.0}, {1.5, 0.0}};
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_same[0], b_same[1], dir2) == Approx(2.0));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_in[0], b_in[1], dir2) == Approx(0.5));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_part[0], b_part[1], dir2) == Approx(0.5));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_out[0], b_out[1], dir2) == Approx(0.0).margin(1e-15));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_rev[0], b_rev[1], dir2) == Approx(0.5));
  /*--- Target containing nothing but inside the donor. ---*/
  const su2double b_big[2][2] = {{-1.0, 0.0}, {5.0, 0.0}};
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_big[0], b_big[1], dir2) == Approx(2.0));

  /*--- 3D, projected along the direction of segment A. ---*/
  const su2double dir3[3] = {1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0), 0.0};
  const su2double c1[3] = {0.0, 0.0, 0.0}, c2[3] = {1.0, 1.0, 0.0};
  const su2double d1[3] = {0.5, 0.5, 0.3}, d2[3] = {2.0, 2.0, 0.3};
  CHECK(ComputeLineIntersectionLength(3, c1, c2, d1, d2, dir3) == Approx(0.5 * std::sqrt(2.0)));
}

TEST_CASE("Sliding mesh: triangle overlap, simple configurations", "[SlidingMesh]") {
  const Point2 T[3] = {{0.0, 0.0}, {2.0, 0.0}, {0.0, 2.0}};

  /*--- Identical triangles, also with permuted / reversed vertices. ---*/
  const Point2 Tperm[3] = {T[1], T[2], T[0]};
  const Point2 Trev[3] = {T[0], T[2], T[1]};
  CHECK(KernelOverlap(T, T) == Approx(2.0));
  CHECK(KernelOverlap(T, Tperm) == Approx(2.0));
  CHECK(KernelOverlap(T, Trev) == Approx(2.0));

  /*--- Disjoint, and sharing only an edge. ---*/
  const Point2 far[3] = {{5.0, 5.0}, {6.0, 5.0}, {5.0, 6.0}};
  const Point2 edge[3] = {{2.0, 0.0}, {0.0, 2.0}, {2.0, 2.0}};
  CHECK(KernelOverlap(T, far) == Approx(0.0).margin(1e-14));
  CHECK(KernelOverlap(T, edge) == Approx(0.0).margin(1e-14));

  /*--- One triangle inside the other (both orders). ---*/
  const Point2 small[3] = {{0.25, 0.25}, {1.0, 0.25}, {0.25, 1.0}};
  CHECK(KernelOverlap(T, small) == Approx(TriangleArea(small)));
  CHECK(KernelOverlap(small, T) == Approx(TriangleArea(small)));
}

TEST_CASE("Sliding mesh: triangle overlap with no contained vertex", "[SlidingMesh]") {
  /*--- Star of David: triangle and its point reflection about the centroid, exact overlap 4/3. ---*/
  const Point2 P[3] = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 2.0}};
  const Point2 Q[3] = {{2.0, 4.0 / 3.0}, {0.0, 4.0 / 3.0}, {1.0, -2.0 / 3.0}};
  CHECK(KernelOverlap(P, Q) == Approx(4.0 / 3.0));
  CHECK(KernelOverlap(Q, P) == Approx(4.0 / 3.0));
}

/*--- The two cases below fail with the atan2 vertex ordering of develop (polygon vertices sorted by angle
 * around one of the polygon vertices, which wraps across +-pi). Tagged [!shouldfail] until fixed. ---*/

TEST_CASE("Sliding mesh: triangle overlap, ordering across the branch cut", "[SlidingMesh][!shouldfail]") {
  /*--- The first stored polygon point is Q's vertex (3,1); the other vertices lie on both sides of the
   * line y = 1 to its left, at finite angles around +-pi (not a round-off accident). Exact overlap 92/33;
   * develop returns 34/33. ---*/
  const Point2 P[3] = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
  const Point2 Q[3] = {{3.0, 1.0}, {1.0, 2.5}, {1.0, -0.5}};
  CHECK(KernelOverlap(P, Q) == Approx(92.0 / 33.0));
}

TEST_CASE("Sliding mesh: triangle overlap, random pairs vs reference", "[SlidingMesh][!shouldfail]") {
  std::mt19937 gen(1234);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  int wrong = 0;
  const int n = 20000;
  for (int k = 0; k < n; ++k) {
    Point2 P[3], Q[3];
    for (int i = 0; i < 3; ++i) {
      P[i] = {uni(gen), uni(gen)};
      Q[i] = {uni(gen), uni(gen)};
    }
    if (TriangleArea(P) < 1e-6 || TriangleArea(Q) < 1e-6) continue;
    const double ref = ReferenceOverlap(P, Q);
    if (std::abs(KernelOverlap(P, Q) - ref) > 1e-9 * TriangleArea(P)) ++wrong;
  }
  CHECK(wrong == 0);
}

TEST_CASE("Sliding mesh: triangle overlap is invariant to the projection plane", "[SlidingMesh]") {
  /*--- The same planar configuration placed in an arbitrary plane of 3D space gives the same area. ---*/
  const Point2 P[3] = {{0.0, 0.0}, {2.0, 0.0}, {0.0, 2.0}};
  const Point2 Q[3] = {{0.25, 0.25}, {1.0, 0.25}, {0.25, 1.0}};
  const double e1[3] = {2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0};  // orthonormal basis (e1, e2, n)
  const double e2[3] = {-1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0), 0.0};
  su2double n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]};
  const double origin[3] = {1.0, -2.0, 3.0};
  su2double p[3][3], q[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int d = 0; d < 3; ++d) {
      p[i][d] = origin[d] + P[i][0] * e1[d] + P[i][1] * e2[d];
      q[i][d] = origin[d] + Q[i][0] * e1[d] + Q[i][1] * e2[d] + 1e-3 * SU2_TYPE::GetValue(n[d]);  // small offset
    }
  }
  const double area =
      SU2_TYPE::GetValue(SlidingMeshGeometry::Compute_Triangle_Intersection(p[0], p[1], p[2], q[0], q[1], q[2], n));
  CHECK(area == Approx(TriangleArea(Q)));
}
