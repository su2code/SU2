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
#include <set>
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

/*--- Exact values are checked to near machine precision (Catch's default Approx allows ~1e-5 relative). ---*/
Approx Exact(double value) { return Approx(value).epsilon(1e-12).margin(1e-14); }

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
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_same[0], b_same[1], dir2) == Exact(2.0));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_in[0], b_in[1], dir2) == Exact(0.5));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_part[0], b_part[1], dir2) == Exact(0.5));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_out[0], b_out[1], dir2) == Approx(0.0).epsilon(1e-12).margin(1e-15));
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_rev[0], b_rev[1], dir2) == Exact(0.5));
  /*--- Target containing nothing but inside the donor. ---*/
  const su2double b_big[2][2] = {{-1.0, 0.0}, {5.0, 0.0}};
  CHECK(ComputeLineIntersectionLength(2, a1, a2, b_big[0], b_big[1], dir2) == Exact(2.0));

  /*--- 3D, projected along the direction of segment A. ---*/
  const su2double dir3[3] = {1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0), 0.0};
  const su2double c1[3] = {0.0, 0.0, 0.0}, c2[3] = {1.0, 1.0, 0.0};
  const su2double d1[3] = {0.5, 0.5, 0.3}, d2[3] = {2.0, 2.0, 0.3};
  CHECK(ComputeLineIntersectionLength(3, c1, c2, d1, d2, dir3) == Exact(0.5 * std::sqrt(2.0)));
}

TEST_CASE("Sliding mesh: segment overlap, random segments vs interval formula", "[SlidingMesh]") {
  /*--- Independent reference: project the four end points on the direction and intersect the two intervals. Random
   * directions (also opposite to segment A), 2D and 3D, overlapping and disjoint pairs. ---*/
  std::mt19937 gen(4321);
  std::uniform_real_distribution<double> uni(-1.0, 1.0);
  int wrong = 0;
  for (int k = 0; k < 4000; ++k) {
    const unsigned short nDim = 2 + k % 2;
    su2double A1[3], A2[3], B1[3], B2[3], dir[3] = {0.0, 0.0, 0.0};
    double norm = 0.0;
    for (int d = 0; d < nDim; ++d) {
      A1[d] = uni(gen), A2[d] = uni(gen), B1[d] = uni(gen), B2[d] = uni(gen);
      dir[d] = uni(gen);
      norm += SU2_TYPE::GetValue(dir[d] * dir[d]);
    }
    if (norm < 1e-4) continue;
    for (int d = 0; d < nDim; ++d) dir[d] /= std::sqrt(norm);
    auto proj = [&](const su2double* x) {
      double v = 0.0;
      for (int d = 0; d < nDim; ++d) v += SU2_TYPE::GetValue(x[d] * dir[d]);
      return v;
    };
    const double a1 = proj(A1), a2 = proj(A2), b1 = proj(B1), b2 = proj(B2);
    const double ref =
        std::max(0.0, std::min(std::max(a1, a2), std::max(b1, b2)) - std::max(std::min(a1, a2), std::min(b1, b2)));
    const double val =
        SU2_TYPE::GetValue(SlidingMeshGeometry::ComputeLineIntersectionLength(nDim, A1, A2, B1, B2, dir));
    if (std::abs(val - ref) > 1e-12) ++wrong;
  }
  CHECK(wrong == 0);
}

TEST_CASE("Sliding mesh: segment overlap, lattice segments with shared end points", "[SlidingMesh]") {
  /*--- All pairs of segments with end points on a 5-point lattice along the direction (shared, nested and
   * coincident end points, both orientations of each segment), offset normal to the direction, both signs of the
   * direction, 2D and 3D, against the interval formula. Random end points never coincide. ---*/
  const double lattice[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
  int wrong = 0, count = 0;
  for (unsigned short nDim = 2; nDim <= 3; ++nDim) {
    for (const double sign : {1.0, -1.0}) {
      su2double dir[3] = {0.0, 0.0, 0.0};
      dir[nDim - 1] = sign;
      for (int i = 0; i < 625; ++i) {
        const double t[4] = {lattice[i % 5], lattice[(i / 5) % 5], lattice[(i / 25) % 5], lattice[i / 125]};
        su2double P[4][3] = {};
        for (int e = 0; e < 4; ++e) {
          P[e][0] = 0.1 * e;
          P[e][nDim - 1] = t[e];
        }
        const double ref = std::max(0.0, std::min(std::max(t[0], t[1]), std::max(t[2], t[3])) -
                                             std::max(std::min(t[0], t[1]), std::min(t[2], t[3])));
        const double val =
            SU2_TYPE::GetValue(SlidingMeshGeometry::ComputeLineIntersectionLength(nDim, P[0], P[1], P[2], P[3], dir));
        if (std::abs(val - ref) > 1e-14) ++wrong;
        ++count;
      }
    }
  }
  CHECK(count == 2500);
  CHECK(wrong == 0);
}

TEST_CASE("Sliding mesh: triangle overlap, simple configurations", "[SlidingMesh]") {
  const Point2 T[3] = {{0.0, 0.0}, {2.0, 0.0}, {0.0, 2.0}};

  /*--- Identical triangles, also with permuted / reversed vertices. ---*/
  const Point2 Tperm[3] = {T[1], T[2], T[0]};
  const Point2 Trev[3] = {T[0], T[2], T[1]};
  CHECK(KernelOverlap(T, T) == Exact(2.0));
  CHECK(KernelOverlap(T, Tperm) == Exact(2.0));
  CHECK(KernelOverlap(T, Trev) == Exact(2.0));

  /*--- Disjoint, and sharing only an edge. ---*/
  const Point2 far[3] = {{5.0, 5.0}, {6.0, 5.0}, {5.0, 6.0}};
  const Point2 edge[3] = {{2.0, 0.0}, {0.0, 2.0}, {2.0, 2.0}};
  CHECK(KernelOverlap(T, far) == Approx(0.0).epsilon(1e-12).margin(1e-14));
  CHECK(KernelOverlap(T, edge) == Approx(0.0).epsilon(1e-12).margin(1e-14));

  /*--- One triangle inside the other (both orders). ---*/
  const Point2 small[3] = {{0.25, 0.25}, {1.0, 0.25}, {0.25, 1.0}};
  CHECK(KernelOverlap(T, small) == Exact(TriangleArea(small)));
  CHECK(KernelOverlap(small, T) == Exact(TriangleArea(small)));
}

TEST_CASE("Sliding mesh: triangle overlap with no contained vertex", "[SlidingMesh]") {
  /*--- Star of David: triangle and its point reflection about the centroid, exact overlap 4/3. ---*/
  const Point2 P[3] = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 2.0}};
  const Point2 Q[3] = {{2.0, 4.0 / 3.0}, {0.0, 4.0 / 3.0}, {1.0, -2.0 / 3.0}};
  CHECK(KernelOverlap(P, Q) == Exact(4.0 / 3.0));
  CHECK(KernelOverlap(Q, P) == Exact(4.0 / 3.0));
}

/*--- The two cases below failed with the atan2 vertex ordering used before (polygon vertices sorted by angle
 * around one of the polygon vertices, which wraps across +-pi): wrong area in ~14% of random pairs. ---*/

TEST_CASE("Sliding mesh: triangle overlap, ordering across the branch cut", "[SlidingMesh]") {
  /*--- The first stored polygon point is Q's vertex (3,1); the other vertices lie on both sides of the
   * line y = 1 to its left, at finite angles around +-pi (not a round-off accident). Exact overlap 92/33;
   * the atan2 ordering returned 34/33. ---*/
  const Point2 P[3] = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
  const Point2 Q[3] = {{3.0, 1.0}, {1.0, 2.5}, {1.0, -0.5}};
  CHECK(KernelOverlap(P, Q) == Exact(92.0 / 33.0));
}

TEST_CASE("Sliding mesh: triangle overlap, random pairs vs reference", "[SlidingMesh]") {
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

TEST_CASE("Sliding mesh: triangle overlap, lattice pairs with shared vertices and collinear edges", "[SlidingMesh]") {
  /*--- Vertices on a 5x5 lattice (exact binary fractions): shared vertices, vertices on edges, collinear and
   * partially coincident edges, touching corners, i.e. the contacts of matching and nearly matching interfaces. ---*/
  std::mt19937 gen(97);
  std::uniform_int_distribution<int> lat(0, 4);
  int wrong = 0, tested = 0;
  for (int k = 0; k < 20000; ++k) {
    Point2 P[3], Q[3];
    for (int i = 0; i < 3; ++i) {
      P[i] = {0.25 * lat(gen), 0.25 * lat(gen)};
      Q[i] = {0.25 * lat(gen), 0.25 * lat(gen)};
    }
    if (TriangleArea(P) == 0.0 || TriangleArea(Q) == 0.0) continue;
    ++tested;
    if (std::abs(KernelOverlap(P, Q) - ReferenceOverlap(P, Q)) > 1e-12) ++wrong;
  }
  CHECK(tested > 10000);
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
  CHECK(area == Exact(TriangleArea(Q)));
}

namespace {

/*--- A planar (z = 0) surface patch in the format of the reconstructed sliding-mesh boundary: edge-connected
 * neighbours as sorted lists (as ReconstructBoundary builds them) and faces with 4 slots. ---*/
struct Patch {
  su2activematrix coord;
  su2vector<unsigned long> map, start, nNeigh, nFaceNodes, faceNodes, vfStart, vfFaces;

  Patch(const std::vector<std::array<double, 2>>& pts, const std::vector<std::vector<unsigned long>>& faces) {
    const auto n = pts.size();
    coord.resize(n, 3);
    for (size_t i = 0; i < n; ++i) coord(i, 0) = pts[i][0], coord(i, 1) = pts[i][1], coord(i, 2) = 0.0;
    std::vector<std::set<unsigned long>> neigh(n);
    nFaceNodes.resize(faces.size());
    faceNodes.resize(4 * faces.size());
    for (size_t f = 0; f < faces.size(); ++f) {
      const auto& F = faces[f];
      nFaceNodes[f] = F.size();
      for (size_t k = 0; k < 4; ++k) faceNodes[4 * f + k] = k < F.size() ? F[k] : n;
      for (size_t k = 0; k < F.size(); ++k) {  // edges of the face (consecutive nodes)
        neigh[F[k]].insert(F[(k + 1) % F.size()]);
        neigh[F[(k + 1) % F.size()]].insert(F[k]);
      }
    }
    start.resize(n);
    nNeigh.resize(n);
    size_t total = 0;
    for (size_t i = 0; i < n; ++i) start[i] = total, nNeigh[i] = neigh[i].size(), total += neigh[i].size();
    map.resize(total);
    for (size_t i = 0, k = 0; i < n; ++i)
      for (auto j : neigh[i]) map[k++] = j;
    SlidingMeshGeometry::BuildVertexFaces(n, nFaceNodes, faceNodes, vfStart, vfFaces);
  }

  /*--- Area of the dual element of a vertex as the supermesh integrates it: sum of the areas of the fan triangles
   * (element[0], element[i], element[i+1]). With signed = true the triangle areas keep their sign: equal magnitudes
   * mean that the fan has one orientation (no fan triangle folds back over another). ---*/
  double DualArea(unsigned long v, bool signedArea = false) const {
    std::vector<std::array<su2double, 3>> buf(2 * nNeigh[v] + 2);
    std::vector<su2double*> el(buf.size());
    for (size_t i = 0; i < buf.size(); ++i) el[i] = buf[i].data();
    const int nPts = SlidingMeshGeometry::BuildDualSurfaceElement(map, start, nNeigh, coord, vfStart, vfFaces,
                                                                  nFaceNodes, faceNodes, v, el.data());
    double area = 0.0;
    for (int i = 1; i < nPts - 1; ++i) {
      const double ax = SU2_TYPE::GetValue(el[i][0] - el[0][0]), ay = SU2_TYPE::GetValue(el[i][1] - el[0][1]);
      const double bx = SU2_TYPE::GetValue(el[i + 1][0] - el[0][0]), by = SU2_TYPE::GetValue(el[i + 1][1] - el[0][1]);
      area += signedArea ? 0.5 * (ax * by - ay * bx) : 0.5 * std::abs(ax * by - ay * bx);
    }
    return signedArea ? std::abs(area) : area;
  }
};

/*--- 3x3 nodes on the unit grid, node index = 3*j + i. ---*/
std::vector<std::array<double, 2>> Grid3x3() {
  std::vector<std::array<double, 2>> p;
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i) p.push_back({double(i), double(j)});
  return p;
}

}  // namespace

TEST_CASE("Sliding mesh: dual surface element on quadrilaterals", "[SlidingMesh]") {
  const Patch quads(Grid3x3(), {{0, 1, 4, 3}, {1, 2, 5, 4}, {3, 4, 7, 6}, {4, 5, 8, 7}});
  CHECK(quads.DualArea(4) == Exact(1.0));   // interior: closed ring of 4 quads
  CHECK(quads.DualArea(1) == Exact(0.5));   // marker edge: open ring
  CHECK(quads.DualArea(0) == Exact(0.25));  // marker corner
  double total = 0.0;
  for (unsigned long v = 0; v < 9; ++v) total += quads.DualArea(v);
  CHECK(total == Exact(4.0));  // the dual elements tile the patch
}

TEST_CASE("Sliding mesh: dual surface element on triangles and mixed faces", "[SlidingMesh]") {
  const Patch tris(Grid3x3(), {{0, 1, 4}, {0, 4, 3}, {1, 2, 5}, {1, 5, 4}, {3, 4, 7}, {3, 7, 6}, {4, 5, 8}, {4, 8, 7}});
  double total = 0.0;
  for (unsigned long v = 0; v < 9; ++v) total += tris.DualArea(v);
  CHECK(total == Exact(4.0));
  CHECK(tris.DualArea(4) == Exact(6 * 0.5 / 3.0));  // 6 incident triangles of area 1/2, one third each

  const Patch mixed(Grid3x3(), {{0, 1, 4, 3}, {1, 2, 5}, {1, 5, 4}, {3, 4, 7, 6}, {4, 5, 8, 7}});
  total = 0.0;
  for (unsigned long v = 0; v < 9; ++v) total += mixed.DualArea(v);
  CHECK(total == Exact(4.0));
  CHECK(mixed.DualArea(4) == Exact(3 * 0.25 + 0.5 / 3.0));  // 3 quads (1/4 each) + 1 triangle (1/3 of 1/2)
}

TEST_CASE("Sliding mesh: periodic transformation powers and period offset", "[SlidingMesh]") {
  using SlidingMeshGeometry::PeriodicTransform;
  const double deg = std::acos(-1.0) / 180.0;

  /*--- Rotation by 20 degrees about the x axis: 18 periods are the identity, T^-1 T is the identity, and T^3 equals
   * three successive applications. ---*/
  const su2double angles[3] = {20.0 * deg, 0.0, 0.0}, center[3] = {0.0, 0.0, 0.0}, zero[3] = {0.0, 0.0, 0.0};
  const auto T = PeriodicTransform::FromMarker(angles, center, zero);
  CHECK(T.Rotates());
  const su2double x[3] = {0.3, 0.8, -0.1};
  su2double y[3], z[3], w[3];
  T.Power(18).Apply(3, x, y);
  for (int i = 0; i < 3; i++) CHECK(y[i] == Approx(x[i]).epsilon(1e-12).margin(1e-12));
  T.Inverse().After(T).Apply(3, x, y);
  for (int i = 0; i < 3; i++) CHECK(y[i] == Approx(x[i]).epsilon(1e-12).margin(1e-14));
  T.Apply(3, x, y);
  T.Apply(3, y, z);
  T.Apply(3, z, w);
  T.Power(3).Apply(3, x, y);
  for (int i = 0; i < 3; i++) CHECK(y[i] == Approx(w[i]).epsilon(1e-12).margin(1e-14));

  /*--- Rotation about z through a point off the origin (2D), 30 degrees: 12 periods are the identity. ---*/
  const su2double anglesZ[3] = {0.0, 0.0, 30.0 * deg}, centerZ[3] = {1.0, 2.0, 0.0};
  const auto Tz = PeriodicTransform::FromMarker(anglesZ, centerZ, zero);
  const su2double p[2] = {1.5, 2.2};
  Tz.Power(12).Apply(2, p, y);
  for (int i = 0; i < 2; i++) CHECK(y[i] == Approx(p[i]).epsilon(1e-12).margin(1e-12));
  Tz.Power(-5).After(Tz.Power(5)).Apply(2, p, y);
  for (int i = 0; i < 2; i++) CHECK(y[i] == Approx(p[i]).epsilon(1e-12).margin(1e-12));

  /*--- Translation by the pitch 0.105 in y: powers are multiples; no rotation. ---*/
  const su2double trans[3] = {0.0, 0.105, 0.0};
  const auto Tt = PeriodicTransform::FromMarker(zero, zero, trans);
  CHECK_FALSE(Tt.Rotates());
  const auto Tm2 = Tt.Power(-2);
  CHECK(Tm2.translation[1] == Exact(-0.21));
  CHECK(Tm2.translation[0] == 0.0);

  /*--- Period offset: rotated point 3 periods (+4 degrees) away; translated point 0.33 = 3.14 pitches away. ---*/
  const su2double a[3] = {0.0, std::cos(10.0 * deg), std::sin(10.0 * deg)};
  const su2double b[3] = {0.5, std::cos(74.0 * deg), std::sin(74.0 * deg)};
  CHECK(SlidingMeshGeometry::PeriodOffset(3, T, a, b) == 3);
  CHECK(SlidingMeshGeometry::PeriodOffset(3, T, b, a) == -3);
  const su2double a2[2] = {0.0, 0.0}, b2[2] = {0.1, 0.33};
  CHECK(SlidingMeshGeometry::PeriodOffset(2, Tt, a2, b2) == 3);
  CHECK(SlidingMeshGeometry::PeriodOffset(2, Tt, b2, a2) == -3);
}

TEST_CASE("Sliding mesh: degenerate inputs give a zero overlap, never a non-finite one", "[SlidingMesh]") {
  /*--- The supermesh relies on this: a zero overlap stops the 2D march and leads to the nearest-donor fallback. ---*/
  const double nan = std::nan("");
  const su2double A1[2] = {0.0, 0.0}, A2[2] = {0.0, 0.0}, B1[2] = {-1.0, 0.0}, B2[2] = {1.0, 0.0};
  const su2double dirX[2] = {1.0, 0.0}, dirNaN[2] = {nan, nan};

  /*--- Zero-length target segment (its direction would be 0/0). ---*/
  CHECK(SlidingMeshGeometry::ComputeLineIntersectionLength(2, A1, A2, B1, B2, dirX) == 0.0);
  CHECK(SlidingMeshGeometry::ComputeLineIntersectionLength(2, A1, A2, B1, B2, dirNaN) == 0.0);
  const su2double C2[2] = {1.0, 0.0};
  CHECK(SlidingMeshGeometry::ComputeLineIntersectionLength(2, A1, C2, B1, B2, dirNaN) == 0.0);

  /*--- Collinear (zero-area) triangles and a zero projection normal. ---*/
  const su2double T1[3] = {0.0, 0.0, 0.0}, T2[3] = {1.0, 0.0, 0.0}, T3[3] = {0.5, 1.0, 0.0};
  const su2double L1[3] = {0.0, 0.5, 0.0}, L2[3] = {0.5, 0.5, 0.0}, L3[3] = {1.0, 0.5, 0.0};
  const su2double nz[3] = {0.0, 0.0, 1.0}, n0[3] = {0.0, 0.0, 0.0};
  CHECK(SlidingMeshGeometry::Compute_Triangle_Intersection(T1, T2, T3, L1, L2, L3, nz) == 0.0);
  CHECK(SlidingMeshGeometry::Compute_Triangle_Intersection(L1, L2, L3, T1, T2, T3, nz) == 0.0);
  CHECK(SlidingMeshGeometry::Compute_Triangle_Intersection(T1, T2, T3, T1, T2, T3, n0) == 0.0);
  CHECK(SlidingMeshGeometry::Compute_Triangle_Intersection(T1, T2, T3, T1, T2, T3, nz) == Exact(0.5));
}

TEST_CASE("Sliding mesh: dual surface element on irregular mixed patches vs per-face reference", "[SlidingMesh]") {
  /*--- Jittered grids, each cell a quadrilateral or two triangles (random diagonal), node numbers randomly permuted
   * (so the sorted neighbour lists follow no geometric order). Independent reference for the median dual of a vertex:
   * for every face around it, the quadrilateral (vertex, mid-point of the edge to the next face node, face centroid
   * as the average of its nodes, mid-point of the edge to the previous face node), summed. ---*/
  std::mt19937 gen(2026);
  std::uniform_real_distribution<double> jit(-0.2, 0.2);
  std::uniform_int_distribution<int> coin(0, 2);
  for (int trial = 0; trial < 20; ++trial) {
    const int nx = 4 + trial % 3, ny = 3 + trial % 4, n = nx * ny;
    std::vector<int> perm(n);
    for (int i = 0; i < n; ++i) perm[i] = i;
    std::shuffle(perm.begin(), perm.end(), gen);
    std::vector<std::array<double, 2>> pts(n);
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const bool inner = i > 0 && j > 0 && i < nx - 1 && j < ny - 1;
        pts[perm[j * nx + i]] = {i + (inner ? jit(gen) : 0.0), j + (inner ? jit(gen) : 0.0)};
      }
    std::vector<std::vector<unsigned long>> faces;
    for (int j = 0; j + 1 < ny; ++j)
      for (int i = 0; i + 1 < nx; ++i) {
        const unsigned long a = perm[j * nx + i], b = perm[j * nx + i + 1], c = perm[(j + 1) * nx + i + 1],
                            d = perm[(j + 1) * nx + i];
        const int kind = coin(gen);
        if (kind == 0)
          faces.push_back({a, b, c, d});
        else if (kind == 1)
          faces.push_back({a, b, c}), faces.push_back({a, c, d});
        else
          faces.push_back({a, b, d}), faces.push_back({b, c, d});
      }
    const Patch patch(pts, faces);

    std::vector<double> ref(n, 0.0);
    for (const auto& F : faces) {
      const size_t m = F.size();
      double cx = 0.0, cy = 0.0;
      for (auto v : F) cx += pts[v][0] / m, cy += pts[v][1] / m;
      for (size_t k = 0; k < m; ++k) {
        const auto& p = pts[F[k]];
        const auto& nxt = pts[F[(k + 1) % m]];
        const auto& prv = pts[F[(k + m - 1) % m]];
        const double q[4][2] = {{p[0], p[1]},
                                {0.5 * (p[0] + nxt[0]), 0.5 * (p[1] + nxt[1])},
                                {cx, cy},
                                {0.5 * (p[0] + prv[0]), 0.5 * (p[1] + prv[1])}};
        double a = 0.0;
        for (int r = 0; r < 4; ++r) a += q[r][0] * q[(r + 1) % 4][1] - q[(r + 1) % 4][0] * q[r][1];
        ref[F[k]] += 0.5 * std::abs(a);
      }
    }
    int wrong = 0, folded = 0;
    for (int v = 0; v < n; ++v) {
      const double area = patch.DualArea(v);
      if (std::abs(area - ref[v]) > 1e-12) ++wrong;
      if (std::abs(patch.DualArea(v, true) - area) > 1e-12) ++folded;
    }
    CHECK(wrong == 0);
    CHECK(folded == 0);
  }
}
