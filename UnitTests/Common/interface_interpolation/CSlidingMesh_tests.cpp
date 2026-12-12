/*!
 * \file CSlidingMesh_tests.cpp
 * \brief Dual surface elements of the 3D sliding mesh interpolation on triangular, quadrilateral and mixed faces.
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
#include <set>
#include <vector>
#include "../../../Common/include/interface_interpolation/CSlidingMesh.hpp"

struct CSlidingMeshTestAccess {
  template <class... Ts>
  static int Build_3D_surface_element(Ts&&... args) {
    return CSlidingMesh::Build_3D_surface_element(std::forward<Ts>(args)...);
  }
};

namespace {

using Face = std::vector<unsigned long>;
using Point = std::array<su2double, 3>;

/*--- Surface patch on the plane z = 0, given by its points and faces, in the form that
 *    CInterpolator::ReconstructBoundary hands to the sliding mesh: for each vertex its edge
 *    neighbours (sorted), followed by the opposite corners of its quadrilaterals (sorted). ---*/
struct Patch {
  std::vector<Point> points;
  std::vector<Face> faces;

  su2vector<unsigned long> map, start, nNeighbor, nEdge;
  su2activematrix coord;

  void Reconstruct() {
    const auto nPoint = points.size();
    std::vector<std::set<unsigned long>> edges(nPoint), diagonals(nPoint);
    for (const auto& face : faces) {
      const auto n = face.size();
      for (auto k = 0ul; k < n; k++) {
        edges[face[k]].insert(face[(k + 1) % n]);
        edges[face[k]].insert(face[(k + n - 1) % n]);
        if (n == 4) diagonals[face[k]].insert(face[(k + 2) % 4]);
      }
    }
    nNeighbor.resize(nPoint);
    nEdge.resize(nPoint);
    start.resize(nPoint);
    coord.resize(nPoint, 3);
    std::vector<unsigned long> linked;
    for (auto i = 0ul; i < nPoint; i++) {
      for (const auto j : edges[i]) diagonals[i].erase(j);
      start[i] = linked.size();
      for (const auto j : edges[i]) linked.push_back(j);
      for (const auto j : diagonals[i]) linked.push_back(j);
      nEdge[i] = edges[i].size();
      nNeighbor[i] = edges[i].size() + diagonals[i].size();
      for (auto iDim = 0u; iDim < 3; iDim++) coord(i, iDim) = points[i][iDim];
    }
    map.resize(linked.size());
    for (auto i = 0ul; i < linked.size(); i++) map[i] = linked[i];
  }

  /*--- Area of the dual element of vertex i built by the sliding mesh (fan around element[0],
   *    as in CSlidingMesh::SetTransferCoeff). ---*/
  su2double SlidingMeshDualArea(unsigned long i) const {
    const auto nMax = 2 * (nNeighbor[i] + 1);
    std::vector<std::array<su2double, 3>> storage(nMax);
    std::vector<su2double*> element(nMax);
    for (auto k = 0ul; k < nMax; k++) element[k] = storage[k].data();
    const int nNode =
        CSlidingMeshTestAccess::Build_3D_surface_element(map, start, nNeighbor, nEdge, coord, i, element.data());
    su2double area = 0.0;
    for (int k = 1; k < nNode - 1; k++) {
      const su2double* a = element[0];
      const su2double* b = element[k];
      const su2double* c = element[k + 1];
      area += 0.5 * std::abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
    }
    return area;
  }

  /*--- Median-dual area of vertex i computed from the faces: for each face, the quadrilateral
   *    (vertex, edge midpoint, face centroid, edge midpoint). ---*/
  su2double MedianDualArea(unsigned long i) const {
    su2double area = 0.0;
    for (const auto& face : faces) {
      const auto n = face.size();
      for (auto k = 0ul; k < n; k++) {
        if (face[k] != i) continue;
        const auto& p = points[i];
        const auto& next = points[face[(k + 1) % n]];
        const auto& prev = points[face[(k + n - 1) % n]];
        Point g = {0.0, 0.0, 0.0};
        for (const auto j : face)
          for (auto iDim = 0u; iDim < 3; iDim++) g[iDim] += points[j][iDim] / n;
        const Point m1 = {(p[0] + next[0]) / 2, (p[1] + next[1]) / 2, 0.0};
        const Point m2 = {(p[0] + prev[0]) / 2, (p[1] + prev[1]) / 2, 0.0};
        const std::array<Point, 4> q = {p, m1, g, m2};
        su2double s = 0.0;
        for (auto l = 0u; l < 4; l++) s += q[l][0] * q[(l + 1) % 4][1] - q[(l + 1) % 4][0] * q[l][1];
        area += 0.5 * std::abs(s);
      }
    }
    return area;
  }
};

/*--- n x n cells on the unit square, optionally with the interior points moved (skewed cells).
 *    Cells with split(i, j) true become two triangles, the others stay quadrilaterals. ---*/
template <class Split>
Patch MakePatch(unsigned long n, bool skew, Split split) {
  Patch patch;
  auto id = [n](unsigned long i, unsigned long j) { return i * (n + 1) + j; };
  for (auto i = 0ul; i <= n; i++) {
    for (auto j = 0ul; j <= n; j++) {
      su2double x = su2double(i) / n, y = su2double(j) / n;
      if (skew && i > 0 && i < n && j > 0 && j < n) {
        x += 0.15 / n * std::sin(3.0 * i + 2.0 * j);
        y += 0.15 / n * std::cos(2.0 * i + 5.0 * j);
      }
      patch.points.push_back({x, y, 0.0});
    }
  }
  for (auto i = 0ul; i < n; i++) {
    for (auto j = 0ul; j < n; j++) {
      const Face quad = {id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)};
      if (split(i, j)) {
        patch.faces.push_back({quad[0], quad[1], quad[2]});
        patch.faces.push_back({quad[0], quad[2], quad[3]});
      } else {
        patch.faces.push_back(quad);
      }
    }
  }
  patch.Reconstruct();
  return patch;
}

void CheckDualAreas(const Patch& patch) {
  su2double total = 0.0;
  for (auto i = 0ul; i < patch.points.size(); i++) {
    const su2double area = patch.SlidingMeshDualArea(i);
    CHECK(area == Approx(patch.MedianDualArea(i)).epsilon(1e-12));
    total += area;
  }
  CHECK(total == Approx(1.0).epsilon(1e-12));
}

}  // namespace

TEST_CASE("Sliding mesh dual surface elements", "[Interpolation]") {
  SECTION("Triangles") {
    CheckDualAreas(MakePatch(4, false, [](unsigned long, unsigned long) { return true; }));
  }
  SECTION("Quadrilaterals") {
    CheckDualAreas(MakePatch(4, false, [](unsigned long, unsigned long) { return false; }));
  }
  SECTION("Skewed quadrilaterals") {
    CheckDualAreas(MakePatch(4, true, [](unsigned long, unsigned long) { return false; }));
  }
  SECTION("Mixed triangles and quadrilaterals") {
    CheckDualAreas(MakePatch(4, true, [](unsigned long i, unsigned long j) { return (i + j) % 2 == 0; }));
  }
}
