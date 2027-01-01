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
#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <set>
#include <utility>
#include <vector>
#include "../../../Common/include/interface_interpolation/CSlidingMesh.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../UnitQuadTestCase.hpp"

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
 *    neighbours (sorted), followed by the previous, opposite and next corner of each of its faces (the vertex itself
 *    as the opposite corner of a triangle). ---*/
struct Patch {
  std::vector<Point> points;
  std::vector<Face> faces;

  su2vector<unsigned long> map, start, nNeighbor, nEdge;
  su2activematrix coord;

  void Reconstruct() {
    const auto nPoint = points.size();
    std::vector<std::set<unsigned long>> edges(nPoint);
    std::vector<std::vector<std::array<unsigned long, 3>>> corners(nPoint);
    for (const auto& face : faces) {
      const auto n = face.size();
      for (auto k = 0ul; k < n; k++) {
        edges[face[k]].insert(face[(k + 1) % n]);
        edges[face[k]].insert(face[(k + n - 1) % n]);
        if (n == 4) corners[face[k]].push_back({face[(k + 3) % 4], face[(k + 2) % 4], face[(k + 1) % 4]});
        if (n == 3) corners[face[k]].push_back({face[(k + 2) % 3], face[k], face[(k + 1) % 3]});
      }
    }
    nNeighbor.resize(nPoint);
    nEdge.resize(nPoint);
    start.resize(nPoint);
    coord.resize(nPoint, 3);
    std::vector<unsigned long> linked;
    for (auto i = 0ul; i < nPoint; i++) {
      start[i] = linked.size();
      for (const auto j : edges[i]) linked.push_back(j);
      for (const auto& c : corners[i])
        for (const auto j : c) linked.push_back(j);
      nEdge[i] = edges[i].size();
      nNeighbor[i] = edges[i].size() + 3 * corners[i].size();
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

su2double PatchArea(const Patch& patch) {
  su2double area = 0.0;
  for (const auto& face : patch.faces) {
    su2double s = 0.0;
    for (auto k = 0ul; k < face.size(); k++) {
      const auto& a = patch.points[face[k]];
      const auto& b = patch.points[face[(k + 1) % face.size()]];
      s += a[0] * b[1] - b[0] * a[1];
    }
    area += 0.5 * std::abs(s);
  }
  return area;
}

void CheckDualAreas(const Patch& patch) {
  su2double total = 0.0;
  for (auto i = 0ul; i < patch.points.size(); i++) {
    const su2double area = patch.SlidingMeshDualArea(i);
    CHECK(SU2_TYPE::GetValue(area) == Approx(SU2_TYPE::GetValue(patch.MedianDualArea(i))).epsilon(1e-12));
    total += area;
  }
  CHECK(SU2_TYPE::GetValue(total) == Approx(SU2_TYPE::GetValue(PatchArea(patch))).epsilon(1e-12));
}

/*--- m quadrilaterals around a central vertex (vertex of valence m). ---*/
Patch MakeStar(unsigned long m) {
  Patch patch;
  patch.points.push_back({0.0, 0.0, 0.0});
  for (auto j = 0ul; j < 2 * m; j++) {
    const su2double r = (j % 2 == 0) ? 1.0 : 0.9 / std::cos(M_PI / m);
    const su2double a = M_PI * j / m;
    patch.points.push_back({r * std::cos(a), r * std::sin(a), 0.0});
  }
  for (auto q = 0ul; q < m; q++) patch.faces.push_back({0, 1 + 2 * q, 2 + 2 * q, 1 + (2 * q + 2) % (2 * m)});
  patch.Reconstruct();
  return patch;
}

/*--- Gives access to the boundary reconstruction of CInterpolator, which CSlidingMesh uses. ---*/
class CBoundaryReconstruction final : public CInterpolator {
 public:
  CBoundaryReconstruction(CGeometry**** geometry, const CConfig* const* config)
      : CInterpolator(geometry, config, 0, 0) {}
  void SetTransferCoeff(CGeometry****, const CConfig* const*) override {}

  /*--- Vector area of the dual surface element that the sliding mesh builds around each vertex of the marker
   *    (fan around the vertex), in the order of the vertices of the marker. ---*/
  std::vector<Point> DualElementAreas(int iMarker) {
    ReconstructBoundary(0, iMarker);
    std::vector<Point> areas(nGlobalVertex);
    for (auto iVertex = 0ul; iVertex < nGlobalVertex; iVertex++) {
      const auto nMax = 2 * (Buffer_Receive_nLinkedEdges[iVertex] + 1);
      std::vector<std::array<su2double, 3>> storage(nMax);
      std::vector<su2double*> element(nMax);
      for (auto k = 0ul; k < nMax; k++) element[k] = storage[k].data();
      const int nNode = CSlidingMeshTestAccess::Build_3D_surface_element(
          Buffer_Receive_LinkedNodes, Buffer_Receive_StartLinkedNodes, Buffer_Receive_nLinkedNodes,
          Buffer_Receive_nLinkedEdges, Buffer_Receive_Coord, iVertex, element.data());
      Point area = {0.0, 0.0, 0.0};
      for (int k = 1; k < nNode - 1; k++) {
        su2double u[3], v[3];
        for (auto iDim = 0u; iDim < 3; iDim++) {
          u[iDim] = element[k][iDim] - element[0][iDim];
          v[iDim] = element[k + 1][iDim] - element[0][iDim];
        }
        area[0] += 0.5 * (u[1] * v[2] - u[2] * v[1]);
        area[1] += 0.5 * (u[2] * v[0] - u[0] * v[2]);
        area[2] += 0.5 * (u[0] * v[1] - u[1] * v[0]);
      }
      areas[iVertex] = area;
    }
    return areas;
  }
};

/*--- Box mesh mapped onto a sector of a cylindrical shell (radius 1 to 2, 60 degrees), optionally warped so that its
 *    quadrilateral faces are not planar. The dual surface element of each marker vertex must have the vector area of
 *    the vertex normal computed by the geometry (sum of the same sub-faces). ---*/
void CheckCurvedMarkers(bool warp) {
  UnitQuadTestCase test;
  test.SetOption("MESH_BOX_SIZE=6,6,6");
  test.InitConfig();
  test.InitGeometry();
  auto* geometry = test.geometry.get();

  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
    const su2double* xi = geometry->nodes->GetCoord(iPoint);
    const su2double r = 1.0 + xi[0], theta = xi[1] * M_PI / 3.0;
    su2double coord[3] = {r * cos(theta), r * sin(theta), xi[2]};
    if (warp) {
      coord[0] += 0.05 * sin(3.0 * xi[1] + 2.0 * xi[2] + xi[0]);
      coord[1] += 0.05 * cos(2.0 * xi[0] + 5.0 * xi[2] + xi[1]);
      coord[2] += 0.05 * sin(xi[0] + xi[1] + 4.0 * xi[2]);
    }
    geometry->nodes->SetCoord(iPoint, coord);
  }
  geometry->SetBoundControlVolume(test.config.get(), UPDATE);

  CGeometry* mesh[] = {geometry};
  CGeometry** instance[] = {mesh};
  CGeometry*** zone[] = {instance};
  const CConfig* config[] = {test.config.get()};
  CBoundaryReconstruction reconstruction(zone, config);

  for (auto iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
    const auto areas = reconstruction.DualElementAreas(iMarker);
    REQUIRE(areas.size() == geometry->GetnVertex(iMarker));
    for (auto iVertex = 0ul; iVertex < areas.size(); iVertex++) {
      const su2double* normal = geometry->vertex[iMarker][iVertex]->GetNormal();
      const auto& a = areas[iVertex];
      const su2double cross[3] = {a[1] * normal[2] - a[2] * normal[1], a[2] * normal[0] - a[0] * normal[2],
                                  a[0] * normal[1] - a[1] * normal[0]};
      const su2double normA = GeometryToolbox::Norm(3, a.data());
      const su2double normN = GeometryToolbox::Norm(3, normal);
      CHECK(std::abs(normA - normN) <= 1e-12 * normN);
      CHECK(GeometryToolbox::Norm(3, cross) <= 1e-12 * normA * normN);
    }
  }
}

/*--- Triangle (a, b, c) of a 4 x 4 patch (cell (1, 1)) replaced by three triangles around an inner point, or by
 *    three quadrilaterals around a small triangle. Next to the inner point, two neighbours of a vertex can be joined by
 *    an edge without sharing a triangle with it. ---*/
Patch MakeSplitPatch(bool triangles, bool intoQuadrilaterals) {
  const unsigned long n = 4;
  Patch patch =
      MakePatch(n, false, [triangles](unsigned long i, unsigned long j) { return triangles || (i + j) % 2 == 0; });
  const unsigned long a = n + 2, b = 2 * (n + 1) + 1, c = 2 * (n + 1) + 2;
  auto& faces = patch.faces;
  faces.erase(std::find(faces.begin(), faces.end(), Face{a, b, c}));
  Point g = {0.0, 0.0, 0.0};
  for (const auto k : {a, b, c})
    for (auto iDim = 0u; iDim < 3; iDim++) g[iDim] += patch.points[k][iDim] / 3;
  const unsigned long s = patch.points.size();
  if (!intoQuadrilaterals) {
    patch.points.push_back(g);
    faces.insert(faces.end(), {{a, b, s}, {b, c, s}, {c, a, s}});
  } else {
    for (const auto k : {a, b, c}) {
      Point p;
      for (auto iDim = 0u; iDim < 3; iDim++) p[iDim] = g[iDim] + 0.3 * (patch.points[k][iDim] - g[iDim]);
      patch.points.push_back(p);
    }
    faces.insert(faces.end(), {{a, b, s + 1, s}, {b, c, s + 2, s + 1}, {c, a, s, s + 2}, {s, s + 1, s + 2}});
  }
  patch.Reconstruct();
  return patch;
}

/*--- The same patch with its points numbered in another order (Fisher-Yates with a fixed seed): the order of the
 *    neighbours of each vertex changes with the numbering. ---*/
Patch Renumber(const Patch& patch, std::mt19937& rng) {
  const auto nPoint = patch.points.size();
  std::vector<unsigned long> perm(nPoint);
  for (auto i = 0ul; i < nPoint; i++) perm[i] = i;
  for (auto i = nPoint - 1; i > 0; i--) std::swap(perm[i], perm[rng() % (i + 1)]);
  Patch renumbered;
  renumbered.points.resize(nPoint);
  for (auto i = 0ul; i < nPoint; i++) renumbered.points[perm[i]] = patch.points[i];
  for (auto face : patch.faces) {
    for (auto& k : face) k = perm[k];
    renumbered.faces.push_back(face);
  }
  renumbered.Reconstruct();
  return renumbered;
}

void CheckSplitPatch(bool triangles, bool intoQuadrilaterals) {
  const Patch patch = MakeSplitPatch(triangles, intoQuadrilaterals);
  CheckDualAreas(patch);
  std::mt19937 rng(2026);
  for (int iNumbering = 0; iNumbering < 200; iNumbering++) CheckDualAreas(Renumber(patch, rng));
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
  SECTION("Quadrilaterals around vertices of valence 3 and 5") {
    CheckDualAreas(MakeStar(3));
    CheckDualAreas(MakeStar(5));
  }
  SECTION("Triangles attached to two sides of a quadrilateral") {
    /*--- Quadrilateral (0,1,2,3) and triangles (0,3,4), (3,2,4): vertex 4 is an edge neighbour of both 0 and 2,
     *    the opposite corners of the quadrilateral, so the quadrilateral must be linked through its own corners. ---*/
    Patch patch;
    patch.points = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, {-1.0, 2.0, 0.0}};
    patch.faces = {{0, 1, 2, 3}, {0, 3, 4}, {3, 2, 4}};
    patch.Reconstruct();
    CheckDualAreas(patch);
  }
  SECTION("Triangle split into three triangles, 200 numberings") { CheckSplitPatch(true, false); }
  SECTION("Mixed faces, triangle split into three triangles, 200 numberings") { CheckSplitPatch(false, false); }
  SECTION("Mixed faces, triangle split into three quadrilaterals, 200 numberings") { CheckSplitPatch(false, true); }
  SECTION("Curved quadrilaterals, against the vertex normals of the geometry") { CheckCurvedMarkers(false); }
  SECTION("Warped quadrilaterals, against the vertex normals of the geometry") { CheckCurvedMarkers(true); }
}
