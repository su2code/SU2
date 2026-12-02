/*!
 * \file sliding_mesh_geometry.hpp
 * \brief Geometric kernels of the sliding-mesh (supermesh) interpolation.
 * \author H. Kline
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

#include <cmath>
#include <cstdlib>
#include <utility>
#include "../basic_types/datatype_structure.hpp"
#include "../containers/C2DContainer.hpp"
#include "../toolboxes/geometry_toolbox.hpp"

/*!
 * \brief Geometric kernels used by CSlidingMesh to build the supermesh, as free functions so that
 *        they can be unit tested. Coordinates are plain arrays.
 * \ingroup Interfaces
 */
namespace SlidingMeshGeometry {

/*!
 * \brief For 2D grids (also usable in 3D): length of the intersection of two segments projected along a
 *        direction.
 * \param[in] nDim - Number of dimensions.
 * \param[in] A1, A2 - End points of segment A (target).
 * \param[in] B1, B2 - End points of segment B (donor).
 * \param[in] Direction - Unit direction along which the segments are projected.
 */
inline su2double ComputeLineIntersectionLength(unsigned short nDim, const su2double* A1, const su2double* A2,
                                               const su2double* B1, const su2double* B2, const su2double* Direction) {
  /*--- Given 2 segments, each defined by 2 points, it projects them along a given direction
   *    and it computes the length of the segment resulting from their intersection ---*/
  /*--- The algorithm works for both 2D and 3D problems ---*/

  unsigned short iDim;

  su2double dotA2, dotB1, dotB2;

  dotA2 = 0;
  for (iDim = 0; iDim < nDim; iDim++) dotA2 += (A2[iDim] - A1[iDim]) * Direction[iDim];

  if (dotA2 >= 0) {
    dotB1 = 0;
    dotB2 = 0;
    for (iDim = 0; iDim < nDim; iDim++) {
      dotB1 += (B1[iDim] - A1[iDim]) * Direction[iDim];
      dotB2 += (B2[iDim] - A1[iDim]) * Direction[iDim];
    }
  } else {
    dotA2 *= -1;

    dotB1 = 0;
    dotB2 = 0;
    for (iDim = 0; iDim < nDim; iDim++) {
      dotB1 -= (B1[iDim] - A1[iDim]) * Direction[iDim];
      dotB2 -= (B2[iDim] - A1[iDim]) * Direction[iDim];
    }
  }

  if (dotB1 >= 0 && dotB1 <= dotA2) {
    if (dotB2 < 0) return fabs(dotB1);
    if (dotB2 > dotA2) return fabs(dotA2 - dotB1);

    return fabs(dotB1 - dotB2);
  }

  if (dotB2 >= 0 && dotB2 <= dotA2) {
    if (dotB1 < 0) return fabs(dotB2);
    if (dotB1 > dotA2) return fabs(dotA2 - dotB2);
  }

  if ((dotB1 <= 0 && dotA2 <= dotB2) || (dotB2 <= 0 && dotA2 <= dotB1)) return fabs(dotA2);

  return 0.0;
}

/*!
 * \brief Twice the signed area of the 2D triangle (o, a, b), positive if counter-clockwise.
 */
inline su2double SignedArea2(const su2double* o, const su2double* a, const su2double* b) {
  return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

/*!
 * \brief Area of the intersection of two triangles lying in the same plane (2D coordinates).
 * \note Sutherland-Hodgman clipping of P by the three half-planes of Q. The clipped polygon is convex and its
 *       vertices come out already ordered, so no sorting is needed (sorting by angle around a polygon vertex
 *       breaks when the angles wrap across +-pi). Points on the boundary of Q count as inside.
 * \param[in] P1, P2, P3 - Vertices of triangle P (any orientation).
 * \param[in] Q1, Q2, Q3 - Vertices of triangle Q (any orientation).
 * \return Area of P intersected with Q (0 if they do not overlap or if either triangle is degenerate).
 */
inline su2double TriangleIntersectionArea2D(const su2double* P1, const su2double* P2, const su2double* P3,
                                            const su2double* Q1, const su2double* Q2, const su2double* Q3) {
  /*--- Bounding-box rejection (most donor/target pairs visited by the ring search do not overlap). ---*/
  for (int iDim = 0; iDim < 2; ++iDim) {
    su2double pMin = P1[iDim], pMax = P1[iDim], qMin = Q1[iDim], qMax = Q1[iDim];
    for (const su2double* p : {P2, P3}) {
      if (p[iDim] < pMin) pMin = p[iDim];
      if (p[iDim] > pMax) pMax = p[iDim];
    }
    for (const su2double* q : {Q2, Q3}) {
      if (q[iDim] < qMin) qMin = q[iDim];
      if (q[iDim] > qMax) qMax = q[iDim];
    }
    if (pMax <= qMin || qMax <= pMin) return 0.0;
  }

  /*--- Clip against a counter-clockwise Q; degenerate triangles have no area. ---*/
  const su2double* Q[3] = {Q1, Q2, Q3};
  const su2double areaQ = SignedArea2(Q1, Q2, Q3);
  if (areaQ == 0.0 || SignedArea2(P1, P2, P3) == 0.0) return 0.0;
  if (areaQ < 0.0) std::swap(Q[1], Q[2]);

  /*--- Each clip adds at most one vertex to a convex polygon (3 -> 6); with round-off the bound is
   * 2x per clip, hence the room for 24 vertices. ---*/
  constexpr int maxVertex = 24;
  su2double poly[2][maxVertex][2];
  for (int iDim = 0; iDim < 2; ++iDim) {
    poly[0][0][iDim] = P1[iDim];
    poly[0][1][iDim] = P2[iDim];
    poly[0][2][iDim] = P3[iDim];
  }
  int nVertex = 3, cur = 0;

  for (int iEdge = 0; iEdge < 3; ++iEdge) {
    const su2double* a = Q[iEdge];
    const su2double* b = Q[(iEdge + 1) % 3];
    const auto& in = poly[cur];
    auto& out = poly[1 - cur];
    int nOut = 0;

    auto addIntersection = [&](const su2double* p, const su2double* c, su2double sp, su2double sc) {
      const su2double t = sp / (sp - sc);
      out[nOut][0] = p[0] + t * (c[0] - p[0]);
      out[nOut][1] = p[1] + t * (c[1] - p[1]);
      ++nOut;
    };

    for (int i = 0; i < nVertex; ++i) {
      const su2double* c = in[i];
      const su2double* p = in[(i + nVertex - 1) % nVertex];
      const su2double sc = SignedArea2(a, b, c);
      const su2double sp = SignedArea2(a, b, p);
      if (sc >= 0.0) {
        if (sp < 0.0) addIntersection(p, c, sp, sc);
        out[nOut][0] = c[0];
        out[nOut][1] = c[1];
        ++nOut;
      } else if (sp >= 0.0) {
        addIntersection(p, c, sp, sc);
      }
    }
    nVertex = nOut;
    cur = 1 - cur;
    if (nVertex < 3) return 0.0;
  }

  /*--- Shoelace formula on the (ordered) clipped polygon. ---*/
  su2double area = 0.0;
  for (int i = 0; i < nVertex; ++i) {
    const auto* p = poly[cur][i];
    const auto* q = poly[cur][(i + 1) % nVertex];
    area += p[0] * q[1] - q[0] * p[1];
  }
  return 0.5 * fabs(area);
}

/*!
 * \brief For 3D grids: area of the intersection of two triangles projected on the plane normal to "Direction".
 * \param[in] A1, A2, A3 - Vertices of triangle A (target), A1 is the origin of the projection frame.
 * \param[in] B1, B2, B3 - Vertices of triangle B (donor).
 * \param[in] Direction - Normal of the projection plane (need not be unit).
 */
inline su2double Compute_Triangle_Intersection(const su2double* A1, const su2double* A2, const su2double* A3,
                                               const su2double* B1, const su2double* B2, const su2double* B3,
                                               const su2double* Direction) {
  using namespace GeometryToolbox;
  constexpr int nDim = 3;

  /*--- Orthonormal frame: K along Direction, I along A1A2 projected on the plane, J = K x I. ---*/
  su2double I[nDim], J[nDim], K[nDim], A12[nDim];
  const su2double normK = Norm(nDim, Direction);
  if (normK == 0.0) return 0.0;
  for (int iDim = 0; iDim < nDim; ++iDim) K[iDim] = Direction[iDim] / normK;

  Distance(nDim, A2, A1, A12);
  const su2double alongK = DotProduct(nDim, A12, K);
  for (int iDim = 0; iDim < nDim; ++iDim) I[iDim] = A12[iDim] - alongK * K[iDim];
  const su2double normI = Norm(nDim, I);
  if (normI == 0.0) return 0.0;
  for (int iDim = 0; iDim < nDim; ++iDim) I[iDim] /= normI;
  CrossProduct(K, I, J);

  /*--- 2D coordinates of all points in the (I, J) frame centred at A1. ---*/
  const su2double* points[6] = {A1, A2, A3, B1, B2, B3};
  su2double xy[6][2];
  for (int k = 0; k < 6; ++k) {
    su2double r[nDim];
    Distance(nDim, points[k], A1, r);
    xy[k][0] = DotProduct(nDim, r, I);
    xy[k][1] = DotProduct(nDim, r, J);
  }
  return TriangleIntersectionArea2D(xy[0], xy[1], xy[2], xy[3], xy[4], xy[5]);
}

/*!
 * \brief Build, for every vertex of a surface, the list of faces it belongs to (CSR format).
 * \param[in] nVertex - Number of vertices.
 * \param[in] nFaceNodes - Number of nodes (3 or 4) of each face.
 * \param[in] faceNodes - Nodes of each face, 4 slots per face (vertex indices).
 * \param[out] start - Size nVertex+1, faces of vertex i are faces[start[i]] ... faces[start[i+1]-1].
 * \param[out] faces - Face indices.
 */
inline void BuildVertexFaces(unsigned long nVertex, const su2vector<unsigned long>& nFaceNodes,
                             const su2vector<unsigned long>& faceNodes, su2vector<unsigned long>& start,
                             su2vector<unsigned long>& faces) {
  start.resize(nVertex + 1);
  for (unsigned long i = 0; i <= nVertex; i++) start[i] = 0;
  for (unsigned long iFace = 0; iFace < nFaceNodes.size(); iFace++)
    for (unsigned long k = 0; k < nFaceNodes[iFace]; k++) start[faceNodes[4 * iFace + k] + 1]++;
  for (unsigned long i = 0; i < nVertex; i++) start[i + 1] += start[i];
  faces.resize(start[nVertex]);
  su2vector<unsigned long> fill(nVertex);
  for (unsigned long i = 0; i < nVertex; i++) fill[i] = start[i];
  for (unsigned long iFace = 0; iFace < nFaceNodes.size(); iFace++)
    for (unsigned long k = 0; k < nFaceNodes[iFace]; k++) faces[fill[faceNodes[4 * iFace + k]]++] = iFace;
}

/*!
 * \brief For 3D grids, build the median-dual surface element around a vertex (triangles, quadrilaterals or both).
 * \note The surface neighbours of the central node form a ring (open at the boundary of the marker). Two of them are
 *       consecutive in the ring when they share a face with the central node. For each pair of consecutive
 *       neighbours the element gets the mid-point of the edge to the first one and the centroid of the shared face
 *       (3 nodes for a triangle, 4 for a quadrilateral, whose fourth node is not a neighbour of the central node).
 *       On triangle-only surfaces this is the element built previously from edge connectivity alone, with the same
 *       start node, orientation and arithmetic.
 * \param[in] map - Neighbours (vertex indices) of all vertices, see startIndex and nNeighbor.
 * \param[in] startIndex - For each vertex, the start of its neighbours in map.
 * \param[in] nNeighbor - For each vertex, the number of its neighbours (on the surface).
 * \param[in] coord - Coordinates of all vertices.
 * \param[in] vertexFaceStart, vertexFaces - Faces of each vertex (see BuildVertexFaces).
 * \param[in] nFaceNodes, faceNodes - Faces of the surface (vertex indices, 4 slots per face).
 * \param[in] centralNode - Vertex around which the element is built.
 * \param[out] element - Element points: element[0] is the central node, then the polygon (closed by repeating
 *              element[1] when the ring is closed). Needs room for 2 * nNeighbor[centralNode] + 2 points.
 * \return Number of points written to element.
 */
inline int BuildDualSurfaceElement(const su2vector<unsigned long>& map, const su2vector<unsigned long>& startIndex,
                                   const su2vector<unsigned long>& nNeighbor, const su2activematrix& coord,
                                   const su2vector<unsigned long>& vertexFaceStart,
                                   const su2vector<unsigned long>& vertexFaces,
                                   const su2vector<unsigned long>& nFaceNodes,
                                   const su2vector<unsigned long>& faceNodes, unsigned long centralNode,
                                   su2double** element) {
  constexpr unsigned short nDim = 3;

  for (unsigned short iDim = 0; iDim < nDim; iDim++) element[0][iDim] = coord(centralNode, iDim);

  const unsigned long nOuterNodes = nNeighbor[centralNode];
  const unsigned long* OuterNodes = &map[startIndex[centralNode]];

  auto localIndex = [&](unsigned long iPoint) {
    for (unsigned long k = 0; k < nOuterNodes; k++)
      if (OuterNodes[k] == iPoint) return static_cast<int>(k);
    return -1;
  };

  /*--- For each neighbour, its (at most 2) consecutive neighbours in the ring and the faces shared with them. ---*/
  su2matrix<int> OuterNodesNeighbour(nOuterNodes, 2);
  su2matrix<long> SharedFace(nOuterNodes, 2);
  OuterNodesNeighbour = -1;
  SharedFace = -1;
  auto link = [&](int i, int j, long face) {
    for (unsigned short k = 0; k < 2; k++) {
      if (OuterNodesNeighbour(i, k) == j) return;
      if (OuterNodesNeighbour(i, k) == -1) {
        OuterNodesNeighbour(i, k) = j;
        SharedFace(i, k) = face;
        return;
      }
    }
  };
  for (unsigned long iFace = vertexFaceStart[centralNode]; iFace < vertexFaceStart[centralNode + 1]; iFace++) {
    const auto face = vertexFaces[iFace];
    const auto nNodes = nFaceNodes[face];
    const unsigned long* nodes = &faceNodes[4 * face];
    unsigned long pos = 0;
    while (pos < nNodes && nodes[pos] != centralNode) pos++;
    if (pos == nNodes) continue;
    const int a = localIndex(nodes[(pos + 1) % nNodes]);
    const int b = localIndex(nodes[(pos + nNodes - 1) % nNodes]);
    if (a < 0 || b < 0) continue;
    link(a, b, static_cast<long>(face));
    link(b, a, static_cast<long>(face));
  }

  /*--- Order the two links of each neighbour by the position of the linked node in that neighbour's own list (the
   * order in which a search over the edges finds them); links to nodes that are not edge-connected (quadrilaterals)
   * go last, by their position around the central node. ---*/
  int StartNode = 0;
  for (unsigned long iNode = 0; iNode < nOuterNodes; iNode++) {
    const unsigned long iPoint = OuterNodes[iNode];
    auto order = [&](int j) {
      const unsigned long* ptr = &map[startIndex[iPoint]];
      for (unsigned long k = 0; k < nNeighbor[iPoint]; k++)
        if (ptr[k] == OuterNodes[j]) return static_cast<long>(k);
      return static_cast<long>(nNeighbor[iPoint] + j);
    };
    if (OuterNodesNeighbour(iNode, 1) != -1 &&
        order(OuterNodesNeighbour(iNode, 1)) < order(OuterNodesNeighbour(iNode, 0))) {
      std::swap(OuterNodesNeighbour(iNode, 0), OuterNodesNeighbour(iNode, 1));
      std::swap(SharedFace(iNode, 0), SharedFace(iNode, 1));
    }
    const int count = (OuterNodesNeighbour(iNode, 0) != -1) + (OuterNodesNeighbour(iNode, 1) != -1);
    if (count == 1) StartNode = static_cast<int>(iNode);
  }

  /*--- Build the element, starting from one neighbour and walking along the ring. ---*/
  int CurrentNode = StartNode;
  int NextNode = OuterNodesNeighbour(CurrentNode, 0);
  long Face = SharedFace(CurrentNode, 0);
  unsigned long iElementNode = 1;

  while (NextNode != -1) {  // An open chain ends at the other end.
    const unsigned long cur = OuterNodes[CurrentNode], next = OuterNodes[NextNode];

    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(cur, iDim)) / 2.;
    iElementNode++;

    if (nFaceNodes[Face] == 3) {
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        element[iElementNode][iDim] = (element[0][iDim] + coord(cur, iDim) + coord(next, iDim)) / 3.;
    } else {
      const unsigned long* nodes = &faceNodes[4 * Face];
      unsigned long opposite = nodes[0];
      for (unsigned short k = 0; k < 4; k++)
        if (nodes[k] != centralNode && nodes[k] != cur && nodes[k] != next) opposite = nodes[k];
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        element[iElementNode][iDim] =
            (element[0][iDim] + coord(cur, iDim) + coord(opposite, iDim) + coord(next, iDim)) / 4.;
    }
    iElementNode++;

    /*--- "Place the next domino piece in the correct orientation." ---*/
    if (OuterNodesNeighbour(NextNode, 0) == CurrentNode) {
      CurrentNode = NextNode;
      NextNode = OuterNodesNeighbour(CurrentNode, 1);
      Face = SharedFace(CurrentNode, 1);
    } else {
      CurrentNode = NextNode;
      NextNode = OuterNodesNeighbour(CurrentNode, 0);
      Face = SharedFace(CurrentNode, 0);
    }

    if (CurrentNode == StartNode) break;  // A closed chain ends where it started.
  }

  if (CurrentNode == StartNode) {  // Closed element: repeat element[1] at the end.
    for (unsigned short iDim = 0; iDim < nDim; iDim++) element[iElementNode][iDim] = element[1][iDim];
    iElementNode++;
  } else {
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(OuterNodes[CurrentNode], iDim)) / 2.;
    iElementNode++;
  }

  return static_cast<int>(iElementNode);
}

/*!
 * \brief Periodic transformation T(x) = R (x - center) + center + translation (the convention of MARKER_PERIODIC:
 *        it maps the points of a periodic marker onto its donor marker), and its integer powers.
 */
struct PeriodicTransform {
  su2double R[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
  su2double center[3] = {0.0, 0.0, 0.0};
  su2double translation[3] = {0.0, 0.0, 0.0};
  bool rotates = false; /*!< \brief Whether R is a rotation (a nonzero angle), otherwise the identity. */

  /*! \brief Transformation from the angles (radians, about x, y, then z), center and translation of a marker. */
  static PeriodicTransform FromMarker(const su2double* angles, const su2double* rotCenter, const su2double* trans) {
    PeriodicTransform T;
    GeometryToolbox::RotationMatrix(angles[0], angles[1], angles[2], T.R);
    T.rotates = GeometryToolbox::HasRotation(angles);
    for (int iDim = 0; iDim < 3; iDim++) {
      T.center[iDim] = rotCenter[iDim];
      T.translation[iDim] = trans[iDim];
    }
    return T;
  }

  /*! \brief Whether the transformation rotates (otherwise it is a pure translation). */
  bool Rotates() const { return rotates; }

  /*! \brief Apply to a point (nDim components; in 2D the third component is taken as 0). */
  void Apply(unsigned short nDim, const su2double* x, su2double* y) const {
    su2double d[3] = {0.0, 0.0, 0.0}, r[3];
    for (unsigned short iDim = 0; iDim < nDim; iDim++) d[iDim] = x[iDim] - center[iDim];
    for (int i = 0; i < 3; i++) r[i] = R[i][0] * d[0] + R[i][1] * d[1] + R[i][2] * d[2];
    for (unsigned short iDim = 0; iDim < nDim; iDim++) y[iDim] = r[iDim] + center[iDim] + translation[iDim];
  }

  /*! \brief The inverse transformation: x = R^T (y - center - translation) + center. */
  PeriodicTransform Inverse() const {
    PeriodicTransform T;
    T.rotates = rotates;
    for (int i = 0; i < 3; i++) {
      T.center[i] = center[i];
      for (int j = 0; j < 3; j++) T.R[i][j] = R[j][i];
    }
    for (int i = 0; i < 3; i++) {
      T.translation[i] = 0.0;
      for (int j = 0; j < 3; j++) T.translation[i] -= T.R[i][j] * translation[j];
    }
    return T;
  }

  /*! \brief Composition (this after other): x -> this(other(x)). */
  PeriodicTransform After(const PeriodicTransform& other) const {
    /*--- this(other(x)) = R (Ro (x - c) + c + to - c) + c + t, with a common center c. ---*/
    PeriodicTransform T;
    T.rotates = rotates || other.rotates;
    for (int i = 0; i < 3; i++) {
      T.center[i] = center[i];
      for (int j = 0; j < 3; j++) {
        T.R[i][j] = 0.0;
        for (int k = 0; k < 3; k++) T.R[i][j] += R[i][k] * other.R[k][j];
      }
    }
    su2double shift[3];
    for (int i = 0; i < 3; i++) shift[i] = other.center[i] + other.translation[i] - center[i];
    for (int i = 0; i < 3; i++) {
      T.translation[i] = translation[i];
      for (int j = 0; j < 3; j++) T.translation[i] += R[i][j] * shift[j];
      /*--- Express "other" about this center: Ro (x - co) = Ro (x - c) + Ro (c - co). ---*/
      for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++) T.translation[i] += R[i][j] * other.R[j][k] * (center[k] - other.center[k]);
    }
    return T;
  }

  /*! \brief k-th power (k < 0: power of the inverse; k = 0: identity about the same center, not rotating). */
  PeriodicTransform Power(long k) const {
    PeriodicTransform result;
    for (int i = 0; i < 3; i++) result.center[i] = center[i];
    const PeriodicTransform step = k < 0 ? Inverse() : *this;
    for (long n = 0; n < std::labs(k); n++) result = step.After(result);
    return result;
  }
};

/*!
 * \brief Number of periods (nearest integer) by which a point a must be transformed to come closest to a point b:
 *        the k minimizing |T^k(a) - b|, searched around an estimate (axial angle for rotations, projection on the
 *        translation for translations).
 * \param[in] nDim - Number of dimensions.
 * \param[in] T - Periodic transformation.
 * \param[in] a, b - The two points (e.g. the centroids of the donor and target interfaces).
 */
inline long PeriodOffset(unsigned short nDim, const PeriodicTransform& T, const su2double* a, const su2double* b) {
  long estimate = 0;
  if (T.Rotates()) {
    /*--- Axis and angle of R; signed angle from a to b about the axis, in units of the rotation angle. ---*/
    su2double cosAngle = 0.5 * (T.R[0][0] + T.R[1][1] + T.R[2][2] - 1.0);
    if (cosAngle > 1.0) cosAngle = 1.0;
    if (cosAngle < -1.0) cosAngle = -1.0;
    const su2double angle = acos(cosAngle);
    su2double axis[3] = {T.R[2][1] - T.R[1][2], T.R[0][2] - T.R[2][0], T.R[1][0] - T.R[0][1]};
    const su2double axisNorm = GeometryToolbox::Norm(3, axis);
    if (angle > 0.0 && axisNorm > 0.0) {
      for (auto& v : axis) v /= axisNorm;
      su2double u[3] = {0.0, 0.0, 0.0}, v[3] = {0.0, 0.0, 0.0};
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        u[iDim] = a[iDim] - T.center[iDim];
        v[iDim] = b[iDim] - T.center[iDim];
      }
      /*--- Components normal to the axis. ---*/
      const su2double ua = GeometryToolbox::DotProduct(3, u, axis), va = GeometryToolbox::DotProduct(3, v, axis);
      for (int i = 0; i < 3; i++) {
        u[i] -= ua * axis[i];
        v[i] -= va * axis[i];
      }
      su2double uxv[3];
      GeometryToolbox::CrossProduct(u, v, uxv);
      const su2double theta = atan2(GeometryToolbox::DotProduct(3, uxv, axis), GeometryToolbox::DotProduct(3, u, v));
      estimate = lround(SU2_TYPE::GetValue(theta / angle));
    }
  } else {
    const su2double tt = GeometryToolbox::SquaredNorm(3, T.translation);
    if (tt > 0.0) {
      su2double st = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) st += (b[iDim] - a[iDim]) * T.translation[iDim];
      estimate = lround(SU2_TYPE::GetValue(st / tt));
    }
  }
  /*--- Refine: the closest of estimate - 1, estimate, estimate + 1. ---*/
  long best = estimate;
  su2double bestDist = -1.0;
  for (long k = estimate - 1; k <= estimate + 1; k++) {
    su2double y[3];
    T.Power(k).Apply(nDim, a, y);
    const su2double dist = GeometryToolbox::Distance(nDim, y, b);
    if (bestDist < 0.0 || dist < bestDist) {
      bestDist = dist;
      best = k;
    }
  }
  return best;
}

}  // namespace SlidingMeshGeometry
