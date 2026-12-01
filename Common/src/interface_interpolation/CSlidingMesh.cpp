/*!
 * \file CSlidingMesh.cpp
 * \brief Implementation of sliding mesh interpolation.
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

#include "../../include/interface_interpolation/CSlidingMesh.hpp"
#include "../../include/CConfig.hpp"
#include "../../include/geometry/CGeometry.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"
#include "../../include/interface_interpolation/sliding_mesh_geometry.hpp"
#include "../../include/adt/CADTPointsOnlyClass.hpp"

#include <array>
#include <memory>
#include <cmath>
#include <limits>

CSlidingMesh::CSlidingMesh(CGeometry**** geometry_container, const CConfig* const* config, unsigned int iZone,
                           unsigned int jZone)
    : CInterpolator(geometry_container, config, iZone, jZone) {
  SetTransferCoeff(geometry_container, config);
}

namespace {

/*--- Search tree of the vertices of one side, for the closest vertex to a point (the side is gathered on every rank:
 * local tree). ---*/
class ClosestVertexSearch {
 public:
  ClosestVertexSearch(unsigned short nDim, const su2activematrix& coord, unsigned long nVertex) : ids(nVertex) {
    for (unsigned long i = 0; i < nVertex; i++) ids[i] = i;
    if (nVertex > 0) tree = std::make_unique<CADTPointsOnlyClass>(nDim, nVertex, coord.data(), ids.data(), false);
  }
  unsigned long operator()(const su2double* coord) {
    su2double dist = 0.0;
    unsigned long closest = 0;
    int rankID = 0;
    if (tree) tree->DetermineNearestNode(coord, dist, closest, rankID);
    return closest;
  }

 private:
  vector<unsigned long> ids;
  std::unique_ptr<CADTPointsOnlyClass> tree;
};

}  // namespace

void CSlidingMesh::GatherInterfaceSide(unsigned long zone, int marker, InterfaceSide& side) {
  ReconstructBoundary(zone, marker);

  side.nVertex = nGlobalVertex;
  side.coord = Buffer_Receive_Coord;
  side.globalPoint = Buffer_Receive_GlobalPoint;
  side.nLinked = Buffer_Receive_nLinkedNodes;
  side.startLinked = Buffer_Receive_StartLinkedNodes;
  side.linked = Buffer_Receive_LinkedNodes;
  side.proc = Buffer_Receive_Proc;
  side.nFaceNodes = Buffer_Receive_nFaceNodes;
  side.faceNodes = Buffer_Receive_FaceNodes;
  SlidingMeshGeometry::BuildVertexFaces(side.nVertex, side.nFaceNodes, side.faceNodes, side.vertexFaceStart,
                                        side.vertexFaces);

  /*--- Vertex of each global point (first occurrence, as the linear search it replaces). ---*/
  side.indexOfGlobalPoint.clear();
  side.indexOfGlobalPoint.reserve(side.nVertex);
  for (unsigned long iVertex = 0; iVertex < side.nVertex; iVertex++)
    side.indexOfGlobalPoint.emplace(side.globalPoint[iVertex], iVertex);
}

bool CSlidingMesh::BuildPeriodicImages(const CConfig* donorConfig, const CConfig* targetConfig,
                                       const InterfaceSide& target, InterfaceSide& donor) {
  using SlidingMeshGeometry::PeriodicTransform;
  using SeamPairs = vector<std::pair<unsigned long, unsigned long>>;
  const unsigned short nDim = donor_geometry->GetnDim();
  const unsigned long n = donor.nVertex;
  if (n < 2 || target.nVertex == 0 || donorConfig->GetnMarker_Periodic() == 0) return false;

  /*--- Search tree of the vertices of one side (the whole side is on every rank: local tree), with a matching
   * tolerance of a small fraction of its shortest edge. ---*/
  struct SideSearch {
    std::unique_ptr<CADTPointsOnlyClass> tree;
    su2double tol = 0.0;
  };
  auto makeSearch = [nDim](const InterfaceSide& side) {
    SideSearch search;
    su2double minEdge = -1.0;
    for (unsigned long i = 0; i < side.nVertex; i++)
      for (unsigned long l = 0; l < side.nLinked[i]; l++) {
        const su2double d =
            GeometryToolbox::Distance(nDim, side.coord[i], side.coord[side.linked[side.startLinked[i] + l]]);
        if (d > 0.0 && (minEdge < 0.0 || d < minEdge)) minEdge = d;
      }
    if (minEdge <= 0.0) return search;
    vector<su2double> flatCoord(side.nVertex * nDim);
    vector<unsigned long> ids(side.nVertex);
    for (unsigned long i = 0; i < side.nVertex; i++) {
      ids[i] = i;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) flatCoord[i * nDim + iDim] = side.coord(i, iDim);
    }
    search.tree = std::make_unique<CADTPointsOnlyClass>(nDim, side.nVertex, flatCoord.data(), ids.data(), false);
    search.tol = 1e-6 * minEdge;
    return search;
  };

  /*--- Vertex pairs (a, b) of a side with T(x_a) = x_b: a and b lie on the two periodic edges of the interface. ---*/
  auto seamPairs = [nDim](const InterfaceSide& side, SideSearch& search, const PeriodicTransform& T, SeamPairs& pairs) {
    pairs.clear();
    if (!search.tree) return;
    for (unsigned long a = 0; a < side.nVertex; a++) {
      su2double y[3] = {0.0, 0.0, 0.0}, dist = 0.0;
      unsigned long b = 0;
      int rankID = 0;
      T.Apply(nDim, side.coord[a], y);
      search.tree->DetermineNearestNode(y, dist, b, rankID);
      if (dist < search.tol && b != a) pairs.emplace_back(a, b);
    }
  };

  /*--- Entries of the MARKER_PERIODIC list that are markers of a zone, on any rank (a rank may hold no element of a
   * marker, and the list of a zone also holds the periodic markers of the other zones). Collective. ---*/
  auto zoneEntries = [](const CConfig* config) {
    const auto nPer = config->GetnMarker_Periodic();
    vector<int> local(nPer, 0), global(nPer, 0);
    for (unsigned short iPer = 0; iPer < nPer; iPer++) {
      const auto tag = config->GetMarker_PerBound(iPer);
      for (unsigned short iMarker = 0; iMarker < config->GetnMarker_All(); iMarker++)
        if (config->GetMarker_All_TagBound(iMarker) == tag) local[iPer] = 1;
    }
    SU2_MPI::Allreduce(local.data(), global.data(), nPer, MPI_INT, MPI_MAX, SU2_MPI::GetComm());
    return global;
  };

  /*--- The periodic transformation of a zone (its own MARKER_PERIODIC entries) that pairs the most vertices of a
   * side. ---*/
  auto bestTransform = [&](const CConfig* config, const InterfaceSide& side, SideSearch& search, PeriodicTransform& T,
                           SeamPairs& best) {
    const auto own = zoneEntries(config);
    SeamPairs pairs;
    best.clear();
    for (unsigned short iPer = 0; iPer < config->GetnMarker_Periodic(); iPer++) {
      if (!own[iPer]) continue;
      const auto tag = config->GetMarker_PerBound(iPer);
      const auto Tc = PeriodicTransform::FromMarker(
          config->GetPeriodicRotAngles(tag), config->GetPeriodicRotCenter(tag), config->GetPeriodicTranslation(tag));
      seamPairs(side, search, Tc, pairs);
      if (pairs.size() > best.size()) {
        best = pairs;
        T = Tc;
      }
    }
  };

  PeriodicTransform T;
  SeamPairs seam;
  auto donorSearch = makeSearch(donor);
  bestTransform(donorConfig, donor, donorSearch, T, seam);

  /*--- Unequal pitch: the target interface is periodic too (its own periodic edges), but the donor's transformation
   * (or its inverse) does not map them onto each other: different periodic angle or translation on the two sides. ---*/
  if (!seam.empty() && targetConfig->GetnMarker_Periodic() > 0) {
    PeriodicTransform Tt;
    SeamPairs targetSeam;
    auto targetSearch = makeSearch(target);
    bestTransform(targetConfig, target, targetSearch, Tt, targetSeam);
    const auto Tinv = T.Inverse();
    bool samePitch = true;
    for (const auto& ab : targetSeam) {
      su2double y[3] = {0.0, 0.0, 0.0}, yInv[3] = {0.0, 0.0, 0.0};
      T.Apply(nDim, target.coord[ab.first], y);
      Tinv.Apply(nDim, target.coord[ab.first], yInv);
      if (GeometryToolbox::Distance(nDim, y, target.coord[ab.second]) > targetSearch.tol &&
          GeometryToolbox::Distance(nDim, yInv, target.coord[ab.second]) > targetSearch.tol) {
        samePitch = false;
        break;
      }
    }
    if (!samePitch) {
      SU2_MPI::Error("The two sides of the sliding interface between zone " + to_string(donorZone) + " and zone " +
                         to_string(targetZone) +
                         " are periodic with different pitches (unequal pitch): the periodic transformation of one "
                         "zone does not map the periodic edges of the other.\nThis is not supported: mesh a common "
                         "sector, with the same periodic angle or translation on both sides (multi-passage).\n"
                         "A phase-lag treatment for unequal pitch is to be implemented.",
                     CURRENT_FUNCTION);
    }
  }
  if (seam.empty()) return false;

  /*--- Period offset between the donor and the target interfaces (centroids). ---*/
  su2double cDonor[3] = {0.0, 0.0, 0.0}, cTarget[3] = {0.0, 0.0, 0.0};
  for (unsigned long i = 0; i < n; i++)
    for (unsigned short iDim = 0; iDim < nDim; iDim++) cDonor[iDim] += donor.coord(i, iDim) / n;
  for (unsigned long i = 0; i < target.nVertex; i++)
    for (unsigned short iDim = 0; iDim < nDim; iDim++) cTarget[iDim] += target.coord(i, iDim) / target.nVertex;
  const long k0 = SlidingMeshGeometry::PeriodOffset(nDim, T, cDonor, cTarget);

  /*--- Images k0 - 1, k0, k0 + 1 of the donor side. ---*/
  constexpr unsigned long nCopy = 3;
  const unsigned long nLink = donor.linked.size(), nFace = donor.nFaceNodes.size();
  InterfaceSide ext;
  ext.nVertex = nCopy * n;
  ext.coord.resize(ext.nVertex, nDim);
  ext.globalPoint.resize(ext.nVertex);
  ext.proc.resize(ext.nVertex);
  ext.nLinked.resize(ext.nVertex);
  ext.startLinked.resize(ext.nVertex);
  ext.linked.resize(nCopy * nLink);
  ext.nFaceNodes.resize(nCopy * nFace);
  ext.faceNodes.resize(nCopy * donor.faceNodes.size());
  ext.partner.assign(ext.nVertex, -1);
  ext.image.assign(ext.nVertex, 0);

  for (unsigned long c = 0; c < nCopy; c++) {
    const long k = k0 - 1 + static_cast<long>(c);
    const auto Tk = T.Power(k);
    unsigned short rotation = 0;
    if (Tk.Rotates()) {
      std::array<std::array<su2double, 3>, 3> R;
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) R[i][j] = Tk.R[i][j];
      periodicRotations.push_back(R);
      rotation = periodicRotations.size();
    }
    for (unsigned long j = 0; j < n; j++) {
      const auto idx = c * n + j;
      Tk.Apply(nDim, donor.coord[j], ext.coord[idx]);
      ext.globalPoint[idx] = donor.globalPoint[j];
      ext.proc[idx] = donor.proc[j];
      ext.nLinked[idx] = donor.nLinked[j];
      ext.startLinked[idx] = c * nLink + donor.startLinked[j];
      ext.image[idx] = rotation;
    }
    for (unsigned long l = 0; l < nLink; l++) ext.linked[c * nLink + l] = donor.linked[l] + c * n;
    for (unsigned long f = 0; f < nFace; f++) {
      ext.nFaceNodes[c * nFace + f] = donor.nFaceNodes[f];
      for (unsigned long iNode = 0; iNode < 4; iNode++) {
        const auto v = donor.faceNodes[4 * f + iNode];
        ext.faceNodes[4 * (c * nFace + f) + iNode] = v < n ? v + c * n : ext.nVertex;
      }
    }
  }

  /*--- Vertex b of image k sits where vertex a of image k + 1 is (T^k(x_b) = T^(k+1)(x_a)). ---*/
  for (unsigned long c = 0; c + 1 < nCopy; c++)
    for (const auto& ab : seam) {
      ext.partner[c * n + ab.second] = static_cast<long>((c + 1) * n + ab.first);
      ext.partner[(c + 1) * n + ab.first] = static_cast<long>(c * n + ab.second);
    }

  SlidingMeshGeometry::BuildVertexFaces(ext.nVertex, ext.nFaceNodes, ext.faceNodes, ext.vertexFaceStart,
                                        ext.vertexFaces);
  donor = std::move(ext);

  PeriodicImages = true;
  PeriodicRotation = T.Rotates();
  PeriodOffset = k0;
  nSeamPairs = seam.size();
  return true;
}

void CSlidingMesh::SetTransferCoeff(CGeometry**** geometry, const CConfig* const* config) {
  targetVertices.resize(config[targetZone]->GetnMarker_All());

  /*--- Coverage of each (local, domain) target dual element: overlapped length / dual length in 2D, overlapped
   * area / dual area in 3D. Only used for the statistics. ---*/
  vector<passivedouble> coverage;
  nNoOverlapLocal = 0;
  periodicRotations.clear();
  PeriodicImages = PeriodicRotation = false;
  PeriodOffset = 0;
  nSeamPairs = 0;

  const unsigned short nDim = donor_geometry->GetnDim();
  const unsigned short nMarkerInt = config[donorZone]->GetMarker_n_ZoneInterface() / 2;

  for (unsigned short iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
    /*--- Markers of the interface on both sides (-1 if this rank has no part of it). ---*/
    const int markDonor = config[donorZone]->FindInterfaceMarker(iMarkerInt);
    const int markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);

    if (!CheckInterfaceBoundary(markDonor, markTarget)) continue;

    /*--- Reconstruct both boundaries from the parallel partitioning. ---*/
    InterfaceSide target, donor;
    GatherInterfaceSide(targetZone, markTarget, target);
    nGlobalVertex_Target = target.nVertex;
    GatherInterfaceSide(donorZone, markDonor, donor);
    nGlobalVertex_Donor = donor.nVertex;

    /*--- Sliding across periodic boundaries: periodic images of the donor side. ---*/
    BuildPeriodicImages(config[donorZone], config[targetZone], target, donor);

    if (markTarget != -1 && target_geometry->GetnVertex(markTarget))
      targetVertices[markTarget].resize(target_geometry->GetnVertex(markTarget));

    /*--- Build the supermesh: for each target vertex find the closest donor vertex, then add the neighbouring
     * donor elements until the target dual element is covered. ---*/
    if (markTarget != -1) {
      if (nDim == 2)
        Supermesh2D(markTarget, target, donor, coverage);
      else
        Supermesh3D(markTarget, target, donor, coverage);
    }
  }

  ComputeStatistics(coverage);
}

void CSlidingMesh::Supermesh2D(int markTarget, const InterfaceSide& target, const InterfaceSide& donor,
                               vector<passivedouble>& coverage) {
  /*--- nDim deliberately not a compile-time constant: same code generation (and bits) as the original loops. ---*/
  const unsigned short nDim = donor_geometry->GetnDim();
  su2double target_iMidEdge[3], target_jMidEdge[3], donor_iMidEdge[3], donor_jMidEdge[3];
  su2double Direction[3];
  vector<unsigned long> donors;
  vector<su2double> weights;
  const bool periodic = !donor.partner.empty();
  ClosestVertexSearch closestDonor(nDim, donor.coord, donor.nVertex);

  for (unsigned long iVertex = 0; iVertex < target_geometry->GetnVertex(markTarget); iVertex++) {
    const auto target_iPoint = target_geometry->vertex[markTarget][iVertex]->GetNode();
    if (!target_geometry->nodes->GetDomain(target_iPoint)) continue;

    const su2double* Coord_i = target_geometry->nodes->GetCoord(target_iPoint);
    const auto donor_StartIndex = closestDonor(Coord_i);

    /*--- Target dual segment: from the mid-point of the edge to one neighbour to the mid-point of the other. ---*/
    const auto jVertexTarget = target.indexOfGlobalPoint.at(target_geometry->nodes->GetGlobalIndex(target_iPoint));
    unsigned long target_segment[2];
    target_segment[0] = target.linked[target.startLinked[jVertexTarget]];
    target_segment[1] =
        target.nLinked[jVertexTarget] == 1 ? jVertexTarget : target.linked[target.startLinked[jVertexTarget] + 1];

    su2double dTMP = 0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      target_iMidEdge[iDim] =
          (target.coord(target_segment[0], iDim) + target_geometry->nodes->GetCoord(target_iPoint, iDim)) / 2.;
      target_jMidEdge[iDim] =
          (target.coord(target_segment[1], iDim) + target_geometry->nodes->GetCoord(target_iPoint, iDim)) / 2.;
      Direction[iDim] = target_jMidEdge[iDim] - target_iMidEdge[iDim];
      dTMP += Direction[iDim] * Direction[iDim];
    }
    dTMP = sqrt(dTMP);
    for (unsigned short iDim = 0; iDim < nDim; iDim++) Direction[iDim] /= dTMP;

    const su2double length = GeometryToolbox::Distance(nDim, target_iMidEdge, target_jMidEdge);

    donors.clear();
    weights.clear();

    /*--- Walk along the donor chain from donor_iPoint (coming from donor_OldiPoint) and add every donor dual segment
     * that overlaps the target one; stop at the first one that does not. At the end of an open chain the forward
     * walk takes the only neighbour, the backward walk the node it came from (the same node, kept as it was). ---*/
    auto march = [&](unsigned long donor_iPoint, unsigned long donor_OldiPoint, bool forwardWalk) {
      /*--- At most nVertex steps: the walk terminates whatever the geometry (also on closed chains). ---*/
      unsigned long nStep = 0;
      while (donor_iPoint < donor.nVertex && nStep++ < donor.nVertex) {
        unsigned long donor_forward_point, donor_backward_point;
        if (donor.nLinked[donor_iPoint] == 1) {
          /*--- (donor_OldiPoint == donor_iPoint in a backward walk only after a jump across a periodic seam.) ---*/
          donor_forward_point = (forwardWalk || donor_OldiPoint == donor_iPoint)
                                    ? donor.linked[donor.startLinked[donor_iPoint]]
                                    : donor_OldiPoint;
          donor_backward_point = donor_iPoint;
        } else {
          const unsigned long* uptr = &donor.linked[donor.startLinked[donor_iPoint]];
          if (donor_OldiPoint != uptr[0]) {
            donor_forward_point = uptr[0];
            donor_backward_point = uptr[1];
          } else {
            donor_forward_point = uptr[1];
            donor_backward_point = uptr[0];
          }
        }

        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          donor_iMidEdge[iDim] = (donor.coord(donor_forward_point, iDim) + donor.coord(donor_iPoint, iDim)) / 2.;
          donor_jMidEdge[iDim] = (donor.coord(donor_backward_point, iDim) + donor.coord(donor_iPoint, iDim)) / 2.;
        }

        const su2double LineIntersectionLength = SlidingMeshGeometry::ComputeLineIntersectionLength(
            nDim, target_iMidEdge, target_jMidEdge, donor_iMidEdge, donor_jMidEdge, Direction);
        if (!(LineIntersectionLength > 0.0)) break;  // no overlap (or a non-finite one: degenerate geometry)

        donors.push_back(donor_iPoint);
        weights.push_back(LineIntersectionLength / length);

        /*--- The end node of an open chain has nothing beyond it: stop there (its only neighbour is the node the walk
         * came from, which would otherwise be added a second time), unless the walk started at it. With periodic
         * images, continue instead at the coincident end node of the adjacent image (across the seam). ---*/
        if (donor.nLinked[donor_iPoint] == 1 && donor_OldiPoint != donor_iPoint) {
          if (periodic && donor.partner[donor_iPoint] >= 0) {
            donor_iPoint = donor_OldiPoint = static_cast<unsigned long>(donor.partner[donor_iPoint]);
            continue;
          }
          break;
        }

        donor_OldiPoint = donor_iPoint;
        donor_iPoint = donor_forward_point;
      }
    };

    march(donor_StartIndex, donor_StartIndex, true);
    if (donor.nLinked[donor_StartIndex] == 2) {
      march(donor.linked[donor.startLinked[donor_StartIndex] + 1], donor_StartIndex, false);
    } else if (periodic && donor.partner[donor_StartIndex] >= 0) {
      /*--- Seed at the end of an image: the other direction continues in the adjacent image. ---*/
      const auto p = static_cast<unsigned long>(donor.partner[donor_StartIndex]);
      march(p, p, true);
    }

    /*--- Normalize the weights by the covered length, as in 3D: a partially covered target segment gets a consistent
     * flux from the donors it overlaps (instead of a flux reduced by the uncovered fraction). A target segment that
     * overlaps no donor takes the nearest donor. The coverage (sum before normalization) goes to the statistics. ---*/
    su2double sumLength = 0.0;
    for (const auto& w : weights) sumLength += w;
    coverage.push_back(SU2_TYPE::GetValue(sumLength));
    if (sumLength > 0.0) {
      for (auto& w : weights) w /= sumLength;
    } else {
      /*--- DELIBERATE POLICY (2D and 3D, see Supermesh3D): a target that overlaps no donor is NOT treated as a wall,
       * nor with any other boundary condition. All its flux goes to the nearest donor. Consistent geometry and
       * motion (interfaces that overlap) are the user's responsibility. Do not add a wall treatment here. ---*/
      donors.assign(1, donor_StartIndex);
      weights.assign(1, 1.0);
      nNoOverlapLocal++;
    }

    auto& info = targetVertices[markTarget][iVertex];
    info.resize(donors.size());

    info.rotation.clear();
    if (periodic) info.rotation.resize(donors.size());

    for (size_t iDonor = 0; iDonor < donors.size(); iDonor++) {
      info.coefficient[iDonor] = weights[iDonor];
      info.globalPoint[iDonor] = donor.globalPoint[donors[iDonor]];
      info.processor[iDonor] = donor.proc[donors[iDonor]];
      if (periodic) info.rotation[iDonor] = donor.image[donors[iDonor]];
    }
  }
}

void CSlidingMesh::Supermesh3D(int markTarget, const InterfaceSide& target, const InterfaceSide& donor,
                               vector<passivedouble>& coverage) {
  /*--- nDim deliberately not a compile-time constant: same code generation (and bits) as the original loops. ---*/
  const unsigned short nDim = donor_geometry->GetnDim();

  /*--- Dual surface elements of the donor vertices, built once per update when first needed (cache). ---*/
  vector<long> elemStart(donor.nVertex, -1);
  vector<unsigned long> elemSize(donor.nVertex, 0);
  vector<std::array<su2double, 3>> elemPoints;
  vector<std::array<su2double, 3>> buffer;
  vector<su2double*> bufferPtr;

  auto donorElement = [&](unsigned long iDonor) {
    if (elemStart[iDonor] < 0) {
      const auto maxPoints = 2 * donor.nLinked[iDonor] + 2;
      buffer.resize(maxPoints);
      bufferPtr.resize(maxPoints);
      for (unsigned long k = 0; k < maxPoints; k++) bufferPtr[k] = buffer[k].data();
      const auto nPoints = SlidingMeshGeometry::BuildDualSurfaceElement(
          donor.linked, donor.startLinked, donor.nLinked, donor.coord, donor.vertexFaceStart, donor.vertexFaces,
          donor.nFaceNodes, donor.faceNodes, iDonor, bufferPtr.data());
      elemStart[iDonor] = static_cast<long>(elemPoints.size());
      elemSize[iDonor] = nPoints;
      elemPoints.insert(elemPoints.end(), buffer.begin(), buffer.begin() + nPoints);
    }
  };

  vector<std::array<su2double, 3>> targetBuffer;
  vector<su2double*> target_element;
  vector<unsigned long> donors, layers;
  vector<su2double> areas;
  vector<char> listed(donor.nVertex, 0);
  su2double Normal[3];
  const bool periodic = !donor.partner.empty();
  ClosestVertexSearch closestDonor(nDim, donor.coord, donor.nVertex);

  for (unsigned long iVertex = 0; iVertex < target_geometry->GetnVertex(markTarget); iVertex++) {
    const auto target_iPoint = target_geometry->vertex[markTarget][iVertex]->GetNode();
    if (!target_geometry->nodes->GetDomain(target_iPoint)) continue;

    const su2double* Coord_i = target_geometry->nodes->GetCoord(target_iPoint);

    /*--- Unit normal of the target vertex (the projection direction): the normal of its dual face on this marker
     * (vertex normals are built from the faces of their own marker only). ---*/
    target_geometry->vertex[markTarget][iVertex]->GetNormal(Normal);
    const su2double normalArea = GeometryToolbox::Norm(nDim, Normal);
    if (!(normalArea > 0.0)) {
      /*--- Degenerate target dual face (no area, no projection plane): nearest donor, as for no overlap. ---*/
      const auto iDonor = closestDonor(Coord_i);
      auto& info = targetVertices[markTarget][iVertex];
      info.resize(1);
      info.coefficient[0] = 1.0;
      info.globalPoint[0] = donor.globalPoint[iDonor];
      info.processor[0] = donor.proc[iDonor];
      info.rotation.clear();
      if (periodic) info.rotation.assign(1, donor.image[iDonor]);
      coverage.push_back(0.0);
      nNoOverlapLocal++;
      continue;
    }
    for (unsigned short iDim = 0; iDim < nDim; iDim++) Normal[iDim] /= normalArea;

    /*--- Dual surface element of the target vertex. ---*/
    const auto jVertexTarget = target.indexOfGlobalPoint.at(target_geometry->nodes->GetGlobalIndex(target_iPoint));
    const auto maxPoints = 2 * (target.nLinked[jVertexTarget] + 1);
    targetBuffer.resize(maxPoints);
    target_element.resize(maxPoints);
    for (unsigned long k = 0; k < maxPoints; k++) target_element[k] = targetBuffer[k].data();
    const unsigned long nNode_target = SlidingMeshGeometry::BuildDualSurfaceElement(
        target.linked, target.startLinked, target.nLinked, target.coord, target.vertexFaceStart, target.vertexFaces,
        target.nFaceNodes, target.faceNodes, jVertexTarget, target_element.data());

    su2double targetDualArea = 0.0;
    for (unsigned long ii = 1; ii + 1 < nNode_target; ii++) {
      const su2double* tri[3] = {target_element[0], target_element[ii], target_element[ii + 1]};
      su2double triNormal[3];
      GeometryToolbox::TriangleNormal(tri, triNormal);
      targetDualArea += fabs(GeometryToolbox::DotProduct(3, triNormal, Normal));
    }

    /*--- Overlap area of the target element with the element of a donor vertex. ---*/
    auto overlap = [&](unsigned long iDonor) {
      donorElement(iDonor);
      const auto* donor_element = &elemPoints[elemStart[iDonor]];
      const auto nNode_donor = elemSize[iDonor];
      su2double area = 0;
      for (unsigned long ii = 1; ii < nNode_target - 1; ii++)
        for (unsigned long jj = 1; jj < nNode_donor - 1; jj++)
          area += SlidingMeshGeometry::Compute_Triangle_Intersection(
              target_element[0], target_element[ii], target_element[ii + 1], donor_element[0].data(),
              donor_element[jj].data(), donor_element[jj + 1].data(), Normal);
      return area;
    };

    /*--- Start from the closest donor vertex, then add layers of neighbouring donor elements as long as the
     * covered area grows. ---*/
    const auto donor_StartIndex = closestDonor(Coord_i);

    su2double Area = overlap(donor_StartIndex);
    donors.assign(1, donor_StartIndex);
    areas.assign(1, Area);
    layers.assign(1, donor_StartIndex);
    listed[donor_StartIndex] = 1;
    unsigned long StartVisited = 0;
    su2double Area_old = -1;

    while (Area > Area_old) {
      Area_old = Area;
      const auto nAlreadyVisited = layers.size();
      for (unsigned long iNodeVisited = StartVisited; iNodeVisited < nAlreadyVisited; iNodeVisited++) {
        const auto vPoint = layers[iNodeVisited];
        for (unsigned long iEdge = 0; iEdge < donor.nLinked[vPoint]; iEdge++) {
          const auto donor_iPoint = donor.linked[donor.startLinked[vPoint] + iEdge];
          if (listed[donor_iPoint]) continue;  // already in a previous layer or in the new one
          listed[donor_iPoint] = 1;
          layers.push_back(donor_iPoint);

          const su2double tmp_Area = overlap(donor_iPoint);
          donors.push_back(donor_iPoint);
          areas.push_back(tmp_Area);
          Area += tmp_Area;
        }
        /*--- Periodic images: the coincident vertex of the adjacent image is a neighbour across the seam. ---*/
        if (periodic && donor.partner[vPoint] >= 0) {
          const auto donor_iPoint = static_cast<unsigned long>(donor.partner[vPoint]);
          if (!listed[donor_iPoint]) {
            listed[donor_iPoint] = 1;
            layers.push_back(donor_iPoint);

            const su2double tmp_Area = overlap(donor_iPoint);
            donors.push_back(donor_iPoint);
            areas.push_back(tmp_Area);
            Area += tmp_Area;
          }
        }
      }
      StartVisited = nAlreadyVisited;
    }
    for (const auto v : layers) listed[v] = 0;

    /*--- Store the weights, normalized by the covered area; a target element that overlaps no donor takes the nearest
     * donor (instead of 0/0). ---*/
    coverage.push_back(targetDualArea > 0.0 ? SU2_TYPE::GetValue(Area / targetDualArea) : 0.0);
    if (!(Area > 0.0)) {
      /*--- DELIBERATE POLICY (as in Supermesh2D): no wall or other boundary treatment for a target that overlaps no
       * donor; all its flux goes to the nearest donor, consistent motion being the user's responsibility. ---*/
      donors.assign(1, donor_StartIndex);
      areas.assign(1, 1.0);
      Area = 1.0;
      nNoOverlapLocal++;
    }

    auto& info = targetVertices[markTarget][iVertex];
    info.resize(donors.size());

    info.rotation.clear();
    if (periodic) info.rotation.resize(donors.size());

    for (size_t iDonor = 0; iDonor < donors.size(); iDonor++) {
      info.coefficient[iDonor] = areas[iDonor] / Area;
      info.globalPoint[iDonor] = donor.globalPoint[donors[iDonor]];
      info.processor[iDonor] = donor.proc[donors[iDonor]];
      if (periodic) info.rotation[iDonor] = donor.image[donors[iDonor]];
    }
  }
}

void CSlidingMesh::ComputeStatistics(const vector<passivedouble>& coverage) {
  /*--- Statistics of the weights over all ranks, and stop on non-finite weights (degenerate geometry: empty overlaps
   * take the nearest donor and cannot produce them). ---*/
  unsigned long nTarget = 0, sumDonors = 0, nNonFinite = 0, nNoDonorLocal = 0;
  unsigned long minDonors = numeric_limits<unsigned long>::max(), maxDonors = 0;
  passivedouble minSum = numeric_limits<passivedouble>::max(), maxSum = -numeric_limits<passivedouble>::max();
  for (size_t iMarker = 0; iMarker < targetVertices.size(); iMarker++) {
    for (unsigned long iVertex = 0; iVertex < targetVertices[iMarker].size(); iVertex++) {
      if (!target_geometry->nodes->GetDomain(target_geometry->vertex[iMarker][iVertex]->GetNode())) continue;
      const auto& donors = targetVertices[iMarker][iVertex];
      passivedouble sum = 0.0;
      for (const auto& c : donors.coefficient) {
        const passivedouble w = SU2_TYPE::GetValue(c);
        if (!std::isfinite(w)) nNonFinite++;
        sum += w;
      }
      nTarget++;
      sumDonors += donors.nDonor();
      minDonors = min(minDonors, donors.nDonor());
      maxDonors = max(maxDonors, donors.nDonor());
      if (donors.nDonor() == 0) nNoDonorLocal++;
      minSum = min(minSum, sum);
      maxSum = max(maxSum, sum);
    }
  }
  passivedouble minCov = numeric_limits<passivedouble>::max(), maxCov = -numeric_limits<passivedouble>::max();
  passivedouble sumCov = 0.0;
  unsigned long nCov = 0;
  for (const auto c : coverage) {
    if (!std::isfinite(c)) continue;
    minCov = min(minCov, c);
    maxCov = max(maxCov, c);
    sumCov += c;
    nCov++;
  }
  unsigned long counts[4] = {nTarget, sumDonors, nNonFinite, nNoDonorLocal}, countsGlobal[4];
  unsigned long nCovGlobal = 0;
  SU2_MPI::Allreduce(counts, countsGlobal, 4, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nCov, &nCovGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&minDonors, &MinDonors, 1, MPI_UNSIGNED_LONG, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&maxDonors, &MaxDonors, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
  /*--- The statistics are passive, but SU2_MPI with MPI_DOUBLE expects su2double in the AD builds. ---*/
  su2double mins[2] = {minSum, minCov}, maxs[2] = {maxSum, maxCov}, sums[1] = {sumCov}, minsG[2], maxsG[2], sumsG[1];
  SU2_MPI::Allreduce(mins, minsG, 2, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(maxs, maxsG, 2, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(sums, sumsG, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  const passivedouble sumCovG = SU2_TYPE::GetValue(sumsG[0]);

  nNoDonor = countsGlobal[3];
  SU2_MPI::Allreduce(&nNoOverlapLocal, &nNoOverlap, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  AvgDonors = countsGlobal[0] ? passivedouble(countsGlobal[1]) / countsGlobal[0] : 0.0;
  MinWeightSum = SU2_TYPE::GetValue(minsG[0]);
  MaxWeightSum = SU2_TYPE::GetValue(maxsG[0]);
  MinCoverage = SU2_TYPE::GetValue(minsG[1]);
  MaxCoverage = SU2_TYPE::GetValue(maxsG[1]);
  AvgCoverage = nCovGlobal ? sumCovG / nCovGlobal : 0.0;
  if (countsGlobal[0] == 0) MinDonors = MaxDonors = 0;

  if (countsGlobal[2] > 0) {
    SU2_MPI::Error("The sliding-mesh interpolation produced " + to_string(countsGlobal[2]) +
                       " non-finite weights (zone " + to_string(donorZone) + " -> zone " + to_string(targetZone) +
                       "): degenerate interface geometry (non-finite coordinates or degenerate dual elements).",
                   CURRENT_FUNCTION);
  }
}

void CSlidingMesh::PrintStatistics() const {
  if (rank != MASTER_NODE) return;
  cout << "  Min/avg/max number of donors per target point: " << MinDonors << "/" << AvgDonors << "/" << MaxDonors
       << endl;
  cout << "  Min/max sum of the weights: " << MinWeightSum << "/" << MaxWeightSum << endl;
  cout << "  Min/avg/max coverage of the target dual elements: " << MinCoverage << "/" << AvgCoverage << "/"
       << MaxCoverage << endl;
  if (nNoDonor) cout << "  Target points without donors: " << nNoDonor << endl;
  if (nNoOverlap)
    cout << "  Target points not overlapping the donor surface (nearest donor used): " << nNoOverlap << endl;
  if (PeriodicImages)
    cout << "  Periodic images of the donor interface (" << (PeriodicRotation ? "rotation" : "translation")
         << "): periods " << PeriodOffset - 1 << " to " << PeriodOffset + 1 << ", " << nSeamPairs
         << " seam vertex pairs." << endl;
}
