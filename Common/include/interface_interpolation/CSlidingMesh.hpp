/*!
 * \file CSlidingMesh.hpp
 * \brief Sliding mesh interpolation.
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

#include "CInterpolator.hpp"
#include "sliding_mesh_geometry.hpp"
#include <unordered_map>
#include <utility>

/*!
 * \brief Sliding mesh approach.
 * \note The algorithm is based on Rinaldi et al. "Flux-conserving treatment of non-conformal interfaces
 *       for finite-volume discritization of conservation laws" 2015, Comp. Fluids, 120, pp 126-139
 * \ingroup Interfaces
 */
class CSlidingMesh final : public CInterpolator {
 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - index of the donor zone.
   * \param[in] jZone - index of the target zone.
   */
  CSlidingMesh(CGeometry**** geometry_container, const CConfig* const* config, unsigned int iZone, unsigned int jZone);

  /*!
   * \brief Set up transfer matrix defining relation between two meshes
   * \param[in] config - Definition of the particular problem.
   */
  void SetTransferCoeff(CGeometry**** geometry, const CConfig* const* config) override;

  /*!
   * \brief Print statistics of the weights: donors per target point, sum of the weights, coverage of the target
   *        dual elements (overlapped length or area / dual length or area, before the weights are normalized), the
   *        number of target points that overlap no donor (they take the nearest donor) and the periodic images.
   */
  void PrintStatistics(void) const override;

 private:
  /*!
   * \brief One side (target or donor) of an interface, gathered on every rank by ReconstructBoundary.
   */
  struct InterfaceSide {
    unsigned long nVertex = 0;                /*!< \brief Number of vertices (all ranks). */
    su2activematrix coord;                    /*!< \brief Coordinates. */
    su2vector<unsigned long> globalPoint;     /*!< \brief Global point index of each vertex. */
    su2vector<unsigned long> nLinked;         /*!< \brief Number of surface neighbours of each vertex. */
    su2vector<unsigned long> startLinked;     /*!< \brief Start of the neighbours of each vertex in linked. */
    su2vector<unsigned long> linked;          /*!< \brief Surface neighbours (vertex indices). */
    su2vector<unsigned long> proc;            /*!< \brief Rank that owns each vertex. */
    su2vector<unsigned long> nFaceNodes;      /*!< \brief 3D: number of nodes of each face. */
    su2vector<unsigned long> faceNodes;       /*!< \brief 3D: face nodes, 4 slots per face. */
    su2vector<unsigned long> vertexFaceStart; /*!< \brief 3D: faces of each vertex (CSR start). */
    su2vector<unsigned long> vertexFaces;     /*!< \brief 3D: faces of each vertex. */
    unordered_map<unsigned long, unsigned long> indexOfGlobalPoint; /*!< \brief Vertex of each global point. */
    /*--- Periodic images (donor side only, empty otherwise), see BuildPeriodicImages. ---*/
    vector<long> partner;         /*!< \brief Coincident vertex of the adjacent image across the seam, or -1. */
    vector<unsigned short> image; /*!< \brief 0, or 1 + index in periodicRotations of the image rotation. */
  };

  using PeriodicTransform = SlidingMeshGeometry::PeriodicTransform;
  using SeamPairs = vector<std::pair<unsigned long, unsigned long>>; /*!< \brief Vertex pairs (a, b), T(x_a) = x_b. */

  /*!
   * \brief Reconstruct one side of the interface (all ranks) and store it.
   * \param[in] zone - Zone index.
   * \param[in] marker - Marker index (-1 if the zone has no part of the interface on this rank).
   * \param[out] side - Gathered interface side.
   */
  void GatherInterfaceSide(unsigned long zone, int marker, InterfaceSide& side);

  /*!
   * \brief Periodic images of the donor interface (sliding across periodic boundaries): if a periodic transformation
   *        T of MARKER_PERIODIC pairs donor vertices (T(x_a) = x_b, the two periodic edges of the donor interface),
   *        replace the donor side by its images T^k, k = k0 - 1, k0, k0 + 1 (k0: period offset between the donor and
   *        the target interfaces), with the coincident vertices of adjacent images linked as partners (the 2D march
   *        and the 3D layer growth cross the seam through them). Images keep the global index and rank of their
   *        original vertex; rotated images register the rotation of their vector quantities in periodicRotations.
   *        Stops with an error if the target interface is periodic with a different pitch (unequal pitch).
   * \param[in] donorConfig - Configuration of the donor zone.
   * \param[in] targetConfig - Configuration of the target zone.
   * \param[in] target - Target side of the interface.
   * \param[in,out] donor - Donor side, replaced by its images if periodic.
   * \return Whether images were built.
   */
  bool BuildPeriodicImages(const CConfig* donorConfig, const CConfig* targetConfig, const InterfaceSide& target,
                           InterfaceSide& donor);

  /*!
   * \brief The periodic transformation of a zone (its own MARKER_PERIODIC entries) that pairs the most vertices of an
   *        interface side: T(x_a) = x_b for vertices a and b on the two periodic edges of the side. Collective.
   * \param[in] config - Configuration of the zone.
   * \param[in] side - Interface side.
   * \param[out] T - The transformation (unchanged if none pairs vertices).
   * \param[out] seam - The vertex pairs (empty if no transformation pairs vertices).
   * \return Matching tolerance: a small fraction of the shortest edge of the side (0 for a degenerate side).
   */
  su2double FindPeriodicSeam(const CConfig* config, const InterfaceSide& side, PeriodicTransform& T,
                             SeamPairs& seam) const;

  /*!
   * \brief Stop with an error if the target interface is periodic (its own periodic edges) with a pitch that the
   *        donor transformation T (or its inverse) does not map: unequal pitch.
   * \param[in] targetConfig - Configuration of the target zone.
   * \param[in] target - Target side of the interface.
   * \param[in] T - Periodic transformation of the donor side.
   */
  void CheckEqualPitch(const CConfig* targetConfig, const InterfaceSide& target, const PeriodicTransform& T) const;

  /*!
   * \brief Replace the donor side by its images T^k, k = k0 - 1, k0, k0 + 1, linking the coincident vertices of
   *        adjacent images as partners; rotated images register their rotation in periodicRotations.
   * \param[in] T - Periodic transformation of the donor side.
   * \param[in] k0 - Period offset between the donor and the target interfaces.
   * \param[in] seam - Vertex pairs of T on the donor side.
   * \param[in,out] donor - Donor side, replaced by its images.
   */
  void ReplicatePeriodicImages(const PeriodicTransform& T, long k0, const SeamPairs& seam, InterfaceSide& donor);

  /*!
   * \brief Store the donors of a target vertex and their weights (and, for periodic images, their rotations).
   * \param[in] donors - Donor vertices (indices in the donor side).
   * \param[in] weights - Their weights, before normalization.
   * \param[in] normalization - The weights are divided by it.
   * \param[in] donor - Donor side of the interface.
   * \param[out] info - Donor information of the target vertex.
   */
  static void StoreDonors(const vector<unsigned long>& donors, const vector<su2double>& weights,
                          su2double normalization, const InterfaceSide& donor, CDonorInfo& info);

  /*!
   * \brief 2D: weights of the target vertices of a marker (overlap of the target and donor dual segments).
   * \param[in] markTarget - Target marker.
   * \param[in] target, donor - The two sides of the interface.
   * \param[in,out] coverage - Coverage of each processed target dual element (statistics).
   */
  void Supermesh2D(int markTarget, const InterfaceSide& target, const InterfaceSide& donor,
                   vector<passivedouble>& coverage);

  /*!
   * \brief 3D: weights of the target vertices of a marker (overlap of the target and donor dual surface elements).
   * \param[in] markTarget - Target marker.
   * \param[in] target, donor - The two sides of the interface.
   * \param[in,out] coverage - Coverage of each processed target dual element (statistics).
   */
  void Supermesh3D(int markTarget, const InterfaceSide& target, const InterfaceSide& donor,
                   vector<passivedouble>& coverage);

  /*!
   * \brief Statistics of the weights over all ranks (PrintStatistics); stops on non-finite weights.
   * \param[in] coverage - Coverage of the local target dual elements.
   */
  void ComputeStatistics(const vector<passivedouble>& coverage);

  /*--- Statistics of the last call to SetTransferCoeff (all ranks). ---*/
  unsigned long MinDonors = 0, MaxDonors = 0, nNoDonor = 0;
  unsigned long nNoOverlap = 0;      /*!< \brief Target points without any overlap (all ranks): nearest donor used. */
  unsigned long nNoOverlapLocal = 0; /*!< \brief Same, this rank, current update. */
  passivedouble AvgDonors = 0.0, MinWeightSum = 0.0, MaxWeightSum = 0.0;
  passivedouble MinCoverage = 0.0, AvgCoverage = 0.0, MaxCoverage = 0.0;
  /*--- Periodic images of the last update (same on all ranks). ---*/
  bool PeriodicImages = false, PeriodicRotation = false;
  long PeriodOffset = 0;
  unsigned long nSeamPairs = 0;
};
