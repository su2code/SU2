/*!
 * \file sharp_edge_normals.hpp
 * \brief Grouping of the dual area pieces of a boundary point at sharp edges, and orthonormal bases of the resulting
 *        group normals.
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

#include <algorithm>
#include <cmath>
#include <vector>
#include "../containers/C2DContainer.hpp"

/*--- At a sharp edge the dual area pieces ("corner vectors") of the faces of a point nearly cancel, and the vertex
 * normal, which is their sum, has no meaningful direction. The faces are therefore split into groups that are pairwise
 * less than 90 degrees apart, for which the summed normal cannot cancel. ---*/

namespace SharpEdgeNormals {

/*! \brief Prefer the largest cosine, breaking exact ties by global point index. */
inline bool BetterNeighbor(bool found, const su2double& cosine, const su2double& bestCosine, unsigned long globalIndex,
                           unsigned long bestGlobalIndex) {
  return !found || cosine > bestCosine || (cosine == bestCosine && globalIndex < bestGlobalIndex);
}

/*! \brief Compatibility threshold c0 of the cosine of two corner vectors (the parallel tolerance of
 *         CGeometry::ComputeModifiedSymmetryNormals). */
constexpr passivedouble COMPATIBLE_COS = 0.001;

/*! \brief SU2's parallel test of ComputeModifiedSymmetryNormals, 1 - |cos| < 0.001, as a squared sine: 2 t - t^2. */
constexpr passivedouble PARALLEL_SIN2 = 2.0 * 0.001 - 0.001 * 0.001;

/*!
 * \brief Groups of the nFaces incident faces of a point. Adjacent faces are linked if they are compatible. A connected
 *        set of faces that is not pairwise compatible loses its weakest links until it is, so that the groups do not
 *        depend on the order of the faces.
 * \param[in] nDim - Number of dimensions.
 * \param[in] nFaces - Number of faces.
 * \param[in] N - Nonzero corner area vectors of the faces at the point, consistently oriented.
 * \param[in] edge - For each face the nodes joined to the point by an edge of the face (2 in 3D; unused in 2D, where
 *            the two segments of a point are adjacent).
 * \param[in] nEdge - Number of entries of edge per face.
 * \param[out] groupN - Summed corner vector of every group, groups numbered in the order of their first face.
 * \param[out] faceGroup - Group of every face (optional).
 * \param[in] linkClass - Link class of every face (optional): two faces can only be linked if their classes are equal.
 * \return Number of groups.
 */
template <class Normals, class Edges, class GroupNormals>
inline size_t FaceGroups(unsigned short nDim, size_t nFaces, const Normals& N, const Edges& edge,
                         const unsigned short* nEdge, GroupNormals& groupN, size_t* faceGroup = nullptr,
                         const unsigned short* linkClass = nullptr) {
  /*--- Products and lengths; the test is symmetric in f and g (c0 multiplies the product of the lengths). ---*/
  su2activematrix dotFG(nFaces, nFaces);
  std::vector<su2double> len(nFaces);
  for (size_t f = 0; f < nFaces; ++f) {
    for (size_t g = 0; g < nFaces; ++g) {
      su2double d = 0.0;
      for (unsigned short k = 0; k < nDim; ++k) d += N[f][k] * N[g][k];
      dotFG(f, g) = d;
    }
    len[f] = sqrt(dotFG(f, f));
  }
  auto compatible = [&](size_t f, size_t g) { return dotFG(f, g) > COMPATIBLE_COS * (len[f] * len[g]); };

  /*--- Links: adjacent, permitted and compatible pairs, with their cosine. ---*/
  std::vector<size_t> linkA, linkB;
  std::vector<su2double> linkCos;
  std::vector<bool> active;
  for (size_t f = 0; f < nFaces; ++f) {
    for (size_t g = f + 1; g < nFaces; ++g) {
      if (linkClass && (linkClass[f] != linkClass[g])) continue;
      bool adjacent = (nDim == 2);
      for (unsigned short a = 0; a < nEdge[f] && !adjacent; ++a)
        for (unsigned short b = 0; b < nEdge[g]; ++b) adjacent = adjacent || (edge[f][a] == edge[g][b]);
      if (!adjacent || !compatible(f, g)) continue;
      linkA.push_back(f);
      linkB.push_back(g);
      linkCos.push_back(dotFG(f, g) / (len[f] * len[g]));
      active.push_back(true);
    }
  }

  /*--- Components of the active links, each labelled by its smallest face. Every component that is not pairwise
   * compatible loses all of its weakest links; repeat until all components are compatible. ---*/
  std::vector<size_t> group(nFaces);
  while (true) {
    for (size_t f = 0; f < nFaces; ++f) group[f] = f;
    for (bool changed = true; changed;) {
      changed = false;
      for (size_t l = 0; l < linkA.size(); ++l) {
        if (!active[l] || (group[linkA[l]] == group[linkB[l]])) continue;
        const auto keep = std::min(group[linkA[l]], group[linkB[l]]);
        const auto drop = std::max(group[linkA[l]], group[linkB[l]]);
        for (size_t p = 0; p < nFaces; ++p)
          if (group[p] == drop) group[p] = keep;
        changed = true;
      }
    }
    bool split = false;
    for (size_t r = 0; r < nFaces; ++r) {
      if (group[r] != r) continue;
      bool clique = true;
      for (size_t p = r; p < nFaces && clique; ++p) {
        if (group[p] != r) continue;
        for (size_t q = p + 1; q < nFaces && clique; ++q)
          if (group[q] == r) clique = compatible(p, q);
      }
      if (clique) continue;
      su2double weakest = 2.0;
      for (size_t l = 0; l < linkA.size(); ++l)
        if (active[l] && (group[linkA[l]] == r)) weakest = std::min(weakest, linkCos[l]);
      for (size_t l = 0; l < linkA.size(); ++l)
        if (active[l] && (group[linkA[l]] == r) && (linkCos[l] <= weakest)) active[l] = false;
      split = true;
    }
    if (!split) break;
  }

  /*--- Number the groups in the order of their first face and sum their corner vectors. ---*/
  size_t nGroups = 0;
  std::vector<size_t> slotOf(nFaces);
  for (size_t f = 0; f < nFaces; ++f) {
    if (group[f] == f) {
      slotOf[f] = nGroups;
      for (unsigned short d = 0; d < 3; ++d) groupN[nGroups][d] = 0.0;
      ++nGroups;
    }
    for (unsigned short d = 0; d < nDim; ++d) groupN[slotOf[group[f]]][d] += N[f][d];
    if (faceGroup) faceGroup[f] = slotOf[group[f]];
  }
  return nGroups;
}

/*!
 * \brief Orthonormal basis Q (rows) of the span of nNormals normals: Gram-Schmidt in the given order, a normal dropped
 * when its orthogonalized squared norm (relative to its own) is below PARALLEL_SIN2. \return Rank (number of rows of Q,
 * at most nDim).
 */
template <class Normals, class Rows>
inline unsigned short Basis(unsigned short nDim, size_t nNormals, const Normals& normals, Rows& Q) {
  unsigned short rank = 0;
  for (size_t a = 0; a < nNormals && rank < nDim; ++a) {
    su2double v[3] = {0.0, 0.0, 0.0}, norm2 = 0.0;
    for (unsigned short d = 0; d < nDim; ++d) {
      v[d] = normals[a][d];
      norm2 += v[d] * v[d];
    }
    if (!(norm2 > 0.0)) continue;
    for (unsigned short r = 0; r < rank; ++r) {
      su2double proj = 0.0;
      for (unsigned short d = 0; d < nDim; ++d) proj += Q[r][d] * v[d];
      for (unsigned short d = 0; d < nDim; ++d) v[d] -= proj * Q[r][d];
    }
    su2double rest2 = 0.0;
    for (unsigned short d = 0; d < nDim; ++d) rest2 += v[d] * v[d];
    if (rest2 < PARALLEL_SIN2 * norm2) continue;
    const su2double inv = 1.0 / sqrt(rest2);
    for (unsigned short d = 0; d < nDim; ++d) Q[rank][d] = v[d] * inv;
    ++rank;
  }
  return rank;
}

}  // namespace SharpEdgeNormals
