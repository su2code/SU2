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
#include "../basic_types/datatype_structure.hpp"

/*!
 * \brief Geometric kernels used by CSlidingMesh to build the supermesh, as free functions so that
 *        they can be unit tested. Coordinates are plain arrays.
 * \ingroup Interfaces
 */
namespace SlidingMeshGeometry {

/*--- Forward declarations (the kernels call each other). ---*/
inline void ComputeLineIntersectionPoint(const su2double* A1, const su2double* A2, const su2double* B1,
                                         const su2double* B2, su2double* IntersectionPoint);
inline bool CheckPointInsideTriangle(const su2double* Point, const su2double* T1, const su2double* T2,
                                     const su2double* T3);
inline su2double ComputeIntersectionArea(const su2double* P1, const su2double* P2, const su2double* P3,
                                         const su2double* Q1, const su2double* Q2, const su2double* Q3);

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

inline su2double Compute_Triangle_Intersection(const su2double* A1, const su2double* A2, const su2double* A3,
                                               const su2double* B1, const su2double* B2, const su2double* B3,
                                               const su2double* Direction) {
  /* --- This routine is ONLY for 3D grids --- */
  /* --- Projects triangle points onto a plane, specified by its normal "Direction", and calls the
   * ComputeIntersectionArea routine --- */

  unsigned short iDim;
  constexpr unsigned short nDim = 3;

  su2double I[3], J[3], K[3];
  su2double a1[3], a2[3], a3[3];
  su2double b1[3], b2[3], b3[3];
  su2double m1, m2;

  /* --- Reference frame is determined by: x = A1A2 y = x ^ ( -Direction ) --- */

  for (iDim = 0; iDim < 3; iDim++) {
    a1[iDim] = 0;
    a2[iDim] = 0;
    a3[iDim] = 0;

    b1[iDim] = 0;
    b2[iDim] = 0;
    b3[iDim] = 0;
  }

  m1 = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    K[iDim] = Direction[iDim];

    m1 += K[iDim] * K[iDim];
  }

  for (iDim = 0; iDim < nDim; iDim++) K[iDim] /= sqrt(m1);

  m2 = 0;
  for (iDim = 0; iDim < nDim; iDim++) m2 += (A2[iDim] - A1[iDim]) * K[iDim];

  m1 = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    I[iDim] = (A2[iDim] - A1[iDim]) - m2 * K[iDim];
    m1 += I[iDim] * I[iDim];
  }

  for (iDim = 0; iDim < nDim; iDim++) I[iDim] /= sqrt(m1);

  // Cross product to find Y
  J[0] = K[1] * I[2] - K[2] * I[1];
  J[1] = -(K[0] * I[2] - K[2] * I[0]);
  J[2] = K[0] * I[1] - K[1] * I[0];

  /* --- Project all points on the plane specified by Direction and change their reference frame taking A1 as origin ---
   */

  for (iDim = 0; iDim < nDim; iDim++) {
    a2[0] += (A2[iDim] - A1[iDim]) * I[iDim];
    a2[1] += (A2[iDim] - A1[iDim]) * J[iDim];
    a2[2] += (A2[iDim] - A1[iDim]) * K[iDim];

    a3[0] += (A3[iDim] - A1[iDim]) * I[iDim];
    a3[1] += (A3[iDim] - A1[iDim]) * J[iDim];
    a3[2] += (A3[iDim] - A1[iDim]) * K[iDim];

    b1[0] += (B1[iDim] - A1[iDim]) * I[iDim];
    b1[1] += (B1[iDim] - A1[iDim]) * J[iDim];
    b1[2] += (B1[iDim] - A1[iDim]) * K[iDim];

    b2[0] += (B2[iDim] - A1[iDim]) * I[iDim];
    b2[1] += (B2[iDim] - A1[iDim]) * J[iDim];
    b2[2] += (B2[iDim] - A1[iDim]) * K[iDim];

    b3[0] += (B3[iDim] - A1[iDim]) * I[iDim];
    b3[1] += (B3[iDim] - A1[iDim]) * J[iDim];
    b3[2] += (B3[iDim] - A1[iDim]) * K[iDim];
  }

  /*--- Compute intersection area ---*/

  return ComputeIntersectionArea(a1, a2, a3, b1, b2, b3);
}

inline su2double ComputeIntersectionArea(const su2double* P1, const su2double* P2, const su2double* P3,
                                         const su2double* Q1, const su2double* Q2, const su2double* Q3) {
  /* --- This routines computes the area of the polygonal element generated by the superimposition of 2 planar triangle
   * --- */
  /* --- The 2 triangle must lie on the same plane --- */

  unsigned short iDim, nPoints = 0, i, j, k;
  unsigned short min_theta_index;

  su2double points[16][2], IntersectionPoint[2], theta[6];
  su2double TriangleP[4][2], TriangleQ[4][2];
  su2double Area, det, dot1, dot2, dtmp, min_theta;

  constexpr unsigned short nDim = 2;

  for (iDim = 0; iDim < nDim; iDim++) {
    TriangleP[0][iDim] = 0;
    TriangleP[1][iDim] = P2[iDim] - P1[iDim];
    TriangleP[2][iDim] = P3[iDim] - P1[iDim];
    TriangleP[3][iDim] = 0;

    TriangleQ[0][iDim] = Q1[iDim] - P1[iDim];
    TriangleQ[1][iDim] = Q2[iDim] - P1[iDim];
    TriangleQ[2][iDim] = Q3[iDim] - P1[iDim];
    TriangleQ[3][iDim] = Q1[iDim] - P1[iDim];
  }

  for (j = 0; j < 3; j++) {
    if (CheckPointInsideTriangle(TriangleP[j], TriangleQ[0], TriangleQ[1], TriangleQ[2])) {
      // Then P1 is also inside triangle Q, so store it
      for (iDim = 0; iDim < nDim; iDim++) points[nPoints][iDim] = TriangleP[j][iDim];

      nPoints++;
    }
  }

  for (j = 0; j < 3; j++) {
    if (CheckPointInsideTriangle(TriangleQ[j], TriangleP[0], TriangleP[1], TriangleP[2])) {
      // Then Q1 is also inside triangle P, so store it
      for (iDim = 0; iDim < nDim; iDim++) points[nPoints][iDim] = TriangleQ[j][iDim];

      nPoints++;
    }
  }

  // Compute all edge intersections

  for (j = 0; j < 3; j++) {
    for (i = 0; i < 3; i++) {
      det = (TriangleP[j][0] - TriangleP[j + 1][0]) * (TriangleQ[i][1] - TriangleQ[i + 1][1]) -
            (TriangleP[j][1] - TriangleP[j + 1][1]) * (TriangleQ[i][0] - TriangleQ[i + 1][0]);

      if (det != 0.0) {
        ComputeLineIntersectionPoint(TriangleP[j], TriangleP[j + 1], TriangleQ[i], TriangleQ[i + 1], IntersectionPoint);

        dot1 = 0;
        dot2 = 0;
        for (iDim = 0; iDim < nDim; iDim++) {
          dot1 += (TriangleP[j][iDim] - IntersectionPoint[iDim]) * (TriangleP[j + 1][iDim] - IntersectionPoint[iDim]);
          dot2 += (TriangleQ[i][iDim] - IntersectionPoint[iDim]) * (TriangleQ[i + 1][iDim] - IntersectionPoint[iDim]);
        }

        if (dot1 <= 0 && dot2 <= 0) {  // It found one intersection

          // Store temporarily the intersection point

          for (iDim = 0; iDim < nDim; iDim++) points[nPoints][iDim] = IntersectionPoint[iDim];

          nPoints++;
        }
      }
    }
  }

  // Remove double points, if any

  for (i = 0; i < nPoints; i++) {
    for (j = i + 1; j < nPoints; j++) {
      if (points[j][0] == points[i][0] && points[j][1] == points[i][1]) {
        for (k = j; k < nPoints - 1; k++) {
          points[k][0] = points[k + 1][0];
          points[k][1] = points[k + 1][1];
        }
        nPoints--;
        j--;
      }
    }
  }

  // Re-order nodes

  for (i = 1; i < nPoints; i++) {  // Change again reference frame
    for (iDim = 0; iDim < nDim; iDim++) points[i][iDim] -= points[0][iDim];

    // Compute polar azimuth for each node but the first
    theta[i] = atan2(points[i][1], points[i][0]);
  }

  for (iDim = 0; iDim < nDim; iDim++) points[0][iDim] = 0;

  for (i = 1; i < nPoints; i++) {
    min_theta = theta[i];
    min_theta_index = 0;

    for (j = i + 1; j < nPoints; j++) {
      if (theta[j] < min_theta) {
        min_theta = theta[j];
        min_theta_index = j;
      }
    }

    if (min_theta_index != 0) {
      dtmp = theta[i];
      theta[i] = theta[min_theta_index];
      theta[min_theta_index] = dtmp;

      dtmp = points[i][0];
      points[i][0] = points[min_theta_index][0];
      points[min_theta_index][0] = dtmp;

      dtmp = points[i][1];
      points[i][1] = points[min_theta_index][1];
      points[min_theta_index][1] = dtmp;
    }
  }

  // compute area using cross product rule, points position are referred to the
  // 2-dimensional, local, reference frame centered in points[0]

  Area = 0;

  if (nPoints > 2) {
    for (i = 1; i < nPoints - 1; i++) {
      // Ax*By
      Area += (points[i][0] - points[0][0]) * (points[i + 1][1] - points[0][1]);

      // Ay*Bx
      Area -= (points[i][1] - points[0][1]) * (points[i + 1][0] - points[0][0]);
    }
  }

  return fabs(Area) / 2;
}

inline void ComputeLineIntersectionPoint(const su2double* A1, const su2double* A2, const su2double* B1,
                                         const su2double* B2, su2double* IntersectionPoint) {
  /* --- Uses determinant rule to compute the intersection point between 2 straight segments --- */
  /* This works only for lines on a 2D plane, A1, A2 and B1, B2 are respectively the head and the tail points of each
   * segment, since they're on a 2D plane they are defined by a 2-elements array containing their coordinates */

  su2double det;

  det = (A1[0] - A2[0]) * (B1[1] - B2[1]) - (A1[1] - A2[1]) * (B1[0] - B2[0]);

  if (det != 0.0) {  // else there is no intersection point
    IntersectionPoint[0] =
        ((A1[0] * A2[1] - A1[1] * A2[0]) * (B1[0] - B2[0]) - (B1[0] * B2[1] - B1[1] * B2[0]) * (A1[0] - A2[0])) / det;
    IntersectionPoint[1] =
        ((A1[0] * A2[1] - A1[1] * A2[0]) * (B1[1] - B2[1]) - (B1[0] * B2[1] - B1[1] * B2[0]) * (A1[1] - A2[1])) / det;
  }
}

inline bool CheckPointInsideTriangle(const su2double* Point, const su2double* T1, const su2double* T2,
                                     const su2double* T3) {
  /* --- Check whether a point "Point" lies inside or outside a triangle defined by 3 points "T1", "T2", "T3" --- */
  /* For each edge it checks on which side the point lies:
   * - Computes the unit vector pointing at the internal side of the edge
   * - Comutes the vector that connects the point to a point along the edge
   * - If the dot product is positive it means that the point is on the internal side of the edge
   * - If the check is positive for all the 3 edges, then the point lies within the triangle
   */

  unsigned short iDim, check = 0;

  su2double vect1[2], vect2[2], r[2];
  su2double dot;

  constexpr unsigned short nDim = 2;

  /* --- Check first edge --- */

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    vect1[iDim] = T3[iDim] - T1[iDim];  // vec 1 is aligned to the edge
    vect2[iDim] = T2[iDim] - T1[iDim];  // vect 2 is the vector connecting one edge point to the third triangle vertex

    r[iDim] = Point[iDim] - T1[iDim];  // Connects point to vertex T1

    dot += vect2[iDim] * vect2[iDim];
  }
  dot = sqrt(dot);

  for (iDim = 0; iDim < nDim; iDim++) vect2[iDim] /= dot;

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * vect2[iDim];

  for (iDim = 0; iDim < nDim; iDim++)
    vect1[iDim] = T3[iDim] - (T1[iDim] + dot * vect2[iDim]);  // Computes the inward unit vector

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++)  // Checs that the point lies on the internal plane
    dot += vect1[iDim] * r[iDim];

  if (dot >= 0) check++;

  /* --- Check second edge --- */

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    vect1[iDim] = T1[iDim] - T2[iDim];
    vect2[iDim] = T3[iDim] - T2[iDim];

    r[iDim] = Point[iDim] - T2[iDim];

    dot += vect2[iDim] * vect2[iDim];
  }
  dot = sqrt(dot);

  for (iDim = 0; iDim < nDim; iDim++) vect2[iDim] /= dot;

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * vect2[iDim];

  for (iDim = 0; iDim < nDim; iDim++) vect1[iDim] = T1[iDim] - (T2[iDim] + dot * vect2[iDim]);

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * r[iDim];

  if (dot >= 0) check++;

  /* --- Check third edge --- */

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) {
    vect1[iDim] = T2[iDim] - T3[iDim];
    vect2[iDim] = T1[iDim] - T3[iDim];

    r[iDim] = Point[iDim] - T3[iDim];

    dot += vect2[iDim] * vect2[iDim];
  }
  dot = sqrt(dot);

  for (iDim = 0; iDim < nDim; iDim++) vect2[iDim] /= dot;

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * vect2[iDim];

  for (iDim = 0; iDim < nDim; iDim++) vect1[iDim] = T2[iDim] - (T3[iDim] + dot * vect2[iDim]);

  dot = 0;
  for (iDim = 0; iDim < nDim; iDim++) dot += vect1[iDim] * r[iDim];

  if (dot >= 0) check++;

  return (check == 3);
}

}  // namespace SlidingMeshGeometry
