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

CSlidingMesh::CSlidingMesh(CGeometry**** geometry_container, const CConfig* const* config, unsigned int iZone,
                           unsigned int jZone)
    : CInterpolator(geometry_container, config, iZone, jZone) {
  SetTransferCoeff(geometry_container, config);
}

void CSlidingMesh::SetTransferCoeff(CGeometry**** geometry, const CConfig* const* config) {
  /* 0 - Variable declaration */

  /* --- General variables --- */

  bool check;

  unsigned short iDim;

  unsigned long ii, jj, *uptr;
  unsigned long vPoint;
  unsigned long iEdgeVisited, nEdgeVisited, iNodeVisited;
  unsigned long nAlreadyVisited, nToVisit, StartVisited;

  unsigned long *alreadyVisitedDonor, *ToVisit, *tmpVect;
  unsigned long *storeProc, *tmp_storeProc;

  su2double dTMP;
  su2double *Coeff_Vect, *tmp_Coeff_Vect;

  /* --- Geometrical variables --- */

  su2double *Coord_i, *Coord_j, dist, mindist, *Normal;
  su2double Area, Area_old, tmp_Area;
  su2double LineIntersectionLength, *Direction, length;

  /* --- Markers Variables --- */

  unsigned short iMarkerInt, nMarkerInt;

  unsigned long iVertex, nVertexTarget;

  int markDonor, markTarget;

  /* --- Target variables --- */

  unsigned long target_iPoint, jVertexTarget;
  unsigned long nEdges_target, nNode_target;

  su2vector<unsigned long> Target_nLinkedNodes;
  su2vector<unsigned long> Target_StartLinkedNodes;
  unsigned long* target_segment;
  su2vector<unsigned long> Target_LinkedNodes;
  su2vector<unsigned long> Target_GlobalPoint, Donor_GlobalPoint;

  su2double *target_iMidEdge_point, *target_jMidEdge_point, **target_element;
  su2activematrix TargetPoint_Coord;

  /* --- Donor variables --- */

  unsigned long donor_StartIndex, donor_forward_point, donor_backward_point, donor_iPoint, donor_OldiPoint;
  unsigned long nEdges_donor, nNode_donor, nGlobalVertex_Donor;

  unsigned long nDonorPoints, iDonor;
  unsigned long *Donor_Vect, *tmp_Donor_Vect;
  su2vector<unsigned long> Donor_nLinkedNodes;
  su2vector<unsigned long> Donor_StartLinkedNodes;
  su2vector<unsigned long> Donor_LinkedNodes;
  su2vector<unsigned long> Donor_Proc;

  su2double *donor_iMidEdge_point, *donor_jMidEdge_point;
  su2double** donor_element;
  su2activematrix DonorPoint_Coord;

  targetVertices.resize(config[targetZone]->GetnMarker_All());

  /* 1 - Variable pre-processing */

  const unsigned short nDim = donor_geometry->GetnDim();

  /*--- Setting up auxiliary vectors ---*/

  Donor_Vect = nullptr;
  Coeff_Vect = nullptr;
  storeProc = nullptr;

  tmp_Donor_Vect = nullptr;
  tmp_Coeff_Vect = nullptr;
  tmp_storeProc = nullptr;

  Normal = new su2double[nDim];
  Direction = new su2double[nDim];

  /* 2 - Find boundary tag between touching grids */

  /*--- Number of markers on the FSI interface ---*/
  nMarkerInt = (int)(config[donorZone]->GetMarker_n_ZoneInterface()) / 2;

  /*--- For the number of markers on the interface... ---*/
  for (iMarkerInt = 0; iMarkerInt < nMarkerInt; iMarkerInt++) {
    /*--- On the donor side: find the tag of the boundary sharing the interface ---*/
    markDonor = config[donorZone]->FindInterfaceMarker(iMarkerInt);

    /*--- On the target side: find the tag of the boundary sharing the interface ---*/
    markTarget = config[targetZone]->FindInterfaceMarker(iMarkerInt);

    /*--- Checks if the zone contains the interface, if not continue to the next step ---*/
    if (!CheckInterfaceBoundary(markDonor, markTarget)) continue;

    nVertexTarget = 0;
    if (markTarget != -1) nVertexTarget = target_geometry->GetnVertex(markTarget);

    /*
    3 -Reconstruct the boundaries from parallel partitioning
    */

    /*--- Target boundary ---*/
    ReconstructBoundary(targetZone, markTarget);

    nGlobalVertex_Target = nGlobalVertex;

    TargetPoint_Coord = Buffer_Receive_Coord;
    Target_GlobalPoint = Buffer_Receive_GlobalPoint;
    Target_nLinkedNodes = Buffer_Receive_nLinkedNodes;
    Target_StartLinkedNodes = Buffer_Receive_StartLinkedNodes;
    Target_LinkedNodes = Buffer_Receive_LinkedNodes;

    /*--- Donor boundary ---*/
    ReconstructBoundary(donorZone, markDonor);

    nGlobalVertex_Donor = nGlobalVertex;

    DonorPoint_Coord = Buffer_Receive_Coord;
    Donor_GlobalPoint = Buffer_Receive_GlobalPoint;
    Donor_nLinkedNodes = Buffer_Receive_nLinkedNodes;
    Donor_StartLinkedNodes = Buffer_Receive_StartLinkedNodes;
    Donor_LinkedNodes = Buffer_Receive_LinkedNodes;
    Donor_Proc = Buffer_Receive_Proc;

    /*--- Starts building the supermesh layer (2D or 3D) ---*/
    /* - For each target node, it first finds the closest donor point
     * - Then it creates the supermesh in the close proximity of the target point:
     * - Starting from the closest donor node, it expands the supermesh by including
     * donor elements neighboring the initial one, until the overall target area is fully covered.
     */
    if (nVertexTarget) targetVertices[markTarget].resize(nVertexTarget);

    if (nDim == 2) {
      target_iMidEdge_point = new su2double[nDim];
      target_jMidEdge_point = new su2double[nDim];

      donor_iMidEdge_point = new su2double[nDim];
      donor_jMidEdge_point = new su2double[nDim];

      /*--- Starts with supermesh reconstruction ---*/

      target_segment = new unsigned long[2];

      for (iVertex = 0; iVertex < nVertexTarget; iVertex++) {
        nDonorPoints = 0;

        /*--- Stores coordinates of the target node ---*/

        target_iPoint = target_geometry->vertex[markTarget][iVertex]->GetNode();

        if (target_geometry->nodes->GetDomain(target_iPoint)) {
          Coord_i = target_geometry->nodes->GetCoord(target_iPoint);

          /*--- Brute force to find the closest donor_node ---*/

          mindist = 1E6;
          donor_StartIndex = 0;

          for (donor_iPoint = 0; donor_iPoint < nGlobalVertex_Donor; donor_iPoint++) {
            Coord_j = DonorPoint_Coord[donor_iPoint];

            dist = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

            if (dist < mindist) {
              mindist = dist;
              donor_StartIndex = donor_iPoint;
            }

            if (dist == 0.0) {
              donor_StartIndex = donor_iPoint;
              break;
            }
          }

          donor_iPoint = donor_StartIndex;
          donor_OldiPoint = donor_iPoint;

          /*--- Contruct information regarding the target cell ---*/

          auto dPoint = target_geometry->nodes->GetGlobalIndex(target_iPoint);
          for (jVertexTarget = 0; jVertexTarget < nGlobalVertex_Target; jVertexTarget++)
            if (dPoint == Target_GlobalPoint[jVertexTarget]) break;

          if (Target_nLinkedNodes[jVertexTarget] == 1) {
            target_segment[0] = Target_LinkedNodes[Target_StartLinkedNodes[jVertexTarget]];
            target_segment[1] = jVertexTarget;
          } else {
            target_segment[0] = Target_LinkedNodes[Target_StartLinkedNodes[jVertexTarget]];
            target_segment[1] = Target_LinkedNodes[Target_StartLinkedNodes[jVertexTarget] + 1];
          }

          dTMP = 0;
          for (iDim = 0; iDim < nDim; iDim++) {
            target_iMidEdge_point[iDim] =
                (TargetPoint_Coord(target_segment[0], iDim) + target_geometry->nodes->GetCoord(target_iPoint, iDim)) /
                2.;
            target_jMidEdge_point[iDim] =
                (TargetPoint_Coord(target_segment[1], iDim) + target_geometry->nodes->GetCoord(target_iPoint, iDim)) /
                2.;

            Direction[iDim] = target_jMidEdge_point[iDim] - target_iMidEdge_point[iDim];
            dTMP += Direction[iDim] * Direction[iDim];
          }

          dTMP = sqrt(dTMP);
          for (iDim = 0; iDim < nDim; iDim++) Direction[iDim] /= dTMP;

          length = GeometryToolbox::Distance(nDim, target_iMidEdge_point, target_jMidEdge_point);

          check = false;

          /*--- Proceeds along the forward direction (depending on which connected boundary node is found first) ---*/

          while (!check) {
            /*--- Proceeds until the value of the intersection area is null ---*/

            if (Donor_nLinkedNodes[donor_iPoint] == 1) {
              donor_forward_point = Donor_LinkedNodes[Donor_StartLinkedNodes[donor_iPoint]];
              donor_backward_point = donor_iPoint;
            } else {
              uptr = &Donor_LinkedNodes[Donor_StartLinkedNodes[donor_iPoint]];

              if (donor_OldiPoint != uptr[0]) {
                donor_forward_point = uptr[0];
                donor_backward_point = uptr[1];
              } else {
                donor_forward_point = uptr[1];
                donor_backward_point = uptr[0];
              }
            }

            if (donor_iPoint >= nGlobalVertex_Donor) {
              check = true;
              continue;
            }

            for (iDim = 0; iDim < nDim; iDim++) {
              donor_iMidEdge_point[iDim] =
                  (DonorPoint_Coord(donor_forward_point, iDim) + DonorPoint_Coord(donor_iPoint, iDim)) / 2.;
              donor_jMidEdge_point[iDim] =
                  (DonorPoint_Coord(donor_backward_point, iDim) + DonorPoint_Coord(donor_iPoint, iDim)) / 2.;
            }

            LineIntersectionLength = SlidingMeshGeometry::ComputeLineIntersectionLength(
                nDim, target_iMidEdge_point, target_jMidEdge_point, donor_iMidEdge_point, donor_jMidEdge_point,
                Direction);

            if (LineIntersectionLength == 0.0) {
              check = true;
              continue;
            }

            /*--- In case the element intersects the target cell, update the auxiliary communication data structure
             * ---*/

            tmp_Coeff_Vect = new su2double[nDonorPoints + 1];
            tmp_Donor_Vect = new unsigned long[nDonorPoints + 1];
            tmp_storeProc = new unsigned long[nDonorPoints + 1];

            for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
              tmp_Donor_Vect[iDonor] = Donor_Vect[iDonor];
              tmp_Coeff_Vect[iDonor] = Coeff_Vect[iDonor];
              tmp_storeProc[iDonor] = storeProc[iDonor];
            }

            tmp_Donor_Vect[nDonorPoints] = donor_iPoint;
            tmp_Coeff_Vect[nDonorPoints] = LineIntersectionLength / length;
            tmp_storeProc[nDonorPoints] = Donor_Proc[donor_iPoint];

            delete[] Donor_Vect;
            delete[] Coeff_Vect;
            delete[] storeProc;

            Donor_Vect = tmp_Donor_Vect;
            Coeff_Vect = tmp_Coeff_Vect;
            storeProc = tmp_storeProc;

            donor_OldiPoint = donor_iPoint;
            donor_iPoint = donor_forward_point;

            nDonorPoints++;
          }

          if (Donor_nLinkedNodes[donor_StartIndex] == 2) {
            check = false;

            uptr = &Donor_LinkedNodes[Donor_StartLinkedNodes[donor_StartIndex]];

            donor_iPoint = uptr[1];
            donor_OldiPoint = donor_StartIndex;
          } else
            check = true;

          /*--- Proceeds along the backward direction (depending on which connected boundary node is found first) ---*/

          while (!check) {
            /*--- Proceeds until the value of the intersection length is null ---*/
            if (Donor_nLinkedNodes[donor_iPoint] == 1) {
              donor_forward_point = donor_OldiPoint;
              donor_backward_point = donor_iPoint;
            } else {
              uptr = &Donor_LinkedNodes[Donor_StartLinkedNodes[donor_iPoint]];

              if (donor_OldiPoint != uptr[0]) {
                donor_forward_point = uptr[0];
                donor_backward_point = uptr[1];
              } else {
                donor_forward_point = uptr[1];
                donor_backward_point = uptr[0];
              }
            }

            if (donor_iPoint >= nGlobalVertex_Donor) {
              check = true;
              continue;
            }

            for (iDim = 0; iDim < nDim; iDim++) {
              donor_iMidEdge_point[iDim] =
                  (DonorPoint_Coord(donor_forward_point, iDim) + DonorPoint_Coord(donor_iPoint, iDim)) / 2.;
              donor_jMidEdge_point[iDim] =
                  (DonorPoint_Coord(donor_backward_point, iDim) + DonorPoint_Coord(donor_iPoint, iDim)) / 2.;
            }

            LineIntersectionLength = SlidingMeshGeometry::ComputeLineIntersectionLength(
                nDim, target_iMidEdge_point, target_jMidEdge_point, donor_iMidEdge_point, donor_jMidEdge_point,
                Direction);

            if (LineIntersectionLength == 0.0) {
              check = true;
              continue;
            }

            /*--- In case the element intersects the target cell, update the auxiliary communication data structure
             * ---*/

            tmp_Coeff_Vect = new su2double[nDonorPoints + 1];
            tmp_Donor_Vect = new unsigned long[nDonorPoints + 1];
            tmp_storeProc = new unsigned long[nDonorPoints + 1];

            for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
              tmp_Donor_Vect[iDonor] = Donor_Vect[iDonor];
              tmp_Coeff_Vect[iDonor] = Coeff_Vect[iDonor];
              tmp_storeProc[iDonor] = storeProc[iDonor];
            }

            tmp_Coeff_Vect[nDonorPoints] = LineIntersectionLength / length;
            tmp_Donor_Vect[nDonorPoints] = donor_iPoint;
            tmp_storeProc[nDonorPoints] = Donor_Proc[donor_iPoint];

            delete[] Donor_Vect;
            delete[] Coeff_Vect;
            delete[] storeProc;

            Donor_Vect = tmp_Donor_Vect;
            Coeff_Vect = tmp_Coeff_Vect;
            storeProc = tmp_storeProc;

            donor_OldiPoint = donor_iPoint;
            donor_iPoint = donor_forward_point;

            nDonorPoints++;
          }

          /*--- Set the communication data structure and copy data from the auxiliary vectors ---*/

          targetVertices[markTarget][iVertex].resize(nDonorPoints);

          for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
            targetVertices[markTarget][iVertex].coefficient[iDonor] = Coeff_Vect[iDonor];
            targetVertices[markTarget][iVertex].globalPoint[iDonor] = Donor_GlobalPoint[Donor_Vect[iDonor]];
            targetVertices[markTarget][iVertex].processor[iDonor] = storeProc[iDonor];
          }
        }
      }

      delete[] target_segment;

      delete[] target_iMidEdge_point;
      delete[] target_jMidEdge_point;

      delete[] donor_iMidEdge_point;
      delete[] donor_jMidEdge_point;
    } else {
      /* --- 3D geometry, creates a superficial super-mesh --- */

      for (iVertex = 0; iVertex < nVertexTarget; iVertex++) {
        nDonorPoints = 0;

        /*--- Stores coordinates of the target node ---*/

        target_iPoint = target_geometry->vertex[markTarget][iVertex]->GetNode();

        if (!target_geometry->nodes->GetDomain(target_iPoint)) continue;

        Coord_i = target_geometry->nodes->GetCoord(target_iPoint);

        target_geometry->vertex[markTarget][iVertex]->GetNormal(Normal);

        /*--- The value of Area computed here includes also portion of boundary belonging to different marker ---*/
        Area = GeometryToolbox::Norm(nDim, Normal);

        for (iDim = 0; iDim < nDim; iDim++) Normal[iDim] /= Area;

        for (iDim = 0; iDim < nDim; iDim++) Coord_i[iDim] = target_geometry->nodes->GetCoord(target_iPoint, iDim);

        auto dPoint = target_geometry->nodes->GetGlobalIndex(target_iPoint);
        for (target_iPoint = 0; target_iPoint < nGlobalVertex_Target; target_iPoint++) {
          if (dPoint == Target_GlobalPoint[target_iPoint]) break;
        }

        /*--- Build local surface dual mesh for target element ---*/

        nEdges_target = Target_nLinkedNodes[target_iPoint];

        nNode_target = 2 * (nEdges_target + 1);

        target_element = new su2double*[nNode_target];
        for (ii = 0; ii < nNode_target; ii++) target_element[ii] = new su2double[nDim];

        nNode_target = Build_3D_surface_element(Target_LinkedNodes, Target_StartLinkedNodes, Target_nLinkedNodes,
                                                TargetPoint_Coord, target_iPoint, target_element);

        /*--- Brute force to find the closest donor_node ---*/

        mindist = 1E6;
        donor_StartIndex = 0;

        for (donor_iPoint = 0; donor_iPoint < nGlobalVertex_Donor; donor_iPoint++) {
          Coord_j = DonorPoint_Coord[donor_iPoint];

          dist = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

          if (dist < mindist) {
            mindist = dist;
            donor_StartIndex = donor_iPoint;
          }

          if (dist == 0.0) {
            donor_StartIndex = donor_iPoint;
            break;
          }
        }

        donor_iPoint = donor_StartIndex;

        nEdges_donor = Donor_nLinkedNodes[donor_iPoint];

        donor_element = new su2double*[2 * nEdges_donor + 2];
        for (ii = 0; ii < 2 * nEdges_donor + 2; ii++) donor_element[ii] = new su2double[nDim];

        nNode_donor = Build_3D_surface_element(Donor_LinkedNodes, Donor_StartLinkedNodes, Donor_nLinkedNodes,
                                               DonorPoint_Coord, donor_iPoint, donor_element);

        Area = 0;
        for (ii = 1; ii < nNode_target - 1; ii++) {
          for (jj = 1; jj < nNode_donor - 1; jj++) {
            Area += SlidingMeshGeometry::Compute_Triangle_Intersection(
                target_element[0], target_element[ii], target_element[ii + 1], donor_element[0], donor_element[jj],
                donor_element[jj + 1], Normal);
          }
        }

        for (ii = 0; ii < 2 * nEdges_donor + 2; ii++) delete[] donor_element[ii];
        delete[] donor_element;

        nDonorPoints = 1;

        /*--- In case the element intersect the target cell update the auxiliary communication data structure ---*/

        Coeff_Vect = new su2double[nDonorPoints];
        Donor_Vect = new unsigned long[nDonorPoints];
        storeProc = new unsigned long[nDonorPoints];

        Coeff_Vect[0] = Area;
        Donor_Vect[0] = donor_iPoint;
        storeProc[0] = Donor_Proc[donor_iPoint];

        alreadyVisitedDonor = new unsigned long[1];

        alreadyVisitedDonor[0] = donor_iPoint;
        nAlreadyVisited = 1;
        StartVisited = 0;

        Area_old = -1;

        while (Area > Area_old) {
          /*
           * - Starting from the closest donor_point, it expands the supermesh by a countour search pattern.
           * - The closest donor element becomes the core, at each iteration a new layer of elements around the core is
           * taken into account
           */

          Area_old = Area;

          ToVisit = nullptr;
          nToVisit = 0;

          for (iNodeVisited = StartVisited; iNodeVisited < nAlreadyVisited; iNodeVisited++) {
            vPoint = alreadyVisitedDonor[iNodeVisited];

            nEdgeVisited = Donor_nLinkedNodes[vPoint];

            for (iEdgeVisited = 0; iEdgeVisited < nEdgeVisited; iEdgeVisited++) {
              donor_iPoint = Donor_LinkedNodes[Donor_StartLinkedNodes[vPoint] + iEdgeVisited];

              /*--- Check if the node to visit is already listed in the data structure to avoid double visits ---*/

              check = false;

              for (jj = 0; jj < nAlreadyVisited; jj++) {
                if (donor_iPoint == alreadyVisitedDonor[jj]) {
                  check = true;
                  break;
                }
              }

              if (check == 0 && ToVisit != nullptr) {
                for (jj = 0; jj < nToVisit; jj++)
                  if (donor_iPoint == ToVisit[jj]) {
                    check = true;
                    break;
                  }
              }

              if (check == 0) {
                /*--- If the node was not already visited, visit it and list it into data structure ---*/

                tmpVect = new unsigned long[nToVisit + 1];

                for (jj = 0; jj < nToVisit; jj++) tmpVect[jj] = ToVisit[jj];
                tmpVect[nToVisit] = donor_iPoint;

                delete[] ToVisit;

                ToVisit = tmpVect;
                tmpVect = nullptr;

                nToVisit++;

                /*--- Find the value of the intersection area between the current donor element and the target element
                 * --- */

                nEdges_donor = Donor_nLinkedNodes[donor_iPoint];

                donor_element = new su2double*[2 * nEdges_donor + 2];
                for (ii = 0; ii < 2 * nEdges_donor + 2; ii++) donor_element[ii] = new su2double[nDim];

                nNode_donor = Build_3D_surface_element(Donor_LinkedNodes, Donor_StartLinkedNodes, Donor_nLinkedNodes,
                                                       DonorPoint_Coord, donor_iPoint, donor_element);

                tmp_Area = 0;
                for (ii = 1; ii < nNode_target - 1; ii++)
                  for (jj = 1; jj < nNode_donor - 1; jj++)
                    tmp_Area += SlidingMeshGeometry::Compute_Triangle_Intersection(
                        target_element[0], target_element[ii], target_element[ii + 1], donor_element[0],
                        donor_element[jj], donor_element[jj + 1], Normal);

                for (ii = 0; ii < 2 * nEdges_donor + 2; ii++) delete[] donor_element[ii];
                delete[] donor_element;

                /*--- In case the element intersect the target cell update the auxiliary communication data structure
                 * ---*/

                tmp_Coeff_Vect = new su2double[nDonorPoints + 1];
                tmp_Donor_Vect = new unsigned long[nDonorPoints + 1];
                tmp_storeProc = new unsigned long[nDonorPoints + 1];

                for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
                  tmp_Donor_Vect[iDonor] = Donor_Vect[iDonor];
                  tmp_Coeff_Vect[iDonor] = Coeff_Vect[iDonor];
                  tmp_storeProc[iDonor] = storeProc[iDonor];
                }

                tmp_Coeff_Vect[nDonorPoints] = tmp_Area;
                tmp_Donor_Vect[nDonorPoints] = donor_iPoint;
                tmp_storeProc[nDonorPoints] = Donor_Proc[donor_iPoint];

                delete[] Donor_Vect;
                delete[] Coeff_Vect;
                delete[] storeProc;

                Donor_Vect = tmp_Donor_Vect;
                Coeff_Vect = tmp_Coeff_Vect;
                storeProc = tmp_storeProc;

                tmp_Coeff_Vect = nullptr;
                tmp_Donor_Vect = nullptr;
                tmp_storeProc = nullptr;

                nDonorPoints++;

                Area += tmp_Area;
              }
            }
          }

          /*--- Update auxiliary data structure ---*/

          StartVisited = nAlreadyVisited;

          tmpVect = new unsigned long[nAlreadyVisited + nToVisit];

          for (jj = 0; jj < nAlreadyVisited; jj++) tmpVect[jj] = alreadyVisitedDonor[jj];

          for (jj = 0; jj < nToVisit; jj++) tmpVect[nAlreadyVisited + jj] = ToVisit[jj];

          delete[] alreadyVisitedDonor;

          alreadyVisitedDonor = tmpVect;

          nAlreadyVisited += nToVisit;

          delete[] ToVisit;
        }

        delete[] alreadyVisitedDonor;

        /*--- Set the communication data structure and copy data from the auxiliary vectors ---*/

        targetVertices[markTarget][iVertex].resize(nDonorPoints);

        for (iDonor = 0; iDonor < nDonorPoints; iDonor++) {
          targetVertices[markTarget][iVertex].coefficient[iDonor] = Coeff_Vect[iDonor] / Area;
          targetVertices[markTarget][iVertex].globalPoint[iDonor] = Donor_GlobalPoint[Donor_Vect[iDonor]];
          targetVertices[markTarget][iVertex].processor[iDonor] = storeProc[iDonor];
        }

        for (ii = 0; ii < 2 * nEdges_target + 2; ii++) delete[] target_element[ii];
        delete[] target_element;

        delete[] Donor_Vect;
        Donor_Vect = nullptr;
        delete[] Coeff_Vect;
        Coeff_Vect = nullptr;
        delete[] storeProc;
        storeProc = nullptr;
      }
    }
  }

  delete[] Normal;
  delete[] Direction;

  delete[] Donor_Vect;
  delete[] Coeff_Vect;
  delete[] storeProc;
}

int CSlidingMesh::Build_3D_surface_element(const su2vector<unsigned long>& map,
                                           const su2vector<unsigned long>& startIndex,
                                           const su2vector<unsigned long>& nNeighbor, su2activematrix const& coord,
                                           unsigned long centralNode, su2double** element) {
  /*--- Given a node "centralNode", this routines reconstruct the vertex centered
   *    surface element around the node and store it into "element" ---*/

  constexpr unsigned short nDim = 3;

  const unsigned long* OuterNodes;

  /* --- Store central node as element first point --- */

  for (unsigned short iDim = 0; iDim < nDim; iDim++) element[0][iDim] = coord(centralNode, iDim);

  unsigned long nOuterNodes = nNeighbor[centralNode];

  OuterNodes = &map[startIndex[centralNode]];

  // For each neighbor n of centralNode, store <=2 neighbors of centralNode that are neighbors of n.
  su2matrix<int> OuterNodesNeighbour(nOuterNodes, 2);
  OuterNodesNeighbour = -1;
  // Typically there are exactly 2 such neighbors, and all the neighbors of centralNode can be
  // arranged into a closed chain. However at 1D boundaries of 2D markers, the neighbors might
  // be an open chain, with the two ends having only 1 such neighbor.
  // StartNode is a node where we can start to iterate through the chain. I.e. it's any node in
  // case of a closed chain, or one of the two ends in case of an open chain.
  int StartNode = 0;
  for (unsigned long iNode = 0; iNode < nOuterNodes; iNode++) {
    int count = 0;  // number of neighboring outer nodes already found
    const unsigned long iPoint = OuterNodes[iNode];
    const unsigned long* ptr = &map[startIndex[iPoint]];

    for (unsigned long jNode = 0; jNode < nNeighbor[iPoint]; jNode++) {
      const unsigned long jPoint = ptr[jNode];
      for (unsigned long kNode = 0; kNode < nOuterNodes; kNode++) {
        if (jPoint == OuterNodes[kNode] && jPoint != centralNode) {
          OuterNodesNeighbour(iNode, count) = static_cast<int>(kNode);
          count++;
          break;
        }
      }
    }
    if (count == 1) StartNode = static_cast<int>(iNode);
  }

  /* --- Build element, starts from one outer node and loops along the external edges until the element is reconstructed
   * --- */

  int CurrentNode = StartNode;
  int NextNode = OuterNodesNeighbour(CurrentNode, 0);
  unsigned long iElementNode = 1;

  while (NextNode !=
         -1) {  // We finished iterating through the chain if it is an open chain and we reached the other end.

    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(OuterNodes[CurrentNode], iDim)) / 2.;

    iElementNode++;

    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] =
          (element[0][iDim] + coord[OuterNodes[CurrentNode]][iDim] + coord(OuterNodes[NextNode], iDim)) / 3.;
    iElementNode++;

    // "Place the next domino piece in the correct orientation."
    if (OuterNodesNeighbour(NextNode, 0) == CurrentNode) {
      CurrentNode = NextNode;
      NextNode = OuterNodesNeighbour(NextNode, 1);
    } else {
      CurrentNode = NextNode;
      NextNode = OuterNodesNeighbour(NextNode, 0);
    }

    // We finished iterating through the chain if it is closed and we reached the beginning again.
    if (CurrentNode == StartNode) break;
  }

  if (CurrentNode ==
      StartNode) {  // This is a closed element, so add again element 1 to the end of the structure, useful later
    for (unsigned short iDim = 0; iDim < nDim; iDim++) element[iElementNode][iDim] = element[1][iDim];
    iElementNode++;
  } else {
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(OuterNodes[CurrentNode], iDim)) / 2.;
    iElementNode++;
  }

  return static_cast<int>(iElementNode);
}
