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
  su2vector<unsigned long> Target_nLinkedEdges;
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
  su2vector<unsigned long> Donor_nLinkedEdges;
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
    Target_nLinkedEdges = Buffer_Receive_nLinkedEdges;
    Target_StartLinkedNodes = Buffer_Receive_StartLinkedNodes;
    Target_LinkedNodes = Buffer_Receive_LinkedNodes;

    /*--- Donor boundary ---*/
    ReconstructBoundary(donorZone, markDonor);

    nGlobalVertex_Donor = nGlobalVertex;

    DonorPoint_Coord = Buffer_Receive_Coord;
    Donor_GlobalPoint = Buffer_Receive_GlobalPoint;
    Donor_nLinkedNodes = Buffer_Receive_nLinkedNodes;
    Donor_nLinkedEdges = Buffer_Receive_nLinkedEdges;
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

            LineIntersectionLength =
                ComputeLineIntersectionLength(nDim, target_iMidEdge_point, target_jMidEdge_point, donor_iMidEdge_point,
                                              donor_jMidEdge_point, Direction);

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

            LineIntersectionLength =
                ComputeLineIntersectionLength(nDim, target_iMidEdge_point, target_jMidEdge_point, donor_iMidEdge_point,
                                              donor_jMidEdge_point, Direction);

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

        nEdges_target = Target_nLinkedEdges[target_iPoint];

        nNode_target = 2 * (nEdges_target + 1);

        target_element = new su2double*[nNode_target];
        for (ii = 0; ii < nNode_target; ii++) target_element[ii] = new su2double[nDim];

        nNode_target = Build_3D_surface_element(Target_LinkedNodes, Target_StartLinkedNodes, Target_nLinkedNodes,
                                                Target_nLinkedEdges, TargetPoint_Coord, target_iPoint, target_element);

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

        nEdges_donor = Donor_nLinkedEdges[donor_iPoint];

        donor_element = new su2double*[2 * nEdges_donor + 2];
        for (ii = 0; ii < 2 * nEdges_donor + 2; ii++) donor_element[ii] = new su2double[nDim];

        nNode_donor = Build_3D_surface_element(Donor_LinkedNodes, Donor_StartLinkedNodes, Donor_nLinkedNodes,
                                               Donor_nLinkedEdges, DonorPoint_Coord, donor_iPoint, donor_element);

        Area = 0;
        for (ii = 1; ii < nNode_target - 1; ii++) {
          for (jj = 1; jj < nNode_donor - 1; jj++) {
            Area += Compute_Triangle_Intersection(target_element[0], target_element[ii], target_element[ii + 1],
                                                  donor_element[0], donor_element[jj], donor_element[jj + 1], Normal);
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

        /*--- Radius of the target element: the largest distance from the node to a corner. A donor element can only
         *    overlap it if the distance between the two nodes is at most the sum of the two radii. ---*/
        su2double targetRadius = 0.0;
        for (ii = 1; ii < nNode_target; ii++)
          targetRadius = max(targetRadius, GeometryToolbox::Distance(nDim, target_element[0], target_element[ii]));
        bool closeDonor = true;

        /*--- Expand while the overlap grows, and also while no overlap was found yet and the last layer added donors
         *    close enough to overlap: near walls the closest donor node can be several thin cells away from the
         *    overlapping ones. ---*/
        while (Area > Area_old || (Area == 0.0 && closeDonor)) {
          /*
           * - Starting from the closest donor_point, it expands the supermesh by a countour search pattern.
           * - The closest donor element becomes the core, at each iteration a new layer of elements around the core is
           * taken into account
           */

          Area_old = Area;
          closeDonor = false;

          ToVisit = nullptr;
          nToVisit = 0;

          for (iNodeVisited = StartVisited; iNodeVisited < nAlreadyVisited; iNodeVisited++) {
            vPoint = alreadyVisitedDonor[iNodeVisited];

            nEdgeVisited = Donor_nLinkedEdges[vPoint];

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

                nEdges_donor = Donor_nLinkedEdges[donor_iPoint];

                donor_element = new su2double*[2 * nEdges_donor + 2];
                for (ii = 0; ii < 2 * nEdges_donor + 2; ii++) donor_element[ii] = new su2double[nDim];

                nNode_donor =
                    Build_3D_surface_element(Donor_LinkedNodes, Donor_StartLinkedNodes, Donor_nLinkedNodes,
                                             Donor_nLinkedEdges, DonorPoint_Coord, donor_iPoint, donor_element);

                su2double donorRadius = 0.0;
                for (jj = 1; jj < nNode_donor; jj++)
                  donorRadius = max(donorRadius, GeometryToolbox::Distance(nDim, donor_element[0], donor_element[jj]));
                if (GeometryToolbox::Distance(nDim, target_element[0], donor_element[0]) <= targetRadius + donorRadius)
                  closeDonor = true;

                tmp_Area = 0;
                for (ii = 1; ii < nNode_target - 1; ii++)
                  for (jj = 1; jj < nNode_donor - 1; jj++)
                    tmp_Area += Compute_Triangle_Intersection(target_element[0], target_element[ii],
                                                              target_element[ii + 1], donor_element[0],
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

        /*--- No donor element overlaps the target element: use the closest donor node. ---*/
        if (Area == 0.0) {
          nDonorPoints = 1;
          Coeff_Vect[0] = 1.0;
          Area = 1.0;
        }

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
                                           const su2vector<unsigned long>& nNeighbor,
                                           const su2vector<unsigned long>& nEdge, su2activematrix const& coord,
                                           unsigned long centralNode, su2double** element) {
  /*--- Given a node "centralNode", this routines reconstruct the vertex centered
   *    surface element around the node and store it into "element" ---*/

  constexpr unsigned short nDim = 3;

  /* --- Store central node as element first point --- */

  for (unsigned short iDim = 0; iDim < nDim; iDim++) element[0][iDim] = coord(centralNode, iDim);

  /*--- The linked nodes of a vertex are its edge neighbors (the outer nodes), followed by 3 nodes per surface element
   *    of the vertex: its previous, opposite and next corner, with the vertex itself as the opposite corner of a
   *    triangle (see ReconstructBoundary). ---*/
  const unsigned long nOuterNodes = nEdge[centralNode];
  const unsigned long nElems = (nNeighbor[centralNode] - nOuterNodes) / 3;

  const unsigned long* OuterNodes = &map[startIndex[centralNode]];
  const unsigned long* ElemCorners = OuterNodes + nOuterNodes;

  if (nOuterNodes == 0) SU2_MPI::Error("Sliding mesh: a vertex of the interface has no neighbors.", CURRENT_FUNCTION);

  // For each neighbor n of centralNode, store <=2 neighbors of centralNode that share a surface element with
  // centralNode and n: the previous and next corner of a triangle or quadrilateral of centralNode (the opposite corner
  // of a quadrilateral is stored in OuterNodesDiagonal, -1 for a triangle).
  su2matrix<int> OuterNodesNeighbour(nOuterNodes, 2);
  su2matrix<long> OuterNodesDiagonal(nOuterNodes, 2);
  OuterNodesNeighbour = -1;
  OuterNodesDiagonal = -1;
  su2vector<int> nLinks(nOuterNodes);
  nLinks = 0;

  auto Link = [&](unsigned long iNode, unsigned long kNode, long diagonal) {
    if (nLinks[iNode] == 2)
      SU2_MPI::Error("Sliding mesh: a neighbor of an interface vertex shares more than two surface elements with it.",
                     CURRENT_FUNCTION);
    OuterNodesNeighbour(iNode, nLinks[iNode]) = static_cast<int>(kNode);
    OuterNodesDiagonal(iNode, nLinks[iNode]) = diagonal;
    nLinks[iNode]++;
  };

  /*--- Triangles: two edge neighbors of centralNode that are edge neighbors of each other are linked only if they
   *    are the previous and next corner of a triangle of centralNode (they can also be joined by an edge that is not
   *    a side of such a triangle, e.g. next to a vertex with 3 neighbors). Taking the pairs in this order keeps the
   *    order of the element points. ---*/
  auto IsTriangle = [&](unsigned long iPoint, unsigned long jPoint) {
    for (unsigned long iElem = 0; iElem < nElems; iElem++) {
      const unsigned long* corners = ElemCorners + 3 * iElem;
      if (corners[1] != centralNode) continue;
      if ((corners[0] == iPoint && corners[2] == jPoint) || (corners[0] == jPoint && corners[2] == iPoint)) return true;
    }
    return false;
  };
  for (unsigned long iNode = 0; iNode < nOuterNodes; iNode++) {
    const unsigned long iPoint = OuterNodes[iNode];
    const unsigned long* ptr = &map[startIndex[iPoint]];

    for (unsigned long jNode = 0; jNode < nEdge[iPoint]; jNode++) {
      const unsigned long jPoint = ptr[jNode];
      for (unsigned long kNode = 0; kNode < nOuterNodes; kNode++) {
        if (jPoint == OuterNodes[kNode] && jPoint != centralNode) {
          if (IsTriangle(iPoint, jPoint)) Link(iNode, kNode, -1);
          break;
        }
      }
    }
  }

  /*--- Quadrilaterals: the previous and the next corner, linked through the opposite corner. ---*/
  auto FindOuterNode = [&](unsigned long iPoint) {
    for (unsigned long kNode = 0; kNode < nOuterNodes; kNode++)
      if (OuterNodes[kNode] == iPoint) return kNode;
    SU2_MPI::Error("Sliding mesh: a corner of a surface element is not a neighbor of its vertex.", CURRENT_FUNCTION);
    return nOuterNodes;
  };
  for (unsigned long iElem = 0; iElem < nElems; iElem++) {
    const unsigned long* corners = ElemCorners + 3 * iElem;
    if (corners[1] == centralNode) continue;
    const auto prevNode = FindOuterNode(corners[0]);
    const auto nextNode = FindOuterNode(corners[2]);
    Link(prevNode, nextNode, static_cast<long>(corners[1]));
    Link(nextNode, prevNode, static_cast<long>(corners[1]));
  }

  // Typically there are exactly 2 such neighbors, and all the neighbors of centralNode can be
  // arranged into a closed chain. However at 1D boundaries of 2D markers, the neighbors might
  // be an open chain, with the two ends having only 1 such neighbor.
  // StartNode is a node where we can start to iterate through the chain. I.e. it's any node in
  // case of a closed chain, or one of the two ends in case of an open chain.
  int StartNode = 0;
  for (unsigned long iNode = 0; iNode < nOuterNodes; iNode++) {
    if (nLinks[iNode] == 0)
      SU2_MPI::Error("Sliding mesh: a neighbor of an interface vertex shares no surface element with it.",
                     CURRENT_FUNCTION);
    if (nLinks[iNode] == 1) StartNode = static_cast<int>(iNode);
  }

  /* --- Build element, starts from one outer node and loops along the external edges until the element is reconstructed
   * --- */

  int CurrentNode = StartNode;
  int NextNode = OuterNodesNeighbour(CurrentNode, 0);
  long Diagonal = OuterNodesDiagonal(CurrentNode, 0);
  unsigned long iElementNode = 1;
  unsigned long nSteps = 0;

  while (NextNode !=
         -1) {  // We finished iterating through the chain if it is an open chain and we reached the other end.

    /*--- The element has room for 2 points per neighbor; a longer walk means the chain is not a single one. ---*/
    if (++nSteps > nOuterNodes)
      SU2_MPI::Error("Sliding mesh: the neighbors of an interface vertex do not form a single chain.",
                     CURRENT_FUNCTION);

    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      element[iElementNode][iDim] = (element[0][iDim] + coord(OuterNodes[CurrentNode], iDim)) / 2.;

    iElementNode++;

    /*--- Centroid of the triangle or quadrilateral between the current and the next outer node. ---*/
    if (Diagonal < 0) {
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        element[iElementNode][iDim] =
            (element[0][iDim] + coord[OuterNodes[CurrentNode]][iDim] + coord(OuterNodes[NextNode], iDim)) / 3.;
    } else {
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        element[iElementNode][iDim] = (element[0][iDim] + coord(OuterNodes[CurrentNode], iDim) + coord(Diagonal, iDim) +
                                       coord(OuterNodes[NextNode], iDim)) /
                                      4.;
    }
    iElementNode++;

    // "Place the next domino piece in the correct orientation": leave the next node through its other surface element.
    const bool cameFromFirst =
        OuterNodesNeighbour(NextNode, 0) == CurrentNode && OuterNodesDiagonal(NextNode, 0) == Diagonal;
    CurrentNode = NextNode;
    NextNode = OuterNodesNeighbour(CurrentNode, cameFromFirst ? 1 : 0);
    Diagonal = OuterNodesDiagonal(CurrentNode, cameFromFirst ? 1 : 0);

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

su2double CSlidingMesh::ComputeLineIntersectionLength(unsigned short nDim, const su2double* A1, const su2double* A2,
                                                      const su2double* B1, const su2double* B2,
                                                      const su2double* Direction) {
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

su2double CSlidingMesh::Compute_Triangle_Intersection(const su2double* A1, const su2double* A2, const su2double* A3,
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

su2double CSlidingMesh::ComputeIntersectionArea(const su2double* P1, const su2double* P2, const su2double* P3,
                                                const su2double* Q1, const su2double* Q2, const su2double* Q3) {
  /*--- Sutherland-Hodgman clipping: triangle P is clipped by the three edges of triangle Q. Both are convex, so the
   *    result is the convex intersection polygon; its area follows from the shoelace formula. The clipping edges are
   *    taken counter-clockwise, so a point is on the inner side of an edge when its signed area is not negative. ---*/

  auto SignedArea = [](const su2double* A, const su2double* B, const su2double* C) -> su2double {
    return (B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0]);
  };

  /*--- Coordinates relative to P1, so that round-off scales with the size of the triangles, not with their distance
   *    from the origin. ---*/
  const su2double q[3][2] = {
      {Q1[0] - P1[0], Q1[1] - P1[1]}, {Q2[0] - P1[0], Q2[1] - P1[1]}, {Q3[0] - P1[0], Q3[1] - P1[1]}};
  const su2double p[3][2] = {{0.0, 0.0}, {P2[0] - P1[0], P2[1] - P1[1]}, {P3[0] - P1[0], P3[1] - P1[1]}};

  const su2double areaQ = SignedArea(q[0], q[1], q[2]);
  if (areaQ == 0.0 || SignedArea(p[0], p[1], p[2]) == 0.0) return 0.0;

  const su2double* Q[3] = {q[0], q[1], q[2]};
  if (areaQ < 0.0) std::swap(Q[1], Q[2]);

  /*--- A triangle clipped by 3 half-planes has at most 6 vertices; since each pass can at most double the number of
   *    points, the buffers also hold the worst case that round-off could produce near degenerate configurations. ---*/
  constexpr unsigned short nMaxPoints = 24;
  su2double polygon[nMaxPoints][2] = {{p[0][0], p[0][1]}, {p[1][0], p[1][1]}, {p[2][0], p[2][1]}};
  su2double clipped[nMaxPoints][2];
  unsigned short nPoints = 3;

  for (unsigned short iEdge = 0; iEdge < 3 && nPoints > 0; iEdge++) {
    const su2double* A = Q[iEdge];
    const su2double* B = Q[(iEdge + 1) % 3];
    unsigned short nClipped = 0;

    for (unsigned short iPoint = 0; iPoint < nPoints; iPoint++) {
      const su2double* S = polygon[iPoint];
      const su2double* E = polygon[(iPoint + 1) % nPoints];
      const su2double sideS = SignedArea(A, B, S);
      const su2double sideE = SignedArea(A, B, E);

      if (sideS >= 0.0) {
        clipped[nClipped][0] = S[0];
        clipped[nClipped][1] = S[1];
        nClipped++;
      }
      if ((sideS >= 0.0) != (sideE >= 0.0)) {
        const su2double t = sideS / (sideS - sideE);
        clipped[nClipped][0] = S[0] + t * (E[0] - S[0]);
        clipped[nClipped][1] = S[1] + t * (E[1] - S[1]);
        nClipped++;
      }
    }

    nPoints = nClipped;
    for (unsigned short iPoint = 0; iPoint < nPoints; iPoint++) {
      polygon[iPoint][0] = clipped[iPoint][0];
      polygon[iPoint][1] = clipped[iPoint][1];
    }
  }

  /*--- Shoelace formula, relative to the first point to avoid cancellation far from the origin. ---*/
  su2double Area = 0.0;
  for (unsigned short iPoint = 1; iPoint + 1 < nPoints; iPoint++) {
    Area += SignedArea(polygon[0], polygon[iPoint], polygon[iPoint + 1]);
  }

  return fabs(Area) / 2;
}
