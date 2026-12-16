/*!
 * \file CCGNSMeshReaderBase.hpp
 * \brief Header file for the class CCGNSMeshReaderBase.
 *        The implementations are in the <i>CCGNSMeshReaderBase.cpp</i> file.
 * \author T. Economon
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

#ifdef HAVE_CGNS
#include "cgnslib.h"
#endif

#include <set>

#include "CMeshReaderBase.hpp"

/*!
 * \class CCGNSMeshReaderBase
 * \brief Base class for the reading of a CGNS zone.
 * \author: T. Economon
 */
class CCGNSMeshReaderBase : public CMeshReaderBase {
 protected:
#ifdef HAVE_CGNS
  int cgnsFileID;         /*!< \brief CGNS file identifier. */
  const int cgnsBase = 1; /*!< \brief CGNS database index (the CGNS reader currently assumes a single database). */
  const int cgnsZone = 1; /*!< \brief CGNS zone index (and 1 zone in that database). */

  int nSections; /*!< \brief Total number of sections in the CGNS file. */

  vector<bool> isInterior; /*!< \brief Vector of booleans to store whether each section in the CGNS file is an interior
                              or boundary section. */
  vector<unsigned long>
      nElems; /*!< \brief Vector containing the local number of elements found within each CGNS section. */
  vector<unsigned long> elemOffset;    /*!< \brief Global ID offset for each interior section (i.e., the total number of
                                          global elements that came before it). */
  vector<vector<cgsize_t> > connElems; /*!< \brief Vector containing the local element connectivity found within each
                                          CGNS section. First index is the section, second contains the connectivity in
                                          format [globalID VTK n1 n2 n3 n4 n5 n6 n7 n8] for each element. */
  vector<vector<char> > sectionNames;  /*!< \brief Vector for storing the names of each boundary section (marker). */
  vector<cgsize_t> sectionStart;       /*!< \brief First element index of each CGNS section. */
  vector<cgsize_t> sectionEnd;         /*!< \brief Last element index of each CGNS section. */
  vector<int> markerOfSection;         /*!< \brief Marker index of each boundary section, -1 for interior sections.
                                          Several sections can belong to one marker, e.g. one with triangles and one
                                          with quadrilaterals. */

  /*!
   * \brief Open the CGNS file and checks for errors.
   * \param[in] val_filename - string name of the CGNS file to be read.
   */
  void OpenCGNSFile(const string& val_filename);

  /*!
   * \brief Reads all CGNS database metadata and checks for errors.
   */
  void ReadCGNSDatabaseMetadata();

  /*!
   * \brief Reads all CGNS zone metadata and checks for errors.
   */
  void ReadCGNSZoneMetadata();

  /*!
   * \brief Reads the grid points from a CGNS zone into linear partitions across all ranks.
   */
  void ReadCGNSPointCoordinates();

  /*!
   * \brief Reads the metadata for each CGNS section in a zone and collect information, including the size and whether
   * it is an interior or boundary section.
   */
  void ReadCGNSSectionMetadata();

  /*!
   * \brief Set the names of the markers and the marker of each boundary section, sections with the same name form one
   * marker. The option CGNS_MARKER_NAMES selects the source of the names. A section that is not fully covered by
   * boundary conditions with one name is named after the section.
   */
  void SetCGNSMarkers();

  /*!
   * \brief Get the names that the boundary conditions of the zone (ZoneBC) give to the boundary sections. Only called
   * by the master node.
   *
   * \param[in,out] names - Name of each section, changed for the sections that the boundary conditions name.
   * \param[out] bocos - Names of the boundary conditions that name each section, empty if the section keeps its name.
   */
  void ReadCGNSBoundaryConditionNames(vector<string>& names, vector<set<string> >& bocos) const;

  /*!
   * \brief Get the VTK type and string name for a CGNS element type.
   * \param[in] val_elem_type - CGNS element type.
   * \param[out] val_vtk_type - VTK type identifier index.
   * \returns String containing the name of the element type.
   */
  string GetCGNSElementType(ElementType_t val_elem_type, int& val_vtk_type);
#endif

 public:
  /*!
   * \brief Constructor of the CCGNSMeshReaderBase class.
   */
  CCGNSMeshReaderBase(const CConfig* val_config, unsigned short val_iZone, unsigned short val_nZone);

  /*!
   * \brief Destructor of the CCGNSMeshReaderBase class.
   */
  virtual ~CCGNSMeshReaderBase(void) override;
};
