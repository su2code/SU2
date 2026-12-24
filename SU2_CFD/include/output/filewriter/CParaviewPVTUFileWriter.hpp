/*!
 * \file CParaviewPVTUFileWriter.hpp
 * \brief Headers of the Paraview parallel XML file writer (.pvtu and one .vtu piece per rank).
 * \author A. Rausa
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

#include <cstdint>

#include "CFileWriter.hpp"

/*!
 * \class CParaviewPVTUFileWriter
 * \brief Writes the data as a Paraview parallel unstructured grid: a .pvtu file that lists one .vtu
 *        piece per rank. Each rank writes its own piece, which ParaView can read in parallel.
 */
class CParaviewPVTUFileWriter final : public CFileWriter {
 private:
  /*!
   * \brief True to write the coordinates and fields in double precision instead of single.
   */
  const bool doublePrecision;

  /*!
   * \brief Points of the piece of this rank and where their data is.
   */
  struct PiecePoints {
    vector<unsigned long> globalIndex;  /*!< \brief Global indices of the points, sorted. */
    vector<unsigned long> source;       /*!< \brief Local index in the unsorted data of the sorter if smaller than
                                             nLocal, otherwise nLocal plus the position in externalData. */
    unsigned long nLocal = 0;           /*!< \brief Number of points of this rank in the unsorted data. */
    unsigned long nExternal = 0;        /*!< \brief Number of points whose data comes from other ranks. */
    vector<passivedouble> externalData; /*!< \brief Data of the external points, field by field. */
  };

  /*!
   * \brief Find the points used by the elements of this rank. The data of the points of this rank stays in the sorter,
   *        only the data of the other points is requested from the ranks that own them after sorting.
   */
  PiecePoints CollectPoints() const;

  /*!
   * \brief Write the piece of this rank.
   * \param[in] val_filename - Name of the piece file.
   * \param[in] points - Points of the piece.
   * \returns True if the piece was written and closed without errors.
   */
  bool WritePiece(const string& val_filename, const PiecePoints& points);

  /*!
   * \brief Write the .pvtu file that lists the pieces, only the master node writes it.
   * \param[in] val_filename - Name of the .pvtu file.
   * \param[in] pieceNames - Names of the pieces, relative to the .pvtu file.
   * \returns True if the file was written and closed without errors, always true on the other ranks.
   */
  bool WriteIndexFile(const string& val_filename, const vector<string>& pieceNames);

 public:
  /*!
   * \brief File extension
   */
  const static string fileExt;

  /*!
   * \brief Construct a file writer using field names and the data sorter.
   * \param[in] valDataSorter - The parallel sorted data to write.
   * \param[in] valDoublePrecision - Write the coordinates and fields in double precision.
   */
  CParaviewPVTUFileWriter(CParallelDataSorter* valDataSorter, bool valDoublePrecision = false);

  /*!
   * \brief Write sorted data to the .pvtu file and its pieces.
   * \param[in] val_filename - The name of the file.
   */
  void WriteData(string val_filename) override;
};
