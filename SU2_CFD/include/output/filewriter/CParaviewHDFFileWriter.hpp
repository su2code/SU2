/*!
 * \file CParaviewHDFFileWriter.hpp
 * \brief Headers for the Paraview HDF5 (VTKHDF) time series writer class.
 * \author N. Beishuizen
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

#include <functional>

#include "CFileWriter.hpp"

/*!
 * \class CParaviewHDFFileWriter
 * \brief Writes a time series that Paraview opens through one master file holding the mesh and the list of time steps.
 *        The fields of each time step are in a file of their own, which the master file refers to.
 */
class CParaviewHDFFileWriter final : public CFileWriter {
 public:
  /*!
   * \brief Description of the time step to write and of the series it belongs to.
   */
  struct TimeSeries {
    string masterName;                         /*!< \brief Name of the master file without extension. */
    std::function<string(long long)> stepName; /*!< \brief Name of the file of a time iteration, without extension. */
    long long timeIter = 0;                    /*!< \brief Current time iteration. */
    long long startIter = 0;                   /*!< \brief First time iteration of this run. */
    long long interval = 1;                    /*!< \brief Expected number of iterations between outputs. */
    passivedouble time = 0.0;                  /*!< \brief Current physical time. */
    passivedouble timeStep = 0.0;              /*!< \brief Physical time step. */
    bool firstWrite = true;                    /*!< \brief True for the first time step written by this run. */
    bool restart = false;                      /*!< \brief True to continue the series of a previous run. */
  };

  /*!
   * \brief File extensions of the files with the fields of one time step, and of the master file.
   */
  const static string fileExt, masterExt;

  /*!
   * \brief Construct a file writer using the data sorter and the description of the time series.
   * \param[in] valDataSorter - The parallel sorted data to write.
   * \param[in] valSeries - The time step and the series it belongs to.
   * \param[in] valDoublePrecision - True to write the coordinates and fields in double precision.
   */
  CParaviewHDFFileWriter(CParallelDataSorter* valDataSorter, TimeSeries valSeries, bool valDoublePrecision = false);

  /*!
   * \brief Write the fields of the time step to their own file and add the time step to the master file.
   * \param[in] val_filename - The name of the file of the time step, without extension.
   */
  void WriteData(string val_filename) override;

 private:
  /*!
   * \brief A field as written to file, with its vector or tensor components grouped.
   */
  struct Field {
    string name;               /*!< \brief Name without the suffix of the component. */
    FieldKind kind;            /*!< \brief Scalar, vector or tensor. */
    unsigned long firstVar;    /*!< \brief Index of the first component in the data sorter. */
    unsigned long nComponents; /*!< \brief Number of components in the file. */
  };

  const TimeSeries series;    /*!< \brief The time step and the series it belongs to. */
  const bool doublePrecision; /*!< \brief True to write the coordinates and fields in double precision. */
  vector<Field> fields;       /*!< \brief The fields to write. */

#ifdef HAVE_CGNS
  /*!
   * \brief Get the part of a field owned by this rank, with 3 components for vectors and 6 for symmetric tensors.
   */
  vector<passivedouble> GetFieldData(const Field& field) const;

  /*!
   * \brief Get the coordinates of the points owned by this rank, with 3 components.
   */
  vector<passivedouble> GetCoordinates() const;

  /*!
   * \brief Get a text that identifies the fields and their precision.
   */
  string GetFieldSignature() const;

  /*!
   * \brief Write the fields of the time step.
   * \param[in] filename - Name of the file with its extension.
   */
  void WriteStepFile(const string& filename) const;

  /*!
   * \brief Create the master file with the mesh and an empty list of time steps.
   * \param[in] filename - Name of the file with its extension.
   */
  void WriteMesh(const string& filename) const;

  /*!
   * \brief Check if an existing master file has the mesh and the fields of this run.
   * \param[in] filename - Name of the file with its extension.
   */
  bool CanContinue(const string& filename) const;

  /*!
   * \brief Add the time step to the master file. Only called by the master rank.
   * \param[in] filename - Name of the file with its extension.
   */
  void AddTimeStep(const string& filename) const;
#endif
};
