/*!
 * \file restart_average_toolbox.hpp
 * \brief Read and write the running averages of the volume output (e.g. the TIME_AVERAGE group) and
 *        their number of samples in a binary companion file of the restart, so that the averages
 *        continue across restarts instead of starting from zero.
 * \author A. Passariello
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
#include <fstream>
#include <functional>
#include <string>
#include <vector>
#include "../basic_types/datatype_structure.hpp"
#include "../geometry/CGeometry.hpp"
#include "../parallelization/mpi_structure.hpp"

namespace RestartAverageToolbox {
/// \addtogroup RestartAverageToolbox
/// @{

/*!
 * \brief Binary layout written by WriteMeanFields and read by ReadMeanFields:
 *        uint64 nSamples;
 *        uint64 nFields;
 *        nFields times: uint64 nameLength; char name[nameLength];
 *        once per point (any order): uint64 globalPointIndex; passivedouble value[nFields];
 *        Values are written as passivedouble, as in the native SU2 restart files. The file is not
 *        portable across endianness or floating point precision.
 */

/*!
 * \brief Write named per-point fields to a binary file, one record per owned point keyed by its global
 *        index. The ranks write their points in turn, as CSU2FileWriter does for the native restart.
 * \param[in] filename - Name of the file, overwritten if it exists.
 * \param[in] geometry - Geometry, for the global point indices.
 * \param[in] nPointDomain - Number of points owned by this rank.
 * \param[in] fieldNames - Names of the fields, in row order.
 * \param[in] nSamples - Number of samples accumulated in the averages.
 * \param[in] fillRow - Fills the row (fieldNames.size() values) of a local point.
 */
inline void WriteMeanFields(const std::string& filename, const CGeometry* geometry, unsigned long nPointDomain,
                            const std::vector<std::string>& fieldNames, unsigned long nSamples,
                            const std::function<void(unsigned long, su2double*)>& fillRow) {
  const int rank = SU2_MPI::GetRank();
  const int size = SU2_MPI::GetSize();
  const auto nFields = fieldNames.size();

  if (rank == 0) {
    std::ofstream file(filename, std::ios::binary | std::ios::trunc);
    const uint64_t nSamples64 = nSamples;
    file.write(reinterpret_cast<const char*>(&nSamples64), sizeof(nSamples64));
    const uint64_t nFields64 = nFields;
    file.write(reinterpret_cast<const char*>(&nFields64), sizeof(nFields64));
    for (const auto& name : fieldNames) {
      const uint64_t nameLength = name.size();
      file.write(reinterpret_cast<const char*>(&nameLength), sizeof(nameLength));
      file.write(name.data(), nameLength);
    }
  }

  for (int iProcessor = 0; iProcessor < size; iProcessor++) {
    if (rank == iProcessor) {
      std::ofstream file(filename, std::ios::binary | std::ios::app);
      std::vector<su2double> row(nFields, 0.0);
      std::vector<passivedouble> passiveRow(nFields);
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        fillRow(iPoint, row.data());
        const uint64_t globalIndex = geometry->nodes->GetGlobalIndex(iPoint);
        file.write(reinterpret_cast<const char*>(&globalIndex), sizeof(globalIndex));
        for (size_t iVar = 0; iVar < nFields; iVar++) passiveRow[iVar] = SU2_TYPE::GetValue(row[iVar]);
        file.write(reinterpret_cast<const char*>(passiveRow.data()), nFields * sizeof(passivedouble));
      }
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());
  }
}

/*!
 * \brief Read a file written by WriteMeanFields, if it exists, and pass the values of the points owned
 *        by this rank to a callback. Every rank reads the whole file and keeps its own points; this is
 *        simple and done once at startup.
 * \param[in] filename - Name of the file.
 * \param[in] geometry - Geometry, to map the global point indices to local ones.
 * \param[out] outNSamples - Number of samples accumulated in the averages, from the file header.
 * \param[in] applyRow - Called with (local point index, field name, value) for the owned points.
 * \param[out] outFieldNames - If not null, the field names stored in the file, in file order.
 * \return true if the file was found and read, false if it does not exist.
 */
inline bool ReadMeanFields(const std::string& filename, const CGeometry* geometry, unsigned long& outNSamples,
                           const std::function<void(unsigned long, const std::string&, su2double)>& applyRow,
                           std::vector<std::string>* outFieldNames = nullptr) {
  std::ifstream file(filename, std::ios::binary);
  if (!file.is_open()) return false;

  uint64_t nSamples64 = 0;
  file.read(reinterpret_cast<char*>(&nSamples64), sizeof(nSamples64));
  outNSamples = nSamples64;

  uint64_t nFields64 = 0;
  file.read(reinterpret_cast<char*>(&nFields64), sizeof(nFields64));
  std::vector<std::string> fieldNames(nFields64);
  for (auto& name : fieldNames) {
    uint64_t nameLength = 0;
    file.read(reinterpret_cast<char*>(&nameLength), sizeof(nameLength));
    name.resize(nameLength);
    if (nameLength > 0) file.read(&name[0], nameLength);
  }
  if (outFieldNames != nullptr) *outFieldNames = fieldNames;
  if (fieldNames.empty()) return true;

  const auto nFields = fieldNames.size();
  std::vector<passivedouble> row(nFields);
  uint64_t globalIndex = 0;
  while (file.read(reinterpret_cast<char*>(&globalIndex), sizeof(globalIndex))) {
    if (!file.read(reinterpret_cast<char*>(row.data()), nFields * sizeof(passivedouble))) break;
    const long iPointLocal = geometry->GetGlobal_to_Local_Point(globalIndex);
    if (iPointLocal > -1) {
      for (size_t iVar = 0; iVar < nFields; iVar++)
        applyRow(static_cast<unsigned long>(iPointLocal), fieldNames[iVar], row[iVar]);
    }
  }
  return true;
}

/// @}
}  // namespace RestartAverageToolbox
