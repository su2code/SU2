/*!
 * \file CParaviewPVTUFileWriter_tests.cpp
 * \brief Tests of the field selection of the Paraview writers and of the Paraview parallel (.pvtu) writer.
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

#include "catch.hpp"

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <regex>
#include <string>
#include <utility>
#include <vector>

#include "../../../SU2_CFD/include/output/filewriter/CParaviewFieldLayout.hpp"
#include "../../../SU2_CFD/include/output/filewriter/CParaviewPVTUFileWriter.hpp"

namespace {

/*--- Each rank owns 12 points, with field iField of local point iPoint of rank iRank equal to
 1000*iRank + 10*iPoint + iField, and one hexahedron made of its points 8-11 and the points 0-3 of the next rank.
 With unsorted data, the partition of each rank before sorting is its points 2-11 and the points 0-1 of the next rank,
 in reverse order. Then only the points 2-3 of the next rank must come from it, so the sorted data of all the other
 points is set to -1 (also that of the points 2-3 on one rank, where they are in the partition). ---*/
class CHexaDataSorter final : public CParallelDataSorter {
 public:
  static constexpr unsigned long nOwnedPoints = 12;

  CHexaDataSorter(const std::vector<std::string>& names, bool unsortedData) : CParallelDataSorter(nullptr, names) {
    nDim = 3;
    nPoints = nOwnedPoints;
    nPointsGlobal = nPoints * size;
    linearPartitioner.Initialize(nPointsGlobal, 0);

    const int next = (rank + 1) % size;

    if (unsortedData) {
      nGlobalPointBeforeSort = nPointsGlobal;
      nLocalPointsBeforeSort = nOwnedPoints;
      std::vector<unsigned long> globalID;
      for (auto iPoint = nOwnedPoints; iPoint-- > 2;) globalID.push_back(rank * nOwnedPoints + iPoint);
      for (auto iPoint = 2ul; iPoint-- > 0;) globalID.push_back(next * nOwnedPoints + iPoint);
      PrepareSendBuffers(globalID);
      for (auto i = 0ul; i < globalID.size(); i++)
        for (auto iField = 0u; iField < GlobalField_Counter; iField++)
          SetUnsortedData(i, iField, Value(globalID[i] / nOwnedPoints, globalID[i] % nOwnedPoints, iField));
    } else {
      dataBuffer = new passivedouble[nPoints * GlobalField_Counter];
    }

    for (auto iPoint = 0ul; iPoint < nPoints; iPoint++) {
      const bool requested = !unsortedData || (size > 1 && (iPoint == 2 || iPoint == 3));
      for (auto iField = 0u; iField < GlobalField_Counter; iField++)
        dataBuffer[iPoint * GlobalField_Counter + iField] = requested ? Value(rank, iPoint, iField) : -1.0;
    }

    /*--- The connectivity holds 1-based global indices. ---*/
    Conn_Hexa_Par = new int[N_POINTS_HEXAHEDRON];
    for (int iNode = 0; iNode < 4; iNode++) {
      Conn_Hexa_Par[iNode] = rank * nOwnedPoints + 8 + iNode + 1;
      Conn_Hexa_Par[4 + iNode] = next * nOwnedPoints + iNode + 1;
    }

    nElem = 1;
    nElemGlobal = size;
    nConn = N_POINTS_HEXAHEDRON;
    nConnGlobal = nConn * size;
    nElemPerType[TypeMap.at(HEXAHEDRON)] = nElem;
    nElemPerTypeGlobal[TypeMap.at(HEXAHEDRON)] = nElemGlobal;
    for (int iRank = 0; iRank <= size; iRank++) {
      nElem_Cum[iRank] = iRank * nElem;
      nElemConn_Cum[iRank] = iRank * nConn;
    }
    connectivitySorted = true;
  }

  static double Value(int iRank, unsigned long iPoint, unsigned short iField) {
    return 1000.0 * iRank + 10.0 * iPoint + iField;
  }
};

/*--- Rank and local index of point iPiece of the piece of a rank, whose points are those of the hexahedron sorted by
 global index (the own points 8-11 come first only if the next rank comes after this rank). ---*/
std::pair<int, unsigned long> PiecePoint(int rank, int size, unsigned long iPiece) {
  const int next = (rank + 1) % size;
  if (next > rank) return iPiece < 4 ? std::make_pair(rank, 8 + iPiece) : std::make_pair(next, iPiece - 4);
  return iPiece < 4 ? std::make_pair(next, iPiece) : std::make_pair(rank, 8 + iPiece - 4);
}

/*--- Read the arrays of the appended raw data of a .vtu file, each preceded by its size in bytes, and the position of
 each size counted from the first byte after the "_". ---*/
std::vector<std::vector<char>> ReadAppendedArrays(const std::string& fileName, std::string& header,
                                                  std::vector<unsigned long>& starts) {
  std::ifstream file(fileName, std::ios::binary);
  const std::string content((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());

  const std::string start = "<AppendedData encoding=\"raw\">\n_";
  const auto begin = content.find(start);
  REQUIRE(begin != std::string::npos);
  header = content.substr(0, begin);

  const std::string end = "\n</AppendedData>";
  const auto stop = content.rfind(end);
  std::vector<std::vector<char>> arrays;
  const auto first = begin + start.size();
  for (auto pos = first; pos < stop;) {
    starts.push_back(pos - first);
    uint64_t nBytes = 0;
    std::memcpy(&nBytes, content.data() + pos, sizeof(nBytes));
    pos += sizeof(nBytes);
    arrays.emplace_back(content.begin() + pos, content.begin() + pos + nBytes);
    pos += nBytes;
  }
  return arrays;
}

template <class T>
std::vector<T> AsValues(const std::vector<char>& bytes) {
  std::vector<T> values(bytes.size() / sizeof(T));
  std::memcpy(values.data(), bytes.data(), bytes.size());
  return values;
}

}  // namespace

TEST_CASE("Paraview field selection", "[Output]") {
  using FieldKind = CParaviewField::FieldKind;

  const auto fields3D =
      GetParaviewFields({"x", "y", "z", "\"Density\"", "Momentum_x", "Momentum_y", "Momentum_z", "Metric_xx",
                         "Metric_xy", "Metric_yy", "Metric_xz", "Metric_yz", "Metric_zz"},
                        3);
  REQUIRE(fields3D.size() == 3);
  CHECK(fields3D[0].first == 3);
  CHECK(fields3D[0].kind == FieldKind::SCALAR);
  CHECK(fields3D[0].XMLComponents() == 1);
  CHECK(fields3D[0].name == "Density");
  CHECK(fields3D[1].first == 4);
  CHECK(fields3D[1].kind == FieldKind::VECTOR);
  CHECK(fields3D[1].XMLComponents() == 3);
  CHECK(fields3D[1].name == "Momentum");
  CHECK(fields3D[2].first == 7);
  CHECK(fields3D[2].kind == FieldKind::TENSOR);
  CHECK(fields3D[2].XMLComponents() == 6);
  CHECK(fields3D[2].name == "Metric");

  const auto fields2D =
      GetParaviewFields({"x", "y", "Momentum_x", "Momentum_y", "Energy", "Metric_xx", "Metric_xy", "Metric_yy"}, 2);
  REQUIRE(fields2D.size() == 3);
  CHECK(fields2D[0].kind == FieldKind::VECTOR);
  CHECK(fields2D[0].name == "Momentum");
  CHECK(fields2D[1].first == 4);
  CHECK(fields2D[1].name == "Energy");
  CHECK(fields2D[2].first == 5);
  CHECK(fields2D[2].kind == FieldKind::TENSOR);
  CHECK(fields2D[2].name == "Metric");

  /*--- VTK order xx, yy, zz, xy, yz, xz of the stored xx, xy, yy; the z components are 0 (-1) in 2D. ---*/
  const std::vector<int> tensor2D = {0, 2, -1, 1, -1, -1}, vector2D = {0, 1, -1};
  for (unsigned short iComp = 0; iComp < 6; iComp++) CHECK(fields2D[2].XMLComponentField(iComp, 2) == tensor2D[iComp]);
  for (unsigned short iComp = 0; iComp < 3; iComp++) CHECK(fields2D[0].XMLComponentField(iComp, 2) == vector2D[iComp]);

  /*--- Incomplete or unrelated components are scalars. ---*/
  const auto partial = GetParaviewFields(
      {"x", "y", "z", "Momentum_x", "Other_y", "Momentum_z", "Flux_x_extra", "Metric_xx", "Metric_xy", "Metric_yy"}, 3);
  REQUIRE(partial.size() == 7);
  for (const auto& field : partial) CHECK(field.kind == FieldKind::SCALAR);
  CHECK(partial[0].name == "Momentum_x");
  CHECK(partial[3].name == "Flux_x_extra");
  CHECK(partial[4].name == "Metric_xx");
}

TEST_CASE("Paraview parallel writer", "[Output]") {
  const int rank = SU2_MPI::GetRank();
  const int size = SU2_MPI::GetSize();
  const bool unsortedData = GENERATE(false, true);
  const std::string fileName = "pvtu_writer_test_np" + std::to_string(size) + (unsortedData ? "_unsorted" : "");
  const std::vector<std::string> names = {"x",          "y",          "z",         "Density",   "Momentum_x",
                                          "Momentum_y", "Momentum_z", "Metric_xx", "Metric_xy", "Metric_yy",
                                          "Metric_xz",  "Metric_yz",  "Metric_zz"};

  CHexaDataSorter data(names, unsortedData);
  CParaviewPVTUFileWriter writer(&data, true);
  writer.WriteData(fileName);

  /*--- The index lists the piece of each rank and the fields. ---*/
  std::ifstream indexFile(fileName + ".pvtu");
  const std::string index((std::istreambuf_iterator<char>(indexFile)), std::istreambuf_iterator<char>());
  const auto pieceName = fileName + "_" + std::to_string(rank) + ".vtu";
  CHECK(index.find("<Piece Source=\"" + fileName + "/" + pieceName + "\"/>") != std::string::npos);
  CHECK(index.find("Name=\"Density\" NumberOfComponents=\"1\"") != std::string::npos);
  CHECK(index.find("Name=\"Momentum\" NumberOfComponents=\"3\"") != std::string::npos);
  CHECK(index.find("Name=\"Metric\" NumberOfComponents=\"6\"") != std::string::npos);

  /*--- The piece has the 8 points of the hexahedron of this rank, not the 4 other points of the rank. ---*/
  std::string header;
  std::vector<unsigned long> starts;
  const auto arrays = ReadAppendedArrays(fileName + "/" + pieceName, header, starts);
  CHECK(header.find("NumberOfPoints=\"8\" NumberOfCells=\"1\"") != std::string::npos);
  CHECK(header.find("Name=\"Metric\" NumberOfComponents= \"6\"") != std::string::npos);
  REQUIRE(arrays.size() == 7);

  /*--- Offsets by hand, each array takes 8 bytes for its size plus its values (Float64 fields, Int32 cells, UInt8
   types): Points 8*3*8 + 8 = 200, connectivity 8*4 + 8 = 40, offsets 1*4 + 8 = 12, types 1 + 8 = 9,
   Density 8*8 + 8 = 72, Momentum 8*3*8 + 8 = 200, Metric 8*6*8 + 8 = 392. ---*/
  std::vector<unsigned long> headerOffsets;
  const std::regex offsetAttribute("offset=\"([0-9]+)\"");
  for (auto it = std::sregex_iterator(header.begin(), header.end(), offsetAttribute); it != std::sregex_iterator();
       ++it)
    headerOffsets.push_back(std::stoul((*it)[1]));
  CHECK(headerOffsets == std::vector<unsigned long>{0, 200, 240, 252, 261, 333, 533});
  CHECK(headerOffsets == starts);

  const auto coords = AsValues<double>(arrays[0]);
  const auto connectivity = AsValues<int32_t>(arrays[1]);
  const auto offsets = AsValues<int32_t>(arrays[2]);
  const auto types = AsValues<uint8_t>(arrays[3]);
  const auto density = AsValues<double>(arrays[4]);
  const auto momentum = AsValues<double>(arrays[5]);
  const auto metric = AsValues<double>(arrays[6]);

  REQUIRE(coords.size() == 8 * 3);
  REQUIRE(connectivity.size() == 8);
  REQUIRE(density.size() == 8);
  REQUIRE(momentum.size() == 8 * 3);
  REQUIRE(metric.size() == 8 * 6);
  CHECK(offsets == std::vector<int32_t>{8});
  CHECK(types == std::vector<uint8_t>{HEXAHEDRON});

  /*--- Local indices of the nodes 8-11 (own) and 0-3 (next rank) of the hexahedron, see PiecePoint. ---*/
  const bool ownFirst = (rank + 1) % size > rank;
  const std::vector<int32_t> expectedConnectivity =
      ownFirst ? std::vector<int32_t>{0, 1, 2, 3, 4, 5, 6, 7} : std::vector<int32_t>{4, 5, 6, 7, 0, 1, 2, 3};
  CHECK(connectivity == expectedConnectivity);

  for (auto iPiece = 0ul; iPiece < 8; iPiece++) {
    const auto [owner, iPoint] = PiecePoint(rank, size, iPiece);
    for (auto iDim = 0u; iDim < 3; iDim++) {
      CHECK(coords[3 * iPiece + iDim] == CHexaDataSorter::Value(owner, iPoint, iDim));
      CHECK(momentum[3 * iPiece + iDim] == CHexaDataSorter::Value(owner, iPoint, 4 + iDim));
    }
    CHECK(density[iPiece] == CHexaDataSorter::Value(owner, iPoint, 3));

    /*--- The tensor is written in the VTK order xx, yy, zz, xy, yz, xz, i.e. the fields 7, 9, 12, 8, 11, 10. ---*/
    const std::vector<unsigned short> metricFields = {7, 9, 12, 8, 11, 10};
    for (auto iComp = 0u; iComp < 6; iComp++)
      CHECK(metric[6 * iPiece + iComp] == CHexaDataSorter::Value(owner, iPoint, metricFields[iComp]));
  }

  SU2_MPI::Barrier(SU2_MPI::GetComm());
  if (rank == MASTER_NODE) {
    std::filesystem::remove_all(fileName);
    std::filesystem::remove(fileName + ".pvtu");
  }
}
