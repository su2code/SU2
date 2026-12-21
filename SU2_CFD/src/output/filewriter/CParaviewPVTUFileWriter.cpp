/*!
 * \file CParaviewPVTUFileWriter.cpp
 * \brief Filewriter class for the Paraview parallel XML format (.pvtu and one .vtu piece per rank).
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

#include "../../../include/output/filewriter/CParaviewPVTUFileWriter.hpp"
#include "../../../include/output/filewriter/CParaviewFieldLayout.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <limits>
#include <numeric>
#include <type_traits>

#include <sys/stat.h>

#if defined(_WIN32)
#include <direct.h>
#else
#include <fcntl.h>
#include <sys/types.h>
#include <unistd.h>
#endif

namespace {

/*--- The element types in the order in which they are written. ---*/
const std::array<GEO_TYPE, 7> ElemTypes = {LINE, TRIANGLE, QUADRILATERAL, TETRAHEDRON, HEXAHEDRON, PRISM, PYRAMID};

/*--- Write a data array in the "appended raw" format: the size in bytes of the array followed by its
 values, converted to the type the file declares. Returns the number of bytes written. ---*/
template <class T, class U>
size_t WriteDataArray(FILE* file, const vector<U>& values) {
  const auto nBytes = static_cast<uint64_t>(values.size() * sizeof(T));
  fwrite(&nBytes, sizeof(nBytes), 1, file);

  if constexpr (std::is_same<T, U>::value) {
    fwrite(values.data(), sizeof(T), values.size(), file);
  } else {
    const vector<T> converted(values.begin(), values.end());
    fwrite(converted.data(), sizeof(T), converted.size(), file);
  }
  return sizeof(nBytes) + nBytes;
}

/*--- Open a new file for writing. On POSIX systems it is created with the permissions of the other output files
 (owner read/write, group and others read), fopen would create it with 0666 before the umask. ---*/
FILE* OpenFile(const string& name, const char* mode) {
#if defined(_WIN32)
  return fopen(name.c_str(), mode);
#else
  const int fd = open(name.c_str(), O_WRONLY | O_CREAT | O_TRUNC, S_IRUSR | S_IWUSR | S_IRGRP | S_IROTH);
  if (fd < 0) return nullptr;
  FILE* file = fdopen(fd, mode);
  if (!file) close(fd);
  return file;
#endif
}

/*--- Create a folder, returns false if no folder with this name exists afterwards. ---*/
bool MakeFolder(const string& name) {
#if defined(_WIN32)
#ifdef __MINGW32__
  const int error = mkdir(name.c_str());
#else
  const int error = _mkdir(name.c_str());
#endif
#else
  const int error = mkdir(name.c_str(), 0777);
#endif
  if (error == 0) return true;
  struct stat info;
  return errno == EEXIST && stat(name.c_str(), &info) == 0 && (info.st_mode & S_IFMT) == S_IFDIR;
}

/*--- Size in bytes of a data array in the file, including the size written in front of it. ---*/
size_t DataArraySize(size_t nValues, ParaviewXML::DataType type) {
  return sizeof(uint64_t) + nValues * ParaviewXML::TypeSize(type);
}

}  // namespace

const string CParaviewPVTUFileWriter::fileExt = ".pvtu";

CParaviewPVTUFileWriter::CParaviewPVTUFileWriter(CParallelDataSorter* valDataSorter, bool valDoublePrecision)
    : CFileWriter(valDataSorter, fileExt), doublePrecision(valDoublePrecision) {}

void CParaviewPVTUFileWriter::WriteData(string val_filename) {
  if (!dataSorter->GetConnectivitySorted()) {
    SU2_MPI::Error("Connectivity must be sorted.", CURRENT_FUNCTION);
  }

  fileStartTime = SU2_MPI::Wtime();

  /*--- The pieces are written into a folder next to the .pvtu file, one file per rank. ---*/

  const string folderName = val_filename;

  if (rank == MASTER_NODE) {
    /*--- The old index is removed before its pieces are overwritten. ---*/
    if (std::remove((val_filename + fileExt).c_str()) != 0 && errno != ENOENT)
      SU2_MPI::Error("Unable to remove previous PVTU index " + val_filename + fileExt, CURRENT_FUNCTION);
    if (!MakeFolder(folderName))
      SU2_MPI::Error("Unable to create the folder " + folderName + " of the PVTU pieces", CURRENT_FUNCTION);
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  const auto lastSlash = val_filename.find_last_of("/\\");
  const string baseName = (lastSlash == string::npos) ? val_filename : val_filename.substr(lastSlash + 1);

  vector<string> pieceNames(size);
  for (int i = 0; i < size; i++) pieceNames[i] = baseName + "/" + baseName + "_" + to_string(i) + ".vtu";

  /*--- Each rank writes its piece, with the data of all the points its elements use. ---*/

  int failed = !WritePiece(folderName + "/" + baseName + "_" + to_string(rank) + ".vtu", SetUpPointExchange());
  int anyFailed = 0;
  SU2_MPI::Allreduce(&failed, &anyFailed, 1, MPI_INT, MPI_MAX, SU2_MPI::GetComm());
  if (anyFailed) SU2_MPI::Error("Unable to write or close a PVTU piece for " + val_filename, CURRENT_FUNCTION);

  /*--- The master node writes the file that lists the pieces. ---*/

  failed = !WriteIndexFile(val_filename + fileExt, pieceNames);
  SU2_MPI::Allreduce(&failed, &anyFailed, 1, MPI_INT, MPI_MAX, SU2_MPI::GetComm());
  if (anyFailed) SU2_MPI::Error("Unable to write or close PVTU index " + val_filename + fileExt, CURRENT_FUNCTION);

  /*--- Total size of the files and longest write time over the ranks. ---*/

  const passivedouble elapsed = SU2_MPI::Wtime() - fileStartTime;
  passivedouble localBytes = SU2_TYPE::GetValue(fileSize), totalBytes = 0;
  SelectMPIWrapper<passivedouble>::W::Allreduce(&localBytes, &totalBytes, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  fileSize = totalBytes;
  UpdateBandwidth(elapsed);
}

CParaviewPVTUFileWriter::PointExchange CParaviewPVTUFileWriter::SetUpPointExchange() const {
  PointExchange exchange;
  auto& usedPoints = exchange.usedPoints;

  /*--- The piece holds exactly the points used by the elements of this rank, wherever they live. ---*/

  usedPoints.reserve(dataSorter->GetnConn());

  for (auto type : ElemTypes) {
    const auto nNodes = nPointsOfElementType(type);
    for (unsigned long iElem = 0; iElem < dataSorter->GetnElem(type); iElem++)
      for (unsigned short iNode = 0; iNode < nNodes; iNode++)
        usedPoints.push_back(dataSorter->GetElemConnectivity(type, iElem, iNode) - 1);
  }

  sort(usedPoints.begin(), usedPoints.end());
  usedPoints.erase(unique(usedPoints.begin(), usedPoints.end()), usedPoints.end());
  usedPoints.shrink_to_fit();

  if (usedPoints.size() > static_cast<size_t>(std::numeric_limits<int>::max()))
    SU2_MPI::Error("Too many points in one piece of the Paraview parallel output.", CURRENT_FUNCTION);

  /*--- Ask the rank that owns each point for its data. The points are sorted by their global index, and
   the ranks own ranges of increasing global indices, so they are already grouped by rank. ---*/

  auto& nRequest = exchange.nRequest;
  auto& nAnswer = exchange.nAnswer;
  auto& requestOffset = exchange.requestOffset;
  auto& answerOffset = exchange.answerOffset;
  nRequest.resize(size, 0);
  nAnswer.resize(size, 0);
  requestOffset.resize(size + 1, 0);
  answerOffset.resize(size + 1, 0);

  for (auto iPoint : usedPoints) nRequest[dataSorter->FindProcessor(iPoint)]++;

  SU2_MPI::Alltoall(nRequest.data(), 1, MPI_INT, nAnswer.data(), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- The requests of this rank are at most its number of points, but other ranks can ask it for more. ---*/

  if (accumulate(nAnswer.begin(), nAnswer.end(), 0ul) > static_cast<unsigned long>(std::numeric_limits<int>::max()))
    SU2_MPI::Error("Too many points requested from one rank by the Paraview parallel output.", CURRENT_FUNCTION);

  for (int i = 0; i < size; i++) {
    requestOffset[i + 1] = requestOffset[i] + nRequest[i];
    answerOffset[i + 1] = answerOffset[i] + nAnswer[i];
  }

  exchange.answeredPoints.resize(answerOffset[size]);

  SU2_MPI::Alltoallv(usedPoints.data(), nRequest.data(), requestOffset.data(), MPI_UNSIGNED_LONG,
                     exchange.answeredPoints.data(), nAnswer.data(), answerOffset.data(), MPI_UNSIGNED_LONG,
                     SU2_MPI::GetComm());

  return exchange;
}

void CParaviewPVTUFileWriter::ExchangeField(const PointExchange& exchange, size_t iField,
                                            passivedouble* fieldData) const {
  const auto firstPoint = dataSorter->GetnPointCumulative(rank);

  /*--- Answer with the data of the points this rank owns. ---*/

  vector<passivedouble> answerData(exchange.answeredPoints.size());
  for (size_t i = 0; i < answerData.size(); i++)
    answerData[i] = dataSorter->GetData(iField, exchange.answeredPoints[i] - firstPoint);

  /*--- The data is passive, so the passive MPI wrapper is used also in AD builds. ---*/

  SelectMPIWrapper<passivedouble>::W::Alltoallv(
      answerData.data(), exchange.nAnswer.data(), exchange.answerOffset.data(), MPI_DOUBLE, fieldData,
      exchange.nRequest.data(), exchange.requestOffset.data(), MPI_DOUBLE, SU2_MPI::GetComm());
}

bool CParaviewPVTUFileWriter::WritePiece(const string& val_filename, const PointExchange& exchange) {
  const auto& usedPoints = exchange.usedPoints;
  const auto nPointsPiece = usedPoints.size();
  const auto& fieldNames = dataSorter->GetFieldNames();
  const auto nDim = dataSorter->GetnDim();

  /*--- Local index of a point of the piece. ---*/

  auto localIndex = [&](unsigned long iPoint) {
    return static_cast<int32_t>(lower_bound(usedPoints.begin(), usedPoints.end(), iPoint) - usedPoints.begin());
  };

  /*--- Connectivity and cell types of the piece. ---*/

  const auto nElem = dataSorter->GetnElem();
  const auto nConn = dataSorter->GetnConn();

  /*--- The local indices are below the number of points of the piece, and the offsets are at most nConn. ---*/

  if (nConn > static_cast<unsigned long>(std::numeric_limits<int32_t>::max())) {
    SU2_MPI::Error("Too many connectivity entries in one piece of the Paraview parallel output.", CURRENT_FUNCTION);
  }

  vector<int32_t> connectivity, offsets;
  vector<uint8_t> types;
  connectivity.reserve(nConn);
  offsets.reserve(nElem);
  types.reserve(nElem);

  for (auto type : ElemTypes) {
    const auto nNodes = nPointsOfElementType(type);
    for (unsigned long iElem = 0; iElem < dataSorter->GetnElem(type); iElem++) {
      for (unsigned short iNode = 0; iNode < nNodes; iNode++)
        connectivity.push_back(localIndex(dataSorter->GetElemConnectivity(type, iElem, iNode) - 1));
      offsets.push_back(static_cast<int32_t>(connectivity.size()));
      types.push_back(static_cast<uint8_t>(type));
    }
  }

  /*--- Precision of the coordinates and fields. ---*/

  using ParaviewXML::DataType;
  const auto realType = doublePrecision ? DataType::FLOAT64 : DataType::FLOAT32;

  /*--- The coordinates are written as a vector (z is 0 in 2D), the fields as scalars, vectors and symmetric
   tensors as in the .vtu files of the XML writer. ---*/

  const CParaviewField coordinates{0, CParaviewField::FieldKind::VECTOR, ""};
  const auto fields = GetParaviewFields(fieldNames, nDim);

  /*--- Header of the piece, the offset of each array in the appended data is written with it. ---*/

  string header;
  size_t offset = 0;

  auto addDataArray = [&](DataType type, const string& name, unsigned short nComponents, size_t nValues) {
    header += ParaviewXML::DataArrayTag(type, name, nComponents, offset);
    offset += DataArraySize(nValues, type);
  };

  header += ParaviewXML::UnstructuredGridHeader();
  header += "<UnstructuredGrid>\n";
  header += "<Piece NumberOfPoints=\"" + to_string(nPointsPiece) + "\" NumberOfCells=\"" + to_string(nElem) + "\">\n";

  header += "<Points>\n";
  addDataArray(realType, coordinates.name, coordinates.XMLComponents(), nPointsPiece * coordinates.XMLComponents());
  header += "</Points>\n";

  header += "<Cells>\n";
  addDataArray(DataType::INT32, "connectivity", 1, connectivity.size());
  addDataArray(DataType::INT32, "offsets", 1, offsets.size());
  addDataArray(DataType::UINT8, "types", 1, types.size());
  header += "</Cells>\n";

  header += "<PointData>\n";
  for (const auto& field : fields) {
    addDataArray(realType, field.name, field.XMLComponents(), nPointsPiece * field.XMLComponents());
  }
  header += "</PointData>\n</Piece>\n</UnstructuredGrid>\n<AppendedData encoding=\"raw\">\n_";

  /*--- Each rank writes its own file. The fields are exchanged while the files are written, which needs all ranks,
   so all of them stop here if one file cannot be opened. A failed write is only reported at the end. ---*/

  FILE* file = OpenFile(val_filename, "wb");
  int failed = !file, anyFailed = 0;
  SU2_MPI::Allreduce(&failed, &anyFailed, 1, MPI_INT, MPI_MAX, SU2_MPI::GetComm());
  if (anyFailed) {
    if (file) fclose(file);
    return false;
  }

  fwrite(header.data(), sizeof(char), header.size(), file);
  fileSize = header.size();

  /*--- Exchange the components of a field right before it is written, so that the piece never holds all fields. ---*/

  vector<passivedouble> fieldData, buffer;

  auto writeField = [&](const CParaviewField& field) {
    const auto nComp = field.XMLComponents();
    fieldData.resize(nPointsPiece * nComp);
    buffer.resize(nPointsPiece * nComp);

    for (unsigned short iComp = 0; iComp < nComp; iComp++) {
      const auto iField = field.XMLComponentField(iComp, nDim);
      if (iField >= 0) ExchangeField(exchange, field.first + iField, fieldData.data() + iField * nPointsPiece);
    }

    auto value = [&](size_t iField, unsigned long iPoint) {
      return fieldData[(iField - field.first) * nPointsPiece + iPoint];
    };
    field.PackXMLComponents(nDim, nPointsPiece, value, buffer.data());
    fileSize += doublePrecision ? WriteDataArray<double>(file, buffer) : WriteDataArray<float>(file, buffer);
  };

  writeField(coordinates);

  fileSize += WriteDataArray<int32_t>(file, connectivity);
  fileSize += WriteDataArray<int32_t>(file, offsets);
  fileSize += WriteDataArray<uint8_t>(file, types);

  /*--- Free the cells before the fields are exchanged. ---*/

  vector<int32_t>().swap(connectivity);
  vector<int32_t>().swap(offsets);
  vector<uint8_t>().swap(types);

  for (const auto& field : fields) writeField(field);

  const string tail = "\n</AppendedData>\n</VTKFile>\n";
  fwrite(tail.data(), sizeof(char), tail.size(), file);
  const bool written = ferror(file) == 0;
  const bool closed = fclose(file) == 0;
  fileSize += tail.size();
  return written && closed;
}

bool CParaviewPVTUFileWriter::WriteIndexFile(const string& val_filename, const vector<string>& pieceNames) {
  if (rank != MASTER_NODE) return true;

  const auto& fieldNames = dataSorter->GetFieldNames();
  const auto nDim = dataSorter->GetnDim();

  using ParaviewXML::DataType;
  const auto realType = ParaviewXML::TypeName(doublePrecision ? DataType::FLOAT64 : DataType::FLOAT32);
  const auto connType = ParaviewXML::TypeName(DataType::INT32);

  ostringstream file;

  file << "<VTKFile type=\"PUnstructuredGrid\" version=\"1.0\" byte_order=\"" << ParaviewXML::ByteOrder() << "\">\n";
  file << "<PUnstructuredGrid GhostLevel=\"0\">\n";
  file << "<PPoints>\n<PDataArray type=\"" << realType << "\" NumberOfComponents=\"3\"/>\n</PPoints>\n";
  file << "<PCells>\n";
  file << "<PDataArray type=\"" << connType << "\" Name=\"connectivity\"/>\n";
  file << "<PDataArray type=\"" << connType << "\" Name=\"offsets\"/>\n";
  file << "<PDataArray type=\"" << ParaviewXML::TypeName(DataType::UINT8) << "\" Name=\"types\"/>\n";
  file << "</PCells>\n";

  file << "<PPointData>\n";
  for (const auto& field : GetParaviewFields(fieldNames, nDim)) {
    file << "<PDataArray type=\"" << realType << "\" Name=\"" << field.name << "\" NumberOfComponents=\""
         << field.XMLComponents() << "\"/>\n";
  }
  file << "</PPointData>\n";

  for (const auto& piece : pieceNames) file << "<Piece Source=\"" << piece << "\"/>\n";

  file << "</PUnstructuredGrid>\n</VTKFile>\n";

  const auto fileString = file.str();

  FILE* indexFile = OpenFile(val_filename, "w");
  if (!indexFile) return false;
  fwrite(fileString.data(), sizeof(char), fileString.size(), indexFile);
  const bool written = ferror(indexFile) == 0;
  const bool closed = fclose(indexFile) == 0;
  if (!written || !closed) {
    std::remove(val_filename.c_str());
    return false;
  }
  fileSize += fileString.size();
  return true;
}
