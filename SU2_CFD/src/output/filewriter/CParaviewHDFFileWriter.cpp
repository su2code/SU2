/*!
 * \file CParaviewHDFFileWriter.cpp
 * \brief Filewriter class for Paraview HDF5 (VTKHDF) time series.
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

#include "../../../include/output/filewriter/CParaviewHDFFileWriter.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

#ifdef HAVE_CGNS
#include "hdf5.h"
#endif

const string CParaviewHDFFileWriter::fileExt = ".h5";
const string CParaviewHDFFileWriter::masterExt = ".vtkhdf";

#ifdef HAVE_CGNS
namespace {

/*--- Number of time steps the master file is prepared for at a time. ---*/
constexpr size_t plannedSteps = 1000;

/*--- Paths in the master file. The SU2 group holds the data needed to continue a series. ---*/
constexpr const char* pathPointData = "/VTKHDF/PointData";
constexpr const char* pathSteps = "/VTKHDF/Steps";
constexpr const char* pathValues = "/VTKHDF/Steps/Values";
constexpr const char* pathSU2 = "/SU2";
constexpr const char* pathIterations = "/SU2/TimeIter";

/*!
 * \brief Stop the run if an HDF5 call failed.
 */
template <class T>
T Check(T result, const char* action) {
  if (result < 0) SU2_MPI::Error(string("HDF5 output failed: ") + action, CURRENT_FUNCTION);
  return result;
}

/*!
 * \brief Owner of an HDF5 identifier, which it closes at the end of its scope.
 */
class CHandle {
  hid_t id;
  herr_t (*close)(hid_t);

 public:
  CHandle(hid_t valId, herr_t (*valClose)(hid_t), const char* action) : id(Check(valId, action)), close(valClose) {}
  CHandle(CHandle&& other) noexcept : id(other.id), close(other.close) { other.id = H5I_INVALID_HID; }
  CHandle(const CHandle&) = delete;
  CHandle& operator=(const CHandle&) = delete;
  ~CHandle() { Close(); }
  operator hid_t() const { return id; }

  /*!
   * \brief Close the identifier and stop the run if that fails, for a file this means that data was not written.
   */
  void Close() {
    if (id >= 0) Check(close(id), "closing an object");
    id = H5I_INVALID_HID;
  }
};

/*!
 * \brief Suspends the printing of the HDF5 error stack.
 */
class CSilence {
  H5E_auto2_t function = nullptr;
  void* data = nullptr;

 public:
  CSilence() {
    H5Eget_auto2(H5E_DEFAULT, &function, &data);
    H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
  }
  ~CSilence() { H5Eset_auto2(H5E_DEFAULT, function, data); }
};

/*!
 * \brief Access properties of a file. Locks are not used, such that a file that is open in Paraview can be updated.
 */
CHandle FileAccess(bool parallel) {
  CHandle access(H5Pcreate(H5P_FILE_ACCESS), H5Pclose, "file access properties");
  Check(H5Pset_file_locking(access, false, true), "file locking");
#ifdef HAVE_MPI
  if (parallel) Check(H5Pset_fapl_mpio(access, SU2_MPI::GetComm(), MPI_INFO_NULL), "MPI file access");
#endif
  return access;
}

CHandle OpenFile(const string& filename, unsigned flags, bool parallel) {
  return {H5Fopen(filename.c_str(), flags, FileAccess(parallel)), H5Fclose, filename.c_str()};
}

CHandle CreateFile(const string& filename) {
  return {H5Fcreate(filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, FileAccess(true)), H5Fclose, filename.c_str()};
}

CHandle CreateGroup(hid_t location, const char* name) {
  return {H5Gcreate2(location, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Gclose, name};
}

CHandle OpenDataset(hid_t location, const string& name) {
  return {H5Dopen2(location, name.c_str(), H5P_DEFAULT), H5Dclose, name.c_str()};
}

CHandle CreateSpace(const vector<hsize_t>& dims, const hsize_t* maxDims = nullptr) {
  return {H5Screate_simple(static_cast<int>(dims.size()), dims.data(), maxDims), H5Sclose, "data space"};
}

/*!
 * \brief Dimensions of an array, scalars have one dimension and vectors and tensors two.
 */
vector<hsize_t> Dimensions(hsize_t size, hsize_t nComponents) {
  return nComponents == 1 ? vector<hsize_t>{size} : vector<hsize_t>{size, nComponents};
}

/*!
 * \brief Transfer the part of a dataset owned by each rank, all ranks must call it.
 * \param[in] write - True to write the data, false to read it.
 */
void TransferAll(bool write, hid_t dataset, hid_t memType, void* data, hsize_t size, hsize_t offset,
                 hsize_t nComponents) {
  CHandle fileSpace(H5Dget_space(dataset), H5Sclose, "data space");
  const auto count = Dimensions(size, nComponents);
  CHandle memSpace = CreateSpace(count);
  const vector<hsize_t> start = nComponents == 1 ? vector<hsize_t>{offset} : vector<hsize_t>{offset, 0};
  if (size > 0) {
    Check(H5Sselect_hyperslab(fileSpace, H5S_SELECT_SET, start.data(), nullptr, count.data(), nullptr), "selection");
  } else {
    Check(H5Sselect_none(fileSpace), "selection");
    Check(H5Sselect_none(memSpace), "selection");
  }
  CHandle transfer(H5Pcreate(H5P_DATASET_XFER), H5Pclose, "transfer properties");
#ifdef HAVE_MPI
  Check(H5Pset_dxpl_mpio(transfer, H5FD_MPIO_COLLECTIVE), "collective transfer");
#endif
  if (write) {
    Check(H5Dwrite(dataset, memType, memSpace, fileSpace, transfer, data), "writing data");
  } else {
    Check(H5Dread(dataset, memType, memSpace, fileSpace, transfer, data), "reading data");
  }
}

/*!
 * \brief Write an array distributed over the ranks to a new dataset, all ranks must call it.
 */
void WriteArray(hid_t location, const string& name, hid_t memType, hid_t fileType, const void* data, hsize_t size,
                hsize_t globalSize, hsize_t offset, hsize_t nComponents = 1) {
  CHandle space = CreateSpace(Dimensions(globalSize, nComponents));
  CHandle dataset(H5Dcreate2(location, name.c_str(), fileType, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose,
                  name.c_str());
  TransferAll(true, dataset, memType, const_cast<void*>(data), size, offset, nComponents);
}

/*!
 * \brief Write an array of one rank to a new dataset.
 */
void WriteSerialArray(hid_t location, const char* name, const vector<int64_t>& data, hsize_t nComponents = 1,
                      bool columns = false) {
  CHandle space = CreateSpace(columns ? vector<hsize_t>{data.size() / nComponents, nComponents}
                                      : Dimensions(data.size(), nComponents));
  CHandle dataset(H5Dcreate2(location, name, H5T_STD_I64LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose,
                  name);
  Check(H5Dwrite(dataset, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()), name);
}

template <class T>
vector<T> ReadSerialArray(hid_t location, const char* name, hid_t memType) {
  CHandle dataset = OpenDataset(location, name);
  CHandle space(H5Dget_space(dataset), H5Sclose, name);
  vector<T> data(Check(H5Sget_simple_extent_npoints(space), name));
  if (!data.empty()) Check(H5Dread(dataset, memType, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()), name);
  return data;
}

/*!
 * \brief Write an attribute, which is created if it does not exist.
 */
void WriteAttribute(hid_t object, const char* name, hid_t fileType, hid_t memType, const vector<hsize_t>& dims,
                    const void* data) {
  CHandle space = dims.empty() ? CHandle(H5Screate(H5S_SCALAR), H5Sclose, name) : CreateSpace(dims);
  const bool exists = Check(H5Aexists(object, name), name) > 0;
  CHandle attribute(
      exists ? H5Aopen(object, name, H5P_DEFAULT) : H5Acreate2(object, name, fileType, space, H5P_DEFAULT, H5P_DEFAULT),
      H5Aclose, name);
  Check(H5Awrite(attribute, memType, data), name);
}

void WriteAttribute(hid_t object, const char* name, const string& text) {
  CHandle type(H5Tcopy(H5T_C_S1), H5Tclose, name);
  Check(H5Tset_size(type, text.size()), name);
  Check(H5Tset_strpad(type, H5T_STR_NULLPAD), name);
  WriteAttribute(object, name, type, type, {}, text.data());
}

void ReadAttribute(hid_t object, const char* name, hid_t memType, void* data) {
  CHandle attribute(H5Aopen(object, name, H5P_DEFAULT), H5Aclose, name);
  Check(H5Aread(attribute, memType, data), name);
}

string ReadTextAttribute(hid_t object, const char* name) {
  CHandle attribute(H5Aopen(object, name, H5P_DEFAULT), H5Aclose, name);
  CHandle type(H5Aget_type(attribute), H5Tclose, name);
  string text(H5Tget_size(type), ' ');
  Check(H5Aread(attribute, type, &text[0]), name);
  return text;
}

/*!
 * \brief Remove the time steps from startIter on from a master file, their step files are written again by this run.
 */
void EndSeries(const string& filename, long long startIter) {
  hid_t id;
  {
    CSilence silence;
    id = H5Fopen(filename.c_str(), H5F_ACC_RDWR, FileAccess(false));
  }
  if (id < 0) return;
  CHandle file(id, H5Fclose, filename.c_str());
  if (H5Lexists(file, pathSU2, H5P_DEFAULT) <= 0 || H5Lexists(file, pathIterations, H5P_DEFAULT) <= 0) return;

  CHandle steps(H5Gopen2(file, pathSteps, H5P_DEFAULT), H5Gclose, pathSteps);
  long long nSteps = 0;
  ReadAttribute(steps, "NSteps", H5T_NATIVE_LLONG, &nSteps);
  const auto iterations = ReadSerialArray<int64_t>(file, pathIterations, H5T_NATIVE_INT64);
  nSteps = std::min<long long>(nSteps, iterations.size());
  while (nSteps > 0 && iterations[nSteps - 1] >= startIter) --nSteps;

  WriteAttribute(steps, "NSteps", H5T_STD_I64LE, H5T_NATIVE_LLONG, {}, &nSteps);
  CHandle values = OpenDataset(file, pathValues);
  const hsize_t newSize = nSteps;
  Check(H5Dset_extent(values, &newSize), pathValues);
}

/*!
 * \brief Precision of the real numbers in the files.
 */
hid_t RealType(bool doublePrecision) { return doublePrecision ? H5T_IEEE_F64LE : H5T_IEEE_F32LE; }

}  // namespace
#endif

CParaviewHDFFileWriter::CParaviewHDFFileWriter(CParallelDataSorter* valDataSorter, TimeSeries valSeries,
                                               bool valDoublePrecision)
    : CFileWriter(valDataSorter, fileExt),
      series(std::move(valSeries)),
      doublePrecision(valDoublePrecision),
      fields(GetParaviewFields(dataSorter->GetFieldNames(), dataSorter->GetnDim())) {
  /*--- A slash separates groups in HDF5. ---*/
  for (auto& field : fields) std::replace(field.name.begin(), field.name.end(), '/', '_');
}

void CParaviewHDFFileWriter::WriteData(string val_filename) {
#ifdef HAVE_CGNS
  const passivedouble start = SU2_TYPE::GetValue(SU2_MPI::Wtime());
  const string stepFile = val_filename + fileExt;
  const string masterFile = series.masterName + masterExt;

  WriteStepFile(stepFile);

  if (series.firstWrite && !(series.restart && CanContinue(masterFile))) {
    /*--- The time steps of a previous run before this restart remain available through its own master file. ---*/
    if (rank == MASTER_NODE && series.restart && DetermineFilesize(masterFile) > 0) {
      const string base = series.masterName + "_before_" + std::to_string(series.timeIter);
      string oldFile = base + masterExt;
      for (int i = 1; DetermineFilesize(oldFile) > 0; i++) oldFile = base + "_" + std::to_string(i) + masterExt;
      if (std::rename(masterFile.c_str(), oldFile.c_str()) != 0)
        SU2_MPI::Error("Unable to rename " + masterFile + " to " + oldFile, CURRENT_FUNCTION);
      EndSeries(oldFile, series.startIter);
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());
    WriteMesh(masterFile);
  }
  if (rank == MASTER_NODE) AddTimeStep(masterFile);
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  fileSize = DetermineFilesize(stepFile);
  UpdateBandwidth(SU2_TYPE::GetValue(SU2_MPI::Wtime()) - start);
#endif
}

#ifdef HAVE_CGNS

vector<passivedouble> CParaviewHDFFileWriter::GetFieldData(const CParaviewField& field) const {
  const auto nPoint = dataSorter->GetnPoints();
  vector<passivedouble> data(nPoint * field.XMLComponents());
  const auto value = [&](unsigned long iField, unsigned long iPoint) { return dataSorter->GetData(iField, iPoint); };
  field.PackXMLComponents(dataSorter->GetnDim(), nPoint, value, data.data());
  return data;
}

vector<passivedouble> CParaviewHDFFileWriter::GetCoordinates() const {
  return GetFieldData({0, CParaviewField::FieldKind::VECTOR, ""});
}

string CParaviewHDFFileWriter::GetFieldSignature() const {
  string signature = doublePrecision ? "double" : "single";
  for (const auto& field : fields) signature += "/" + field.name + ":" + std::to_string(field.XMLComponents());
  return signature;
}

void CParaviewHDFFileWriter::WriteStepFile(const string& filename) const {
  CHandle file = CreateFile(filename);
  for (const auto& field : fields) {
    const auto data = GetFieldData(field);
    WriteArray(file, field.name, H5T_NATIVE_DOUBLE, RealType(doublePrecision), data.data(), dataSorter->GetnPoints(),
               dataSorter->GetnPointsGlobal(), dataSorter->GetnPointCumulative(rank), field.XMLComponents());
  }
  file.Close();
}

void CParaviewHDFFileWriter::WriteMesh(const string& filename) const {
  if (!dataSorter->GetConnectivitySorted()) SU2_MPI::Error("Connectivity must be sorted.", CURRENT_FUNCTION);

  const auto nElem = dataSorter->GetnElem();
  const auto nElemGlobal = dataSorter->GetnElemGlobal();
  const auto nConn = dataSorter->GetnConn();
  const auto nConnGlobal = dataSorter->GetnConnGlobal();
  const auto elemOffset = dataSorter->GetnElemCumulative(rank);
  const auto connOffset = dataSorter->GetnElemConnCumulative(rank);

  /*--- The offsets array has one entry more than there are elements, the first one is 0. ---*/

  vector<int64_t> connectivity, offsets;
  vector<uint8_t> types;
  connectivity.reserve(nConn);
  offsets.reserve(nElem + 1);
  types.reserve(nElem);
  if (rank == MASTER_NODE) offsets.push_back(0);

  const pair<GEO_TYPE, unsigned short> elementTypes[] = {{LINE, N_POINTS_LINE},
                                                         {TRIANGLE, N_POINTS_TRIANGLE},
                                                         {QUADRILATERAL, N_POINTS_QUADRILATERAL},
                                                         {TETRAHEDRON, N_POINTS_TETRAHEDRON},
                                                         {HEXAHEDRON, N_POINTS_HEXAHEDRON},
                                                         {PRISM, N_POINTS_PRISM},
                                                         {PYRAMID, N_POINTS_PYRAMID}};

  for (const auto& elementType : elementTypes) {
    for (auto iElem = 0ul; iElem < dataSorter->GetnElem(elementType.first); iElem++) {
      for (unsigned short iNode = 0; iNode < elementType.second; iNode++)
        connectivity.push_back(static_cast<int64_t>(dataSorter->GetElemConnectivity(elementType.first, iElem, iNode)) -
                               1);
      offsets.push_back(static_cast<int64_t>(connOffset + connectivity.size()));
      types.push_back(elementType.first);
    }
  }

  const hid_t indexType =
      nConnGlobal > static_cast<unsigned long>(std::numeric_limits<int32_t>::max()) ? H5T_STD_I64LE : H5T_STD_I32LE;

  CHandle file = CreateFile(filename);
  {
    CHandle root = CreateGroup(file, "VTKHDF");
    const int version[] = {2, 0};
    WriteAttribute(root, "Version", H5T_STD_I32LE, H5T_NATIVE_INT, {2}, version);
    WriteAttribute(root, "Type", "UnstructuredGrid");

    const auto coordinates = GetCoordinates();
    WriteArray(root, "Points", H5T_NATIVE_DOUBLE, H5T_IEEE_F64LE, coordinates.data(), dataSorter->GetnPoints(),
               dataSorter->GetnPointsGlobal(), dataSorter->GetnPointCumulative(rank), 3);
    WriteArray(root, "Connectivity", H5T_NATIVE_INT64, indexType, connectivity.data(), nConn, nConnGlobal, connOffset);
    WriteArray(root, "Offsets", H5T_NATIVE_INT64, indexType, offsets.data(), offsets.size(), nElemGlobal + 1,
               rank == MASTER_NODE ? 0 : elemOffset + 1);
    WriteArray(root, "Types", H5T_NATIVE_UINT8, H5T_STD_U8LE, types.data(), nElem, nElemGlobal, elemOffset);

    const unsigned long counts[] = {dataSorter->GetnPointsGlobal(), nElemGlobal, nConnGlobal};
    const char* names[] = {"NumberOfPoints", "NumberOfCells", "NumberOfConnectivityIds"};
    for (int i = 0; i < 3; i++)
      WriteArray(root, names[i], H5T_NATIVE_ULONG, H5T_STD_I64LE, &counts[i], rank == MASTER_NODE, 1, 0);

    /*--- The list of time steps grows by one value per time step. ---*/

    CHandle steps = CreateGroup(file, pathSteps);
    const long long nSteps = 0;
    WriteAttribute(steps, "NSteps", H5T_STD_I64LE, H5T_NATIVE_LLONG, {}, &nSteps);

    const hsize_t unlimited = H5S_UNLIMITED, chunk = plannedSteps;
    CHandle space = CreateSpace({0}, &unlimited);
    CHandle properties(H5Pcreate(H5P_DATASET_CREATE), H5Pclose, "dataset properties");
    Check(H5Pset_chunk(properties, 1, &chunk), "chunks");
    CHandle values(H5Dcreate2(file, pathValues, H5T_IEEE_F64LE, space, H5P_DEFAULT, properties, H5P_DEFAULT), H5Dclose,
                   pathValues);

    CHandle su2 = CreateGroup(file, pathSU2);
    WriteAttribute(su2, "Fields", GetFieldSignature());
    const double shift = 0.0;
    WriteAttribute(su2, "TimeShift", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, {}, &shift);
  }
  file.Close();
}

bool CParaviewHDFFileWriter::CanContinue(const string& filename) const {
  int valid = 0;

  if (rank == MASTER_NODE) {
    CSilence silence;
    const hid_t id = H5Fopen(filename.c_str(), H5F_ACC_RDONLY, FileAccess(false));
    if (id >= 0) {
      CHandle file(id, H5Fclose, filename.c_str());
      if (H5Lexists(file, pathSU2, H5P_DEFAULT) > 0 && H5Lexists(file, pathIterations, H5P_DEFAULT) > 0) {
        CHandle su2(H5Gopen2(file, pathSU2, H5P_DEFAULT), H5Gclose, pathSU2);
        const auto read = [&](const char* name) { return ReadSerialArray<uint64_t>(file, name, H5T_NATIVE_UINT64)[0]; };
        valid = ReadTextAttribute(su2, "Fields") == GetFieldSignature() &&
                read("/VTKHDF/NumberOfPoints") == dataSorter->GetnPointsGlobal() &&
                read("/VTKHDF/NumberOfCells") == dataSorter->GetnElemGlobal() &&
                read("/VTKHDF/NumberOfConnectivityIds") == dataSorter->GetnConnGlobal();
      }
    }
  }
  SU2_MPI::Bcast(&valid, 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());
  if (valid == 0) return false;

  /*--- Compare the coordinates relative to the size of the mesh. ---*/

  const auto coordinates = GetCoordinates();
  vector<passivedouble> existing(coordinates.size());
  {
    CHandle file = OpenFile(filename, H5F_ACC_RDONLY, true);
    CHandle points = OpenDataset(file, "/VTKHDF/Points");
    TransferAll(false, points, H5T_NATIVE_DOUBLE, existing.data(), dataSorter->GetnPoints(),
                dataSorter->GetnPointCumulative(rank), 3);
  }
  passivedouble localMax = 0.0, maxCoordinate = 0.0;
  for (const auto x : coordinates) localMax = std::fmax(localMax, std::fabs(x));
  SU2_MPI::Allreduce(&localMax, &maxCoordinate, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
  const passivedouble tolerance = 8.0 * std::numeric_limits<passivedouble>::epsilon() * maxCoordinate;

  int equal = std::equal(coordinates.begin(), coordinates.end(), existing.begin(),
                         [&](passivedouble a, passivedouble b) { return std::fabs(a - b) <= tolerance; });
  int allEqual = 0;
  SU2_MPI::Allreduce(&equal, &allEqual, 1, MPI_INT, MPI_MIN, SU2_MPI::GetComm());
  return allEqual != 0;
}

void CParaviewHDFFileWriter::AddTimeStep(const string& filename) const {
  CHandle file = OpenFile(filename, H5F_ACC_RDWR, false);
  CHandle steps(H5Gopen2(file, pathSteps, H5P_DEFAULT), H5Gclose, pathSteps);
  CHandle su2(H5Gopen2(file, pathSU2, H5P_DEFAULT), H5Gclose, pathSU2);

  long long nSteps = 0;
  ReadAttribute(steps, "NSteps", H5T_NATIVE_LLONG, &nSteps);
  const auto times = ReadSerialArray<double>(file, pathValues, H5T_NATIVE_DOUBLE);

  /*--- The first nSteps iterations were written, the other ones are expected to follow. ---*/

  vector<int64_t> iterations;
  if (nSteps > 0) iterations = ReadSerialArray<int64_t>(file, pathIterations, H5T_NATIVE_INT64);

  /*--- A restarted run replaces the time steps from its first iteration on. ---*/

  if (series.firstWrite) {
    while (nSteps > 0 && iterations[nSteps - 1] >= series.startIter) --nSteps;
  }
  const auto position = static_cast<size_t>(nSteps);

  /*--- The physical time restarts from zero in a restarted run, shift it such that the series continues. ---*/

  double shift = 0.0;
  ReadAttribute(su2, "TimeShift", H5T_NATIVE_DOUBLE, &shift);
  if (position == 0) {
    shift = series.restart ? series.timeIter * series.timeStep - series.time : 0.0;
  } else if (series.firstWrite || series.time + shift <= times[position - 1]) {
    shift = times[position - 1] + (series.timeIter - iterations[position - 1]) * series.timeStep - series.time;
  }
  WriteAttribute(su2, "TimeShift", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, {}, &shift);

  if (position >= iterations.size() || iterations[position] != series.timeIter) {
    /*--- Refer to the files of the written time steps and of the ones expected next. Files that do not exist yet are
     not read, because the number of time steps is only increased when their data is complete. ---*/

    const auto interval =
        (series.firstWrite || position == 0) ? series.interval : series.timeIter - iterations[position - 1];
    iterations.resize(position);
    for (size_t i = 0; i < plannedSteps; i++) iterations.push_back(series.timeIter + i * interval);

    WriteAttribute(steps, "NSteps", H5T_STD_I64LE, H5T_NATIVE_LLONG, {}, &nSteps);
    for (const char* name : {pathPointData, pathIterations, "/VTKHDF/Steps/PointDataOffsets",
                             "/VTKHDF/Steps/PartOffsets", "/VTKHDF/Steps/NumberOfParts", "/VTKHDF/Steps/PointOffsets",
                             "/VTKHDF/Steps/CellOffsets", "/VTKHDF/Steps/ConnectivityIdOffsets"}) {
      if (Check(H5Lexists(file, name, H5P_DEFAULT), name) > 0) Check(H5Ldelete(file, name, H5P_DEFAULT), name);
    }

    /*--- All time steps use the same mesh, so their offsets in the mesh arrays are 0. ---*/

    const auto nEntries = iterations.size();
    const vector<int64_t> zeros(nEntries, 0), ones(nEntries, 1);
    WriteSerialArray(file, pathIterations, iterations);
    WriteSerialArray(steps, "PartOffsets", zeros);
    WriteSerialArray(steps, "NumberOfParts", ones);
    WriteSerialArray(steps, "PointOffsets", zeros);
    WriteSerialArray(steps, "CellOffsets", zeros, 1, true);
    WriteSerialArray(steps, "ConnectivityIdOffsets", zeros, 1, true);

    const hsize_t nPoint = dataSorter->GetnPointsGlobal();
    vector<int64_t> offsets(nEntries);
    for (size_t i = 0; i < nEntries; i++) offsets[i] = i * nPoint;

    /*--- The names of the step files are relative to the master file. ---*/

    vector<string> stepFiles;
    stepFiles.reserve(nEntries);
    for (const auto iteration : iterations) {
      string name = series.stepName(iteration) + fileExt;
      name.erase(0, name.find_last_of('/') + 1);
      stepFiles.push_back(std::move(name));
    }

    CHandle pointData = CreateGroup(file, pathPointData);
    CHandle pointDataOffsets = CreateGroup(steps, "PointDataOffsets");

    for (const auto& field : fields) {
      const auto count = Dimensions(nPoint, field.XMLComponents());
      CHandle space = CreateSpace(Dimensions(nEntries * nPoint, field.XMLComponents()));
      CHandle stepSpace = CreateSpace(count);
      CHandle properties(H5Pcreate(H5P_DATASET_CREATE), H5Pclose, "dataset properties");
      const double missing = std::numeric_limits<double>::quiet_NaN();
      Check(H5Pset_fill_value(properties, H5T_NATIVE_DOUBLE, &missing), "fill value");

      vector<hsize_t> start(count.size(), 0);
      for (size_t i = 0; i < nEntries; i++) {
        start[0] = i * nPoint;
        Check(H5Sselect_hyperslab(space, H5S_SELECT_SET, start.data(), nullptr, count.data(), nullptr), "selection");
        Check(H5Pset_virtual(properties, space, stepFiles[i].c_str(), field.name.c_str(), stepSpace),
              "virtual dataset");
      }
      Check(H5Sselect_all(space), "selection");
      CHandle dataset(H5Dcreate2(pointData, field.name.c_str(), RealType(doublePrecision), space, H5P_DEFAULT,
                                 properties, H5P_DEFAULT),
                      H5Dclose, field.name.c_str());
      WriteSerialArray(pointDataOffsets, field.name.c_str(), offsets);
    }
  }

  /*--- Add the time and then the time step. ---*/

  {
    CHandle values = OpenDataset(file, pathValues);
    const hsize_t newSize = position + 1, start = position, count = 1;
    Check(H5Dset_extent(values, &newSize), pathValues);
    CHandle space(H5Dget_space(values), H5Sclose, pathValues);
    Check(H5Sselect_hyperslab(space, H5S_SELECT_SET, &start, nullptr, &count, nullptr), pathValues);
    CHandle memSpace = CreateSpace({1});
    const double time = series.time + shift;
    Check(H5Dwrite(values, H5T_NATIVE_DOUBLE, memSpace, space, H5P_DEFAULT, &time), pathValues);
  }
  ++nSteps;
  WriteAttribute(steps, "NSteps", H5T_STD_I64LE, H5T_NATIVE_LLONG, {}, &nSteps);

  steps.Close();
  su2.Close();
  file.Close();
}

#endif  // HAVE_CGNS
