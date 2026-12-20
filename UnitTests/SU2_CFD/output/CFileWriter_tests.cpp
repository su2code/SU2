/*!
 * \file CFileWriter_tests.cpp
 * \brief Tests of the size, time and bandwidth accounting of the parallel file writers.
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

#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdio>
#include <random>
#include <sstream>
#include <string>
#include <thread>

#include "../../../SU2_CFD/include/output/COutput.hpp"
#include "../../../SU2_CFD/include/output/filewriter/CFileWriter.hpp"

namespace {

/*--- Gives access to the low level write functions of the base class. ---*/
class CTestFileWriter final : public CFileWriter {
 public:
  CTestFileWriter() : CFileWriter(".bin") {}
  using CFileWriter::CloseMPIFile;
  using CFileWriter::DetermineFilesize;
  using CFileWriter::OpenMPIFile;
  using CFileWriter::WriteMPIBinaryData;
  using CFileWriter::WriteMPIBinaryDataAll;
  using CFileWriter::WriteMPIString;
};

class CTestElementCounts final : public CParallelDataSorter {
 public:
  explicit CTestElementCounts(unsigned long nLocalElem) : CParallelDataSorter(nullptr, {}) {
    nElemPerType[TypeMap.at(LINE)] = nLocalElem;
    SetTotalElements();
  }
};

}  // namespace

TEST_CASE("COMPACT keeps solution fields when the restart uses the volume sorter", "[Output]") {
  struct TestOutput : COutput {
    using COutput::COutput;
    using COutput::volumeFieldNames;
    void SetVolumeOutputFields(CConfig*) override {
      AddVolumeOutput("COORD-X", "x", "COORDINATES", "");
      AddVolumeOutput("DENSITY", "Density", "SOLUTION", "");
      AddVolumeOutput("PRESSURE", "Pressure", "PRIMITIVE", "");
    }
  };

  std::stringstream options;
  options << "SOLVER= EULER\nVOLUME_OUTPUT= (COMPACT, PRIMITIVE)\n";
  std::vector<std::string> expected = {"x", "Density", "Pressure"};
  SECTION("Binary restart alongside surface output") {
    options << "WRT_RESTART_COMPACT= NO\nOUTPUT_FILES= (SURFACE_CSV, RESTART)\n";
  }
  SECTION("ASCII restart") { options << "WRT_RESTART_COMPACT= NO\nOUTPUT_FILES= (RESTART_ASCII)\n"; }
  SECTION("CSV restart") { options << "WRT_RESTART_COMPACT= NO\nOUTPUT_FILES= (CSV)\n"; }
  SECTION("Separate restart sorter") {
    options << "WRT_RESTART_COMPACT= YES\nOUTPUT_FILES= (RESTART)\n";
    expected = {"x", "Pressure"};
  }
  SECTION("Surface output only") {
    options << "WRT_RESTART_COMPACT= NO\nOUTPUT_FILES= (SURFACE_CSV)\n";
    expected = {"x", "Pressure"};
  }
  CConfig config(options, SU2_COMPONENT::SU2_CFD, false);
  TestOutput output(&config, 2, false);
  output.PreprocessVolumeOutput(&config);
  CHECK(output.volumeFieldNames == expected);
}

TEST_CASE("Int count limits of the output", "[Output]") {
  CHECK(CParallelDataSorter::FitsIntCount(INT_MAX));
  CHECK_FALSE(CParallelDataSorter::FitsIntCount(INT_MAX + 1ul));
  CHECK(CParallelDataSorter::FitsIntCount(INT_MAX / 8, 8));
  CHECK_FALSE(CParallelDataSorter::FitsIntCount(INT_MAX / 8 + 1, 8));
  CHECK(CParallelDataSorter::FitsIntCount(0, 0));
}

TEST_CASE("Output cell offsets can exceed INT_MAX", "[Output]") {
  const auto rank = static_cast<unsigned long>(SU2_MPI::GetRank());
  const auto size = static_cast<unsigned long>(SU2_MPI::GetSize());
  const auto nGlobalElem = INT_MAX + 1ul;
  const auto evenShare = nGlobalElem / size, remainder = nGlobalElem % size;
  CTestElementCounts sorter(evenShare + (rank < remainder));
  CHECK(sorter.GetnElemGlobal() == nGlobalElem);
  CHECK(sorter.GetnElemCumulative(rank) == rank * evenShare + std::min(rank, remainder));
  CHECK(sorter.GetnElemCumulative(size) == nGlobalElem);
}

TEST_CASE("File writer accounting", "[Output]") {
  const int rank = SU2_MPI::GetRank(), size = SU2_MPI::GetSize();
  unsigned long runId[2] = {};
  if (rank == MASTER_NODE) {
    runId[0] = static_cast<unsigned long>(std::chrono::steady_clock::now().time_since_epoch().count());
    runId[1] = std::random_device{}();
  }
  SU2_MPI::Bcast(runId, 2, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
  const std::string fileName = "file_writer_accounting_" + std::to_string(runId[0]) + "_" + std::to_string(runId[1]);

  CTestFileWriter writer;
  writer.OpenMPIFile(fileName);

  /*--- A header written by one rank, then 3 bytes from each rank except the last (with MPI). ---*/
  const int header = 123;
  writer.WriteMPIString("H", MASTER_NODE);
  writer.WriteMPIBinaryData(&header, sizeof(header), MASTER_NODE);
  const char bytes[] = {'a', 'b', 'c'};
  const auto writingRanks = size > 1 ? size - 1 : size;
  const auto localBytes = rank < writingRanks ? sizeof(bytes) : 0;
  writer.WriteMPIBinaryDataAll(localBytes > 0 ? bytes : nullptr, localBytes, sizeof(bytes) * writingRanks,
                               sizeof(bytes) * rank);

  /*--- Work between the writes and the close is part of the write time. ---*/
  std::this_thread::sleep_for(std::chrono::milliseconds(80));
  writer.CloseMPIFile();

  const auto fileSize = SU2_TYPE::GetValue(writer.GetFilesize());
  const auto usedTime = SU2_TYPE::GetValue(writer.GetUsedTime());

  /*--- The header is counted once, not once per rank. ---*/
  CHECK(fileSize == 1 + sizeof(header) + sizeof(bytes) * writingRanks);
  CHECK(usedTime >= 0.075);
  CHECK(SU2_TYPE::GetValue(writer.GetBandwidth()) == Approx(fileSize / (1.0e6 * usedTime)));

  SU2_MPI::Barrier(SU2_MPI::GetComm());
  if (rank == MASTER_NODE) CHECK(writer.DetermineFilesize(fileName + ".bin") == fileSize);

  writer.OpenMPIFile(fileName, true);
  writer.WriteMPIString("X", MASTER_NODE);
  writer.CloseMPIFile();
  CHECK(SU2_TYPE::GetValue(writer.GetFilesize()) == 1);
  SU2_MPI::Barrier(SU2_MPI::GetComm());
  if (rank == MASTER_NODE) {
    CHECK(writer.DetermineFilesize(fileName + ".bin") == fileSize + 1);
    CHECK(std::remove((fileName + ".bin").c_str()) == 0);
    CHECK(writer.DetermineFilesize(fileName + ".bin") == 0);
  }
}
