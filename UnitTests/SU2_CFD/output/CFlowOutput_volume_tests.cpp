/*!
 * \file CFlowOutput_volume_tests.cpp
 * \brief Unit tests for the volume averages and integrals of the custom outputs.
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

#include <cstdio>
#include <fstream>
#include <memory>
#include <string>

#include "../../../SU2_CFD/include/output/CFlowCompOutput.hpp"
#include "../../../SU2_CFD/include/variables/CPrimitiveIndices.hpp"
#include "../../UnitQuadTestCase.hpp"

namespace {

/*!
 * \brief Box (or rectangle) with a linear temperature field. The nodal values and dual volumes used by the outputs
 * integrate this field exactly, so the results can be compared with analytic values.
 */
struct VolumeOutputTestCase : UnitQuadTestCase {
  std::unique_ptr<CFlowCompOutput> output;
  const std::string regionsFile = "volume_regions_test.txt";

  explicit VolumeOutputTestCase(const std::string& customOutputs) {
    SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
    SetOption("MESH_BOX_SIZE= 5, 4, 3");
    SetOption("MESH_BOX_LENGTH= 4, 3, 1");
    AddOption("CUSTOM_OUTPUTS= '" + customOutputs + "'");
    AddOption("HISTORY_OUTPUT= CUSTOM");
    AddOption("SCREEN_OUTPUT= INNER_ITER");
  }

  ~VolumeOutputTestCase() {
    if (SU2_MPI::GetRank() == MASTER_NODE) std::remove(regionsFile.c_str());
  }

  void SetRegions(const std::string& regions) {
    if (SU2_MPI::GetRank() == MASTER_NODE) std::ofstream(regionsFile) << regions;
    SU2_MPI::Barrier(SU2_MPI::GetComm());
    AddOption("VOLUME_REGIONS_FILENAME= " + regionsFile);
  }

  static su2double Temperature(const su2double* coord) { return 300 + 10 * coord[0] - 4 * coord[1]; }

  void Compute() {
    InitConfig();
    InitGeometry(true);
    InitSolver();

    const auto nDim = geometry->GetnDim();
    const auto index = CPrimitiveIndices<unsigned long>(false, false, nDim, 0).Temperature();
    auto* nodes = solver[FLOW_SOL]->GetNodes();
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
      nodes->SetPrimitive(iPoint, index, Temperature(geometry->nodes->GetCoord(iPoint)));
    }

    InitOutput();
    output->SetObjectiveFunctionValues(geometry.get(), solver, config.get());
  }

  void InitOutput() {
    cout.rdbuf(nullptr);
    output = std::make_unique<CFlowCompOutput>(config.get(), geometry->GetnDim());
    output->PreprocessHistoryOutput(config.get(), false);
    cout.rdbuf(orig_buf);
  }

  double Value(const std::string& name) const { return SU2_TYPE::GetValue(output->GetHistoryFieldValue(name)); }
};

/*--- The mesh is numbered in x, then y, then z, with 5 x 4 x 3 points and a dual volume of 0.5 for interior points.
 * ---*/
const std::string regions =
    "% Comments and blank lines are ignored.\n\n"
    "REGION_TAG= core\nREGION_POINTS= 3\n26 % on the right of the index\n27 28\n"
    "REGION_TAG= edge\nREGION_POINTS= 4\n27\n0\n0\n59\n";

void CheckRegionError(const std::string& contents,
                      const std::string& customOutput = "a : VolumeAvg{TEMPERATURE}[core]") {
  VolumeOutputTestCase test(customOutput);
  test.SetRegions(contents);
  test.Compute();
}

}  // namespace

TEST_CASE("Volume outputs over the domain", "[Custom outputs]") {
  VolumeOutputTestCase test(
      "volume : VolumeInt{1}[]; integral : VolumeInt{TEMPERATURE}[]; average : VolumeAvg{TEMPERATURE}[];"
      "variance : VolumeAvg{pow(TEMPERATURE - average, 2)}[]");
  test.Compute();

  /*--- The domain is 4 x 3 x 1 and the temperature at the center is 314. ---*/
  CHECK(test.Value("volume") == Approx(12.0));
  CHECK(test.Value("integral") == Approx(12.0 * 314.0));
  CHECK(test.Value("average") == Approx(314.0));

  /*--- Trapezoidal rule, with 4 cells in x and 3 in y, of the square of the difference to the average. ---*/
  CHECK(test.Value("variance") == Approx(100 * 1.5 + 16 * 0.916666666666667));
}

TEST_CASE("Volume outputs of axisymmetric flows", "[Custom outputs]") {
  VolumeOutputTestCase test("volume : VolumeInt{1}[]; average : VolumeAvg{TEMPERATURE}[]");
  test.SetOption("MESH_FORMAT= RECTANGLE");
  test.SetOption("MARKER_CUSTOM= ( x_minus, x_plus )");
  test.AddOption("AXISYMMETRIC= YES");
  test.Compute();

  /*--- Cylinder of radius 3 and length 4. The average of y is (0 * 0.5 + 1 + 4 + 9 * 0.5) / (1 + 2 + 3 * 0.5). ---*/
  CHECK(test.Value("volume") == Approx(PI_NUMBER * 9.0 * 4.0));
  CHECK(test.Value("average") == Approx(300 + 10 * 2.0 - 4 * 9.5 / 4.5));
}

TEST_CASE("Volume outputs over regions of axisymmetric flows", "[Custom outputs]") {
  VolumeOutputTestCase test(
      "v_axis : VolumeInt{1}[axis]; v_ring : VolumeInt{1}[ring]; t_ring : VolumeAvg{TEMPERATURE}[ring];"
      "t_both : VolumeAvg{TEMPERATURE}[axis, ring]; v_outer : VolumeInt{1}[outer]");
  test.SetOption("MESH_FORMAT= RECTANGLE");
  test.SetOption("MARKER_CUSTOM= ( x_minus, x_plus )");
  test.AddOption("AXISYMMETRIC= YES");

  /*--- Points at x = 1 and 2, for y = 0, 1, and 3. ---*/
  test.SetRegions(
      "REGION_TAG= axis\nREGION_POINTS= 2\n1 2\nREGION_TAG= ring\nREGION_POINTS= 2\n6 7\n"
      "REGION_TAG= outer\nREGION_POINTS= 2\n16 17\n");
  test.Compute();

  /*--- The volume between y = 0.5 and 1.5 is exact, points on the axis have no weight. ---*/
  CHECK(test.Value("v_axis") == 0);
  CHECK(test.Value("v_ring") == Approx(2 * PI_NUMBER * (1.5 * 1.5 - 0.5 * 0.5)));
  CHECK(test.Value("t_ring") == Approx(300 + 10 * 1.5 - 4));
  CHECK(test.Value("t_both") == Approx(300 + 10 * 1.5 - 4));

  /*--- The dual volumes of the outermost points are between y = 2.5 and 3, but the radius of the points is used. ---*/
  CHECK(test.Value("v_outer") == Approx(2 * 0.5 * 2 * PI_NUMBER * 3));
}

TEST_CASE("Volume outputs over regions", "[Custom outputs]") {
  VolumeOutputTestCase test(
      "v_core : VolumeInt{1}[core]; t_core : VolumeAvg{TEMPERATURE}[core]; v_edge : VolumeInt{1}[edge];"
      "t_edge : VolumeAvg{TEMPERATURE}[edge]; v_both : VolumeInt{1}[core, edge]; t_both : VolumeInt{TEMPERATURE}[edge, "
      "core]");
  test.SetRegions(regions);
  test.Compute();

  /*--- Points 26, 27, 28 are at x = 1, 2, 3 and y = 1. ---*/
  CHECK(test.Value("v_core") == Approx(1.5));
  CHECK(test.Value("t_core") == Approx(316.0));

  /*--- The corners 0 (300 K) and 59 (328 K) have 1/8 of the volume of an interior point, repeated points count once.
   * ---*/
  CHECK(test.Value("v_edge") == Approx(0.625));
  CHECK(test.Value("t_edge") == Approx((0.5 * 316 + 0.0625 * (300 + 328)) / 0.625));

  /*--- Point 27 is in both regions. ---*/
  CHECK(test.Value("v_both") == Approx(1.625));
  CHECK(test.Value("t_both") == Approx(1.5 * 316 + 0.0625 * (300 + 328)));
}

TEST_CASE("Volume outputs do not count points twice", "[Custom outputs]") {
  VolumeOutputTestCase test(
      "v_all : VolumeInt{1}[]; v_region : VolumeInt{1}[all]; t_region : VolumeInt{TEMPERATURE}[all]");

  /*--- With all points in the region, any domain decomposition has points of the region in the halo layers. ---*/
  std::string allPoints = "REGION_TAG= all\nREGION_POINTS= 60\n";
  for (auto i = 0; i < 60; ++i) allPoints += std::to_string(i) + "\n";
  test.SetRegions(allPoints);
  test.Compute();

  CHECK(test.Value("v_region") == Approx(12.0));
  CHECK(test.Value("t_region") == Approx(12.0 * 314.0));

  /*--- The volume on the other side of periodic boundaries is already counted by the matching points. ---*/
  for (auto iPoint = 0ul; iPoint < test.geometry->GetnPoint(); ++iPoint) {
    test.geometry->nodes->SetPeriodicVolume(iPoint, 0.25);
  }
  test.output->SetObjectiveFunctionValues(test.geometry.get(), test.solver, test.config.get());
  CHECK(test.Value("v_all") == Approx(12.0));
  CHECK(test.Value("v_region") == Approx(12.0));
}

TEST_CASE("Volume outputs during the startup of full multigrid", "[Custom outputs]") {
  VolumeOutputTestCase test("v_all : VolumeInt{1}[]; t_core : VolumeAvg{TEMPERATURE}[core]");
  test.SetRegions(regions);
  test.Compute();

  /*--- The regions are only known for the finest grid, the entire domain is used on the coarse grids. ---*/
  test.InitOutput();
  test.geometry->SetMGLevel(MESH_1);
  test.output->SetObjectiveFunctionValues(test.geometry.get(), test.solver, test.config.get());
  CHECK(test.Value("v_all") == Approx(12.0));
  CHECK(test.Value("t_core") == Approx(314.0));

  test.geometry->SetMGLevel(MESH_0);
  test.output->SetObjectiveFunctionValues(test.geometry.get(), test.solver, test.config.get());
  CHECK(test.Value("v_all") == Approx(12.0));
  CHECK(test.Value("t_core") == Approx(316.0));
}

/*--- Hidden tests that stop with an error, see check_volume_regions_errors.py. ---*/

TEST_CASE("Volume regions without file", "[.VolumeRegionsNoFile]") {
  VolumeOutputTestCase test("a : VolumeAvg{TEMPERATURE}[core]");
  test.Compute();
}

TEST_CASE("Volume regions file not found", "[.VolumeRegionsFileNotFound]") {
  VolumeOutputTestCase test("a : VolumeAvg{TEMPERATURE}[core]");
  test.AddOption("VOLUME_REGIONS_FILENAME= not_a_file.txt");
  test.Compute();
}

TEST_CASE("Volume region not defined", "[.VolumeRegionsUnknownName]") {
  CheckRegionError(regions, "a : VolumeAvg{TEMPERATURE}[wake]");
}

TEST_CASE("Volume region defined twice", "[.VolumeRegionsRepeatedName]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 1\n1\nREGION_TAG= core\nREGION_POINTS= 1\n2\n");
}

TEST_CASE("Volume region without points", "[.VolumeRegionsEmpty]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 0\n");
}

TEST_CASE("Volume region with an index that is not in the mesh", "[.VolumeRegionsInvalidIndex]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 1\n60\n");
}

TEST_CASE("Volume region with a negative index", "[.VolumeRegionsNegativeIndex]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 1\n-1\n");
}

TEST_CASE("Volume region with fewer points than specified", "[.VolumeRegionsMissingPoints]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 3\n1\n2\n");
}

TEST_CASE("Volume region with more points than specified", "[.VolumeRegionsExtraPoints]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 1\n1\n2\n");
}

TEST_CASE("Volume region on the axis of symmetry", "[.VolumeRegionsZeroVolume]") {
  VolumeOutputTestCase test("a : VolumeAvg{TEMPERATURE}[axis]");
  test.SetOption("MESH_FORMAT= RECTANGLE");
  test.SetOption("MARKER_CUSTOM= ( x_minus, x_plus )");
  test.AddOption("AXISYMMETRIC= YES");
  test.SetRegions("REGION_TAG= axis\nREGION_POINTS= 2\n1 2\n");
  test.Compute();
}

TEST_CASE("Volume region with an index that is not an integer", "[.VolumeRegionsNotInteger]") {
  CheckRegionError("REGION_TAG= core\nREGION_POINTS= 1\n1.5\n");
}
