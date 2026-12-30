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
#include "catch.hpp"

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

  explicit VolumeOutputTestCase(const std::string& customOutputs) {
    SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
    SetOption("MESH_BOX_SIZE= 5, 4, 3");
    SetOption("MESH_BOX_LENGTH= 4, 3, 1");
    AddOption("CUSTOM_OUTPUTS= '" + customOutputs + "'");
    AddOption("HISTORY_OUTPUT= CUSTOM");
    AddOption("SCREEN_OUTPUT= INNER_ITER");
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

    cout.rdbuf(nullptr);
    output = std::make_unique<CFlowCompOutput>(config.get(), nDim);
    output->PreprocessHistoryOutput(config.get(), false);
    output->SetObjectiveFunctionValues(geometry.get(), solver, config.get());
    cout.rdbuf(orig_buf);
  }

  double Value(const std::string& name) const { return SU2_TYPE::GetValue(output->GetHistoryFieldValue(name)); }
};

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
