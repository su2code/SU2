/*!
 * \file CFlowOutput_volume_ad_tests.cpp
 * \brief Unit tests for the derivatives of the volume averages and integrals of the custom outputs.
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

#include "../../../SU2_CFD/include/output/CFlowCompOutput.hpp"
#include "../../../SU2_CFD/include/variables/CPrimitiveIndices.hpp"
#include "../../UnitQuadTestCase.hpp"

TEST_CASE("Derivatives of volume outputs", "[Custom outputs]") {
  UnitQuadTestCase test;
  test.SetOption("KIND_VERIFICATION_SOLUTION= NO_VERIFICATION_SOLUTION");
  test.AddOption("HISTORY_OUTPUT= CUSTOM");
  test.AddOption(
      "CUSTOM_OUTPUTS= 'integral : VolumeInt{pow(TEMPERATURE, 2)}[]; average : VolumeAvg{pow(TEMPERATURE, 2)}[]'");
  test.InitConfig();
  test.InitGeometry();
  test.InitSolver();

  auto& geoNodes = *test.geometry->nodes;
  auto* nodes = test.solver[FLOW_SOL]->GetNodes();
  const auto index = CPrimitiveIndices<unsigned long>(false, false, 3, 0).Temperature();

  CFlowCompOutput output(test.config.get(), 3);
  output.PreprocessHistoryOutput(test.config.get(), false);

  /*--- The interior point at the center of the 5 x 5 x 5 mesh and a corner. The domain has unit volume. ---*/
  for (const auto iPoint : {62ul, 0ul}) {
    const auto volume = SU2_TYPE::GetValue(geoNodes.GetVolume(iPoint));

    for (const bool average : {false, true}) {
      for (auto jPoint = 0ul; jPoint < test.geometry->GetnPoint(); ++jPoint) nodes->SetPrimitive(jPoint, index, 3.0);

      AD::StartRecording();
      su2double temperature = 5.0;
      AD::RegisterInput(temperature);
      AD::RegisterInput(geoNodes.GetVolume(iPoint));
      nodes->SetPrimitive(iPoint, index, temperature);
      output.SetObjectiveFunctionValues(test.geometry.get(), test.solver, test.config.get());
      su2double result = output.GetHistoryFieldValue(average ? "average" : "integral");
      AD::RegisterOutput(result);
      AD::StopRecording();
      SU2_TYPE::SetDerivative(result, 1.0);
      AD::ComputeAdjoint();

      const auto value = SU2_TYPE::GetValue(result);
      CHECK(value == Approx(9 + volume * (25 - 9)));
      CHECK(SU2_TYPE::GetDerivative(temperature) == Approx(volume * 2 * 5));
      CHECK(SU2_TYPE::GetDerivative(geoNodes.GetVolume(iPoint)) == Approx(average ? 25 - value : 25));
      AD::Reset();
      geoNodes.SetVolume(iPoint, volume);
    }
  }
}
