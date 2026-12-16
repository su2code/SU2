/*!
 * \file CAnalyzeSurface_tests.cpp
 * \brief Tests for MARKER_ANALYZE momentum distortion and secondary/uniformity ratios.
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

#include <cmath>
#include <limits>
#include <string>

#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/output/CFlowOutput.hpp"
#include "../../../SU2_CFD/include/solvers/CSolver.hpp"

namespace {

class CAnalyzeSurfaceTestOutput final : public CFlowOutput {
 public:
  CAnalyzeSurfaceTestOutput(const CConfig* config, unsigned short nDim) : CFlowOutput(config, nDim, false) {}
  using CFlowOutput::SetAnalyzeSurface;
  void SetHistoryOutputFields(CConfig* config) override { AddAnalyzeSurfaceOutput(config); }
};

void SetMarkerPrimitives(CGeometry* geometry, const CConfig* config, CVariable* nodes, const std::string& tag,
                         su2double vx, su2double vy, su2double vz = 0.0) {
  const auto nDim = geometry->GetnDim();
  for (unsigned short iMarker = 0; iMarker < config->GetnMarker_All(); ++iMarker) {
    if (config->GetMarker_All_TagBound(iMarker) != tag) continue;
    for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); ++iVertex) {
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      nodes->SetPrimitive(iPoint, 0, 288.15);
      nodes->SetPrimitive(iPoint, 1, vx);
      nodes->SetPrimitive(iPoint, 2, vy);
      if (nDim == 3) nodes->SetPrimitive(iPoint, 3, vz);
      nodes->SetPrimitive(iPoint, nDim + 1, 101325.0);
      nodes->SetPrimitive(iPoint, nDim + 2, 1.225);
      nodes->SetPrimitive(iPoint, nDim + 3, 2.5e5);
      nodes->SetPrimitive(iPoint, nDim + 4, 340.0);
    }
  }
}

unsigned short AnalyzeMarkerIndex(const CConfig* config, const std::string& tag) {
  for (unsigned short iMarker = 0; iMarker < config->GetnMarker_Analyze(); ++iMarker) {
    if (config->GetMarker_Analyze_TagBound(iMarker) == tag) return iMarker;
  }
  FAIL("MARKER_ANALYZE does not contain " << tag);
  return 0;
}

}  // namespace

TEST_CASE("Analyze-surface ratios are zero when the denominator is zero or non-finite", "[Output][AnalyzeSurface]") {
  const auto nan = std::numeric_limits<su2double>::quiet_NaN();
  const auto inf = std::numeric_limits<su2double>::infinity();

  CHECK(AnalyzeSurfaceMomentumDistortion(0.0, 0.0, 1.0) == 0.0);
  CHECK(AnalyzeSurfaceMomentumDistortion(1.0, 0.0, 2.0) == 0.0);
  CHECK(AnalyzeSurfaceMomentumDistortion(1.0, nan, 1.0) == 0.0);
  CHECK(AnalyzeSurfaceMomentumDistortion(1.0, inf, 1.0) == 0.0);
  CHECK(SafeAnalyzeSurfaceRatio(0.0, 0.0) == 0.0);
  CHECK(SafeAnalyzeSurfaceRatio(1.0, 0.0) == 0.0);
  CHECK(SafeAnalyzeSurfaceRatio(1.0, nan) == 0.0);
  CHECK(SafeAnalyzeSurfaceRatio(1.0, inf) == 0.0);
  CHECK(AnalyzeSurfaceMomentumDistortion(4.0, 2.0, 1.0) == Approx(0.0));
  CHECK(AnalyzeSurfaceMomentumDistortion(8.0, 2.0, 1.0) == Approx(1.0));
  CHECK(SafeAnalyzeSurfaceRatio(2.0, 4.0) == Approx(0.5));
}

TEST_CASE("MARKER_ANALYZE on a no-slip wall does not NaN distortion totals", "[Output][AnalyzeSurface]") {
  UnitQuadTestCase test;
  test.AddOption("MARKER_ANALYZE= (x_plus, y_minus)");
  test.AddOption("MARKER_ANALYZE_AVERAGE= AREA");
  test.AddOption("HISTORY_OUTPUT= (ITER, FLOW_COEFF, FLOW_COEFF_SURF)");
  test.AddOption("SCREEN_OUTPUT= INNER_ITER");
  test.InitConfig();
  test.InitGeometry();
  test.InitSolver();

  auto* nodes = test.solver[FLOW_SOL]->GetNodes();
  SetMarkerPrimitives(test.geometry.get(), test.config.get(), nodes, "x_plus", 10.0, 1.0);
  SetMarkerPrimitives(test.geometry.get(), test.config.get(), nodes, "y_minus", 0.0, 0.0);

  CAnalyzeSurfaceTestOutput output(test.config.get(), test.geometry->GetnDim());
  output.PreprocessHistoryOutput(test.config.get(), false);
  output.SetAnalyzeSurface(test.solver, test.geometry.get(), test.config.get(), false);

  const auto iOutlet = AnalyzeMarkerIndex(test.config.get(), "x_plus");
  const auto iWall = AnalyzeMarkerIndex(test.config.get(), "y_minus");

  const auto wallDistortion =
      SU2_TYPE::GetValue(output.GetHistoryFieldValuePerSurface("SURFACE_MOM_DISTORTION", iWall));
  const auto wallSecondOverUniform =
      SU2_TYPE::GetValue(output.GetHistoryFieldValuePerSurface("SURFACE_SECOND_OVER_UNIFORM", iWall));
  const auto outletDistortion =
      SU2_TYPE::GetValue(output.GetHistoryFieldValuePerSurface("SURFACE_MOM_DISTORTION", iOutlet));
  const auto outletSecondOverUniform =
      SU2_TYPE::GetValue(output.GetHistoryFieldValuePerSurface("SURFACE_SECOND_OVER_UNIFORM", iOutlet));
  const auto totalDistortion = SU2_TYPE::GetValue(output.GetHistoryFieldValue("SURFACE_MOM_DISTORTION"));
  const auto totalSecondOverUniform = SU2_TYPE::GetValue(output.GetHistoryFieldValue("SURFACE_SECOND_OVER_UNIFORM"));

  CHECK(wallDistortion == 0.0);
  CHECK(wallSecondOverUniform == 0.0);
  CHECK(std::isfinite(outletDistortion));
  CHECK(std::isfinite(outletSecondOverUniform));
  CHECK(std::isfinite(totalDistortion));
  CHECK(std::isfinite(totalSecondOverUniform));
  CHECK(totalDistortion == Approx(outletDistortion + wallDistortion));
  CHECK(totalSecondOverUniform == Approx(outletSecondOverUniform + wallSecondOverUniform));
}
