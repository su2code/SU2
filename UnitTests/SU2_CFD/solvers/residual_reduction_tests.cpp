/*!
 * \file residual_reduction_tests.cpp
 * \brief Unit tests for CSolver maximum residual location reductions and tie-breaking.
 * \version 8.5.0 "Harrier"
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
#include <sstream>
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/solvers/CEulerSolver.hpp"

namespace {

struct SolverAccessor : public CEulerSolver {
  using CSolver::AddRes_Max;
  using CSolver::SetResToZero;
};

void InitEulerBox(UnitQuadTestCase& test) {
  test.config_options =
      "SOLVER= EULER\nMACH_NUMBER= 0.5\n"
      "MESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= 5,5,5\n"
      "MARKER_EULER= (x_minus,x_plus,y_minus,y_plus)\n";
  std::stringstream ss(test.config_options);
  test.config = std::make_unique<CConfig>(ss, SU2_COMPONENT::SU2_CFD, false);
  test.InitGeometry();
  test.solver =
      CSolverFactory::CreateSolverContainer(test.config->GetKind_Solver(), test.config.get(), test.geometry.get(), 0);
}

}  // namespace

TEST_CASE("AddRes_Max breaks ties deterministically and SetResToZero resets coords", "[ResidualReduction]") {
  UnitQuadTestCase test;
  InitEulerBox(test);
  auto* flow = static_cast<SolverAccessor*>(test.solver[FLOW_SOL]);

  const su2double coordA[2] = {0.1, 0.9};
  const su2double coordB[2] = {0.8, 0.2};

  flow->SetResToZero();
  flow->AddRes_Max(0, 5.0, 10, coordA);
  flow->AddRes_Max(0, 5.0, 25, coordB);
  flow->AddRes_Max(0, 5.0, 12, coordA);

  CHECK(flow->GetPoint_Max(0) == 25);
  CHECK(flow->GetPoint_Max_Coord(0)[0] == Approx(0.8));
  CHECK(flow->GetPoint_Max_Coord(0)[1] == Approx(0.2));

  flow->SetResToZero();
  CHECK(flow->GetPoint_Max(0) == 0);
  CHECK(flow->GetPoint_Max_Coord(0)[0] == Approx(0.0));
  CHECK(flow->GetPoint_Max_Coord(0)[1] == Approx(0.0));
}

TEST_CASE("SetResidual_RMS keeps winning point coordinates on ties and global index zero", "[ResidualReduction]") {
  UnitQuadTestCase test;
  InitEulerBox(test);
  auto* flow = static_cast<SolverAccessor*>(test.solver[FLOW_SOL]);

  const int rank = SU2_MPI::GetRank();
  const int size = SU2_MPI::GetSize();

  flow->SetResToZero();
  if (size > 1) {
    if (rank == 0) {
      const su2double coord0[2] = {0.1, 0.9};
      const su2double coordZeroIdx[2] = {0.25, 0.75};
      flow->AddRes_Max(0, 5.0, 10, coord0);
      flow->AddRes_Max(1, 10.0, 0, coordZeroIdx);
    } else {
      const su2double coord1[2] = {0.8, 0.2};
      const su2double coordLoser[2] = {0.9, 0.1};
      flow->AddRes_Max(0, 5.0, 50, coord1);
      flow->AddRes_Max(1, 5.0, 99, coordLoser);
    }
  } else {
    const su2double coord1[2] = {0.8, 0.2};
    const su2double coordZeroIdx[2] = {0.25, 0.75};
    flow->AddRes_Max(0, 5.0, 50, coord1);
    flow->AddRes_Max(1, 10.0, 0, coordZeroIdx);
  }

  flow->SetResidual_RMS(test.geometry.get(), test.config.get(), true);

  CHECK(flow->GetPoint_Max(0) == 50);
  CHECK(flow->GetPoint_Max_Coord(0)[0] == Approx(0.8));
  CHECK(flow->GetPoint_Max_Coord(0)[1] == Approx(0.2));

  CHECK(flow->GetPoint_Max(1) == 0);
  CHECK(flow->GetPoint_Max_Coord(1)[0] == Approx(0.25));
  CHECK(flow->GetPoint_Max_Coord(1)[1] == Approx(0.75));
}
