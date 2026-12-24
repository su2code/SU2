/*!
 * \file incompressible_restart_tests.cpp
 * \brief Restart of incompressible flow with the energy equation disabled.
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
#include <random>
#include <string>
#include "../../UnitQuadTestCase.hpp"

TEST_CASE("Incompressible restart retains the configured temperature with energy disabled", "[IncRestart]") {
  const bool master = SU2_MPI::GetRank() == MASTER_NODE;
  unsigned long id = master ? std::random_device{}() : 0;
  SU2_MPI::Bcast(&id, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
  const auto name = "inc_energy_off_" + std::to_string(id);

  UnitQuadTestCase test;
  test.config_options =
      "SOLVER= INC_NAVIER_STOKES\nINC_ENERGY_EQUATION= NO\n"
      "INC_NONDIM= DIMENSIONAL\nINC_TEMPERATURE_INIT= 344\nSPECIFIC_HEAT_CP= 1012.5\n"
      "INC_VELOCITY_INIT= (5,0,0)\nVISCOSITY_MODEL= CONSTANT_VISCOSITY\nCONV_NUM_METHOD_FLOW= FDS\n"
      "MESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= (5,5,5)\n"
      "MARKER_HEATFLUX= (y_minus,0,y_plus,0)\nMARKER_FAR= (x_minus,x_plus)\n"
      "READ_BINARY_RESTART= NO\nSOLUTION_FILENAME= " +
      name + "\n";
  test.InitConfig();
  test.InitGeometry(true);
  test.InitSolver();

  auto* geometry = test.geometry.get();
  if (master) {
    std::ofstream file(name + ".csv");
    file << "PointID,x,y,Pressure,Velocity_x,Velocity_y\n";
    for (auto p = 0ul; p < geometry->GetGlobal_nPointDomain(); ++p) file << p << ",0,0," << 4 + p << ",3,0\n";
  }
  SU2_MPI::Barrier(SU2_MPI::GetComm());
  auto* flow = test.solver[FLOW_SOL];
  flow->LoadRestart(&geometry, &test.solver, test.config.get(), 0, false);
  SU2_MPI::Barrier(SU2_MPI::GetComm());
  if (master) CHECK(std::remove((name + ".csv").c_str()) == 0);

  /*--- The solver stores enthalpy even though this restart contains no energy field. ---*/
  const auto* nodes = flow->GetNodes();
  for (auto p = 0ul; p < geometry->GetnPointDomain(); ++p) {
    CHECK(nodes->GetSolution(p, 0) == 4 + geometry->nodes->GetGlobalIndex(p));
    CHECK(nodes->GetSolution(p, 1) == 3.0);
    CHECK(nodes->GetSolution(p, 3) == Approx(1012.5 * (344.0 - STD_REF_TEMP)));
    CHECK(nodes->GetTemperature(p) == Approx(344.0));
  }
}
