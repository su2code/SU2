/*!
 * \file restart_tests.cpp
 * \brief Check solution values immediately after a restart.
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
#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#include "../../UnitQuadTestCase.hpp"

namespace {

const std::string flow = "Density,Momentum_x,Momentum_y,Energy";

struct RestartCase : UnitQuadTestCase {
  std::string name;
  explicit RestartCase(const std::string& options, const std::string& mathProblem = "DIRECT") {
    unsigned long id = 0;
    if (SU2_MPI::GetRank() == MASTER_NODE) id = std::random_device{}();
    SU2_MPI::Bcast(&id, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
    name = "restart_test_" + std::to_string(id);
    config_options = "MATH_PROBLEM= " + mathProblem +
                     "\nMESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= 5,5,5\n"
                     "MARKER_HEATFLUX= (x_minus,0,x_plus,0,y_minus,0,y_plus,0)\n"
                     "READ_BINARY_RESTART= NO\nSOLUTION_FILENAME= " +
                     name + "\n" + options;
    InitConfig();
    InitGeometry(true);
    InitSolver();
  }

  ~RestartCase() {
    if (solver) {
      for (unsigned int i = MAX_SOLS; i-- > 0;)
        if (i != FLOW_SOL) delete solver[i];
    }
  }

  void Load(const std::string& fields, const std::string& values, unsigned short idx = TURB_SOL) {
    INFO("Loading " << fields);
    if (SU2_MPI::GetRank() == MASTER_NODE) {
      std::ofstream file(name + ".csv");
      file << "PointID,x,y," << fields << '\n';
      for (auto p = 0ul; p < geometry->GetGlobal_nPointDomain(); ++p) file << p << ",0,0," << values << '\n';
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());
    auto* mesh = geometry.get();
    solver[idx]->LoadRestart(&mesh, &solver, config.get(), 0, false);
    SU2_MPI::Barrier(SU2_MPI::GetComm());
    if (SU2_MPI::GetRank() == MASTER_NODE) CHECK(std::remove((name + ".csv").c_str()) == 0);
  }

  void Check(unsigned short idx, unsigned short var, su2double expected) const {
    for (auto p = 0ul; p < geometry->GetnPointDomain(); ++p)
      CHECK(solver[idx]->GetNodes()->GetSolution(p, var) == expected);
  }

  void CheckFiniteEddyViscosity() const {
    for (auto p = 0ul; p < geometry->GetnPointDomain(); ++p) {
      const auto muT = SU2_TYPE::GetValue(solver[TURB_SOL]->GetNodes()->GetmuT(p));
      CHECK(std::isfinite(muT));
      CHECK(muT > 0.0);
    }
  }

  void CheckCompleteSstRestart() {
    const auto* nodes = solver[TURB_SOL]->GetNodes();
    for (auto p = 0ul; p < geometry->GetnPointDomain(); ++p) {
      CHECK(std::isfinite(SU2_TYPE::GetValue(nodes->GetmuT(p))));
      CHECK(std::isfinite(SU2_TYPE::GetValue(nodes->GetCrossDiff(p))));
    }
    Load(flow + ",Turb_Kin_Energy,Omega", "1,0,0,3,0.125,12");
    Check(TURB_SOL, 0, 0.125);
    Check(TURB_SOL, 1, 12.0);
    CheckFiniteEddyViscosity();
  }
};

const std::string rans = "SOLVER= RANS\nMACH_NUMBER= 0.5\nREYNOLDS_NUMBER= 1e6\n";
const std::string zeroVelSst =
    "SOLVER= RANS\nKIND_TURB_MODEL= SST\nINIT_OPTION= TD_CONDITIONS\n"
    "VISCOSITY_MODEL= CONSTANT_VISCOSITY\nREF_DIMENSIONALIZATION= DIMENSIONAL\nMACH_NUMBER= 0.0\n";
const std::string legacy = "Conservative_1,Conservative_2,Conservative_3,Conservative_4,Conservative_5";

}  // namespace

TEST_CASE("SST restart preserves missing fields", "[SST][Restart]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SST\n");
  auto* turb = test.solver[TURB_SOL];
  const auto k = turb->GetTke_Inf(), omega = turb->GetOmega_Inf();
  const auto checkRestart = [&](const std::string& fields, const std::string& values, su2double expectedK,
                                su2double expectedOmega) {
    INFO(fields);
    test.Load(fields, "1,0,0,3" + values);
    test.Check(TURB_SOL, 0, expectedK);
    test.Check(TURB_SOL, 1, expectedOmega);
  };
  SECTION("Laminar with and without trailing outputs") {
    checkRestart(flow, "", k, omega);
    checkRestart(flow + ",Pressure,Temperature", ",12,305", k, omega);
  }
  SECTION("SA with and without trailing output fields") {
    checkRestart(flow + ",Nu_Tilde", ",0.125", k, omega);
    checkRestart(flow + ",\"Nu_Tilde\",\"Pressure\"", ",0.125,12", k, omega);
  }
  SECTION("Legacy columns are not guessed") {
    checkRestart(legacy + ",Conservative_6,Pressure", ",0.125,12,20", k, omega);
    checkRestart(flow + ",TKE,Omega", ",0.125,12", k, 12.0);
  }
  SECTION("Only the named SST field is read") {
    checkRestart(flow + ",Turb_Kin_Energy,Pressure", ",0.125,12", 0.125, omega);
  }
  SECTION("Later loads keep the current value of each missing variable") {
    checkRestart(flow + ",Omega,Turb_Kin_Energy", ",12,0.125", 0.125, 12.0);
    checkRestart(flow + ",Nu_Tilde,Pressure", ",0.5,21", 0.125, 12.0);
    checkRestart(flow + ",Pressure,Omega", ",0.5,22", 0.125, 22.0);
    checkRestart(flow + ",Turb_Kin_Energy", ",0.25", 0.25, 22.0);
  }
}

TEST_CASE("SA restart distinguishes Nu_Tilde from SST variables and output fields", "[SA][Restart]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SA\nFREESTREAM_NU_FACTOR= 4.25\n");
  const auto nu = test.solver[TURB_SOL]->GetNuTilde_Inf();
  const auto checkRestart = [&](const std::string& fields, const std::string& values, su2double expected) {
    INFO(fields);
    test.Load(fields, "1,0,0,3" + values);
    test.Check(TURB_SOL, 0, expected);
  };
  SECTION("Laminar and SST files do not contain Nu_Tilde") {
    checkRestart(flow, "", nu);
    checkRestart(flow + ",Pressure,Temperature", ",12,305", nu);
    checkRestart(flow + ",Turb_Kin_Energy,Omega", ",0.125,12", nu);
    checkRestart(flow + ",TKE,Omega,Pressure", ",0.125,12,20", nu);
    checkRestart(legacy + ",Conservative_6", ",0.125,12", nu);
  }
  SECTION("Read the named field, keep its current value on a later load") {
    checkRestart(flow + ",Nu_Tilde,Pressure", ",0.125,12", 0.125);
    checkRestart(flow + ",Pressure,\"Nu_Tilde\"", ",12,0.25", 0.25);
    checkRestart(flow + ",Turb_Kin_Energy,Omega", ",0.5,12", 0.25);
    checkRestart(legacy + ",Pressure", ",0.125,12", 0.25);
  }
}

TEST_CASE("An SA restart into SST finds species by name", "[SST][Species][Restart]") {
  RestartCase test(rans +
                   "KIND_TURB_MODEL= SST\nKIND_SCALAR_MODEL= SPECIES_TRANSPORT\n"
                   "SPECIES_INIT= 0.1,0.2\nDIFFUSIVITY_CONSTANT= 0.001\n");
  test.Load(flow + ",Nu_Tilde,Species_1,Pressure,\"Species_0\"", "1,0,0,3,0.125,0.5,12,0.25", SPECIES_SOL);
  test.Check(SPECIES_SOL, 0, 0.25);
  test.Check(SPECIES_SOL, 1, 0.5);
}

TEST_CASE("An SA restart into SST finds transition fields without primitive outputs", "[SST][LM][Restart]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SST\nKIND_TRANS_MODEL= LM\n");
  test.Load(flow + ",Nu_Tilde,LM_Re_t,LM_gamma", "1,0,0,3,0.125,250,0.5", TRANS_SOL);
  test.Check(TRANS_SOL, 0, 0.5);
  test.Check(TRANS_SOL, 1, 250.0);
}

TEST_CASE("P1 radiation restart with species finds Radiative_Energy(P1) by name", "[P1][Species][Restart]") {
  RestartCase test(
      "SOLVER= INC_NAVIER_STOKES\nINC_NONDIM= DIMENSIONAL\nINC_ENERGY_EQUATION= YES\n"
      "VISCOSITY_MODEL= CONSTANT_VISCOSITY\nCONDUCTIVITY_MODEL= CONSTANT_CONDUCTIVITY\n"
      "KIND_SCALAR_MODEL= SPECIES_TRANSPORT\nSPECIES_INIT= 0.1,0.2\nDIFFUSIVITY_CONSTANT= 0.001\n"
      "RADIATION_MODEL= P1\nABSORPTION_COEFF= 0.2\n"
      "MARKER_EMISSIVITY= (x_minus,1.0,x_plus,1.0,y_minus,1.0,y_plus,1.0)\n");
  const std::string incFlow = "Pressure,Velocity_x,Velocity_y,Temperature";
  test.Load(incFlow + ",Species_0,Species_1,Radiative_Energy(P1)", "0,1,0,300,0.1,0.2,42.5", RAD_SOL);
  test.Check(RAD_SOL, 0, 42.5);
  test.Load(incFlow + ",Species_0,\"Radiative_Energy(P1)\",Species_1", "0,1,0,300,0.1,55.25,0.2", RAD_SOL);
  test.Check(RAD_SOL, 0, 55.25);
}

TEST_CASE("SST restart with zero free-stream velocity handles complete and sustaining cases", "[SST][Restart]") {
  SECTION("Complete SST restart file succeeds with zero free-stream velocity") {
    RestartCase test(zeroVelSst + "RESTART_SOL= YES\n");
    test.CheckCompleteSstRestart();
  }
  SECTION("Missing SST fields succeed with zero free-stream velocity when sustaining ambient is set") {
    RestartCase test(zeroVelSst +
                     "RESTART_SOL= YES\nSST_OPTIONS= (V1994, SUSTAINING)\n"
                     "SST_SUST_TKE_AMB= 2.5e-3\nSST_SUST_OMEGA_AMB= 250.0\n");
    const auto k = test.solver[TURB_SOL]->GetTke_Inf();
    const auto omega = test.solver[TURB_SOL]->GetOmega_Inf();
    REQUIRE(SU2_TYPE::GetValue(k) > 0.0);
    REQUIRE(SU2_TYPE::GetValue(omega) > 0.0);
    test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
    test.Check(TURB_SOL, 0, k);
    test.Check(TURB_SOL, 1, omega);
    test.CheckFiniteEddyViscosity();
  }
}

TEST_CASE("Continuous adjoint restart loads named SA and zero-velocity SST flow fields", "[Restart]") {
  SECTION("SA with Nu_Tilde succeeds") {
    RestartCase test(rans + "KIND_TURB_MODEL= SA\nFROZEN_VISC_CONT= NO\n", "CONTINUOUS_ADJOINT");
    test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
    test.Check(TURB_SOL, 0, 0.125);
  }
  SECTION("SST with zero free-stream velocity succeeds with RESTART_SOL= NO") {
    RestartCase test(zeroVelSst + "RESTART_SOL= NO\nFROZEN_VISC_CONT= YES\n", "CONTINUOUS_ADJOINT");
    REQUIRE_FALSE(test.config->GetRestart());
    REQUIRE(test.config->GetRestart_Flow());
    test.CheckCompleteSstRestart();
  }
}

#ifdef CODI_REVERSE_TYPE
TEST_CASE("Discrete adjoint restart loads named SA and SST turbulence fields", "[Restart][AD]") {
  SECTION("SA with Nu_Tilde succeeds") {
    RestartCase test(rans + "KIND_TURB_MODEL= SA\n", "DISCRETE_ADJOINT");
    test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
    test.Check(TURB_SOL, 0, 0.125);
  }
  SECTION("SST with Turb_Kin_Energy and Omega succeeds") {
    RestartCase test(rans + "KIND_TURB_MODEL= SST\n", "DISCRETE_ADJOINT");
    test.Load(flow + ",Turb_Kin_Energy,Omega", "1,0,0,3,0.125,12");
    test.Check(TURB_SOL, 0, 0.125);
    test.Check(TURB_SOL, 1, 12.0);
  }
  SECTION("SST with zero free-stream velocity succeeds with RESTART_SOL= NO") {
    RestartCase test(zeroVelSst + "RESTART_SOL= NO\n", "DISCRETE_ADJOINT");
    REQUIRE_FALSE(test.config->GetRestart());
    REQUIRE(test.config->GetRestart_Flow());
    test.CheckCompleteSstRestart();
  }
}
#endif

/*--- Hidden tests, SU2_MPI::Error aborts the process. check_restart_errors.py runs each one on its own in a
 * temporary directory and checks that it fails with the expected message. ---*/

TEST_CASE("SST restart rejects missing fields when free-stream velocity is zero",
          "[.SstRestartMissingFieldZeroVelocity]") {
  RestartCase test(zeroVelSst + "RESTART_SOL= YES\n");
  test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
  FAIL("SST restart with zero free-stream k and omega was not rejected");
}

TEST_CASE("SST restart rejects missing Omega when free-stream velocity is zero",
          "[.SstRestartMissingOmegaZeroVelocity]") {
  RestartCase test(zeroVelSst + "RESTART_SOL= YES\n");
  test.Load(flow + ",Turb_Kin_Energy", "1,0,0,3,0.125");
  FAIL("SST restart missing Omega with zero free-stream velocity was not rejected");
}

TEST_CASE("SST restart rejects missing Turb_Kin_Energy when free-stream velocity is zero",
          "[.SstRestartMissingTkeZeroVelocity]") {
  RestartCase test(zeroVelSst + "RESTART_SOL= YES\n");
  test.Load(flow + ",Omega", "1,0,0,3,12");
  FAIL("SST restart missing Turb_Kin_Energy with zero free-stream velocity was not rejected");
}

TEST_CASE("SST restart rejects missing fields when free-stream omega is non-finite",
          "[.SstRestartMissingFieldNonFiniteOmega]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SST\nRESTART_SOL= YES\nFREESTREAM_TURB2LAMVISCRATIO= 0.0\n");
  test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
  FAIL("SST restart with non-finite free-stream omega was not rejected");
}

TEST_CASE("Continuous adjoint SA restart rejects missing Nu_Tilde", "[.ContAdjSaRestartMissingField]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SA\nFROZEN_VISC_CONT= NO\n", "CONTINUOUS_ADJOINT");
  test.Load(flow + ",Turb_Kin_Energy,Omega", "1,0,0,3,0.125,12");
  FAIL("Continuous adjoint SA restart missing Nu_Tilde was not rejected");
}

TEST_CASE("Continuous adjoint frozen-viscosity restart rejects missing turbulence field",
          "[.ContAdjFrozenViscRestartMissingField]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SA\nFROZEN_VISC_CONT= YES\n", "CONTINUOUS_ADJOINT");
  test.Load(flow, "1,0,0,3");
  FAIL("Continuous adjoint frozen-viscosity restart missing Nu_Tilde was not rejected");
}

TEST_CASE("Continuous adjoint zero-velocity SST restart rejects missing Turb_Kin_Energy",
          "[.ContAdjSstRestartMissingField]") {
  RestartCase test(zeroVelSst + "RESTART_SOL= NO\nFROZEN_VISC_CONT= YES\n", "CONTINUOUS_ADJOINT");
  test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
  FAIL("Continuous adjoint SST restart missing Turb_Kin_Energy was not rejected");
}

TEST_CASE("Discrete adjoint SA restart rejects missing Nu_Tilde", "[.DiscAdjSaRestartMissingField]") {
#ifdef CODI_REVERSE_TYPE
  RestartCase test(rans + "KIND_TURB_MODEL= SA\n", "DISCRETE_ADJOINT");
  test.Load(flow + ",Turb_Kin_Energy,Omega", "1,0,0,3,0.125,12");
  FAIL("Discrete adjoint SA restart missing Nu_Tilde was not rejected");
#else
  SU2_MPI::Error("MATH_PROBLEM= DISCRETE_ADJOINT requires AD support.", CURRENT_FUNCTION);
#endif
}

TEST_CASE("Discrete adjoint SST restart rejects missing Turb_Kin_Energy", "[.DiscAdjSstRestartMissingField]") {
#ifdef CODI_REVERSE_TYPE
  RestartCase test(rans + "KIND_TURB_MODEL= SST\n", "DISCRETE_ADJOINT");
  test.Load(flow + ",Nu_Tilde", "1,0,0,3,0.125");
  FAIL("Discrete adjoint SST restart missing Turb_Kin_Energy was not rejected");
#else
  SU2_MPI::Error("MATH_PROBLEM= DISCRETE_ADJOINT requires AD support.", CURRENT_FUNCTION);
#endif
}

TEST_CASE("Discrete adjoint zero-velocity SST restart rejects missing Omega", "[.DiscAdjSstRestartMissingOmega]") {
#ifdef CODI_REVERSE_TYPE
  RestartCase test(zeroVelSst + "RESTART_SOL= NO\n", "DISCRETE_ADJOINT");
  test.Load(flow + ",Turb_Kin_Energy", "1,0,0,3,0.125");
  FAIL("Discrete adjoint SST restart missing Omega was not rejected");
#else
  SU2_MPI::Error("MATH_PROBLEM= DISCRETE_ADJOINT requires AD support.", CURRENT_FUNCTION);
#endif
}

TEST_CASE("Discrete adjoint frozen-viscosity restart rejects missing turbulence field",
          "[.DiscAdjFrozenViscRestartMissingField]") {
#ifdef CODI_REVERSE_TYPE
  RestartCase test(rans + "KIND_TURB_MODEL= SA\nFROZEN_VISC_DISC= YES\n", "DISCRETE_ADJOINT");
  test.Load(flow, "1,0,0,3");
  FAIL("Discrete adjoint frozen-viscosity restart missing Nu_Tilde was not rejected");
#else
  SU2_MPI::Error("MATH_PROBLEM= DISCRETE_ADJOINT requires AD support.", CURRENT_FUNCTION);
#endif
}
