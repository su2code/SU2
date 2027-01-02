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
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/solvers/CTurbSASolver.hpp"
#include "../../../SU2_CFD/include/solvers/CTurbSSTSolver.hpp"
#include "../../../SU2_CFD/include/variables/CTurbSSTVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

namespace {

const std::string flow = "Density,Momentum_x,Momentum_y,Energy";

struct RestartCase : UnitQuadTestCase {
  std::string name;
  /*--- Unit square with nodes x nodes points. ---*/
  explicit RestartCase(const std::string& options, const std::string& mathProblem = "DIRECT", unsigned long nodes = 5) {
    unsigned long id = 0;
    if (SU2_MPI::GetRank() == MASTER_NODE) id = std::random_device{}();
    SU2_MPI::Bcast(&id, 1, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
    name = "restart_test_" + std::to_string(id);
    const auto n = std::to_string(nodes);
    config_options = "MATH_PROBLEM= " + mathProblem + "\nMESH_BOX_SIZE= " + n + "," + n + "," + n +
                     "\nMESH_FORMAT= RECTANGLE\n"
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
    LoadRows(fields, [&](unsigned long) { return values; }, {idx});
  }

  /*--- Write the values of each global point and load the file into the solvers, in this order. ---*/
  void LoadRows(const std::string& fields, const std::function<std::string(unsigned long)>& values,
                const std::vector<unsigned short>& solvers) {
    INFO("Loading " << fields);
    if (SU2_MPI::GetRank() == MASTER_NODE) {
      std::ofstream file(name + ".csv");
      file << "PointID,x,y," << fields << '\n';
      for (auto p = 0ul; p < geometry->GetGlobal_nPointDomain(); ++p) file << p << ",0,0," << values(p) << '\n';
    }
    SU2_MPI::Barrier(SU2_MPI::GetComm());
    auto* mesh = geometry.get();
    for (const auto idx : solvers) solver[idx]->LoadRestart(&mesh, &solver, config.get(), 0, false);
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
const std::string conversion = "RESTART_TURB_CONVERSION= YES\n";

/*--- Turbulence variables after loading one file (the same values at every point) with the given options. ---*/
std::vector<passivedouble> LoadedTurbValues(const std::string& options, const std::string& fields,
                                            const std::string& values) {
  RestartCase test(rans + options);
  test.Load(fields, values);
  std::vector<passivedouble> loaded;
  for (auto p = 0ul; p < test.geometry->GetnPointDomain(); ++p)
    for (auto v = 0u; v < test.solver[TURB_SOL]->GetnVar(); ++v)
      loaded.push_back(SU2_TYPE::GetValue(test.solver[TURB_SOL]->GetNodes()->GetSolution(p, v)));
  return loaded;
}

/*--- Load an SA file into an SST run and compare k and omega with hand formulas. Without shear k is at least kMin
      (the free-stream k, 0 if the free stream cannot be used), omega is at least the limit 1e-4 of the solver. ---*/
void CheckUniformSaToSst(RestartCase& test, passivedouble kMin) {
  auto* nodes = test.geometry->nodes;
  const auto nPoint = test.geometry->GetnPointDomain();
  /*--- Wall distance 0, 1e-4 (the viscous sublayer omega dominates) or 0.5. The fixture does not compute it. ---*/
  for (auto p = 0ul; p < nPoint; ++p) nodes->SetWall_Distance(p, p % 3 == 0 ? 0.0 : (p % 3 == 1 ? 1e-4 : 0.5));

  const passivedouble nuTilde = 0.125;
  test.Load(flow + ",Nu_Tilde,Pressure", "1,0,0,3,0.125,12");

  const auto* turbNodes = test.solver[TURB_SOL]->GetNodes();
  const auto* flowNodes = test.solver[FLOW_SOL]->GetNodes();
  unsigned long count[3] = {0, 0, 0}, total[3] = {0, 0, 0};  // no sublayer term, sublayer, lower bound of omega
  for (auto p = 0ul; p < nPoint; ++p) {
    INFO("point " << p << ", wall distance " << nodes->GetWall_Distance(p));
    const auto k = SU2_TYPE::GetValue(turbNodes->GetSolution(p, 0));
    const auto omega = SU2_TYPE::GetValue(turbNodes->GetSolution(p, 1));
    const auto dist = SU2_TYPE::GetValue(nodes->GetWall_Distance(p));

    /*--- nu_t = nu_tilde fv1, fv1 = chi^3 / (chi^3 + 7.1^3), chi = nu_tilde / nu, nu of the flow nodes (the conversion
          keeps p and T). ---*/
    const auto nu = SU2_TYPE::GetValue(flowNodes->GetLaminarViscosity(p) / flowNodes->GetDensity(p));
    const auto chi3 = std::pow(nuTilde / nu, 3);
    const auto nuT = nuTilde * chi3 / (chi3 + std::pow(7.1, 3));

    /*--- No strain: omega = max(6 nu / (0.075 d^2), omegaMin), without the sublayer term at wall points. ---*/
    const auto omegaMin = std::max(kMin / nuT, 1e-4);
    const bool noSublayer = nodes->GetViscousBoundary(p) || dist == 0.0;
    const auto omegaVis = noSublayer ? 0.0 : 6.0 * nu / (0.075 * dist * dist);
    CHECK(omega == Approx(std::max(omegaVis, omegaMin)).epsilon(1e-12));
    if (noSublayer) ++count[0];
    if (omegaVis > omegaMin) ++count[1];
    if (omegaVis < omegaMin) ++count[2];

    /*--- Same eddy viscosity, k / omega = nu_t. ---*/
    CHECK(k / omega == Approx(nuT).epsilon(1e-12));
  }
  test.CheckFiniteEddyViscosity();
  /*--- Every kind of point occurs somewhere. ---*/
  SU2_MPI::Allreduce(count, total, 3, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  for (const auto points : total) CHECK(points > 0);
}

/*--- A non-uniform flow (the same in every fixture, from the free stream) with turbulence fields, on nonUniformNodes x
      nonUniformNodes points. ---*/
constexpr unsigned long nonUniformNodes = 9;

struct NonUniformFile {
  passivedouble rho, u, p, gamma, nu;
  bool incompressible;
  explicit NonUniformFile(const RestartCase& test) {
    const auto* flowSolver = test.solver[FLOW_SOL];
    rho = SU2_TYPE::GetValue(flowSolver->GetDensity_Inf());
    u = SU2_TYPE::GetValue(flowSolver->GetVelocity_Inf(0));
    p = SU2_TYPE::GetValue(flowSolver->GetPressure_Inf());
    gamma = SU2_TYPE::GetValue(test.config->GetGamma());
    nu = SU2_TYPE::GetValue(flowSolver->GetViscosity_Inf()) / rho;
    incompressible = test.config->GetKind_Regime() == ENUM_REGIME::INCOMPRESSIBLE;
  }
  std::string Fields() const { return incompressible ? "Pressure,Velocity_x,Velocity_y,Enthalpy" : flow; }
  /*--- Density, momentum and total energy (without k) of point i, or pressure, velocity and enthalpy for the
        incompressible solver, then the given turbulence values. A rotation about the centre adds vorticity but no
        strain, so the vorticity exceeds the strain rate at most points. Point i is at x = i % n / (n - 1),
        y = i / n / (n - 1), see CRectangularMeshReaderFVM. ---*/
  std::string Row(unsigned long i, const std::vector<passivedouble>& turb) const {
    const auto n = nonUniformNodes;
    const passivedouble x = passivedouble(i % n) / (n - 1) - 0.5, y = passivedouble(i / n) / (n - 1) - 0.5;
    const passivedouble a = std::sin(1.3 * i + 0.4), b = std::cos(2.1 * i + 0.2), c = std::sin(0.7 * i + 1.1);
    const passivedouble r = rho * (1 + 0.05 * a), ux = u * (1 + 0.4 * b) - 4 * u * y, uy = 0.3 * u * c + 4 * u * x;
    const passivedouble e = p * (1 + 0.05 * b * c) / ((gamma - 1) * r) + 0.5 * (ux * ux + uy * uy);
    std::ostringstream row;
    row.precision(17);
    if (incompressible)
      row << 100 * b * c << ',' << ux << ',' << uy << ',' << 3e5 * (1 + 0.05 * b * c);
    else
      row << r << ',' << r * ux << ',' << r * uy << ',' << r * e;
    for (const auto value : turb) row << ',' << value;
    return row.str();
  }
};

/*--- A value between 10^lo and 10^hi that varies from point to point. ---*/
passivedouble Spread(unsigned long i, passivedouble factor, passivedouble lo, passivedouble hi) {
  const passivedouble x = i * factor;
  return std::pow(10.0, lo + (hi - lo) * (x - std::floor(x)));
}

/*--- Values of the domain points after loading the flow and the turbulence of a non-uniform file. ---*/
struct LoadedState {
  std::vector<unsigned long> global;
  std::vector<bool> wall;
  std::vector<passivedouble> muT, T, p, k, omega, F2, vorticity, strain, rho, mu, dist;
  passivedouble kInf = 0, omegaInf = 0;
};

LoadedState LoadNonUniform(const std::string& model, const std::string& turbFields,
                           const std::function<std::vector<passivedouble>(unsigned long, const NonUniformFile&)>& turb,
                           const std::string& solverOptions = rans) {
  RestartCase test(solverOptions + "FREESTREAM_TURBULENCEINTENSITY= 1e-3\n" + model, "DIRECT", nonUniformNodes);
  const NonUniformFile file(test);
  auto* nodes = test.geometry->nodes;
  const passivedouble dist[] = {0.003, 0.01, 0.03, 0.1};
  for (auto i = 0ul; i < test.geometry->GetnPointDomain(); ++i)
    nodes->SetWall_Distance(i, dist[nodes->GetGlobalIndex(i) % 4]);

  test.LoadRows(file.Fields() + "," + turbFields, [&](unsigned long i) { return file.Row(i, turb(i, file)); },
                {FLOW_SOL, TURB_SOL});

  LoadedState state;
  const auto* flowNodes = test.solver[FLOW_SOL]->GetNodes();
  const auto* turbNodes = test.solver[TURB_SOL]->GetNodes();
  const bool sst = model.find("SST") != std::string::npos;
  for (auto i = 0ul; i < test.geometry->GetnPointDomain(); ++i) {
    state.global.push_back(nodes->GetGlobalIndex(i));
    state.wall.push_back(nodes->GetViscousBoundary(i));
    state.muT.push_back(SU2_TYPE::GetValue(turbNodes->GetmuT(i)));
    state.T.push_back(SU2_TYPE::GetValue(flowNodes->GetTemperature(i)));
    state.p.push_back(SU2_TYPE::GetValue(flowNodes->GetPressure(i)));
    state.k.push_back(SU2_TYPE::GetValue(turbNodes->GetSolution(i, 0)));
    state.omega.push_back(sst ? SU2_TYPE::GetValue(turbNodes->GetSolution(i, 1)) : 0.0);
    state.F2.push_back(SU2_TYPE::GetValue(turbNodes->GetF2blending(i)));
    state.vorticity.push_back(
        std::max(SU2_TYPE::GetValue(GeometryToolbox::Norm(3, flowNodes->GetVorticity(i))), 1e-12));
    state.strain.push_back(std::max(SU2_TYPE::GetValue(flowNodes->GetStrainMag(i)), 1e-12));
    state.rho.push_back(SU2_TYPE::GetValue(flowNodes->GetDensity(i)));
    state.mu.push_back(SU2_TYPE::GetValue(flowNodes->GetLaminarViscosity(i)));
    state.dist.push_back(SU2_TYPE::GetValue(nodes->GetWall_Distance(i)));
  }
  if (sst) {
    state.kInf = SU2_TYPE::GetValue(test.solver[TURB_SOL]->GetTke_Inf());
    state.omegaInf = SU2_TYPE::GetValue(test.solver[TURB_SOL]->GetOmega_Inf());
  }
  return state;
}

/*--- The converted run has the eddy viscosity, pressure and temperature of the run of the file's model. ---*/
void CheckSameState(const LoadedState& source, const LoadedState& converted) {
  REQUIRE(source.global == converted.global);
  for (auto i = 0ul; i < source.muT.size(); ++i) {
    INFO("global point " << source.global[i]);
    CHECK(converted.muT[i] == Approx(source.muT[i]).epsilon(1e-10));
    CHECK(converted.T[i] == Approx(source.T[i]).epsilon(1e-12));
    CHECK(converted.p[i] == Approx(source.p[i]).epsilon(1e-12));
  }
}

/*--- Number of points of all ranks where pred holds. ---*/
unsigned long CountPoints(const LoadedState& state, const std::function<bool(unsigned long)>& pred) {
  unsigned long count = 0, total = 0;
  for (auto i = 0ul; i < state.muT.size(); ++i) count += pred(i);
  SU2_MPI::Allreduce(&count, &total, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  return total;
}

/*--- SA file (source) to an SST V1994 run: points where k and omega from the strain rate bound (omega >= S / a1, the
      bound of V2003) would leave the vorticity limiter on, W F2 > a1 omega, so that mu_t would be lower than nu_t of
      the file. The flow is the same in both states. ---*/
bool VorticityLimiterWithStrainBound(const LoadedState& source, const LoadedState& sst, unsigned long i) {
  const su2double inf[] = {sst.kInf, sst.omegaInf}, lower[] = {1e-10, 1e-4}, upper[] = {1e10, 1e15};
  const su2double nuT = source.muT[i] / source.rho[i], nu = source.mu[i] / source.rho[i];
  const su2double strain = source.strain[i], dist = source.wall[i] ? 0.0 : source.dist[i];
  const auto kOmega = CTurbSSTSolver::KOmegaFromEddyViscosity(nuT, strain, strain, dist, nu, inf, lower, upper);
  const su2double F2 =
      CTurbSSTVariable::BlendingTerms(kOmega[0], kOmega[1], source.mu[i], source.rho[i], source.dist[i], 0.09)[1];
  return SU2_TYPE::GetValue(source.vorticity[i] * F2) > SU2_TYPE::GetValue(0.31 * kOmega[1]);
}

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

TEST_CASE("SA restart converted to SST", "[SST][Restart]") {
  SECTION("Without shear k is at least its free-stream value") {
    RestartCase test(rans + "KIND_TURB_MODEL= SST\n" + conversion);
    const auto kInf = SU2_TYPE::GetValue(test.solver[TURB_SOL]->GetTke_Inf());
    /*--- The file has nu_t of about 0.125, omega_inf would give a k far above k_inf. ---*/
    REQUIRE(0.1 * test.solver[TURB_SOL]->GetOmega_Inf() > 10 * kInf);
    CheckUniformSaToSst(test, kInf);
  }
  /*--- Free-stream values that cannot be used, omega is at least the limit 1e-4 of the SST solver. ---*/
  const std::string restart = "RESTART_SOL= YES\n" + conversion;
  SECTION("Zero free-stream velocity, omega_inf = 0") {
    RestartCase test(zeroVelSst + restart);
    REQUIRE(test.solver[TURB_SOL]->GetOmega_Inf() == 0.0);
    CheckUniformSaToSst(test, 0.0);
  }
  SECTION("Zero free-stream velocity and eddy viscosity, omega_inf = 0 / 0") {
    RestartCase test(zeroVelSst + "FREESTREAM_TURB2LAMVISCRATIO= 0.0\n" + restart);
    REQUIRE(std::isnan(SU2_TYPE::GetValue(test.solver[TURB_SOL]->GetOmega_Inf())));
    CheckUniformSaToSst(test, 0.0);
  }
  SECTION("Zero free-stream eddy viscosity, omega_inf = k / 0") {
    RestartCase test(rans + "KIND_TURB_MODEL= SST\nFREESTREAM_TURB2LAMVISCRATIO= 0.0\n" + restart);
    REQUIRE(std::isinf(SU2_TYPE::GetValue(test.solver[TURB_SOL]->GetOmega_Inf())));
    CheckUniformSaToSst(test, 0.0);
  }
}

TEST_CASE("Converted restarts keep the eddy viscosity, p and T of a non-uniform flow", "[SA][SST][Restart]") {
  /*--- Compare with a run of the model that wrote the file, on the same non-uniform flow (non-zero strain and
        vorticity). Its Postprocessing sets mu_t, its Preprocessing p and T. ---*/
  const auto saFields = [](unsigned long i, const NonUniformFile& file) {
    return std::vector<passivedouble>{file.nu * Spread(i, 0.618, -0.3, 2.7)};
  };
  const auto sstFields = [](unsigned long i, const NonUniformFile& file) {
    const auto omega = 10 * file.u * Spread(i, 0.37, -1.0, 1.0);
    return std::vector<passivedouble>{file.nu * Spread(i, 0.71, 0.0, 3.0) * omega, omega};
  };

  SECTION("SA file, SST V2003m and V1994m runs") {
    const auto source = LoadNonUniform("KIND_TURB_MODEL= SA\n", "Nu_Tilde", saFields);
    for (const std::string version : {"V2003m", "V1994m"}) {
      INFO("SST_OPTIONS= " << version);
      const auto converted =
          LoadNonUniform("KIND_TURB_MODEL= SST\nSST_OPTIONS= " + version + "\n" + conversion, "Nu_Tilde", saFields);
      CheckSameState(source, converted);
      /*--- Points where k = nu_t omega is below the free-stream k (a floor at k_inf would change mu_t) and, for
            V1994, where omega >= S / a1 instead of W / a1 would leave the vorticity limiter on. ---*/
      REQUIRE(CountPoints(converted, [&](unsigned long i) { return converted.k[i] < converted.kInf; }) >= 10u);
      if (version == "V1994m")
        REQUIRE(CountPoints(converted, [&](unsigned long i) {
                  return VorticityLimiterWithStrainBound(source, converted, i);
                }) >= 10u);
    }
  }
  SECTION("SST V2003m file, SA run") {
    const auto source =
        LoadNonUniform("KIND_TURB_MODEL= SST\nSST_OPTIONS= V2003m\n", "Turb_Kin_Energy,Omega", sstFields);
    /*--- Points where the strain rate limiter of the file's run is on, S F2 > a1 omega, so nu_t != k / omega. ---*/
    REQUIRE(CountPoints(source, [&](unsigned long i) {
              return source.strain[i] * source.F2[i] > 0.31 * source.omega[i];
            }) >= 10u);
    /*--- Also with quoted fields in the other order. ---*/
    const auto reversed = [&](unsigned long i, const NonUniformFile& file) {
      const auto kOmega = sstFields(i, file);
      return std::vector<passivedouble>{kOmega[1], kOmega[0]};
    };
    const auto sa = "KIND_TURB_MODEL= SA\n" + conversion;
    CheckSameState(source, LoadNonUniform(sa, "Turb_Kin_Energy,Omega", sstFields));
    CheckSameState(source, LoadNonUniform(sa, "\"Omega\",\"Turb_Kin_Energy\"", reversed));
  }
  SECTION("Incompressible flow, k is not part of the enthalpy") {
    const std::string incRans =
        "SOLVER= INC_RANS\nINC_NONDIM= DIMENSIONAL\nINC_ENERGY_EQUATION= YES\n"
        "VISCOSITY_MODEL= CONSTANT_VISCOSITY\n";
    const std::string sa = "KIND_TURB_MODEL= SA\n", sst = "KIND_TURB_MODEL= SST\nSST_OPTIONS= V2003m\n";
    CheckSameState(LoadNonUniform(sa, "Nu_Tilde", saFields, incRans),
                   LoadNonUniform(sst + conversion, "Nu_Tilde", saFields, incRans));
    CheckSameState(LoadNonUniform(sst, "Turb_Kin_Energy,Omega", sstFields, incRans),
                   LoadNonUniform(sa + conversion, "Turb_Kin_Energy,Omega", sstFields, incRans));
  }
}

TEST_CASE("Only complete files of the other turbulence model are converted", "[SA][SST][Restart]") {
  const auto checkNotConverted = [](const std::string& model, const std::string& fields, const std::string& values) {
    INFO(model << "file: " << fields);
    const auto off = LoadedTurbValues(model, fields, "1,0,0,3" + values);
    const auto on = LoadedTurbValues(model + conversion, fields, "1,0,0,3" + values);
    CHECK(on == off);
  };
  const std::string sa = "KIND_TURB_MODEL= SA\n", sst = "KIND_TURB_MODEL= SST\n";
  /*--- Files with a field of the model of the run. ---*/
  checkNotConverted(sa, flow + ",Nu_Tilde", ",0.125");
  checkNotConverted(sa, flow + ",Turb_Kin_Energy,Omega,Nu_Tilde", ",0.5,12,0.375");
  checkNotConverted(sst, flow + ",Turb_Kin_Energy,Omega", ",0.125,12");
  checkNotConverted(sst, flow + ",Nu_Tilde,Turb_Kin_Energy,Omega", ",0.375,0.125,12");
  checkNotConverted(sst, flow + ",Nu_Tilde,Turb_Kin_Energy", ",0.375,0.125");
  /*--- Incomplete, laminar and numbered files. ---*/
  checkNotConverted(sa, flow + ",Omega,Pressure", ",12,0.125");
  for (const auto& model : {sa, sst}) {
    checkNotConverted(model, flow + ",Pressure,Temperature", ",12,305");
    checkNotConverted(model, legacy + ",Conservative_6,Pressure", ",0.125,12,20");
  }
}

TEST_CASE("SA and SST eddy viscosity relations of the restart conversion", "[SA][SST][Restart]") {
  /*--- Passive results for Approx, also in AD builds. ---*/
  SECTION("SA: nu_tilde from nu_t inverts nu_t = nu_tilde chi^3 / (chi^3 + 7.1^3)") {
    const auto nuTilde = [](su2double nuT, su2double nu) {
      return SU2_TYPE::GetValue(CTurbSASolver::NuTildeFromEddyViscosity(nuT, nu));
    };
    /*--- chi = 7.1 gives fv1 = 1/2. ---*/
    CHECK(nuTilde(3.55, 1.0) == Approx(7.1).epsilon(1e-12));
    CHECK(nuTilde(7.1, 2.0) == Approx(14.2).epsilon(1e-12));
    /*--- Small and large chi, nu_t from the forward relation. ---*/
    for (const passivedouble chi : {1e-3, 1.0, 30.0, 1e3, 1e6}) {
      INFO("chi " << chi);
      const passivedouble nu = 1.5e-5, nuT = chi * nu * std::pow(chi, 3) / (std::pow(chi, 3) + std::pow(7.1, 3));
      CHECK(nuTilde(nuT, nu) == Approx(chi * nu).epsilon(1e-12));
    }
    CHECK(nuTilde(0.0, 1.0) == 0.0);
    CHECK(nuTilde(-1.0, 1.0) == 0.0);
  }
  SECTION("SST: nu_t = a1 k / max(a1 omega, S F2)") {
    const auto nuT = [](su2double k, su2double omega, su2double strain, su2double dist) {
      const su2double F2 = CTurbSSTVariable::BlendingTerms(k, omega, 1e-6, 1.0, dist, 0.09)[1];
      return SU2_TYPE::GetValue(CTurbSSTSolver::EddyViscosity(1.0, k, omega, strain, F2));
    };
    /*--- No strain: k / omega. ---*/
    CHECK(nuT(1.0, 100.0, 0.0, 1e3) == Approx(0.01).epsilon(1e-12));
    /*--- Near the wall F2 = 1: 0.31 * 1 / max(0.31 * 1, 10). ---*/
    CHECK(nuT(1.0, 1.0, 10.0, 1e-3) == Approx(0.031).epsilon(1e-12));
    /*--- Outer layer: arg2 = 2 sqrt(k) / (0.09 omega d) = 2 / 1.8 (the viscous term 500 nu / (d^2 omega) is 1.25e-6),
          F2 = tanh(arg2^2). ---*/
    CHECK(nuT(1.0, 1.0, 10.0, 20.0) == Approx(0.31 / (10.0 * std::tanh(std::pow(2.0 / 1.8, 2)))).epsilon(1e-12));
    CHECK(nuT(0.0, 1.0, 10.0, 1e-3) == 0.0);
  }
  SECTION("SST: k and omega from nu_t") {
    const su2double lower[] = {0.02, 7.0}, upper[] = {1e10, 1e4};
    su2double inf[] = {0.0, 0.0};
    const auto kOmega = [&](su2double nuT, su2double strain, su2double limiter, su2double dist, su2double nu) {
      const auto values = CTurbSSTSolver::KOmegaFromEddyViscosity(nuT, strain, limiter, dist, nu, inf, lower, upper);
      return std::array<passivedouble, 2>{SU2_TYPE::GetValue(values[0]), SU2_TYPE::GetValue(values[1])};
    };
    /*--- Log layer, u_tau = 1, y = 0.1: nu_t = kappa u_tau y = 0.041, S = u_tau / (kappa y). Expect the log-layer
          values omega = u_tau / (sqrt(0.09) kappa y) and k = u_tau^2 / sqrt(0.09). ---*/
    const auto checkLogLayer = [&]() {
      const auto logLayer = kOmega(0.041, 1.0 / 0.041, 1.0 / 0.041, 0.1, 1e-8);
      CHECK(logLayer[1] == Approx(1.0 / (0.3 * 0.041)).epsilon(1e-10));
      CHECK(logLayer[0] == Approx(1.0 / 0.3).epsilon(1e-10));
    };
    checkLogLayer();
    /*--- The same with a free-stream omega far above that of the log layer, 1000 against 81. It must not set omega,
          k would be 0.041 * 1000 = 41 instead of 3.3. ---*/
    inf[0] = 1.0;
    inf[1] = 1000.0;
    checkLogLayer();
    /*--- No shear: k_inf where nu_t omega_inf = 41 is above it, omega_inf where nu_t omega_inf = 0.1 or 0 is not. ---*/
    const auto noShear = kOmega(0.041, 0.0, 0.0, 1e6, 1e-8);
    CHECK(noShear[0] == Approx(1.0).epsilon(1e-12));
    CHECK(noShear[1] == Approx(1.0 / 0.041).epsilon(1e-12));
    CHECK(kOmega(1e-4, 0.0, 0.0, 1e6, 1e-8)[0] == Approx(0.1).epsilon(1e-12));
    CHECK(kOmega(1e-4, 0.0, 0.0, 1e6, 1e-8)[1] == 1000.0);
    CHECK(kOmega(0.0, 0.0, 0.0, 1e6, 1e-8) == std::array<passivedouble, 2>{0.02, 1000.0});
    /*--- An infinite or NaN free-stream omega is not used, only the lower bounds. ---*/
    for (const auto unusable :
         {std::numeric_limits<passivedouble>::infinity(), std::numeric_limits<passivedouble>::quiet_NaN()}) {
      inf[1] = unusable;
      CHECK(kOmega(0.0, 0.0, 0.0, 1e6, 1e-8) == std::array<passivedouble, 2>{0.02, 7.0});
      CHECK(kOmega(0.041, 0.0, 0.0, 1e6, 1e-8)[1] == 7.0);
    }
    inf[0] = inf[1] = 0.0;
    /*--- Vorticity 10 times the strain (V1994 limiter): omega = W / 0.31, k = nu_t omega. ---*/
    const auto vortex = kOmega(1e-3, 1.0, 10.0, 1e3, 1e-8);
    CHECK(vortex[1] == Approx(10.0 / 0.31).epsilon(1e-12));
    CHECK(vortex[0] == Approx(1e-2 / 0.31).epsilon(1e-12));
    /*--- Lower bounds, 1e-3 * 7 < 0.02, and upper bound of omega near the wall, 6 nu / (0.075 d^2) = 8e9. ---*/
    CHECK(kOmega(1e-3, 0.0, 0.0, 1e6, 1e-5) == std::array<passivedouble, 2>{0.02, 7.0});
    CHECK(kOmega(1e-3, 0.0, 0.0, 1e-4, 1.0)[1] == 1e4);
  }
}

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

TEST_CASE("Continuous adjoint SA restart is not converted from an SST file", "[.ContAdjSaRestartConversion]") {
  RestartCase test(rans + "KIND_TURB_MODEL= SA\nFROZEN_VISC_CONT= NO\n" + conversion, "CONTINUOUS_ADJOINT");
  test.Load(flow + ",Turb_Kin_Energy,Omega", "1,0,0,3,0.125,12");
  FAIL("Continuous adjoint SA restart from an SST file was not rejected");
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
