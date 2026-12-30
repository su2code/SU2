/*!
 * \file nemo_viscous_assembly.cpp
 * \brief Unit test for the edge assembly of the NEMO viscous residual and Jacobian.
 * \author J. Bellon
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
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <memory>
#include <sstream>
#include <vector>
#include "../../Common/include/geometry/CMultiGridGeometry.hpp"
#include "../../Common/include/geometry/CPhysicalGeometry.hpp"
#include "../../SU2_CFD/include/numerics/NEMO/NEMO_diffusion.hpp"
#include "../../SU2_CFD/include/output/CNEMOCompOutput.hpp"
#include "../../SU2_CFD/include/solvers/CNEMONSSolver.hpp"
#include "../../SU2_CFD/include/variables/CNEMONSVariable.hpp"

namespace {

/*!
 * \brief A NEMO Navier-Stokes solver on a small box mesh, built the same way
 * the gradient tests build their geometry, with a non-uniform velocity field
 * so that the viscous residual is not trivially zero.
 */
struct NEMOViscousAssemblyCase {
  const std::string configOptions =
      "SOLVER= NEMO_NAVIER_STOKES\n"
      "GAS_MODEL= AIR-5\n"
      "GAS_COMPOSITION= (0.77, 0.23, 0.0, 0.0, 0.0)\n"
      "FLUID_MODEL= SU2_NONEQ\n"
      "MESH_FORMAT= BOX\n"
      "MESH_BOX_SIZE= 4,4,4\n"
      "MESH_BOX_LENGTH= 1,1,1\n"
      "MESH_BOX_OFFSET= 0,0,0\n"
      "INIT_OPTION= TD_CONDITIONS\n"
      "MACH_NUMBER= 0.3\n"
      "FREESTREAM_PRESSURE= 1000.0\n"
      "FREESTREAM_TEMPERATURE= 300.0\n"
      "FREESTREAM_TEMPERATURE_VE= 300.0\n"
      "REYNOLDS_NUMBER= 1000\n"
      "KIND_TURB_MODEL= NONE\n"
      "NUM_METHOD_GRAD= GREEN_GAUSS\n"
      "CONV_NUM_METHOD_FLOW= AUSM\n"
      "MUSCL_FLOW= NO\n"
      "TIME_DISCRE_FLOW= EULER_IMPLICIT\n";

  std::unique_ptr<CConfig> config;
  std::unique_ptr<CGeometry> geometry;
  CNEMONSSolver* solver{nullptr};

  explicit NEMOViscousAssemblyCase(
      const char* additionalOptions = "MARKER_FAR= (x_minus, x_plus, y_minus, y_plus, z_minus, z_plus)\n") {
    auto origBuf = cout.rdbuf();
    cout.rdbuf(nullptr);

    stringstream ss(configOptions + additionalOptions);
    config = std::unique_ptr<CConfig>(new CConfig(ss, SU2_COMPONENT::SU2_CFD, false));

    {
      auto aux_geometry = std::unique_ptr<CGeometry>(new CPhysicalGeometry(config.get(), 0, 1));
      geometry = std::unique_ptr<CGeometry>(new CPhysicalGeometry(aux_geometry.get(), config.get()));
    }
    geometry->SetSendReceive(config.get());
    geometry->SetBoundaries(config.get());
    geometry->SetPoint_Connectivity();
    geometry->SetElement_Connectivity();
    geometry->SetBoundVolume();
    geometry->Check_IntElem_Orientation(config.get());
    geometry->Check_BoundElem_Orientation(config.get());
    geometry->SetEdges();
    geometry->SetVertex(config.get());
    geometry->SetControlVolume(config.get(), ALLOCATE);
    geometry->SetBoundControlVolume(config.get(), ALLOCATE);
    geometry->FindNormal_Neighbor(config.get());
    geometry->SetGlobal_to_Local_Point();
    geometry->PreprocessP2PComms(geometry.get(), config.get());

    solver = new CNEMONSSolver(geometry.get(), config.get(), MESH_0);

    /*--- Scale the momentum with position so that the velocity gradients,
     * and with them the viscous fluxes, are non-zero. ---*/
    const auto nDim = geometry->GetnDim();
    const auto nSpecies = config->GetnSpecies();
    auto* nodes = solver->GetNodes();
    for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
      const auto* coord = geometry->nodes->GetCoord(iPoint);
      const su2double scale = 1.0 + 0.2 * coord[0] + 0.1 * coord[1];
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
        const auto iVar = nSpecies + iDim;
        nodes->SetSolution(iPoint, iVar, scale * nodes->GetSolution(iPoint, iVar));
      }
    }

    cout.rdbuf(origBuf);
  }

  ~NEMOViscousAssemblyCase() { delete solver; }
};

}  // namespace

TEST_CASE("NEMO viscous solver assembles edge fluxes and Jacobian blocks with the correct signs and placement",
          "[NEMO][viscous][Jacobian]") {
  NEMOViscousAssemblyCase testCase;
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* solver = testCase.solver;

  const auto nDim = geometry->GetnDim();
  const auto nVar = solver->GetnVar();
  const auto nPrimVar = solver->GetnPrimVar();
  const auto nPrimVarGrad = solver->GetnPrimVarGrad();
  const auto nPoint = geometry->GetnPoint();

  /*--- Primitive variables, transport properties and gradients. ---*/
  CSolver* solver_container[MAX_SOLS] = {nullptr};
  solver_container[FLOW_SOL] = solver;
  {
    auto origBuf = cout.rdbuf();
    cout.rdbuf(nullptr);
    solver->Preprocessing(geometry, solver_container, config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
    cout.rdbuf(origBuf);
  }
  solver->LinSysRes.SetValZero();
  solver->Jacobian.SetValZero();

  /*--- Assemble the viscous residual and Jacobian with the solver. The
   * solver's override is private, so dispatch through the public base
   * interface, exactly as the integration classes do. ---*/
  CAvgGradCorrected_NEMO numerics(nDim, nVar, nPrimVar, nPrimVarGrad, config);
  CNumerics* numerics_container[MAX_TERMS] = {nullptr};
  numerics_container[VISC_TERM] = &numerics;
  CSolver& base = *solver;
  base.Viscous_Residual(geometry, solver_container, numerics_container, config, MESH_0, 0);

  /*--- Replay every edge with a separate instance of the same numerics.
   * This checks solver integration: each flux is subtracted at i and added
   * at j, and the supplied i/j Jacobian blocks must have matching signs and
   * positions. The reference reuses production numerics; it is not an
   * independent derivative check of the full viscous Jacobian. ---*/
  CAvgGradCorrected_NEMO replay(nDim, nVar, nPrimVar, nPrimVarGrad, config);
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver->GetNodes());
  REQUIRE(nodes != nullptr);

  std::vector<su2double> residual_ref(nPoint * nVar, 0.0);
  std::vector<su2double> diagonal_ref(nPoint * nVar * nVar, 0.0);
  su2double offdiag_error = 0.0, jacobian_scale = 0.0;

  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); ++iEdge) {
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);

    replay.SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(jPoint));
    replay.SetNormal(geometry->edges->GetNormal(iEdge));
    replay.SetConservative(nodes->GetSolution(iPoint), nodes->GetSolution(jPoint));
    replay.SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(jPoint));
    replay.SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint), nodes->GetGradient_Primitive(jPoint));
    replay.SetdPdU(nodes->GetdPdU(iPoint), nodes->GetdPdU(jPoint));
    replay.SetdTdU(nodes->GetdTdU(iPoint), nodes->GetdTdU(jPoint));
    replay.SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
    replay.SetEve(nodes->GetEve(iPoint), nodes->GetEve(jPoint));
    replay.SetCvve(nodes->GetCvve(iPoint), nodes->GetCvve(jPoint));
    replay.SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint), nodes->GetDiffusionCoeff(jPoint));
    replay.SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint), nodes->GetLaminarViscosity(jPoint));
    replay.SetEddyViscosity(nodes->GetEddyViscosity(iPoint), nodes->GetEddyViscosity(jPoint));
    replay.SetThermalConductivity(nodes->GetThermalConductivity(iPoint), nodes->GetThermalConductivity(jPoint));
    replay.SetThermalConductivity_ve(nodes->GetThermalConductivity_ve(iPoint),
                                     nodes->GetThermalConductivity_ve(jPoint));

    const auto edge = replay.ComputeResidual(config);

    const auto* block_ij = solver->Jacobian.GetBlock(iPoint, jPoint);
    const auto* block_ji = solver->Jacobian.GetBlock(jPoint, iPoint);
    REQUIRE(block_ij != nullptr);
    REQUIRE(block_ji != nullptr);

    for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
      REQUIRE(std::isfinite(SU2_TYPE::GetValue(edge.residual[iVar])));
      residual_ref[iPoint * nVar + iVar] -= edge.residual[iVar];
      residual_ref[jPoint * nVar + iVar] += edge.residual[iVar];

      for (unsigned short jVar = 0; jVar < nVar; ++jVar) {
        const su2double dFdUi = edge.jacobian_i[iVar][jVar];
        const su2double dFdUj = edge.jacobian_j[iVar][jVar];
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(dFdUi)));
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(dFdUj)));
        jacobian_scale = std::max(jacobian_scale, std::max(std::fabs(dFdUi), std::fabs(dFdUj)));

        /*--- Diagonal blocks collect every edge of a point. ---*/
        diagonal_ref[(iPoint * nVar + iVar) * nVar + jVar] -= dFdUi;
        diagonal_ref[(jPoint * nVar + iVar) * nVar + jVar] += dFdUj;

        /*--- Off-diagonal blocks belong to this edge alone. ---*/
        const su2double assembled_ij = block_ij[iVar * nVar + jVar];
        const su2double assembled_ji = block_ji[iVar * nVar + jVar];
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(assembled_ij)));
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(assembled_ji)));
        offdiag_error = std::max(offdiag_error, std::fabs(assembled_ij - (-dFdUj)));
        offdiag_error = std::max(offdiag_error, std::fabs(assembled_ji - (+dFdUi)));
      }
    }
  }

  su2double diagonal_error = 0.0, residual_error = 0.0, residual_scale = 0.0;
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    const auto* block_ii = solver->Jacobian.GetBlock(iPoint, iPoint);
    const auto* assembled_residual = solver->LinSysRes.GetBlock(iPoint);
    REQUIRE(block_ii != nullptr);
    for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
      REQUIRE(std::isfinite(SU2_TYPE::GetValue(residual_ref[iPoint * nVar + iVar])));
      REQUIRE(std::isfinite(SU2_TYPE::GetValue(assembled_residual[iVar])));
      residual_scale = std::max(residual_scale, std::fabs(residual_ref[iPoint * nVar + iVar]));
      residual_error =
          std::max(residual_error, std::fabs(assembled_residual[iVar] - residual_ref[iPoint * nVar + iVar]));
      for (unsigned short jVar = 0; jVar < nVar; ++jVar) {
        const su2double assembled = block_ii[iVar * nVar + jVar];
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(assembled)));
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(diagonal_ref[(iPoint * nVar + iVar) * nVar + jVar])));
        diagonal_error =
            std::max(diagonal_error, std::fabs(assembled - diagonal_ref[(iPoint * nVar + iVar) * nVar + jVar]));
      }
    }
  }

  /*--- The reference must be non-trivial, otherwise the sign is untested. ---*/
  REQUIRE(jacobian_scale > 0.0);
  REQUIRE(residual_scale > 0.0);

  const su2double tolerance = 1.0e-10;
  CHECK(residual_error <= tolerance * residual_scale);
  CHECK(offdiag_error <= tolerance * jacobian_scale);
  CHECK(diagonal_error <= tolerance * jacobian_scale);
}

TEST_CASE("NEMO preserves the no-slip momentum rows at coarse-grid Euler wall corners", "[NEMO][multigrid]") {
  NEMOViscousAssemblyCase testCase(
      "MARKER_EULER= (x_minus)\n"
      "MARKER_ISOTHERMAL= (y_minus, 300)\n"
      "MARKER_FAR= (x_plus, y_plus, z_minus, z_plus)\n"
      "MGLEVEL= 1\n"
      "MG_MIN_MESHSIZE= 1\n");
  auto* config = testCase.config.get();
  auto* fine = testCase.geometry.get();
  CMultiGridGeometry coarse(fine, config, MESH_1);
  REQUIRE(config->GetnMGLevels() == 1);
  coarse.SetPoint_Connectivity(fine);
  coarse.SetEdges();
  coarse.SetVertex(fine, config);
  coarse.SetControlVolume(fine, ALLOCATE);
  coarse.SetBoundControlVolume(fine, config, ALLOCATE);
  coarse.SetCoord(fine);
  coarse.FindNormal_Neighbor(config);
  coarse.SetMGLevel(MESH_1);
  coarse.PreprocessP2PComms(&coarse, config);

  config->SetKind_TimeIntScheme(EULER_IMPLICIT);
  CNEMONSSolver solver(&coarse, config, MESH_1);
  CSolver& flow = solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = &solver;
  flow.Preprocessing(&coarse, solvers, config, MESH_1, 0, RUNTIME_FLOW_SYS, false);
  flow.LinSysRes.SetValZero();
  flow.Jacobian.SetValZero();

  const auto wall = config->GetMarker_All_TagBound("y_minus");
  const auto euler = config->GetMarker_All_TagBound("x_minus");
  REQUIRE(wall >= 0);
  REQUIRE(euler >= 0);
  flow.BC_Isothermal_Wall(&coarse, solvers, nullptr, nullptr, config, wall);
  flow.BC_Euler_Wall(&coarse, solvers, nullptr, nullptr, config, euler);

  unsigned long corners = 0;
  const auto nSpecies = config->GetnSpecies();
  const auto nVar = flow.GetnVar();
  for (auto iVertex = 0ul; iVertex < coarse.GetnVertex(euler); ++iVertex) {
    const auto point = coarse.vertex[euler][iVertex]->GetNode();
    if (!coarse.nodes->GetDomain(point) || coarse.nodes->GetVertex(point, wall) < 0) continue;
    ++corners;
    const auto* residual = flow.LinSysRes.GetBlock(point);
    const auto* diagonal = flow.Jacobian.GetBlock(point, point);
    REQUIRE(diagonal != nullptr);
    for (auto iDim = 0u; iDim < coarse.GetnDim(); ++iDim) {
      const auto iVar = nSpecies + iDim;
      CHECK(residual[iVar] == 0.0);
      for (auto jVar = 0u; jVar < nVar; ++jVar) CHECK(diagonal[iVar * nVar + jVar] == (iVar == jVar ? 1.0 : 0.0));
    }
  }
  unsigned long globalCorners = 0;
  SU2_MPI::Allreduce(&corners, &globalCorners, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  CHECK(globalCorners > 0);
}

TEST_CASE("NEMO wall heat flux components use the signed wall normal and catalytic marker", "[NEMO][Output]") {
  NEMOViscousAssemblyCase testCase(
      "MARKER_ISOTHERMAL= (x_minus, 300, x_plus, 300)\n"
      "MARKER_FAR= (y_minus, y_plus, z_minus, z_plus)\n"
      "CATALYTIC_WALL= (x_plus)\n"
      "SUPERCATALYTIC_WALL= YES\n"
      "SUPERCATALYTIC_WALL_COMPOSITION= (0.77, 0.23, 0.0, 0.0, 0.0)\n"
      "MARKER_PLOTTING= (x_minus, x_plus)\n"
      "VOLUME_OUTPUT= (COMPACT, THERMAL_CONDUCTIVITY_TR, THERMAL_CONDUCTIVITY_VE, HEAT_FLUX, HEAT_FLUX_COMPONENTS)\n");
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  CSolver& flow = *testCase.solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = &flow;
  auto* nodes = dynamic_cast<CNEMONSVariable*>(flow.GetNodes());
  const auto comm = SU2_MPI::GetComm();
  const int hasNodes = nodes != nullptr && flow.GetFluidModel() != nullptr;
  int allHaveNodes = 0;
  SU2_MPI::Allreduce(&hasNodes, &allHaveNodes, 1, MPI_INT, MPI_MIN, comm);
  REQUIRE(allHaveNodes == 1);

  /*--- Initialize the primitive state directly since we prescribe the gradients below.
   * At constant density the opposing species gradients
   * give a diffusion contribution of (2*3 - 1*1) times the inward normal on the catalytic wall. ---*/
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
    nodes->SetPrimVar(iPoint, flow.GetFluidModel());
    auto grad = nodes->GetGradient_Primitive(iPoint);
    for (auto iVar = 0u; iVar < flow.GetnPrimVarGrad(); ++iVar)
      for (auto iDim = 0u; iDim < geometry->GetnDim(); ++iDim) grad[iVar][iDim] = 0.0;
    const auto* coord = geometry->nodes->GetCoord(iPoint);
    grad[nodes->GetTIndex()][0] = 2.0 + coord[1];
    grad[nodes->GetTveIndex()][0] = -3.0 - coord[2];
    grad[0][0] = 1.0;
    grad[1][0] = -1.0;
    nodes->GetDiffusionCoeff(iPoint)[0] = 2.0;
    nodes->GetDiffusionCoeff(iPoint)[1] = 1.0;
    nodes->GetEnthalpys(iPoint)[0] = 3.0;
    nodes->GetEnthalpys(iPoint)[1] = 1.0;
  }

  flow.Friction_Forces(geometry, config);

  /*--- A missing entry on just one rank must fail on every rank before the collective output calls. ---*/
  for (const auto* tag : {"x_minus", "x_plus"}) {
    const auto marker = config->GetMarker_All_TagBound(tag);
    unsigned long local = 0, global = 0;
    if (marker >= 0) {
      for (auto vertex = 0ul; vertex < geometry->GetnVertex(marker); ++vertex) {
        const auto point = geometry->vertex[marker][vertex]->GetNode();
        if (!geometry->nodes->GetDomain(point)) continue;
        const auto* flux = flow.GetHeatFluxComponents(marker, vertex);
        if (flux != nullptr) ++local;
      }
    }
    SU2_MPI::Allreduce(&local, &global, 1, MPI_UNSIGNED_LONG, MPI_SUM, comm);
    CAPTURE(tag);
    REQUIRE(global == 16);
  }

  /*--- Read back the actual LoadSurfaceData columns. A sum alone would miss swapped components. ---*/
  CNEMOCompOutput output(config, geometry->GetnDim());
  output.PreprocessHistoryOutput(config, false);
  output.PreprocessVolumeOutput(config);
  output.LoadData(geometry, config, solvers);

  const bool master = SU2_MPI::GetRank() == MASTER_NODE;
  unsigned long runId = 0;
  if (master) runId = static_cast<unsigned long>(std::chrono::steady_clock::now().time_since_epoch().count());
  SU2_MPI::Bcast(&runId, 1, MPI_UNSIGNED_LONG, MASTER_NODE, comm);
  const auto name = "nemo_wall_flux_" + std::to_string(runId);
  output.WriteToFile(config, geometry, OUTPUT_TYPE::SURFACE_CSV, name);

  /*--- Share the small CSV so every rank runs the same assertions after all communication. ---*/
  std::string csv;
  if (master) {
    std::ifstream file(name + ".csv");
    csv.assign(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    file.close();
    std::remove((name + ".csv").c_str());
  }
  int length = static_cast<int>(csv.size());
  SU2_MPI::Bcast(&length, 1, MPI_INT, MASTER_NODE, comm);
  csv.resize(length);
  SU2_MPI::Bcast(csv.data(), length, MPI_CHAR, MASTER_NODE, comm);

  std::istringstream data(csv);
  std::string line;
  std::getline(data, line);
  REQUIRE(line ==
          "\"PointID\",\"x\",\"y\",\"z\",\"Thermal_Conductivity_tr\",\"Thermal_Conductivity_ve\","
          "\"Heat_Flux\",\"Heat_Flux_tr\",\"Heat_Flux_ve\",\"Heat_Flux_diff\"");
  unsigned int left = 0, right = 0;
  while (std::getline(data, line)) {
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream row(line);
    unsigned long point;
    double x, y, z, ktr, kve, total, tr, ve, diffusion;
    REQUIRE(static_cast<bool>(row >> point >> x >> y >> z >> ktr >> kve >> total >> tr >> ve >> diffusion));
    CAPTURE(point, x, y, z);
    CHECK(ktr > 0.0);
    CHECK(kve > 0.0);
    if (x == 0.0) ++left;
    if (x == 1.0) ++right;
    const double normal = x == 0.0 ? 1.0 : -1.0;
    CHECK(tr == Approx(normal * (2.0 + y) * ktr).epsilon(1e-12));
    CHECK(ve == Approx(-normal * (3.0 + z) * kve).epsilon(1e-12));
    CHECK(diffusion == Approx(x == 1.0 ? -5.0 : 0.0).epsilon(1e-12));
    CHECK(tr + ve + diffusion == Approx(total).epsilon(1e-12));
  }
  CHECK(left == 16);
  CHECK(right == 16);
}

TEST_CASE("NEMO viscous solver stores the gradients of the species densities with both gradient methods",
          "[NEMO][viscous][gradients]") {
  NEMOViscousAssemblyCase testCase;
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* nodes = dynamic_cast<CNEMONSVariable*>(testCase.solver->GetNodes());
  REQUIRE(nodes != nullptr);

  /*--- Uniform mass fractions with a linear density, both methods are exact for it. ---*/
  const auto rhoIndex = nodes->GetRhoIndex();
  const su2double massFrac[] = {0.4, 0.3, 0.15, 0.1, 0.05};
  const su2double slope[] = {0.02, -0.01, 0.005};
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); ++iPoint) {
    const auto* coord = geometry->nodes->GetCoord(iPoint);
    const su2double density = 0.05 + slope[0] * coord[0] + slope[1] * coord[1] + slope[2] * coord[2];
    nodes->SetPrimitive(iPoint, rhoIndex, density);
    for (auto iSpecies = 0u; iSpecies < 5; ++iSpecies)
      nodes->SetPrimitive(iPoint, iSpecies, massFrac[iSpecies] * density);
  }

  for (const bool greenGauss : {true, false}) {
    CAPTURE(greenGauss);
    if (greenGauss)
      testCase.solver->SetPrimitive_Gradient_GG(geometry, config);
    else
      testCase.solver->SetPrimitive_Gradient_LS(geometry, config);

    for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
      for (auto iDim = 0u; iDim < 3; ++iDim) {
        CHECK(nodes->GetGradient_Primitive(iPoint, rhoIndex, iDim) == Approx(slope[iDim]));
        for (auto iSpecies = 0u; iSpecies < 5; ++iSpecies)
          CHECK(nodes->GetGradient_Primitive(iPoint, iSpecies, iDim) == Approx(massFrac[iSpecies] * slope[iDim]));
      }
    }
  }
}
