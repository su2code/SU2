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
#include <string>
#include <vector>
#include "../../Common/include/geometry/CMultiGridGeometry.hpp"
#include "../../Common/include/geometry/CPhysicalGeometry.hpp"
#include "../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../SU2_CFD/include/numerics/CNumerics.hpp"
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
      const char* additionalOptions = "MARKER_FAR= (x_minus, x_plus, y_minus, y_plus, z_minus, z_plus)\n",
      const char* baseOptions = nullptr) {
    auto origBuf = cout.rdbuf();
    cout.rdbuf(nullptr);

    /*--- CConfig rejects duplicate keys, so a custom base config replaces the defaults. ---*/
    const std::string options = (baseOptions != nullptr) ? std::string(baseOptions) : configOptions;
    stringstream ss(options + additionalOptions);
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

/*!
 * \brief Rarefied box used by the Smoluchowski-Maxwell slip wall tests.
 * Low pressure and a millimetre box keep Lambda/d well above 19.
 */
std::string RarefiedSlipWallConfig(const char* timeScheme, const char* gasModel = "ARGON",
                                   const char* composition = "(1.0)") {
  return std::string(
             "SOLVER= NEMO_NAVIER_STOKES\n"
             "GAS_MODEL= ") +
         gasModel +
         "\n"
         "GAS_COMPOSITION= " +
         composition +
         "\n"
         "FLUID_MODEL= SU2_NONEQ\n"
         "MESH_FORMAT= BOX\n"
         "MESH_BOX_SIZE= 4,4,4\n"
         "MESH_BOX_LENGTH= 0.001,0.001,0.001\n"
         "MESH_BOX_OFFSET= 0,0,0\n"
         "INIT_OPTION= TD_CONDITIONS\n"
         "MACH_NUMBER= 0.3\n"
         "FREESTREAM_PRESSURE= 0.05\n"
         "FREESTREAM_TEMPERATURE= 300.0\n"
         "FREESTREAM_TEMPERATURE_VE= 300.0\n"
         "REYNOLDS_NUMBER= 1000\n"
         "KIND_TURB_MODEL= NONE\n"
         "NUM_METHOD_GRAD= GREEN_GAUSS\n"
         "CONV_NUM_METHOD_FLOW= AUSM\n"
         "MUSCL_FLOW= NO\n"
         "TIME_DISCRE_FLOW= " +
         timeScheme + "\n";
}

const char* SlipWallMarkers() {
  return "MARKER_SMOLUCHOWSKI_MAXWELL= (y_minus, 500.0)\n"
         "MARKER_FAR= (x_minus, x_plus, y_plus, z_minus, z_plus)\n";
}

void PreprocessNemo(CNEMONSSolver* solver, CGeometry* geometry, CConfig* config) {
  CSolver* solver_container[MAX_SOLS] = {nullptr};
  solver_container[FLOW_SOL] = solver;
  auto origBuf = cout.rdbuf();
  cout.rdbuf(nullptr);
  solver->Preprocessing(geometry, solver_container, config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
  cout.rdbuf(origBuf);
}

void CopyOldSolution(CNEMONSVariable* nodes, unsigned long nPoint, unsigned short nVar) {
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
      nodes->SetSolution(iPoint, iVar, nodes->GetSolution_Old(iPoint, iVar));
    }
  }
}

su2double MixtureDensity(const CNEMONSVariable* nodes, unsigned long iPoint, unsigned short nSpecies) {
  su2double density = 0.0;
  for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
    density += nodes->GetSolution(iPoint, iSpecies);
  }
  return density;
}

template <class Function>
void ForEachOwnedWallNode(CGeometry* geometry, unsigned short wall, Function function) {
  for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(wall); ++iVertex) {
    const auto iPoint = geometry->vertex[wall][iVertex]->GetNode();
    if (!geometry->nodes->GetDomain(iPoint)) continue;
    function(iVertex, iPoint);
  }
}

void SetSlipWallGradients(CNEMONSVariable* nodes, CGeometry* geometry, unsigned short wall) {
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    auto grad = nodes->GetGradient_Primitive(iPoint);
    const auto velIndex = nodes->GetVelIndex();
    grad[velIndex][1] = 80.0;
    grad[velIndex + 1][0] = -40.0;
    /*--- A wall normal temperature gradient makes Tslip depend on SlipCoeff. ---*/
    grad[nodes->GetTIndex()][1] = 2.0e5;
    /*--- A wall normal vib-el gradient makes Tslip_ve differ from Twall. ---*/
    grad[nodes->GetTveIndex()][1] = 1.5e5;
  });
}

/*!
 * \brief Compare the slip wall energy residuals with a hand calculation from the node state.
 */
void CheckSlipWallEnergyResidual(CNEMONSSolver* solver, CNEMONSVariable* nodes, CGeometry* geometry,
                                 unsigned short wall, unsigned long iVertex, unsigned long iPoint, unsigned short nDim,
                                 unsigned short nSpecies, su2double Twall, su2double relTol, su2double tolerance) {
  const auto* normal = geometry->vertex[wall][iVertex]->GetNormal();
  su2double area = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) area += normal[iDim] * normal[iDim];
  area = std::sqrt(area);
  REQUIRE(area > 0.0);

  su2double unitNormal[3] = {0.0};
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) unitNormal[iDim] = normal[iDim] / area;
  const auto jPoint = geometry->vertex[wall][iVertex]->GetNormal_Neighbor();
  const auto* coord_i = geometry->nodes->GetCoord(iPoint);
  const auto* coord_j = geometry->nodes->GetCoord(jPoint);
  su2double dij = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
    const su2double delta = coord_i[iDim] - coord_j[iDim];
    dij += delta * delta;
  }
  dij = std::sqrt(dij);
  REQUIRE(dij > 0.0);

  const su2double density = MixtureDensity(nodes, iPoint, nSpecies);
  REQUIRE(density > 0.0);
  su2double slip[3] = {0.0};
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
    slip[iDim] = nodes->GetSolution_Old(iPoint, nSpecies + iDim) / density;
  }

  const su2double viscosity = nodes->GetLaminarViscosity(iPoint);
  const su2double temperature = nodes->GetTemperature(iPoint);
  const su2double temperature_ve = nodes->GetTemperature_ve(iPoint);
  const su2double ktr = nodes->GetThermalConductivity(iPoint);
  const su2double kve = nodes->GetThermalConductivity_ve(iPoint);
  const su2double rhoCvtr = nodes->GetRhoCv_tr(iPoint);
  const su2double rhoCvve = nodes->GetRhoCv_ve(iPoint);
  const su2double gamma = nodes->GetGamma(iPoint);
  const auto& molarMass = solver->GetFluidModel()->GetSpeciesMolarMass();
  su2double gasConstant = 0.0;
  for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
    gasConstant +=
        nodes->GetDensity(iPoint, iSpecies) / density * 1000.0 * UNIVERSAL_GAS_CONSTANT / molarMass[iSpecies];
  }
  const su2double lambda = viscosity / density * std::sqrt(PI_NUMBER / (2.0 * gasConstant * temperature));
  REQUIRE(SU2_TYPE::GetValue(lambda / dij) > 19.0);
  const su2double prandtlLocal = viscosity * gamma * rhoCvtr / (density * ktr);

  const su2double slipCoeff = 2.0 * gamma / (gamma + 1.0) / prandtlLocal * lambda;
  const auto grad = nodes->GetGradient_Primitive(iPoint);
  su2double dTn = 0.0;
  su2double dTven = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
    dTn += grad[nodes->GetTIndex()][iDim] * unitNormal[iDim];
    dTven += grad[nodes->GetTveIndex()][iDim] * unitNormal[iDim];
  }
  su2double tslip = slipCoeff * dTn + Twall;
  su2double tslip_ve = Twall;
  if (rhoCvve > EPS) tslip_ve = slipCoeff * dTven * (kve * rhoCvtr) / (ktr * rhoCvve) + Twall;

  const su2double beta_T = slipCoeff / dij;
  su2double beta_Tve = 0.0;
  if (rhoCvve > EPS) beta_Tve = slipCoeff * (kve * rhoCvtr) / (ktr * rhoCvve) / dij;
  REQUIRE(SU2_TYPE::GetValue(beta_T) > 1.0);
  const su2double alpha_T_eff = std::min(su2double(1.0), 1.0 / (1.0 + beta_T));
  const su2double alpha_Tve_eff = std::min(su2double(1.0), 1.0 / (1.0 + beta_Tve));
  if (rhoCvve > EPS) {
    /*--- The vib-el limit must be active, otherwise dropping it would still pass. ---*/
    REQUIRE(SU2_TYPE::GetValue(beta_Tve) > 1.0);
    REQUIRE(SU2_TYPE::GetValue(alpha_Tve_eff) < 0.5);
    REQUIRE(std::fabs(SU2_TYPE::GetValue(tslip_ve - Twall)) > 1.0);
  }
  tslip = (1.0 - alpha_T_eff) * temperature + alpha_T_eff * tslip;
  tslip_ve = (1.0 - alpha_Tve_eff) * temperature_ve + alpha_Tve_eff * tslip_ve;

  su2double tau[3][3] = {{0.0}};
  CNumerics::ComputeStressTensor(nDim, tau, grad + nodes->GetVelIndex(), viscosity);
  su2double tauTangent[3] = {0.0};
  GeometryToolbox::TangentProjection(nDim, tau, unitNormal, tauTangent);
  su2double tauDotSlip = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; ++iDim) tauDotSlip += tauTangent[iDim] * slip[iDim];
  REQUIRE(std::fabs(SU2_TYPE::GetValue(tauDotSlip * area)) > tolerance);

  const su2double heat =
      (ktr * (tslip - nodes->GetTemperature(jPoint)) + kve * (tslip_ve - nodes->GetTemperature_ve(jPoint))) * area /
      dij;
  const su2double expectedEnergy = -(heat - tauDotSlip * area);
  const su2double expectedEnergyVe = -(kve * (tslip_ve - nodes->GetTemperature_ve(jPoint)) * area / dij);
  CHECK(std::fabs(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, nSpecies + nDim) - expectedEnergy)) <=
        relTol * std::max(su2double(1.0), std::fabs(SU2_TYPE::GetValue(expectedEnergy))));
  CHECK(std::fabs(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, nSpecies + nDim + 1) - expectedEnergyVe)) <=
        relTol * std::max(su2double(1.0), std::fabs(SU2_TYPE::GetValue(expectedEnergyVe))));
}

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

TEST_CASE("NEMO Smoluchowski-Maxwell slip stays tangential and bounded for large Lambda/d", "[NEMO][slip][explicit]") {
  const std::string rarefied = RarefiedSlipWallConfig("EULER_EXPLICIT");
  NEMOViscousAssemblyCase testCase(SlipWallMarkers(), rarefied.c_str());
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* solver = testCase.solver;
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver->GetNodes());
  REQUIRE(nodes != nullptr);

  /*--- The boundary routine reads Kind_TimeIntScheme, which the driver copies from TIME_DISCRE_FLOW. ---*/
  config->SetKind_TimeIntScheme(EULER_EXPLICIT);

  const auto nDim = geometry->GetnDim();
  const auto nVar = solver->GetnVar();
  const auto nSpecies = config->GetnSpecies();
  const auto nPoint = geometry->GetnPoint();
  REQUIRE(nSpecies == 1);

  const auto wall = config->GetMarker_All_TagBound("y_minus");
  REQUIRE(wall >= 0);
  REQUIRE(geometry->GetnVertex(wall) > 0);

  /*--- Give every owned wall node a normal velocity so a missing projection would show up. ---*/
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    const su2double density = nodes->GetSolution(iPoint, 0);
    nodes->SetSolution(iPoint, nSpecies + 1, density * 25.0);
  });

  PreprocessNemo(solver, geometry, config);

  unsigned long checked = 0;
  su2double firstNormalSpeed = 0.0;
  SetSlipWallGradients(nodes, geometry, wall);
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    if (checked == 0) firstNormalSpeed = nodes->GetVelocity(iPoint, 1);
    ++checked;
  });

  unsigned long globalChecked = 0;
  SU2_MPI::Allreduce(&checked, &globalChecked, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalChecked > 0);
  if (checked > 0) REQUIRE(std::fabs(SU2_TYPE::GetValue(firstNormalSpeed)) > 1.0);

  /*--- Confirm the setup is in the unstable Lambda/d >> 19 regime of the unfixed relaxation. ---*/
  if (checked > 0) {
    unsigned long samplePoint = 0;
    unsigned long sampleNeighbor = 0;
    bool foundSample = false;
    ForEachOwnedWallNode(geometry, wall, [&](unsigned long iVertex, unsigned long iPoint) {
      if (foundSample) return;
      samplePoint = iPoint;
      sampleNeighbor = geometry->vertex[wall][iVertex]->GetNormal_Neighbor();
      foundSample = true;
    });
    const su2double density = nodes->GetDensity(samplePoint);
    const su2double viscosity = nodes->GetLaminarViscosity(samplePoint);
    const su2double temperature = nodes->GetTemperature(samplePoint);
    const auto& molarMass = solver->GetFluidModel()->GetSpeciesMolarMass();
    su2double gasConstant = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      gasConstant +=
          nodes->GetDensity(samplePoint, iSpecies) / density * 1000.0 * UNIVERSAL_GAS_CONSTANT / molarMass[iSpecies];
    }
    const su2double lambda = viscosity / density * std::sqrt(PI_NUMBER / (2.0 * gasConstant * temperature));
    su2double dij = 0.0;
    const auto* coord_i = geometry->nodes->GetCoord(samplePoint);
    const auto* coord_j = geometry->nodes->GetCoord(sampleNeighbor);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double delta = coord_i[iDim] - coord_j[iDim];
      dij += delta * delta;
    }
    dij = std::sqrt(dij);
    REQUIRE(dij > 0.0);
    REQUIRE(SU2_TYPE::GetValue(lambda / dij) > 19.0);
  }

  solver->Set_OldSolution();

  std::vector<su2double> internalBefore(nPoint, 0.0);
  std::vector<su2double> densityBefore(nPoint, 0.0);
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    densityBefore[iPoint] = nodes->GetDensity(iPoint);
    const su2double rhoEBefore = nodes->GetSolution_Old(iPoint, nSpecies + nDim);
    su2double speed2 = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double velocity = nodes->GetVelocity(iPoint, iDim);
      speed2 += velocity * velocity;
    }
    internalBefore[iPoint] = rhoEBefore - 0.5 * densityBefore[iPoint] * speed2;
  });

  solver->LinSysRes.SetValZero();
  const su2double massResidual = 2.5;
  ForEachOwnedWallNode(geometry, wall,
                       [&](unsigned long, unsigned long iPoint) { solver->LinSysRes(iPoint, 0) = massResidual; });

  CSolver& flow = *solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = solver;
  flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, wall);

  const su2double tolerance = 1.0e-10;
  const su2double relTol = 1.0e-10;
  const su2double Twall = 500.0;
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long iVertex, unsigned long iPoint) {
    const auto* normal = geometry->vertex[wall][iVertex]->GetNormal();
    su2double area = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) area += normal[iDim] * normal[iDim];
    area = std::sqrt(area);
    REQUIRE(area > 0.0);

    su2double slip[3] = {0.0};
    su2double slipDotNormal = 0.0;
    su2double slip2 = 0.0;
    const su2double density = densityBefore[iPoint];
    REQUIRE(density > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      slip[iDim] = nodes->GetSolution_Old(iPoint, nSpecies + iDim) / density;
      slipDotNormal += slip[iDim] * (normal[iDim] / area);
      slip2 += slip[iDim] * slip[iDim];
    }

    /*--- (a) The imposed slip velocity is purely tangential. ---*/
    CHECK(std::fabs(SU2_TYPE::GetValue(slipDotNormal)) <= tolerance);
    CHECK(SU2_TYPE::GetValue(slip2) > 0.0);

    /*--- (b) Changing the wall speed must not change the internal energy. ---*/
    const su2double rhoEAfter = nodes->GetSolution_Old(iPoint, nSpecies + nDim);
    const su2double internalAfter = rhoEAfter - 0.5 * density * slip2;
    CHECK(std::fabs(SU2_TYPE::GetValue(internalAfter - internalBefore[iPoint])) <=
          tolerance * std::max(su2double(1.0), std::fabs(internalBefore[iPoint])));

    /*--- (c) Explicit momentum residual follows the slip velocity and the species mass residual. ---*/
    su2double sumMassRes = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      sumMassRes += solver->LinSysRes(iPoint, iSpecies);
    }
    CHECK(SU2_TYPE::GetValue(sumMassRes) == Approx(SU2_TYPE::GetValue(massResidual)));
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      CHECK(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, nSpecies + iDim)) ==
            Approx(SU2_TYPE::GetValue(slip[iDim] * sumMassRes)).margin(tolerance));
    }

    /*--- Local Prandtl must differ from the config value so a Prandtl_Lam regression fails. ---*/
    const su2double viscosity = nodes->GetLaminarViscosity(iPoint);
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double rhoCvtr = nodes->GetRhoCv_tr(iPoint);
    const su2double gamma = nodes->GetGamma(iPoint);
    const su2double prandtlLocal = viscosity * gamma * rhoCvtr / (density * ktr);
    REQUIRE(std::fabs(SU2_TYPE::GetValue(prandtlLocal - 0.72)) > 0.02);

    /*--- Hand calculation of the slip wall energy residual, including shear work. ---*/
    CheckSlipWallEnergyResidual(solver, nodes, geometry, wall, iVertex, iPoint, nDim, nSpecies, Twall, relTol,
                                tolerance);
  });

  /*--- (d) A second RK stage must keep Solution_Old energy and momentum consistent. ---*/
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    su2double rhoNow = 0.0;
    su2double mom2 = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      const su2double rhoSpecies = 1.2 * nodes->GetSolution(iPoint, iSpecies);
      nodes->SetSolution(iPoint, iSpecies, rhoSpecies);
      rhoNow += rhoSpecies;
    }
    REQUIRE(rhoNow > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double mom = nodes->GetSolution(iPoint, nSpecies + iDim);
      mom2 += mom * mom;
    }
    const su2double rhoPrev = rhoNow / 1.2;
    const su2double kePrev = 0.5 * mom2 / rhoPrev;
    su2double velNew2 = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double velocity = nodes->GetSolution(iPoint, nSpecies + iDim) / rhoPrev + 5.0;
      nodes->SetSolution(iPoint, nSpecies + iDim, rhoNow * velocity);
      velNew2 += velocity * velocity;
    }
    const su2double rhoE = nodes->GetSolution(iPoint, nSpecies + nDim);
    nodes->SetSolution(iPoint, nSpecies + nDim, 1.2 * (rhoE - kePrev) + 0.5 * rhoNow * velNew2);
    if (nVar > nSpecies + nDim + 1) {
      const auto iEve = nSpecies + nDim + 1;
      nodes->SetSolution(iPoint, iEve, 1.2 * nodes->GetSolution(iPoint, iEve));
    }
  });

  PreprocessNemo(solver, geometry, config);
  SetSlipWallGradients(nodes, geometry, wall);

  solver->LinSysRes.SetValZero();
  ForEachOwnedWallNode(geometry, wall,
                       [&](unsigned long, unsigned long iPoint) { solver->LinSysRes(iPoint, 0) = massResidual; });
  flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, wall);

  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    su2double rhoOld = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      rhoOld += nodes->GetSolution_Old(iPoint, iSpecies);
    }
    REQUIRE(rhoOld > 0.0);
    CHECK(SU2_TYPE::GetValue(rhoOld) == Approx(SU2_TYPE::GetValue(densityBefore[iPoint])));

    su2double sumMassRes = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      sumMassRes += solver->LinSysRes(iPoint, iSpecies);
    }
    REQUIRE(std::fabs(SU2_TYPE::GetValue(sumMassRes)) > 0.0);

    su2double slip[3] = {0.0};
    su2double slip2 = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      slip[iDim] = solver->LinSysRes(iPoint, nSpecies + iDim) / sumMassRes;
      slip2 += slip[iDim] * slip[iDim];
      const su2double mom = nodes->GetSolution_Old(iPoint, nSpecies + iDim);
      CHECK(SU2_TYPE::GetValue(mom) == Approx(SU2_TYPE::GetValue(rhoOld * slip[iDim])).margin(tolerance));
    }

    const su2double rhoEAfter = nodes->GetSolution_Old(iPoint, nSpecies + nDim);
    const su2double internalAfter = rhoEAfter - 0.5 * rhoOld * slip2;
    CHECK(std::fabs(SU2_TYPE::GetValue(internalAfter - internalBefore[iPoint])) <=
          tolerance * std::max(su2double(1.0), std::fabs(internalBefore[iPoint])));
  });

  /*--- (e) Repeated explicit updates stay finite. The unfixed Lambda/d >> 19 step grows without bound. ---*/
  CopyOldSolution(nodes, nPoint, nVar);
  for (unsigned short iter = 0; iter < 15; ++iter) {
    PreprocessNemo(solver, geometry, config);
    solver->Set_OldSolution();
    solver->LinSysRes.SetValZero();
    flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, wall);
    CopyOldSolution(nodes, nPoint, nVar);

    su2double maxSpeed = 0.0;
    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      const su2double density = MixtureDensity(nodes, iPoint, nSpecies);
      REQUIRE(SU2_TYPE::GetValue(density) > 0.0);
      su2double speed2 = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
        const su2double velocity = nodes->GetSolution(iPoint, nSpecies + iDim) / density;
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(velocity)));
        speed2 += velocity * velocity;
      }
      for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
        REQUIRE(std::isfinite(SU2_TYPE::GetValue(nodes->GetSolution(iPoint, iVar))));
      }
      maxSpeed = std::max(maxSpeed, std::sqrt(speed2));
    }
    CHECK(SU2_TYPE::GetValue(maxSpeed) < 1.0e8);
  }
}

TEST_CASE("NEMO slip wall energy residual uses the limited vib-el slip temperature", "[NEMO][slip][explicit]") {
  const std::string rarefied = RarefiedSlipWallConfig("EULER_EXPLICIT", "AIR-5", "(0.77, 0.23, 0.0, 0.0, 0.0)");
  NEMOViscousAssemblyCase testCase(SlipWallMarkers(), rarefied.c_str());
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* solver = testCase.solver;
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver->GetNodes());
  REQUIRE(nodes != nullptr);

  /*--- The boundary routine reads Kind_TimeIntScheme, which the driver copies from TIME_DISCRE_FLOW. ---*/
  config->SetKind_TimeIntScheme(EULER_EXPLICIT);

  const auto nDim = geometry->GetnDim();
  const auto nSpecies = config->GetnSpecies();
  REQUIRE(nSpecies == 5);

  const auto wall = config->GetMarker_All_TagBound("y_minus");
  REQUIRE(wall >= 0);
  REQUIRE(geometry->GetnVertex(wall) > 0);

  PreprocessNemo(solver, geometry, config);
  SetSlipWallGradients(nodes, geometry, wall);

  unsigned long checked = 0;
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    /*--- AIR-5 at 300 K has vibrational-electronic energy, so the Tve slip path is active. ---*/
    REQUIRE(SU2_TYPE::GetValue(nodes->GetRhoCv_ve(iPoint)) > EPS);
    ++checked;
  });
  unsigned long globalChecked = 0;
  SU2_MPI::Allreduce(&checked, &globalChecked, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalChecked > 0);

  solver->Set_OldSolution();
  solver->LinSysRes.SetValZero();

  CSolver& flow = *solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = solver;
  flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, wall);

  const su2double tolerance = 1.0e-10;
  const su2double relTol = 1.0e-10;
  const su2double Twall = 500.0;
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long iVertex, unsigned long iPoint) {
    CheckSlipWallEnergyResidual(solver, nodes, geometry, wall, iVertex, iPoint, nDim, nSpecies, Twall, relTol,
                                tolerance);
  });
}

TEST_CASE("NEMO Smoluchowski-Maxwell slip enforces the implicit momentum Jacobian rows", "[NEMO][slip][Jacobian]") {
  const std::string rarefied = RarefiedSlipWallConfig("EULER_IMPLICIT", "AIR-5", "(0.77, 0.23, 0.0, 0.0, 0.0)");
  NEMOViscousAssemblyCase testCase(SlipWallMarkers(), rarefied.c_str());
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* solver = testCase.solver;
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver->GetNodes());
  REQUIRE(nodes != nullptr);

  /*--- The boundary routine reads Kind_TimeIntScheme, which the driver copies from TIME_DISCRE_FLOW. ---*/
  config->SetKind_TimeIntScheme(EULER_IMPLICIT);

  const auto nDim = geometry->GetnDim();
  const auto nVar = solver->GetnVar();
  const auto nSpecies = config->GetnSpecies();
  const auto nPoint = geometry->GetnPoint();
  REQUIRE(nSpecies == 5);

  const auto wall = config->GetMarker_All_TagBound("y_minus");
  REQUIRE(wall >= 0);
  REQUIRE(geometry->GetnVertex(wall) > 0);

  PreprocessNemo(solver, geometry, config);

  unsigned long checked = 0;
  SetSlipWallGradients(nodes, geometry, wall);
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    /*--- AIR-5 at 300 K has vibrational-electronic energy, so the Tve slip path is active. ---*/
    REQUIRE(SU2_TYPE::GetValue(nodes->GetRhoCv_ve(iPoint)) > EPS);
    ++checked;
  });
  unsigned long globalChecked = 0;
  SU2_MPI::Allreduce(&checked, &globalChecked, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalChecked > 0);

  /*--- Fill every Jacobian block with a nonzero pattern so leftover couplings cannot hide. ---*/
  solver->Jacobian.SetValZero();
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
    auto* block_ii = solver->Jacobian.GetBlock(iPoint, iPoint);
    REQUIRE(block_ii != nullptr);
    for (unsigned short iEntry = 0; iEntry < nVar * nVar; ++iEntry) block_ii[iEntry] = 3.0;
  }
  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); ++iEdge) {
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    auto* block_ij = solver->Jacobian.GetBlock(iPoint, jPoint);
    auto* block_ji = solver->Jacobian.GetBlock(jPoint, iPoint);
    REQUIRE(block_ij != nullptr);
    REQUIRE(block_ji != nullptr);
    for (unsigned short iEntry = 0; iEntry < nVar * nVar; ++iEntry) {
      block_ij[iEntry] = 5.0;
      block_ji[iEntry] = 5.0;
    }
  }

  solver->Set_OldSolution();
  solver->LinSysRes.SetValZero();
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) solver->LinSysRes(iPoint, nSpecies + iDim) = 1.25;
  });

  CSolver& flow = *solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = solver;
  /*--- Match the driver order: time step, slip BC, then the implicit diagonal Vol/dt term. ---*/
  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) nodes->SetLocalCFL(iPoint, config->GetCFL(MESH_0));
  flow.SetTime_Step(geometry, solvers, config, MESH_0, 0);
  flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, wall);
  flow.PrepareImplicitIteration(geometry, solvers, config);

  const su2double tolerance = 1.0e-12;
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    const auto* diagonal = solver->Jacobian.GetBlock(iPoint, iPoint);
    REQUIRE(diagonal != nullptr);
    REQUIRE(SU2_TYPE::GetValue(nodes->GetDelta_Time(iPoint)) != 0.0);

    const su2double density = nodes->GetDensity(iPoint);
    REQUIRE(density > 0.0);
    su2double slip[3] = {0.0};
    su2double slip2 = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      slip[iDim] = nodes->GetSolution_Old(iPoint, nSpecies + iDim) / density;
      slip2 += slip[iDim] * slip[iDim];
    }
    CHECK(SU2_TYPE::GetValue(slip2) > 0.0);

    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const auto iVar = nSpecies + iDim;
      const su2double diag = diagonal[iVar * nVar + iVar];

      /*--- (a) Implicit slip zeros the momentum residual. ---*/
      CHECK(SU2_TYPE::GetValue(solver->LinSysRes(iPoint, iVar)) == 0.0);

      /*--- (b) After Vol/dt is added, the diagonal is larger than 1. ---*/
      CHECK(SU2_TYPE::GetValue(diag) > 1.0);

      /*--- (c) Species columns keep d(rho u_i) = slip_i * d(rho) after the diagonal scaling. ---*/
      for (unsigned short jVar = 0; jVar < nSpecies; ++jVar) {
        const su2double ratio = diagonal[iVar * nVar + jVar] / diag;
        CHECK(std::fabs(SU2_TYPE::GetValue(ratio + slip[iDim])) <= tolerance);
      }

      /*--- (d) Remaining diagonal-block columns of the slip row stay empty. ---*/
      for (unsigned short jVar = nSpecies; jVar < nVar; ++jVar) {
        if (jVar == iVar) continue;
        CHECK(std::fabs(SU2_TYPE::GetValue(diagonal[iVar * nVar + jVar])) <= tolerance);
      }

      /*--- (e) Neighbor blocks carry no momentum coupling on the slip rows. ---*/
      for (unsigned short iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); ++iNeigh) {
        const auto jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
        const auto* neighbor = solver->Jacobian.GetBlock(iPoint, jPoint);
        REQUIRE(neighbor != nullptr);
        for (unsigned short jVar = 0; jVar < nVar; ++jVar) {
          CHECK(std::fabs(SU2_TYPE::GetValue(neighbor[iVar * nVar + jVar])) <= tolerance);
        }
      }
    }
  });
}

TEST_CASE("NEMO Smoluchowski-Maxwell slip updates Solution_New for classical RK4", "[NEMO][slip][RK4]") {
  const std::string rarefied = RarefiedSlipWallConfig("CLASSICAL_RK4_EXPLICIT");
  NEMOViscousAssemblyCase testCase(SlipWallMarkers(), rarefied.c_str());
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* solver = testCase.solver;
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver->GetNodes());
  REQUIRE(nodes != nullptr);

  /*--- The boundary routine reads Kind_TimeIntScheme, which the driver copies from TIME_DISCRE_FLOW. ---*/
  config->SetKind_TimeIntScheme(CLASSICAL_RK4_EXPLICIT);

  const auto nDim = geometry->GetnDim();
  const auto nSpecies = config->GetnSpecies();
  REQUIRE(nSpecies == 1);

  const auto wall = config->GetMarker_All_TagBound("y_minus");
  REQUIRE(wall >= 0);
  REQUIRE(geometry->GetnVertex(wall) > 0);

  PreprocessNemo(solver, geometry, config);
  SetSlipWallGradients(nodes, geometry, wall);

  solver->Set_OldSolution();
  solver->Set_NewSolution();

  std::vector<su2double> internalBefore(geometry->GetnPoint(), 0.0);
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    su2double densityNew = 0.0;
    su2double mom2 = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      densityNew += nodes->GetSolution_New(iPoint, iSpecies);
    }
    REQUIRE(densityNew > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double mom = nodes->GetSolution_New(iPoint, nSpecies + iDim);
      mom2 += mom * mom;
    }
    internalBefore[iPoint] = nodes->GetSolution_New(iPoint, nSpecies + nDim) - 0.5 * mom2 / densityNew;
  });

  CSolver& flow = *solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = solver;
  solver->LinSysRes.SetValZero();
  flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, wall);

  const su2double tolerance = 1.0e-10;
  unsigned long checked = 0;
  ForEachOwnedWallNode(geometry, wall, [&](unsigned long, unsigned long iPoint) {
    su2double densityOld = 0.0;
    su2double densityNew = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      densityOld += nodes->GetSolution_Old(iPoint, iSpecies);
      densityNew += nodes->GetSolution_New(iPoint, iSpecies);
    }
    REQUIRE(densityOld > 0.0);
    REQUIRE(densityNew > 0.0);

    su2double slip[3] = {0.0};
    su2double slip2 = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      slip[iDim] = nodes->GetSolution_Old(iPoint, nSpecies + iDim) / densityOld;
      slip2 += slip[iDim] * slip[iDim];
      CHECK(SU2_TYPE::GetValue(nodes->GetSolution_New(iPoint, nSpecies + iDim)) ==
            Approx(SU2_TYPE::GetValue(densityNew * slip[iDim])).margin(tolerance));
    }
    CHECK(SU2_TYPE::GetValue(slip2) > 0.0);

    const su2double rhoENew = nodes->GetSolution_New(iPoint, nSpecies + nDim);
    const su2double internalAfter = rhoENew - 0.5 * densityNew * slip2;
    CHECK(std::fabs(SU2_TYPE::GetValue(internalAfter - internalBefore[iPoint])) <=
          tolerance * std::max(su2double(1.0), std::fabs(internalBefore[iPoint])));
    ++checked;
  });
  unsigned long globalChecked = 0;
  SU2_MPI::Allreduce(&checked, &globalChecked, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalChecked > 0);
}

TEST_CASE("NEMO slip wall corner shared with a later no slip wall keeps internal energy", "[NEMO][slip][corner]") {
  const std::string rarefied = RarefiedSlipWallConfig("EULER_EXPLICIT");
  const char* markers =
      "MARKER_SMOLUCHOWSKI_MAXWELL= (y_minus, 500.0)\n"
      "MARKER_ISOTHERMAL= (x_minus, 500.0)\n"
      "MARKER_FAR= (x_plus, y_plus, z_minus, z_plus)\n";
  NEMOViscousAssemblyCase testCase(markers, rarefied.c_str());
  auto* config = testCase.config.get();
  auto* geometry = testCase.geometry.get();
  auto* solver = testCase.solver;
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver->GetNodes());
  REQUIRE(nodes != nullptr);

  /*--- The boundary routine reads Kind_TimeIntScheme, which the driver copies from TIME_DISCRE_FLOW. ---*/
  config->SetKind_TimeIntScheme(EULER_EXPLICIT);

  const auto nDim = geometry->GetnDim();
  const auto nSpecies = config->GetnSpecies();
  const auto nPoint = geometry->GetnPoint();
  REQUIRE(nSpecies == 1);

  const auto slipWall = config->GetMarker_All_TagBound("y_minus");
  const auto noSlipWall = config->GetMarker_All_TagBound("x_minus");
  REQUIRE(slipWall >= 0);
  REQUIRE(noSlipWall >= 0);

  PreprocessNemo(solver, geometry, config);
  SetSlipWallGradients(nodes, geometry, slipWall);
  solver->Set_OldSolution();

  std::vector<char> onNoSlip(nPoint, 0);
  for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(noSlipWall); ++iVertex) {
    onNoSlip[geometry->vertex[noSlipWall][iVertex]->GetNode()] = 1;
  }

  std::vector<su2double> internalBefore(nPoint, 0.0);
  unsigned long shared = 0;
  ForEachOwnedWallNode(geometry, slipWall, [&](unsigned long, unsigned long iPoint) {
    if (!onNoSlip[iPoint]) return;
    su2double density = 0.0;
    su2double mom2 = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      density += nodes->GetSolution_Old(iPoint, iSpecies);
    }
    REQUIRE(density > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double mom = nodes->GetSolution_Old(iPoint, nSpecies + iDim);
      mom2 += mom * mom;
    }
    internalBefore[iPoint] = nodes->GetSolution_Old(iPoint, nSpecies + nDim) - 0.5 * mom2 / density;
    ++shared;
  });
  unsigned long globalShared = 0;
  SU2_MPI::Allreduce(&shared, &globalShared, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalShared > 0);

  CSolver& flow = *solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = solver;
  solver->LinSysRes.SetValZero();
  flow.BC_Smoluchowski_Maxwell(geometry, solvers, nullptr, nullptr, config, slipWall);
  solver->BC_IsothermalNonCatalytic_Wall(geometry, solvers, nullptr, nullptr, config, noSlipWall);

  const su2double tolerance = 1.0e-10;
  ForEachOwnedWallNode(geometry, slipWall, [&](unsigned long, unsigned long iPoint) {
    if (!onNoSlip[iPoint]) return;
    su2double density = 0.0;
    su2double mom2 = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      density += nodes->GetSolution_Old(iPoint, iSpecies);
    }
    REQUIRE(density > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double mom = nodes->GetSolution_Old(iPoint, nSpecies + iDim);
      CHECK(std::fabs(SU2_TYPE::GetValue(mom)) <= tolerance);
      mom2 += mom * mom;
    }
    const su2double internalAfter = nodes->GetSolution_Old(iPoint, nSpecies + nDim) - 0.5 * mom2 / density;
    CHECK(std::fabs(SU2_TYPE::GetValue(internalAfter - internalBefore[iPoint])) <=
          tolerance * std::max(su2double(1.0), std::fabs(internalBefore[iPoint])));
  });
}

TEST_CASE("NEMO slip wall keeps coarse-grid wall momentum and energy after restriction", "[NEMO][slip][multigrid]") {
  const std::string rarefied = RarefiedSlipWallConfig("EULER_EXPLICIT");
  const std::string markers = std::string(SlipWallMarkers()) + "MGLEVEL= 1\nMG_MIN_MESHSIZE= 1\n";
  NEMOViscousAssemblyCase testCase(markers.c_str(), rarefied.c_str());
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
  REQUIRE(coarse.GetMGLevel() == MESH_1);

  /*--- The boundary routine reads Kind_TimeIntScheme, which the driver copies from TIME_DISCRE_FLOW. ---*/
  config->SetKind_TimeIntScheme(EULER_EXPLICIT);

  CNEMONSSolver solver(&coarse, config, MESH_1);
  auto* nodes = dynamic_cast<CNEMONSVariable*>(solver.GetNodes());
  REQUIRE(nodes != nullptr);

  const auto nDim = coarse.GetnDim();
  const auto nSpecies = config->GetnSpecies();
  REQUIRE(nSpecies == 1);

  const auto wall = config->GetMarker_All_TagBound("y_minus");
  REQUIRE(wall >= 0);
  REQUIRE(coarse.GetnVertex(wall) > 0);

  CSolver& flow = solver;
  CSolver* solvers[MAX_SOLS] = {};
  solvers[FLOW_SOL] = &solver;
  auto origBuf = cout.rdbuf();
  cout.rdbuf(nullptr);
  flow.Preprocessing(&coarse, solvers, config, MESH_1, 0, RUNTIME_FLOW_SYS, false);
  cout.rdbuf(origBuf);

  /*--- Restriction zeros the coarse wall momentum and leaves the stored total energy. ---*/
  const su2double zero[3] = {0.0};
  ForEachOwnedWallNode(&coarse, wall,
                       [&](unsigned long, unsigned long iPoint) { nodes->SetVelSolutionVector(iPoint, zero); });

  origBuf = cout.rdbuf();
  cout.rdbuf(nullptr);
  flow.Preprocessing(&coarse, solvers, config, MESH_1, 0, RUNTIME_FLOW_SYS, false);
  cout.rdbuf(origBuf);
  SetSlipWallGradients(nodes, &coarse, wall);
  solver.Set_OldSolution();

  std::vector<su2double> rhoEBefore(coarse.GetnPoint(), 0.0);
  std::vector<su2double> internalBefore(coarse.GetnPoint(), 0.0);
  unsigned long checked = 0;
  ForEachOwnedWallNode(&coarse, wall, [&](unsigned long, unsigned long iPoint) {
    su2double density = 0.0;
    su2double mom2 = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      density += nodes->GetSolution_Old(iPoint, iSpecies);
    }
    REQUIRE(density > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double mom = nodes->GetSolution_Old(iPoint, nSpecies + iDim);
      REQUIRE(std::fabs(SU2_TYPE::GetValue(mom)) <= 1.0e-14);
      mom2 += mom * mom;
    }
    rhoEBefore[iPoint] = nodes->GetSolution_Old(iPoint, nSpecies + nDim);
    internalBefore[iPoint] = rhoEBefore[iPoint] - 0.5 * mom2 / density;
    const auto grad = nodes->GetGradient_Primitive(iPoint);
    REQUIRE(SU2_TYPE::GetValue(grad[nodes->GetVelIndex()][1]) == Approx(80.0));
    ++checked;
  });
  unsigned long globalChecked = 0;
  SU2_MPI::Allreduce(&checked, &globalChecked, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  REQUIRE(globalChecked > 0);

  solver.LinSysRes.SetValZero();
  flow.BC_Smoluchowski_Maxwell(&coarse, solvers, nullptr, nullptr, config, wall);

  const su2double tolerance = 1.0e-10;
  ForEachOwnedWallNode(&coarse, wall, [&](unsigned long, unsigned long iPoint) {
    su2double density = 0.0;
    su2double mom2 = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      density += nodes->GetSolution_Old(iPoint, iSpecies);
    }
    REQUIRE(density > 0.0);
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      const su2double mom = nodes->GetSolution_Old(iPoint, nSpecies + iDim);
      CHECK(std::fabs(SU2_TYPE::GetValue(mom)) <= tolerance);
      mom2 += mom * mom;
    }
    const su2double rhoEAfter = nodes->GetSolution_Old(iPoint, nSpecies + nDim);
    CHECK(std::fabs(SU2_TYPE::GetValue(rhoEAfter - rhoEBefore[iPoint])) <=
          tolerance * std::max(su2double(1.0), std::fabs(rhoEBefore[iPoint])));
    const su2double internalAfter = rhoEAfter - 0.5 * mom2 / density;
    CHECK(std::fabs(SU2_TYPE::GetValue(internalAfter - internalBefore[iPoint])) <=
          tolerance * std::max(su2double(1.0), std::fabs(internalBefore[iPoint])));
  });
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
