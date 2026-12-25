/*!
 * \file pressure_outlet_test_utils.hpp
 * \brief Shared fixture and independent references for the static-pressure outlet tests.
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

#pragma once

#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include "catch.hpp"
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/solvers/CEulerSolver.hpp"
#include "../../../SU2_CFD/include/variables/CNSVariable.hpp"
#include "../../../SU2_CFD/include/fluid/CIdealGas.hpp"
#include "../../../SU2_CFD/include/fluid/CPengRobinson.hpp"
#include "../../../SU2_CFD/include/fluid/CVanDerWaalsGas.hpp"
#include "../../../SU2_CFD/include/numerics/flow/convection/hllc.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

/*--- Reference state of the tests: siloxane MDM near its critical point, or an ideal gas at the same p and rho. ---*/
constexpr double OUTLET_TEST_P = 1500112, OUTLET_TEST_RHO = 230;
constexpr unsigned short OUTLET_TEST_MAXVAR = 5;

// Gases of the outlet tests: 0 ideal (gamma 1.4), 1 Peng-Robinson, 2 van der Waals.
inline std::unique_ptr<CFluidModel> MakeOutletTestGas(unsigned short kind) {
  if (kind == 0) return std::unique_ptr<CFluidModel>(new CIdealGas(1.4, 35.152));
  if (kind == 1) return std::unique_ptr<CFluidModel>(new CPengRobinson(1.0125, 35.152, 1415200, 564.1, .529));
  return std::unique_ptr<CFluidModel>(new CVanDerWaalsGas(1.0125, 35.152, 1415200, 564.1));
}

// Configuration of a box case (x_minus..z_plus) with the gas of MakeOutletTestGas; the caller adds the markers.
inline std::string OutletTestOptions(unsigned short dim, unsigned short kind, double turbulentK = 0,
                                     bool implicit = true, const std::string& boxSize = "5,5,5") {
  std::ostringstream options;
  options << std::setprecision(17) << "SOLVER= " << (turbulentK ? "RANS" : "EULER")
          << "\nMESH_FORMAT= " << (dim == 2 ? "RECTANGLE" : "BOX") << "\nMESH_BOX_SIZE= " << boxSize
          << "\nREF_DIMENSIONALIZATION= DIMENSIONAL\nMACH_NUMBER= 0.3\nFREESTREAM_OPTION= DENSITY_FS"
          << "\nFREESTREAM_DENSITY= " << OUTLET_TEST_RHO << "\nFREESTREAM_PRESSURE= " << OUTLET_TEST_P
          << "\nFLUID_MODEL= "
          << (kind == 0   ? "IDEAL_GAS"
              : kind == 1 ? "PR_GAS"
                          : "VW_GAS")
          << "\nGAMMA_VALUE= " << (kind == 0 ? "1.4" : "1.0125")
          << "\nGAS_CONSTANT= 35.152\nCRITICAL_PRESSURE= 1415200\nCRITICAL_TEMPERATURE= 564.1\nACENTRIC_FACTOR= 0.529"
          << "\nCONV_NUM_METHOD_FLOW= HLLC\nTIME_DISCRE_FLOW= "
          << (implicit ? "EULER_IMPLICIT" : "RUNGE-KUTTA_EXPLICIT") << '\n';
  if (turbulentK)
    options << "KIND_TURB_MODEL= SST\nINIT_OPTION= TD_CONDITIONS\nREYNOLDS_NUMBER= 1E6\n"
               "VISCOSITY_MODEL= CONSTANT_VISCOSITY\nCONDUCTIVITY_MODEL= CONSTANT_CONDUCTIVITY\n";
  return options.str();
}

// Conservative state with the reference p and rho, the given velocity and turbulent kinetic energy.
inline void OutletTestState(CFluidModel& gas, unsigned short dim, const su2double* velocity, double turbulentK,
                            su2double* state) {
  gas.SetTDState_Prho(OUTLET_TEST_P, OUTLET_TEST_RHO);
  state[0] = OUTLET_TEST_RHO;
  for (auto d = 0u; d < dim; ++d) state[d + 1] = OUTLET_TEST_RHO * velocity[d];
  state[dim + 1] =
      OUTLET_TEST_RHO * (gas.GetStaticEnergy() + .5 * GeometryToolbox::SquaredNorm(dim, velocity) + turbulentK);
}

// Uniform flow (and grid velocity) at every point, with zero residual and Jacobian.
inline void SetOutletTestState(UnitQuadTestCase& test, CFluidModel& gas, const su2double* state, const su2double* grid,
                               double turbulentK) {
  if (turbulentK) {
    gas.SetLaminarViscosityModel(test.config.get());
    gas.SetThermalConductivityModel(test.config.get());
  }
  auto* solver = test.solver[FLOW_SOL];
  auto* nodes = static_cast<CEulerVariable*>(solver->GetNodes());
  const auto nVar = solver->GetnVar();
  for (auto point = 0ul; point < test.geometry->GetnPoint(); ++point) {
    nodes->SetSolution(point, state);
    nodes->SetSolution_Old(point, state);
    if (turbulentK) {
      test.solver[TURB_SOL]->GetNodes()->SetSolution(point, 0, turbulentK);
      REQUIRE(static_cast<CNSVariable*>(nodes)->SetPrimVar(point, 0, turbulentK, &gas));
    } else {
      REQUIRE(nodes->SetPrimVar(point, &gas));
    }
    nodes->SetSecondaryVar(point, &gas);
    if (grid != nullptr) test.geometry->nodes->SetGridVel(point, grid);
    for (auto k = 0u; k < nVar; ++k) solver->LinSysRes(point, k) = 0;
    su2double zero[OUTLET_TEST_MAXVAR * OUTLET_TEST_MAXVAR] = {};
    solver->Jacobian.SetBlock(point, point, zero);
  }
}

inline unsigned short OutletTestMarker(const CConfig& config, const std::string& tag) {
  for (auto marker = 0u; marker < config.GetnMarker_All(); ++marker)
    if (config.GetMarker_All_TagBound(marker) == tag) return marker;
  FAIL("marker " << tag << " not found");
  return 0;
}

// Outward area normal and unit normal of a boundary vertex.
inline void OutwardNormal(const CGeometry& geometry, unsigned short marker, unsigned long vertex, unsigned short dim,
                          su2double* normal, su2double* unit) {
  geometry.vertex[marker][vertex]->GetNormal(normal);
  const su2double area = GeometryToolbox::Norm(dim, normal);
  for (auto d = 0u; d < dim; ++d) unit[d] = (normal[d] = -normal[d]) / area;
}

// Mock numerics that return the boundary state as the residual and unit flux Jacobians, or zero (no diffusion).
class OutletFluxProbe final : public CNumerics {
  su2double residual[OUTLET_TEST_MAXVAR] = {}, matrix[OUTLET_TEST_MAXVAR][OUTLET_TEST_MAXVAR] = {};
  const su2double* rows[OUTLET_TEST_MAXVAR];
  bool zero;

 public:
  OutletFluxProbe(unsigned short dim, const CConfig* config, bool zeroFlux = false)
      : CNumerics(dim, dim + 2, config), zero(zeroFlux) {
    for (auto k = 0u; k < nVar; ++k) {
      rows[k] = matrix[k];
      matrix[k][k] = zero ? 0 : 1;
    }
  }
  ResidualType<> ComputeResidual(const CConfig*) override {
    if (!zero) {
      const su2double rho = V_j[nDim + 2], p = V_j[nDim + 1];
      residual[0] = rho;
      for (auto d = 0u; d < nDim; ++d) residual[d + 1] = rho * V_j[d + 1];
      residual[nDim + 1] = rho * V_j[nDim + 3] - p;
    }
    return {residual, rows, rows};
  }
};

// Physical boundary flux F(U_b).N - (v_grid.N) U_b of the Riemann outlets. The total energy contains the SST k,
// which is not part of the EOS energy.
inline void PhysicalOutletFlux(CFluidModel& gas, const CNumerics& numerics, unsigned short dim,
                               const su2double* boundary, const su2double* normal, const su2double* grid,
                               su2double* flux, su2double turbulentK = 0) {
  su2double velocity[3];
  for (auto d = 0u; d < dim; ++d) velocity[d] = boundary[d + 1] / boundary[0];
  const su2double energy = boundary[dim + 1] / boundary[0];
  gas.SetTDState_rhoe(boundary[0], energy - .5 * GeometryToolbox::SquaredNorm(dim, velocity) - turbulentK);
  const su2double pressure = gas.GetPressure(), enthalpy = energy + pressure / boundary[0];
  numerics.GetInviscidProjFlux(&boundary[0], velocity, &pressure, &enthalpy, normal, flux);
  const su2double gridFlux = grid ? GeometryToolbox::DotProduct(dim, grid, normal) : 0.0;
  for (auto k = 0u; k < dim + 2u; ++k) flux[k] -= gridFlux * boundary[k];
}

// Primitive boundary state that the scalar solvers read: it must match the EOS state of the last flux evaluation.
inline void CheckOutletPrimitives(const su2double* primitive, const CFluidModel& gas, unsigned short dim) {
  CHECK(SU2_TYPE::GetValue(primitive[0]) == Approx(SU2_TYPE::GetValue(gas.GetTemperature())).epsilon(1e-8));
  CHECK(SU2_TYPE::GetValue(primitive[dim + 1]) == Approx(SU2_TYPE::GetValue(gas.GetPressure())).epsilon(1e-8));
  CHECK(SU2_TYPE::GetValue(primitive[dim + 2]) == Approx(SU2_TYPE::GetValue(gas.GetDensity())).epsilon(1e-8));
  CHECK(SU2_TYPE::GetValue(primitive[dim + 4]) == Approx(SU2_TYPE::GetValue(gas.GetSoundSpeed())).epsilon(1e-8));
}

// Independent primitive-variable wave decomposition of the outgoing-wave projection.
inline void OutgoingOutletIncrement(CFluidModel& gas, unsigned short dim, const su2double* state,
                                    const su2double* normal, su2double gridNormal, su2double turbulentK,
                                    unsigned short column, su2double* increment) {
  const auto rho = state[0];
  su2double velocity[3] = {}, dv[3] = {};
  const su2double drho = column == 0 ? 1.0 : 0.0;
  for (auto d = 0u; d < dim; ++d) {
    velocity[d] = state[d + 1] / rho;
    dv[d] = ((column == d + 1 ? 1.0 : 0.0) - velocity[d] * drho) / rho;
  }
  const auto energy = state[dim + 1] / rho;
  gas.SetTDState_rhoe(rho, energy - .5 * GeometryToolbox::SquaredNorm(dim, velocity) - turbulentK);
  const auto sound = gas.GetSoundSpeed(), dpde = gas.GetdPde_rho(), dpdrho = gas.GetdPdrho_e();
  const su2double de =
      ((column == dim + 1 ? 1.0 : 0.0) - energy * drho) / rho - GeometryToolbox::DotProduct(dim, velocity, dv);
  const su2double dp = dpdrho * drho + dpde * de;
  const su2double q = GeometryToolbox::DotProduct(dim, velocity, normal) - gridNormal;
  const su2double dq = GeometryToolbox::DotProduct(dim, dv, normal);
  su2double projectedRho = 0, projectedP = 0, projectedVelocity[3] = {};
  if (q >= 0) {
    projectedRho = drho - dp / (sound * sound);
    for (auto d = 0u; d < dim; ++d) projectedVelocity[d] = dv[d] - dq * normal[d];
  }
  for (const auto sign : {-1, 1}) {
    if (q + sign * sound < 0) continue;
    const su2double amplitude = .5 * (dp + sign * rho * sound * dq);
    projectedRho += amplitude / (sound * sound);
    projectedP += amplitude;
    for (auto d = 0u; d < dim; ++d) projectedVelocity[d] += sign * amplitude / (rho * sound) * normal[d];
  }
  increment[0] = projectedRho;
  for (auto d = 0u; d < dim; ++d) increment[d + 1] = velocity[d] * projectedRho + rho * projectedVelocity[d];
  increment[dim + 1] = energy * projectedRho + rho * (projectedP - dpdrho * projectedRho) / dpde +
                       rho * GeometryToolbox::DotProduct(dim, velocity, projectedVelocity);
}

// Backflow reservoir of a marker from MARKER_OUTLET_BACKFLOW (dimensional test cases); false without one.
inline bool OutletTestReservoir(const CConfig& config, const std::string& tag,
                                CEulerSolver::PressureOutletReservoir& reservoir) {
  const auto* spec = config.GetOutletBackflowSpec(tag);
  if (spec == nullptr) return false;
  reservoir.totalTemperature = spec->totalTemperature;
  reservoir.totalPressure = spec->totalPressure;
  for (auto d = 0u; d < 3; ++d) reservoir.direction[d] = spec->direction[d];
  reservoir.interiorTangential = spec->type == OUTLET_BACKFLOW_TYPE::INTERIOR_TANGENTIAL;
  return true;
}

// Expected ratio of the outlet and reservoir pressures at a point to their values at z = 0 (dimensional test cases).
inline double OutletTestHeightFactor(const CConfig& config, const CGeometry& geometry, unsigned long point) {
  if (!config.GetGravityForce()) return 1;
  const double height = SU2_TYPE::GetValue(geometry.nodes->GetCoord(point, geometry.GetnDim() - 1));
  return exp(-OUTLET_TEST_RHO * 9.80665 * height / OUTLET_TEST_P);
}

// Boundary state that the static-pressure outlets of a steady run use (CEulerSolver::BuildPressureOutletState):
// the outlet state, the reservoir inflow state where that state enters relative to the grid (if it can be built),
// the sonic backflow state for flow entering through every characteristic, or else the interior.
// Returns true if a fallback was used.
inline bool ExpectedSteadyOutletState(CFluidModel& gas, unsigned short dim, const su2double* state,
                                      const su2double* normal, su2double gridNormal, su2double pressure,
                                      su2double turbulentK, bool idealGas, su2double gamma, su2double* boundary,
                                      const CEulerSolver::PressureOutletReservoir* reservoir = nullptr) {
  using Status = CEulerSolver::PressureOutletStatus;
  auto status = CEulerSolver::ComputePressureOutletState(&gas, dim, state, normal, gridNormal, pressure, turbulentK,
                                                         idealGas, gamma, boundary);
  if (reservoir != nullptr &&
      (status == Status::Backflow ||
       (status == Status::Valid &&
        GeometryToolbox::DotProduct(dim, boundary + 1, normal) < gridNormal * boundary[0])) &&
      CEulerSolver::ComputeReservoirInflowState(&gas, dim, state, normal, gridNormal, pressure, turbulentK, idealGas,
                                                gamma, *reservoir, boundary) == Status::Valid)
    return false;
  if (status == Status::Valid) return false;
  if (status == Status::Backflow)
    status = CEulerSolver::ComputeSonicBackflowState(&gas, dim, state, normal, gridNormal, pressure, turbulentK,
                                                     idealGas, gamma, boundary);
  if (status != Status::Valid)
    for (auto k = 0u; k < dim + 2u; ++k) boundary[k] = state[k];
  return true;
}

// Fallback count of the last boundary call: the monitor sums and resets it. Its warnings go to the given string.
inline unsigned long CountOutletFallbacks(CSolver* solver, const CConfig* config, std::string* warnings = nullptr) {
  std::ostringstream quiet;
  auto* buffer = std::cout.rdbuf(quiet.rdbuf());
  auto* euler = static_cast<CEulerSolver*>(solver);
  euler->MonitorPressureOutletFallbacks(config);
  std::cout.rdbuf(buffer);
  if (warnings != nullptr) *warnings = quiet.str();
  return euler->GetPressureOutletFallbacks();
}

// Implicit block of a Riemann outlet: the physical flux Jacobian at the boundary state along the outgoing waves of the
// interior state, checked by finite differences. The block may be stored in reduced precision.
template <class Scalar>
void CheckRiemannOutletJacobian(const Scalar* block, CFluidModel& gas, const CNumerics& numerics, unsigned short dim,
                                const su2double* state, const su2double* boundary, const su2double* unit,
                                const su2double* normal, const su2double* grid, su2double turbulentK = 0) {
  const su2double gridNormal = grid ? GeometryToolbox::DotProduct(dim, grid, unit) : 0.0;
  gas.SetTDState_rhoe(state[0], state[dim + 1] / state[0] -
                                    .5 * GeometryToolbox::SquaredNorm(dim, state + 1) / (state[0] * state[0]) -
                                    turbulentK);
  const double rho = SU2_TYPE::GetValue(state[0]), sound = SU2_TYPE::GetValue(gas.GetSoundSpeed());
  for (auto column = 0u; column < dim + 2u; ++column) {
    su2double plus[5], minus[5], fp[5], fm[5], increment[5];
    OutgoingOutletIncrement(gas, dim, state, unit, gridNormal, turbulentK, column, increment);
    const double delta = 2e-5 * fmax(fabs(SU2_TYPE::GetValue(state[column])), column == 0 ? rho : rho * sound);
    for (auto k = 0u; k < dim + 2u; ++k) {
      plus[k] = boundary[k] + delta * increment[k];
      minus[k] = boundary[k] - delta * increment[k];
    }
    PhysicalOutletFlux(gas, numerics, dim, plus, normal, grid, fp, turbulentK);
    PhysicalOutletFlux(gas, numerics, dim, minus, normal, grid, fm, turbulentK);
    for (auto row = 0u; row < dim + 2u; ++row)
      CHECK(block[row * (dim + 2) + column] ==
            Approx(SU2_TYPE::GetValue((fp[row] - fm[row]) / (2 * delta))).epsilon(5e-4).margin(2e-5));
  }
}

// Outlet x_plus whose MARKER_OUTLET_BACKFLOW reservoir takes the total temperature of the outgoing flow: MARKER_OUTLET
// with the ideal gas, or MARKER_RIEMANN (STATIC_PRESSURE) with Peng-Robinson. Below y = 0.6 the flow leaves with a
// density and speed that grow with y; above it (or everywhere) it enters with another temperature. The grid can move
// outward along x. Optionally with the SST k (a fraction of a^2) and with the free-stream scaling
// FREESTREAM_PRESS_EQ_ONE. Velocities, k and the averages are dimensional; the solver works with the scaled values.
struct AveragedReservoirCase {
  UnitQuadTestCase test;
  std::unique_ptr<CFluidModel> gas;
  unsigned short kind, marker = 0;
  bool allBackflow;
  double sound = 0, grid = 0, turbulentK = 0, rhoRef = 1, uRef = 1;

  AveragedReservoirCase(unsigned short gasKind, double totalPressure, double gridMach = 0, bool everywhere = false,
                        double kFraction = 0, bool scaled = false)
      : gas(MakeOutletTestGas(gasKind)), kind(gasKind), allBackflow(everywhere) {
    gas->SetTDState_Prho(OUTLET_TEST_P, OUTLET_TEST_RHO);
    sound = SU2_TYPE::GetValue(gas->GetSoundSpeed());
    grid = gridMach * sound;
    turbulentK = kFraction * sound * sound;
    std::string base = OutletTestOptions(2, kind, turbulentK, true, "5,9,5");
    const std::string dimensional = "REF_DIMENSIONALIZATION= DIMENSIONAL";
    if (scaled)
      base.replace(base.find(dimensional), dimensional.size(), "REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE");
    std::ostringstream options;
    options << std::setprecision(17) << base << "MARKER_EULER= (x_minus,y_minus,y_plus)\nMARKER_MONITORING= (x_minus)\n"
            << (kind == 0 ? "MARKER_OUTLET= (x_plus," : "MARKER_RIEMANN= (x_plus,STATIC_PRESSURE,") << OUTLET_TEST_P
            << (kind == 0 ? ")\n" : ",0,0,0,0)\n") << "MARKER_OUTLET_BACKFLOW= (x_plus,0," << totalPressure
            << ",0,0,0)\n";
    if (grid != 0) options << "GRID_MOVEMENT= STEADY_TRANSLATION\nTRANSLATION_RATE= " << grid << ",0,0\n";
    test.config_options = options.str();
    test.InitConfig();
    test.InitGeometry();
    test.InitSolver();
    marker = OutletTestMarker(*test.config, "x_plus");
    rhoRef = SU2_TYPE::GetValue(test.config->GetDensity_Ref());
    uRef = SU2_TYPE::GetValue(test.config->GetVelocity_Ref());
  }

  bool Backflow(double y) const { return allBackflow || y > .6; }

  // Conservative state at height y; the velocity is in the lab frame.
  void State(double y, su2double* state) const {
    const double spread = kind == 0 ? .5 : .1;
    const double rho = OUTLET_TEST_RHO * (Backflow(y) ? 1 - spread : 1 + spread * y);
    const su2double velocity[2] = {(Backflow(y) ? -.2 : .1 + .4 * y) * sound, .1 * sound};
    gas->SetTDState_Prho(OUTLET_TEST_P, rho);
    state[0] = rho;
    for (auto d = 0u; d < 2; ++d) state[d + 1] = rho * velocity[d];
    state[3] = rho * (gas->GetStaticEnergy() + .5 * GeometryToolbox::SquaredNorm(2, velocity) + turbulentK);
  }

  // Sets the state at every point, changes the total energy of one point, then runs the flow preprocessing and the
  // outlet as in an iteration.
  void Run(unsigned long changedPoint = 0, su2double changedEnergy = 0) {
    auto* solver = test.solver[FLOW_SOL];
    const su2double gridVelocity[2] = {grid / uRef, 0};
    for (auto point = 0ul; point < test.geometry->GetnPoint(); ++point) {
      su2double state[4];
      State(SU2_TYPE::GetValue(test.geometry->nodes->GetCoord(point, 1)), state);
      state[0] /= rhoRef;
      for (auto iVar = 1u; iVar < 4; ++iVar) state[iVar] /= rhoRef * (iVar < 3 ? uRef : uRef * uRef);
      if (changedEnergy != 0 && point == changedPoint) state[3] = changedEnergy;
      if (turbulentK) test.solver[TURB_SOL]->GetNodes()->SetSolution(point, 0, turbulentK / (uRef * uRef));
      solver->GetNodes()->SetSolution(point, state);
      solver->GetNodes()->SetSolution_Old(point, state);
      if (grid != 0) test.geometry->nodes->SetGridVel(point, gridVelocity);
    }
    auto* config = test.config.get();
    SU2_OMP_PARALLEL {
      solver->Preprocessing(test.geometry.get(), test.solver, config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
      if (kind == 0) {
        OutletFluxProbe probe(2, config);
        solver->BC_Outlet(test.geometry.get(), test.solver, &probe, nullptr, config, marker);
      } else {
        CUpwGeneralHLLC_Flow numerics(2, 4, config);
        solver->BC_Riemann(test.geometry.get(), test.solver, &numerics, nullptr, config, marker);
      }
    }
  }

  // Independent average of the total enthalpy (lab frame) of the outlet vertices: weighted by the mass flow relative
  // to the grid over the vertices where it leaves (default), by the absolute mass flow over all vertices, by the area
  // over the outflow vertices, or by the mass flow relative to the lab frame. NaN without weights.
  enum class Weights { Outflow, AllVertices, Area, LabFrame };
  double AverageTotalEnthalpy(Weights weights = Weights::Outflow) const {
    double weightSum = 0, sum = 0;
    for (auto vertex = 0ul; vertex < test.geometry->nVertex[marker]; ++vertex) {
      const auto point = test.geometry->vertex[marker][vertex]->GetNode();
      if (!test.geometry->nodes->GetDomain(point)) continue;
      su2double normal[2], unit[2], state[4];
      OutwardNormal(*test.geometry, marker, vertex, 2, normal, unit);
      State(SU2_TYPE::GetValue(test.geometry->nodes->GetCoord(point, 1)), state);
      const double rho = SU2_TYPE::GetValue(state[0]), u = SU2_TYPE::GetValue(state[1]) / rho;
      const double v = SU2_TYPE::GetValue(state[2]) / rho, area = SU2_TYPE::GetValue(GeometryToolbox::Norm(2, normal));
      const double frame = weights == Weights::LabFrame ? 0 : grid;
      const double flux = rho * ((u - frame) * SU2_TYPE::GetValue(unit[0]) + v * SU2_TYPE::GetValue(unit[1])) * area;
      if (!(flux > 0) && weights != Weights::AllVertices) continue;
      gas->SetTDState_Prho(OUTLET_TEST_P, rho);
      const double enthalpy = SU2_TYPE::GetValue(gas->GetStaticEnergy()) + OUTLET_TEST_P / rho + .5 * (u * u + v * v);
      const double weight = weights == Weights::Area ? area : fabs(flux);
      weightSum += weight;
      sum += weight * enthalpy;
    }
    return weightSum > 0 ? sum / weightSum : std::nan("");
  }
};
