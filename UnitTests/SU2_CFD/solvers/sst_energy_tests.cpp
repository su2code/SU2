/*!
 * \file sst_energy_tests.cpp
 * \brief SST thermal-energy relaxation, and k in the vectorized JST matrix dissipation and MSW schemes.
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
#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include "../../UnitQuadTestCase.hpp"
#include "../../../SU2_CFD/include/variables/CNSVariable.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/diffusion/viscous_fluxes.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/centered.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/upwind.hpp"
#include "../../../SU2_CFD/include/numerics/flow/convection/fvs.hpp"

namespace {

/*--- 2D SST case on a 5x5 rectangle with extra options. The caller deletes the turbulence solver. ---*/
void InitSST(UnitQuadTestCase& test, const std::string& options) {
  test.config_options =
      "SOLVER= RANS\nMACH_NUMBER= 0.5\nREYNOLDS_NUMBER= 1e6\nKIND_TURB_MODEL= SST\n"
      "MESH_FORMAT= RECTANGLE\nMESH_BOX_SIZE= 5,5,5\n"
      "MARKER_HEATFLUX= (x_minus,0,x_plus,0,y_minus,0,y_plus,0)\n" +
      options;
  std::stringstream ss(test.config_options);
  test.config = std::make_unique<CConfig>(ss, SU2_COMPONENT::SU2_CFD, false);
  test.InitGeometry();
  test.solver =
      CSolverFactory::CreateSolverContainer(test.config->GetKind_Solver(), test.config.get(), test.geometry.get(), 0);
}

}  // namespace

TEST_CASE("SST relaxation limits thermal energy when k dominates", "[SST][UnderRelaxation]") {
  UnitQuadTestCase test;
  InitSST(test, "TIME_DISCRE_FLOW= EULER_IMPLICIT\nMAX_UPDATE_FLOW= 0.2\n");
  auto* flow = static_cast<CEulerSolver*>(test.solver[FLOW_SOL]);
  auto* nodes = flow->GetNodes();
  auto* turb = test.solver[TURB_SOL]->GetNodes();
  for (auto p = 0ul; p < test.geometry->GetnPoint(); ++p) {
    nodes->SetSolution(p, 0, 2.0);
    nodes->SetSolution(p, 1, 0.0);
    nodes->SetSolution(p, 2, 0.0);
    nodes->SetSolution(p, 3, 201.0);
    turb->SetSolution(p, 0, 100.0);
    for (auto v = 0u; v < 4; ++v) flow->LinSysSol(p, v) = 0.0;
    flow->LinSysSol(p, 3) = -10.0;
  }
  flow->ComputeUnderRelaxationFactor(test.config.get(), test.solver);
  CHECK(nodes->GetUnderRelaxation(0) == Approx(0.02));
  CHECK(201.0 - 10.0 * nodes->GetUnderRelaxation(0) - 200.0 > 0.0);
  // The multigrid correction uses the same limit, through the base class.
  CSolver* solver = test.solver[FLOW_SOL];
  const su2double large[] = {0.0, 0.0, 0.0, -10.0}, small[] = {0.0, 0.0, 0.0, -0.1};
  CHECK(solver->GetUpdateLimitFactor(test.solver, test.config.get(), 0, large) == Approx(0.02));
  CHECK(solver->GetUpdateLimitFactor(test.solver, test.config.get(), 0, small) == 1.0);
  // Exercise the production implicit-Euler caller, not only the relaxation helper.
  nodes->Set_OldSolution();
  flow->Jacobian.SetValZero();
  for (auto p = 0ul; p < test.geometry->GetnPoint(); ++p) {
    nodes->SetDelta_Time(p, test.geometry->nodes->GetVolume(p));
    nodes->SetRes_TruncErrorZero(p);
    for (auto v = 0u; v < 4; ++v) flow->LinSysRes(p, v) = 0.0;
    flow->LinSysRes(p, 3) = 10.0;
  }
  flow->ImplicitEuler_Iteration(test.geometry.get(), test.solver, test.config.get());
  CHECK(nodes->GetUnderRelaxation(0) == Approx(0.02));
  CHECK(nodes->GetSolution(0, 3) == Approx(200.8));
  delete test.solver[TURB_SOL];
}

TEST_CASE("JST matrix fourth-order k dissipation does not create pressure waves", "[SST][JST]") {
  UnitQuadTestCase test;
  InitSST(test, "CONV_NUM_METHOD_FLOW= JST_MAT\nENTROPY_FIX_COEFF= 0\n");
  auto& nodes = *static_cast<CEulerVariable*>(test.solver[FLOW_SOL]->GetNodes());
  const CVariable* turb = test.solver[TURB_SOL]->GetNodes();
  for (auto p = 0ul; p < test.geometry->GetnPoint(); ++p) {
    nodes.SetSensor(p, 0.0);
    for (auto v = 0u; v < 5; ++v) nodes.SetUnd_Lapl(p, v, 0.0);
  }
  nodes.SetUnd_Lapl(0, 3, 2.0);
  nodes.SetUnd_Lapl(0, 4, 2.0);  // the energy Laplacian comes entirely from rho*k
  CJSTmatScheme<CNoViscousFlux<2>> scheme(*test.config, MESH_0, turb);
  CPair<CCompressiblePrimitives<2, 7>> V;
  V.i.all = Double(0.0);
  V.i.density() = 1.0;
  V.i.pressure() = 1.0;
  V.i.speedSound() = sqrt(1.4);
  V.i.enthalpy() = 3.5;
  V.j = V.i;
  VectorDbl<4> flux, diff;
  flux = Double(0.0);
  diff = Double(0.0);
  VectorDbl<2> normal;
  normal(0) = 1.0;
  normal(1) = 0.0;
  MatrixDbl<4> ji, jj;
  scheme.finalizeFlux(flux, ji, jj, false, Double(1.0), Double(0.0), V.i, V, diff, Int(0ul), Int(1ul), *test.geometry,
                      nodes, normal);
  for (size_t lane = 0; lane < Double::Size; ++lane)
    for (size_t v = 0; v < 4; ++v) CHECK(flux(v)[lane] == Approx(0.0).margin(1e-12));
  delete test.solver[TURB_SOL];
}

TEST_CASE("JST matrix dissipation of a contact with a jump of k has no acoustic part", "[SST][JST]") {
  /*--- Contact at uniform pressure and velocity: density, k and the undivided Laplacians of rho and rho*k differ
   between the two points, and the Laplacians of rho*u and rho*E are consistent with them. The jump of rho*k, of 2nd
   (eps2) and 4th (eps4) order, must be removed before the projection on the characteristic waves and added back
   with the velocity eigenvalue, so that the matrix dissipation is |u.n| times the scalar dissipation. ---*/
  UnitQuadTestCase test;
  InitSST(test, "CONV_NUM_METHOD_FLOW= JST_MAT\nENTROPY_FIX_COEFF= 0\n");
  auto& nodes = *static_cast<CEulerVariable*>(test.solver[FLOW_SOL]->GetNodes());
  CVariable* turbNodes = test.solver[TURB_SOL]->GetNodes();
  const CVariable* turb = turbNodes;
  CJSTmatScheme<CNoViscousFlux<2>> scheme(*test.config, MESH_0, turb);

  const su2double gam = test.config->GetGamma(), p = 1.0, u[2] = {0.3, 0.2}, q2 = u[0] * u[0] + u[1] * u[1];
  const su2double sensor = 0.01, rho[2] = {1.4, 0.7}, k[2] = {0.1, 0.4};
  const su2double laplRho[2] = {0.05, -0.02}, laplRhoK[2] = {0.03, -0.01};
  su2double lapl[2][5];
  CPair<CCompressiblePrimitives<2, 7>> V;
  for (int side = 0; side < 2; ++side) {
    auto& W = side ? V.j : V.i;
    W.all = Double(0.0);
    W.velocity(0) = u[0];
    W.velocity(1) = u[1];
    W.pressure() = p;
    W.density() = rho[side];
    W.enthalpy() = gam / (gam - 1) * p / rho[side] + 0.5 * q2 + k[side];
    W.speedSound() = sqrt(gam * p / rho[side]);
    lapl[side][0] = laplRho[side];
    lapl[side][1] = u[0] * laplRho[side];
    lapl[side][2] = u[1] * laplRho[side];
    lapl[side][3] = 0.5 * q2 * laplRho[side] + laplRhoK[side];
    lapl[side][4] = laplRhoK[side];
    for (int v = 0; v < 5; ++v) nodes.SetUnd_Lapl(side, v, lapl[side][v]);
    nodes.SetSensor(side, sensor);
    turbNodes->SetSolution(side, 0, k[side]);
  }
  CCompressiblePrimitives<2, 7> avgV;
  for (size_t iVar = 0; iVar < 7; ++iVar) avgV.all(iVar) = 0.5 * (V.i.all(iVar) + V.j.all(iVar));

  /*--- As in CCenteredBase::ComputeFlux. ---*/
  const auto Ui = compressibleConservatives(V.i);
  const auto Uj = compressibleConservatives(V.j);
  VectorDbl<4> diffU;
  for (size_t iVar = 0; iVar < 3; ++iVar) diffU(iVar) = Ui.all(iVar) - Uj.all(iVar);
  diffU(3) = V.i.density() * V.i.enthalpy() - V.j.density() * V.j.enthalpy();

  VectorDbl<2> normal;  // unit normal, area 1
  normal(0) = 0.6;
  normal(1) = 0.8;
  const Double projVel = dot(avgV.velocity(), normal);
  VectorDbl<4> flux;
  flux = Double(0.0);
  MatrixDbl<4> ji, jj;
  scheme.finalizeFlux(flux, ji, jj, false, Double(1.0), projVel, avgV, V, diffU, Int(0ul), Int(1ul), *test.geometry,
                      nodes, normal);

  /*--- Scalar dissipation coefficients, as in CJSTmatScheme::finalizeFlux. ---*/
  const su2double ni = test.geometry->nodes->GetnNeighbor(0), nj = test.geometry->nodes->GetnNeighbor(1);
  const su2double sc2 = 3 * (ni + nj) / (ni * nj), sc4 = 0.25 * sc2 * sc2;
  const su2double eps2 = test.config->GetKappa_2nd_Flow() * sensor * sc2;
  const su2double eps4 = std::max(0.0, test.config->GetKappa_4th_Flow() - eps2) * sc4;
  REQUIRE(eps2 > 0.0);
  REQUIRE(eps4 > 0.0);

  for (size_t lane = 0; lane < Double::Size; ++lane) {
    for (size_t v = 0; v < 4; ++v) {
      const su2double scalarDissip = eps2 * diffU(v)[lane] - eps4 * (lapl[0][v] - lapl[1][v]);
      CAPTURE(v);
      CHECK(flux(v)[lane] == Approx(std::abs(projVel[lane]) * scalarDissip).epsilon(1e-10).margin(1e-14));
    }
  }
  delete test.solver[TURB_SOL];
}

TEST_CASE("Vectorized MSW matches the non-vectorized MSW with a jump of k", "[SST][MSW]") {
  UnitQuadTestCase test;
  InitSST(test, "CONV_NUM_METHOD_FLOW= MSW\n");
  auto& nodes = *static_cast<CEulerVariable*>(test.solver[FLOW_SOL]->GetNodes());
  CVariable* turbNodes = test.solver[TURB_SOL]->GetNodes();
  const CVariable* turb = turbNodes;
  CMSWScheme<CNoViscousFlux<2>> scheme(*test.config, MESH_0, turb);
  CUpwMSW_Flow reference(2, 4, test.config.get());

  const su2double gam = test.config->GetGamma(), gasConst = test.config->GetGas_ConstantND();
  const su2double area = 2.0, unit[2] = {0.6, 0.8}, normal[2] = {area * unit[0], area * unit[1]};

  struct State {
    su2double rho, u, v, p, k;
  };
  auto enthalpy = [&](const State& s) { return gam / (gam - 1) * s.p / s.rho + 0.5 * (s.u * s.u + s.v * s.v) + s.k; };

  /*--- Vectorized flux and Jacobians, with k of points 0 and 1 in the turbulence variables. ---*/
  auto simdFlux = [&](const State& a, const State& b, su2double sensor, MatrixDbl<4>& ji, MatrixDbl<4>& jj) {
    CPair<CCompressiblePrimitives<2, 6>> V;
    for (int side = 0; side < 2; ++side) {
      const State& s = side ? b : a;
      auto& W = side ? V.j : V.i;
      W.temperature() = s.p / (s.rho * gasConst);  // MSW computes the speed of sound from T
      W.velocity(0) = s.u;
      W.velocity(1) = s.v;
      W.pressure() = s.p;
      W.density() = s.rho;
      W.enthalpy() = enthalpy(s);
      turbNodes->SetSolution(side, 0, s.k);
      nodes.SetSensor(side, sensor);
    }
    CPair<CCompressibleConservatives<2>> U;
    U.i = compressibleConservatives(V.i);
    U.j = compressibleConservatives(V.j);
    VectorDbl<2> unitNormal, areaNormal;
    for (size_t iDim = 0; iDim < 2; ++iDim) {
      unitNormal(iDim) = unit[iDim];
      areaNormal(iDim) = normal[iDim];
    }
    VectorDbl<4> flux;
    flux = Double(0.0);
    scheme.finalizeFlux(flux, ji, jj, true, Double(area), unitNormal, areaNormal, V, U, Int(0ul), Int(1ul), Double(0.0),
                        nodes, *test.geometry);
    return flux;
  };

  /*--- Non-vectorized MSW (fvs.cpp), with the same states. ---*/
  su2double Vi[10] = {0.0}, Vj[10] = {0.0};
  auto referenceFlux = [&](const State& a, const State& b, su2double sensor) {
    for (int side = 0; side < 2; ++side) {
      const State& s = side ? b : a;
      su2double* W = side ? Vj : Vi;
      W[0] = s.p / (s.rho * gasConst);
      W[1] = s.u;
      W[2] = s.v;
      W[3] = s.p;
      W[4] = s.rho;
      W[5] = enthalpy(s);
      W[6] = sqrt(gam * s.p / s.rho);
    }
    reference.SetPrimitive(Vi, Vj);
    reference.SetTurbKineticEnergy(a.k, b.k);
    reference.SetSensor(sensor, sensor);
    reference.SetNormal(normal);
    return reference.ComputeResidual(test.config.get());
  };

  /*--- Same temperature on both sides, so that both versions have the same speed of sound. ---*/
  const State cases[][2] = {{{1.4, 0.0, 0.0, 1.0, 0.1}, {1.4, 0.0, 0.0, 1.0, 3.0}},       // pure jump of k at rest
                            {{1.4, 0.3, -0.1, 1.0, 0.1}, {0.7, 0.2, 0.05, 0.5, 0.4}},     // flow from i to j
                            {{1.4, -0.3, 0.1, 1.0, 0.1}, {0.7, -0.2, -0.05, 0.5, 0.4}}};  // flow from j to i

  for (const auto& states : cases) {
    /*--- Sensor 0: weighted states (MSW), sensor 0.5: Steger-Warming. ---*/
    for (const su2double sensor : {0.0, 0.5}) {
      MatrixDbl<4> ji, jj;
      const auto flux = simdFlux(states[0], states[1], sensor, ji, jj);
      const auto res = referenceFlux(states[0], states[1], sensor);
      CAPTURE(states[0].u, states[1].k, sensor);
      for (size_t lane = 0; lane < Double::Size; ++lane) {
        for (size_t iVar = 0; iVar < 4; ++iVar) {
          CHECK(flux(iVar)[lane] == Approx(res.residual[iVar]).epsilon(1e-10).margin(1e-12));
          for (size_t jVar = 0; jVar < 4; ++jVar) {
            CHECK(ji(iVar, jVar)[lane] == Approx(res.jacobian_i[iVar][jVar]).epsilon(1e-10).margin(1e-12));
            CHECK(jj(iVar, jVar)[lane] == Approx(res.jacobian_j[iVar][jVar]).epsilon(1e-10).margin(1e-12));
          }
        }
      }
    }
  }

  /*--- Pure jump of k at rest with the weighted states: pressure only, no mass or energy flux. ---*/
  MatrixDbl<4> ji, jj;
  const auto rest = simdFlux(cases[0][0], cases[0][1], 0.0, ji, jj);
  /*--- Uniform k: mass and momentum fluxes as without k, the energy flux gains k times the mass flux. ---*/
  State a = cases[1][0], b = cases[1][1];
  a.k = b.k = 0.0;
  const auto noTke = simdFlux(a, b, 0.0, ji, jj);
  a.k = b.k = 0.3;
  const auto uniformTke = simdFlux(a, b, 0.0, ji, jj);

  for (size_t lane = 0; lane < Double::Size; ++lane) {
    CHECK(rest(0)[lane] == Approx(0.0).margin(1e-12));
    CHECK(rest(1)[lane] == Approx(normal[0]).epsilon(1e-12));
    CHECK(rest(2)[lane] == Approx(normal[1]).epsilon(1e-12));
    CHECK(rest(3)[lane] == Approx(0.0).margin(1e-12));
    for (size_t iVar = 0; iVar < 3; ++iVar)
      CHECK(uniformTke(iVar)[lane] == Approx(noTke(iVar)[lane]).epsilon(1e-12).margin(1e-12));
    CHECK(uniformTke(3)[lane] - noTke(3)[lane] == Approx(0.3 * noTke(0)[lane]).epsilon(1e-10).margin(1e-12));
  }
  delete test.solver[TURB_SOL];
}
