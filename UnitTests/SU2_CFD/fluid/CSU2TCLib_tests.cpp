/*!
 * \file CSU2TCLib_tests.cpp
 * \brief Unit tests for CSU2TCLib, CNEMOGas, and CUpwMSW_NEMO (AIR-7 heavy-species
 *        indexing, electron energy conservation, thermodynamic partial derivatives,
 *        face-state consistency, and MSW energy-vector aliasing).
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
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../../../Common/include/CConfig.hpp"
#include "../../../SU2_CFD/include/fluid/CSU2TCLib.hpp"
#include "../../../SU2_CFD/include/numerics/NEMO/convection/msw.hpp"
#include "../../../SU2_CFD/include/variables/CNEMOEulerVariable.hpp"

namespace {

std::unique_ptr<CConfig> MakeNemoConfig(const std::string& gas_model, const std::string& composition,
                                        const std::string& transport_model = "WILKE",
                                        const std::string& timeScheme = "EULER_EXPLICIT") {
  std::stringstream ss;
  ss << "SOLVER= NEMO_EULER\n"
     << "FLUID_MODEL= SU2_NONEQ\n"
     << "GAS_MODEL= " << gas_model << "\n"
     << "GAS_COMPOSITION= (" << composition << ")\n"
     << "TRANSPORT_COEFF_MODEL= " << transport_model << "\n"
     << "INIT_OPTION= TD_CONDITIONS\n"
     << "MACH_NUMBER= 10.0\n"
     << "FREESTREAM_PRESSURE= 20.0\n"
     << "FREESTREAM_TEMPERATURE= 250.0\n"
     << "FREESTREAM_TEMPERATURE_VE= 250.0\n"
     << "CONV_NUM_METHOD_FLOW= MSW\n"
     << "TIME_DISCRE_FLOW= " << timeScheme << "\n";
  return std::make_unique<CConfig>(ss, SU2_COMPONENT::SU2_CFD, false);
}

std::unique_ptr<CConfig> MakeAir7Config() {
  return MakeNemoConfig("AIR-7", "1.0E-14, 0.76699999945, 0.233, 1.0E-12, 1.0E-12, 1.0E-12, 5.47E-10");
}

struct State2D {
  std::vector<su2double> rhos;
  std::vector<su2double> U;
  std::vector<su2double> V;
  std::vector<su2double> eves;
};

State2D BuildState2D(CSU2TCLib& gas, const std::vector<su2double>& rhos, su2double T, su2double Tve, su2double u,
                     su2double v) {
  const unsigned short nSpecies = static_cast<unsigned short>(rhos.size());
  const unsigned short nDim = 2;
  const unsigned short nVar = nSpecies + nDim + 2;
  const unsigned short nPrimVar = nSpecies + nDim + 10;

  su2double rho_tot = 0.0;
  for (unsigned short s = 0; s < nSpecies; ++s) rho_tot += rhos[s];

  State2D st;
  st.rhos = rhos;
  gas.SetTDStateRhosTTv(st.rhos, T, Tve);
  const auto energies = gas.ComputeMixtureEnergies();
  st.eves = gas.ComputeSpeciesEve(Tve);
  const su2double P = gas.ComputePressure();
  const su2double a = gas.ComputeSoundSpeed();
  const su2double rhoCvtr = gas.ComputerhoCvtr();
  const su2double rhoCvve = gas.ComputerhoCvve();
  const su2double ke = 0.5 * rho_tot * (u * u + v * v);
  const su2double rhoE = rho_tot * energies[0] + ke;
  const su2double rhoEve = rho_tot * energies[1];

  st.U.assign(nVar, 0.0);
  for (unsigned short s = 0; s < nSpecies; ++s) st.U[s] = rhos[s];
  st.U[nSpecies] = rho_tot * u;
  st.U[nSpecies + 1] = rho_tot * v;
  st.U[nSpecies + 2] = rhoE;
  st.U[nSpecies + 3] = rhoEve;

  st.V.assign(nPrimVar, 0.0);
  for (unsigned short s = 0; s < nSpecies; ++s) st.V[s] = rhos[s];
  st.V[nSpecies] = T;
  st.V[nSpecies + 1] = Tve;
  st.V[nSpecies + 2] = u;
  st.V[nSpecies + 3] = v;
  st.V[nSpecies + nDim + 2] = P;
  st.V[nSpecies + nDim + 3] = rho_tot;
  st.V[nSpecies + nDim + 4] = (rhoE + P) / rho_tot;
  st.V[nSpecies + nDim + 5] = a;
  st.V[nSpecies + nDim + 6] = rhoCvtr;
  st.V[nSpecies + nDim + 7] = rhoCvve;
  return st;
}

void CheckDerivativesFD(CSU2TCLib& gas, const State2D& st, su2double Tve_guess, std::vector<su2double>& dPdU,
                        std::vector<su2double>& dTdU, std::vector<su2double>& dTvedU) {
  const unsigned short nSpecies = static_cast<unsigned short>(st.rhos.size());
  const unsigned short nVar = static_cast<unsigned short>(st.U.size());
  const su2double nan_val = std::numeric_limits<su2double>::quiet_NaN();

  dPdU.assign(nVar, nan_val);
  dTdU.assign(nVar, nan_val);
  dTvedU.assign(nVar, nan_val);
  gas.ComputedPdU(st.V.data(), st.eves, dPdU.data());
  gas.ComputedTdU(st.V.data(), dTdU.data());
  gas.ComputedTvedU(st.V.data(), st.eves, dTvedU.data());

  auto eval_state = [&](const std::vector<su2double>& U, su2double& P_out, su2double& T_out, su2double& Tve_out) {
    std::vector<su2double> rr(nSpecies);
    su2double r = 0.0;
    for (unsigned short s = 0; s < nSpecies; ++s) {
      rr[s] = U[s];
      r += U[s];
    }
    const su2double uu = U[nSpecies] / r;
    const su2double vv = U[nSpecies + 1] / r;
    const su2double ke_loc = 0.5 * r * (uu * uu + vv * vv);
    const auto TT = gas.ComputeTemperatures(rr, U[nSpecies + 2], U[nSpecies + 3], ke_loc, Tve_guess);
    gas.SetTDStateRhosTTv(rr, TT[0], TT[1]);
    T_out = TT[0];
    Tve_out = TT[1];
    P_out = gas.ComputePressure();
  };

  for (unsigned short k = 0; k < nVar; ++k) {
    CAPTURE(k);
    REQUIRE(std::isfinite(dPdU[k]));
    REQUIRE(std::isfinite(dTdU[k]));
    REQUIRE(std::isfinite(dTvedU[k]));

    const su2double eps = 1e-4 * std::max(std::abs(st.U[k]), su2double(1e-12));
    auto Up = st.U, Um = st.U;
    Up[k] += eps;
    Um[k] -= eps;
    su2double Pp = 0.0, Tp = 0.0, Tvep = 0.0;
    su2double Pm = 0.0, Tm = 0.0, Tvem = 0.0;
    eval_state(Up, Pp, Tp, Tvep);
    eval_state(Um, Pm, Tm, Tvem);

    const su2double fd_P = (Pp - Pm) / (2.0 * eps);
    const su2double fd_T = (Tp - Tm) / (2.0 * eps);
    const su2double fd_Tve = (Tvep - Tvem) / (2.0 * eps);

    CHECK(dPdU[k] == Approx(fd_P).epsilon(1e-4).margin(1e-6));
    CHECK(dTdU[k] == Approx(fd_T).epsilon(1e-4).margin(1e-6));
    CHECK(dTvedU[k] == Approx(fd_Tve).epsilon(1e-4).margin(1e-6));
  }
}

}  // namespace

TEST_CASE("CSU2TCLib AIR-7 ctor initializes Cvtrs, includes NO+, and matches gamma identity", "[CSU2TCLib][NEMO]") {
  auto config = MakeAir7Config();
  CSU2TCLib gas(config.get(), 2, false);

  const su2double Ru = 1000.0 * UNIVERSAL_GAS_CONSTANT;
  const auto& M = gas.GetSpeciesMolarMass();
  const su2double expected_noplus_cvtr = 2.5 * Ru / M[6];

  // Call ComputerhoCvtr() on a freshly constructed instance BEFORE calling GetSpeciesCvTraRot().
  std::vector<su2double> rhos_noplus = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
  gas.SetTDStateRhosTTv(rhos_noplus, 5000.0, 5000.0);
  CHECK(gas.ComputerhoCvtr() == Approx(expected_noplus_cvtr).epsilon(1e-12));

  const auto& Cvtr = gas.GetSpeciesCvTraRot();
  REQUIRE(Cvtr.size() == 7);
  CHECK(Cvtr[0] == Approx(0.0).epsilon(0.0).margin(1e-15));
  CHECK(Cvtr[6] == Approx(expected_noplus_cvtr).epsilon(1e-12));

  // Verify ComputeGamma() matches frozen sound-speed definition a^2 * rho / p on an ionized AIR-7 mixture.
  const su2double rho_tot = 2.5e-3;
  const su2double Y_noplus = 0.04;
  const su2double Y_e = Y_noplus * (M[0] / M[6]);
  const su2double Y_N = 0.25, Y_O = 0.20, Y_NO = 0.05, Y_O2 = 0.01;
  const su2double Y_N2 = 1.0 - (Y_e + Y_O2 + Y_NO + Y_N + Y_O + Y_noplus);
  std::vector<su2double> rhos_mix = {rho_tot * Y_e, rho_tot * Y_N2, rho_tot * Y_O2,    rho_tot * Y_NO,
                                     rho_tot * Y_N, rho_tot * Y_O,  rho_tot * Y_noplus};
  gas.SetTDStateRhosTTv(rhos_mix, 9500.0, 6200.0);
  const su2double P = gas.ComputePressure();
  const su2double a = gas.ComputeSoundSpeed();
  CHECK(gas.ComputeGamma() == Approx(a * a * rho_tot / P).epsilon(1e-12));
}

TEST_CASE("CSU2TCLib AIR-7 ComputeMixtureEnergies round-trips with ComputeTemperatures", "[CSU2TCLib][NEMO]") {
  auto config = MakeAir7Config();
  CSU2TCLib gas(config.get(), 2, false);

  const auto& M = gas.GetSpeciesMolarMass();
  const su2double T_ref = 9500.0;
  const su2double Tve_ref = 6200.0;
  const su2double rho_tot = 2.5e-3;
  const su2double Y_noplus = 0.05;
  const su2double Y_e = Y_noplus * (M[0] / M[6]);
  const su2double Y_N = 0.25, Y_O = 0.20, Y_NO = 0.05, Y_O2 = 0.01;
  const su2double Y_N2 = 1.0 - (Y_e + Y_O2 + Y_NO + Y_N + Y_O + Y_noplus);

  std::vector<su2double> rhos = {rho_tot * Y_e, rho_tot * Y_N2, rho_tot * Y_O2,    rho_tot * Y_NO,
                                 rho_tot * Y_N, rho_tot * Y_O,  rho_tot * Y_noplus};

  gas.SetTDStateRhosTTv(rhos, T_ref, Tve_ref);
  const auto energies = gas.ComputeMixtureEnergies();
  const su2double ke = 0.5 * rho_tot * (1800.0 * 1800.0 + 600.0 * 600.0);
  const su2double rhoE = rho_tot * energies[0] + ke;
  const su2double rhoEve = rho_tot * energies[1];

  const auto T_out = gas.ComputeTemperatures(rhos, rhoE, rhoEve, ke, 4000.0);
  CHECK(std::abs(T_out[0] - T_ref) < 1e-6);
  CHECK(std::abs(T_out[1] - Tve_ref) < 1e-6);

  // Verify electron enthalpy uses Tve (not T) and mixture enthalpy satisfies h = e + P / rho.
  const su2double Ru = 1000.0 * UNIVERSAL_GAS_CONSTANT;
  auto eves = gas.ComputeSpeciesEve(Tve_ref);
  const auto& hs = gas.ComputeSpeciesEnthalpy(T_ref, Tve_ref, eves.data());
  const su2double expected_h_el = Ru / M[0] * Tve_ref + eves[0];
  CHECK(hs[0] == Approx(expected_h_el).epsilon(1e-12));
  const su2double P = gas.ComputePressure();
  su2double h_mix = 0.0;
  for (unsigned short s = 0; s < 7; ++s) {
    h_mix += (rhos[s] / rho_tot) * hs[s];
  }
  CHECK(h_mix == Approx(energies[0] + P / rho_tot).epsilon(1e-12));
}

TEST_CASE("CSU2TCLib temperatures for a vib.-el. energy out of range", "[CSU2TCLib][NEMO]") {
  auto config = MakeNemoConfig("AIR-5", "0.77, 0.23, 0.0, 0.0, 0.0");
  CSU2TCLib gas(config.get(), 2, false);

  std::vector<su2double> rhos = {0.07, 0.02, 0.005, 0.003, 0.002};
  const su2double rho = 0.1, T = 4000.0, Tve = 2000.0;
  auto rhoEveAt = [&](su2double temperature) {
    gas.SetTDStateRhosTTv(rhos, T, temperature);
    return su2double(rho * gas.ComputeMixtureEnergies()[1]);
  };
  const su2double rhoEve_min = rhoEveAt(50.0), rhoEve_max = rhoEveAt(8.0E4), rhoEve = rhoEveAt(Tve);
  const su2double rhoE_noEve = rho * gas.ComputeMixtureEnergies()[0] - rhoEve;
  const su2double rhoEtr = gas.ComputerhoCvtr() * T;

  /*--- T0 is the temperature before the missing vib.-el. energy is taken from the TR energy. ---*/
  const struct {
    const char* name;
    su2double rhoEve, T0, T, Tve;
  } cases[] = {{"in range", rhoEve, T, T, Tve},
               {"a quarter of the TR energy is missing", rhoEve_min - 0.25 * rhoEtr, T, 0.75 * T, 50.0},
               {"more than the TR energy is missing", rhoEve_min - 1.25 * rhoEtr, T, 50.0, 50.0},
               {"84000 K before the correction", rhoEve_min - 20.0 * rhoEtr, 21.0 * T, T, 50.0},
               {"too large", 2.0 * rhoEve_max, T, T, 8.0E4}};

  for (const auto& test : cases) {
    CAPTURE(test.name);
    const su2double rhoE = rhoE_noEve + (test.T0 / T - 1.0) * rhoEtr + test.rhoEve;
    const auto T_out = gas.ComputeTemperatures(rhos, rhoE, test.rhoEve, 0.0, 1000.0);
    CHECK(SU2_TYPE::GetValue(T_out[0]) == Approx(SU2_TYPE::GetValue(test.T)));
    CHECK(SU2_TYPE::GetValue(T_out[1]) == Approx(SU2_TYPE::GetValue(test.Tve)));
  }
}

TEST_CASE("NEMO keeps a state with a small negative vib.-el. energy", "[CSU2TCLib][NEMO]") {
  auto config = MakeNemoConfig("AIR-5", "0.77, 0.23, 0.0, 0.0, 0.0");
  CSU2TCLib gas(config.get(), 2, false);

  const unsigned short nSpecies = 5, nDim = 2;
  const su2double mach[] = {8.0, 0.0}, massFrac[] = {0.77, 0.23, 0.0, 0.0, 0.0};
  CNEMOEulerVariable nodes(20.0, massFrac, mach, 150.0, 150.0, 1, nDim, nSpecies + nDim + 2, nSpecies + nDim + 8,
                           nSpecies + nDim + 8, config.get(), &gas);
  const unsigned short iE = nSpecies + nDim, iEve = iE + 1;
  const su2double rhoE = nodes.GetSolution(0, iE), rhoEve = nodes.GetSolution(0, iEve);

  REQUIRE_FALSE(nodes.SetPrimVar(0, &gas));
  const su2double rhoEtr = nodes.GetRhoCv_tr(0) * nodes.GetTemperature(0);

  nodes.SetSolution(0, iEve, -1e-4 * rhoEtr);
  CHECK_FALSE(nodes.SetPrimVar(0, &gas));
  CHECK(nodes.GetSolution(0, iEve) == -1e-4 * rhoEtr);
  CHECK(nodes.GetTemperature(0) == Approx(150.0));
  CHECK(nodes.GetTemperature_ve(0) == Approx(50.0));

  /*--- The total energy is not enough either: the old solution comes back. ---*/
  nodes.SetSolution(0, iE, rhoE - 2.0 * rhoEtr);
  nodes.SetSolution(0, iEve, -2.0 * rhoEtr);
  CHECK(nodes.SetPrimVar(0, &gas));
  CHECK(nodes.GetSolution(0, iE) == rhoE);
  CHECK(nodes.GetSolution(0, iEve) == rhoEve);

  /*--- More vib.-el. energy than at 80000 K, with the same TR energy: the old solution comes back too. ---*/
  std::vector<su2double> rhos(nSpecies);
  for (unsigned short i = 0; i < nSpecies; ++i) rhos[i] = nodes.GetSolution(0, i);
  gas.SetTDStateRhosTTv(rhos, 150.0, 8.0E4);
  const su2double excess = 2.0 * nodes.GetDensity(0) * gas.ComputeMixtureEnergies()[1];
  nodes.SetSolution(0, iE, rhoE + excess);
  nodes.SetSolution(0, iEve, rhoEve + excess);
  CHECK(nodes.SetPrimVar(0, &gas));
  CHECK(nodes.GetSolution(0, iE) == rhoE);
  CHECK(nodes.GetSolution(0, iEve) == rhoEve);
}

TEST_CASE("NEMO derivatives match finite differences with too little vib.-el. energy", "[CSU2TCLib][NEMO]") {
  const struct {
    const char* model;
    const char* composition;
    std::vector<su2double> massFrac;
  } gases[] = {
      {"AIR-5", "0.70, 0.15, 0.03, 0.02, 0.10", {0.70, 0.15, 0.03, 0.02, 0.10}},
      {"AIR-7", "1.0E-5, 0.70, 0.13999, 0.03, 0.02, 0.10, 0.01", {1.0E-5, 0.70, 0.13999, 0.03, 0.02, 0.10, 0.01}}};
  const su2double mach[] = {3.0, 1.0}, T = 2000.0;

  for (const auto& test : gases) {
    auto config = MakeNemoConfig(test.model, test.composition, "WILKE", "EULER_IMPLICIT");
    CSU2TCLib gas(config.get(), 2, false);
    const unsigned short nSpecies = test.massFrac.size(), nDim = 2, nVar = nSpecies + nDim + 2, iEve = nVar - 1;
    CNEMOEulerVariable nodes(1000.0, test.massFrac.data(), mach, T, 1500.0, 1, nDim, nVar, nVar + 6, nVar + 6,
                             config.get(), &gas);
    REQUIRE_FALSE(nodes.SetPrimVar(0, &gas));
    const su2double rho = nodes.GetDensity(0), a = nodes.GetSoundSpeed(0), rhoEtr = nodes.GetRhoCv_tr(0) * T;

    std::vector<su2double> U(nVar);
    for (unsigned short i = 0; i < nVar; ++i) U[i] = nodes.GetSolution(0, i);
    auto state = [&](unsigned short iVar, su2double step) {
      for (unsigned short i = 0; i < nVar; ++i) nodes.SetSolution(0, i, U[i] + (i == iVar ? step : 0.0));
      REQUIRE_FALSE(nodes.SetPrimVar(0, &gas));
      return std::vector<su2double>{nodes.GetTemperature(0), nodes.GetTemperature_ve(0), nodes.GetPressure(0)};
    };

    /*--- First a normal state, then less vib.-el. energy than at 50 K. ---*/
    for (const bool held : {false, true}) {
      if (held) {
        std::vector<su2double> rhos(U.begin(), U.begin() + nSpecies);
        gas.SetTDStateRhosTTv(rhos, T, 50.0);
        U[iEve] = rho * gas.ComputeMixtureEnergies()[1] - 0.05 * rhoEtr;
      }
      const auto ref = state(0, 0.0);
      CHECK((ref[1] == 50.0) == held);
      std::vector<su2double> jacobian[3];
      jacobian[0].assign(nodes.GetdTdU(0), nodes.GetdTdU(0) + nVar);
      jacobian[1].assign(nodes.GetdTvedU(0), nodes.GetdTvedU(0) + nVar);
      jacobian[2].assign(nodes.GetdPdU(0), nodes.GetdPdU(0) + nVar);

      for (unsigned short iVar = 0; iVar < nVar; ++iVar) {
        const su2double step = 1e-4 * (iVar < nSpecies ? U[iVar] : iVar < nSpecies + nDim ? rho * a : rhoEtr);
        const auto plus = state(iVar, step), minus = state(iVar, -step);
        for (int k = 0; k < 3; ++k) {
          CAPTURE(test.model, held, iVar, k);
          CHECK(jacobian[k][iVar] * step == Approx((plus[k] - minus[k]) / 2).epsilon(1e-5).margin(1e-10 * ref[k]));
        }
      }
    }
  }
}

TEST_CASE("CNEMOGas AIR-7 partial derivatives match finite differences and face-state calls", "[CSU2TCLib][NEMO]") {
  auto config = MakeAir7Config();
  CSU2TCLib gas(config.get(), 2, false);

  const unsigned short nSpecies = 7;
  const unsigned short nDim = 2;
  const unsigned short nVar = nSpecies + nDim + 2;
  const auto& M = gas.GetSpeciesMolarMass();

  const su2double T_a = 9500.0;
  const su2double Tve_a = 6200.0;
  const su2double rho_a = 2.5e-3;
  const su2double Y_noplus_a = 0.04;
  const su2double Y_e_a = Y_noplus_a * (M[0] / M[6]);
  const su2double Y_N_a = 0.25, Y_O_a = 0.20, Y_NO_a = 0.05, Y_O2_a = 0.01;
  const su2double Y_N2_a = 1.0 - (Y_e_a + Y_O2_a + Y_NO_a + Y_N_a + Y_O_a + Y_noplus_a);
  const std::vector<su2double> rhos_a = {rho_a * Y_e_a, rho_a * Y_N2_a, rho_a * Y_O2_a,    rho_a * Y_NO_a,
                                         rho_a * Y_N_a, rho_a * Y_O_a,  rho_a * Y_noplus_a};

  const State2D st_a = BuildState2D(gas, rhos_a, T_a, Tve_a, 1800.0, 600.0);

  const su2double nan_val = std::numeric_limits<su2double>::quiet_NaN();
  std::vector<su2double> dPdU, dTdU, dTvedU;
  CheckDerivativesFD(gas, st_a, Tve_a, dPdU, dTdU, dTvedU);

  // Face-state calling pattern (Roe, Lax, MSW): fresh fluid object without SetTDStateRhosTTv,
  // followed by sequential A -> B -> A state switches with sharply different rho_el and Tve.
  const su2double rho_b = 8.0e-4;
  const su2double Y_noplus_b = 0.002;
  const su2double Y_e_b = Y_noplus_b * (M[0] / M[6]);
  const su2double Y_N_b = 0.05, Y_O_b = 0.15, Y_NO_b = 0.03, Y_O2_b = 0.08;
  const su2double Y_N2_b = 1.0 - (Y_e_b + Y_O2_b + Y_NO_b + Y_N_b + Y_O_b + Y_noplus_b);
  const std::vector<su2double> rhos_b = {rho_b * Y_e_b, rho_b * Y_N2_b, rho_b * Y_O2_b,    rho_b * Y_NO_b,
                                         rho_b * Y_N_b, rho_b * Y_O_b,  rho_b * Y_noplus_b};
  const State2D st_b = BuildState2D(gas, rhos_b, 4200.0, 2800.0, 900.0, -300.0);

  CSU2TCLib face(config.get(), 2, false);
  std::vector<su2double> dPdU_fresh(nVar, nan_val), dPdU_b(nVar, nan_val), dPdU_return(nVar, nan_val);

  const auto& eve_a1 = face.ComputeSpeciesEve(Tve_a);
  face.ComputedPdU(st_a.V.data(), eve_a1, dPdU_fresh.data());

  const auto& eve_b = face.ComputeSpeciesEve(2800.0);
  face.ComputedPdU(st_b.V.data(), eve_b, dPdU_b.data());

  const auto& eve_a2 = face.ComputeSpeciesEve(Tve_a);
  face.ComputedPdU(st_a.V.data(), eve_a2, dPdU_return.data());

  for (unsigned short k = 0; k < nVar; ++k) {
    CAPTURE(k);
    CHECK(dPdU_fresh[k] == Approx(dPdU[k]).epsilon(1e-12).margin(1e-12));
    CHECK(dPdU_return[k] == Approx(dPdU[k]).epsilon(1e-12).margin(1e-12));
    CHECK(std::isfinite(dPdU_b[k]));
  }
}

TEST_CASE("CNEMOGas non-ionized models preserve derivatives and avoid low-T 0/0 NaN", "[CSU2TCLib][NEMO]") {
  // AIR-5 finite-difference check (nEl == 0).
  auto cfg_air5 = MakeNemoConfig("AIR-5", "0.767, 0.233, 0.0, 0.0, 0.0");
  CSU2TCLib air5(cfg_air5.get(), 2, false);
  const std::vector<su2double> rhos_air5 = {0.50e-3, 0.05e-3, 0.05e-3, 0.20e-3, 0.20e-3};
  const State2D st_air5 = BuildState2D(air5, rhos_air5, 6500.0, 4200.0, 1200.0, 400.0);
  const unsigned short P_IDX = 5 + 2 + 2;
  const unsigned short RHO_IDX = 5 + 2 + 3;
  const unsigned short A_IDX = 5 + 2 + 5;
  CHECK(air5.ComputeGamma() ==
        Approx(st_air5.V[A_IDX] * st_air5.V[A_IDX] * st_air5.V[RHO_IDX] / st_air5.V[P_IDX]).epsilon(1e-12));
  std::vector<su2double> dPdU5, dTdU5, dTvedU5;
  CheckDerivativesFD(air5, st_air5, 4200.0, dPdU5, dTdU5, dTvedU5);

  // ARGON at T = Tve = 120 K has rhoCvve == 0 in double precision; dPdU and dTvedU must not divide 0/0.
  auto cfg_ar = MakeNemoConfig("ARGON", "1.0");
  CSU2TCLib argon(cfg_ar.get(), 2, false);
  std::vector<su2double> rhos_ar = {1.0e-3};
  const State2D st_ar = BuildState2D(argon, rhos_ar, 120.0, 120.0, 100.0, 0.0);
  REQUIRE(st_ar.V[1 + 2 + 7] == 0.0);
  const su2double nan_val = std::numeric_limits<su2double>::quiet_NaN();
  std::vector<su2double> dPdU_ar(st_ar.U.size(), nan_val), dTvedU_ar(st_ar.U.size(), nan_val);
  argon.ComputedPdU(st_ar.V.data(), st_ar.eves, dPdU_ar.data());
  argon.ComputedTvedU(st_ar.V.data(), st_ar.eves, dTvedU_ar.data());
  for (size_t k = 0; k < dPdU_ar.size(); ++k) {
    CAPTURE(k);
    CHECK(std::isfinite(dPdU_ar[k]));
    CHECK(dTvedU_ar[k] == 0.0);
  }
  CHECK(dPdU_ar[4] == Approx(-dPdU_ar[3]).epsilon(1e-14).margin(1e-15));
}

TEST_CASE("CUpwMSW_NEMO AIR-7 flux preserves antisymmetry across distinct Tve states", "[CSU2TCLib][NEMO]") {
  auto config = MakeAir7Config();
  CSU2TCLib gas(config.get(), 2, false);

  const unsigned short nSpecies = 7;
  const unsigned short nDim = 2;
  const unsigned short nVar = nSpecies + nDim + 2;
  const unsigned short nPrimVar = nSpecies + nDim + 10;
  const unsigned short nPrimVarGrad = nSpecies + nDim + 4;
  const auto& M = gas.GetSpeciesMolarMass();

  const su2double rho_i = 2.5e-3, Y_noplus_i = 0.04;
  const su2double Y_e_i = Y_noplus_i * (M[0] / M[6]);
  const std::vector<su2double> rhos_i = {rho_i * Y_e_i, rho_i * (0.49 - Y_e_i), rho_i * 0.01,      rho_i * 0.05,
                                         rho_i * 0.25,  rho_i * 0.16,           rho_i * Y_noplus_i};
  const State2D st_i = BuildState2D(gas, rhos_i, 9500.0, 6200.0, 1500.0, 350.0);

  const su2double rho_j = 1.4e-3, Y_noplus_j = 0.01;
  const su2double Y_e_j = Y_noplus_j * (M[0] / M[6]);
  const std::vector<su2double> rhos_j = {rho_j * Y_e_j, rho_j * (0.64 - Y_e_j), rho_j * 0.06,      rho_j * 0.04,
                                         rho_j * 0.15,  rho_j * 0.10,           rho_j * Y_noplus_j};
  const State2D st_j = BuildState2D(gas, rhos_j, 5800.0, 3200.0, 1100.0, -200.0);

  CUpwMSW_NEMO msw(nDim, nVar, nPrimVar, nPrimVarGrad, config.get());

  su2double normal_pos[2] = {0.6, 0.8};
  su2double normal_neg[2] = {-0.6, -0.8};

  msw.SetConservative(st_i.U.data(), st_j.U.data());
  msw.SetPrimitive(st_i.V.data(), st_j.V.data());
  msw.SetNormal(normal_pos);
  const auto res_ij = msw.ComputeResidual(config.get());
  std::vector<su2double> flux_ij(res_ij.residual, res_ij.residual + nVar);

  msw.SetConservative(st_j.U.data(), st_i.U.data());
  msw.SetPrimitive(st_j.V.data(), st_i.V.data());
  msw.SetNormal(normal_neg);
  const auto res_ji = msw.ComputeResidual(config.get());
  std::vector<su2double> flux_ji(res_ji.residual, res_ji.residual + nVar);

  for (unsigned short k = 0; k < nVar; ++k) {
    CAPTURE(k);
    REQUIRE(std::isfinite(flux_ij[k]));
    REQUIRE(std::isfinite(flux_ji[k]));
    const su2double scale = std::max(std::abs(flux_ij[k]), su2double(1.0));
    CHECK(std::abs(flux_ij[k] + flux_ji[k]) <= 1e-11 * scale);
  }
}

TEST_CASE("CSU2TCLib relaxation matrix matches the vibrational relaxation source term", "[CSU2TCLib][NEMO]") {
  auto config = MakeNemoConfig("AIR-5", "0.767, 0.233, 0.0, 0.0, 0.0");
  CSU2TCLib gas(config.get(), 2, false);
  const unsigned short nSpecies = 5, nVar = 9, iRhoE = 7, iRhoEve = 8;

  struct Case {
    std::vector<su2double> rhos;
    su2double T, Tve;
  };
  /*--- Hot mixture with many atoms, and cold gas with a trace of atomic oxygen: its electronic heat capacity is
   much larger than the vibrational one of the molecules. ---*/
  const std::vector<Case> cases = {{{0.50e-3, 0.05e-3, 0.05e-3, 0.20e-3, 0.20e-3}, 6500.0, 4200.0},
                                   {{0.767e-3, 0.233e-3, 1e-12, 1e-12, 1e-9}, 400.0, 150.0}};

  for (const auto& c : cases) {
    CAPTURE(c.Tve);
    const auto state = BuildState2D(gas, c.rhos, c.T, c.Tve, 100.0, 50.0);
    std::vector<su2double> dTdU(nVar), dTvedU(nVar), cvve(nSpecies), jacobianData(nVar * nVar, 0.0);
    std::vector<su2double*> jacobian(nVar);
    for (unsigned short i = 0; i < nVar; ++i) jacobian[i] = &jacobianData[i * nVar];
    gas.ComputedTdU(state.V.data(), dTdU.data());
    gas.ComputedTvedU(state.V.data(), state.eves, dTvedU.data());
    cvve = gas.ComputeSpeciesCvVibEle(c.Tve);

    auto source = [&](const std::vector<su2double>& rhos, su2double Tve) {
      auto r = rhos;
      gas.SetTDStateRhosTTv(r, c.T, Tve);
      return gas.ComputeEveSourceTerm();
    };

    /*--- The same change of rhoE and rhoEve keeps T, and with it the relaxation times. ---*/
    const su2double dTve = 1e-3 * c.Tve;
    const su2double dSource = (source(c.rhos, c.Tve + dTve) - source(c.rhos, c.Tve - dTve)) / (2 * dTve);
    source(c.rhos, c.Tve);
    gas.GetEveSourceTermJacobian(state.V.data(), state.eves.data(), cvve.data(), dTdU.data(), dTvedU.data(),
                                 jacobian.data());
    CHECK(jacobian[iRhoEve][iRhoE] + jacobian[iRhoEve][iRhoEve] == Approx(dSource * dTvedU[iRhoEve]).epsilon(1e-4));

    /*--- Species column at constant T and Tve: energy difference over relaxation time, zero for the atoms. It gives the
     relaxation times for the check of the heat capacity at T. ---*/
    const auto eves_eq = gas.ComputeSpeciesEve(c.T, true), eves = gas.ComputeSpeciesEve(c.Tve, true);
    const auto eves_plus = gas.ComputeSpeciesEve(1.001 * c.T, true);
    const auto eves_minus = gas.ComputeSpeciesEve(0.999 * c.T, true);
    su2double dSourcedT = 0.0;
    for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      CAPTURE(iSpecies);
      const auto& J = jacobian[iRhoEve];
      const su2double atConstantT = J[iSpecies] - J[iRhoE] / dTdU[iRhoE] * dTdU[iSpecies] -
                                    (J[iRhoE] + J[iRhoEve]) / dTvedU[iRhoEve] * dTvedU[iSpecies];
      if (iSpecies > 2) {
        CHECK(atConstantT == Approx(0.0).margin(1e-6 * std::abs(J[0])));
      } else {
        CHECK(atConstantT > 0.0);
        dSourcedT += c.rhos[iSpecies] * atConstantT / (eves_eq[iSpecies] - eves[iSpecies]) *
                     (eves_plus[iSpecies] - eves_minus[iSpecies]) / (2e-3 * c.T);
      }
    }
    CHECK(jacobian[iRhoEve][iRhoE] == Approx(dSourcedT * dTdU[iRhoE]).epsilon(1e-4));
  }
}

TEST_CASE("CSU2TCLib GUPTA-YOS thermal conductivity does not change with a trace species", "[CSU2TCLib][NEMO]") {
  auto config = MakeNemoConfig("AIR-5", "0.77, 0.23, 0.0, 0.0, 0.0", "GUPTA-YOS");
  CSU2TCLib gas(config.get(), 2, true);

  const su2double rho = 0.1, trace = 1e-10;
  const std::vector<std::vector<su2double>> mass_fractions = {{0.77, 0.23, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0, 0.0}};

  for (const auto& Y : mass_fractions) {
    for (const su2double T : {300.0, 5000.0}) {
      std::vector<su2double> rhos(5), rhos_trace(5);
      for (size_t s = 0; s < 5; ++s) {
        rhos[s] = rho * Y[s];
        rhos_trace[s] = rho * (Y[s] > 0.0 ? Y[s] : trace);
      }
      gas.SetTDStateRhosTTv(rhos, T, T);
      const std::vector<su2double> without = gas.GetThermalConductivities();
      gas.SetTDStateRhosTTv(rhos_trace, T, T);
      const std::vector<su2double> with = gas.GetThermalConductivities();

      INFO("Y_N2 = " << Y[0] << ", T = " << T);
      CHECK(with[0] == Approx(without[0]).epsilon(1e-6));
      CHECK(with[1] == Approx(without[1]).epsilon(1e-6));
    }
  }
}

TEST_CASE("CSU2TCLib GUPTA-YOS thermal conductivity without electrons of AIR-7 is that of AIR-5", "[CSU2TCLib][NEMO]") {
  auto cfg_air5 = MakeNemoConfig("AIR-5", "0.77, 0.23, 0.0, 0.0, 0.0", "GUPTA-YOS");
  auto cfg_air7 = MakeNemoConfig("AIR-7", "0.0, 0.77, 0.23, 0.0, 0.0, 0.0, 0.0", "GUPTA-YOS");
  CSU2TCLib air5(cfg_air5.get(), 2, true), air7(cfg_air7.get(), 2, true);

  /*--- The same neutral mixture, in AIR-7 the electrons are first and NO+ is last. They are not exactly zero
   * because the Debye length is divided by the electron density. ---*/
  std::vector<su2double> rhos_air5 = {0.07, 0.014, 0.005, 0.005, 0.006};
  std::vector<su2double> rhos_air7 = {1e-20, 0.07, 0.014, 0.005, 0.005, 0.006, 1e-20};

  for (const su2double T : {300.0, 5000.0}) {
    air5.SetTDStateRhosTTv(rhos_air5, T, T);
    const std::vector<su2double> k_air5 = air5.GetThermalConductivities();
    air7.SetTDStateRhosTTv(rhos_air7, T, T);
    const std::vector<su2double> k_air7 = air7.GetThermalConductivities();

    INFO("T = " << T);
    CHECK(k_air7[0] == Approx(k_air5[0]).epsilon(1e-6));
    CHECK(k_air7[1] == Approx(k_air5[1]).epsilon(1e-6));
  }
}
