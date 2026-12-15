/*!
 * \file CFluidCantera_tests_AD.cpp
 * \brief Gradient validation of the Cantera fluid model in the discrete adjoint build: the derivatives recorded
 *        on SU2's tape through the AD build of Cantera are compared with central finite differences.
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

#ifdef HAVE_CANTERA
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "../../../SU2_CFD/include/fluid/CFluidCantera.hpp"

namespace {

/*--- multicomponent_cantera.cfg transports H2 and O2, N2 is the remainder: the inputs are a temperature or an
 *    enthalpy, and the two transported mass fractions. ---*/
constexpr int nInputs = 3;
using Inputs = std::array<passivedouble, nInputs>;

/*--- Everything SU2 takes from CFluidCantera at a given temperature and composition. ---*/
std::vector<su2double> OutputsFromTemperature(CFluidCantera& fluid, const su2double* x) {
  fluid.SetTDState_T(x[0], x + 1);
  fluid.ComputeChemicalSourceTerm();
  su2double enthalpyDiffusion[nInputs - 1];
  fluid.GetEnthalpyDiffusivity(enthalpyDiffusion);
  return {fluid.GetDensity(),
          fluid.GetEnthalpy(),
          fluid.GetCp(),
          fluid.GetLaminarViscosity(),
          fluid.GetThermalConductivity(),
          fluid.GetMassDiffusivity(0),
          fluid.GetMassDiffusivity(1),
          fluid.GetMassDiffusivity(2),
          enthalpyDiffusion[0],
          enthalpyDiffusion[1],
          fluid.GetChemicalSourceTerm(0),
          fluid.GetChemicalSourceTerm(1),
          fluid.GetChemicalSourceTerm(2),
          fluid.GetHeatRelease()};
}

/*--- The state SU2 computes from the transported enthalpy, through the Newton iteration on temperature. ---*/
std::vector<su2double> OutputsFromEnthalpy(CFluidCantera& fluid, const su2double* x) {
  /*--- Start away from the solution, so that the iteration takes several steps. ---*/
  const bool converged = fluid.SolveTDState_h(x[0], 1000.0, x + 1);
  CHECK(converged);
  return {fluid.GetTemperature(), fluid.GetDensity(), fluid.GetCp(), fluid.GetLaminarViscosity()};
}

/*!
 * \brief Compare the reverse mode derivatives of outputs(x) with central finite differences at x0.
 * \note The fluid model is evaluated at two points with the same values, as for two cells in the same state, and
 *       only the outputs of the second are differentiated. Their derivatives must be with respect to the inputs of
 *       the second point only, which fails if Cantera reused property values cached for the first point.
 *       Before the recording the model is also evaluated at x0 without the tape, as in SU2, where the recording
 *       starts from the converged primal state.
 */
template <class Outputs>
void CheckGradients(CFluidCantera& fluid, Outputs&& outputs, const Inputs& x0, const Inputs& steps) {
  /*--- Finite differences, without recording. ---*/
  auto evaluate = [&](const Inputs& x) {
    su2double xs[nInputs];
    for (int i = 0; i < nInputs; i++) xs[i] = x[i];
    std::vector<passivedouble> y;
    for (const auto& value : outputs(fluid, xs)) y.push_back(SU2_TYPE::GetValue(value));
    return y;
  };
  const size_t nOutputs = evaluate(x0).size();
  std::vector<Inputs> finiteDifference(nOutputs);
  for (int i = 0; i < nInputs; i++) {
    Inputs xPlus = x0, xMinus = x0;
    xPlus[i] += steps[i];
    xMinus[i] -= steps[i];
    const auto yPlus = evaluate(xPlus);
    const auto yMinus = evaluate(xMinus);
    for (size_t o = 0; o < nOutputs; o++) finiteDifference[o][i] = (yPlus[o] - yMinus[o]) / (2 * steps[i]);
  }
  evaluate(x0);

  /*--- Record both points. ---*/
  AD::Reset();
  AD::StartRecording();
  std::array<su2double, nInputs> xFirst, xSecond;
  for (int i = 0; i < nInputs; i++) {
    xFirst[i] = x0[i];
    xSecond[i] = x0[i];
    AD::RegisterInput(xFirst[i]);
    AD::RegisterInput(xSecond[i]);
  }
  auto yFirst = outputs(fluid, xFirst.data());
  auto ySecond = outputs(fluid, xSecond.data());
  for (auto& y : yFirst) AD::RegisterOutput(y);
  for (auto& y : ySecond) AD::RegisterOutput(y);
  AD::StopRecording();

  for (size_t o = 0; o < nOutputs; o++) {
    /*--- Scale of the derivatives of this output, for the absolute tolerance of derivatives that vanish. ---*/
    passivedouble scale = 0.0;
    for (int i = 0; i < nInputs; i++) scale = std::max(scale, std::abs(finiteDifference[o][i] * steps[i]));

    AD::ClearAdjoints();
    SU2_TYPE::SetDerivative(ySecond[o], 1.0);
    AD::ComputeAdjoint();

    for (int i = 0; i < nInputs; i++) {
      INFO("output " << o << ", input " << i);
      const passivedouble derivative = SU2_TYPE::GetDerivative(xSecond[i]);
      CHECK(derivative == Approx(finiteDifference[o][i]).epsilon(1e-5).margin(1e-6 * scale / steps[i]));
      CHECK(SU2_TYPE::GetDerivative(xFirst[i]) == 0.0);
    }
  }
  AD::Reset();
}

}  // namespace

TEST_CASE("Gradient validation of the Cantera fluid model", "[AD tests][Reacting_flow]") {
  SU2_COMPONENT val_software = SU2_COMPONENT::SU2_CFD;
  char cfg_filename[] = "src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera.cfg";
  CConfig config(cfg_filename, val_software, true);
  CFluidCantera fluid(config.GetPressure_Thermodynamic(), &config);

  const su2double* scalar = config.GetSpecies_Init();
  const passivedouble Y_H2 = SU2_TYPE::GetValue(scalar[0]);
  const passivedouble Y_O2 = SU2_TYPE::GetValue(scalar[1]);

  SECTION("Properties and chemical source terms from temperature (SetTDState_T)") {
    /*--- 1500 K is hot enough for the chemistry and for every rate to depend on temperature. ---*/
    CheckGradients(fluid, OutputsFromTemperature, {1500.0, Y_H2, Y_O2}, {1e-2, 1e-6, 1e-6});
  }

  SECTION("Temperature and properties from enthalpy (SolveTDState_h)") {
    su2double state[nInputs - 1] = {Y_H2, Y_O2};
    fluid.SetTDState_T(1500.0, state);
    const passivedouble enthalpy = SU2_TYPE::GetValue(fluid.GetEnthalpy());
    CheckGradients(fluid, OutputsFromEnthalpy, {enthalpy, Y_H2, Y_O2}, {10.0, 1e-6, 1e-6});
  }
}
#endif
