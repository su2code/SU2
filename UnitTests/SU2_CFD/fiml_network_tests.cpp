/*!
 * \file fiml_network_tests.cpp
 * \brief Unit tests of the reverse pass of the FIML network.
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

#include <random>
#include <vector>

#include "../../Common/include/basic_types/datatype_structure.hpp"
#include "../../SU2_CFD/include/fiml/FIMLNetwork.hpp"

namespace {

/*--- Three inputs, hidden layers of 5 and 4 neurons, one output. ---*/
FIML::NetworkLayout TestLayout() {
  FIML::NetworkLayout layout;
  layout.n_in = {3, 5, 4};
  layout.n_out = {5, 4, 1};
  return layout;
}

std::vector<passivedouble> RandomValues(unsigned long n, unsigned seed) {
  std::mt19937 gen(seed);
  std::uniform_real_distribution<passivedouble> dist(-0.8, 0.8);
  std::vector<passivedouble> v(n);
  for (auto& x : v) x = dist(gen);
  return v;
}

}  // namespace

TEST_CASE("FIML network reverse pass matches central differences", "[FIML]") {
  const auto layout = TestLayout();
  const auto w = RandomValues(layout.NumWeights(), 1);
  const auto inputs = RandomValues(layout.n_in[0], 2);
  const passivedouble output_b = 0.7;

  FIML::Network<passivedouble> network(layout);
  std::vector<passivedouble> inputs_b(inputs.size(), 0.0), w_b(w.size(), 0.0);
  network.Forward(inputs.data(), w.data());
  network.Reverse(output_b, w.data(), inputs_b.data(), w_b.data());

  const passivedouble h = 1e-6;
  auto w_p = w, inputs_p = inputs;
  const auto difference = [&](passivedouble& p) {
    const auto base = p;
    p = base + h;
    const auto plus = network.Forward(inputs_p.data(), w_p.data());
    p = base - h;
    const auto minus = network.Forward(inputs_p.data(), w_p.data());
    p = base;
    return output_b * (plus - minus) / (2 * h);
  };

  for (unsigned long k = 0; k < w.size(); k++) CHECK(w_b[k] == Approx(difference(w_p[k])).margin(1e-9));
  for (unsigned long k = 0; k < inputs.size(); k++) CHECK(inputs_b[k] == Approx(difference(inputs_p[k])).margin(1e-9));
}

#ifdef CODI_REVERSE_TYPE
TEST_CASE("FIML network reverse pass matches the AD tape", "[AD tests]") {
  const auto layout = TestLayout();
  const auto w_value = RandomValues(layout.NumWeights(), 3);
  const auto inputs_value = RandomValues(layout.n_in[0], 4);
  const passivedouble output_b = -1.3;

  std::vector<su2double> w(w_value.begin(), w_value.end()), inputs(inputs_value.begin(), inputs_value.end());
  AD::StartRecording();
  for (auto& x : w) AD::RegisterInput(x);
  for (auto& x : inputs) AD::RegisterInput(x);
  FIML::Network<su2double> taped(layout);
  su2double output = taped.Forward(inputs.data(), w.data());
  AD::RegisterOutput(output);
  AD::StopRecording();
  SU2_TYPE::SetDerivative(output, output_b);
  AD::ComputeAdjoint();

  FIML::Network<passivedouble> network(layout);
  std::vector<passivedouble> inputs_b(inputs.size(), 0.0), w_b(w.size(), 0.0);
  CHECK(network.Forward(inputs_value.data(), w_value.data()) == Approx(SU2_TYPE::GetValue(output)));
  network.Reverse(output_b, w_value.data(), inputs_b.data(), w_b.data());

  for (unsigned long k = 0; k < w.size(); k++)
    CHECK(w_b[k] == Approx(SU2_TYPE::GetDerivative(w[k])).epsilon(1e-12).margin(1e-14));
  for (unsigned long k = 0; k < inputs.size(); k++)
    CHECK(inputs_b[k] == Approx(SU2_TYPE::GetDerivative(inputs[k])).epsilon(1e-12).margin(1e-14));

  AD::ClearAdjoints();
  AD::Reset();
}
#endif
