/*!
 * \file FIMLNetwork.hpp
 * \brief Fully connected tanh network of FIML and its reverse pass.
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

#pragma once

#include <cmath>
#include <vector>

namespace FIML {

/*!
 * \brief Sizes of the layers. Layer l has n_in[l] inputs plus a bias and n_out[l] outputs; the last has one output.
 */
struct NetworkLayout {
  std::vector<unsigned long> n_in, n_out;

  /*! \brief Number of weights, the length of nn_weights.dat after its header. */
  unsigned long NumWeights() const {
    unsigned long n = 0;
    for (unsigned long l = 0; l < n_in.size(); l++) n += (n_in[l] + 1) * n_out[l];
    return n;
  }
};

/*!
 * \brief Evaluates the network on weights in file order: per layer the rows (inputs, then bias) times n_out.
 * \tparam Scalar - Type of the inputs, the weights and the activations.
 */
template <class Scalar>
class Network {
 public:
  explicit Network(const NetworkLayout& layout)
      : layout_(layout), act_(layout.n_in.size() + 1), delta_(layout.n_in.size()) {
    for (unsigned long l = 0; l < layout.n_in.size(); l++) {
      act_[l].resize(layout.n_in[l]);
      delta_[l].resize(layout.n_out[l]);
    }
    act_.back().resize(layout.n_out.back());
  }

  /*!
   * \brief Output of the last layer, tanh of its weighted sum; keeps the activations for Reverse.
   */
  Scalar Forward(const Scalar* inputs, const Scalar* w) {
    using std::tanh;
    for (unsigned long i = 0; i < layout_.n_in[0]; i++) act_[0][i] = inputs[i];

    for (unsigned long l = 0; l < layout_.n_in.size(); l++) {
      const auto n_in = layout_.n_in[l], n_out = layout_.n_out[l];
      for (unsigned long j = 0; j < n_out; j++) {
        Scalar sum = 0.0;
        for (unsigned long i = 0; i < n_in; i++) sum += w[i * n_out + j] * act_[l][i];
        sum += w[n_in * n_out + j];
        act_[l + 1][j] = tanh(sum);
      }
      w += (n_in + 1) * n_out;
    }
    return act_.back()[0];
  }

  /*!
   * \brief Add the derivatives times output_b to inputs_b (unless null) and w_b, at the point of the last Forward.
   */
  void Reverse(const Scalar& output_b, const Scalar* w, Scalar* inputs_b, Scalar* w_b) {
    const auto n_layers = layout_.n_in.size();
    unsigned long offset = layout_.NumWeights();

    const Scalar& output = act_.back()[0];
    delta_.back()[0] = output_b * (1.0 - output * output);

    for (unsigned long l = n_layers; l-- > 0;) {
      const auto n_in = layout_.n_in[l], n_out = layout_.n_out[l];
      offset -= (n_in + 1) * n_out;
      const Scalar* W = w + offset;
      Scalar* W_b = w_b + offset;

      for (unsigned long i = 0; i < n_in; i++) {
        Scalar sum = 0.0;
        for (unsigned long j = 0; j < n_out; j++) {
          W_b[i * n_out + j] += delta_[l][j] * act_[l][i];
          sum += delta_[l][j] * W[i * n_out + j];
        }
        if (l > 0) {
          delta_[l - 1][i] = sum * (1.0 - act_[l][i] * act_[l][i]);
        } else if (inputs_b != nullptr) {
          inputs_b[i] += sum;
        }
      }
      for (unsigned long j = 0; j < n_out; j++) W_b[n_in * n_out + j] += delta_[l][j];
    }
  }

 private:
  const NetworkLayout& layout_;
  std::vector<std::vector<Scalar>> act_;   /*!< \brief Inputs of each layer, then the network output. */
  std::vector<std::vector<Scalar>> delta_; /*!< \brief Adjoints of the weighted sums of each layer. */
};

}  // namespace FIML
