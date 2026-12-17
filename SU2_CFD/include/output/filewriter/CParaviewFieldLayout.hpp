/*!
 * \file CParaviewFieldLayout.hpp
 * \brief Scalar, vector and tensor fields written by the Paraview file writers.
 * \author A. Rausa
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

#include <string>
#include <vector>

#include "CFileWriter.hpp"

/*!
 * \struct CParaviewField
 * \brief A field as written by the Paraview writers: a scalar, a vector or a symmetric tensor.
 */
struct CParaviewField {
  using FieldKind = CFileWriter::FieldKind;

  std::size_t first; /*!< \brief Index of the first output field of this field (the _x or _xx component). */
  FieldKind kind;    /*!< \brief SCALAR, VECTOR or TENSOR (see CFileWriter::ClassifyFields). */
  std::string name;  /*!< \brief Name without quotes, and without "_x" for a vector or "_xx" for a tensor. */

  /*!
   * \brief Number of components in the VTK XML formats (.vtu, .pvtu): 1 for a scalar, 3 for a vector (z is 0 in 2D),
   *        6 for a symmetric tensor in the VTK order xx, yy, zz, xy, yz, xz.
   */
  unsigned short XMLComponents() const {
    return kind == FieldKind::TENSOR ? 6 : (kind == FieldKind::VECTOR ? 3 : 1);
  }

  /*!
   * \brief Output field written as a component of this field in the VTK XML formats.
   * \param[in] iComp - Component, smaller than XMLComponents().
   * \param[in] nDim - Number of dimensions.
   * \returns Offset of the output field from first, or -1 if the component is 0 (z components in 2D).
   * \note SU2 stores the tensor components as xx, xy, yy[, xz, yz, zz].
   */
  int XMLComponentField(unsigned short iComp, unsigned short nDim) const {
    static constexpr int tensor3D[] = {0, 2, 5, 1, 4, 3};
    static constexpr int tensor2D[] = {0, 2, -1, 1, -1, -1};
    switch (kind) {
      case FieldKind::VECTOR:
        return iComp < nDim ? iComp : -1;
      case FieldKind::TENSOR:
        return nDim == 3 ? tensor3D[iComp] : tensor2D[iComp];
      default:
        return 0;
    }
  }
};

/*!
 * \brief Group the output fields into the scalars, vectors and symmetric tensors written by the Paraview writers.
 * \note The coordinates (the first nDim fields) are skipped. The grouping is that of CFileWriter::ClassifyFields.
 * \param[in] fieldNames - Names of the output fields.
 * \param[in] nDim - Number of dimensions.
 * \returns The fields to write, in the order of the output fields.
 */
inline std::vector<CParaviewField> GetParaviewFields(const std::vector<std::string>& fieldNames,
                                                     unsigned short nDim) {
  using FieldKind = CFileWriter::FieldKind;
  const auto kinds = CFileWriter::ClassifyFields(fieldNames, nDim, nDim);

  std::vector<CParaviewField> fields;
  for (std::size_t i = nDim; i < fieldNames.size(); i++) {
    if (kinds[i] == FieldKind::SKIP) continue;
    auto name = CFileWriter::UnquotedFieldName(fieldNames[i]);
    if (kinds[i] == FieldKind::VECTOR) name.erase(name.size() - 2);
    if (kinds[i] == FieldKind::TENSOR) name.erase(name.size() - 3);
    fields.push_back({i, kinds[i], name});
  }
  return fields;
}
