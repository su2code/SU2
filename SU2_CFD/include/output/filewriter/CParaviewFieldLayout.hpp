/*!
 * \file CParaviewFieldLayout.hpp
 * \brief Fields and data arrays shared by the Paraview file writers.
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

#include <array>
#include <cstdint>
#include <cstring>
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
  unsigned short XMLComponents() const { return kind == FieldKind::TENSOR ? 6 : (kind == FieldKind::VECTOR ? 3 : 1); }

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

  /*!
   * \brief Fill the components of this field in the VTK XML formats, point after point.
   * \param[in] nDim - Number of dimensions.
   * \param[in] nPoints - Number of points.
   * \param[in] value - Function such that value(iField, iPoint) is output field iField at point iPoint.
   * \param[out] buffer - XMLComponents() values per point.
   */
  template <class GetValue, class T>
  void PackXMLComponents(unsigned short nDim, unsigned long nPoints, const GetValue& value, T* buffer) const {
    const auto nComp = XMLComponents();
    std::array<int, 6> offsets{};
    for (unsigned short iComp = 0; iComp < nComp; iComp++) offsets[iComp] = XMLComponentField(iComp, nDim);

    for (unsigned long iPoint = 0; iPoint < nPoints; iPoint++) {
      for (unsigned short iComp = 0; iComp < nComp; iComp++) {
        buffer[iPoint * nComp + iComp] = offsets[iComp] < 0 ? T(0) : T(value(first + offsets[iComp], iPoint));
      }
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
inline std::vector<CParaviewField> GetParaviewFields(const std::vector<std::string>& fieldNames, unsigned short nDim) {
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

/*!
 * \brief Data arrays of the VTK XML formats (.vtu, .pvtu) written with the "appended" encoding.
 */
namespace ParaviewXML {

/*!
 * \brief Types of the data arrays.
 */
enum class DataType { FLOAT32, FLOAT64, INT32, INT64, UINT8 };

/*!
 * \brief Name of a data type in the VTK XML formats.
 */
inline const char* TypeName(DataType type) {
  static constexpr const char* names[] = {"Float32", "Float64", "Int32", "Int64", "UInt8"};
  return names[static_cast<int>(type)];
}

/*!
 * \brief Size in bytes of a data type.
 */
inline std::size_t TypeSize(DataType type) {
  static constexpr std::size_t sizes[] = {sizeof(float), sizeof(double), sizeof(int32_t), sizeof(int64_t),
                                          sizeof(uint8_t)};
  return sizes[static_cast<int>(type)];
}

/*!
 * \brief Byte order of this machine, in which the binary data is written.
 */
inline const char* ByteOrder() {
  const uint32_t one = 1;
  char firstByte;
  std::memcpy(&firstByte, &one, 1);
  return firstByte == 0 ? "BigEndian" : "LittleEndian";
}

/*!
 * \brief First line of a .vtu file whose data arrays are preceded by their size as UInt64.
 */
inline std::string UnstructuredGridHeader() {
  return std::string("<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"") + ByteOrder() +
         "\" header_type=\"UInt64\">\n";
}

/*!
 * \brief Declaration of a data array in the header of a .vtu file.
 * \param[in] type - Type of the values.
 * \param[in] name - Name of the array.
 * \param[in] nComponents - Number of components per point or cell.
 * \param[in] offset - Position of the array in the appended data, in bytes from the first byte after the "_".
 */
inline std::string DataArrayTag(DataType type, const std::string& name, unsigned short nComponents,
                                unsigned long offset) {
  return std::string("<DataArray type=\"") + TypeName(type) + "\" Name=\"" + name + "\" NumberOfComponents= \"" +
         std::to_string(nComponents) + "\" offset=\"" + std::to_string(offset) + "\" format=\"appended\"/>\n";
}

}  // namespace ParaviewXML
