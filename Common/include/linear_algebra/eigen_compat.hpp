/*!
 * \file eigen_compat.hpp
 * \brief Compatibility shims needed before including Eigen.
 * \note Include this header before any Eigen header.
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

#include <cstddef>
#include <iterator>
#include <type_traits>

/*--- In C++20 mode Eigen 3.4 uses std::ssize unconditionally (Eigen/src/Core/util/Meta.h),
 * but older standard libraries do not provide it, e.g. libc++ 8 in the macOS 10.15 SDK used
 * for the macOS release builds. Provide the two C++20 overloads only in that case. ---*/
#if __cplusplus > 201703L && !defined(__cpp_lib_ssize)
namespace std {
template <class C>
constexpr auto ssize(const C& c) -> common_type_t<ptrdiff_t, make_signed_t<decltype(c.size())>> {
  using R = common_type_t<ptrdiff_t, make_signed_t<decltype(c.size())>>;
  return static_cast<R>(c.size());
}
template <class T, ptrdiff_t N>
constexpr ptrdiff_t ssize(const T (&)[N]) noexcept {
  return N;
}
}  // namespace std
#endif
