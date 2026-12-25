/*!
 * \file omp_structure.hpp
 * \brief OpenMP interface header, provides compatibility functions
 *        if the code is built without OpenMP support.
 *        Parallel pragmas are defined here so that they can be
 *        completely "disabled" when compiling without OpenMP.
 * \note Do not include omp.h explicitly anywhere, use this header instead.
 * \note If you use an omp_*** function define a compatibility version here,
 *       if that is not practical use define "HAVE_OMP" to guard that function.
 * \note Always use the macro "SU2_OMP" to create OpenMP constructs, this is so
 *       we can disable pragmas. Other convenient pragmas are also defined here
 *       e.g. SU2_OMP_PARALLEL. Exotic pragmas of limited portability should be
 *       defined here with suitable fallback versions to limit the spread of
 *       compiler tricks in other areas of the code.
 * \author P. Gomes, J. Blühdorn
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
#include <algorithm>

#include "../code_config.hpp"

#if defined(HAVE_OMP)
#include <omp.h>

#if defined(HAVE_OPDI)
#if defined(HAVE_OMPT)
#include "opdi/backend/ompt/omptBackend.hpp"
#else
#include "opdi/backend/macro/macroBackend.hpp"
#endif
#include "opdi.hpp"
#endif

/*--- The generic start of OpenMP constructs. ---*/
#define SU2_OMP(ARGS) PRAGMIZE(omp ARGS)

#else  // Compile without OpenMP
#include <chrono>

/*--- Disable pragmas to quiet compilation warnings. ---*/
#define SU2_OMP(ARGS)

/*!
 * \brief Maximum number of threads available.
 */
inline constexpr int omp_get_max_threads() { return 1; }

/*!
 * \brief Number of threads in current team.
 */
inline constexpr int omp_get_num_threads() { return 1; }

/*!
 * \brief Set the maximum number of threads.
 */
inline void omp_set_num_threads(int) {}

/*!
 * \brief Index of current thread, akin to MPI rank.
 */
inline constexpr int omp_get_thread_num() { return 0; }

/*!
 * \brief Returns true if inside a parallel section.
 */
inline constexpr bool omp_in_parallel() { return false; }

/*!
 * \brief Return the wall time.
 */
inline passivedouble omp_get_wtime() {
  return std::chrono::duration<passivedouble>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

/*!
 * \brief Dummy lock type and associated functions.
 */
struct omp_lock_t {};
struct DummyVectorOfLocks {
  omp_lock_t l;
  inline omp_lock_t& operator[](int) { return l; }
};
inline void omp_init_lock(omp_lock_t*) {}
inline void omp_set_lock(omp_lock_t*) {}
inline void omp_unset_lock(omp_lock_t*) {}
inline void omp_destroy_lock(omp_lock_t*) {}

#endif  // end OpenMP detection

/*--- Initialization and finalization ---*/

void omp_initialize();
void omp_finalize();

/*--- Detect SIMD support (version 4+, after Jul 2013). ---*/
#ifdef _OPENMP
#if _OPENMP >= 201307
#define HAVE_OMP_SIMD
#define SU2_OMP_SIMD PRAGMIZE(omp simd)
#endif
#endif
#ifndef SU2_OMP_SIMD
#define SU2_OMP_SIMD
#endif

#if !defined(CODI_FORWARD_TYPE) && !defined(CODI_REVERSE_TYPE)
#define SU2_OMP_SIMD_IF_NOT_AD SU2_OMP_SIMD
#else
#define SU2_OMP_SIMD_IF_NOT_AD
#endif

/*--- Convenience macros (do not use excessive nesting). ---*/

#define SU2_OMP_ATOMIC SU2_OMP(atomic)
#define SU2_OMP_ATOMIC_WRITE SU2_OMP(atomic write)

#ifndef HAVE_OPDI

#define SU2_OMP_MASTER SU2_OMP(master)
#define SU2_OMP_BARRIER SU2_OMP(barrier)
#define SU2_OMP_CRITICAL SU2_OMP(critical)

#define SU2_OMP_PARALLEL SU2_OMP(parallel)
#define SU2_OMP_PARALLEL_(ARGS) SU2_OMP(parallel ARGS)
#define SU2_OMP_PARALLEL_ON(NTHREADS) SU2_OMP(parallel num_threads(NTHREADS))

#define SU2_OMP_FOR_(ARGS) SU2_OMP(for ARGS)
#define SU2_OMP_FOR_DYN(CHUNK) SU2_OMP(for schedule(dynamic,CHUNK))
#define SU2_OMP_FOR_STAT(CHUNK) SU2_OMP(for schedule(static,CHUNK))

#define SU2_NOWAIT nowait

#define END_SU2_OMP_MASTER
#define END_SU2_OMP_CRITICAL
#define END_SU2_OMP_PARALLEL
#define END_SU2_OMP_FOR

#else

#define SU2_OMP_MASTER OPDI_MASTER()
#define SU2_OMP_BARRIER OPDI_BARRIER()
#define SU2_OMP_CRITICAL OPDI_CRITICAL()

#define SU2_OMP_PARALLEL OPDI_PARALLEL()
#define SU2_OMP_PARALLEL_(ARGS) OPDI_PARALLEL(ARGS)
#define SU2_OMP_PARALLEL_ON(NTHREADS) OPDI_PARALLEL(num_threads(NTHREADS))

#define SU2_OMP_FOR_(ARGS) OPDI_FOR(ARGS)
#define SU2_OMP_FOR_DYN(CHUNK) OPDI_FOR(schedule(dynamic, CHUNK))
#define SU2_OMP_FOR_STAT(CHUNK) OPDI_FOR(schedule(static, CHUNK))

#define SU2_NOWAIT OPDI_NOWAIT

#define END_SU2_OMP_MASTER OPDI_END_MASTER
#define END_SU2_OMP_CRITICAL OPDI_END_CRITICAL
#define END_SU2_OMP_PARALLEL OPDI_END_PARALLEL
#define END_SU2_OMP_FOR OPDI_END_FOR

#endif

/* The SU2_OMP_SAFE_GLOBAL_ACCESS constructs are used to safeguard code that should only be executed by the master
 * thread, with all threads and memory views synchronized both beforehand and afterwards.
 */

#define BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS             \
  SU2_OMP_BARRIER;                                   \
  if (omp_in_parallel()) AD::StartNoSharedReading(); \
  SU2_OMP_MASTER

#define END_SU2_OMP_SAFE_GLOBAL_ACCESS             \
  END_SU2_OMP_MASTER                               \
  if (omp_in_parallel()) AD::EndNoSharedReading(); \
  SU2_OMP_BARRIER;

#define SU2_OMP_SAFE_GLOBAL_ACCESS(...) BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS{__VA_ARGS__} END_SU2_OMP_SAFE_GLOBAL_ACCESS

/*--- Convenience functions (e.g. to compute chunk sizes). ---*/

/*!
 * \brief Integer division rounding up.
 */
inline constexpr size_t roundUpDiv(size_t numerator, size_t denominator) {
  return (numerator + denominator - 1) / denominator;
}

/*!
 * \brief Round up to next multiple.
 */
inline constexpr size_t nextMultiple(size_t argument, size_t multiple) {
  return roundUpDiv(argument, multiple) * multiple;
}

/*!
 * \brief Compute a chunk size based on totalWork and number of threads such that
 *        all threads get the same number of chunks (with limited size).
 * \param[in] totalWork - e.g. total number of loop iterations.
 * \param[in] numThreads - Number of threads that will share the work.
 * \param[in] maxChunkSize - Upper bound for chunk size.
 * \return The chunkSize.
 */
inline size_t computeStaticChunkSize(size_t totalWork, size_t numThreads, size_t maxChunkSize) {
  if (!totalWork) return maxChunkSize;
  size_t workPerThread = roundUpDiv(totalWork, numThreads);
  size_t chunksPerThread = roundUpDiv(workPerThread, maxChunkSize);
  return roundUpDiv(workPerThread, chunksPerThread);
}

/*!
 * \brief Copy data from one array-like object to another in parallel.
 * \param[in] size - Number of elements.
 * \param[in] src - Source array.
 * \param[in] dst - Destination array.
 */
template <class T, class U>
void parallelCopy(size_t size, const T* src, U* dst) {
  SU2_OMP_FOR_STAT(2048)
  for (size_t i = 0; i < size; ++i) dst[i] = src[i];
  END_SU2_OMP_FOR
}

/*!
 * \brief Set the entries of an array-like object to a constant value in parallel.
 * \param[in] size - Number of elements.
 * \param[in] val - Value to set.
 * \param[in] dst - Destination array.
 */
template <class T, class U>
void parallelSet(size_t size, T val, U* dst) {
  SU2_OMP_FOR_STAT(2048)
  for (size_t i = 0; i < size; ++i) dst[i] = val;
  END_SU2_OMP_FOR
}

/*!
 * \brief Atomically update a (shared) lhs value with a (local) rhs value.
 * \note For types without atomic support (non-arithmetic) this is done via critical.
 * \param[in] rhs - Local variable being added to the shared one.
 * \param[in,out] lhs - Shared variable being updated.
 */
template <class T, su2enable_if<!std::is_arithmetic<T>::value> = 0>
inline void atomicAdd(T rhs, T& lhs) {
  SU2_OMP_CRITICAL
  lhs += rhs;
  END_SU2_OMP_CRITICAL
}
template <class T, su2enable_if<std::is_arithmetic<T>::value> = 0>
inline void atomicAdd(T rhs, T& lhs) {
  SU2_OMP_ATOMIC
  lhs += rhs;
}

/*--- GCC supported atomic compare (for min/max) before it was fully 5.1 compliant. ---*/
#define ATOMIC_COMPARE_SINCE 202011
#ifdef __GNUC__
#if __GNUC__ > 11
#undef ATOMIC_COMPARE_SINCE
#define ATOMIC_COMPARE_SINCE 201511
#endif
#endif

/*--- By default the min/max fallback to critical is required for all types. ---*/
#define ATOMIC_COMPARE_FALLBACK

/*--- Atomic max, shared = max(shared, local). ---*/
/*--- nvcc's host pass drops the clause from "#pragma omp atomic compare", which the host
 * compiler then rejects. The .cu sources do not use these functions, so they simply get
 * the critical section fallback below. ---*/
#if defined(_OPENMP) && !defined(__CUDACC__)
#if _OPENMP >= ATOMIC_COMPARE_SINCE
/*--- Atomic min/max are supported for arithmetic types. ---*/
template <class T, su2enable_if<std::is_arithmetic<T>::value> = 0>
inline void atomicMax(const T& local, T& shared) {
#pragma omp atomic compare
  shared = shared < local ? local : shared;
}

/*--- Redefine the fallback for non arithmetic types. ---*/
#undef ATOMIC_COMPARE_FALLBACK
#define ATOMIC_COMPARE_FALLBACK , su2enable_if<!std::is_arithmetic<T>::value> = 0
#endif
#endif
template <class T ATOMIC_COMPARE_FALLBACK>
inline void atomicMax(const T& local, T& shared) {
  SU2_OMP_CRITICAL
  shared = std::max(local, shared);
  END_SU2_OMP_CRITICAL
}

/*--- Atomic min, shared = min(shared, local). ---*/
#if defined(_OPENMP) && !defined(__CUDACC__)
#if _OPENMP >= ATOMIC_COMPARE_SINCE
template <class T, su2enable_if<std::is_arithmetic<T>::value> = 0>
inline void atomicMin(const T& local, T& shared) {
#pragma omp atomic compare
  shared = shared > local ? local : shared;
}
#endif
#endif
template <class T ATOMIC_COMPARE_FALLBACK>
inline void atomicMin(const T& local, T& shared) {
  SU2_OMP_CRITICAL
  shared = std::min(local, shared);
  END_SU2_OMP_CRITICAL
}
#undef ATOMIC_COMPARE_FALLBACK
