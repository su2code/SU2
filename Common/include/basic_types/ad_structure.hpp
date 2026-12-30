/*!
 * \file ad_structure.hpp
 * \brief Main routines for the algorithmic differentiation (AD) structure.
 * \author T. Albring, J. Blühdorn, O. Burghardt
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

#include <algorithm>

#include "../code_config.hpp"
#include "../parallelization/omp_structure.hpp"

/*!
 * \namespace AD
 * \brief Contains routines for the reverse mode of AD.
 * In case there is no reverse type configured, they have no effect at all,
 * and so the real versions of the routined are after #else.
 */

namespace AD {

enum class TAPE_DEBUG_OPTION {
  ALLOW_PREACC,
  ACTIVATE_PREACC,
  ALLOW_ZONE,
  ALLOW_ALL_ZONES,
  ACTIVATE_ALL_ZONES,
  ACTIVATE_ALL_ERRORS,
  MULTIZONE_TAGS,
  INIT_RUN,
  CHECK_RUN
};

#ifndef CODI_REVERSE_TYPE

using Identifier = int;

/*!
 * \brief Start the recording of the operations and involved variables.
 * If called, the computational graph of all operations occuring after the call will be stored,
 * starting with the variables registered with RegisterInput.
 */
inline void StartRecording() {}

/*!
 * \brief Pause the recording of the operations and involved variables.
 * If called, all operations occuring after the call will not be stored on the computational graph.
 */
inline bool PauseRecording() { return false; }

/*!
 * \brief Resume the recording of the operations and variables after the recording had been paused.
 */
inline void ResumeRecording(bool wasActive) { (void)wasActive; }

/*!
 * \brief Stops the recording of the operations and variables.
 */
inline void StopRecording() {}

/*!
 * \brief Check if the tape is active
 * \param[out] Boolean which determines whether the tape is active.
 */
inline bool TapeActive() { return false; }

/*!
 * \brief Prints out tape statistics.
 *
 * Tape statistics are aggregated across OpenMP threads and MPI processes, if applicable.
 * With MPI, the given communicator is used to reduce data across MPI processes, and the printing behaviour can be set
 * per rank (usually, only the master rank prints).
 */
template <typename Comm>
inline void PrintStatistics(Comm communicator, bool printingRank) {}

/*!
 * \brief Registers the variable as an input. I.e. as a leaf of the computational graph.
 * \param[in] data - The variable to be registered as input.
 */
inline void RegisterInput(su2double& data) {}

/*!
 * \brief Registers the variable as an output. I.e. as the root of the computational graph.
 * \param[in] data - The variable to be registered as output.
 */
inline void RegisterOutput(su2double& data) {}

/*!
 * \brief Resize the adjoint vector, for subsequent access without bounds checking.
 */
inline void ResizeAdjoints() {}

/*!
 * \brief Declare that the adjoints are being used, to protect against resizing.
 *
 * Should be used together with AD::EndUseAdjoints() to protect AD::SetDerivative() and AD::GetDerivative() calls,
 * multiple at once if possible.
 */
inline void BeginUseAdjoints() {}

/*!
 * \brief Declare that the adjoints are no longer being used.
 */
inline void EndUseAdjoints() {}

/*!
 * \brief Sets the adjoint value at index to val
 * \param[in] index - Position in the adjoint vector.
 * \param[in] val - adjoint value to be set.
 */
inline void SetDerivative(Identifier index, const double val) {}

/*!
 * \brief Extracts the adjoint value at index
 * \param[in] index - position in the adjoint vector where the derivative will be extracted.
 * \return Derivative value.
 */
inline double GetDerivative(Identifier index) { return 0.0; }

/*!
 * \brief Returns the identifier that represents an inactive variable.
 * \return Passive index.
 */
inline Identifier GetPassiveIndex() { return 0; }

/*!
 * \brief Clears the currently stored adjoints but keeps the computational graph.
 */
inline void ClearAdjoints() {}

/*!
 * \brief Computes the adjoints, i.e. the derivatives of the output with respect to the input variables.
 */
inline void ComputeAdjoint() {}

/*!
 * \brief Computes the adjoints, i.e. the derivatives of the output with respect to the input variables.
 * \param[in] enter - Position where we start evaluating the tape.
 * \param[in] leave - Position where we stop evaluating the tape.
 */
inline void ComputeAdjoint(unsigned short enter, unsigned short leave) {}

/*!
 * \brief Computes the adjoints, i.e., the derivatives of the output with respect to the input variables, using forward
 * tape evaluation.
 */
inline void ComputeAdjointForward() {}

/*!
 * \brief Reset the tape structure to be ready for a new recording.
 */
inline void Reset() {}

/*!
 * \brief Reset the variable (set index to zero).
 * \param[in] data - the variable to be unregistered from the tape.
 */
inline void ResetInput(su2double& data) {}

/*!
 * \brief Sets the scalar inputs of a preaccumulation section.
 * \param[in] data - the scalar input variables.
 */
template <class... Ts>
inline void SetPreaccIn(Ts&&... data) {}

/*!
 * \brief Sets the input variables of a preaccumulation section using a 1D array.
 * \param[in] data - the input 1D array.
 * \param[in] size - size of the array.
 */
template <class T>
inline void SetPreaccIn(const T& data, const int size) {}

/*!
 * \brief Sets the input variables of a preaccumulation section using a 2D array.
 * \param[in] data - the input 2D array.
 * \param[in] size_x - size of the array in x dimension.
 * \param[in] size_y - size of the array in y dimension.
 */
template <class T>
inline void SetPreaccIn(const T& data, const int size_x, const int size_y) {}

/*!
 * \brief Starts a new preaccumulation section and sets the input variables.
 *
 * The idea of preaccumulation is to store only the Jacobi matrix of a code section during
 * the taping process instead of all operations. This decreases the tape size and reduces runtime.
 *
 * Input/Output of the section are set with several calls to SetPreaccIn()/SetPreaccOut().
 *
 * Note: the call of this routine must be followed by a call of EndPreacc() and the end of the code section.
 */
inline void StartPreacc() {}

/*!
 * \brief Sets the scalar outputs of a preaccumulation section.
 * \param[in] data - the scalar output variables.
 */
template <class... Ts>
inline void SetPreaccOut(Ts&&... data) {}

/*!
 * \brief Sets the output variables of a preaccumulation section using a 1D array.
 * \param[in] data - the output 1D array.
 */
template <class T>
inline void SetPreaccOut(T&& data, const int size) {}

/*!
 * \brief Sets the input variables of a preaccumulation section using a 2D array.
 * \param[in] data - the output 1D array.
 */
template <class T>
inline void SetPreaccOut(T&& data, const int size_x, const int size_y) {}

/*!
 * \brief Ends a preaccumulation section and computes the local Jacobi matrix
 * of a code section using the variables set with SetLocalInput(), SetLocalOutput() and pushes a statement
 * for each output variable to the AD tape.
 */
inline void EndPreacc() {}

/*!
 * \brief Sets the scalar input of a externally differentiated function.
 * \param[in] data - the scalar input variable.
 */
inline void SetExtFuncIn(su2double& data) {}

/*!
 * \brief Sets the input variables of a externally differentiated function using a 1D array.
 * \param[in] data - the input 1D array.
 * \param[in] size - number of rows.
 */
template <class T>
inline void SetExtFuncIn(const T& data, const int size) {}

/*!
 * \brief  Sets the input variables of a externally differentiated function using a 2D array.
 * \param[in] data - the input 2D array.
 * \param[in] size_x - number of rows.
 * \param[in] size_y - number of columns.
 */
template <class T>
inline void SetExtFuncIn(const T& data, const int size_x, const int size_y) {}

/*!
 * \brief Sets the scalar output of a externally differentiated function.
 * \param[in] data - the scalar output variable.
 */
inline void SetExtFuncOut(su2double& data) {}

/*!
 * \brief Sets the output variables of a externally differentiated function using a 1D array.
 * \param[in] data - the output 1D array.
 * \param[in] size - number of rows.
 */
template <class T>
inline void SetExtFuncOut(T&& data, const int size) {}

/*!
 * \brief  Sets the output variables of a externally differentiated function using a 2D array.
 * \param[in] data - the output 2D array.
 * \param[in] size_x - number of rows.
 * \param[in] size_y - number of columns.
 */
template <class T>
inline void SetExtFuncOut(T&& data, const int size_x, const int size_y) {}

/*!
 * \brief Evaluates and saves gradient data from a variable.
 * \param[in] data - variable whose gradient information will be extracted.
 * \param[in] index - where obtained gradient information will be stored.
 */
inline void SetIndex(Identifier& index, const su2double& data) {}

/*!
 * \brief Sets the tag tape to a specific tag.
 * \param[in] tag - the number to which the tag is set.
 */
inline void SetTag(int tag) {}

/*!
 * \brief Gets the current tag.
 * \param[in] tag - the number to which the tag is set.
 */
inline int GetTag() { return 0; }

/*!
 * \brief Compute the zone-specific tag.
 * \param[in] iZone - Zone index from which the zone-specific tag is formed.
 * \return The zone-specific tag.
 */
inline int ComputeTag(unsigned short iZone) { return 0; }

/*!
 * \brief Sets the tag of a variable to 0.
 * \param[in] v - the variable whose tag is cleared.
 */
inline void ClearTagOnVariable(su2double& v) {}

/*!
 * \brief Sets the tag of a variable to a specified value.
 * \param[in] v - the variable whose tag is set manually.
 */
inline void SetTagOnVariable(su2double& v, int zone_tag = 0, int run_tag = 0) {}

/*!
 * \brief Struct to store information about errors during a tag debug run.
 */
struct DebugControl {};

/*!
 * \brief Set a pointer to the current DebugControl.
 * \param[in] control - pointer to the current debug control.
 */
inline void SetDebugControl(DebugControl* control) {}

/*!
 * \brief Set options which kind of tag mismatches are considered errors and written to file.
 * \param[in] option - specification which kind of tag mismatches are considered.
 * \param[in] izone - the zone w.r.t. which a tag mismatch is allowed.
 */
inline void SetTapeDebugOption(TAPE_DEBUG_OPTION option, unsigned short izone = 0) {}

/*!
 * \brief Activate the error callback by letting the tape call tagErrorCallback whenever a tag mismatch arises.
 */
inline void ActivateTagErrorCallback() {}

/*!
 * \brief Set a pointer to the output file of a DebugControl.
 * \param[in] control - the DebugControl whose output file is set.
 * \param[in] output_file - pointer to the output file.
 */
inline void SetDebugReportFile(DebugControl& control, std::ostream* output_file) {}

/*!
 * \brief Reset the error counter in a DebugControl.
 * \param[in] control - the DebugControl whose error counter is resetted.
 */
inline void ResetErrorCounter(DebugControl& control) {}

/*!
 * \brief Get the error count of a DebugControl.
 * \param[in] control - the DebugControl whose error count is reported.
 * \return Value of the error counter.
 */
inline unsigned long GetErrorCount(const DebugControl& control) { return 0; }

/*!
 * \brief Pushes back the current tape position to the tape position's vector.
 */
inline void Push_TapePosition() {}

/*!
 * \brief Start a passive region, i.e. stop recording.
 * \return True if tape was active.
 */
inline bool BeginPassive() { return false; }

/*!
 * \brief End a passive region, i.e. start recording if we were recording before.
 * \param[in] wasActive - Whether we were recording before entering the passive region.
 */
inline void EndPassive(bool wasActive) {}

/*!
 * \brief Pause the use of preaccumulation.
 * \return True if preaccumulation was active.
 */
inline bool PausePreaccumulation() { return false; }

/*!
 * \brief Resume the use of preaccumulation.
 * \param[in] wasActive - Whether preaccumulation was active before pausing.
 */
inline void ResumePreaccumulation(bool wasActive) {}

/*!
 * \brief Begin a hybrid parallel adjoint evaluation mode that assumes an inherently safe reverse path.
 */
inline void StartNoSharedReading() {}

/*!
 * \brief End the "no shared reading" adjoint evaluation mode.
 */
inline void EndNoSharedReading() {}

#else
using CheckpointHandler = codi::ExternalFunctionUserData;

using Tape = su2double::Tape;
using Identifier = su2double::Identifier;

#ifdef HAVE_OPDI
using ExtFuncHelper = codi::OpenMPExternalFunctionHelper<su2double>;
#else
using ExtFuncHelper = codi::ExternalFunctionHelper<su2double>;
#endif

extern ExtFuncHelper FuncHelper;

extern bool PreaccActive;
#ifdef HAVE_OPDI
SU2_OMP(threadprivate(PreaccActive))
#endif

extern bool PreaccEnabled;

#ifdef HAVE_OPDI
using CoDiTapePosition = Tape::Position;
using OpDiState = void*;
using TapePosition = std::pair<CoDiTapePosition, OpDiState>;
#else
using TapePosition = Tape::Position;
#endif

extern TapePosition StartPosition, EndPosition;

extern std::vector<TapePosition> TapePositions;

extern codi::PreaccumulationHelper<su2double> PreaccHelper;
#ifdef HAVE_OPDI
SU2_OMP(threadprivate(PreaccHelper))
#endif

/*--- Reference to the tape. ---*/

FORCEINLINE Tape& getTape() { return su2double::getTape(); }

FORCEINLINE void RegisterInput(su2double& data) { AD::getTape().registerInput(data); }

FORCEINLINE void RegisterOutput(su2double& data) { AD::getTape().registerOutput(data); }

FORCEINLINE void ResetInput(su2double& data) { data = data.getValue(); }

FORCEINLINE void StartRecording() { AD::getTape().setActive(); }

FORCEINLINE bool PauseRecording() {
  if (AD::getTape().isActive()) {
    AD::getTape().setPassive();
    return true;
  }
  return false;
}

FORCEINLINE void ResumeRecording(bool wasActive) {
  if (wasActive) {
    AD::getTape().setActive();
  }
}

FORCEINLINE void StopRecording() { AD::getTape().setPassive(); }

FORCEINLINE bool TapeActive() { return AD::getTape().isActive(); }

template <typename Comm>
FORCEINLINE void PrintStatistics(Comm communicator, bool printingRank) {
  if (printingRank) {
    std::cout << "-------------------------------------------------------\n";
    std::cout << "  Serial parts of the tape\n";
#ifdef HAVE_MPI
    std::cout << "  (aggregated across MPI processes)\n";
#endif
    std::cout << "-------------------------------------------------------\n";
  }

  codi::TapeValues serialTapeValues = AD::getTape().getTapeValues();
  serialTapeValues.combineDataMPI(communicator);

  if (printingRank) {
    serialTapeValues.formatDefault(std::cout);
  }

  double totalMemoryUsed = serialTapeValues.getUsedMemorySize();
  double totalMemoryAllocated = serialTapeValues.getAllocatedMemorySize();

#ifdef HAVE_OPDI

  if (printingRank) {
    std::cout << "-------------------------------------------------------\n";
    std::cout << "  OpenMP parallel parts of the tape\n";
    std::cout << "  (aggregated across OpenMP threads)\n";
#ifdef HAVE_MPI
    std::cout << "  (aggregated across MPI processes)\n";
#endif
    std::cout << "-------------------------------------------------------\n";
  }

  codi::TapeValues* aggregatedOpenMPTapeValues = nullptr;

  // clang-format off

  SU2_OMP_PARALLEL {
    if (omp_get_thread_num() == 0) {  // master thread
      codi::TapeValues masterTapeValues = AD::getTape().getTapeValues();
      aggregatedOpenMPTapeValues = &masterTapeValues;

      SU2_OMP_BARRIER  // master completes initialization
      SU2_OMP_BARRIER  // other threads complete adding their data

      aggregatedOpenMPTapeValues->combineDataMPI(communicator);
      totalMemoryUsed += aggregatedOpenMPTapeValues->getUsedMemorySize();
      totalMemoryAllocated += aggregatedOpenMPTapeValues->getAllocatedMemorySize();
      if (printingRank) {
        aggregatedOpenMPTapeValues->formatDefault(std::cout);
      }
      aggregatedOpenMPTapeValues = nullptr;
    } else {  // other threads
      SU2_OMP_BARRIER  // master completes initialization
      SU2_OMP_CRITICAL {
        aggregatedOpenMPTapeValues->combineData(AD::getTape().getTapeValues());
      } END_SU2_OMP_CRITICAL
      SU2_OMP_BARRIER  // other threads complete adding their data
    }
  } END_SU2_OMP_PARALLEL

// clang-format on
#endif

  if (printingRank) {
    std::cout << "-------------------------------------------------------\n";
    std::cout << "  Total memory used      :  " << totalMemoryUsed / 1024.0 / 1024.0 << " MB\n";
    std::cout << "  Total memory allocated :  " << totalMemoryAllocated / 1024.0 / 1024.0 << " MB\n";
    std::cout << "-------------------------------------------------------\n";
  }
}

FORCEINLINE void ClearAdjoints() { AD::getTape().clearAdjoints(); }

FORCEINLINE void ComputeAdjoint() {
#if defined(HAVE_OPDI)
  opdi::logic->prepareEvaluate();
#endif
  AD::getTape().evaluate();
#if defined(HAVE_OPDI)
  opdi::logic->postEvaluate();
#endif
}

FORCEINLINE void ComputeAdjoint(unsigned short enter, unsigned short leave) {
#if defined(HAVE_OPDI)
  opdi::logic->recoverState(TapePositions[enter].second);
  opdi::logic->prepareEvaluate();
  AD::getTape().evaluate(TapePositions[enter].first, TapePositions[leave].first);
#else
  AD::getTape().evaluate(TapePositions[enter], TapePositions[leave]);
#endif
}

FORCEINLINE void ComputeAdjointForward() { AD::getTape().evaluateForward(); }

FORCEINLINE void Reset() {
  AD::getTape().reset();
#if defined(HAVE_OPDI)
  opdi::logic->reset();
#endif
  if (TapePositions.size() != 0) {
#if defined(HAVE_OPDI)
    for (TapePosition& pos : TapePositions) {
      opdi::logic->freeState(pos.second);
    }
#endif
    TapePositions.clear();
  }
}

FORCEINLINE void ResizeAdjoints() { AD::getTape().resizeAdjointVector(); }

FORCEINLINE void BeginUseAdjoints() { AD::getTape().beginUseAdjointVector(); }

FORCEINLINE void EndUseAdjoints() { AD::getTape().endUseAdjointVector(); }

FORCEINLINE void SetIndex(Identifier& index, const su2double& data) { index = data.getIdentifier(); }

// WARNING: For performance reasons, this method does not perform bounds checking.
// When using it, please ensure sufficient adjoint vector size by a call to AD::ResizeAdjoints().
// This method does not perform locking either.
// It should be safeguarded by calls to AD::BeginUseAdjoints() and AD::EndUseAdjoints().
FORCEINLINE void SetDerivative(Identifier index, const double val) {
  // Allow multiple threads to "set the derivative" of passive variables without causing data races.
  if (!AD::getTape().isIdentifierActive(index)) return;

  AD::getTape().setGradient(index, val, codi::AdjointsManagement::Manual);
}

// WARNING: For performance reasons, this method does not perform bounds checking.
// If called after tape evaluations, the adjoints should exist.
// Otherwise, please ensure sufficient adjoint vector size by a call to AD::ResizeAdjoints().
// This method does not perform locking either.
// It should be safeguarded by calls to AD::BeginUseAdjoints() and AD::EndUseAdjoints().
FORCEINLINE double GetDerivative(Identifier index) {
  return AD::getTape().getGradient(index, codi::AdjointsManagement::Manual);
}

FORCEINLINE Identifier GetPassiveIndex() { return AD::getTape().getPassiveIndex(); }

/*--- Base case for parameter pack expansion. ---*/
FORCEINLINE void SetPreaccIn() {}

template <class T, class... Ts, su2enable_if<std::is_same<T, su2double>::value> = 0>
FORCEINLINE void SetPreaccIn(const T& data, Ts&&... moreData) {
  if (!PreaccActive) return;
  PreaccHelper.addInput(data);
  SetPreaccIn(moreData...);
}

template <class T, class... Ts, su2enable_if<std::is_same<T, su2double>::value> = 0>
FORCEINLINE void SetPreaccIn(T&& data, Ts&&... moreData) {
  static_assert(!std::is_same<T, su2double>::value, "rvalues cannot be registered");
}

template <class T>
FORCEINLINE void SetPreaccIn(const T& data, const int size) {
  if (PreaccActive) {
    for (int i = 0; i < size; i++) {
      PreaccHelper.addInput(data[i]);
    }
  }
}

template <class T>
FORCEINLINE void SetPreaccIn(const T& data, const int size_x, const int size_y) {
  if (!PreaccActive) return;
  for (int i = 0; i < size_x; i++) {
    for (int j = 0; j < size_y; j++) {
      PreaccHelper.addInput(data[i][j]);
    }
  }
}

FORCEINLINE void StartPreacc() {
  if (AD::getTape().isActive() && PreaccEnabled) {
    PreaccHelper.start();
    PreaccActive = true;
  }
}

/*--- Base case for parameter pack expansion. ---*/
FORCEINLINE void SetPreaccOut() {}

template <class T, class... Ts, su2enable_if<std::is_same<T, su2double>::value> = 0>
FORCEINLINE void SetPreaccOut(T& data, Ts&&... moreData) {
  if (!PreaccActive) return;
  PreaccHelper.addOutput(data);
  SetPreaccOut(moreData...);
}

template <class T>
FORCEINLINE void SetPreaccOut(T&& data, const int size) {
  if (PreaccActive) {
    for (int i = 0; i < size; i++) {
      PreaccHelper.addOutput(data[i]);
    }
  }
}

template <class T>
FORCEINLINE void SetPreaccOut(T&& data, const int size_x, const int size_y) {
  if (!PreaccActive) return;
  for (int i = 0; i < size_x; i++) {
    for (int j = 0; j < size_y; j++) {
      PreaccHelper.addOutput(data[i][j]);
    }
  }
}

FORCEINLINE void Push_TapePosition() {
#if defined(HAVE_OPDI)
  TapePositions.push_back({AD::getTape().getPosition(), opdi::logic->exportState()});
#else
  TapePositions.push_back(AD::getTape().getPosition());
#endif
}

/*!
 * \brief Keep only the first occurrence of each preaccumulation input.
 * \note The same variable (or a copy that shares its identifier) can be registered more than once, for example when
 * a boundary condition uses the values of one node for both sides of the face. CoDiPack then stores its derivative
 * once per occurrence if the local Jacobian is computed in forward mode, i.e. the derivative is counted repeatedly.
 */
FORCEINLINE void RemoveRepeatedPreaccInputs() {
  auto& identifiers = PreaccHelper.inputData;
  auto& tapeData = PreaccHelper.inputTapeData;
  size_t nUnique = 0;
  for (size_t i = 0; i < identifiers.size(); ++i) {
    const auto end = identifiers.begin() + nUnique;
    if (std::find(identifiers.begin(), end, identifiers[i]) != end) continue;
    identifiers[nUnique] = identifiers[i];
    tapeData[nUnique] = tapeData[i];
    ++nUnique;
  }
  identifiers.resize(nUnique);
  tapeData.resize(nUnique);
}

FORCEINLINE void EndPreacc() {
  if (PreaccActive) {
    RemoveRepeatedPreaccInputs();
    PreaccHelper.finish(false);
    PreaccActive = false;
  }
}

FORCEINLINE void SetExtFuncIn(const su2double& data) { FuncHelper.addInput(data); }

template <class T>
FORCEINLINE void SetExtFuncIn(const T& data, const int size) {
  for (int i = 0; i < size; i++) {
    FuncHelper.addInput(data[i]);
  }
}

template <class T>
FORCEINLINE void SetExtFuncIn(const T& data, const int size_x, const int size_y) {
  for (int i = 0; i < size_x; i++) {
    for (int j = 0; j < size_y; j++) {
      FuncHelper.addInput(data[i][j]);
    }
  }
}

FORCEINLINE void SetExtFuncOut(su2double& data) {
  if (AD::getTape().isActive()) {
    FuncHelper.addOutput(data);
  }
}

template <class T>
FORCEINLINE void SetExtFuncOut(T&& data, const int size) {
  for (int i = 0; i < size; i++) {
    if (AD::getTape().isActive()) {
      FuncHelper.addOutput(data[i]);
    }
  }
}

template <class T>
FORCEINLINE void SetExtFuncOut(T&& data, const int size_x, const int size_y) {
  for (int i = 0; i < size_x; i++) {
    for (int j = 0; j < size_y; j++) {
      if (AD::getTape().isActive()) {
        FuncHelper.addOutput(data[i][j]);
      }
    }
  }
}

FORCEINLINE void delete_handler(void* handler) {
  CheckpointHandler* checkpoint = static_cast<CheckpointHandler*>(handler);
  checkpoint->clear();
}

FORCEINLINE bool BeginPassive() {
  if (AD::getTape().isActive()) {
    AD::getTape().setPassive();
    return true;
  }
  return false;
}

FORCEINLINE void EndPassive(bool wasActive) {
  if (wasActive) AD::getTape().setActive();
}

FORCEINLINE void StartNoSharedReading() {
#ifdef HAVE_OPDI
  opdi::logic->setAdjointAccessMode(opdi::LogicInterface::AdjointAccessMode::Classical);
  opdi::logic->addReverseBarrier();
#endif
}

FORCEINLINE void EndNoSharedReading() {
#ifdef HAVE_OPDI
  opdi::logic->setAdjointAccessMode(opdi::LogicInterface::AdjointAccessMode::Atomic);
  opdi::logic->addReverseBarrier();
#endif
}

FORCEINLINE bool PausePreaccumulation() {
  const auto current = PreaccEnabled;
  if (!current) return false;
  SU2_OMP_SAFE_GLOBAL_ACCESS(PreaccEnabled = false;)
  return true;
}

FORCEINLINE void ResumePreaccumulation(bool wasActive) {
  if (!wasActive) return;
  SU2_OMP_SAFE_GLOBAL_ACCESS(PreaccEnabled = true;)
}

#ifdef CODI_TAG_TAPE

struct DebugControl {
  int current_tag;
  bool multizone_tags = false;
  bool init_run = false;
  bool allow_preacc = false;
  bool allow_zones = false;
  unsigned short allow_izone = 0;
  unsigned long ErrorCounter = 0;
  std::ostream* out = &std::cout;
};

struct AdjustDebugControl {
  TAPE_DEBUG_OPTION option;
  void (*adjust)(DebugControl*, unsigned short);
};

static const AdjustDebugControl debug_control_adjustments[] = {
    {TAPE_DEBUG_OPTION::ALLOW_PREACC, [](DebugControl* c, unsigned short) { c->allow_preacc = true; }},
    {TAPE_DEBUG_OPTION::ACTIVATE_PREACC, [](DebugControl* c, unsigned short) { c->allow_preacc = false; }},
    {TAPE_DEBUG_OPTION::ALLOW_ZONE, [](DebugControl* c, unsigned short zone) { c->allow_izone = zone + 1; }},
    {TAPE_DEBUG_OPTION::ALLOW_ALL_ZONES, [](DebugControl* c, unsigned short) { c->allow_zones = true; }},
    {TAPE_DEBUG_OPTION::ACTIVATE_ALL_ZONES,
     [](DebugControl* c, unsigned short) {
       c->allow_zones = false;
       c->allow_izone = 0;
     }},
    {TAPE_DEBUG_OPTION::ACTIVATE_ALL_ERRORS,
     [](DebugControl* c, unsigned short) {
       c->allow_preacc = false;
       c->allow_zones = false;
       c->allow_izone = 0;
     }},
    {TAPE_DEBUG_OPTION::INIT_RUN, [](DebugControl* c, unsigned short) { c->init_run = true; }},
    {TAPE_DEBUG_OPTION::CHECK_RUN, [](DebugControl* c, unsigned short) { c->init_run = false; }},
    {TAPE_DEBUG_OPTION::MULTIZONE_TAGS, [](DebugControl* c, unsigned short) { c->multizone_tags = true; }},
};

FORCEINLINE void ResetErrorCounter(DebugControl& control) { control.ErrorCounter = 0; }

FORCEINLINE void SetDebugReportFile(DebugControl& control, std::ostream* output_file) { control.out = output_file; }

FORCEINLINE unsigned long GetErrorCount(const DebugControl& control) { return control.ErrorCounter; }

extern DebugControl* current_control;

FORCEINLINE void SetDebugControl(DebugControl* control) { current_control = control; }

FORCEINLINE void SetTag(int tag) {
  current_control->current_tag = tag;
  AD::getTape().setCurTag(tag);
}

FORCEINLINE int GetTag() { return current_control->current_tag; }

FORCEINLINE int ComputeTag(unsigned short iZone) {
  if (current_control->init_run) {
    return (current_control->multizone_tags) ? ((int)iZone + 1) * 10 + 1 : 1;
  } else {
    return (current_control->multizone_tags) ? ((int)iZone + 1) * 10 + 2 : 2;
  }
}

FORCEINLINE void ClearTagOnVariable(su2double& v) { AD::getTape().clearTagOnVariable(v); }

FORCEINLINE void SetTagOnVariable(su2double& v, int zone_tag = 0, int run_tag = 0) {
  /*--- Since CoDiPack 3.x, the identifier of a tag tape value is the tag itself. ---*/
  auto& tag = v.getIdentifier();
  int tens = (zone_tag > 0) ? zone_tag + 1 : tag / 10;
  int ones = (run_tag > 0 && run_tag < 10) ? run_tag : tag % 10;
  if (tag != 0) {
    tag = tens * 10 + ones;
  }
}

static void tagErrorCallback(const int& correctTag, const int& wrongTag, void* userData) {
  auto* status = static_cast<DebugControl*>(userData);

  bool throw_mismatch_error = true;

  /*--- The callback could be due to a preaccumulation tag mismatch that we maybe want to allow, ... ---*/
  if (status->allow_preacc) {
    if (correctTag == 1337 || wrongTag == 1337) {
      throw_mismatch_error = false;
    }
  }

  /*--- ... or to a mismatch in the zone part of the tag. ---*/
  if (status->allow_zones) {
    throw_mismatch_error = false;
  } else if (status->allow_izone > 0) {
    if (wrongTag / 10 == status->allow_izone) {
      throw_mismatch_error = false;
    }
  }

  if (throw_mismatch_error) {
    status->ErrorCounter += 1;
    *(status->out) << "Use of variable with bad tag '" << std::setw(2) << std::setfill('0') << wrongTag
                   << "', should be '" << std::setw(2) << std::setfill('0') << correctTag << "'." << std::endl;
  }
}

FORCEINLINE void SetTapeDebugOption(TAPE_DEBUG_OPTION option, unsigned short izone = 0) {
  if (current_control == nullptr) {
    return;
  }
  for (const AdjustDebugControl& entry : debug_control_adjustments) {
    if (entry.option == option) {
      entry.adjust(current_control, izone);
      break;
    }
  }
}

FORCEINLINE void ActivateTagErrorCallback() {
  if (current_control != NULL) {
    AD::getTape().setTagErrorCallback(tagErrorCallback, current_control);
  } else {
    std::cout << "No tape debug control set!" << std::endl;
  }
}

#else
struct DebugControl {};
FORCEINLINE void ResetErrorCounter(DebugControl& control) {}
FORCEINLINE void SetDebugReportFile(DebugControl& control, std::ostream* output_file) {}
FORCEINLINE unsigned long GetErrorCount(const DebugControl& control) { return 0; }
FORCEINLINE void SetDebugControl(DebugControl* status) {}
FORCEINLINE int GetTag() { return 0; }
FORCEINLINE void SetTag(int tag) {}
FORCEINLINE int ComputeTag(unsigned short iZone) { return 0; }
FORCEINLINE void ClearTagOnVariable(su2double& v) {}
FORCEINLINE void SetTagOnVariable(su2double& v, int zone_tag = 0, int run_tag = 0) {}
FORCEINLINE void SetTapeDebugOption(TAPE_DEBUG_OPTION option, unsigned short izone = 0) {}
FORCEINLINE void ActivateTagErrorCallback() {}

#endif  // CODI_TAG_TAPE

#endif  // CODI_REVERSE_TYPE

void Initialize();
void Finalize();

}  // namespace AD

/*--- If we compile under OSX we have to overload some of the operators for
 *   complex numbers to avoid the use of the standard operators
 *  (they use a lot of functions that are only defined for doubles).
 *   The MSVC STL needs the same overloads when su2double is an AD type. ---*/

#if (defined(__APPLE__) || defined(_MSC_VER)) && (defined(CODI_REVERSE_TYPE) || defined(CODI_FORWARD_TYPE))

namespace std {

template <>
inline su2double abs(const complex<su2double>& x) {
  return sqrt(x.real() * x.real() + x.imag() * x.imag());
}

template <>
inline complex<su2double> operator/(const complex<su2double>& x, const complex<su2double>& y) {
  su2double d = (y.real() * y.real() + y.imag() * y.imag());
  su2double real = (x.real() * y.real() + x.imag() * y.imag()) / d;
  su2double imag = (x.imag() * y.real() - x.real() * y.imag()) / d;

  return complex<su2double>(real, imag);
}

template <>
inline complex<su2double> operator*(const complex<su2double>& x, const complex<su2double>& y) {
  su2double real = (x.real() * y.real() - x.imag() * y.imag());
  su2double imag = (x.imag() * y.real() + x.real() * y.imag());

  return complex<su2double>(real, imag);
}
}  // namespace std
#endif
