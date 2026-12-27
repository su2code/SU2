#!/usr/bin/env python

## \file run.py
#  \brief Bounds checks of the Python wrapper matrix views and marker indices.
#  \version 8.5.0 "Harrier"
#
# SU2 Project Website: https://su2code.github.io
#
# The SU2 Project is maintained by the SU2 Foundation
# (http://su2foundation.org)
#
# Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
#
# SU2 is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# SU2 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with SU2. If not, see <http://www.gnu.org/licenses/>.

import subprocess
import sys
import numpy as np
import pysu2

def Views(driver):
  """
  One view of each class: CPyWrapperMatrixView, CPyWrapperMarkerMatrixView, CPyWrapper3DMatrixView.
  """
  iSolver = driver.GetSolverIndices()['HEAT']
  iMarker = driver.GetMarkerIndices()['x_plus']
  return {'Solution': driver.Solution(iSolver),
          'MarkerSolution': driver.MarkerSolution(iSolver, iMarker),
          'Gradient': driver.Gradient(iSolver)}

def InvalidCalls(driver):
  """
  Calls with a row, column or element index past the end of a view, or with more values than
  the row has, each must raise IndexError.
  The steady case does not allocate SolutionTimeN, so its view is empty, with shape (0, 0).
  """
  iSolver = driver.GetSolverIndices()['HEAT']
  nPoint, nVar = driver.Solution(iSolver).Shape()
  calls = {'SolutionTimeN(0)': lambda: driver.SolutionTimeN(iSolver)(0),
           'SolutionTimeN(10**9)': lambda: driver.SolutionTimeN(iSolver)(10**9),
           'SolutionTimeN.Set(0, [])': lambda: driver.SolutionTimeN(iSolver).Set(0, []),
           'Solution.Set(nPoint, [])': lambda: driver.Solution(iSolver).Set(nPoint, []),
           'Gradient(nPoint, 0)': lambda: driver.Gradient(iSolver)(nPoint, 0),
           'Gradient(0, nVar)': lambda: driver.Gradient(iSolver)(0, nVar),
           'Gradient.Set(nPoint, 0, [])': lambda: driver.Gradient(iSolver).Set(nPoint, 0, []),
           'Gradient.Set(0, nVar, [])': lambda: driver.Gradient(iSolver).Set(0, nVar, [])}
  # The first index past the end of each dimension of each view.
  for name, view in Views(driver).items():
    for iDim, size in enumerate(view.Shape()):
      index = [0] * len(view.Shape())
      index[iDim] = size
      calls[f'{name}{tuple(index)}'] = lambda view=view, index=index: view(*index)
      calls[f'{name}.Set{tuple(index)}'] = lambda view=view, index=index: view.Set(*index, 0.0)
  # One value more than the row has, as a list and as a NumPy array.
  for name, view in Views(driver).items():
    index = [0] * (len(view.Shape()) - 1)
    size = view.Shape()[-1] + 1
    for kind, values in (('list', [0.0] * size), ('array', np.zeros(size))):
      calls[f'{name}.Set{tuple(index)} with a {kind} of {size}'] = \
        lambda view=view, index=index, values=values: view.Set(*index, values)
  return calls

def ReadOnlyCalls(driver):
  """
  Writes to a read-only view, each must raise ValueError, also with an empty list of values.
  """
  sensitivity = driver.Sensitivity(driver.GetSolverIndices()['HEAT'])
  return {'Sensitivity.Set(0, 0, 0.0)': lambda: sensitivity.Set(0, 0, 0.0),
          'Sensitivity.Set(0, [0.0])': lambda: sensitivity.Set(0, [0.0]),
          'Sensitivity.Set(0, [])': lambda: sensitivity.Set(0, [])}

def main():
  """
  Run the heat solver, then check that the views accept the last valid index and raise
  IndexError at an index past the end, in every dimension and in the row forms, also on an
  empty view, with an empty list of values and with too many values, that a write to a
  read-only view raises ValueError, and that a marker index that does not exist stops with
  an error.
  Usage: run.py <cfg> [marker], the second form is the child process.
  """
  cfg = sys.argv[1]

  if len(sys.argv) == 3:
    # Child process: a marker index equal to the number of markers.
    driver = pysu2.CSinglezoneDriver(cfg, 1, 0)
    iSolver = driver.GetSolverIndices()['HEAT']
    print(f'MarkerSolution returned {driver.MarkerSolution(iSolver, driver.GetNumberMarkers()).Shape()}')
    return

  # SU2_MPI::Error ends the process, so the marker index is checked in a child process,
  # which must stop with the "Marker index exceeds size" error.
  failed = []
  child = subprocess.run([sys.executable, __file__, cfg, 'marker'],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
  if child.returncode == 0 or 'Marker index exceeds size' not in child.stdout:
    returned = [line for line in child.stdout.splitlines() if ' returned ' in line]
    failed.append(f'MarkerSolution(nMarker): exit code {child.returncode}, '
                  f'no Marker index exceeds size error. {" ".join(returned)}')

  driver = pysu2.CSinglezoneDriver(cfg, 1, 0)

  for name, call in InvalidCalls(driver).items():
    try:
      returned = call()
    except IndexError:
      continue
    failed.append(f'{name} returned {returned}, no IndexError')

  for name, call in ReadOnlyCalls(driver).items():
    try:
      returned = call()
    except ValueError:
      continue
    failed.append(f'{name} returned {returned}, no ValueError')

  driver.StartSolver()

  # The last valid index of each view returns the value set through it.
  for name, view in Views(driver).items():
    index = [n - 1 for n in view.Shape()]
    value = view(*index) + 1.0
    view.Set(*index, value)
    if view(*index) != value:
      failed.append(f'{name}{tuple(index)} returned {view(*index)} instead of {value}')

  # The row form of the last valid row returns the values of its elements, and accepts them back.
  for name, view in Views(driver).items():
    index = [n - 1 for n in view.Shape()[:-1]]
    values = [view(*index, k) for k in range(view.Shape()[-1])]
    view.Set(*index, values)
    if list(view(*index)) != values:
      failed.append(f'{name}{tuple(index)} returned {view(*index)} instead of {tuple(values)}')

  driver.Finalize()

  for message in failed:
    print(f'FAILED: {message}')
  if failed:
    sys.exit(1)

if __name__ == '__main__':
  main()
