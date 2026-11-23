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
  Calls with a row, column or marker index that does not exist, and the error each must stop with.
  The steady case does not allocate SolutionTimeN, so its view is empty, with shape (0, 0).
  """
  iSolver = driver.GetSolverIndices()['HEAT']
  nPoint, nVar = driver.Solution(iSolver).Shape()
  nMarker = driver.GetNumberMarkers()
  return {'SolutionTimeN(0)': (lambda: driver.SolutionTimeN(iSolver)(0), 'out of bounds'),
          'SolutionTimeN(10**9)': (lambda: driver.SolutionTimeN(iSolver)(10**9), 'out of bounds'),
          'SolutionTimeN.Set(0, [])': (lambda: driver.SolutionTimeN(iSolver).Set(0, []), 'out of bounds'),
          'Solution.Set(nPoint, [])': (lambda: driver.Solution(iSolver).Set(nPoint, []), 'out of bounds'),
          'Gradient(nPoint, 0)': (lambda: driver.Gradient(iSolver)(nPoint, 0), 'out of bounds'),
          'Gradient(0, nVar)': (lambda: driver.Gradient(iSolver)(0, nVar), 'out of bounds'),
          'Gradient.Set(nPoint, 0, [])': (lambda: driver.Gradient(iSolver).Set(nPoint, 0, []), 'out of bounds'),
          'Gradient.Set(0, nVar, [])': (lambda: driver.Gradient(iSolver).Set(0, nVar, []), 'out of bounds'),
          'MarkerSolution(nMarker)': (lambda: driver.MarkerSolution(iSolver, nMarker).Shape(),
                                      'Marker index exceeds size')}

def main():
  """
  Run the heat solver, then check that the views accept the last valid index and
  stop with an error at the first index past the end, in every dimension, and that
  the row forms and the marker index stop with an error at an index that does not
  exist, also on an empty view and with an empty list of values.
  Usage: run.py <cfg> [<view> <dimension> | <call>], the second and third forms are child processes.
  """
  cfg = sys.argv[1]

  if len(sys.argv) == 3:
    # Child process: one call of InvalidCalls.
    driver = pysu2.CSinglezoneDriver(cfg, 1, 0)
    call, _ = InvalidCalls(driver)[sys.argv[2]]
    print(f'{sys.argv[2]} returned {call()}')
    return

  if len(sys.argv) == 4:
    # Child process: access the view with the first index past the end of one dimension.
    driver = pysu2.CSinglezoneDriver(cfg, 1, 0)
    view = Views(driver)[sys.argv[2]]
    iDim = int(sys.argv[3])
    index = [0] * len(view.Shape())
    index[iDim] = view.Shape()[iDim]
    print(f'{sys.argv[2]}{tuple(index)} returned {view(*index)}')
    return

  # SU2_MPI::Error ends the process, so each access past the end runs in a child process,
  # which must stop with the "out of bounds" error.
  failed = []
  for name, nDim in (('Solution', 2), ('MarkerSolution', 2), ('Gradient', 3)):
    for iDim in range(nDim):
      child = subprocess.run([sys.executable, __file__, cfg, name, str(iDim)],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
      if child.returncode == 0 or 'out of bounds' not in child.stdout:
        returned = [line for line in child.stdout.splitlines() if ' returned ' in line]
        failed.append(f'{name}, index past the end of dimension {iDim}: exit code {child.returncode}, '
                      f'no out of bounds error. {" ".join(returned)}')

  driver = pysu2.CSinglezoneDriver(cfg, 1, 0)

  # The same for each call with an index that does not exist, which must stop with its own error.
  for name, (_, error) in InvalidCalls(driver).items():
    child = subprocess.run([sys.executable, __file__, cfg, name],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if child.returncode == 0 or error not in child.stdout:
      returned = [line for line in child.stdout.splitlines() if ' returned ' in line]
      failed.append(f'{name}: exit code {child.returncode}, no {error} error. {" ".join(returned)}')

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
