#!/usr/bin/env python

## \file launch_stop_file.py
#  \brief Check that the stop file (su2_stop), or with --signal a SIGTERM on one rank, ends a 2nd order
#         dual time run one step later, and that the restarts of both steps are written.
#  \version 8.6.0 "Harrier"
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

import glob
import os
import signal
import sys
import time
from optparse import OptionParser
import pysu2

STOP_FILE = "su2_stop"
STOP_ITER = 4  # Not a multiple of OUTPUT_WRT_FREQ, nor the step before one.


def main():
  parser = OptionParser()
  parser.add_option("-f", "--file", dest="filename", help="Read config from FILE", metavar="FILE")
  parser.add_option("--parallel", action="store_true", dest="with_MPI", default=False,
                    help="Specify if we need to initialize MPI")
  parser.add_option("--signal", action="store_true", dest="with_signal", default=False,
                    help="Stop with SIGTERM on rank 0 instead of the stop file")
  (options, args) = parser.parse_args()

  if options.with_MPI:
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
  else:
    comm = 0
    rank = 0

  # Remove the files of previous runs in this folder.
  if rank == 0:
    for name in glob.glob("restart_flow_*") + glob.glob(STOP_FILE):
      os.remove(name)
  if options.with_MPI:
    comm.Barrier()

  driver = pysu2.CSinglezoneDriver(options.filename, 1, comm)

  # Constant temperature on the custom wall marker, where present on this rank.
  markers = driver.GetMarkerIndices()
  plate = markers["plate"] if "plate" in markers else None
  nVertex = driver.GetNumberMarkerNodes(plate) if plate is not None else 0

  TimeIter = driver.GetTimeIter()
  nTimeIter = driver.GetNumberTimeIter()

  if rank == 0:
    print("\n------------------------------ Begin Solver -----------------------------\n")
  sys.stdout.flush()

  while TimeIter < nTimeIter:
    driver.Preprocess(TimeIter)
    for iVertex in range(nVertex):
      driver.SetMarkerCustomTemperature(plate, iVertex, 293.0)
    driver.BoundaryConditionsUpdate()
    driver.Run()
    driver.Postprocess()
    driver.Update()

    if TimeIter == STOP_ITER and rank == 0:
      if options.with_signal:
        signal.raise_signal(signal.SIGTERM)  # Handled by SU2, only rank 0 receives it.
      else:
        open(STOP_FILE, "w").close()
        time.sleep(1.1)  # The master reads the file at most once per second.

    stopCalc = driver.Monitor(TimeIter)
    driver.Output(TimeIter)
    if stopCalc:
      break
    TimeIter += 1

  if options.with_MPI:
    comm.Barrier()

  if rank != 0:
    return

  errors = []
  if TimeIter != STOP_ITER + 1:
    errors.append("the run stopped at time step %d instead of %d" % (TimeIter, STOP_ITER + 1))
  if os.path.exists(STOP_FILE):
    errors.append("the stop file was not deleted")
  for it in (STOP_ITER, STOP_ITER + 1):
    if not glob.glob("restart_flow_%05d.*" % it):
      errors.append("the restart of time step %d is missing" % it)

  if errors:
    for error in errors:
      print("ERROR: " + error + ".")
    sys.exit(1)
  print("Stop test passed.")


if __name__ == "__main__":
  main()
