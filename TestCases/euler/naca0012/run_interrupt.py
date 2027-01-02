#!/usr/bin/env python3

## \file run_interrupt.py
#  \brief Check that a SIGINT on one rank stops a steady and an unsteady run without writing result files.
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

import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

START_TIMEOUT = 60
STOP_TIMEOUT = 30

STEADY = {
    "ITER": 1000000,
    "CONV_RESIDUAL_MINVAL": -100,
    "WRT_PERFORMANCE": "YES",
}
# The inner iterations of one time step last longer than the test.
UNSTEADY = {
    "ITER": None,
    "CONV_RESIDUAL_MINVAL": -100,
    "WRT_PERFORMANCE": "YES",
    "TIME_DOMAIN": "YES",
    "TIME_MARCHING": "DUAL_TIME_STEPPING-2ND_ORDER",
    "TIME_STEP": 1e-3,
    "MAX_TIME": 1,
    "TIME_ITER": 10,
    "INNER_ITER": 1000000,
}


def wait_for(condition, timeout):
    """Wait until the condition is true, return False after the timeout."""
    end = time.time() + timeout
    while time.time() < end:
        if condition():
            return True
        time.sleep(0.1)
    return False


def check(name, config, options):
    """Interrupt a run on two ranks and return the list of errors."""
    for key, value in options.items():
        config = re.sub(r"(?m)^{}\s*=.*$".format(key), "", config)
        if value is not None:
            config += "\n{}= {}".format(key, value)

    with tempfile.TemporaryDirectory() as directory:
        Path(directory, "run.cfg").write_text(config + "\n")

        # The shell writes its process id, which SU2_CFD takes over.
        command = ["mpirun", "-n", "2", "sh", "-c"]
        command.append("echo $$ > pid_$$; exec SU2_CFD run.cfg")
        if os.geteuid() == 0:
            command.insert(1, "--allow-run-as-root")

        log = Path(directory, "log")
        with open(log, "w") as output:
            process = subprocess.Popen(
                command, cwd=directory, stdout=output, stderr=subprocess.STDOUT
            )
        errors = []
        try:
            wait_for(
                lambda: "Begin Solver" in log.read_text() or process.poll() is not None,
                START_TIMEOUT,
            )
            time.sleep(1)
            if "Begin Solver" in log.read_text() and process.poll() is None:
                pids = [int(f.read_text()) for f in Path(directory).glob("pid_*")]
                os.kill(pids[0], signal.SIGINT)
                if not wait_for(lambda: process.poll() is not None, STOP_TIMEOUT):
                    errors.append("the run did not stop")
            else:
                errors.append("the solver did not start or ended too early")
        finally:
            if process.poll() is None:
                process.terminate()
            process.wait()

        text = log.read_text()
        if process.returncode == 0:
            errors.append("the exit code is 0")
        for message in ["Result files are not written (SIGINT)", "Output count"]:
            if message not in text:
                errors.append('"{}" is not in the output'.format(message))
        for pattern in ["restart_flow*", "flow*", "surface_flow*"]:
            for file in Path(directory).glob(pattern):
                errors.append("{} was written".format(file.name))

    if errors:
        print(text)
    return ["{}: {}".format(name, error) for error in errors]


def main():
    config_file = Path(sys.argv[1]).resolve()
    config = config_file.read_text()
    mesh = re.search(r"(?m)^MESH_FILENAME=\s*(\S+)", config).group(1)
    mesh = {"MESH_FILENAME": (config_file.parent / mesh).resolve()}

    errors = check("steady", config, {**STEADY, **mesh})
    errors += check("unsteady", config, {**UNSTEADY, **mesh})
    for error in errors:
        print("ERROR: " + error + ".")
    if errors:
        sys.exit(1)
    print("Interrupt test passed.")


if __name__ == "__main__":
    main()
