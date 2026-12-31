#!/usr/bin/env python3

## \file run_paraview_hdf.py
#  \brief Regression driver for the PARAVIEW_HDF time series output.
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

import argparse
import ctypes
import ctypes.util
import os
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np


class HDF5Reader:
    """Reads datasets of an HDF5 file with the HDF5 library of the system."""

    LIBRARIES = ["hdf5_openmpi_hl", "hdf5_mpich_hl", "hdf5_serial_hl", "hdf5_hl"]

    def __init__(self, filename):
        found = [ctypes.util.find_library(name) for name in self.LIBRARIES]
        found = [name for name in found if name]
        if not found:
            raise SystemExit("run_paraview_hdf: error: no HDF5 library found")
        self.lib = ctypes.CDLL(found[0])

        hid_t, name_t, pointer = ctypes.c_int64, ctypes.c_char_p, ctypes.c_void_p
        self.lib.H5Fopen.restype = hid_t
        self.lib.H5Fopen.argtypes = [name_t, ctypes.c_uint, hid_t]
        self.lib.H5Fclose.argtypes = [hid_t]
        self.lib.H5LTget_dataset_ndims.argtypes = [hid_t, name_t, pointer]
        self.lib.H5LTget_dataset_info.argtypes = [hid_t, name_t] + 3 * [pointer]
        self.lib.H5LTread_dataset_double.argtypes = [hid_t, name_t, pointer]
        self.lib.H5LTget_attribute_double.argtypes = [hid_t, name_t, name_t, pointer]

        self.file = self.lib.H5Fopen(str(filename).encode(), 0, 0)
        self.check(self.file, filename)

    @staticmethod
    def check(status, name):
        if status < 0:
            raise SystemExit("run_paraview_hdf: error: cannot read {}".format(name))

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.lib.H5Fclose(self.file)

    def dataset(self, name):
        n_dim = ctypes.c_int()
        path = name.encode()
        self.check(
            self.lib.H5LTget_dataset_ndims(self.file, path, ctypes.byref(n_dim)), name
        )
        dims = (ctypes.c_uint64 * n_dim.value)()
        self.check(
            self.lib.H5LTget_dataset_info(self.file, path, dims, None, None), name
        )
        data = np.empty(tuple(dims), dtype=np.float64)
        self.check(
            self.lib.H5LTread_dataset_double(self.file, path, data.ctypes.data), name
        )
        return data

    def attribute(self, group, name):
        value = ctypes.c_double()
        self.check(
            self.lib.H5LTget_attribute_double(
                self.file, group.encode(), name.encode(), ctypes.byref(value)
            ),
            name,
        )
        return value.value


def read_vtu(filename):
    """Read the arrays of a .vtu file written by SU2, the one without name holds the points."""
    content = Path(filename).read_bytes()
    marker = b'<AppendedData encoding="raw">'
    header, data = content.split(marker, 1)
    data = data[data.index(b"_") + 1 :]
    types = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "UInt8": "u1"}

    arrays = {}
    for line in re.findall(r"<DataArray [^>]*>", header.decode()):
        entry = dict(re.findall(r'(\w+)=\s*"([^"]*)"', line))
        start = int(entry["offset"])
        size = int(np.frombuffer(data, "<u8", 1, start)[0])
        dtype = np.dtype(types[entry["type"]])
        array = np.frombuffer(data, dtype, size // dtype.itemsize, start + 8)
        n_components = int(entry["NumberOfComponents"])
        arrays[entry["Name"]] = (
            array.reshape(-1, n_components) if n_components > 1 else array
        )
    return arrays


def run_su2(config, options, ranks, directory):
    """Run SU2_CFD in the given directory with some options of the config replaced."""
    for key, value in options.items():
        config, count = re.subn(
            r"(?m)^{}=.*$".format(key), lambda _: "{}= {}".format(key, value), config
        )
        if count != 1:
            raise SystemExit("run_paraview_hdf: error: {} not in config".format(key))
    Path(directory, "run.cfg").write_text(config)

    command = ["mpirun", "-n", str(ranks), "SU2_CFD", "run.cfg"]
    if os.geteuid() == 0:
        command.insert(1, "--allow-run-as-root")
    result = subprocess.run(
        command,
        cwd=directory,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    if result.returncode != 0:
        print(result.stdout)
        raise SystemExit("run_paraview_hdf: error: SU2_CFD failed")


def count_steps(directory, master):
    """Number of time steps listed in a master file."""
    with HDF5Reader(Path(directory, master)) as series:
        return int(series.attribute("/VTKHDF/Steps", "NSteps"))


def compare(directory, master="flow.vtkhdf"):
    """Compare all time steps of the series with the .vtu files."""
    n_different = 0
    with HDF5Reader(Path(directory, master)) as series:
        n_steps = int(series.attribute("/VTKHDF/Steps", "NSteps"))
        times = series.dataset("/VTKHDF/Steps/Values")[:n_steps]
        iterations = series.dataset("/SU2/TimeIter")[:n_steps].astype(int)
        points = series.dataset("/VTKHDF/Points")
        n_points = len(points)
        mesh = {
            name.lower(): series.dataset("/VTKHDF/" + name)
            for name in ["Connectivity", "Offsets", "Types"]
        }
        fields = {}

        for step, iteration in enumerate(iterations):
            arrays = read_vtu(Path(directory, "flow_{:05d}.vtu".format(iteration)))
            # The series stores the points in double precision, the .vtu files in the precision of the fields.
            expected = {"points": arrays.pop("")}
            actual = {"points": points.astype(expected["points"].dtype)}

            # The order of the cells depends on the number of ranks, the first run wrote the mesh.
            cells = {name: arrays.pop(name) for name in mesh}
            if step == 0:
                expected.update(cells)
                actual.update(mesh)
                actual["offsets"] = mesh["offsets"][1:]

            for name, array in arrays.items():
                if name not in fields:
                    fields[name] = series.dataset("/VTKHDF/PointData/" + name)
                expected[name] = array
                actual[name] = fields[name][step * n_points : (step + 1) * n_points]

            for name in expected:
                if not np.array_equal(expected[name], actual[name]):
                    print("Time step {}: {} is different".format(iteration, name))
                    n_different += 1

    print("Time steps {} at times {}".format(iterations.tolist(), times.tolist()))
    print("Compared {} fields of {} points".format(len(fields), n_points))
    return n_steps, iterations[-1], times[-1], len(fields), n_different


def main():
    parser = argparse.ArgumentParser(
        description="Write a PARAVIEW_HDF series, continue it and compare it with .vtu files."
    )
    parser.add_argument("config", help="SU2 config of the first run")
    args = parser.parse_args()

    config_file = Path(args.config).resolve()
    config = config_file.read_text()
    mesh = re.search(r"(?m)^MESH_FILENAME=\s*(\S+)", config).group(1)
    options = {"MESH_FILENAME": (config_file.parent / mesh).resolve()}

    with tempfile.TemporaryDirectory() as directory:
        # The first run writes the iterations 0, 2, 4 and 5, the second one continues from iteration 4.
        run_su2(config, options, 2, directory)
        options.update({"RESTART_SOL": "YES", "RESTART_ITER": 4, "TIME_ITER": 9})
        run_su2(config, options, 1, directory)
        results = compare(directory)

        # Restarts with other fields start a new series, the old master files keep the steps before the restart.
        volume_output = re.search(r"(?m)^VOLUME_OUTPUT=\s*(.*)$", config).group(1)
        options.update({"VOLUME_OUTPUT": "( COORDINATES, SOLUTION )", "TIME_ITER": 7})
        run_su2(config, options, 1, directory)
        options.update({"VOLUME_OUTPUT": volume_output, "TIME_ITER": 9})
        run_su2(config, options, 2, directory)

        before = compare(directory, "flow_before_4.vtkhdf")
        results += (
            before[0],
            before[4],
            count_steps(directory, "flow_before_4_1.vtkhdf"),
        )
        results += compare(directory)[::4]

    print(
        "\n------------------------------ Begin Solver -----------------------------\n"
    )
    print(
        "| 0 | {} | {} | {:.6e} | {} | {} | {} | {} | {} | {} | {} |".format(*results)
    )


if __name__ == "__main__":
    main()
