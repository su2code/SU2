#!/usr/bin/env python3

## \file generate_mesh.py
#  \brief Writes the structured 2D channel mesh of the Cantera discrete adjoint gradient
#         validation case (h2_channel.cfg): heated wall at y=0, symmetry plane at y=H.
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
import math


def write_mesh(filename, length, height, nx, ny, stretching):
    # Points clustered towards the wall (y=0) with a tanh distribution.
    xs = [length * i / nx for i in range(nx + 1)]
    ys = [
        height * (1.0 - math.tanh(stretching * (1.0 - j / ny)) / math.tanh(stretching))
        for j in range(ny + 1)
    ]

    def point(i, j):
        return j * (nx + 1) + i

    with open(filename, "w") as f:
        f.write("NDIME= 2\n")
        f.write("NELEM= {}\n".format(nx * ny))
        elem = 0
        for j in range(ny):
            for i in range(nx):
                # VTK quadrilateral (9), counter-clockwise.
                f.write(
                    "9 {} {} {} {} {}\n".format(
                        point(i, j), point(i + 1, j), point(i + 1, j + 1), point(i, j + 1), elem
                    )
                )
                elem += 1
        f.write("NPOIN= {}\n".format((nx + 1) * (ny + 1)))
        for j in range(ny + 1):
            for i in range(nx + 1):
                f.write("{:.15e} {:.15e} {}\n".format(xs[i], ys[j], point(i, j)))
        markers = {
            "inlet": [(point(0, j + 1), point(0, j)) for j in range(ny)],
            "outlet": [(point(nx, j), point(nx, j + 1)) for j in range(ny)],
            "wall": [(point(i, 0), point(i + 1, 0)) for i in range(nx)],
            "symmetry": [(point(i + 1, ny), point(i, ny)) for i in range(nx)],
        }
        f.write("NMARK= {}\n".format(len(markers)))
        for tag, lines in markers.items():
            f.write("MARKER_TAG= {}\n".format(tag))
            f.write("MARKER_ELEMS= {}\n".format(len(lines)))
            for a, b in lines:
                # VTK line (3).
                f.write("3 {} {}\n".format(a, b))
    return ys[1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="h2_channel.su2")
    parser.add_argument("--length", type=float, default=0.01, help="channel length [m]")
    parser.add_argument("--height", type=float, default=0.002, help="channel (half) height [m]")
    parser.add_argument("--nx", type=int, default=60)
    parser.add_argument("--ny", type=int, default=30)
    parser.add_argument("--stretching", type=float, default=2.0)
    args = parser.parse_args()
    first = write_mesh(args.output, args.length, args.height, args.nx, args.ny, args.stretching)
    print(
        "Wrote {} ({} x {} cells, first cell height {:.3e} m).".format(
            args.output, args.nx, args.ny, first
        )
    )
