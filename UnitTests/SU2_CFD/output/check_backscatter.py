"""Check first-sample stochastic stresses against the fields used by the flow solver."""

import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def check(solver, timescale, field):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        (path / "box.cfg").write_text(
            f"""SOLVER= INC_RANS
KIND_TURB_MODEL= SA
HYBRID_RANSLES= SA_DDES
STOCHASTIC_BACKSCATTER= YES
SBS_TIMESCALE_COEFF= {timescale}
SBS_FD_LOWER_THRESHOLD= 0
SBS_MAX_ITER_SMOOTH= 0
INC_VELOCITY_INIT= (44, 0, 0)
INC_NONDIM= DIMENSIONAL
VISCOSITY_MODEL= CONSTANT_VISCOSITY
MU_CONSTANT= 1.82E-5
TIME_DOMAIN= YES
TIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER
TIME_STEP= 2.82E-6
INNER_ITER= 2
TIME_ITER= 1
MESH_FORMAT= BOX
MESH_BOX_SIZE= (7, 7, 7)
MARKER_HEATFLUX= (y_minus, 0, y_plus, 0)
MARKER_SYM= (z_minus, z_plus)
INC_INLET_TYPE= VELOCITY_INLET
INC_OUTLET_TYPE= PRESSURE_OUTLET
MARKER_INLET= (x_minus, 298, 44, 1, 0, 0)
MARKER_OUTLET= (x_plus, 500)
CONV_NUM_METHOD_FLOW= LD2
OUTPUT_FILES= RESTART_ASCII
RESTART_FILENAME= restart_flow
WRT_RESTART_COMPACT= NO
VOLUME_OUTPUT= (SOLUTION, PRIMITIVE, LES_SENSOR, DES_LENGTHSCALE, BACKSCATTER, TIME_AVERAGE)
"""
        )
        subprocess.run([solver, "box.cfg"], cwd=path, check=True)
        with (path / "restart_flow_00000.csv").open() as data:
            nonzero = False
            for row in csv.DictReader(data):
                if float(row["LES_Sensor"]) <= 0:
                    continue
                nu_t = float(row["Eddy_Viscosity"]) / float(row["Density"])
                scale = (nu_t / max(float(row["DES_LengthScale"]), 1e-10)) ** 2
                for component, axis, sign in (
                    ("XY", "z", 1),
                    ("XZ", "y", -1),
                    ("YZ", "x", 1),
                ):
                    expected = sign * scale * float(row[field + axis])
                    actual = float(row["StochasticReynoldsStress_" + component])
                    nonzero |= expected != 0
                    if not math.isclose(actual, expected, rel_tol=1e-5):
                        raise AssertionError(
                            (timescale, row["PointID"], component, actual, expected)
                        )
            if not nonzero:
                raise AssertionError("No active stochastic stress in the box")


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve()
    check(binary, 0, "StochSource_")
    check(binary, 0.05, "StochVar_")
