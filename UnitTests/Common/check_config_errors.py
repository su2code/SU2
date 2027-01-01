#!/usr/bin/env python3
"""Run the hidden CConfig tests that must stop with an error (SU2_MPI::Error terminates the process)."""

import argparse
import subprocess

# Each hidden test tag, with the text its error message has to contain.
CASES = (
    ("HeatSourceRemoved", "HEAT_SOURCE options were removed"),
    ("HeatSourceRemovedRadiation", "HEAT_SOURCE options were removed"),
    (
        "OutletBackflowNegativeTemperature",
        "needs a positive (or zero: average of the outgoing flow) total temperature",
    ),
    (
        "NemoNavierStokesDiscreteAdjoint",
        "The discrete adjoint is not available for this solver",
    ),
    (
        "TurbConversionSpecies",
        "RESTART_TURB_CONVERSION is not available with species transport",
    ),
    (
        "TurbConversionDeform",
        "RESTART_TURB_CONVERSION is not available with DEFORM_MESH",
    ),
    (
        "TurbConversionRough",
        "RESTART_TURB_CONVERSION is not available with SA and WALL_ROUGHNESS",
    ),
    ("HeatTransferWallRadiation", "MARKER_HEATTRANSFER is not implemented for"),
    ("HeatTransferWallWeaklyCoupledHeat", "MARKER_HEATTRANSFER is not implemented for"),
    (
        "HeatTransferWallPressureBased",
        "PRESSURE_BASED does not support MARKER_HEATTRANSFER",
    ),
    ("CanteraFlameFront", "FLAME_FRONT is not available"),
    ("CanteraSparkNoEnergy", "requires INC_ENERGY_EQUATION= YES"),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("test_driver")
    parser.add_argument(
        "--launcher",
        nargs=argparse.REMAINDER,
        default=[],
        help="Optional MPI launcher and arguments, for example mpiexec -n 2",
    )
    args = parser.parse_args()
    for tag, expected in CASES:
        command = args.launcher + [args.test_driver, "[." + tag + "]"]
        result = subprocess.run(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=30,
            check=False,
        )
        if result.returncode == 0 or expected not in result.stdout:
            # A non AD SU2_CFD build rejects DISCRETE_ADJOINT before the solver check.
            if (
                tag == "NemoNavierStokesDiscreteAdjoint"
                and "requires AD support" in result.stdout
            ):
                print("SKIP: " + tag + " needs an AD build", flush=True)
                continue
            raise RuntimeError(
                "Config check "
                + tag
                + " did not stop with the expected error:\n"
                + result.stdout
            )
        print("PASS: " + tag + " stops with: " + expected, flush=True)


if __name__ == "__main__":
    main()
