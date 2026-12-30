#!/usr/bin/env python3
"""Run the hidden volume region tests that must stop with an error (SU2_MPI::Error terminates the process)."""

import argparse
import os
import subprocess
import tempfile

# Each hidden test tag, and the text its error message must contain.
CASES = (
    ("NoFile", "require VOLUME_REGIONS_FILENAME"),
    ("FileNotFound", "Unable to open the volume regions file not_a_file.txt"),
    ("UnknownName", "Region wake used by a is not defined in"),
    ("RepeatedName", "Region core is defined more than once"),
    ("Empty", "Region core has no points"),
    ("InvalidIndex", "Expected an integer smaller than 60 but found '60'"),
    ("NegativeIndex", "Expected an integer smaller than 60 but found '-1'"),
    ("NotInteger", "Expected an integer smaller than 60 but found '1.5'"),
    ("MissingPoints", "Unexpected end of the volume regions file"),
    ("ExtraPoints", "Expected REGION_TAG but found '2'"),
    ("ZeroVolume", "The volume of the regions used by a is zero"),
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
    driver = os.path.abspath(args.test_driver)

    for tag, expected in CASES:
        command = args.launcher + [driver, "[.VolumeRegions" + tag + "]"]
        with tempfile.TemporaryDirectory(prefix="su2_volume_regions_") as tmpdir:
            result = subprocess.run(
                command,
                cwd=tmpdir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=30,
                check=False,
            )
        if result.returncode == 0 or expected not in result.stdout:
            raise RuntimeError(
                "Volume regions check "
                + tag
                + " did not stop with the expected error:\n"
                + result.stdout
            )
        print("PASS: " + tag + " stops with: " + expected, flush=True)


if __name__ == "__main__":
    main()
