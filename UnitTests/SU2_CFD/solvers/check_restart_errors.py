#!/usr/bin/env python3
"""Run the hidden restart tests that must stop with an error (SU2_MPI::Error terminates the process)."""

import argparse
import os
import subprocess
import tempfile

# Each hidden test tag, whether it needs an AD build, and the text its error message must contain.
CASES = (
    (
        "SstRestartMissingFieldZeroVelocity",
        False,
        "SST: the free-stream k and omega must be positive and finite",
    ),
    (
        "SstRestartMissingOmegaZeroVelocity",
        False,
        "SST: the free-stream k and omega must be positive and finite",
    ),
    (
        "SstRestartMissingTkeZeroVelocity",
        False,
        "SST: the free-stream k and omega must be positive and finite",
    ),
    (
        "SstRestartMissingFieldNonFiniteOmega",
        False,
        "SST: the free-stream k and omega must be positive and finite",
    ),
    (
        "DiscAdjSaRestartMissingField",
        True,
        "Missing Nu_Tilde in",
    ),
    (
        "DiscAdjSstRestartMissingField",
        True,
        "Missing Turb_Kin_Energy in",
    ),
    (
        "DiscAdjSstRestartMissingOmega",
        True,
        "Missing Omega in",
    ),
    (
        "DiscAdjFrozenViscRestartMissingField",
        True,
        "Missing Nu_Tilde in",
    ),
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

    for tag, needs_ad, expected in CASES:
        command = args.launcher + [driver, "[." + tag + "]"]
        with tempfile.TemporaryDirectory(prefix="su2_restart_err_") as tmpdir:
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
            if needs_ad and "requires AD support" in result.stdout:
                print("SKIP: " + tag + " needs an AD build", flush=True)
                continue
            raise RuntimeError(
                "Restart check "
                + tag
                + " did not stop with the expected error:\n"
                + result.stdout
            )
        if needs_ad and "discrete adjoint" not in result.stdout:
            raise RuntimeError(
                "Restart check "
                + tag
                + " did not mention discrete adjoint in its error:\n"
                + result.stdout
            )
        print("PASS: " + tag + " stops with: " + expected, flush=True)


if __name__ == "__main__":
    main()
