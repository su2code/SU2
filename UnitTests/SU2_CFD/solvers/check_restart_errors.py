#!/usr/bin/env python3
"""Run the hidden restart tests that must stop with an error (SU2_MPI::Error terminates the process)."""

import argparse
import os
import subprocess
import tempfile

SST_MISSING_EXPECTED = (
    "is missing an SST field",
    "SST: the free-stream k and omega must be positive and finite",
)

# Each hidden test tag, whether it needs an AD build, and the text its error message must contain.
CASES = (
    ("SstRestartMissingFieldZeroVelocity", False, SST_MISSING_EXPECTED),
    ("SstRestartMissingOmegaZeroVelocity", False, SST_MISSING_EXPECTED),
    ("SstRestartMissingTkeZeroVelocity", False, SST_MISSING_EXPECTED),
    ("SstRestartMissingFieldNonFiniteOmega", False, SST_MISSING_EXPECTED),
    (
        "ContAdjSaRestartMissingField",
        False,
        ("Missing Nu_Tilde in", "continuous adjoint"),
    ),
    (
        "ContAdjFrozenViscRestartMissingField",
        False,
        ("Missing Nu_Tilde in", "continuous adjoint"),
    ),
    (
        "ContAdjSstRestartMissingField",
        False,
        ("Missing Turb_Kin_Energy in", "continuous adjoint"),
    ),
    (
        "ContAdjSaRestartConversion",
        False,
        ("Missing Nu_Tilde in", "continuous adjoint"),
    ),
    (
        "DiscAdjSaRestartMissingField",
        True,
        ("Missing Nu_Tilde in", "discrete adjoint"),
    ),
    (
        "DiscAdjSstRestartMissingField",
        True,
        ("Missing Turb_Kin_Energy in", "discrete adjoint"),
    ),
    (
        "DiscAdjSstRestartMissingOmega",
        True,
        ("Missing Omega in", "discrete adjoint"),
    ),
    (
        "DiscAdjFrozenViscRestartMissingField",
        True,
        ("Missing Nu_Tilde in", "discrete adjoint"),
    ),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("test_driver")
    parser.add_argument(
        "--require-ad",
        action="store_true",
        help="Fail instead of skipping if discrete adjoint tests report missing AD support",
    )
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
        missing = [text for text in expected if text not in result.stdout]
        if result.returncode == 0 or missing:
            if (
                result.returncode != 0
                and needs_ad
                and not args.require_ad
                and "requires AD support" in result.stdout
            ):
                print("SKIP: " + tag + " needs an AD build", flush=True)
                continue
            raise RuntimeError(
                "Restart check "
                + tag
                + " did not stop with the expected error:\n"
                + result.stdout
            )
        print("PASS: " + tag + " stops with: " + ", ".join(expected), flush=True)


if __name__ == "__main__":
    main()
