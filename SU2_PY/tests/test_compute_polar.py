#!/usr/bin/env python3

import os
import shutil
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

# SU2.run needs SU2_RUN at import, no solver is run here
os.environ.setdefault("SU2_RUN", str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

import compute_polar  # noqa: E402

ROOT = Path(__file__).parents[2]


class ComputePolarTests(unittest.TestCase):
    def sweep(self, options, extension, solution="solution_flow"):
        """sweep of the QuickStart case, returns the angles given to the solver"""
        angles = []

        def func(name, config, state):
            if not angles or angles[-1] != config.AOA:
                angles.append(config.AOA)
            if config.RESTART_SOL == "YES":
                self.assertTrue(os.path.isfile(state.FILES.DIRECT))
            os.makedirs("DIRECT", exist_ok=True)
            Path("DIRECT/history_direct.dat").touch()
            Path("solution_flow" + extension).touch()
            return 0.0

        self.addCleanup(os.chdir, os.getcwd())
        with tempfile.TemporaryDirectory() as folder:
            os.chdir(folder)
            shutil.copy(ROOT / "TestCases/polar/naca0012/polarCtrl.in", folder)
            config = (ROOT / "QuickStart/inv_NACA0012.cfg").read_text()
            config = config.replace("OUTPUT_FILES= (RESTART,", options)
            config = config.replace(
                "\nSOLUTION_FILENAME= solution_flow", "\nSOLUTION_FILENAME= " + solution
            )
            self.assertIn("\nSOLUTION_FILENAME= " + solution + "\n", config)
            Path("inv_NACA0012.cfg").write_text(config)
            Path("mesh_NACA0012_inv.su2").touch()
            argv = ["compute_polar.py", "-n", "1"]
            with unittest.mock.patch.object(sys, "argv", argv):
                with unittest.mock.patch("SU2.eval.func", func):
                    compute_polar.main()
                    first_sweep = list(angles)
                    # the second sweep continues from the folders of the first
                    compute_polar.main()
            os.chdir(ROOT)
        self.assertEqual(angles[len(first_sweep) :], first_sweep)
        return first_sweep

    def test_default_restart_format(self):
        self.assertEqual(
            self.sweep("OUTPUT_FILES= (RESTART,", ".dat"), [0.0, 2.0, 4.0, 6.0, 8.0]
        )

    def test_ascii_restart_format(self):
        self.assertEqual(
            self.sweep(
                "READ_BINARY_RESTART= NO\nOUTPUT_FILES= (RESTART_ASCII,", ".csv"
            ),
            [0.0, 2.0, 4.0, 6.0, 8.0],
        )

    def test_solution_name_with_extension(self):
        self.assertEqual(
            self.sweep("OUTPUT_FILES= (RESTART,", ".dat", "solution_flow.dat"),
            [0.0, 2.0, 4.0, 6.0, 8.0],
        )


if __name__ == "__main__":
    unittest.main()
