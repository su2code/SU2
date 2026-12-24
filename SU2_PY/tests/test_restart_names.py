#!/usr/bin/env python3

import os
import sys
import tempfile
import unittest
from pathlib import Path

# SU2.run needs SU2_RUN at import, no solver is run here
os.environ.setdefault("SU2_RUN", str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

import SU2  # noqa: E402


class RestartNameTests(unittest.TestCase):
    """SU2_CFD ignores a .dat or .csv at the end of solution and restart names"""

    # name in the config, name of the file without extension
    NAMES = (
        ("flow", "flow"),
        ("flow.dat", "flow"),
        ("flow.csv", "flow"),
        ("flow_M0.8", "flow_M0.8"),
        ("flow_M0.8.dat", "flow_M0.8"),
    )

    OUTPUTS = (("RESTART", ".dat"), ("RESTART_ASCII", ".csv"))

    def setUp(self):
        self.addCleanup(os.chdir, os.getcwd())

    def for_each_name(self, check):
        for output, extension in self.OUTPUTS:
            for name, stem in self.NAMES:
                config = SU2.io.Config(
                    {
                        "OUTPUT_FILES": [output],
                        "OBJECTIVE_FUNCTION": "DRAG",
                        "MESH_FILENAME": "mesh.su2",
                        "NZONES": 1,
                        "RESTART_SOL": "YES",
                        "RESTART_FILENAME": "restart_" + name,
                        "SOLUTION_FILENAME": "solution_" + name,
                        "RESTART_ADJ_FILENAME": "restart_adj_" + name,
                        "SOLUTION_ADJ_FILENAME": "solution_adj_" + name,
                    }
                )
                with self.subTest(name=name, output=output):
                    with tempfile.TemporaryDirectory() as folder:
                        os.chdir(folder)
                        try:
                            check(config, stem, extension)
                        finally:
                            os.chdir(Path(__file__).parent)

    def test_restart_becomes_solution(self):
        def check(config, stem, extension):
            state = SU2.io.State()

            config.MATH_PROBLEM = "DIRECT"
            Path("solution_" + stem + extension).write_text("old")
            Path("restart_" + stem + extension).write_text("new")
            SU2.io.restart2solution(config, state)
            self.assertEqual(state.FILES.DIRECT, "solution_" + stem + extension)
            self.assertEqual(Path(state.FILES.DIRECT).read_text(), "new")

            config.MATH_PROBLEM = "DISCRETE_ADJOINT"
            Path("restart_adj_" + stem + "_cd" + extension).write_text("new")
            SU2.io.restart2solution(config, state)
            adjoint = "solution_adj_" + stem + "_cd" + extension
            self.assertEqual(state.FILES.ADJOINT_DRAG, adjoint)
            self.assertEqual(Path(adjoint).read_text(), "new")

        self.for_each_name(check)

    def test_state_finds_solutions(self):
        def check(config, stem, extension):
            direct = "solution_" + stem + extension
            adjoint = "solution_adj_" + stem + "_cd" + extension
            Path(direct).touch()
            Path(adjoint).touch()
            state = SU2.io.State()
            state.find_files(config)
            self.assertEqual(state.FILES.get("DIRECT"), direct)
            self.assertEqual(state.FILES.get("ADJOINT_DRAG"), adjoint)

        self.for_each_name(check)

    def test_unsteady_restart_files(self):
        for binary, extension in (("YES", ".dat"), ("NO", ".csv"), (None, ".dat")):
            for name, stem in self.NAMES:
                config = SU2.io.Config({"RESTART_FILENAME": name, "RESTART_ITER": 10})
                if binary:
                    config.READ_BINARY_RESTART = binary
                with self.subTest(name=name, binary=binary):
                    last = stem + "_00009" + extension
                    before = stem + "_00008" + extension
                    config.TIME_MARCHING = "DUAL_TIME_STEPPING-1ST_ORDER"
                    self.assertEqual(SU2.io.unsteady_restart_files(config), [last])
                    config.TIME_MARCHING = "DUAL_TIME_STEPPING-2ND_ORDER"
                    self.assertEqual(
                        SU2.io.unsteady_restart_files(config), [last, before]
                    )


if __name__ == "__main__":
    unittest.main()
