#!/usr/bin/env python3

import os
import sys
import tempfile
import unittest
from pathlib import Path

SU2_PY_DIR = Path(__file__).resolve().parents[1]
if str(SU2_PY_DIR) not in sys.path:
    sys.path.insert(0, str(SU2_PY_DIR))
os.environ.setdefault("SU2_RUN", str(SU2_PY_DIR))

from SU2.io.config import Config
from SU2.io.data import append_nestdict, flatten_list, load_pickle, save_pickle
from SU2.io.state import State_Factory as State
from SU2.io.tools import (
    add_suffix,
    expand_multipoint,
    expand_time,
    expand_zones,
    get_adjointSuffix,
    get_constraintSign,
    get_dvID,
    get_dvKind,
    get_extension,
    get_objectiveSign,
    get_specialCases,
    next_folder,
    read_aerodynamics,
    read_gradients,
    read_history,
    read_plot,
)


class Su2IoToolsStateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_read_gradients_applies_scale_and_stops_on_blank(self):
        grad_file = self.root / "of_grad.dat"
        grad_file.write_text("HEADER\n1.5\n-2.0\n\n99.0\n", encoding="utf-8")

        vals = read_gradients(str(grad_file), scale=2.0)
        self.assertEqual(vals, [3.0, -4.0])

    def test_read_plot_history_and_aerodynamics_steady(self):
        hist = self.root / "history.csv"
        hist.write_text(
            'TITLE = "SU2"\n'
            "VARIABLES = \\\n"
            '"Inner_Iter", "CD", "CL", "CMz"\n'
            'ZONE T= "Convergence"\n'
            "0, 0.050, 0.20, 0.01\n"
            "1, 0.042, 0.25, 0.02\n",
            encoding="utf-8",
        )

        plot = read_plot(str(hist))
        self.assertEqual(plot["Inner_Iter"], [0.0, 1.0])
        self.assertEqual(plot["CD"], [0.050, 0.042])

        history = read_history(str(hist))
        self.assertIn("DRAG", history)
        self.assertIn("LIFT", history)
        self.assertEqual(history["DRAG"], [0.050, 0.042])

        aero = read_aerodynamics(str(hist))
        self.assertAlmostEqual(aero["DRAG"], 0.042)
        self.assertAlmostEqual(aero["LIFT"], 0.25)
        self.assertAlmostEqual(aero["MOMENT_Z"], 0.02)

    def test_read_plot_rejects_multiple_zones(self):
        hist = self.root / "multi.dat"
        hist.write_text(
            '"Inner_Iter", "CD"\nZONE T="Z0"\n0, 0.1\nZONE T="Z1"\n1, 0.2\n',
            encoding="utf-8",
        )
        with self.assertRaises(IOError):
            read_plot(str(hist))

    def test_read_aerodynamics_time_marching_uses_tavg(self):
        hist = self.root / "unsteady.csv"
        hist.write_text(
            '"Time_Iter", "CD", "tavg[CD]"\n' "0, 0.05, 0.05\n" "1, 0.03, 0.04\n",
            encoding="utf-8",
        )
        aero = read_aerodynamics(str(hist), special_cases=["TIME_MARCHING"])
        self.assertAlmostEqual(aero["DRAG"], 0.04)

    def test_objective_and_constraint_signs(self):
        self.assertEqual(get_objectiveSign("LIFT"), -1.0)
        self.assertEqual(get_objectiveSign("EFFICIENCY"), -1.0)
        self.assertEqual(get_objectiveSign("DRAG"), 1.0)

        self.assertEqual(get_constraintSign(">"), -1.0)
        self.assertEqual(get_constraintSign("<"), 1.0)
        with self.assertRaises(AssertionError):
            get_constraintSign("=")

    def test_suffix_extension_and_dv_mapping(self):
        self.assertEqual(get_adjointSuffix("DRAG"), "cd")
        self.assertEqual(get_adjointSuffix("LIFT"), "cl")
        self.assertEqual(add_suffix("solution_flow.dat", "cd"), "solution_flow_cd.dat")
        self.assertEqual(add_suffix("restart", "00010"), "restart_00010")

        self.assertEqual(get_extension("PARAVIEW"), ".csv")
        self.assertEqual(get_extension("TECPLOT"), ".dat")
        self.assertEqual(get_extension("TECPLOT_BINARY"), ".szplt")
        self.assertEqual(get_extension("CSV"), ".csv")
        with self.assertRaises(Exception):
            get_extension("UNKNOWN_FORMAT")

        self.assertEqual(get_dvKind(30), "HICKS_HENNE")
        self.assertEqual(get_dvID("HICKS_HENNE"), 30)

    def test_expand_helpers_and_special_cases(self):
        cfg = Config(
            {
                "TIME_DOMAIN": "YES",
                "TIME_MARCHING": "DUAL_TIME_STEPPING-2ND_ORDER",
                "UNST_ADJOINT_ITER": 3,
                "HISTORY_OUTPUT": ["ITER"],
                "MULTIPOINT_WEIGHT": "(0.5, 0.5)",
                "NZONES": 2,
                "OPT_OBJECTIVE": {"DRAG": {"SCALE": 1.0}},
                "CONFIG_LIST": ["zone0.cfg", "zone1.cfg"],
            }
        )
        cases = get_specialCases(cfg)
        self.assertEqual(cases, ["TIME_MARCHING"])

        rot_cfg = Config({"GRID_MOVEMENT_KIND": "ROTATING_FRAME"})
        self.assertIn("ROTATING_FRAME", get_specialCases(rot_cfg))

        time_names = expand_time("restart_adj.dat", cfg)
        self.assertEqual(
            time_names,
            ["restart_adj_00000.dat", "restart_adj_00001.dat", "restart_adj_00002.dat"],
        )

        zone_names = expand_zones("flow.dat", cfg)
        self.assertEqual(zone_names, ["flow_0.dat", "flow_1.dat"])

        mp_cfg = Config(
            {
                "MULTIPOINT_WEIGHT": "(0.5, 0.5)",
                "OPT_OBJECTIVE": {"MULTIPOINT_DRAG": {"SCALE": 1.0}},
            }
        )
        mp_names = expand_multipoint("solution.dat", mp_cfg)
        self.assertEqual(mp_names, ["solution_point0.dat", "solution_point1.dat"])

    def test_next_folder_increments_existing(self):
        (self.root / "DESIGNS").mkdir()
        (self.root / "DESIGNS" / "DSN_001").mkdir()
        (self.root / "DESIGNS" / "DSN_002").mkdir()

        cwd = os.getcwd()
        try:
            os.chdir(self.root)
            nxt = next_folder(os.path.join("DESIGNS", "DSN_*"))
            self.assertEqual(nxt, os.path.join("DESIGNS", "DSN_003"))
        finally:
            os.chdir(cwd)

    def test_state_update_design_vector_and_find_files(self):
        mesh = self.root / "airfoil.su2"
        sol = self.root / "solution_flow.dat"
        mesh.write_text("NDIME= 2\n", encoding="utf-8")
        sol.write_text("RESTART\n", encoding="utf-8")

        cfg = Config(
            {
                "MESH_FILENAME": str(mesh),
                "SOLUTION_FILENAME": str(sol),
                "SOLUTION_ADJ_FILENAME": str(self.root / "solution_adj.dat"),
                "RESTART_FILENAME": str(self.root / "restart_flow.dat"),
                "RESTART_SOL": "NO",
                "TIME_DOMAIN": "NO",
                "TIME_ITER": 1,
                "UNST_ADJOINT_ITER": 1,
                "ITER_AVERAGE_OBJ": 0,
                "NZONES": 1,
                "OPT_OBJECTIVE": {"DRAG": {"SCALE": 1.0}},
                "DV_VALUE_NEW": [0.1, -0.2],
            }
        )

        state1 = State(cfg)
        self.assertEqual(state1.design_vector(), [])
        self.assertEqual(state1.FILES["MESH"], str(mesh))

        state2 = State()
        state2.FUNCTIONS["DRAG"] = 0.042
        state2.VARIABLES["DV_VALUE_NEW"] = [0.2, -0.1]
        state1.update(state2)
        self.assertAlmostEqual(state1.FUNCTIONS["DRAG"], 0.042)
        self.assertEqual(state1.design_vector(), [0.2, -0.1])

        pull, link = state1.pullnlink(cfg)
        self.assertEqual(pull, [])
        self.assertIn(str(mesh), link)

    def test_data_pickle_flatten_and_append_nestdict(self):
        pkl = self.root / "data.pkl"
        payload = {"a": [1, 2, 3], "b": {"x": 4.5}}
        save_pickle(str(pkl), payload)
        loaded = load_pickle(str(pkl))
        self.assertEqual(loaded, payload)

        self.assertEqual(flatten_list([[1, 2], [3], []]), [1, 2, 3])

        base = {"a": [1], "nested": {"k": [10]}}
        append_nestdict(base, {"a": 2, "nested": {"k": 20}, "new": 99})
        self.assertEqual(base["a"], [1, 2])
        self.assertEqual(base["nested"]["k"], [10, 20])
        self.assertEqual(base["new"], [99])


if __name__ == "__main__":
    unittest.main()
