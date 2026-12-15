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

from SU2.io.config import Config, dump_config, read_config, write_config

BASE_CFG = """\
% Sample SU2 config
SOLVER= RANS
MATH_PROBLEM= DIRECT
MACH_NUMBER= 0.8
AOA= 2.5
INNER_ITER= 100
MARKER_EULER= ( airfoil, wing )
MARKER_FAR= ( farfield )
MARKER_MONITORING= ( airfoil )
OUTPUT_FILES= ( RESTART, PARAVIEW )
HISTORY_OUTPUT= ( ITER, RMS_RES )
MESH_FILENAME= mesh.su2
DV_KIND= HICKS_HENNE, HICKS_HENNE
DV_PARAM= ( 1, 0.5 ); ( 0, 0.25 )
DV_VALUE_NEW= 0.0, 0.0
DEFINITION_DV= ( 30, 1.0 | airfoil | 1, 0.5 ); ( 30, 2.0 | airfoil | 0, 0.25 )
OPT_OBJECTIVE= DRAG * 1.5
OPT_CONSTRAINT= ( LIFT > 0.5 ) * 2.0; ( MOMENT_Z = 0.0 )
"""


class Su2IoConfigTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def write_cfg(self, text, name="test.cfg"):
        path = self.root / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_read_config_parses_scalars_lists_and_defaults(self):
        cfg_path = self.write_cfg(BASE_CFG)
        cfg = Config(str(cfg_path))

        self.assertEqual(cfg.SOLVER, "RANS")
        self.assertAlmostEqual(cfg.MACH_NUMBER, 0.8)
        self.assertAlmostEqual(cfg.AOA, 2.5)
        self.assertEqual(cfg.INNER_ITER, 100)
        self.assertEqual(cfg.MARKER_EULER, ["airfoil", "wing"])
        self.assertEqual(cfg.MARKER_FAR, ["farfield"])
        self.assertEqual(cfg.OUTPUT_FILES, ["RESTART", "PARAVIEW"])
        self.assertEqual(cfg.HISTORY_OUTPUT, ["ITER", "RMS_RES"])
        self.assertEqual(cfg.MULTIPOINT_WEIGHT, "(1.0)")
        self.assertEqual(cfg.MULTIPOINT_MACH_NUMBER, "(0.8)")
        self.assertEqual(cfg.MULTIPOINT_AOA, "(2.5)")
        self.assertEqual(cfg.MULTIPOINT_MESH_FILENAME, "(mesh.su2)")

    def test_read_config_parses_definition_dv_and_dv_param(self):
        cfg_path = self.write_cfg(BASE_CFG)
        cfg = read_config(str(cfg_path))

        self.assertEqual(cfg["DV_KIND"], ["HICKS_HENNE", "HICKS_HENNE"])
        self.assertEqual(cfg["DV_VALUE_NEW"], [0.0, 0.0])
        self.assertEqual(cfg["DV_PARAM"]["SIZE"], [1, 1])
        self.assertEqual(cfg["DV_PARAM"]["PARAM"], [[1.0, 0.5], [0.0, 0.25]])

        def_dv = cfg["DEFINITION_DV"]
        self.assertEqual(def_dv["KIND"], ["HICKS_HENNE", "HICKS_HENNE"])
        self.assertEqual(def_dv["SCALE"], [1.0, 2.0])
        self.assertEqual(def_dv["MARKER"], [["airfoil"], ["airfoil"]])
        self.assertEqual(def_dv["PARAM"], [[1.0, 0.5], [0.0, 0.25]])
        self.assertEqual(def_dv["SIZE"], [1, 1])

    def test_read_config_parses_ffd_control_point_sizes(self):
        ffd_cfg = """\
MESH_FILENAME= box.su2
MARKER_MONITORING= ( wing )
DV_KIND= FFD_CONTROL_POINT_2D
DV_PARAM= ( BOX1, 0, 0, 0, 0 ); ( BOX1, 1, 0, 1.0, 0.0 )
DEFINITION_DV= ( 19, 1.0 | wing | BOX1, 0, 0, 0, 0 ); ( 19, 1.0 | wing | BOX1, 1, 0, 1.0, 0.0 )
"""
        cfg = read_config(str(self.write_cfg(ffd_cfg)))
        self.assertEqual(cfg["DV_PARAM"]["FFDTAG"], ["BOX1", "BOX1"])
        self.assertEqual(cfg["DV_PARAM"]["SIZE"], [2, 1])
        self.assertEqual(cfg["DEFINITION_DV"]["FFDTAG"], ["BOX1", "BOX1"])
        self.assertEqual(cfg["DEFINITION_DV"]["SIZE"], [2, 1])

    def test_read_config_parses_ffd_3d_control_point_size(self):
        ffd_cfg = """\
MESH_FILENAME= wing.su2
MARKER_MONITORING= ( wing )
DV_KIND= FFD_CONTROL_POINT
DV_PARAM= ( FFD, 0, 0, 0, 0, 0, 0 )
DEFINITION_DV= ( 11, 1.0 | wing | FFD, 0, 0, 0, 0, 0, 0 )
"""
        cfg = read_config(str(self.write_cfg(ffd_cfg)))
        self.assertEqual(cfg["DV_PARAM"]["SIZE"], [3])
        self.assertEqual(cfg["DEFINITION_DV"]["SIZE"], [3])

    def test_opt_objective_and_constraints_parsing(self):
        cfg = read_config(str(self.write_cfg(BASE_CFG)))

        self.assertIn("DRAG", cfg["OPT_OBJECTIVE"])
        self.assertEqual(cfg["OPT_OBJECTIVE"]["DRAG"]["SCALE"], 1.5)
        self.assertEqual(cfg["OPT_OBJECTIVE"]["DRAG"]["OBJTYPE"], "DEFAULT")
        self.assertEqual(cfg["OPT_OBJECTIVE"]["DRAG"]["MARKER"], "airfoil")

        ineq = cfg["OPT_CONSTRAINT"]["INEQUALITY"]
        eq = cfg["OPT_CONSTRAINT"]["EQUALITY"]
        self.assertEqual(ineq["LIFT"], {"SIGN": ">", "VALUE": 0.5, "SCALE": 2.0})
        self.assertEqual(eq["MOMENT_Z"], {"SIGN": "=", "VALUE": 0.0, "SCALE": 1.0})

    def test_opt_objective_penalty_and_duplicate_rejection(self):
        penalty_cfg = """\
MESH_FILENAME= mesh.su2
MARKER_MONITORING= ( wing, flap )
OPT_OBJECTIVE= ( DRAG < 0.02 ) * 1.0; LIFT * 0.5
OPT_CONSTRAINT= NONE
"""
        cfg = read_config(str(self.write_cfg(penalty_cfg)))
        self.assertEqual(cfg["OPT_OBJECTIVE"]["DRAG"]["OBJTYPE"], "<")
        self.assertEqual(cfg["OPT_OBJECTIVE"]["DRAG"]["VALUE"], "0.02")
        self.assertEqual(cfg["OPT_OBJECTIVE"]["DRAG"]["MARKER"], "wing")
        self.assertEqual(cfg["OPT_OBJECTIVE"]["LIFT"]["MARKER"], "flap")
        self.assertEqual(len(cfg["OPT_CONSTRAINT"]["EQUALITY"]), 0)
        self.assertEqual(len(cfg["OPT_CONSTRAINT"]["INEQUALITY"]), 0)

        dup_cfg = """\
MESH_FILENAME= mesh.su2
MARKER_MONITORING= ( wing )
OPT_OBJECTIVE= DRAG; DRAG
"""
        with self.assertRaises(SystemExit):
            read_config(str(self.write_cfg(dup_cfg, "dup.cfg")))

    def test_duplicate_parameter_raises_assertion(self):
        dup_param_cfg = """\
MACH_NUMBER= 0.5
MACH_NUMBER= 0.8
"""
        with self.assertRaises(AssertionError):
            read_config(str(self.write_cfg(dup_param_cfg)))

    def test_time_domain_appends_tavg_history_fields(self):
        td_cfg = """\
TIME_DOMAIN= YES
MESH_FILENAME= mesh.su2
MARKER_MONITORING= ( airfoil )
HISTORY_OUTPUT= ( ITER, RMS_RES )
OPT_OBJECTIVE= DRAG
OPT_CONSTRAINT= ( LIFT > 0.4 )
"""
        cfg = Config(str(self.write_cfg(td_cfg)))
        self.assertIn("TAVG_AERO_COEFF", cfg.HISTORY_OUTPUT)
        self.assertIn("D_TAVG_AERO_COEFF", cfg.HISTORY_OUTPUT)

    def test_unpack_dvs_applies_scales_and_validates_length(self):
        cfg = Config(str(self.write_cfg(BASE_CFG)))
        cfg.unpack_dvs([0.1, 0.2], [0.01, -0.02])

        self.assertEqual(cfg["DV_VALUE_NEW"], [0.1, 0.4])
        self.assertEqual(cfg["DV_VALUE_OLD"], [0.01, -0.04])
        self.assertEqual(cfg["DV_KIND"], ["HICKS_HENNE", "HICKS_HENNE"])

        cfg.unpack_dvs([0.5, 0.5])
        self.assertEqual(cfg["DV_VALUE_OLD"], [0.0, 0.0])
        self.assertEqual(cfg["DV_VALUE_NEW"], [0.5, 1.0])

        with self.assertRaises(AssertionError):
            cfg.unpack_dvs([0.1])

    def test_diff_dist_and_local_files(self):
        cfg1 = Config(str(self.write_cfg(BASE_CFG, "c1.cfg")))
        cfg2 = Config(str(self.write_cfg(BASE_CFG, "c2.cfg")))

        self.assertEqual(len(cfg1.diff(cfg2)), 0)
        self.assertAlmostEqual(cfg1.dist(cfg2), 0.0)

        cfg2["DV_VALUE_NEW"] = [3.0, 4.0]
        diff = cfg1.diff(cfg2)
        self.assertEqual(diff["DV_VALUE_NEW"], [[0.0, 0.0], [3.0, 4.0]])
        self.assertAlmostEqual(cfg1.dist(cfg2), 5.0)

        cfg2["SOLVER"] = "EULER"
        self.assertGreater(cfg1.dist(cfg2), 1.0e19)

        cfg1["MESH_FILENAME"] = "/tmp/grids/naca0012.su2"
        cfg1.local_files()
        self.assertEqual(cfg1["MESH_FILENAME"], "naca0012.su2")

    def test_write_config_and_dump_config_round_trip(self):
        cfg_path = self.write_cfg(BASE_CFG)
        cfg = Config(str(cfg_path))
        cfg["MACH_NUMBER"] = 0.85
        cfg["INNER_ITER"] = 250
        cfg["MARKER_EULER"] = ["wing", "fuselage"]
        cfg["DV_VALUE_NEW"] = [0.01, -0.02]
        cfg["OUTPUT_FILES"] = ["RESTART", "SURFACE_CSV"]

        write_config(str(cfg_path), cfg)
        reloaded = Config(str(cfg_path))
        self.assertAlmostEqual(reloaded.MACH_NUMBER, 0.85)
        self.assertEqual(reloaded.INNER_ITER, 250)
        self.assertEqual(reloaded.MARKER_EULER, ["wing", "fuselage"])
        self.assertEqual(reloaded.DV_VALUE_NEW, [0.01, -0.02])
        self.assertEqual(reloaded.OUTPUT_FILES, ["RESTART", "SURFACE_CSV"])

        dump_path = self.root / "dumped.cfg"
        dump_config(str(dump_path), {"SOLVER": "EULER", "MACH_NUMBER": 0.75})
        dumped_text = dump_path.read_text(encoding="utf-8")
        self.assertIn("SOLVER= EULER", dumped_text)
        self.assertIn("MACH_NUMBER= 0.75", dumped_text)

    def test_multipoint_outlet_and_weights(self):
        mp_cfg = """\
MESH_FILENAME= airfoil.su2
MARKER_OUTLET= ( outlet, 95000.0 )
MULTIPOINT_WEIGHT= ( 0.4, 0.6 )
MACH_NUMBER= 0.7
"""
        cfg = read_config(str(self.write_cfg(mp_cfg)))
        self.assertEqual(cfg["MULTIPOINT_MACH_NUMBER"], "(0.7, 0.7)")
        self.assertEqual(
            cfg["MULTIPOINT_OUTLET_VALUE"].replace(" ", ""), "(95000.0,95000.0)"
        )

    def test_config_init_from_dict_and_missing_file(self):
        cfg = Config({"SOLVER": "EULER", "MACH_NUMBER": 0.5})
        self.assertEqual(cfg.SOLVER, "EULER")
        self.assertAlmostEqual(cfg.MACH_NUMBER, 0.5)
        self.assertEqual(cfg._filename, "")

        missing = Config(str(self.root / "does_not_exist.cfg"))
        self.assertEqual(len(missing), 0)

    def test_write_config_round_trips_opt_and_list_fields(self):
        cfg_path = self.write_cfg(BASE_CFG)
        cfg = Config(str(cfg_path))
        cfg["HISTORY_OUTPUT"] = ["ITER", "RMS_RES", "AERO_COEFF"]
        cfg["OPT_OBJECTIVE"] = {
            "LIFT": {"SCALE": 2.0, "OBJTYPE": ">", "VALUE": "0.4", "MARKER": "airfoil"}
        }
        cfg["OPT_CONSTRAINT"] = {
            "INEQUALITY": {"DRAG": {"SIGN": "<", "VALUE": 0.03, "SCALE": 1.5}},
            "EQUALITY": {},
        }
        cfg.unpack_dvs([0.05, -0.05])

        write_config(str(cfg_path), cfg)
        reloaded = Config(str(cfg_path))
        self.assertEqual(reloaded["HISTORY_OUTPUT"], ["ITER", "RMS_RES", "AERO_COEFF"])
        self.assertIn("LIFT", reloaded["OPT_OBJECTIVE"])
        self.assertEqual(reloaded["OPT_OBJECTIVE"]["LIFT"]["SCALE"], 2.0)
        self.assertIn("DRAG", reloaded["OPT_CONSTRAINT"]["INEQUALITY"])
        self.assertEqual(reloaded["DV_VALUE_NEW"], [0.05, -0.1])


if __name__ == "__main__":
    unittest.main()
