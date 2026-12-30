#!/usr/bin/env python3

import os
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

os.environ.setdefault("SU2_RUN", str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

import SU2  # noqa: E402
from SU2.eval import design, functions, gradients  # noqa: E402


def deform(config):
    x = float(Path(config.MESH_FILENAME).read_text())
    Path(config.MESH_OUT_FILENAME).write_text(str(x + config.DV_VALUE_NEW[0]))


def direct(config):
    info = SU2.io.State()
    x = float(Path(config.MESH_FILENAME).read_text())
    info.FUNCTIONS.DRAG = x**2
    Path(config.RESTART_FILENAME).touch()
    return info


@patch.object(import_module("SU2.run.deform"), "SU2_DEF", deform)
@patch("SU2.run.direct", direct)
class TestFindiff(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(folder.name)
        Path("mesh.su2").write_text("0")
        Path("test.cfg").write_text(
            """MESH_FILENAME= mesh.su2
MATH_PROBLEM= DIRECT
TABULAR_FORMAT= CSV
SOLUTION_FILENAME= solution.dat
RESTART_FILENAME= restart.dat
RESTART_SOL= NO
MARKER_MONITORING= ( airfoil )
DV_MARKER= ( airfoil )
OPT_OBJECTIVE= DRAG
DEFINITION_DV= ( 30, 1.0 | airfoil | 0, 0.5 )
FIN_DIFF_STEP= 0.001
GRAD_OBJFUNC_FILENAME= grad.dat
MULTIPOINT_WEIGHT= (0.5,0.5)
"""
        )
        self.config = SU2.io.Config("test.cfg")
        self.config.NZONES = 1
        self.state = SU2.io.State()

    def test_findiff_after_objective(self):
        x = 0.02
        value = design.obj_f([x], self.config, self.state)
        self.assertAlmostEqual(value[0], x**2)
        # obj_df unpacks the same design again before requesting the gradient.
        self.config.unpack_dvs([x])
        grad = gradients.findiff(self.config, self.state)
        self.assertAlmostEqual(grad["DRAG"][0], 2 * x + 0.001)

    @patch("SU2.io.optnames_multi", ["MULTIPOINT_DRAG"])
    @patch("SU2.eval.functions.subprocess.Popen", lambda args: None)
    def test_multipoint_deforms_each_mesh(self):
        Path("second.su2").write_text("1")
        self.state.FILES.MULTIPOINT_MESH_FILENAME = ["mesh.su2", "second.su2"]
        self.config.OPT_OBJECTIVE = {"MULTIPOINT_DRAG": {}}
        self.config.unpack_dvs([0.02])
        values = functions.multipoint(self.config, self.state)
        self.assertAlmostEqual(values["MULTIPOINT_DRAG"], (0.02**2 + 1.02**2) / 2)
