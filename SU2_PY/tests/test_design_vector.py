#!/usr/bin/env python3

import os
import sys
import unittest
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

SU2_PY = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, SU2_PY)
with patch.dict(os.environ, SU2_RUN=SU2_PY):
    import SU2


class DesignVectorTests(unittest.TestCase):
    def setUp(self):
        self.config = SU2.io.Config()
        self.config.DEFINITION_DV = {
            "KIND": ["HICKS_HENNE", "FFD_CONTROL_POINT_2D", "FFD_CONTROL_POINT"],
            "SIZE": [1, 2, 3],
            "SCALE": [1.0, 0.5, 2.0],
            "PARAM": [],
            "FFDTAG": [],
        }
        self.config.DV_PARAM = {}
        self.config.OPT_OBJECTIVE = SU2.util.ordered_bunch(DRAG={"SCALE": 1.0})

    def test_first_design_matches_initial_guess(self):
        x0 = [1, 2, 3, 4, 5, 6]

        class FirstEvaluation(Exception):
            pass

        def objective(x):
            self.config.unpack_dvs(x)
            self.assertEqual(list(self.config.DV_VALUE_NEW), x0)
            raise FirstEvaluation

        for optimizer in (SU2.opt.SLSQP, SU2.opt.CG, SU2.opt.BFGS, SU2.opt.POWELL):
            with self.subTest(optimizer=optimizer.__name__):
                project = SimpleNamespace(
                    config=self.config,
                    obj_f=objective,
                    con_ceq=lambda x: [],
                    con_cieq=lambda x: [],
                )
                with self.assertRaises(FirstEvaluation):
                    optimizer(project, x0=x0)

    def test_extra_initial_value_is_rejected(self):
        project = SimpleNamespace(config=self.config)
        with self.assertRaisesRegex(AssertionError, "unexpected design vector length"):
            SU2.opt.scipy_tools.scaled_initial_guess(project, [1] * 7)

    @patch.object(import_module("SU2.run.geometry"), "SU2_GEO")
    def test_geometry(self, geo):
        self.config.GEO_PARAM = "AIRFOIL_AREA"
        self.config.VALUE_OBJFUNC_FILENAME = "of_func"
        self.config.GRAD_OBJFUNC_FILENAME = "of_grad"
        self.config.GEO_MODE = "FUNCTION"
        with patch("SU2.io.tools.read_plot", return_value={}):
            SU2.run.geometry(self.config, step=1.0)
        self.assertEqual(geo.call_args.args[0].DV_VALUE_NEW, [1, 0.5, 0.5, 2, 2, 2])

        self.config.GEO_MODE = "GRADIENT"
        with self.assertRaisesRegex(ValueError, "SU2_GEO"):
            SU2.run.geometry(self.config)
        geo.assert_called_once()


if __name__ == "__main__":
    unittest.main()
