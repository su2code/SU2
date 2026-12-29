#!/usr/bin/env python3

import os
import sys
import unittest
import unittest.mock
from pathlib import Path

# SU2.run needs SU2_RUN at import, no solver is run here
os.environ.setdefault("SU2_RUN", str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

from SU2.eval import design  # noqa: E402


class FakeConfig(dict):
    def unpack_dvs(self, dvs):
        pass


def make_config(method):
    return FakeConfig(
        GRADIENT_METHOD=method,
        OPT_OBJECTIVE={"DRAG": {"SCALE": 1.0, "OBJTYPE": "DEFAULT"}},
        OPT_CONSTRAINT={
            "EQUALITY": {"LIFT": {"SIGN": "=", "VALUE": 0.0, "SCALE": 1.0}},
            "INEQUALITY": {"LIFT": {"SIGN": "<", "VALUE": 0.0, "SCALE": 1.0}},
        },
        OPT_COMBINE_OBJECTIVE="NO",
        OPT_GRADIENT_FACTOR="1.0",
        MARKER_MONITORING=["airfoil"],
        DEFINITION_DV={"SCALE": [2.0, 0.5], "SIZE": [1, 2]},
    )


class TestDvGradientScale(unittest.TestCase):
    """The design variable value is SCALE * x, see Config.unpack_dvs."""

    def test_factor(self):
        self.assertEqual(design.dv_gradient_scale("FINDIFF", 2.0), 1.0)
        for method in ("CONTINUOUS_ADJOINT", "DISCRETE_ADJOINT", "DIRECTDIFF"):
            self.assertEqual(design.dv_gradient_scale(method, 2.0), 2.0)

    def obj_df(self, method):
        with unittest.mock.patch.object(
            design, "su2grad", return_value=[1.0, 1.0, 1.0]
        ):
            return design.obj_df([0.0, 0.0, 0.0], make_config(method))[0]

    def test_obj_df_findiff_is_not_scaled(self):
        self.assertEqual(self.obj_df("FINDIFF"), [1.0, 1.0, 1.0])

    def test_obj_df_adjoint_is_multiplied_by_scale(self):
        self.assertEqual(self.obj_df("DISCRETE_ADJOINT"), [2.0, 0.5, 0.5])

    def test_constraints(self):
        for func in (design.con_dceq, design.con_dcieq):
            for method, expected in (
                ("FINDIFF", [1.0, 1.0, 1.0]),
                ("DISCRETE_ADJOINT", [2.0, 0.5, 0.5]),
            ):
                with self.subTest(func=func.__name__, method=method):
                    with unittest.mock.patch.object(
                        design, "su2grad", return_value=[1.0, 1.0, 1.0]
                    ):
                        grad = func([0.0, 0.0, 0.0], make_config(method))[0]
                    self.assertEqual(grad, expected)


if __name__ == "__main__":
    unittest.main()
