"""Regression tests for the surface adjoint window filter."""

import importlib.util
import sys
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np

MODULE_PATH = Path(__file__).parents[1] / "SU2" / "util" / "filter_adjoint.py"
SPEC = importlib.util.spec_from_file_location("filter_adjoint", MODULE_PATH)
FILTER = importlib.util.module_from_spec(SPEC)
# The standalone numerical filter does not need the legacy mesh readers.
with patch.dict(sys.modules, {"libSU2": Mock(), "libSU2_mesh": Mock()}):
    SPEC.loader.exec_module(FILTER)


class WindowTests(unittest.TestCase):
    def test_window_preserves_constant_signal(self):
        positions = np.linspace(0, 1, 257)
        values = np.full_like(positions, 2.0)
        sample_width = (positions[1] - positions[0]) / 2
        for length in (1, 3, 4, 9, 16):
            with self.subTest(length=length):
                result = FILTER.window(
                    positions, values, length * sample_width, "blackman"
                )
                np.testing.assert_allclose(result, values)


if __name__ == "__main__":
    unittest.main()
