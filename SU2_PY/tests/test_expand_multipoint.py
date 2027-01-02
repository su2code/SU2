#!/usr/bin/env python3

import os
import sys
import unittest
from pathlib import Path

os.environ.setdefault("SU2_RUN", str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[1]))

from SU2.io.tools import expand_multipoint  # noqa: E402


class MultipointNameTests(unittest.TestCase):
    def test_expand_each_restart_name_independently(self):
        config = {
            "OPT_OBJECTIVE": {"MULTIPOINT_DRAG": {}},
            "MULTIPOINT_WEIGHT": "(0.5, 0.5)",
        }
        files = ["flow_point0.dat", "adjoint.dat"]
        expected = [
            "flow_point0.dat",
            "flow_point1.dat",
            "adjoint_point0.dat",
            "adjoint_point1.dat",
        ]
        self.assertEqual(expand_multipoint(files, config), expected)
        self.assertEqual(expand_multipoint(files[0], config), expected[:2])


if __name__ == "__main__":
    unittest.main()
