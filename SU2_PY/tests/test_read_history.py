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


class ReadHistoryTests(unittest.TestCase):
    """With more than one zone SU2_CFD adds the zone index to each header, "CD[0]"
    or "tavg[CD][0]", except for "ComboObj" of the whole problem."""

    def read(self, header, values, n_zones, special_cases=("TIME_MARCHING",)):
        with tempfile.TemporaryDirectory() as folder:
            history = Path(folder) / "history.csv"
            history.write_text(header + "\n" + values + "\n")
            return SU2.io.read_aerodynamics(str(history), n_zones, special_cases)

    def test_time_average_single_zone(self):
        values = self.read('"CD","tavg[CD]"', "1.0, 2.0", 1)
        self.assertEqual(dict(values), {"DRAG": 2.0})

    def test_time_average_multizone(self):
        values = self.read(
            '"CD[0]","tavg[CD][0]","CD[1]","tavg[CD][1]"', "1.0, 2.0, 3.0, 4.0", 2
        )
        self.assertEqual(dict(values), {"DRAG[0]": 2.0, "DRAG[1]": 4.0})

    def test_multizone_header_without_zone(self):
        values = self.read('"CD[0]","CD[1]","ComboObj"', "1.0, 2.0, 3.0", 2, ())
        self.assertEqual(dict(values), {"DRAG[0]": 1.0, "DRAG[1]": 2.0})


if __name__ == "__main__":
    unittest.main()
