#!/usr/bin/env python3

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).parents[2]

# stands in for SU2_CFD and SU2_CFD_AD, the optimum is a density of 0.4 everywhere
SOLVER = """#!{python}
import re
import sys

config = open(sys.argv[1]).read()
name = re.search(r"^FEA_FILENAME= (.*)$", config, re.M).group(1)
x = [float(line.split()[-1]) for line in open(name).readlines()[1:]]
n = len(x)
compliance = 1e-3 * sum((v - 0.4) ** 2 for v in x) / n
with open("history.csv", "w") as f:
    f.write('"TopComp","VolFrac"\\n%r,%r\\n' % (compliance, sum(x) / n))
with open("grad_compliance.dat", "w") as f:
    f.writelines("%r\\n" % (2e-3 * (v - 0.4) / n) for v in x)
with open("grad_vol_frac.dat", "w") as f:
    f.writelines("%r\\n" % (1 / n) for v in x)
"""


class TopologyOptimizationTests(unittest.TestCase):
    def test_quick_start(self):
        with tempfile.TemporaryDirectory() as folder:
            case = Path(folder) / "quick_start"
            shutil.copytree(ROOT / "TestCases/fea_topology/quick_start", case)
            # a few elements are enough for the stand-in solver
            properties = case / "element_properties.dat"
            lines = properties.read_text().splitlines(keepends=True)
            properties.write_text("".join(lines[:5]))
            for name in ("SU2_CFD", "SU2_CFD_AD"):
                solver = Path(folder) / name
                solver.write_text(SOLVER.format(python=sys.executable))
                solver.chmod(0o755)

            run = subprocess.run(
                [sys.executable, str(ROOT / "SU2_PY/topology_optimization.py")],
                cwd=case,
                env={**os.environ, "PATH": folder + os.pathsep + os.environ["PATH"]},
                capture_output=True,
                text=True,
            )
            self.assertEqual(run.returncode, 0, run.stderr)

            for name in ("element_properties_gray.dat", "element_properties_bw.dat"):
                lines = (case / name).read_text().splitlines()[1:]
                self.assertEqual(len(lines), 4)
                for line in lines:
                    self.assertAlmostEqual(float(line.split()[-1]), 0.4, places=2)


if __name__ == "__main__":
    unittest.main()
