#!/usr/bin/env python3

## \file test_live.py
#  \brief Unit tests for the SU2_LIVE terminal monitor.
#  \version 8.6.0 "Harrier"
#
# SU2 Project Website: https://su2code.github.io
#
# The SU2 Project is maintained by the SU2 Foundation
# (http://su2foundation.org)
#
# Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
#
# SU2 is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# SU2 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with SU2. If not, see <http://www.gnu.org/licenses/>.

import contextlib
import importlib.machinery
import importlib.util
import io
import math
import random
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

MODULE_PATH = Path(__file__).parents[1] / "SU2_LIVE"
LOADER = importlib.machinery.SourceFileLoader("su2_live", str(MODULE_PATH))
SPEC = importlib.util.spec_from_loader("su2_live", LOADER)
LIVE = importlib.util.module_from_spec(SPEC)
sys.modules["su2_live"] = LIVE
LOADER.exec_module(LIVE)

STEADY = list(range(3000))

HEADER = (
    '"Time_Iter","Outer_Iter","Inner_Iter",    "rms[Rho]"    ,'
    '    "rms[RhoU]"   ,    "rms[RhoV]"   ,    "rms[RhoE]"    '
)


def exp_decay(n=3000, tau=1800, floor=-12.0, start=-2.0):
    return [start + (floor - start) * (1 - math.exp(-i / tau)) for i in range(n)]


def rows(n, unsteady=False, shift=0.0, inner=15):
    out = []
    for i in range(n):
        t, k = (i // inner, i % inner) if unsteady else (0, i)
        b = -2 - 7 * (1 - math.exp(-i / 500)) + shift
        out.append(
            "%12d,           0,%12d,%18.9f,%18.9f,%18.9f,%18.9f\n"
            % (t, k, b, b + 2, b + 1.5, b + 3.5)
        )
    return "".join(out)


class AnalysisTests(unittest.TestCase):
    """Classification of residual histories seen on SU2 test cases."""

    def status(self, ys, xs=STEADY):
        return LIVE.analyse(xs, ys, -12).status

    def test_noisy_descent_is_not_a_cycle(self):
        # Noise on a steady descent from -2 to -6 crosses the long-history
        # mean more than once; these samples were called a cycle about -4.
        for seed in (4, 18, 29, 39):
            rng = random.Random(seed)
            ys = [-2 - 4 * i / 3000 + 0.2 * rng.gauss(0, 1) for i in STEADY]
            self.assertEqual(self.status(ys), LIVE.CONVERGING, f"seed {seed}")

    def test_converging(self):
        self.assertEqual(self.status(exp_decay()), LIVE.CONVERGING)

    def test_slow_but_converging(self):
        d = LIVE.analyse(
            STEADY, [-6 - 4 * (1 - math.exp(-i / 28000)) for i in STEADY], -12
        )
        self.assertEqual(d.status, LIVE.CONVERGING)
        self.assertGreater(d.eta, 10000)

    def test_frozen(self):
        ys = [
            -7.580046571 if i > 800 else -2 - 6 * (1 - math.exp(-i / 300))
            for i in STEADY
        ]
        self.assertEqual(self.status(ys), LIVE.FROZEN)

    def test_slow_limit_cycle(self):
        self.assertEqual(
            self.status([-9 + 1.4 * math.sin(i / 260) for i in STEADY]), LIVE.CYCLING
        )

    def test_fast_limit_cycle(self):
        self.assertEqual(
            self.status([-9 + 0.5 * math.sin(i / 40) for i in STEADY]), LIVE.CYCLING
        )

    def test_noisy_converging(self):
        # explicit schemes alternate from one iteration to the next on top of
        # a slow decrease, which must not be read as a limit cycle
        ys = [-1.5 - 0.003 * i + 0.03 * (-1) ** i for i in range(300)]
        self.assertEqual(self.status(ys, list(range(300))), LIVE.CONVERGING)

    def test_cycle_after_transient(self):
        # an initial drop followed by a slow cycle
        ys = [-1.6 - 2.2 * (1 - math.exp(-i / 80)) for i in range(300)]
        ys += [-3.82 + 0.18 * math.sin(2 * math.pi * i / 150) for i in range(700)]
        self.assertEqual(self.status(ys, list(range(1000))), LIVE.CYCLING)

    def test_rise_then_decay_is_not_a_cycle(self):
        # an initial rise, then a decay back below the starting level
        for n, peak, end in ((1500, 2.0, -0.2), (3000, 1.0, -0.2), (5000, 3.0, -0.5)):
            ys = [-6 + peak * (1 - math.exp(-i / 100)) for i in range(300)]
            top, m = ys[-1], n - 300
            ys += [top + (end - 6 - top) * (1 - math.exp(-4 * i / m)) for i in range(m)]
            self.assertNotEqual(self.status(ys, list(range(n))), LIVE.CYCLING, n)

    def test_diverging(self):
        self.assertEqual(
            self.status([-5 + 0.004 * i if i > 500 else -5 for i in STEADY]),
            LIVE.DIVERGING,
        )

    def test_stalled(self):
        self.assertEqual(
            self.status([-8.0 + 0.001 * math.sin(i / 50) for i in STEADY]), LIVE.STALLED
        )

    def test_nan_is_not_converging(self):
        ys = exp_decay(1200, tau=300, floor=-5) + [float("nan")] * 1800
        self.assertEqual(self.status(ys), LIVE.DIVERGING)

    def test_nan_early_then_finite(self):
        self.assertEqual(
            self.status([float("nan")] * 50 + exp_decay(2950)), LIVE.CONVERGING
        )

    def test_constant_iteration_column(self):
        ys = [-2 - 6 * (1 - math.exp(-i / 400)) for i in range(2000)]
        self.assertEqual(self.status(ys, [0] * 2000), LIVE.CONVERGING)

    def test_sawtooth_iteration_column(self):
        xs, ys = [], []
        for t in range(200):
            for k in range(20):
                xs.append(k)
                ys.append(-2 - 6 * (1 - math.exp(-(t * 20 + k) / 900)))
        d = LIVE.analyse(xs, ys, -12)
        self.assertEqual(d.status, LIVE.CONVERGING)
        self.assertLess(d.rate, 0)

    def test_slope_handles_degenerate_x(self):
        self.assertEqual(LIVE.slope([1, 1, 1], [1, 2, 3]), 0.0)


class HistoryTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.path = Path(self.dir.name) / "history.csv"

    def tearDown(self):
        self.dir.cleanup()

    def read(self, text):
        self.path.write_text(text)
        hist = LIVE.History(str(self.path))
        hist.poll()
        return hist

    def test_reads_columns(self):
        hist = self.read(HEADER + "\n" + rows(100))
        self.assertEqual(hist.available(), ["Rho", "RhoU", "RhoV", "RhoE"])
        self.assertEqual(len(hist.iters), 100)

    def test_tecplot_header(self):
        hist = self.read("VARIABLES = \\\n" + HEADER + "\n" + rows(100, unsteady=True))
        self.assertEqual(hist.available(), ["Rho", "RhoU", "RhoV", "RhoE"])
        self.assertEqual(hist.iter_name, "Time_Iter")

    def test_legacy_tecplot_header(self):
        text = (
            'TITLE = "SU2"\nVARIABLES = '
            + HEADER
            + '\nZONE T= "Convergence history"\n'
            + rows(100, True)
        )
        hist = self.read(text)
        self.assertEqual(hist.header[0], "Time_Iter")
        self.assertEqual(hist.iter_name, "Time_Iter")
        self.assertEqual(len(hist.iters), 100)

    def test_unsteady_axis_is_monotonic(self):
        hist = self.read(HEADER + "\n" + rows(300, unsteady=True))
        self.assertTrue(all(b >= a for a, b in zip(hist.iters, hist.iters[1:])))
        self.assertGreater(len(set(hist.iters)), 1)

    def test_unsteady_axis_with_many_inner_iterations(self):
        # The first time step alone is longer than 30 rows.
        hist = self.read(HEADER + "\n" + rows(40, unsteady=True, inner=40))
        self.assertEqual(hist.iter_name, "Inner_Iter")
        with open(self.path, "a") as f:
            f.write(rows(200, unsteady=True, inner=40)[len(rows(40, True, inner=40)) :])
        hist.poll()
        self.assertEqual(hist.iter_name, "Time_Iter")
        self.assertEqual(len(hist.iters), 200)
        self.assertTrue(all(b >= a for a, b in zip(hist.iters, hist.iters[1:])))

    def test_bad_counter_keeps_axis_aligned(self):
        text = HEADER + "\n" + rows(5, unsteady=True)
        text += "   n/a,           0,           5, -3.0, -1.0, -1.5, 0.5\n"
        text += rows(300, unsteady=True)[len(rows(6, True)) :]
        hist = self.read(text)
        self.assertNotEqual(hist.iter_name, "Time_Iter")
        self.assertEqual(len(hist.iters), len(hist.cols["rms[Rho]"]))

    def test_multizone_summary(self):
        header = '"Time_Iter","Outer_Iter","Inner_Iter",   "bgs[Rho][0]"  ,  "bgs[RhoE][0]"  ,    "bgs[T][1]"   \n'
        body = "".join(
            f"0, {i}, 0, {-1 - 0.01 * i}, {-2 - 0.01 * i}, {-3 - 0.01 * i}\n"
            for i in range(100)
        )
        hist = self.read(header + body)
        self.assertEqual(hist.available(), ["Rho[0]", "RhoE[0]", "T[1]"])
        self.assertEqual(hist.iter_name, "Outer_Iter")
        self.assertEqual(hist.iters[-1], 99)

    def test_rms_and_max_do_not_collide(self):
        header = '"Inner_Iter","rms[Rho]","max[Rho]"\n'
        hist = self.read(header + "".join(f"{i}, -1, -2\n" for i in range(10)))
        self.assertEqual(hist.available(), ["Rho", "max[Rho]"])

    def test_incremental_read(self):
        hist = self.read(HEADER + "\n" + rows(50))
        first = len(hist.iters)
        with open(self.path, "a") as f:
            f.write("0, 0, 99, -9.0, -7.0, -7.5, -5.5\n0, 0, 100, -9.1")
        hist.poll()
        self.assertEqual(len(hist.iters), first + 1)
        with open(self.path, "a") as f:
            f.write(", -7.1, -7.6, -5.6\n")
        hist.poll()
        self.assertEqual(len(hist.iters), first + 2)
        hist.poll()
        self.assertEqual(len(hist.iters), first + 2)

    def test_truncation_resets(self):
        hist = self.read(HEADER + "\n" + rows(50))
        self.path.write_text(HEADER + "\n" + rows(5))
        hist.poll()
        self.assertEqual(len(hist.iters), 5)

    def test_rewritten_longer_file_resets(self):
        # A new run rewrites the file in place and passes the old read position
        # before the next poll.
        hist = self.read(HEADER + "\n" + rows(50))
        self.path.write_text(HEADER + "\n" + rows(80, shift=-1.0))
        hist.poll()
        self.assertEqual(len(hist.iters), 80)
        self.assertAlmostEqual(hist.cols["rms[Rho]"][0], -3.0)

    def test_replaced_file_resets(self):
        hist = self.read(HEADER + "\n" + rows(50))
        new = self.path.with_name("new.csv")
        new.write_text(HEADER + "\n" + rows(60, shift=-1.0))
        new.replace(self.path)
        hist.poll()
        self.assertEqual(len(hist.iters), 60)
        self.assertAlmostEqual(hist.cols["rms[Rho]"][0], -3.0)

    def test_second_header_starts_over(self):
        hist = self.read(HEADER + "\n" + rows(50))
        with open(self.path, "a") as f:
            f.write(HEADER + "\n" + rows(10, shift=-1.0))
        hist.poll()
        self.assertEqual(len(hist.iters), 10)
        self.assertAlmostEqual(hist.cols["rms[Rho]"][0], -3.0)

    def test_selection(self):
        hist = self.read(HEADER + "\n" + rows(50))
        self.assertEqual(
            [lab for lab, _ in hist.select(["Rho", "RhoE"])], ["Rho", "RhoE"]
        )
        self.assertEqual(
            [lab for lab, _ in hist.select(["nonsense"])], hist.available()
        )


class ConfigTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.dir.cleanup()

    def path_for(self, text, name="case.cfg"):
        cfg = Path(self.dir.name) / name
        cfg.write_text(text)
        return Path(LIVE.history_path(str(cfg))).name

    def test_default(self):
        self.assertEqual(self.path_for("SOLVER= EULER\n"), "history.csv")

    def test_tecplot(self):
        self.assertEqual(
            self.path_for("CONV_FILENAME= conv.csv\nTABULAR_FORMAT= TECPLOT\n"),
            "conv.dat",
        )

    def test_unsteady_restart(self):
        text = "TIME_DOMAIN= YES\nRESTART_SOL= YES\nRESTART_ITER= 20\n"
        self.assertEqual(self.path_for(text), "history_00020.csv")

    def test_multizone(self):
        text = "SOLVER= MULTIPHYSICS\nCONFIG_LIST= (a.cfg, b.cfg)\n"
        self.assertEqual(self.path_for(text, "cht_2d.cfg"), "cht_2d.csv")

    def test_commented_options_are_ignored(self):
        self.assertEqual(self.path_for("% TABULAR_FORMAT= TECPLOT\n"), "history.csv")

    def test_conv_field(self):
        cfg = Path(self.dir.name) / "case.cfg"
        for raw, short in (
            ("RMS_ENERGY", "RhoE"),
            ("(RMS_NU_TILDE, LIFT)", "nu"),
            ("RMS_ADJ_DENSITY", "A_Rho"),
            ("RMS_H2O", "H2O"),
            ("LIFT", None),
        ):
            cfg.write_text(f"CONV_FIELD= {raw}\n")
            self.assertEqual(LIVE.convergence_field(str(cfg)), short, raw)

    def test_target(self):
        cfg = Path(self.dir.name) / "case.cfg"
        cfg.write_text("CONV_RESIDUAL_MINVAL= -10 % comment\n")
        self.assertEqual(LIVE.convergence_target(str(cfg)), -10.0)


class PaceTests(unittest.TestCase):
    class Hist:
        iter_name = "Inner_Iter"

        def __init__(self):
            self.iters = []

    def test_clock_starts_at_first_row(self):
        pace, hist = LIVE.Pace(), self.Hist()
        pace.update(hist)  # solver output but no row yet
        self.assertIsNone(pace.t0)
        hist.iters = [0]
        pace.update(hist)
        self.assertEqual(pace.x0, 0)

    def test_counts_iterations_not_rows(self):
        # HISTORY_WRT_FREQ_INNER= 10: one row every 10 iterations
        pace, hist = LIVE.Pace(), self.Hist()
        hist.iters = [0]
        pace.update(hist)
        pace.t0 -= 10.0
        hist.iters = list(range(0, 1000, 10))
        pace.update(hist)
        self.assertAlmostEqual(pace.per_iter(), 10.0 / 990, places=3)


class PlotTests(unittest.TestCase):
    def test_frame_has_requested_height(self):
        series = [("Rho", exp_decay(200)), ("RhoE", exp_decay(200, start=-1))]
        lines = LIVE.frame(
            series, list(range(200)), 60, 10, "title", annotations=["note"]
        )
        # title, 10 plot rows, axis line, x labels, legend, one annotation
        self.assertEqual(len(lines), 15)

    def test_full_screen_does_not_scroll(self):
        out = TtyStdout()
        with unittest.mock.patch.dict("os.environ", {"LINES": "10", "COLUMNS": "80"}):
            with contextlib.redirect_stdout(out):
                LIVE.Screen(inline=False).draw([f"line {i}" for i in range(20)])
        self.assertLessEqual(out.getvalue().count("\n"), 9)

    def test_frame_survives_nan(self):
        lines = LIVE.frame([("Rho", [float("nan")] * 10)], list(range(10)), 40, 5)
        self.assertTrue(lines)


class TtyStdout(io.StringIO):
    def isatty(self):
        return True


class RunTests(unittest.TestCase):
    """Run modes with a fake solver: a Python script that writes a history file."""

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.cfg = Path(self.dir.name) / "case.cfg"
        self.cfg.write_text("CONV_RESIDUAL_MINVAL= -10\n")

    def solver(self, code):
        script = Path(self.dir.name) / "fake_solver.py"
        script.write_text(code)
        return [sys.executable, str(script)]

    def run_wrap(self, exe, out):
        err = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            rc = LIVE.run_wrap(exe, str(self.cfg), 0.0, None, 5)
        return rc, err.getvalue()

    def test_piped_output_has_no_escape_codes(self):
        exe = self.solver(
            "import sys\n"
            f"open('history.csv', 'w').write({HEADER!r} + '\\n' + {rows(50)!r})\n"
            "print('solver line')\n"
        )
        out = io.StringIO()
        rc, _ = self.run_wrap(exe, out)
        self.assertEqual(rc, 0)
        self.assertNotIn("\033", out.getvalue())
        self.assertIn("solver line", out.getvalue())
        self.assertIn("50 rows from history.csv", out.getvalue())

    def test_solver_error_is_shown(self):
        exe = self.solver("import sys\nprint('Error in mesh file')\nsys.exit(3)\n")
        rc, err = self.run_wrap(exe, TtyStdout())
        self.assertEqual(rc, 3)
        self.assertIn("solver exited with code 3", err)
        self.assertIn("Error in mesh file", err)

    def test_follow_piped_summarizes_once(self):
        path = Path(self.dir.name) / "history.csv"
        path.write_text(HEADER + "\n" + rows(40))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            LIVE.run_follow(str(path), 0.0, None, None)
        self.assertIn("40 rows from history.csv", out.getvalue())
        self.assertNotIn("\033", out.getvalue())

    def test_analysis_follows_conv_field(self):
        hist = LIVE.History("unused")
        hist.cols = {"rms[Rho]": [1.0], "rms[RhoE]": [2.0]}
        series = hist.select(["Rho"])
        self.assertEqual(hist.watched(series, "RhoE"), ("RhoE", [2.0]))
        self.assertEqual(hist.watched(series, None), ("Rho", [1.0]))

    def test_quoted_solver_command(self):
        script = Path(self.dir.name) / "a dir" / "solver.py"
        script.parent.mkdir()
        script.write_text("print('quoted ok')\n")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = LIVE.main(
                ["-e", f'"{sys.executable}" "{script}"', "--tail", "0", str(self.cfg)]
            )
        self.assertEqual(rc, 0)
        self.assertIn("quoted ok", out.getvalue())

    def test_non_utf8_config_is_read(self):
        self.cfg.write_bytes(b"% temp\xb0 C\nCONV_RESIDUAL_MINVAL= -9\n")
        self.assertEqual(LIVE.convergence_target(str(self.cfg)), -9.0)


if __name__ == "__main__":
    unittest.main()
