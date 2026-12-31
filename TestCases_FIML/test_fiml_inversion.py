#!/usr/bin/env python3
"""Tests of fiml_inversion.py with SU2 replaced by an analytic model; needs NumPy and SciPy.

The model objective is J = (c . beta - t)^2 + lam sum V (beta - 1)^2. The direct run writes J to history.csv and
marks the flow restart with its run number in the Pressure column; the adjoint writes dJ/dbeta to a restart
marked with the same number.

    python3 test_fiml_inversion.py
"""

import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fiml_inversion as fi  # noqa: E402

N = 40
RNG = np.random.default_rng(3)
VOLUME = 10.0 ** RNG.uniform(-4, 0, N)
C = RNG.uniform(0.5, 1.5, N) * VOLUME
TARGET = C.sum() * 0.8
LAM = 0.05
W_STAR = np.linspace(-0.5, 0.5, 12)


def objective(beta):
    r = C @ beta - TARGET
    return r**2 + LAM * VOLUME @ (beta - 1) ** 2, 2 * r * C + 2 * LAM * VOLUME * (beta - 1)


def optimum():
    """Minimum of objective."""
    beta = np.linalg.solve(np.outer(C, C) + LAM * np.diag(VOLUME), C * TARGET + LAM * VOLUME)
    return objective(beta)[0]


def write_restart(path, beta, marker):
    with open(path, "w") as f:
        f.write('"PointID","x","y","Pressure","Beta_FIML","FIML_Volume"\n')
        for i in range(N):
            f.write(f"{i},{i / N:.6f},0.0,{marker},{beta[i]:.15e},{VOLUME[i]:.15e}\n")


def config_value(path, key):
    with open(path) as f:
        return dict(line.split("=", 1) for line in f if "=" in line)[key].strip()


def write_history(path, inner, J):
    with open(path, "w") as f:
        f.write('"Inner_Iter","ComboObj","CL","CD","Beta_Reg"\n')
        f.write(f"{inner},{J:.15e},1.0,0.01,0.0\n")


class Model:
    """Stands in for Inversion.run; records the flow and the adjoint each run starts from."""

    def __init__(self, fail_direct=(), diverge_above_cfl=None):
        self.fail_direct = set(fail_direct)
        self.diverge_above_cfl = diverge_above_cfl
        self.direct_runs = 0
        self.adjoint_runs = 0
        self.starts = []
        self.adjoint_starts = []

    def __call__(self, inv, exe, cfg, log, check=True):
        if exe == inv.args.su2_cfd:
            self.direct(inv)
        else:
            self.adjoint(inv, cfg)
        return True

    def direct(self, inv):
        a = inv.args
        self.starts.append(int(fi.read_column(a.restart, "Pressure")[0]))
        beta = fi.read_column(a.restart, "Beta_FIML")
        if a.mode == "weights":
            _, w = fi.read_weights(a.weights)
            J = float(np.sum((w - W_STAR) ** 2))
        else:
            J = objective(beta)[0]
        inner = a.direct_iter - 1 if self.direct_runs in self.fail_direct else 50
        write_history("history.csv", inner, J)
        write_restart(a.restart, beta, self.direct_runs)
        self.direct_runs += 1

    def adjoint(self, inv, cfg):
        a = inv.args
        self.adjoint_runs += 1
        cfl = float(config_value(cfg, "CFL_NUMBER"))
        warm = config_value(cfg, "RESTART_SOL") == "YES"
        self.adjoint_starts.append(int(fi.read_column(a.adjoint_restart, "Eval")[0]) if warm else None)
        diverged = self.diverge_above_cfl is not None and cfl > self.diverge_above_cfl
        with open("history_adjoint.csv", "w") as f:
            f.write('"Inner_Iter","rms[A_P]"\n0,-1.0\n')
            f.write("99,2.0\n" if diverged else "99,-7.0\n")
        if a.mode == "weights":
            _, w = fi.read_weights(a.weights)
            np.savetxt("nn_weights_grad.dat", 2 * (w - W_STAR))
        else:
            grad = objective(fi.read_column(a.restart, "Beta_FIML"))[1]
            with open(a.adjoint_restart, "w") as f:
                f.write('"PointID","Eval","Sensitivity_Beta_FIML"\n')
                f.writelines(f"{i},{self.direct_runs - 1},{grad[i]:.15e}\n" for i in range(N))


def best_before(hist):
    """Per evaluation, the accepted evaluation of lowest J before it, or -1."""
    accepted = [k for k in range(len(hist)) if not np.isnan(hist[k, -1])]
    out = []
    for k in range(len(hist)):
        prior = [j for j in accepted if j < k]
        out.append(min(prior, key=lambda j: hist[j, 1]) if prior else -1)
    return out


class TestInversion(unittest.TestCase):
    def setUp(self):
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)
        with open("config.cfg", "w") as f:
            f.write("SOLVER= INC_RANS\nCFL_NUMBER= 25\nITER= 100\n")
        write_restart("restart_flow.csv", np.ones(N), -1)

    def tearDown(self):
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def invert(self, model, *extra):
        argv = ["fiml_inversion.py", "-f", "config.cfg", "-n", "1", "--direct_iter", "100",
                "--adjoint_cfl", "1000", "--maxiter", "15", *extra]
        with mock.patch.object(fi.Inversion, "run", lambda inv, *a, **k: model(inv, *a, **k)), \
                mock.patch.object(sys, "argv", argv), mock.patch("builtins.print"):
            fi.main()
        return np.loadtxt("inversion_history.csv", delimiter=",", skiprows=1)

    def test_field_mode_reaches_the_optimum(self):
        model = Model()
        hist = self.invert(model)
        beta = np.loadtxt("beta_inverted.dat")
        J_end = objective(beta)[0]
        self.assertLess(J_end - optimum(), 1e-8 * hist[0, 1])
        self.assertAlmostEqual(J_end, hist[:, 1].min(), delta=1e-12 * hist[0, 1])
        np.testing.assert_allclose(fi.read_column("restart_flow.csv", "Beta_FIML"), beta, rtol=0, atol=1e-14)

    def test_first_step_is_bounded(self):
        self.invert(Model(), "--max_step", "0.1")
        step = np.load("x_eval_001.npy") - np.load("x_eval_000.npy")
        self.assertLessEqual(np.abs(step).max(), 0.1 + 1e-12)
        self.assertGreater(np.abs(step).max(), 0.05)

    def test_unconverged_point_is_rejected(self):
        model = Model(fail_direct={2})
        hist = self.invert(model)
        self.assertTrue(np.isnan(hist[2, -1]))
        self.assertEqual(model.adjoint_runs, model.direct_runs - 1 - os.path.exists("log_direct_final.txt"))
        self.assertEqual(model.starts[:len(hist)], best_before(hist))
        self.assertLess(objective(np.loadtxt("beta_inverted.dat"))[0] - optimum(), 1e-8 * hist[0, 1])

    def test_warm_adjoint_starts_from_the_best_adjoint(self):
        model = Model(fail_direct={1})
        hist = self.invert(model, "--warm_adjoint")
        accepted = [k for k in range(len(hist)) if not np.isnan(hist[k, -1])]
        expected = [None if b < 0 else b for b in np.array(best_before(hist))[accepted]]
        self.assertEqual(model.adjoint_starts, expected)

    def test_line_search_halves_the_step_after_a_rejection(self):
        self.invert(Model(fail_direct={1, 2}))
        x = [np.load(f"x_eval_{k:03d}.npy") for k in range(4)]
        ratio = [np.linalg.norm(x[k] - x[0]) / np.linalg.norm(x[1] - x[0]) for k in (2, 3)]
        np.testing.assert_allclose(ratio, [0.5, 0.25], atol=0.01)

    def test_unconverged_start_stops(self):
        with self.assertRaises(SystemExit):
            self.invert(Model(fail_direct={0}))

    def test_diverged_adjoint_is_rerun_at_lower_cfl(self):
        model = Model(diverge_above_cfl=300)
        self.invert(model)
        self.assertEqual(float(config_value("inv_adjoint.cfg", "CFL_NUMBER")), 250)
        self.assertEqual(model.adjoint_runs, model.direct_runs + 1 - os.path.exists("log_direct_final.txt"))

    def test_adjoint_below_minimum_cfl_stops(self):
        with self.assertRaises(SystemExit):
            self.invert(Model(diverge_above_cfl=1), "--adjoint_cfl_min", "100")

    def test_weights_mode_keeps_the_best_weights(self):
        with open("nn_weights.dat", "w") as f:
            f.write("header\nscaling\n" + "".join("0.0\n" for _ in W_STAR))
        self.invert(Model(), "--mode", "weights", "--x_scale", "0.1")
        _, w = fi.read_weights("nn_weights.dat")
        np.testing.assert_allclose(w, W_STAR, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
