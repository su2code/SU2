#!/usr/bin/env python3
"""FIML inversion with L-BFGS-B and gradients from the SU2 discrete adjoint.

--mode field:   the design variables are beta at every point (KIND_TRAIN_NN= NONE). beta lives in the
                Beta_FIML column of the ASCII flow restart, the gradient is Sensitivity_Beta_FIML.
--mode weights: the design variables are the network weights in nn_weights.dat (KIND_TRAIN_NN= WEIGHTS),
                the gradient is nn_weights_grad.dat.

Each evaluation runs the direct solver from the flow of the best evaluation so far, then the discrete adjoint.
A point at which the direct solver does not converge is rejected without an adjoint. The objective is ComboObj
of the last history line, normally a CUSTOM_OBJFUNC expression.

In field mode the optimizer works on sqrt(V / mean(V)) beta, with V the FIML_Volume column of the restart, so
that L-BFGS-B uses the volume-weighted inner product of BETA_REG and its steps do not depend on the mesh.
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys

import numpy as np


def write_config(base, path, overrides):
    """Copy a config file, replacing or appending the given options."""
    done = set()
    with open(base) as f_in, open(path, "w") as f_out:
        for line in f_in:
            key = line.split("=")[0].strip()
            if "=" in line and not line.lstrip().startswith("%") and key in overrides:
                f_out.write(f"{key}= {overrides[key]}\n")
                done.add(key)
            else:
                f_out.write(line)
        for key, value in overrides.items():
            if key not in done:
                f_out.write(f"{key}= {value}\n")


def read_csv(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    header = [h.strip().strip('"') for h in rows[0]]
    return header, rows[1:]


def read_column(path, name):
    """Column of an SU2 ASCII restart, ordered by PointID."""
    header, rows = read_csv(path)
    ids = np.array([int(r[0]) for r in rows])
    values = np.array([float(r[header.index(name)]) for r in rows])
    out = np.empty_like(values)
    out[ids] = values
    return out


def write_column(path, name, values):
    """Replace a column of an SU2 ASCII restart."""
    with open(path) as f:
        rows = list(csv.reader(f))
    col = [h.strip().strip('"') for h in rows[0]].index(name)
    for r in rows[1:]:
        r[col] = f"{values[int(r[0])]:.15e}"
    with open(path, "w") as f:
        f.write(",".join(rows[0]) + "\n")
        for r in rows[1:]:
            f.write(",".join(r) + "\n")


def volume_scale(path):
    """sqrt(mean(V) / V) per point, the scale from the optimizer variables to beta; 1 without FIML_Volume."""
    try:
        volume = read_column(path, "FIML_Volume")
    except ValueError:
        print(f"{path} has no FIML_Volume column, the optimizer works on beta directly", flush=True)
        return 1.0
    return np.sqrt(volume.mean() / volume)


def last_history(path):
    header, rows = read_csv(path)
    return {h: float(v) for h, v in zip(header, rows[-1])}


def read_weights(path):
    """Header, input names (if present) and scaling lines, and the weights of an nn_weights.dat file."""
    with open(path) as f:
        lines = f.read().splitlines()
    n_head = 3 if lines[1].startswith("Inputs:") else 2
    return lines[:n_head], np.array([float(v) for v in lines[n_head:] if v.strip()])


def write_weights(path, head, w):
    with open(path, "w") as f:
        f.write("\n".join(head) + "\n")
        f.writelines(f"{v:.15e}\n" for v in w)


class Inversion:
    def __init__(self, args):
        self.args = args
        self.last = None
        self.best = None
        self.best_eval = None
        self.n_eval = 0
        self.best_restart = "restart_best.csv"
        self.best_adjoint = "restart_adj_best.csv"
        shutil.copy(args.restart, self.best_restart)
        if os.path.exists(args.adjoint_restart):
            shutil.copy(args.adjoint_restart, self.best_adjoint)
        elif os.path.exists(self.best_adjoint):
            os.remove(self.best_adjoint)
        self.direct_cfg = "inv_direct.cfg"
        self.adjoint_cfg = "inv_adjoint.cfg"
        # The residual alone can already be converged after a change of beta, so ComboObj must settle too.
        direct = {"MATH_PROBLEM": "DIRECT", "RESTART_SOL": "YES", "ITER": str(args.direct_iter),
                  "CONV_FIELD": "RMS_PRESSURE, COMBO", "CONV_STARTITER": "10",
                  "CONV_CAUCHY_ELEMS": "100", "CONV_CAUCHY_EPS": str(args.cauchy_eps)}
        if args.mode == "weights":
            # The network must act from the first iteration of a restart.
            direct["ITER_START_NN"] = "1"
        write_config(args.config, self.direct_cfg, direct)
        adjoint = {"MATH_PROBLEM": "DISCRETE_ADJOINT", "RESTART_SOL": "NO", "ITER": str(args.adjoint_iter),
                   "CONV_FIELD": "REL_RMS_ADJ_PRESSURE", "CONV_RESIDUAL_MINVAL": str(-args.adjoint_reduction),
                   "OUTPUT_FILES": "RESTART_ASCII", "CONV_FILENAME": "history_adjoint",
                   "SCREEN_OUTPUT": "INNER_ITER, RMS_ADJ_PRESSURE, RMS_ADJ_NU_TILDE"}
        if args.adjoint_tol is not None:
            adjoint.update({"CONV_FIELD": "RMS_ADJ_PRESSURE", "CONV_RESIDUAL_MINVAL": str(args.adjoint_tol)})
        if args.adjoint_cfl:
            adjoint.update({"CFL_NUMBER": str(args.adjoint_cfl), "CFL_ADAPT": "NO"})
        # The adjoint iteration stalls when the linear solves are loose.
        adjoint.update({"LINEAR_SOLVER_ERROR": str(args.adjoint_linear_tol),
                        "LINEAR_SOLVER_ITER": str(args.adjoint_linear_iter)})
        self.adjoint = adjoint
        if args.mode == "weights":
            self.weight_head, _ = read_weights(args.weights)
        self.log = open(args.log, "w")
        self.log.write("eval,J," + ",".join(args.fields) + ",beta_min,beta_max,grad_norm,adjoint_rms_p\n")

    def run_adjoint(self, n):
        """Run the adjoint and return the gradient and the final rms[A_P]. A diverged adjoint is rerun from zero
        at a quarter of its CFL, which the later evaluations keep."""
        cold = False
        while True:
            overrides = dict(self.adjoint)
            if self.args.warm_adjoint and not cold and os.path.exists(self.best_adjoint):
                shutil.copy(self.best_adjoint, self.args.adjoint_restart)
                overrides["RESTART_SOL"] = "YES"
            write_config(self.args.config, self.adjoint_cfg, overrides)
            log = f"log_adjoint_{n:03d}.txt"
            if self.run(self.args.su2_cfd_ad, self.adjoint_cfg, log, check=False):
                header, rows = read_csv("history_adjoint.csv")
                col = header.index("rms[A_P]")
                rms_start, rms_end = float(rows[0][col]), float(rows[-1][col])
                if self.args.mode == "field":
                    grad = read_column(self.args.adjoint_restart, "Sensitivity_Beta_FIML")
                else:
                    grad = np.loadtxt("nn_weights_grad.dat")
                if np.all(np.isfinite(grad)) and rms_end < rms_start:
                    return grad, rms_end
            cfl = float(self.adjoint.get("CFL_NUMBER", 0.0)) / 4
            if cfl < self.args.adjoint_cfl_min:
                sys.exit(f"eval {n}: the adjoint diverged, see {log}; "
                         "lower --adjoint_cfl or the step of the optimizer")
            print(f"eval {n}: the adjoint diverged, rerunning it at CFL {cfl:g}", flush=True)
            self.adjoint.update({"CFL_NUMBER": str(cfl), "CFL_ADAPT": "NO"})
            cold = True

    def run(self, exe, cfg, log, check=True):
        """Run SU2 on cfg; return whether it succeeded, or stop on failure with check."""
        cmd = ["mpirun", "-n", str(self.args.np), exe, cfg]
        with open(log, "w") as f:
            ok = subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT) == 0
        if check and not ok:
            sys.exit(f"{' '.join(cmd)} failed, see {log}")
        return ok

    def evaluate(self, x):
        """J and dJ/dx, both multiplied by --scale. A point at which the direct solver does not converge gets J
        just above the best one and the reversed gradient of the best point, so that the line search halves its step."""
        if self.last is not None and np.allclose(x, self.last[0], rtol=1e-12, atol=1e-14):
            return self.last[1], self.last[2]
        n = self.n_eval
        self.n_eval += 1
        shutil.copy(self.best_restart, self.args.restart)
        if self.args.mode == "field":
            write_column(self.args.restart, "Beta_FIML", x)
        else:
            write_weights(self.args.weights, self.weight_head, x)

        self.run(self.args.su2_cfd, self.direct_cfg, f"log_direct_{n:03d}.txt")
        hist = last_history("history.csv")
        shutil.copy("history.csv", f"history_eval_{n:03d}.csv")
        np.save(f"x_eval_{n:03d}.npy", x)
        J = hist["ComboObj"]
        beta = read_column(self.args.restart, "Beta_FIML")
        terms = ",".join(f"{hist[k]:.10e}" for k in self.args.fields)
        summary = ", ".join(f"{k} = {hist[k]:.6g}" for k in self.args.fields)

        if hist["Inner_Iter"] + 1 >= self.args.direct_iter or not np.isfinite(J):
            if self.best is None:
                sys.exit(f"eval {n}: the direct solver did not converge at the starting point, "
                         f"see log_direct_{n:03d}.txt")
            print(f"eval {n}: the direct solver did not converge in {self.args.direct_iter} iterations, "
                  f"the point is rejected ({summary})", flush=True)
            self.log.write(f"{n},{J:.10e},{terms},{beta.min():.6f},{beta.max():.6f},nan,nan\n")
            self.log.flush()
            J_best, x_best, grad_best = self.best
            J, grad = J_best + 1e-3 * abs(grad_best @ (x - x_best)), -grad_best
        else:
            grad, adj_rms = self.run_adjoint(n)
            self.log.write(f"{n},{J:.10e},{terms},{beta.min():.6f},{beta.max():.6f},"
                           f"{np.linalg.norm(grad):.6e},{adj_rms:.3f}\n")
            self.log.flush()
            print(f"eval {n}: J = {J:.6e}, {summary}", flush=True)
            if self.best is None or J < self.best[0]:
                self.best = (J, np.copy(x), grad)
                self.best_eval = n
                shutil.copy(self.args.restart, self.best_restart)
                if os.path.exists(self.args.adjoint_restart):
                    shutil.copy(self.args.adjoint_restart, self.best_adjoint)

        self.last = (np.copy(x), self.args.scale * J, self.args.scale * grad)
        return self.last[1], self.last[2]

    def finish(self):
        """Leave the restart, the weights and the outputs of the direct solver at the best point."""
        _, x, _ = self.best
        shutil.copy(self.best_restart, self.args.restart)
        if self.args.mode == "weights":
            write_weights(self.args.weights, self.weight_head, x)
        if self.best_eval != self.n_eval - 1:
            self.run(self.args.su2_cfd, self.direct_cfg, "log_direct_final.txt")
        self.log.close()
        return x


def main():
    from scipy.optimize import minimize

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-f", "--config", default="config_inversion.cfg")
    p.add_argument("-n", "--np", type=int, default=8, help="MPI ranks")
    p.add_argument("--mode", choices=("field", "weights"), default="field")
    p.add_argument("--su2_cfd", default="SU2_CFD")
    p.add_argument("--su2_cfd_ad", default="SU2_CFD_AD")
    p.add_argument("--restart", default="restart_flow.csv", help="ASCII flow restart holding Beta_FIML")
    p.add_argument("--adjoint_restart", default="restart_adj_custom.csv")
    p.add_argument("--weights", default="nn_weights.dat")
    p.add_argument("--direct_iter", type=int, default=3000)
    p.add_argument("--cauchy_eps", type=float, default=1e-5,
                   help="mean relative change of ComboObj over 100 iterations at which the direct solver stops")
    p.add_argument("--adjoint_iter", type=int, default=5000)
    p.add_argument("--adjoint_reduction", type=float, default=6.0,
                   help="orders of magnitude by which rms[A_P] falls below its largest value before the adjoint stops")
    p.add_argument("--adjoint_tol", type=float,
                   help="rms[A_P] at which the adjoint stops, instead of --adjoint_reduction")
    p.add_argument("--adjoint_cfl", type=float, help="fixed CFL of the adjoint, which does not adapt it")
    p.add_argument("--adjoint_cfl_min", type=float, default=10.0,
                   help="lowest CFL at which a diverged adjoint is rerun")
    p.add_argument("--adjoint_linear_tol", type=float, default=1e-3, help="LINEAR_SOLVER_ERROR of the adjoint")
    p.add_argument("--adjoint_linear_iter", type=int, default=50, help="LINEAR_SOLVER_ITER of the adjoint")
    p.add_argument("--warm_adjoint", action="store_true",
                   help="start each adjoint from the adjoint of the best point, the first from --adjoint_restart")
    p.add_argument("--maxiter", type=int, default=20)
    p.add_argument("--scale", type=float, default=1.0, help="objective scale seen by the optimizer")
    p.add_argument("--x_scale", type=float, default=1.0,
                   help="weights mode: the optimizer works on w / x_scale, so its first step has length x_scale")
    p.add_argument("--max_step", type=float, default=0.2,
                   help="field mode: largest change of beta in the first L-BFGS-B step")
    p.add_argument("--no_volume_scaling", action="store_true",
                   help="field mode: optimize beta itself instead of sqrt(V / mean(V)) beta")
    p.add_argument("--beta_bounds", type=float, nargs=2, default=(0.0, 2.0))
    p.add_argument("--fields", nargs="*", default=["CL", "CD", "Beta_Reg"], help="history columns to log")
    p.add_argument("--log", default="inversion_history.csv")
    p.add_argument("--output", default="beta_inverted.dat")
    args = p.parse_args()

    inv = Inversion(args)
    if args.mode == "field":
        x0 = read_column(args.restart, "Beta_FIML")
        s = np.broadcast_to(1.0 if args.no_volume_scaling else volume_scale(args.restart), x0.shape)
        lo, hi = args.beta_bounds
        # The first step on bounded variables is the projected gradient step, beta - s^2 dJ/dbeta.
        _, g0 = inv.evaluate(x0)
        free = ~(((x0 <= lo) & (g0 > 0)) | ((x0 >= hi) & (g0 < 0)))
        largest = np.max(np.abs(s**2 * g0)[free], initial=0.0)
        if largest > 0:
            s = s * np.sqrt(args.max_step / largest)
        bounds = list(zip(lo / s, hi / s))
    else:
        _, x0 = read_weights(args.weights)
        s = args.x_scale
        bounds = None

    def scaled(z):
        J, grad = inv.evaluate(s * z)
        return J, s * grad

    result = minimize(scaled, x0 / s, jac=True, method="L-BFGS-B", bounds=bounds,
                      options={"maxiter": args.maxiter, "ftol": 1e-12, "gtol": 1e-14})
    print(result.message)
    x = inv.finish()
    if args.mode == "field":
        np.savetxt(args.output, x)


if __name__ == "__main__":
    main()
