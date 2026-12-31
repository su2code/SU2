#!/usr/bin/env python3
"""Check the FIML adjoint gradient against a central finite difference of the converged direct solution.

--mode field:   beta at every point (KIND_TRAIN_NN= NONE), gradient Sensitivity_Beta_FIML.
--mode weights: network weights in nn_weights.dat (KIND_TRAIN_NN= WEIGHTS), gradient nn_weights_grad.dat.

The direct solver converges from the restart of the configuration, the adjoint runs on that solution, and the
direction is the steepest descent of the optimizer (volume scaled in field mode). Two direct runs at +/- eps along
it give the finite difference, for each eps. After "Begin Solver" follows one SU2 screen line per eps: derivative
from the adjoint, from the finite difference, and their relative difference.
"""

import argparse
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fiml_inversion import last_history, read_column, read_weights, write_column, write_config, write_weights  # noqa: E402


def run(cmd, log):
    if os.system(f"{cmd} > {log} 2>&1") != 0:
        sys.exit(f"{cmd} failed, see {log}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("config")
    p.add_argument("--mode", choices=("field", "weights"), default="field")
    p.add_argument("--launch", default="mpirun -n 2", help="MPI launcher, empty for serial")
    p.add_argument("--su2_cfd", default="SU2_CFD_AD", help="solver of the direct runs")
    p.add_argument("--su2_cfd_ad", default="SU2_CFD_AD")
    p.add_argument("--direct_iter", type=int, default=2000)
    p.add_argument("--direct_tol", type=float, default=-15, help="log10 of rms[P] at which the direct runs stop")
    p.add_argument("--adjoint_iter", type=int, default=2000)
    p.add_argument("--adjoint_tol", type=float, default=-11, help="log10 of rms[A_P] at which the adjoint stops")
    p.add_argument("--adjoint_cfl", type=float, help="fixed CFL of the adjoint")
    p.add_argument("--adjoint_linear_tol", type=float, default=1e-3, help="LINEAR_SOLVER_ERROR of the adjoint")
    p.add_argument("--adjoint_linear_iter", type=int, default=50, help="LINEAR_SOLVER_ITER of the adjoint")
    p.add_argument("--eps", type=float, nargs="+", default=[1e-2],
                   help="largest change of beta (field) or of a weight, one central difference per value")
    p.add_argument("--reuse", action="store_true", help="keep gc_base.csv and the adjoint of an earlier run")
    a = p.parse_args()

    direct = {"MATH_PROBLEM": "DIRECT", "RESTART_SOL": "YES", "ITER": str(a.direct_iter),
              "CONV_FIELD": "RMS_PRESSURE", "CONV_RESIDUAL_MINVAL": str(a.direct_tol), "CONV_STARTITER": "10",
              "OUTPUT_FILES": "RESTART_ASCII", "WRT_RESTART_COMPACT": "NO", "CONV_FILENAME": "gc_history",
              "HISTORY_OUTPUT": "ITER, RMS_RES, COMBO", "SCREEN_OUTPUT": "INNER_ITER, RMS_PRESSURE, RMS_NU_TILDE, COMBO"}
    if a.mode == "weights":
        direct["ITER_START_NN"] = "1"
    launch = f"{a.launch} " if a.launch else ""

    # Converged direct solution of the configuration, written as an ASCII restart.
    write_config(a.config, "gc_direct.cfg", {**direct, "RESTART_FILENAME": "gc_base"})
    if not a.reuse:
        run(f"{launch}{a.su2_cfd} gc_direct.cfg", "gc_direct.log")

    adjoint = {"MATH_PROBLEM": "DISCRETE_ADJOINT", "RESTART_SOL": "NO", "ITER": str(a.adjoint_iter),
               "SOLUTION_FILENAME": "gc_base", "READ_BINARY_RESTART": "NO", "CONV_FIELD": "RMS_ADJ_PRESSURE",
               "CONV_RESIDUAL_MINVAL": str(a.adjoint_tol), "OUTPUT_FILES": "RESTART_ASCII",
               "RESTART_ADJ_FILENAME": "gc_adjoint", "CONV_FILENAME": "gc_history_adjoint"}
    if a.adjoint_cfl:
        adjoint.update({"CFL_NUMBER": str(a.adjoint_cfl), "CFL_ADAPT": "NO"})
    # The adjoint iteration stalls when the linear solves are loose.
    adjoint.update({"LINEAR_SOLVER_ERROR": str(a.adjoint_linear_tol),
                    "LINEAR_SOLVER_ITER": str(a.adjoint_linear_iter)})
    write_config(a.config, "gc_adjoint.cfg", adjoint)
    if not a.reuse:
        run(f"{launch}{a.su2_cfd_ad} gc_adjoint.cfg", "gc_adjoint.log")

    head = None
    if a.mode == "field":
        x0 = read_column("gc_base.csv", "Beta_FIML")
        volume = read_column("gc_base.csv", "FIML_Volume")
        grad = read_column("gc_adjoint_custom.csv", "Sensitivity_Beta_FIML")
        direction = grad / volume
    else:
        shutil.copy("nn_weights.dat", "gc_nn_weights_original.dat")
        head, x0 = read_weights("nn_weights.dat")
        grad = np.loadtxt("nn_weights_grad.dat")
        direction = grad.copy()
    direction /= np.abs(direction).max()
    derivative = grad @ direction

    rows = []
    try:
        for eps in a.eps:
            J = {}
            for sign in (1, -1):
                x = x0 + sign * eps * direction
                if a.mode == "field":
                    shutil.copy("gc_base.csv", "gc_perturbed.csv")
                    write_column("gc_perturbed.csv", "Beta_FIML", x)
                else:
                    write_weights("nn_weights.dat", head, x)
                write_config(a.config, "gc_perturbed.cfg", {
                    **direct, "SOLUTION_FILENAME": "gc_perturbed" if a.mode == "field" else "gc_base",
                    "READ_BINARY_RESTART": "NO", "RESTART_FILENAME": "gc_perturbed_out"})
                run(f"{launch}{a.su2_cfd} gc_perturbed.cfg", f"gc_perturbed_{eps:g}_{'plus' if sign > 0 else 'minus'}.log")
                J[sign] = last_history("gc_history.csv")["ComboObj"]
            fd = (J[1] - J[-1]) / (2.0 * eps)
            rows.append((eps, eps * derivative, eps * fd, abs(derivative - fd) / abs(fd)))
            print(f"eps {eps:g}: adjoint {eps * derivative:.10e}, finite difference {eps * fd:.10e}, "
                  f"relative difference {rows[-1][3]:.3e}", flush=True)
    finally:
        if a.mode == "weights":
            shutil.move("gc_nn_weights_original.dat", "nn_weights.dat")

    print("------------------------------ Begin Solver -----------------------------")
    for i, (eps, derivative, fd, error) in enumerate(rows):
        print(f"|{i:>12d}|{derivative:>12.6e}|{fd:>12.6e}|{error:>12.6f}|")


if __name__ == "__main__":
    main()
