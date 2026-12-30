#!/usr/bin/env python3

## \file gradient_validation.py
#  \brief Compares the discrete adjoint gradients of the Cantera channel case (h2_channel.cfg)
#         with central finite differences, to check that the derivatives of Cantera_AD are
#         coupled to the SU2 adjoint. See README.md.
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

import argparse
import csv
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# Objective name -> (config options of the adjoint run, history column of its value).
OBJECTIVES = {
    "avg_H2O": ({"OBJECTIVE_FUNCTION": "CUSTOM_OBJFUNC", "CUSTOM_OBJFUNC": "avg_H2O"}, "avg_H2O"),
    "HF": ({"OBJECTIVE_FUNCTION": "TOTAL_HEATFLUX"}, "HF"),
}


def read_config(path):
    with open(path) as f:
        return f.read().splitlines()


def write_config(base_lines, path, overrides):
    """Writes base_lines with the options of overrides replaced (continuation lines included)."""
    out, skipping = [], False
    for line in base_lines:
        if skipping:
            skipping = line.rstrip().endswith("\\")
            continue
        stripped = line.strip()
        key = stripped.split("=")[0].strip() if ("=" in stripped and not stripped.startswith("%")) else None
        if key in overrides:
            skipping = line.rstrip().endswith("\\")
            continue
        out.append(line)
    out.append("")
    out.append("% Options set by gradient_validation.py")
    out += ["{}= {}".format(k, v) for k, v in overrides.items()]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def run(cmd, cwd, log, env):
    with open(os.path.join(cwd, log), "w") as f:
        result = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=env)
    if result.returncode != 0:
        sys.exit("{} failed in {}, see {}".format(" ".join(cmd), cwd, os.path.join(cwd, log)))


def first_and_last_history(path):
    with open(path) as f:
        rows = [r for r in csv.reader(f) if r]
    header = [h.strip().strip('"') for h in rows[0]]
    as_dict = lambda row: {h: float(v) for h, v in zip(header, row) if h and v.strip()}
    return as_dict(rows[1]), as_dict(rows[-1])


def last_history(path):
    return first_and_last_history(path)[1]


def read_gradients(path):
    """Gradient file of SU2_DOT_AD: a header line, then the gradient of each design variable."""
    with open(path) as f:
        rows = [r for r in csv.reader(f) if r]
    return [float(r[-1]) for r in rows[1:]]


def find_executable(bin_dir, name):
    if bin_dir:
        exe = os.path.join(bin_dir, name)
        if os.path.isfile(exe):
            return exe
    exe = shutil.which(name)
    if exe is None:
        sys.exit("Cannot find {}: pass --bin-dir, or put it on the PATH.".format(name))
    return exe


def link_inputs(case_dir, files, solution=None):
    """Links the input files, and the primal solution to start from as SOLUTION_FILENAME."""
    links = {os.path.basename(name): name for name in files}
    if solution is not None:
        links["solution.dat"] = solution
    for dst, name in links.items():
        dst = os.path.join(case_dir, dst)
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(os.path.abspath(name), dst)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", default=os.environ.get("SU2_RUN", ""),
                        help="directory of SU2_CFD, SU2_CFD_AD, SU2_DOT_AD and SU2_DEF (default $SU2_RUN, then the PATH)")
    parser.add_argument("--config", default=os.path.join(HERE, "h2_channel.cfg"))
    parser.add_argument("--workdir", default=os.path.join(os.getcwd(), "gradient_validation"))
    parser.add_argument("--objectives", nargs="+", default=list(OBJECTIVES), choices=list(OBJECTIVES))
    parser.add_argument("--dvs", nargs="+", type=int, default=None,
                        help="indices of the design variables to check (default all)")
    # The upwind fluxes have a kink where the velocity normal to a face changes sign. Larger steps go across
    # these kinks (the flow is nearly parallel to many faces), with smaller steps the round-off error of the
    # converged solutions (about 1e-12 in avg_H2O) dominates.
    parser.add_argument("--step", type=float, default=5e-9, help="finite difference step of the bump heights [m]")
    parser.add_argument("--adjoint-iter", type=int, default=12000,
                        help="adjoint iterations, about 10 orders of residual reduction for the default case")
    parser.add_argument("--rtol", type=float, default=1e-3,
                        help="largest accepted relative difference, relative to the largest gradient of an objective")
    parser.add_argument("--mpi", default="", help='MPI launcher, e.g. "mpirun -n 4" (default serial)')
    args = parser.parse_args()

    su2_cfd = find_executable(args.bin_dir, "SU2_CFD")
    su2_cfd_ad = find_executable(args.bin_dir, "SU2_CFD_AD")
    su2_dot_ad = find_executable(args.bin_dir, "SU2_DOT_AD")
    su2_def = find_executable(args.bin_dir, "SU2_DEF")
    launcher = args.mpi.split()

    env = dict(os.environ)
    # one_step_h2.yaml is next to the config, the run directories link it too.
    env["CANTERA_DATA"] = os.pathsep.join(p for p in [HERE, env.get("CANTERA_DATA", "")] if p)

    base = read_config(args.config)
    os.makedirs(args.workdir, exist_ok=True)
    mesh = os.path.join(args.workdir, "h2_channel.su2")
    if not os.path.isfile(mesh):
        subprocess.run([sys.executable, os.path.join(HERE, "generate_mesh.py"), "--output", mesh], check=True)
    inputs = [mesh, os.path.join(HERE, "one_step_h2.yaml")]

    n_dv = len([v for v in next(l for l in base if l.startswith("DV_VALUE")).split("=")[1].split(",")])
    dvs = args.dvs if args.dvs is not None else list(range(n_dv))
    zero = ", ".join(["0.0"] * n_dv)

    # Baseline primal solution.
    primal_dir = os.path.join(args.workdir, "primal")
    os.makedirs(primal_dir, exist_ok=True)
    link_inputs(primal_dir, inputs)
    write_config(base, os.path.join(primal_dir, "primal.cfg"), {"MATH_PROBLEM": "DIRECT", "RESTART_SOL": "NO"})
    print("Baseline primal solution ...", flush=True)
    run(launcher + [su2_cfd, "primal.cfg"], primal_dir, "primal.log", env)
    baseline = last_history(os.path.join(primal_dir, "history.csv"))
    restart = os.path.join(primal_dir, "restart.dat")
    print("  rms[P] = {:.2f}, ".format(baseline["rms[P]"]) +
          ", ".join("{} = {:.10e}".format(o, baseline[OBJECTIVES[o][1]]) for o in args.objectives))

    # Discrete adjoint gradients.
    adjoint = {}
    for obj in args.objectives:
        options, _ = OBJECTIVES[obj]
        adj_dir = os.path.join(args.workdir, "adjoint_" + obj)
        os.makedirs(adj_dir, exist_ok=True)
        link_inputs(adj_dir, inputs, restart)
        overrides = dict(options)
        overrides.update({
            "MATH_PROBLEM": "DISCRETE_ADJOINT",
            "RESTART_SOL": "NO",
            "ITER": str(args.adjoint_iter),
            # A fixed number of iterations, the reduction achieved is printed below.
            "CONV_FIELD": "RMS_ADJ_PRESSURE",
            "CONV_RESIDUAL_MINVAL": "-30",
            "SCREEN_OUTPUT": "INNER_ITER WALL_TIME RMS_ADJ_PRESSURE RMS_ADJ_VELOCITY-X RMS_ADJ_ENTHALPY RMS_ADJ_SPECIES_H2 RMS_ADJ_SPECIES_H2O",
            "HISTORY_OUTPUT": "ITER RMS_RES",
        })
        write_config(base, os.path.join(adj_dir, "adjoint.cfg"), overrides)
        print("Discrete adjoint of {} ...".format(obj), flush=True)
        run(launcher + [su2_cfd_ad, "adjoint.cfg"], adj_dir, "adjoint.log", env)
        first, last = first_and_last_history(os.path.join(adj_dir, "history.csv"))
        drops = ", ".join("{} {:.1f}".format(k[4:-1], first[k] - last[k]) for k in first if k.startswith("rms[A_"))
        print("  {} iterations, orders of reduction of the residuals: {}".format(int(last["Inner_Iter"]) + 1, drops))
        run(launcher + [su2_dot_ad, "adjoint.cfg"], adj_dir, "dot.log", env)
        adjoint[obj] = read_gradients(os.path.join(adj_dir, "of_grad.csv"))

    # Central finite differences, each restarted from the baseline solution.
    fd = {obj: {} for obj in args.objectives}
    for i in dvs:
        values = {}
        for sign in (1, -1):
            name = "fd_dv{}_{}".format(i, "p" if sign > 0 else "m")
            case_dir = os.path.join(args.workdir, name)
            os.makedirs(case_dir, exist_ok=True)
            link_inputs(case_dir, inputs, restart)
            dv_value = ["0.0"] * n_dv
            dv_value[i] = repr(sign * args.step)
            write_config(base, os.path.join(case_dir, "deform.cfg"),
                         {"MATH_PROBLEM": "DIRECT", "DV_VALUE": ", ".join(dv_value), "MESH_OUT_FILENAME": "mesh_def.su2"})
            print("Finite difference, design variable {} {} ...".format(i, "+" if sign > 0 else "-"), flush=True)
            run(launcher + [su2_def, "deform.cfg"], case_dir, "deform.log", env)
            write_config(base, os.path.join(case_dir, "primal.cfg"),
                         {"MATH_PROBLEM": "DIRECT", "RESTART_SOL": "YES", "DV_VALUE": zero,
                          "MESH_FILENAME": "mesh_def.su2"})
            run(launcher + [su2_cfd, "primal.cfg"], case_dir, "primal.log", env)
            values[sign] = last_history(os.path.join(case_dir, "history.csv"))
        for obj in args.objectives:
            col = OBJECTIVES[obj][1]
            fd[obj][i] = (values[1][col] - values[-1][col]) / (2 * args.step)

    # Comparison.
    failed = False
    lines = ["objective,dv,adjoint,finite_difference,relative_difference"]
    for obj in args.objectives:
        scale = max(abs(fd[obj][i]) for i in dvs)
        print("\n{}: gradients w.r.t. the bump heights".format(obj))
        print("{:>4} {:>22} {:>22} {:>12}".format("DV", "discrete adjoint", "finite difference", "rel. diff."))
        for i in dvs:
            a, f = adjoint[obj][i], fd[obj][i]
            rel = abs(a - f) / scale
            failed |= rel > args.rtol
            print("{:>4} {:>22.12e} {:>22.12e} {:>12.3e}".format(i, a, f, rel))
            lines.append("{},{},{:.15e},{:.15e},{:.6e}".format(obj, i, a, f, rel))
    with open(os.path.join(args.workdir, "comparison.csv"), "w") as f:
        f.write("\n".join(lines) + "\n")

    if failed:
        sys.exit("\nThe adjoint and finite difference gradients differ by more than {}.".format(args.rtol))
    print("\nThe adjoint gradients match the finite differences (relative tolerance {}).".format(args.rtol))


if __name__ == "__main__":
    main()
