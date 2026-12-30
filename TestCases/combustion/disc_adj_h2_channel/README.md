# Discrete adjoint of the Cantera coupling: gradient validation

A lean hydrogen-air mixture (equivalence ratio 0.15, 600 K, 2 m/s) flows along a wall at
1100 K and reacts in its thermal boundary layer. Three smooth bumps on the wall
(`SURFACE_BUMP`) are the design variables. Two objectives are differentiated:

* `avg_H2O`, the mass-flow-averaged H2O mass fraction at the outlet. H2O is produced only by
  the chemistry, so this gradient goes through the Cantera reaction rates, together with
  the thermodynamics and transport.
* `HF`, the total heat flux into the wall, which goes through the Cantera conductivity and
  the species enthalpy diffusion.

`gradient_validation.py` computes the gradients with the discrete adjoint
(`SU2_CFD_AD` and `SU2_DOT_AD`) and with central finite differences (`SU2_DEF` and
`SU2_CFD`), prints both, and exits with an error if they differ by more than `--rtol`
(default 1e-3, relative to the largest gradient of each objective).

The mechanism `one_step_h2.yaml` is a one-step global reaction (Marinov 1995 rate,
GRI-Mech 3.0 thermodynamic and transport data). With the radicals of a detailed
mechanism such as `h2o2.yaml`, the steady solver stalls at a residual level that is
too high for finite differences.

`CANTERA_CORRECTION_VELOCITY` is on, so that the gradients also go through the correction of
the species diffusion fluxes. The validation passes with it off too.

## Building SU2 with the AD build of Cantera

The adjoint needs Cantera built with CoDiPack types (the `Cantera_AD` fork, submodule
`subprojects/cantera_ad`). Configuring with both options builds it automatically, next to
the regular Cantera used by `SU2_CFD`:

```bash
./meson.py setup build -Denable-autodiff=true -Denable-cantera=true --prefix=$PWD/install
./ninja -C build install
```

* `meson.py` downloads `subprojects/cantera_ad` when both options are given. Otherwise run
  `./preconfigure.py --with-cantera-ad` (or `git submodule update --init --recursive
  subprojects/cantera_ad`).
* The AD build of Cantera requires SCons running on Python 3.12 or newer. If the `scons`
  on the `PATH` uses an older Python, point to another one:
  `-Dcantera-scons=/path/to/venv/bin/scons`.
* If SCons cannot find Boost, add `-Dcantera-boost-inc-dir=/path/to/boost/include`
  (e.g. `/opt/homebrew/opt/boost/include` on macOS with Homebrew).
* Cantera_AD uses `codi::RealReverse`, so the AD build must keep the default
  `-Dcodi-tape=JacobianLinear` and cannot use `-Dwith-omp=true`; meson stops with an
  error otherwise. The forward mode build (`-Denable-directdiff=true`) does not support
  Cantera.
* Cantera_AD is compiled with SU2's own CoDiPack (`externals/codi`) so that both codes
  record on the same tape.
* The mechanism files of Cantera are installed in `<build>/cantera_install/data` and
  `<build>/cantera_ad_install/data`. Set `CANTERA_DATA` to one of them if a mechanism
  such as `h2o2.yaml` is not found.

## Running the validation

```bash
python3 gradient_validation.py --bin-dir $SU2_RUN --workdir ./gradient_validation
```

`--bin-dir` must contain `SU2_CFD`, `SU2_CFD_AD`, `SU2_DOT_AD` and `SU2_DEF` (by default
`$SU2_RUN`, then the `PATH`). The script writes the mesh (`generate_mesh.py`), converges
the baseline, runs one adjoint per objective, and then two deformed primal solutions per
design variable, restarted from the baseline. Each adjoint runs a fixed number of iterations,
`--adjoint-iter` (default 12000, about 10 orders of residual reduction), and the reduction
reached is printed. `--objectives`, `--dvs` and `--step` (bump height, default 5e-9 m)
restrict or tune the check, `--mpi "mpirun -n 4"` runs in
parallel. The results are written to `comparison.csv` in the work directory.

`h2_channel.cfg` is set up for the discrete adjoint, the script changes `MATH_PROBLEM` to run
the primal solver.

The primal solver needs a CFL number of 10: larger values, a richer mixture or a hotter
inlet make the reacting boundary layer run away and diverge.

The Cantera fluid model also has a unit test of its AD derivatives against finite
differences, `UnitTests/SU2_CFD/fluid/CFluidCantera_tests_AD.cpp` (in `test_driver_AD`,
tags `[AD tests][Reacting_flow]`).

## Regression test

`parallel_regression_AD.py` runs 11 iterations of the adjoint of `avg_H2O` with `h2_channel.cfg`
(`discadj_cantera_h2_channel`), and then `SU2_DOT_AD` on its output (`dot_cantera_h2_channel`).
It only compares with stored values, and the gradient is that of an unconverged adjoint. The
mesh, the converged primal solution (`solution.dat`) and the reference gradient
(`of_grad.csv.ref`) are in the repository https://github.com/su2code/TestCases. The first two
come from `gradient_validation.py`: `h2_channel.su2` and `primal/restart.dat` in its work
directory. They have to be updated if the case or the numerics of the primal solver change.

## Results

Output of the script with the default settings (baseline converged to rms[P] = -18.5,
about 10 orders of reduction of the adjoint residuals). With `--mpi "mpirun -n 4"` (about 4
minutes) the relative differences are the same to two digits.

| Objective | DV | Discrete adjoint | Finite difference | Difference / largest gradient |
|-----------|----|------------------|-------------------|-------------------------------|
| avg_H2O   | 0  |  5.597990e-02    |  5.603333e-02     | 4.6e-04 |
| avg_H2O   | 1  |  1.004415e-01    |  1.003823e-01     | 5.0e-04 |
| avg_H2O   | 2  |  1.174209e-01    |  1.173310e-01     | 7.7e-04 |
| HF        | 0  | -8.756524e+03    | -8.754601e+03     | 6.0e-05 |
| HF        | 1  |  3.228714e+04    |  3.228501e+04     | 6.6e-05 |
| HF        | 2  |  2.694544e+04    |  2.694209e+04     | 1.0e-04 |

The differences that remain come from the finite differences, the step is a compromise:

* Larger steps go across kinks of the upwind fluxes (the velocity normal to a face changes
  sign). With 1e-8 m the gradient of avg_H2O with respect to DV 2 is already 1.8e-03 off.
* Smaller steps are limited by the round-off error of the converged solutions, up to about
  1e-12 in avg_H2O: the iterations stall slightly before the solution of the deformed mesh.
  With 1e-9 m the same gradient is 4.5e-03 off.

The gradients require the derivatives of the upwind flux with respect to the face normals also
on faces aligned with the axes, such as the inlet of this channel (`CUpwFDSInc_Flow` in
`fds.cpp`). When they are lost the gradients of avg_H2O are 4 to 14 % off, and that of HF with
respect to DV 0 is 11 % off (each relative to its own value, with the correction velocity off).
