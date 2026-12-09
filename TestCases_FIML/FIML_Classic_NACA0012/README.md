# FIML field inversion (classic), NACA0012

Field inversion of the SA production correction beta at every grid point, with gradients from the
discrete adjoint and L-BFGS-B from SciPy.

## Case

- **Mesh**: `n0012_225-65.su2` from the SU2 TestCases repository
  (`disc_adj_incomp_rans/naca0012`), 14,576 points.
- **Flow**: incompressible SA, same conditions as the `disc_adj_incomp_rans` NACA0012 test
  (AoA 10 deg); baseline CL = 1.0608, CD = 0.01853.
- **Numerics**: least-squares reconstruction without limiter, CFL 25 to 1000, linear solves to 0.1; the
  baseline converges to rms[P] = -13 in 340 iterations (10 s on 2 ranks).
- **Target**: CL = 0.95, a synthetic value that requires beta < 1.

## Problem

    OBJECTIVE_FUNCTION= CUSTOM_OBJFUNC
    CUSTOM_OBJFUNC= 'pow(LIFT - 0.95, 2) + 0.06 * BETA_REG'

- `KIND_TURB_MODEL= SA_FIML` with `KIND_TRAIN_NN= NONE`: beta is a field, no neural network.
- beta is read from and written to the column `Beta_FIML` of the flow restart.
- `BETA_REG` is the history output sum_i V_i (beta_i - 1)^2, V_i the dual-cell volume (group `FIML`). Any history output can enter the
  expression, for instance `DRAG` or `INVERSE_DESIGN_PRESSURE` (Cp difference to `TargetCp.dat`, group `CP_DIFF`).
- The discrete adjoint writes dJ/dbeta as `Sensitivity_Beta_FIML` to the adjoint volume output and to
  `restart_adj_custom.csv`.

## Running

1. Baseline from free stream, which writes `restart_flow.csv` with beta = 1:

       sed 's/^RESTART_SOL=.*/RESTART_SOL= NO/' config_inversion.cfg > baseline.cfg
       mpirun -n 8 SU2_CFD baseline.cfg

2. Inversion (needs `SU2_CFD` and `SU2_CFD_AD`, built with `-Denable-autodiff=true`):

       python3 ../fiml_inversion.py -n 8 --maxiter 25 --adjoint_iter 1000 --adjoint_cfl 1000

   Each evaluation runs the direct solver from the flow of the best evaluation so far, then the adjoint. The script
   logs J and the history fields given with `--fields` per evaluation to `inversion_history.csv`, keeps beta
   of every evaluation as `x_eval_NNN.npy`, and writes the final field to `beta_inverted.dat` (ordered by
   global point index).

## Gradient verification

Central differences along three directions d, at a non-uniform beta and a weight of 1e-4 on `BETA_REG`,
against g.d from the adjoint (direct runs converged to rms[P] = -12), computed with the earlier numerics
(Green-Gauss reconstruction, CFL 25) and the unweighted `BETA_REG`:

| Direction | FD, eps = 1e-2 | Adjoint | Ratio |
|---|---|---|---|
| normalized gradient | 6.842e-3 | 6.890e-3 | 0.993 |
| patch 0.3 < x < 0.9, \|y\| < 0.05 | -5.159e-3 | -5.104e-3 | 1.011 |
| random, within one chord | -7.716e-4 | -7.108e-4 | 1.086 |

The adjoint gradient changes by 0.24% between 4,000 and 16,000 adjoint iterations; the
remaining differences are finite-difference error (they grow at eps = 1e-3).

## Result

`../fiml_inversion.py -n 2 --maxiter 25 --adjoint_iter 1000 --adjoint_cfl 1000`, starting from beta = 1:

| Evaluation | J | CL | CD | BETA_REG |
|---|---|---|---|---|
| 0 | 1.228e-2 | 1.0608 | 0.01853 | 0 |
| 8 | 3.15e-4 | 0.9621 | 0.02120 | 2.83e-3 |
| 10 | 1.84e-4 | 0.9502 | 0.02180 | 3.06e-3 |
| 31 | 1.07e-4 | 0.9499 | 0.02542 | 1.78e-3 |

CL reaches the target at evaluation 10; the later evaluations lower the regularization term at the same CL.
The 32 evaluations took 61 min on 2 ranks. The first step changes beta by 0.2 at most (`--max_step`), so J falls
slowly in the first 4 evaluations. The adjoint diverged at CFL 1000 at evaluation 4 and ran at CFL 250 from
then on; from evaluation 7 it stops at the iteration limit, 3 to 6 orders below its largest residual.

beta differs from 1 by more than 0.1 at 655 points, all in the boundary layer (|y| < 0.07, x < 1.04); it is
below 0.1 at 20 points and above 1.5 at 121. A larger weight on `BETA_REG` gives a smoother, less intrusive
correction.
