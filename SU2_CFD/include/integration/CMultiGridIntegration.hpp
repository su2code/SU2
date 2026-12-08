/*!
 * \file CMultiGridIntegration.hpp
 * \brief Declaration of class for time integration using a multigrid method.
 * \author F. Palacios, T. Economon
 * \version 8.6.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */

#include "CIntegration.hpp"
#include "../../../Common/include/containers/container_decorators.hpp"

/*!
 * \class CMultiGridIntegration
 * \ingroup Drivers
 * \brief Class for time integration using a multigrid method.
 * \author F. Palacios
 */
class CMultiGridIntegration final : public CIntegration {
public:
  /*!
   * \brief Constructor of the class.
   */
  CMultiGridIntegration();

  /*!
   * \brief This subroutine calls the MultiGrid_Cycle and also prepare the multigrid levels and the monitoring.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] Iteration - Current iteration.
   */
  void MultiGrid_Iteration(CGeometry ****geometry, CSolver *****solver_container,
                           CNumerics ******numerics_container, CConfig **config,
                           unsigned short RunTime_EqSystem, unsigned short iZone, unsigned short iInst) override;

private:
  /*!
   * \brief FAS cycle of the turbulence equations with the flow frozen on every level. The coarse levels
   *        are left holding the restricted fine turbulence state, which is what the flow cycle reads.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Description of the numerical method.
   * \param[in] config - Definition of the particular problem.
   */
  void Turbulence_Iteration(CGeometry ****geometry, CSolver *****solver_container,
                            CNumerics ******numerics_container, CConfig **config,
                            unsigned short iZone, unsigned short iInst);

  /*!
   * \brief Implicit smoothing steps of the turbulence equations on one level of the coupled flow cycle.
   * \param[in] geometry - Geometry of the level.
   * \param[in] solvers - Solvers of the level.
   * \param[in] numerics - Turbulence numerics of the level.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Level index.
   * \param[in] nSmooth - Number of smoothing steps.
   */
  void SmoothCoupledTurbulence(CGeometry* geometry, CSolver** solvers, CNumerics** numerics, CConfig* config,
                               unsigned short iMesh, unsigned short nSmooth);

  /*!
   * \brief Skip the Jacobian in a residual-only evaluation. Scalar solvers reset the time scheme in their preprocessing.
   * \param[in] config - Definition of the particular problem.
   * \param[in] implicit - Whether the scheme was implicit.
   */
  static void SetExplicitForResidual(CConfig* config, bool implicit) {
    if (implicit) {
      SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetKind_TimeIntScheme(EULER_EXPLICIT);)
    }
  }

public:

  /*!
   * \brief Reassemble the fine flow residual, which the prolongated correction overwrote, for the volume output.
   */
  void PrepareVolumeOutput(CGeometry** geometry, CSolver*** solver_container, CNumerics**** numerics_container,
                           CConfig* config) override;

  /*!
   * \brief Record CONV_FIELD on the active Full-MG level and decide whether it is done.
   * \param[in] convFields - Name and log10 value of each monitored residual field.
   * \param[in] config - Definition of the particular problem.
   */
  void MonitorFullMG_Startup(const vector<pair<string, passivedouble> >& convFields,
                             const CConfig *config) override;

  bool GetFullMG_CFLRamp() const override { return mg_ramp_mesh0_active; }

  unsigned long GetLevelStartIter() const override { return mg_ramp_level_start_iter; }

private:
  /*!
   * \brief Perform a Full-Approximation Storage (FAS) Multigrid.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] numerics_container - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] mu - Variable for controlling the kind of multigrid algorithm.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] residualReady - The residual and time step of iMesh are already computed at its current solution.
   */
  void MultiGrid_Cycle(CGeometry ****geometry, CSolver *****solver_container,
                       CNumerics ******numerics_container, CConfig **config,
                       unsigned short iMesh, unsigned short mu, unsigned short RunTime_EqSystem,
                       unsigned short iZone, unsigned short iInst, bool residualReady);

  /*!
   * \brief Store the restricted fine-grid defect in the truncation error of the coarse grid.
   * \param[in] sol_fine - Pointer to the solution on the fine grid.
   * \param[in] sol_coarse - Pointer to the solution on the coarse grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] wallDirichlet - All variables are fixed at viscous walls, not only the velocity.
   */
  void SetRestricted_Residual(CSolver *sol_fine, CSolver *sol_coarse, CGeometry *geo_coarse, CConfig *config);

  /*!
   * \brief Subtract the coarse-grid residual from the restricted defect, which gives the forcing term.
   * \param[in] sol_coarse - Pointer to the solution on the coarse grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] wallDirichlet - All variables are fixed at viscous walls, not only the velocity.
   */
  void SetForcing_Term(CSolver *sol_coarse, CGeometry *geo_coarse, const CConfig *config, bool wallDirichlet);

  /*!
   * \brief Add the truncation error to the residual.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] flow - Flow solution.
   */
  void SetResidual_Term(CGeometry *geometry, CSolver *flow);

  /*!
   * \brief Set the value of the corrected fine grid solution.
   * \param[out] sol_fine - Pointer to the solution on the fine grid.
   * \param[in] sol_flow - Flow solver on the fine grid, which flags the points that get no correction.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetProlongated_Correction(CSolver *sol_fine, CSolver *sol_flow, CGeometry *geo_fine, CConfig *config,
                                 unsigned short iMesh);

  /*!
   * \brief Compute the gradient in coarse grid using the fine grid information.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] sol_fine - Pointer to the solution on the fine grid.
   * \param[out] sol_coarse - Pointer to the solution on the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetRestricted_Gradient(unsigned short RunTime_EqSystem, CSolver *sol_fine, CSolver *sol_coarse,
                              CGeometry *geo_fine, CGeometry *geo_coarse, CConfig *config);

  /*!
   * \brief Compute the non-dimensional parameters.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] Iteration - Current iteration.
   * \param[in] monitor - value of the non-dimensional parameters for monitoring the convergence.
   */
  void NonDimensional_Parameters(CGeometry **geometry, CSolver ***solver_container, CNumerics ****numerics_container,
                                 CConfig *config, unsigned short FinestMesh, unsigned short RunTime_EqSystem,
                                 su2double *monitor);

  /*!
   * \brief Compute the fine solution from a coarse solution.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[out] sol_fine - Pointer to the solution on the fine grid.
   * \param[in] sol_coarse - Pointer to the solution on the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the coarse mesh.
   */
  void SetProlongated_Solution(unsigned short RunTime_EqSystem, CSolver *sol_fine, CSolver *sol_coarse,
                               CGeometry *geo_fine, CGeometry *geo_coarse, CConfig *config, unsigned short iMesh);

  /*!
   * \brief Set the solution of every fine child from its coarse parent, constant or linearly reconstructed.
   * \param[in,out] sol_fine - Solver on the fine grid.
   * \param[in] sol_coarse - Solver on the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the coarse mesh.
   */
  void InterpolateSolutionToChildren(CSolver *sol_fine, CSolver *sol_coarse, CGeometry *geo_fine,
                                     CGeometry *geo_coarse, CConfig *config, unsigned short iMesh);


  /*!
   * \brief Apply post-smoothing iterations on the fine grid after prolongation.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] solver_fine - Pointer to the solver on the fine grid.
   * \param[in] numerics_fine - Description of the numerical method on the fine grid.
   * \param[in] geometry_fine - Geometrical definition of the fine grid.
   * \param[in] solver_container_fine - Container with all solvers on the fine grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iRKLimit - Number of Runge-Kutta steps.
   */
  void PostSmoothing(unsigned short RunTime_EqSystem, CSolver* solver_fine, CNumerics** numerics_fine,
                     CGeometry* geometry_fine, CSolver** solver_container_fine, CConfig *config,
                     unsigned short iMesh, unsigned short iRKLimit);

  /*!
   * \brief Apply pre-smoothing iterations on the fine grid before restriction.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] geometry - Geometrical definition of the problem (all levels).
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config_container - Definition of the particular problems.
   * \param[in] solver_fine - Pointer to the solver on the fine grid.
   * \param[in] numerics_fine - Description of the numerical method on the fine grid.
   * \param[in] geometry_fine - Geometrical definition of the fine grid.
   * \param[in] solver_container_fine - Container with all solvers on the fine grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] iZone - Index of the zone.
   * \param[in] iRKLimit - Number of Runge-Kutta steps.
   * \param[in] residualReady - The first step starts from the residual and time step already computed.
   */
  void PreSmoothing(unsigned short RunTime_EqSystem, CGeometry**** geometry, CSolver***** solver_container,
                    CConfig **config_container, CSolver* solver_fine, CNumerics** numerics_fine,
                    CGeometry* geometry_fine, CSolver** solver_container_fine, CConfig *config,
                    unsigned short iMesh, unsigned short iZone, unsigned short iRKLimit, bool residualReady);

  /*!
   * \brief Compute the fine grid correction from the coarse solution.
   * \param[out] sol_fine - Pointer to the solution on the fine grid.
   * \param[in] sol_coarse - Pointer to the solution on the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void GetProlongated_Correction(unsigned short RunTime_EqSystem, CSolver *sol_fine, CSolver *sol_coarse,
                                 CGeometry *geo_fine, CGeometry *geo_coarse, CConfig *config,
                                 unsigned short iMesh);

  /*!
   * \brief Least-squares gradient of the coarse-grid correction, limited so no child value
   * leaves the range of the coarse stencil.
   * \param[in] sol_coarse - Solver holding the correction in Solution_Old, or the solution itself.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the coarse mesh.
   * \param[in] useSolution - Differentiate Solution instead of Solution_Old.
   * \param[in] wallDirichlet - All variables are fixed at viscous walls, not only the velocity.
   */
  void ComputeProlongationGradient(CSolver *sol_coarse, CGeometry *geo_coarse, CGeometry *geo_fine,
                                   const CConfig *config, unsigned short iMesh, bool useSolution, bool wallDirichlet);

  /*!
   * \brief Least-squares coefficients of the prolongation gradient of a coarse level, which depend on the grid only.
   * Must be called by all threads.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the coarse mesh.
   */
  void BuildProlongationStencil(const CGeometry *geo_coarse, const CConfig *config, unsigned short iMesh);

  /*!
   * \brief Pass the parent value, plus the gradient times the child offset if a gradient is given, to every
   * child of the first nCoarse coarse CVs.
   * \param[in] sol_coarse - Solver on the coarse grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] gradient - Gradient per coarse CV, nullptr for constant injection.
   * \param[in] useSolution - Read Solution instead of Solution_Old.
   * \param[in] nCoarse - Number of coarse CVs to visit.
   * \param[in] store - Called with each fine point and its values.
   */
  template <class StoreFn>
  void ReconstructAtChildren(CSolver *sol_coarse, CGeometry *geo_coarse, CGeometry *geo_fine,
                             const CVectorOfMatrix *gradient, bool useSolution, unsigned long nCoarse,
                             StoreFn&& store) const;

  /*!
   * \brief Do an implicit smoothing of the prolongated correction.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] solution - Container vector with all the solutions on the finest grid.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] val_nSmooth - Number of smoothing iterations.
   * \param[in] val_smooth_coeff - Relaxation factor.
   * \param[in] config - Definition of the particular problem.
   */
  void SmoothProlongated_Correction(unsigned short RunTime_EqSystem, CSolver *solver, CGeometry *geometry,
                                    unsigned short val_nSmooth, su2double val_smooth_coeff, CConfig *config,
                                    unsigned short iMesh);

  /*!
   * \brief Restrict solution from fine grid to a coarse grid.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] sol_fine - Pointer to the solution on the fine grid.
   * \param[out] sol_coarse - Pointer to the solution on the coarse grid.
   * \param[in] geo_fine - Geometrical definition of the fine grid.
   * \param[in] geo_coarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetRestricted_Solution(unsigned short RunTime_EqSystem, CSolver *sol_fine, CSolver *sol_coarse,
                              CGeometry *geo_fine, CGeometry *geo_coarse, CConfig *config);

  /*!
   * \brief Initialize the adjoint solution using the primal problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solver_container - Container vector with all the solutions.
   * \param[in] config - Definition of the particular problem.
   * \param[in] RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in] Iteration - Current iteration.
   */
  void Adjoint_Setup(CGeometry ****geometry, CSolver *****solver_container, CConfig **config,
                     unsigned short RunTime_EqSystem, unsigned long Iteration, unsigned short iZone);

  /*!
   * \brief Adapt both restriction and prolongation damping factors from the global-trend signal.
   * \param[in,out] config          - Problem configuration.
   * \param[in]     crossCycleRatio - Current fine_d0 divided by the EMA of fine_d0.
   */
  void adaptDampingFactors(CConfig* config, passivedouble crossCycleRatio);

  /*!
   * \brief Set the CFL of every coarse multigrid level, ramping level i from the final CFL of
   * level i+1 to its own target, which CFL_NUMBER and MG_CFL_SCALING determine.
   *
   * \param[in]     geometry         - Geometrical definition of the problem.
   * \param[in,out] solver_container - Container vector with all the solutions.
   * \param[in,out] config           - Definition of the particular problem.
   * \param[in]     RunTime_EqSystem - System of equations which is going to be solved.
   * \param[in]     iZone            - Zone index.
   * \param[in]     iInst            - Instance index.
   * \param[in]     FinestMesh       - Currently active finest mesh level.
   * \param[in]     FullMG           - Whether the Full-MG cycle is active.
   * \param[in]     mesh0_ramp_window - Result of FullMG_Mesh0RampWindow, computed by the caller.
   */
  void SetCoarseGridCFL(CGeometry ****geometry, CSolver *****solver_container, CConfig **config,
                        unsigned short RunTime_EqSystem, unsigned short iZone, unsigned short iInst,
                        unsigned short FinestMesh, bool FullMG, bool mesh0_ramp_window);

  /*!
   * \brief Whether the finest grid has a Full-MG CFL ramp at all.
   * \param[in] config     - Definition of the particular problem.
   * \param[in] FinestMesh - Currently active finest mesh level.
   * \param[in] FullMG     - Whether the Full-MG cycle is active.
   */
  bool FullMG_Mesh0HasRamp(const CConfig* config, unsigned short FinestMesh, bool FullMG) const {
    return FullMG && (FinestMesh == MESH_0) && (config->GetMGOptions().MG_Startup_Iter > 0) &&
           (mg_ramp_cfl_start > 0.0);
  }

  /*!
   * \brief Whether the level-0 CFL is still climbing towards the configured number.
   */
  bool FullMG_Mesh0Ramping(const CConfig* config, unsigned short FinestMesh, bool FullMG) const {
    return FullMG_Mesh0HasRamp(config, FinestMesh, FullMG) &&
           ((config->GetInnerIter() - mg_ramp_level_start_iter) < config->GetMGOptions().MG_Startup_Iter);
  }

  /*!
   * \brief The single iteration after the ramp, which writes the configured CFL back.
   */
  bool FullMG_Mesh0RampRestore(const CConfig* config, unsigned short FinestMesh, bool FullMG) const {
    return FullMG_Mesh0HasRamp(config, FinestMesh, FullMG) &&
           ((config->GetInnerIter() - mg_ramp_level_start_iter) == config->GetMGOptions().MG_Startup_Iter);
  }

  /*!
   * \brief Whether the startup owns the level-0 CFL this iteration.
   */
  bool FullMG_Mesh0RampWindow(const CConfig* config, unsigned short FinestMesh, bool FullMG) const {
    return FullMG_Mesh0Ramping(config, FinestMesh, FullMG) ||
           FullMG_Mesh0RampRestore(config, FinestMesh, FullMG);
  }

  /*!
   * \brief Interpolate a scalar solver's solution onto the newly activated Full-MG level.
   * \param[in,out] sol_fine       - Solver on the level being activated.
   * \param[in]     sol_coarse     - Solver on the level handing over.
   * \param[in]     geo_fine       - Geometry of the level being activated.
   * \param[in]     geo_coarse     - Geometry of the level handing over.
   * \param[in]     config         - Definition of the particular problem.
   * \param[in]     eddy_viscosity - Carry the eddy viscosity across as well.
   * \param[in]     iMesh          - Index of the coarse mesh.
   */
  void SetProlongated_ScalarSolution(CSolver *sol_fine, CSolver *sol_coarse, CGeometry *geo_fine,
                                     CGeometry *geo_coarse, CConfig *config, bool eddy_viscosity,
                                     unsigned short iMesh);

  /*!
   * \brief Helper function for early-exit logic during pre/post-smoothing.
   * \param[in] iSmooth - Current smoothing iteration index.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] defect - Current RMS defect value.
   * \param[in] mgOpts - Reference to multigrid options.
   * \param[in] stag_tol - Stagnation tolerance value.
   * \param[in] early_exit - Whether early exit is enabled.
   * \param[out] lastRMS - Array to store RMS values [start, end].
   * \param[out] exitReason - Character for early exit reason ('T', 'S', 'A', or ' ').
   * \param[out] worstStepRatio - Worst step-to-step ratio seen.
   * \param[out] worstStep - Iteration number of worst step.
   */
  void prePostEarlyExit(unsigned short iSmooth, unsigned short iMesh,
                        passivedouble defect, const CMGOptions& mgOpts,
                        passivedouble stag_tol, bool early_exit,
                        passivedouble lastRMS[2], char& exitReason,
                        passivedouble& worstStepRatio, unsigned short& worstStep);

  /*--- CConfig rejects a larger MGLEVEL, so the per-level arrays below always fit. ---*/
  static constexpr int MAX_MG_LEVELS = MAX_MGLEVELS;

  /*--- Bounds the fixed-size stack buffers in the restriction and prolongation kernels,
   *    independently of the CSysMatrix limit of the same name. ---*/
  static constexpr unsigned short MAXNVAR = 25;
  static constexpr unsigned short MAXNDIM = 3;
  static_assert(MAXNVAR >= MAX_TRANSPORTED_SPECIES, "MAXNVAR (size of the multigrid transfer buffers) must be at least MAX_TRANSPORTED_SPECIES.");

  /*--- Early-exit smoothing state (shared across OMP threads via master write + barrier). ---*/
  bool mg_early_exit_flag = false;           /*!< \brief Shared flag for early exit across OMP threads. */
  passivedouble mg_initial_smooth_rms = 0.0; /*!< \brief Initial RMS residual before current smoothing phase (FAS). */
  passivedouble mg_prev_smooth_rms = 0.0;    /*!< \brief RMS residual from previous smoothing step; used for stagnation detection. */
  passivedouble mg_fine_rms_ema = 0.0;       /*!< \brief EMA of fine-grid pre-smooth RMS across cycles; cross-cycle trend signal. */
  passivedouble last_crossCycleRatio = 1.0;  /*!< \brief crossCycleRatio from the most recent cycle; stored for display only. */

  /*--- Diagnostics of MG_SMOOTH_OUTPUT, with work in finest-grid equivalents. ---*/
  passivedouble mg_prev_cycle_defect = 0.0;            /*!< \brief Finest-level defect after the previous cycle's pre-smoothing. */
  passivedouble mg_work_weight[MAX_MG_LEVELS+1] = {};  /*!< \brief Points of each level over those of the finest grid. */
  passivedouble mg_work_residual = 0.0;                /*!< \brief Accumulated residual evaluations. */
  passivedouble mg_work_linear = 0.0;                  /*!< \brief Accumulated linear solver iterations. */

  /*!
   * \brief Add one residual evaluation and its linear iterations on a level to the work counters.
   */
  void AddWork(const CConfig* config, unsigned short iMesh, unsigned long linIters) {
    mg_work_residual += mg_work_weight[iMesh];
    if (config->GetKind_TimeIntScheme() == EULER_IMPLICIT) mg_work_linear += mg_work_weight[iMesh] * linIters;
  }

  /*--- Actual iteration counts per MG level, filled each cycle for the compact output summary. ---*/
  unsigned short lastPreSmoothIters[MAX_MG_LEVELS+1] = {};
  unsigned short lastPostSmoothIters[MAX_MG_LEVELS+1] = {};
  unsigned short lastCorrecSmoothIters[MAX_MG_LEVELS+1] = {};
  /*--- Early-exit reason per level: 'T'=threshold, 'S'=stagnation, ' '=ran to completion. ---*/
  char lastPreSmoothExitReason[MAX_MG_LEVELS+1]  = {};
  char lastPostSmoothExitReason[MAX_MG_LEVELS+1] = {};

  /*--- Per-level start/end RMS residual for adaptive damping. ---*/
  passivedouble lastPreSmoothRMS[MAX_MG_LEVELS+1][2] = {};
  passivedouble lastPostSmoothRMS[MAX_MG_LEVELS+1][2] = {};
  passivedouble lastCorrecSmoothRMS[MAX_MG_LEVELS+1][2] = {};

  /*--- Per-level worst step-to-step amplification seen inside a smoothing phase.
   *    step==0 means no intra-smoother ratio was available (fewer than 2 sweeps). ---*/
  passivedouble lastPreSmoothWorstStepRatio[MAX_MG_LEVELS+1] = {};
  passivedouble lastPostSmoothWorstStepRatio[MAX_MG_LEVELS+1] = {};
  unsigned short lastPreSmoothWorstStep[MAX_MG_LEVELS+1] = {};
  unsigned short lastPostSmoothWorstStep[MAX_MG_LEVELS+1] = {};

  /*--- Linear solver iterations and final relative residual of each smoothing step, per level. ---*/
  struct LinSolInfo {
    unsigned long iters;
    passivedouble res;
  };
  std::vector<LinSolInfo> lastPreLinSol[MAX_MG_LEVELS+1];
  std::vector<LinSolInfo> lastPostLinSol[MAX_MG_LEVELS+1];

  /*! \brief FinestMesh observed on the previous call; 0 also serves as the sentinel forcing a
   *  reset on the first call, since a FULL cycle starts at FinestMesh == nMGLevels > 0. */
  unsigned short mg_ramp_last_FinestMesh = 0;
  unsigned long mg_ramp_level_start_iter = 0; /*!< \brief InnerIter the active FMG level became active at. */
  passivedouble mg_ramp_cfl_start = 0.0;      /*!< \brief CFL the level below handed over; 0 before a promotion. */
  bool mg_ramp_mesh0_active = false;          /*!< \brief Whether the level-0 CFL ramp is still climbing. */

  su2double mg_damp_restric_initial = -1.0; /*!< \brief MG_DAMP_RESTRICTION as configured; negative if not captured. */
  su2double mg_damp_prolong_initial = 0.0;  /*!< \brief MG_DAMP_PROLONGATION as configured. */

  /*! \brief Why the active level was last promoted, for the report message. */
  enum class MGStartupPromote { NONE, BUDGET, CONVERGENCE, STAGNATION };
  MGStartupPromote mg_startup_promote_reason = MGStartupPromote::NONE;

  /*! \brief Limited least-squares gradient of the correction, indexed by coarse level.
   *  Allocated on first use, only when MG_LINEAR_PROLONGATION is on. */
  vector<CVectorOfMatrix> prolongGradient;

  /*! \brief Per coarse level, the gradient is the sum over the neighbours of coeff times the difference to
   *  them, nDim coefficients per neighbour in the order of GetPoints. */
  struct CProlongStencil {
    vector<unsigned long> offset; /*!< \brief Start of each coarse CV's coefficients. */
    vector<su2double> coeff;      /*!< \brief Zero for a CV that keeps the constant operator. */
    vector<char> onWall;          /*!< \brief CVs on a wall or symmetry plane, whose velocity gradient is dropped. */
  };
  vector<CProlongStencil> prolongStencil;
  vector<vector<passivedouble>> correctionWeight; /*!< \brief Per level, weight of the correction near wall ends. */
  unsigned long correctionWeightVersion = std::numeric_limits<unsigned long>::max(); /*!< \brief Wall-end flag version the weights belong to. */
  CSysVector<su2double> correctionHops;           /*!< \brief Coarse CVs from the nearest wall end, a CSysVector for its halo exchange. */

  /*!
   * \brief Weight each level's prolongated correction from zero where a wall ends to one a few coarse CVs away.
   * Must be called by all threads.
   * \param[in] geometry - Geometry of all levels of this zone and instance.
   * \param[in] flowNodes - Flow variables of the finest grid, which flag the wall ends.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeCorrectionWeights(CGeometry** geometry, const CVariable* flowNodes, const CConfig* config);

  /*! \brief Coarse cells per level whose gradient fit is too ill-conditioned and keep the constant
   *  operator, and whether that level has been reported. */
  unsigned long prolongIllConditioned[MAX_MG_LEVELS + 1] = {};
  bool prolongReported[MAX_MG_LEVELS + 1] = {};

  vector<passivedouble> mg_startup_conv_start; /*!< \brief Field values when the active level became active. */
  vector<passivedouble> mg_startup_conv_prev;  /*!< \brief Field values on the previous iteration. */
  unsigned long mg_startup_stall_count = 0;    /*!< \brief Consecutive iterations without useful reduction. */

};
