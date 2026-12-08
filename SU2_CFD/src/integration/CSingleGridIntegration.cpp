/*!
 * \file CSingleGridIntegration.cpp
 * \brief Single (fine) grid integration class implementation.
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

#include "../../include/integration/CSingleGridIntegration.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"


CSingleGridIntegration::CSingleGridIntegration() : CIntegration() { }

void CSingleGridIntegration::SingleGrid_Iteration(CGeometry ****geometry, CSolver *****solver_container,
                                                  CNumerics ******numerics_container, CConfig **config,
                                                  unsigned short RunTime_EqSystem, unsigned short iZone,
                                                  unsigned short iInst) {
  SU2_ZONE_SCOPED

  const unsigned short Solver_Position = config[iZone]->GetContainerPosition(RunTime_EqSystem);

  /*--- Start an OpenMP parallel region covering the entire iteration. ---*/

  SU2_OMP_PARALLEL_(if(solver_container[iZone][iInst][MESH_0][Solver_Position]->GetHasHybridParallel()))
  {

  unsigned short FinestMesh = config[iZone]->GetFinestMesh();

  CGeometry* geometry_fine = geometry[iZone][iInst][FinestMesh];
  CSolver** solvers_fine = solver_container[iZone][iInst][FinestMesh];

  /*--- CFL scaling of turbulence during the warmpup phase if FMG. ---*/
  if ((RunTime_EqSystem == RUNTIME_TURB_SYS) && (FinestMesh != MESH_0)) {
    const su2double turbReduction = SU2_TYPE::GetValue(config[iZone]->GetCFLRedCoeff_Turb());
    const su2double turbCFL = SU2_TYPE::GetValue(config[iZone]->GetCFL(FinestMesh)) * turbReduction;
    auto* turbSolver = solvers_fine[Solver_Position];

    SU2_OMP_SAFE_GLOBAL_ACCESS(turbSolver->SetCFL_Local_Stats(turbCFL);)
    SU2_OMP_FOR_STAT(roundUpDiv(geometry_fine->GetnPoint(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometry_fine->GetnPoint(); ++iPoint) {
      turbSolver->GetNodes()->SetLocalCFL(iPoint, turbCFL);
    }
    END_SU2_OMP_FOR
  }

  /*--- Preprocessing ---*/

  solvers_fine[Solver_Position]->Preprocessing(geometry_fine, solvers_fine, config[iZone],
                                               FinestMesh, 0, RunTime_EqSystem, false);

  /*--- Set the old solution ---*/

  solvers_fine[Solver_Position]->Set_OldSolution();

  /*--- Time step evaluation ---*/

  solvers_fine[Solver_Position]->SetTime_Step(geometry_fine, solvers_fine, config[iZone],
                                              FinestMesh, config[iZone]->GetTimeIter());

  /*--- Space integration ---*/

  Space_Integration(geometry_fine, solvers_fine,
                    numerics_container[iZone][iInst][FinestMesh][Solver_Position],
                    config[iZone], FinestMesh, NO_RK_ITER, RunTime_EqSystem);

  /*--- Time integration ---*/

  Time_Integration(geometry_fine, solvers_fine, config[iZone], NO_RK_ITER, RunTime_EqSystem);

  /*--- Coarse-level residuals are per-rank sums of squares unless reduced, which the smoothing
   *    early exit already does. ---*/

  if ((FinestMesh != MESH_0) && !config[iZone]->GetMGOptions().MG_Smooth_EarlyExit &&
      !config[iZone]->GetMGOptions().MG_Smooth_Output) {
    solvers_fine[Solver_Position]->SetResidual_RMS(geometry_fine, config[iZone], true);
  }

  /*--- Postprocessing ---*/

  solvers_fine[Solver_Position]->Postprocessing(geometry_fine, solvers_fine, config[iZone], FinestMesh);

  if (RunTime_EqSystem == RUNTIME_HEAT_SYS) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(solvers_fine[HEAT_SOL]->Heat_Fluxes(geometry_fine, solvers_fine, config[iZone]);)
  }

  /*--- Copy the turbulence or species variables to the coarse levels ---*/

  if (RunTime_EqSystem == RUNTIME_TURB_SYS || RunTime_EqSystem == RUNTIME_SPECIES_SYS) {

    for (unsigned short iMesh = FinestMesh; iMesh < config[iZone]->GetnMGLevels(); iMesh++) {

      SetRestricted_Solution(RunTime_EqSystem,
                             solver_container[iZone][iInst][iMesh][Solver_Position],
                             solver_container[iZone][iInst][iMesh+1][Solver_Position],
                             geometry[iZone][iInst][iMesh],
                             geometry[iZone][iInst][iMesh+1],
                             config[iZone]);

      if (RunTime_EqSystem == RUNTIME_SPECIES_SYS) {
        /*--- The flow solver on the coarse level needs the species gradient for the enthalpy diffusion. ---*/
        CSolver* species_coarse = solver_container[iZone][iInst][iMesh+1][Solver_Position];
        CGeometry* geometry_coarse = geometry[iZone][iInst][iMesh+1];
        switch (config[iZone]->GetKind_Gradient_Method()) {
          case GREEN_GAUSS: species_coarse->SetSolution_Gradient_GG(geometry_coarse, config[iZone], -1); break;
          case WEIGHTED_LEAST_SQUARES: species_coarse->SetSolution_Gradient_LS(geometry_coarse, config[iZone], -1); break;
          default: break;
        }
      }

      if (RunTime_EqSystem == RUNTIME_TURB_SYS) {
        SetRestricted_EddyVisc(solver_container[iZone][iInst][iMesh][Solver_Position],
                               solver_container[iZone][iInst][iMesh+1][Solver_Position],
                               geometry[iZone][iInst][iMesh],
                               geometry[iZone][iInst][iMesh+1],
                               config[iZone]);
      }
    }

  }

  }
  END_SU2_OMP_PARALLEL
}

void CSingleGridIntegration::SetRestricted_Solution(unsigned short RunTime_EqSystem, CSolver *sol_fine, CSolver *sol_coarse,
                                                    CGeometry *geo_fine, CGeometry *geo_coarse, CConfig *config) {
  SU2_ZONE_SCOPED

  CSolver::MultigridRestriction(*geo_fine, sol_fine->GetNodes()->GetSolution(),
                                *geo_coarse, sol_coarse->GetNodes()->GetSolution());
  sol_coarse->InitiateComms(geo_coarse, config, MPI_QUANTITIES::SOLUTION);
  sol_coarse->CompleteComms(geo_coarse, config, MPI_QUANTITIES::SOLUTION);
}
