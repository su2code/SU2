/*!
 * \file CRadP1Solver.cpp
 * \brief Main subroutines for solving generic radiation problems (P1, M1, discrete ordinates...)
 * \author Ruben Sanchez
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

#include "../../include/solvers/CRadSolver.hpp"
#include "../../include/variables/CRadVariable.hpp"

CRadSolver::CRadSolver() : CSolver() {
  SU2_ZONE_SCOPED

}

CRadSolver::CRadSolver(CGeometry* geometry, CConfig *config) : CSolver() {
  SU2_ZONE_SCOPED

  Absorption_Coeff = config->GetAbsorption_Coeff();
  Scattering_Coeff = config->GetScattering_Coeff();

  Absorption_Coeff = max(Absorption_Coeff,0.01);

}

void CRadSolver::LoadRestart(CGeometry **geometry, CSolver ***solver, CConfig *config, int val_iter, bool val_update_geo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/

  string restart_filename = config->GetSolution_FileName();
  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  if (config->GetRead_Binary_Restart()) {
    restart_filename = config->GetFilename(restart_filename, ".dat", val_iter);
    Read_SU2_Restart_Binary(geometry[MESH_0], config, restart_filename);
  } else {
    restart_filename = config->GetFilename(restart_filename, ".csv", val_iter);
    Read_SU2_Restart_ASCII(geometry[MESH_0], config, restart_filename);
  }

  int counter = 0;
  long iPoint_Local = 0;
  unsigned long iPoint_Global = 0;
  unsigned long iPoint_Global_Local = 0;

  /*--- Match the solution name written by CFlowIncOutput, independently of the other solvers. ---*/
  const vector<string> names = {"Radiative_Energy(P1)"};
  const auto columns = GetRestartFieldIndices(names);
  for (auto i = 0u; i < nVar; ++i)
    if (columns[i] < 0) SU2_MPI::Error("Missing " + names[i] + " in " + restart_filename, CURRENT_FUNCTION);

  /*--- Load data from the restart into correct containers. ---*/

  counter = 0;
  for (iPoint_Global = 0; iPoint_Global < geometry[MESH_0]->GetGlobal_nPointDomain(); iPoint_Global++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPoint_Local = geometry[MESH_0]->GetGlobal_to_Local_Point(iPoint_Global);

    if (iPoint_Local > -1) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      const auto index = counter * Restart_Vars[1];
      for (auto iVar = 0u; iVar < nVar; ++iVar) Solution[iVar] = Restart_Data[index + columns[iVar]];
      nodes->SetSolution(iPoint_Local, Solution);
      iPoint_Global_Local++;

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- Detect a wrong solution file ---*/

  if (iPoint_Global_Local < nPointDomain) {
    SU2_MPI::Error(string("The solution file ") + restart_filename + string(" doesn't match with the mesh file!\n") +
                   string("It could be empty lines at the end of the file."), CURRENT_FUNCTION);
  }

  /*--- MPI communication ---*/
  solver[MESH_0][RAD_SOL]->InitiateComms(geometry[MESH_0], config, MPI_QUANTITIES::SOLUTION);
  solver[MESH_0][RAD_SOL]->CompleteComms(geometry[MESH_0], config, MPI_QUANTITIES::SOLUTION);

  /*--- Preprocess the fluid solver to compute the primitive variables ---*/
  config->SetLoadingRestart(true);
  solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, true);
  config->SetLoadingRestart(false);

  /*--- Postprocess the radiation solver to compute the source term that goes into the fluid equations ---*/
  solver[MESH_0][RAD_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);

  /*--- Delete the class memory that is used to load the restart. ---*/

  Restart_Vars = decltype(Restart_Vars){};
  Restart_Data = decltype(Restart_Data){};
}
