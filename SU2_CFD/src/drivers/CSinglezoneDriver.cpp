/*!
 * \file driver_direct_singlezone.cpp
 * \brief The main subroutines for driving single-zone problems.
 * \author R. Sanchez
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

#include "../../include/drivers/CSinglezoneDriver.hpp"
#include "../../include/definition_structure.hpp"
#include "../../include/output/COutput.hpp"
#include "../../include/iteration/CIteration.hpp"
#include "../../include/adaptive_metric/adaptiveMetricUtils.hpp"

CSinglezoneDriver::CSinglezoneDriver(char* confFile,
                       unsigned short val_nZone,
                       SU2_Comm MPICommunicator) : CDriver(confFile,
                                                          val_nZone,
                                                          MPICommunicator,
                                                          false) {

  /*--- Initialize the counter for TimeIter ---*/
  TimeIter = 0;

  /*--- Resolve and allocate metric sensor arrays if metric computation is enabled.
   *    Done here so the arrays are ready regardless of whether the C++ StartSolver()
   *    main loop or the Python wrapper (Preprocess/Run/Postprocess) is used. ---*/
  if (config_container[ZONE_0]->GetAdaptiveMetricParsedOptions().compute) {
    if (rank == MASTER_NODE)
      cout << "Resolving adaptive metric sensor indices." << endl;

    /*--- CConfig guarantees at least one sensor, and unknown names are an error. ---*/
    auto solver = solver_container[ZONE_0][INST_0][MESH_0];
    AdaptiveMetricUtils::ResolveSensorIndices(config_container[ZONE_0], geometry_container[ZONE_0][INST_0][MESH_0],
                                              solver);
    AdaptiveMetricUtils::InitializeAdaptiveMetric(solver);
    if (rank == MASTER_NODE)
      cout << "Successfully resolved " << AdaptiveMetricUtils::TotalNumSensors(solver) << " adaptive metric sensors."
           << endl;
  }
}

CSinglezoneDriver::~CSinglezoneDriver() = default;

void CSinglezoneDriver::StartSolver() {
  SU2_ZONE_SCOPED

  StartTime = SU2_MPI::Wtime();

  config_container[ZONE_0]->Set_StartTime(StartTime);

  /*--- Main external loop of the solver. Runs for the number of time steps required. ---*/

  if (rank == MASTER_NODE)
    cout << endl <<"------------------------------ Begin Solver -----------------------------" << endl;

  if (rank == MASTER_NODE){
    cout << endl <<"Simulation Run using the Single-zone Driver" << endl;
    if (driver_config->GetTime_Domain())
      cout << "The simulation will run for "
           << driver_config->GetnTime_Iter() - config_container[ZONE_0]->GetRestart_Iter() << " time steps." << endl;
  }

  /*--- Set the initial time iteration to the restart iteration. ---*/
  if (config_container[ZONE_0]->GetRestart() && driver_config->GetTime_Domain())
    TimeIter = config_container[ZONE_0]->GetRestart_Iter();

  /*--- Run the problem until the number of time iterations required is reached. ---*/
  /*--- or until a SIGTERM signal stops the loop. We catch SIGTERM and exit gracefully ---*/
  while ( TimeIter < config_container[ZONE_0]->GetnTime_Iter()) {
    /*--- Perform some preprocessing before starting the time-step simulation. ---*/

    Preprocess(TimeIter);

    /*--- Run a time-step iteration of the single-zone problem. ---*/

    Run();

    /*--- Perform some postprocessing on the solution before the update ---*/

    Postprocess();

    /*--- Update the solution for dual time stepping strategy ---*/

    Update();

    /*--- Monitor the computations after each iteration. ---*/

    Monitor(TimeIter);

    /*--- Finalize the time-integrated adaptive metric before the last output. ---*/

    if (StopCalc) FinalizeAdaptiveMetric();

    /*--- Output the solution in files. ---*/

    Output(TimeIter);

    /*--- If the convergence criteria has been met, terminate the simulation. ---*/

    if (StopCalc) break;

    TimeIter++;

  }

  CheckPressureOutletFallbacks();
}

void CSinglezoneDriver::Preprocess(unsigned long TimeIter) {
  SU2_ZONE_SCOPED

  /*--- Set the current time iteration in the config and also in the driver
   * because the python interface doesn't offer an explicit way of doing it. ---*/

  this->TimeIter = TimeIter;
  config_container[ZONE_0]->SetTimeIter(TimeIter);

  /*--- Store the current physical time in the config container, as
   this can be used for verification / MMS. This should also be more
   general once the drivers are more stable. ---*/

  if (config_container[ZONE_0]->GetTime_Marching() != TIME_MARCHING::STEADY)
    config_container[ZONE_0]->SetPhysicalTime(static_cast<su2double>(TimeIter)*config_container[ZONE_0]->GetDelta_UnstTimeND());
  else
    config_container[ZONE_0]->SetPhysicalTime(0.0);


  /*--- Set the initial condition for EULER/N-S/RANS ---------------------------------------------*/
  if (config_container[ZONE_0]->GetFluidProblem()) {
    solver_container[ZONE_0][INST_0][MESH_0][FLOW_SOL]->SetInitialCondition(geometry_container[ZONE_0][INST_0],
                                                                            solver_container[ZONE_0][INST_0],
                                                                            config_container[ZONE_0], TimeIter);
  }
  if (config_container[ZONE_0]->GetKind_Species_Model() != SPECIES_MODEL::NONE) {
    solver_container[ZONE_0][INST_0][MESH_0][SPECIES_SOL]->SetInitialCondition(geometry_container[ZONE_0][INST_0],
                                                                                solver_container[ZONE_0][INST_0],
                                                                                config_container[ZONE_0], TimeIter);
  }
  else if (config_container[ZONE_0]->GetHeatProblem()) {
    /*--- Set the initial condition for HEAT equation ---------------------------------------------*/
    solver_container[ZONE_0][INST_0][MESH_0][HEAT_SOL]->SetInitialCondition(geometry_container[ZONE_0][INST_0],
                                                                            solver_container[ZONE_0][INST_0],
                                                                            config_container[ZONE_0], TimeIter);
  }

  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Compute the initial metric tensor if performing an unsteady restart. ---*/
  /*--- The metric at RestartIter-1 is the endpoint of sub-interval i-1, and the
        initial metric of sub-interval i, so we calculate it after setting the
        initial condition. ---*/
  if (config_container[ZONE_0]->GetTime_Domain() &&
      config_container[ZONE_0]->GetAdaptiveMetricParsedOptions().compute &&
      config_container[ZONE_0]->GetRestart() &&
      TimeIter == config_container[ZONE_0]->GetRestart_Iter()) {
    ComputeAdaptiveMetricField(true);
  }

  /*--- Run a predictor step ---*/
  if (config_container[ZONE_0]->GetPredictor())
    iteration_container[ZONE_0][INST_0]->Predictor(output_container[ZONE_0], integration_container, geometry_container, solver_container,
        numerics_container, config_container, surface_movement, grid_movement, FFDBox, ZONE_0, INST_0);

  /*--- Perform a dynamic mesh update if required. ---*/
  /*--- For the Disc.Adj. of a case with (rigidly) moving grid, the appropriate
          mesh cordinates are read from the restart files. ---*/
  if (!(config_container[ZONE_0]->GetGrid_Movement() && config_container[ZONE_0]->GetDiscrete_Adjoint()))
    DynamicMeshUpdate(TimeIter);

}

void CSinglezoneDriver::Run() {
  SU2_ZONE_SCOPED

  unsigned long OuterIter = 0;
  config_container[ZONE_0]->SetOuterIter(OuterIter);

  /*--- Iterate the zone as a block, either to convergence or to a max number of iterations ---*/
  iteration_container[ZONE_0][INST_0]->Solve(output_container[ZONE_0], integration_container, geometry_container, solver_container,
        numerics_container, config_container, surface_movement, grid_movement, FFDBox, ZONE_0, INST_0);

}

void CSinglezoneDriver::Postprocess() {
  SU2_ZONE_SCOPED

  iteration_container[ZONE_0][INST_0]->Postprocess(output_container[ZONE_0], integration_container, geometry_container, solver_container,
      numerics_container, config_container, surface_movement, grid_movement, FFDBox, ZONE_0, INST_0);

  /*--- A corrector step can help preventing numerical instabilities ---*/

  if (config_container[ZONE_0]->GetRelaxation())
    iteration_container[ZONE_0][INST_0]->Relaxation(output_container[ZONE_0], integration_container, geometry_container, solver_container,
        numerics_container, config_container, surface_movement, grid_movement, FFDBox, ZONE_0, INST_0);

  /*--- Compute metric for anisotropic mesh adaptation ---*/

  if (config_container[ZONE_0]->GetAdaptiveMetricParsedOptions().compute)
    ComputeAdaptiveMetricField();

}

void CSinglezoneDriver::Update() {
  SU2_ZONE_SCOPED

  iteration_container[ZONE_0][INST_0]->Update(output_container[ZONE_0], integration_container, geometry_container,
        solver_container, numerics_container, config_container,
        surface_movement, grid_movement, FFDBox, ZONE_0, INST_0);

}

void CSinglezoneDriver::Output(unsigned long TimeIter) {
  SU2_ZONE_SCOPED

  /*--- Time the output for performance benchmarking. ---*/

  StopTime = SU2_MPI::Wtime();

  UsedTimeCompute += StopTime-StartTime;

  StartTime = SU2_MPI::Wtime();

  bool wrote_files = output_container[ZONE_0]->SetResultFiles(geometry_container[ZONE_0][INST_0][MESH_0],
                                                               config_container[ZONE_0],
                                                               solver_container[ZONE_0][INST_0][MESH_0],
                                                               TimeIter, StopCalc);

  /*--- Save iteration solution for libROM ---*/
  if (config_container[MESH_0]->GetSave_libROM() && !COutput::GetResultFilesSkipped()) {
    solver_container[ZONE_0][INST_0][MESH_0][FLOW_SOL]->SavelibROM(geometry_container[ZONE_0][INST_0][MESH_0],
                                                                   config_container[ZONE_0], StopCalc);
    wrote_files = true;
  }

  if (wrote_files) {

    StopTime = SU2_MPI::Wtime();

    UsedTimeOutput += StopTime-StartTime;
    OutputCount++;
    BandwidthSum = config_container[ZONE_0]->GetRestart_Bandwidth_Agg();

    StartTime = SU2_MPI::Wtime();
  }

  config_container[ZONE_0]->Set_StartTime(StartTime);
}

void CSinglezoneDriver::DynamicMeshUpdate(unsigned long TimeIter) {
  SU2_ZONE_SCOPED

  auto iteration = iteration_container[ZONE_0][INST_0];

  /*--- Legacy dynamic mesh update - Only if GRID_MOVEMENT = YES ---*/
  if (config_container[ZONE_0]->GetGrid_Movement()) {
    iteration->SetGrid_Movement(geometry_container[ZONE_0][INST_0],surface_movement[ZONE_0],
                                grid_movement[ZONE_0][INST_0], solver_container[ZONE_0][INST_0],
                                config_container[ZONE_0], 0, TimeIter);
  }

  /*--- New solver - all the other routines in SetGrid_Movement should be adapted to this one ---*/
  /*--- Works if DEFORM_MESH = YES ---*/
  iteration->SetMesh_Deformation(geometry_container[ZONE_0][INST_0],
                                 solver_container[ZONE_0][INST_0][MESH_0],
                                 numerics_container[ZONE_0][INST_0][MESH_0],
                                 config_container[ZONE_0], RECORDING::CLEAR_INDICES);

  /*--- Update the wall distances if the mesh was deformed. ---*/
  if (config_container[ZONE_0]->GetGrid_Movement() ||
      config_container[ZONE_0]->GetDeform_Mesh()) {
    CGeometry::ComputeWallDistance(config_container, geometry_container);
  }
}

bool CSinglezoneDriver::Monitor(unsigned long TimeIter){
  SU2_ZONE_SCOPED

  unsigned long nInnerIter, InnerIter, nTimeIter;
  su2double MaxTime, CurTime;
  bool TimeDomain, InnerConvergence, TimeConvergence, FinalTimeReached, MaxIterationsReached;

  nInnerIter = config_container[ZONE_0]->GetnInner_Iter();
  InnerIter  = config_container[ZONE_0]->GetInnerIter();
  nTimeIter  = config_container[ZONE_0]->GetnTime_Iter();
  MaxTime    = config_container[ZONE_0]->GetMax_Time();
  CurTime    = output_container[ZONE_0]->GetHistoryFieldValue("CUR_TIME");

  TimeDomain = config_container[ZONE_0]->GetTime_Domain();


  /*--- Check whether the inner solver has converged --- */

  if (TimeDomain == NO){

    InnerConvergence = output_container[ZONE_0]->GetConvergence();
    MaxIterationsReached = InnerIter+1 >= nInnerIter;

    if ((MaxIterationsReached || InnerConvergence) && (rank == MASTER_NODE)) {
      cout << "\n----------------------------- Solver Exit -------------------------------" << endl;
      if (output_container[ZONE_0]->GetConvergenceInterrupted())
        cout << (COutput::GetStopFileFound() ? "Stop file found" : "Interrupt signal received")
             << ", exiting before the convergence criteria were satisfied." << endl;
      else if (InnerConvergence) cout << "All convergence criteria satisfied." << endl;
      else cout << "\nMaximum number of iterations reached (ITER = " << nInnerIter << ") before convergence." << endl;
      if (COutput::GetResultFilesSkipped()) cout << "Result files are not written (SIGINT)." << endl;
      output_container[ZONE_0]->PrintConvergenceSummary();
      cout << "-------------------------------------------------------------------------" << endl;
    }

    StopCalc = MaxIterationsReached || InnerConvergence;
  }

  if (TimeDomain == YES) {

    /*--- Check whether the outer time integration has reached the final time ---*/

    TimeConvergence = GetTimeConvergence();

    FinalTimeReached = CurTime >= MaxTime;
    MaxIterationsReached = TimeIter+1 >= nTimeIter;
    /*--- Second order dual time restarts need two consecutive solutions, hence the stop is delayed by one step. ---*/
    const bool DelayStop = (config_container[ZONE_0]->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND) &&
                           !config_container[ZONE_0]->GetDiscrete_Adjoint();
    const bool StopFileFound = COutput::CheckStopFile(DelayStop);

    if ((FinalTimeReached || MaxIterationsReached || TimeConvergence || StopFileFound) && (rank == MASTER_NODE)){
      cout << "\n----------------------------- Solver Exit -------------------------------";
      if (TimeConvergence) cout << "\nAll windowed time-averaged convergence criteria are fullfilled." << endl;
      if (FinalTimeReached) cout << "\nMaximum time reached (MAX_TIME = " << MaxTime << "s)." << endl;
      if (MaxIterationsReached) cout << "\nMaximum number of time iterations reached (TIME_ITER = " << nTimeIter << ")." << endl;
      if (StopFileFound)
        cout << (COutput::GetStopFileFound() ? "\nStop file found" : "\nInterrupt signal received")
             << ", exiting after time iteration " << TimeIter << "." << endl;
      if (COutput::GetResultFilesSkipped()) cout << "Result files are not written (SIGINT)." << endl;
      cout << "-------------------------------------------------------------------------" << endl;
    }
    StopCalc = FinalTimeReached || MaxIterationsReached || TimeConvergence || StopFileFound;
  }

  /*--- Reset the inner convergence --- */

  output_container[ZONE_0]->SetConvergence(false);

  /*--- Increase the total iteration count --- */

  IterCount += config_container[ZONE_0]->GetInnerIter()+1;

  return StopCalc;
}

bool CSinglezoneDriver::GetTimeConvergence() const{
  SU2_ZONE_SCOPED
  return output_container[ZONE_0]->GetCauchyCorrectedTimeConvergence(config_container[ZONE_0]);
}

void CSinglezoneDriver::ComputeAdaptiveMetricField(bool restartMetric) {

  auto solver = solver_container[ZONE_0][INST_0][MESH_0];
  auto solver_flow = solver_container[ZONE_0][INST_0][MESH_0][FLOW_SOL];
  auto geometry = geometry_container[ZONE_0][INST_0][MESH_0];
  auto config = config_container[ZONE_0];
  int idxVel = -1;

  if (rank == MASTER_NODE){
    cout << endl <<"------------------------ Compute Adaptive Metric ------------------------" << endl;
    cout << "Storing sensor values needed for the adaptive metric." << endl;
  }

  /*--- Populate primitive, computed and solver-field sensor slots in Sensor_Adapt.
   *    Custom sensors (CUSTOM type) must have been set already via the Python wrapper
   *    (CustomSensorRegistry.populate) before ComputeAdaptiveMetricField is called. ---*/
  solver_flow->SetPrimitive_SensorAdapt(geometry, config);
  solver_flow->SetComputed_SensorAdapt(geometry, config);
  solver_flow->SetSolverField_SensorAdapt(solver, geometry, config);
  solver_flow->InitiateComms(geometry, config, MPI_QUANTITIES::SENSOR_ADAPT);
  solver_flow->CompleteComms(geometry, config, MPI_QUANTITIES::SENSOR_ADAPT);

  /*--- Only Green-Gauss Hessians are available (checked in CConfig). ---*/
  if(rank == MASTER_NODE) cout << "Computing Hessians using Green-Gauss." << endl;
  solver_flow->SetHessian_GG(geometry, config, idxVel, RUNTIME_FLOW_SYS);

  if(rank == MASTER_NODE) cout << "Computing feature-based adaptive metric tensor." << endl;
  solver_flow->ComputeAdaptiveMetric(geometry, config, restartMetric);
}
