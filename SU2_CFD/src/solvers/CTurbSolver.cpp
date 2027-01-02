/*!
 * \file CTurbSolver.cpp
 * \brief Main subroutines of CTurbSolver class
 * \author F. Palacios, A. Bueno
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

#include "../../include/solvers/CTurbSolver.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CScalarSolver.inl"

/*--- Explicit instantiation of the parent class of CTurbSolver. ---*/
template class CScalarSolver<CTurbVariable>;

CTurbSolver::CTurbSolver(CGeometry* geometry, CConfig *config, const CSolver* flow_solver, bool conservative)
  : CScalarSolver<CTurbVariable>(geometry, config, flow_solver, conservative, config->GetBounded_Turb()) {
  SU2_ZONE_SCOPED
  /*--- Store if an implicit scheme is used, for use during periodic boundary conditions. ---*/
  SetImplicitPeriodic(config->GetKind_TimeIntScheme_Turb() == EULER_IMPLICIT);
}

CTurbSolver::~CTurbSolver() {
  SU2_ZONE_SCOPED
  for (auto& mat : SlidingState) {
    for (auto ptr : mat) delete [] ptr;
  }
}


void CTurbSolver::BC_TurboRiemann(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  string Marker_Tag         = config->GetMarker_All_TagBound(val_marker);

  switch(config->GetKind_Data_Riemann(Marker_Tag))
  {
  case TOTAL_CONDITIONS_PT: case STATIC_SUPERSONIC_INFLOW_PT: case STATIC_SUPERSONIC_INFLOW_PD: case DENSITY_VELOCITY:
    BC_Inlet_Turbo(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);
    break;
  case STATIC_PRESSURE:
    BC_Outlet(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);
    break;
  }
}


void CTurbSolver::BC_Giles(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  string Marker_Tag         = config->GetMarker_All_TagBound(val_marker);

  switch(config->GetKind_Data_Giles(Marker_Tag))
  {
  case TOTAL_CONDITIONS_PT:case TOTAL_CONDITIONS_PT_1D: case DENSITY_VELOCITY:
    BC_Inlet_Turbo(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);
    break;
  case MIXING_IN:
    if (config->GetBoolTurbMixingPlane()){
      BC_Inlet_MixingPlane(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);
    }
    else{
      BC_Inlet_Turbo(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);
    }
    break;

  case STATIC_PRESSURE: case MIXING_OUT: case STATIC_PRESSURE_1D: case RADIAL_EQUILIBRIUM:
    BC_Outlet(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);
    break;
  }
}

void CTurbSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int val_iter,
                              bool val_update_geo) {
  SU2_ZONE_SCOPED
  /*--- Restart the solution from file information ---*/

  string restart_filename = config->GetSolution_FileName();

  /*--- To make this routine safe to call in parallel most of it can only be executed by one thread. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

    if (config->GetRead_Binary_Restart()) {
      restart_filename = config->GetFilename(restart_filename, ".dat", val_iter);
      Read_SU2_Restart_Binary(geometry[MESH_0], config, restart_filename);
    } else {
      restart_filename = config->GetFilename(restart_filename, ".csv", val_iter);
      Read_SU2_Restart_ASCII(geometry[MESH_0], config, restart_filename);
    }

    const auto columns = GetRestartFieldIndices(restartFieldNames);

    /*--- The first variables (Nu_Tilde, or k and omega) are not missing if they are converted below. ---*/
    SetConversionColumns(config);
    const auto nConverted = conversionColumns.empty() ? 0u : config->GetnTurbVar();

    bool hasMissing = false;
    for (auto v = nConverted; v < nVar; ++v) {
      if (columns[v] >= 0) continue;
      hasMissing = true;
      const bool discreteAdjoint = config->GetDiscrete_Adjoint();
      if (discreteAdjoint || config->GetContinuous_Adjoint()) {
        const string adjointKind = discreteAdjoint ? "discrete" : "continuous";
        SU2_MPI::Error("Missing " + restartFieldNames[v] + " in " + restart_filename + ". The " + adjointKind +
                           " adjoint requires all turbulence fields in the restart file.",
                       CURRENT_FUNCTION);
      }
    }

    if (hasMissing) {
      ValidateMissingRestartFields(restart_filename);
      /*--- On first load the nodes already hold the configured initial values.
            On a later load each missing field retains its current value. ---*/
      if (rank == MASTER_NODE) {
        for (auto v = nConverted; v < nVar; ++v)
          if (columns[v] < 0)
            cout << "WARNING: " << restart_filename << " lacks " << restartFieldNames[v]
                 << ". Keeping current node values." << endl;
      }
    }

    /*--- Load data from the restart into correct containers. ---*/

    unsigned long counter = 0;
    for (auto iPoint_Global = 0ul; iPoint_Global < geometry[MESH_0]->GetGlobal_nPointDomain(); iPoint_Global++) {
      /*--- Retrieve local index. If this node from the restart file lives
       on the current processor, we will load and instantiate the vars. ---*/

      const auto iPoint_Local = geometry[MESH_0]->GetGlobal_to_Local_Point(iPoint_Global);

      if (iPoint_Local > -1) {
        /*--- We need to store this point's data, so jump to the correct
         offset in the buffer of data from the restart file and load it. ---*/

        const auto index = counter * Restart_Vars[1];
        for (auto v = 0u; v < nVar; ++v)
          if (columns[v] >= 0) nodes->SetSolution(iPoint_Local, v, Restart_Data[index + columns[v]]);

        /*--- Increment the overall counter for how many points have been loaded. ---*/
        counter++;
      }
    }

    /*--- Detect a wrong solution file ---*/

    if (counter != nPointDomain) {
      SU2_MPI::Error(string("The solution file ") + restart_filename + string(" does not match with the mesh file!\n") +
                         string("This can be caused by empty lines at the end of the file."),
                     CURRENT_FUNCTION);
    }

  }  // end safe global access, pre and postprocessing are thread-safe.
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- Convert a restart of the other model (SA <-> SST), which needs the primitives of the restarted flow. ---*/
  if (!conversionColumns.empty()) ConvertOtherModelRestart(geometry[MESH_0], solver[MESH_0], config);

  /*--- MPI solution and compute the eddy viscosity ---*/

  solver[MESH_0][TURB_SOL]->InitiateComms(geometry[MESH_0], config, MPI_QUANTITIES::SOLUTION);
  solver[MESH_0][TURB_SOL]->CompleteComms(geometry[MESH_0], config, MPI_QUANTITIES::SOLUTION);

  /*--- For turbulent+species simulations the solver Pre-/Postprocessing is done by the species solver. ---*/
  if (config->GetKind_Species_Model() == SPECIES_MODEL::NONE && config->GetKind_Trans_Model() == TURB_TRANS_MODEL::NONE) {
    solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                            RUNTIME_FLOW_SYS, true);
    solver[MESH_0][TURB_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);
  }

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][TURB_SOL]->GetNodes()->GetSolution(),
                         *geometry[iMesh], solver[iMesh][TURB_SOL]->GetNodes()->GetSolution());
    solver[iMesh][TURB_SOL]->InitiateComms(geometry[iMesh], config, MPI_QUANTITIES::SOLUTION);
    solver[iMesh][TURB_SOL]->CompleteComms(geometry[iMesh], config, MPI_QUANTITIES::SOLUTION);

    if (config->GetKind_Species_Model() == SPECIES_MODEL::NONE) {
    /*--- The following is done by the species solver if active ---*/
      solver[iMesh][FLOW_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER, RUNTIME_FLOW_SYS,
                                             true);
      solver[iMesh][TURB_SOL]->Postprocessing(geometry[iMesh], solver[iMesh], config, iMesh);
    }

    /*--- Overwrite coarse-level eddy viscosity to ensure restart reproducibility. ---*/
    SU2_OMP_FOR_STAT(roundUpDiv(geometry[iMesh]->GetnPointDomain(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometry[iMesh]->GetnPointDomain(); iPoint++) {
      su2double Area_Parent = geometry[iMesh]->nodes->GetVolume(iPoint);
      su2double EddyVisc = 0.0;
      for (auto iChildren = 0u; iChildren < geometry[iMesh]->nodes->GetnChildren_CV(iPoint); iChildren++) {
        auto Point_Fine = geometry[iMesh]->nodes->GetChildren_CV(iPoint, iChildren);
        su2double Area_Children = geometry[iMesh - 1]->nodes->GetVolume(Point_Fine);
        EddyVisc += solver[iMesh - 1][TURB_SOL]->GetNodes()->GetmuT(Point_Fine) * Area_Children / Area_Parent;
      }
      solver[iMesh][TURB_SOL]->GetNodes()->SetmuT(iPoint, EddyVisc);
    }
    END_SU2_OMP_FOR

    /*--- Zero eddy viscosity at viscous walls. ---*/
    for (auto iMarker = 0u; iMarker < config->GetnMarker_All(); iMarker++) {
      if (config->GetViscous_Wall(iMarker)) {
        SU2_OMP_FOR_STAT(32)
        for (auto iVertex = 0ul; iVertex < geometry[iMesh]->nVertex[iMarker]; iVertex++) {
          auto Point_Coarse = geometry[iMesh]->vertex[iMarker][iVertex]->GetNode();
          solver[iMesh][TURB_SOL]->GetNodes()->SetmuT(Point_Coarse, 0.0);
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Communicate the restricted eddy viscosity. ---*/
    solver[iMesh][TURB_SOL]->InitiateComms(geometry[iMesh], config, MPI_QUANTITIES::SOLUTION_EDDY);
    solver[iMesh][TURB_SOL]->CompleteComms(geometry[iMesh], config, MPI_QUANTITIES::SOLUTION_EDDY);
  }

  /*--- Go back to single threaded execution. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Delete the class memory that is used to load the restart. ---*/

    Restart_Vars = decltype(Restart_Vars){};
    Restart_Data = decltype(Restart_Data){};
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CTurbSolver::SetConversionColumns(const CConfig* config) {
  conversionColumns.clear();

  /*--- Adjoint runs need the converged solution of their own model. ---*/
  if (!config->GetRestart_Turb_Conversion() || config->GetDiscrete_Adjoint() || config->GetContinuous_Adjoint()) return;

  const auto found = [](int column) { return column >= 0; };
  const auto ownColumns = GetRestartFieldIndices(restartFieldNames);
  const auto otherColumns = GetRestartFieldIndices(otherModelFieldNames);

  string note;
  if (std::any_of(ownColumns.begin(), ownColumns.begin() + config->GetnTurbVar(), found)) {
    /*--- Never convert a file that has a field of the model of this run, it is read as without the option. ---*/
    note = "none, the restart file has a field of the turbulence model of this run";
  } else if (!std::all_of(otherColumns.begin(), otherColumns.end(), found)) {
    /*--- Convert only a complete set of fields of the other model, never a laminar or numbered file. ---*/
    note = "none, the restart file has no complete set of SA or SST fields";
  } else {
    conversionColumns = otherColumns;
    note = config->GetKind_Turb_Model() == TURB_MODEL::SST ? "SA to SST with the same eddy viscosity"
                                                           : "SST to SA with the same eddy viscosity";
  }
  if (rank == MASTER_NODE) cout << "Turbulence restart conversion: " << note << "." << endl;
}

void CTurbSolver::ConvertOtherModelRestart(CGeometry* geometry, CSolver** solver, CConfig* config) {
  const bool sst = config->GetKind_Turb_Model() == TURB_MODEL::SST;
  auto* flowNodes = solver[FLOW_SOL]->GetNodes();

  /*--- Call f(iPoint, values of the converted fields) for the domain points, the rows of Restart_Data are in global
        order. ---*/
  const auto forEachRestartPoint = [&](auto f) {
    unsigned long counter = 0;
    su2double fileValues[MAXNVAR] = {0.0};
    for (auto iPoint_Global = 0ul; iPoint_Global < geometry->GetGlobal_nPointDomain(); iPoint_Global++) {
      const auto iPoint = geometry->GetGlobal_to_Local_Point(iPoint_Global);
      if (iPoint < 0) continue;
      const auto index = counter++ * Restart_Vars[1];
      for (size_t i = 0; i < conversionColumns.size(); ++i) fileValues[i] = Restart_Data[index + conversionColumns[i]];
      f(iPoint, fileValues);
    }
  };

  /*--- With SST the compressible total energy contains k, see CNSVariable::SetPrimVar. Use the static energy of the
        file for the conversion: no k for an SA file (k = 0 until converted), remove it for an SST file. ---*/
  const bool tkeInEnergy = config->GetKind_Regime() == ENUM_REGIME::COMPRESSIBLE;
  const auto addToEnergy = [&](unsigned long iPoint, const su2double& tke) {
    const su2double rhoE = flowNodes->GetSolution(iPoint, nDim + 1);
    flowNodes->SetSolution(iPoint, nDim + 1, rhoE + flowNodes->GetSolution(iPoint, 0) * tke);
  };
  const auto communicateFlow = [&]() {
    solver[FLOW_SOL]->InitiateComms(geometry, config, MPI_QUANTITIES::SOLUTION);
    solver[FLOW_SOL]->CompleteComms(geometry, config, MPI_QUANTITIES::SOLUTION);
  };

  if (tkeInEnergy) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      if (sst) {
        for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) nodes->SetSolution(iPoint, 0, 0.0);
      } else {
        forEachRestartPoint([&](unsigned long iPoint, const su2double* fileValues) {
          addToEnergy(iPoint, -max(fileValues[0], 0.0));
        });
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
    if (!sst) communicateFlow();
  }
  solver[FLOW_SOL]->Preprocessing(geometry, solver, config, MESH_0, NO_RK_ITER, RUNTIME_FLOW_SYS, true);

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    forEachRestartPoint([&](unsigned long iPoint, const su2double* fileValues) {
      ConvertOtherModelPoint(geometry, flowNodes, iPoint, fileValues);
      if (tkeInEnergy && sst) addToEnergy(iPoint, nodes->GetSolution(iPoint, 0));
    });
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  if (tkeInEnergy && sst) communicateFlow();
}

void CTurbSolver::Impose_Fixed_Values(const CGeometry *geometry, const CConfig *config){
  SU2_ZONE_SCOPED
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  /*--- Check whether turbulence quantities are fixed to far-field values on a half-plane. ---*/
  if(config->GetTurb_Fixed_Values()){

    /*--- Form normalized far-field velocity ---*/
    const su2double* velocity_inf = config->GetVelocity_FreeStreamND();
    su2double velmag_inf = GeometryToolbox::Norm(nDim, velocity_inf);
    if(velmag_inf==0)
      SU2_MPI::Error("Far-field velocity is zero, cannot fix turbulence quantities to inflow values.", CURRENT_FUNCTION);
    su2double unit_velocity_inf[MAXNDIM];
    for(unsigned short iDim=0; iDim<nDim; iDim++)
      unit_velocity_inf[iDim] = velocity_inf[iDim] / velmag_inf;

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
      if( GeometryToolbox::DotProduct(nDim, geometry->nodes->GetCoord(iPoint), unit_velocity_inf)
        < config->GetTurb_Fixed_Values_MaxScalarProd() ) {
        /*--- Set the solution values and zero the residual ---*/
        nodes->SetSolution_Old(iPoint, Solution_Inf);
        nodes->SetSolution(iPoint, Solution_Inf);
        LinSysRes.SetBlock_Zero(iPoint);
        if (implicit) {
          /*--- Change rows of the Jacobian (includes 1 in the diagonal) ---*/
          for(unsigned long iVar=0; iVar<nVar; iVar++)
            Jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }
    }
    END_SU2_OMP_FOR
  }

}

unsigned long CTurbSolver::RegisterSolutionExtra(bool input, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Register muT as input/output of a RANS iteration. ---*/
  nodes->RegisterEddyViscosity(input);

  /*--- We don't need to save adjoint values for muT. ---*/
  return 0;
}

void CTurbSolver::ComputeUnderRelaxationFactorHelper(CSolver** solver_container, su2double allowableRatio) {
  SU2_ZONE_SCOPED

  /* Loop over the solution update given by relaxing the linear
   system for this nonlinear iteration. */

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    su2double localUnderRelaxation = 1.0;
    bool limitedDecrease = false;

    for (unsigned short iVar = 0; iVar < nVar; iVar++) {

      su2double current_sol = nodes->GetSolution(iPoint, iVar);
      if (Conservative) {
        /* Need to multiply by density if this is a conservative variable */
        current_sol *= solver_container[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      }

      su2double ratio = fabs(LinSysSol(iPoint, iVar) / (current_sol + EPS));

      /* We impose a limit on the maximum percentage that the
      turbulence variables can change over a nonlinear iteration. */
      if (ratio > allowableRatio) {
        const su2double factor = allowableRatio / ratio;
        if (factor < localUnderRelaxation) {
          localUnderRelaxation = factor;
          limitedDecrease = LinSysSol(iPoint, iVar) < 0.0;
        }
      }
    }

    /* Threshold the relaxation factor in the event that there is
     a very small value. This helps avoid catastrophic crashes due
     to non-realizable states by canceling the update. Only a decrease
     can be non-realizable, an increase from the lower limit is kept. */

    if (localUnderRelaxation < 1e-10 && limitedDecrease) localUnderRelaxation = 0.0;

    /* Store the under-relaxation factor for this point. */

    nodes->SetUnderRelaxation(iPoint, localUnderRelaxation);
  }
  END_SU2_OMP_FOR
}

su2double CTurbSolver::ShearLayerAdaptedLengthScale(const CGeometry* geometry, unsigned long iPoint,
                                                    const su2double* vorticity, bool shielded,
                                                    ShearLayerWorkspace& workspace) const {
  const su2double omega = GeometryToolbox::Norm(int(MAXNDIM), vorticity);

  /*--- Without vorticity its direction is undefined and Delta_omega vanishes, use the standard DES length-scale.
   Coarse grids have no elements, so they use it too. ---*/
  if (omega < 1e-12 || geometry->GetMGLevel() != MESH_0) return geometry->nodes->GetMaxLength(iPoint);

  su2double direction[MAXNDIM];
  for (auto iDim = 0u; iDim < MAXNDIM; iDim++) direction[iDim] = vorticity[iDim] / omega;

  /*--- Delta_omega = max_{n,m} |l_n - l_m| / sqrt(3), with l_n = n_omega x r_n and r_n the vertices of the control
   volume (Eq. 1). The control volume of a point is its median-dual cell, whose vertices are the midpoints of the edges
   of the point and the centroids of the faces and of the elements that contain it (and the point itself where the
   cell is cut by a boundary). On hexahedral grids the extreme vertices are the 8 element centroids. ---*/
  auto& projected = workspace.projected;
  auto& visitedFaces = workspace.faces;
  projected.clear();
  visitedFaces.clear();

  const auto coord_i = geometry->nodes->GetCoord(iPoint);
  auto addVertex = [&](const su2double* vertex) {
    su2double relative[MAXNDIM] = {0.0, 0.0, 0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++) relative[iDim] = vertex[iDim] - coord_i[iDim];
    array<su2double, MAXNDIM> cross;
    GeometryToolbox::CrossProduct(direction, relative, cross.data());
    projected.push_back(cross);
  };

  addVertex(coord_i);

  for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
    const auto coord_j = geometry->nodes->GetCoord(jPoint);
    su2double midpoint[MAXNDIM] = {0.0, 0.0, 0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++) midpoint[iDim] = 0.5 * (coord_i[iDim] + coord_j[iDim]);
    addVertex(midpoint);
  }

  for (const auto iElem : geometry->nodes->GetElems(iPoint)) {
    const auto* elem = geometry->elem[iElem];
    addVertex(elem->GetCG());

    for (auto iFace = 0u; iFace < elem->GetnFaces(); iFace++) {
      const auto nNodesFace = elem->GetnNodesFace(iFace);
      bool containsPoint = false;
      array<unsigned long, N_POINTS_QUADRILATERAL> faceNodes;
      faceNodes.fill(numeric_limits<unsigned long>::max());
      su2double centroid[MAXNDIM] = {0.0, 0.0, 0.0};
      for (auto iNode = 0u; iNode < nNodesFace; iNode++) {
        const auto jPoint = elem->GetNode(elem->GetFaces(iFace, iNode));
        containsPoint = containsPoint || (jPoint == iPoint);
        faceNodes[iNode] = jPoint;
        const auto coord_j = geometry->nodes->GetCoord(jPoint);
        for (auto iDim = 0u; iDim < nDim; iDim++) centroid[iDim] += coord_j[iDim] / nNodesFace;
      }
      /*--- Faces shared by two elements are added once, identified by their sorted (padded) nodes. ---*/
      if (containsPoint) {
        sort(faceNodes.begin(), faceNodes.end());
        if (find(visitedFaces.begin(), visitedFaces.end(), faceNodes) == visitedFaces.end()) {
          visitedFaces.push_back(faceNodes);
          addVertex(centroid);
        }
      }
    }
  }

  /*--- Select the farthest pair without taping every candidate, then differentiate the selected distance. ---*/
  const bool wasActive = AD::BeginPassive();
  su2double diameter2 = 0.0;
  size_t farthestN = 0, farthestM = 0;
  for (auto n = 0ul; n < projected.size(); n++) {
    for (auto m = n + 1; m < projected.size(); m++) {
      su2double dist2 = 0.0;
      for (auto iDim = 0u; iDim < MAXNDIM; iDim++) dist2 += pow(projected[n][iDim] - projected[m][iDim], 2);
      if (dist2 > diameter2) {
        diameter2 = dist2;
        farthestN = n;
        farthestM = m;
      }
    }
  }
  AD::EndPassive(wasActive);

  /*--- Without a pair at positive distance Delta_omega is 0, skip the sqrt whose derivative is infinite there. ---*/
  su2double deltaOmega = 0.0;
  if (farthestN != farthestM) {
    diameter2 = 0.0;
    for (auto iDim = 0u; iDim < MAXNDIM; iDim++)
      diameter2 += pow(projected[farthestN][iDim] - projected[farthestM][iDim], 2);
    deltaOmega = sqrt(diameter2 / 3.0);
  }

  /*--- In the RANS region F_KH is set to 1 to shield the boundary layer (Eq. 6, epsilon = 0.01). ---*/
  if (shielded) return deltaOmega;

  /*--- F_KH of the vortex tilting measure averaged over the point and its neighbors (Eq. 4). ---*/
  su2double vortexTilting = nodes->GetVortex_Tilting(iPoint);
  for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) vortexTilting += nodes->GetVortex_Tilting(jPoint);
  vortexTilting /= geometry->nodes->GetnPoint(iPoint) + 1;

  const su2double fMax = 1.0, fMin = 0.1, a1 = 0.15, a2 = 0.3;
  const su2double fKH = max(fMin, min(fMax, fMin + (fMax - fMin) / (a2 - a1) * (vortexTilting - a1)));

  return deltaOmega * fKH;
}
