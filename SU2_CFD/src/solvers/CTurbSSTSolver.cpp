/*!
 * \file CTurbSSTSolver.cpp
 * \brief Main subroutines of CTurbSSTSolver class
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

#include "../../include/solvers/CTurbSSTSolver.hpp"
#include "../../include/solvers/CTurbSASolver.hpp"
#include "../../include/solvers/CScalarSolver.inl"
#include "../../include/variables/CTurbSSTVariable.hpp"
#include "../../include/variables/CFlowVariable.hpp"
#include "../../include/numerics/turbulent/turb_sst_edge_flux.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"


CTurbSSTSolver::CTurbSSTSolver(CGeometry *geometry, CConfig *config, const CSolver* flow_solver,
                               unsigned short iMesh)
    : CTurbSolver(geometry, config, flow_solver, true) {
  SU2_ZONE_SCOPED
  unsigned long iPoint;
  ifstream restart_file;
  string text_line;

  bool multizone = config->GetMultizone_Problem();
  sstParsedOptions = config->GetSSTParsedOptions();

  /*--- Dimension of the problem --> dependent on the turbulence model. ---*/

  nVar = 2;
  restartFieldNames = {"Turb_Kin_Energy", "Omega"};
  otherModelFieldNames = {"Nu_Tilde"};
  nPrimVar = 2;
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nVar;

  /*--- Define geometry constants in the solver structure ---*/

  nSymMat = 3 * (nDim - 1);

  /*--- Single grid simulation ---*/

  if (iMesh == MESH_0 || config->GetMGCycle() == MG_CYCLE::FULL) {

    /*--- Define some auxiliary vector related with the residual ---*/

    Residual_RMS.resize(nVar,0.0);
    Residual_Max.resize(nVar,0.0);
    Point_Max.resize(nVar,0);
    Point_Max_Coord.resize(nVar,nDim) = su2double(0.0);

    /*--- Initialization of the structure of the whole Jacobian ---*/

    if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (SST model)." << endl;
    Jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, ReducerStrategy);
    LinSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
    LinSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
    System.SetxIsZero(true);

    if (ReducerStrategy) {
      EdgeFluxes.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
      EdgeFluxesDiff.Initialize(geometry->GetnEdge(), geometry->GetnEdge(), nVar, nullptr);
    }

    /*--- Initialize the BGS residuals in multizone problems. ---*/
    if (multizone){
      Residual_BGS.resize(nVar,0.0);
      Residual_Max_BGS.resize(nVar,0.0);
      Point_Max_BGS.resize(nVar,0);
      Point_Max_Coord_BGS.resize(nVar,nDim) = su2double(0.0);
    }

  }

  /*--- Initialize value for model constants ---*/
  constants[0] = 0.85;   //sigma_k1
  constants[1] = 1.0;    //sigma_k2
  constants[2] = 0.5;    //sigma_om1
  constants[3] = 0.856;  //sigma_om2
  constants[4] = beta1;
  constants[5] = 0.0828; //beta_2
  constants[6] = betaStar;
  constants[7] = a1;
  if (sstParsedOptions.version == SST_OPTIONS::V1994){
    constants[8] = constants[4]/constants[6] - constants[2]*0.41*0.41/sqrt(constants[6]);  //alfa_1
    constants[9] = constants[5]/constants[6] - constants[3]*0.41*0.41/sqrt(constants[6]);  //alfa_2
    constants[10] = 20.0; // production limiter constant
  } else {
    /* SST-V2003 */
    constants[8] = 5.0 / 9.0;  //gamma_1
    constants[9] = 0.44;  //gamma_2
    constants[10] = 10.0; // production limiter constant
  }

  /*--- Far-field flow state quantities and initialization. ---*/
  su2double rhoInf, *VelInf, muLamInf, Intensity, viscRatio, muT_Inf;

  rhoInf    = config->GetDensity_FreeStreamND();
  VelInf    = config->GetVelocity_FreeStreamND();
  muLamInf  = config->GetViscosity_FreeStreamND();
  Intensity = config->GetTurbulenceIntensity_FreeStream();
  viscRatio = config->GetTurb2LamViscRatio_FreeStream();

  su2double VelMag2 = GeometryToolbox::SquaredNorm(nDim, VelInf);

  su2double kine_Inf  = 3.0/2.0*(VelMag2*Intensity*Intensity);
  su2double omega_Inf = rhoInf*kine_Inf/(muLamInf*viscRatio);

  /*--- Free-stream k and omega from SST_OPTIONS= TMR_FREESTREAM or SST_SUST_*_AMB, if set. ---*/
  if (config->GetSSTFreeStreamFromOptions()) {
    kine_Inf = config->GetTke_FreeStreamND();
    omega_Inf = config->GetOmega_FreeStreamND();
  }

  Solution_Inf[0] = kine_Inf;
  Solution_Inf[1] = omega_Inf;

  /*--- The free-stream k and omega set the initial field, far-field states, inlet profile defaults, fixed values,
   DLL limits and the ambient values of the sustaining terms. ---*/
  const bool restart = config->GetRestart() || config->GetRestart_Flow();
  bool freeStreamUsed = !restart || sstParsedOptions.dll || sstParsedOptions.sust ||
                        config->GetInlet_Profile_From_File() || config->GetTurb_Fixed_Values();
  for (unsigned short iMarker = 0; iMarker < config->GetnMarker_All(); iMarker++)
    freeStreamUsed |= (config->GetMarker_All_KindBC(iMarker) == FAR_FIELD);

  if (freeStreamUsed) CheckFreeStreamTurb();

  /*--- Constants to use for lower limit of turbulence variable. ---*/
  su2double Ck = config->GetKFactor_LowerLimit();
  su2double Cw = config->GetOmegaFactor_LowerLimit();

  /*--- Initialize lower and upper limits. ---*/
  if (sstParsedOptions.dll) {
    lowerlimit[0] = Ck * kine_Inf;
    lowerlimit[1] = Cw * omega_Inf;
  } else {
    lowerlimit[0] = 1.0e-10;
    lowerlimit[1] = 1.0e-4;
  }

  upperlimit[0] = 1.0e10;
  upperlimit[1] = 1.0e15;

  /*--- The solver factory evaluates eddy viscosity and cross diffusion before loading a restart.
        Use the SST lower limit for an unusable initial omega, keeping Solution_Inf for validation. ---*/
  const bool validOmega = omega_Inf > 0.0 && std::isfinite(SU2_TYPE::GetValue(omega_Inf));
  const su2double initialOmega = validOmega ? omega_Inf : lowerlimit[1];
  muT_Inf = rhoInf*kine_Inf/initialOmega;

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  nodes = new CTurbSSTVariable(kine_Inf, initialOmega, muT_Inf, nPoint, nDim, nVar, constants, config);
  SetBaseClassPointerToNodes();

  /*--- Ghost states for boundary conditions, sized to the largest marker (see BoundaryFluxResidual). ---*/
  unsigned long maxMarkerVertices = 0;
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++)
    maxMarkerVertices = max(maxMarkerVertices, nVertex[iMarker]);
  ghostNodes = make_unique<CTurbSSTVariable>(kine_Inf, initialOmega, muT_Inf, maxMarkerVertices, nDim, nVar, constants,
                                             config);

  /*--- MPI solution ---*/

  InitiateComms(geometry, config, MPI_QUANTITIES::SOLUTION_EDDY);
  CompleteComms(geometry, config, MPI_QUANTITIES::SOLUTION_EDDY);

  /*--- Initialize quantities for SlidingMesh Interface ---*/

  SlidingState.resize(nMarker);
  SlidingStateNodes.resize(nMarker);

  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarker_All_KindBC(iMarker) == FLUID_INTERFACE) {
      SlidingState[iMarker].resize(nVertex[iMarker], nPrimVar+1) = nullptr;
      SlidingStateNodes[iMarker].resize(nVertex[iMarker],0);
    }
  }

  /*-- Allocation of inlets has to happen in derived classes (not CTurbSolver),
    due to arbitrary number of turbulence variables ---*/

  Inlet_TurbVars.resize(nMarker);
  for (unsigned long iMarker = 0; iMarker < nMarker; iMarker++) {
    Inlet_TurbVars[iMarker].resize(nVertex[iMarker],nVar);
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; ++iVertex) {
      Inlet_TurbVars[iMarker](iVertex,0) = kine_Inf;
      Inlet_TurbVars[iMarker](iVertex,1) = omega_Inf;
    }
  }

  /*--- Store the initial CFL number for all grid points. ---*/

  const su2double CFL = config->GetCFL(MGLevel)*config->GetCFLRedCoeff_Turb();
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    nodes->SetLocalCFL(iPoint, CFL);
  }
  Min_CFL_Local = CFL;
  Max_CFL_Local = CFL;
  Avg_CFL_Local = CFL;

  /*--- Add the solver name. ---*/
  SolverName = "SST";

}

void CTurbSSTSolver::CheckFreeStreamTurb(const string& context) const {
  if (!(Solution_Inf[0] > 0.0 && Solution_Inf[1] > 0.0 && std::isfinite(SU2_TYPE::GetValue(Solution_Inf[0])) &&
        std::isfinite(SU2_TYPE::GetValue(Solution_Inf[1])))) {
    SU2_MPI::Error(
        context +
            "SST: the free-stream k and omega must be positive and finite.\n"
            "Set FREESTREAM_TURBULENCEINTENSITY > 0 and FREESTREAM_TURB2LAMVISCRATIO > 0 with a nonzero\n"
            "free-stream velocity (also needed by SST_OPTIONS= TMR_FREESTREAM). With zero free-stream velocity\n"
            "(e.g. MACH_NUMBER= 0 with grid motion), use SST_OPTIONS= SUSTAINING with SST_SUST_TKE_AMB and\n"
            "SST_SUST_OMEGA_AMB.",
        CURRENT_FUNCTION);
  }
}

void CTurbSSTSolver::ValidateMissingRestartFields(const string& restart_filename) const {
  CheckFreeStreamTurb("Restart file " + restart_filename + " is missing an SST field.\n");
}

void CTurbSSTSolver::Preprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config,
         unsigned short iMesh, unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED
  SU2_OMP_SAFE_GLOBAL_ACCESS(config->SetGlobalParam(config->GetKind_Solver(), RunTime_EqSystem);)

  const auto kind_hybridRANSLES = config->GetKind_HybridRANSLES();

  /*--- Upwind second order reconstruction and gradients ---*/
  CommonPreprocessing(geometry, config, Output);

  if (kind_hybridRANSLES != NO_HYBRIDRANSLES) {

    /*--- Set the vortex tilting coefficient at every node if required ---*/

    if (kind_hybridRANSLES == SST_EDDES){
      auto* flowNodes = su2staticcast_p<CFlowVariable*>(solver_container[FLOW_SOL]->GetNodes());

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++){
        auto Vorticity = flowNodes->GetVorticity(iPoint);
        auto VelGrad = flowNodes->GetGradient_Primitive(iPoint) + prim_idx.Velocity();
        auto Laminar_Viscosity = flowNodes->GetLaminarViscosity(iPoint);
        nodes->SetVortex_Tilting(iPoint, VelGrad, Vorticity, Laminar_Viscosity);
      }
      END_SU2_OMP_FOR
    }

    /*--- Compute the DES length scale on the domain points and send it to the halo points, as for SA.
     The EDDES length scale needs the full neighbourhood of the point, which halo points do not have. ---*/

    SetDES_LengthScale(solver_container, geometry, config);

    InitiateComms(geometry, config, MPI_QUANTITIES::DES_LENGTHSCALE);
    CompleteComms(geometry, config, MPI_QUANTITIES::DES_LENGTHSCALE);

  }

}

std::array<su2double, 2> CTurbSSTSolver::KOmegaFromEddyViscosity(const su2double& nuT, const su2double& strainMag,
                                                                  const su2double& limiter, const su2double& dist,
                                                                  const su2double& nu, const su2double* inf,
                                                                  const su2double* lower, const su2double* upper) {
  const su2double omegaEq = strainMag / sqrt(betaStar);
  const su2double omegaVis = dist > 0.0 ? su2double(6.0 * nu / (beta1 * dist * dist)) : su2double(0.0);
  su2double omegaMin = max(lower[1], su2double(limiter / a1));
  /*--- omega_inf is zero, infinite or NaN without a free-stream velocity or eddy viscosity (see the constructor). ---*/
  if (std::isfinite(SU2_TYPE::GetValue(inf[1])))
    omegaMin = max(omegaMin, nuT * inf[1] > inf[0] ? su2double(inf[0] / nuT) : su2double(inf[1]));
  const su2double omega = min(max(su2double(sqrt(omegaEq * omegaEq + omegaVis * omegaVis)), omegaMin), upper[1]);
  const su2double k = min(max(su2double(nuT * omega), lower[0]), upper[0]);
  return {k, omega};
}

void CTurbSSTSolver::ConvertOtherModelPoint(const CGeometry* geometry, const CVariable* flowNodes,
                                            unsigned long iPoint, const su2double* fileValues) {
  const su2double nu = flowNodes->GetLaminarViscosity(iPoint) / flowNodes->GetDensity(iPoint);
  const su2double nuTilde = max(fileValues[0], 0.0);
  const su2double nuT = nuTilde * CTurbSASolver::Fv1(nuTilde / nu);

  const su2double strainMag = max(flowNodes->GetStrainMag(iPoint), 1e-12);
  su2double limiter = strainMag;
  if (sstParsedOptions.version == SST_OPTIONS::V1994)
    limiter = max(GeometryToolbox::Norm(3, flowNodes->GetVorticity(iPoint)), 1e-12);

  /*--- At wall points the wall boundary condition sets omega, without the viscous sublayer value. ---*/
  su2double dist = 0.0;
  if (!geometry->nodes->GetViscousBoundary(iPoint)) dist = geometry->nodes->GetWall_Distance(iPoint);

  const auto kOmega =
      KOmegaFromEddyViscosity(nuT, strainMag, limiter, dist, nu, Solution_Inf, lowerlimit, upperlimit);
  nodes->SetSolution(iPoint, 0, kOmega[0]);
  nodes->SetSolution(iPoint, 1, kOmega[1]);
}

void CTurbSSTSolver::Postprocessing(CGeometry *geometry, CSolver **solver_container,
                                    CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Compute turbulence gradients. ---*/

  if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
    SetSolution_Gradient_GG(geometry, config, -1);
  }
  if (config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
    SetSolution_Gradient_LS(geometry, config, -1);
  }

  AD::StartNoSharedReading();

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solver_container[FLOW_SOL]->GetNodes());

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {

    /*--- Compute blending functions and cross diffusion ---*/

    const su2double rho = flowNodes->GetDensity(iPoint);
    const su2double mu = flowNodes->GetLaminarViscosity(iPoint);

    const su2double dist = geometry->nodes->GetWall_Distance(iPoint);

    const su2double VorticityMag = max(GeometryToolbox::Norm(3, flowNodes->GetVorticity(iPoint)), 1e-12);
    const su2double StrainMag = max(flowNodes->GetStrainMag(iPoint), 1e-12);
    nodes->SetBlendingFunc(iPoint, mu, dist, rho, config->GetKind_Trans_Model());

    const su2double F2 = nodes->GetF2blending(iPoint);

    /*--- Compute the eddy viscosity ---*/

    const su2double kine = nodes->GetSolution(iPoint,0);
    const su2double omega = nodes->GetSolution(iPoint,1);

    const su2double eddy_visc_var = sstParsedOptions.version == SST_OPTIONS::V1994 ? VorticityMag : StrainMag;
    const su2double muT = EddyViscosity(rho, kine, omega, eddy_visc_var, F2);

    nodes->SetmuT(iPoint, muT);

  }
  END_SU2_OMP_FOR


  /*--- Compute turbulence index ---*/
  if (config->GetKind_Trans_Model() != TURB_TRANS_MODEL::NONE) {
    for (auto iMarker = 0; iMarker < config->GetnMarker_All(); iMarker++) {
      if (!config->GetViscous_Wall(iMarker)) continue;

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

        if (!geometry->nodes->GetDomain(iPoint)) continue;

        const auto jPoint = geometry->vertex[iMarker][iVertex]->GetNormal_Neighbor();

        su2double shearStress = 0.0;
        for(auto iDim = 0u; iDim < nDim; iDim++) {
          shearStress += pow(solver_container[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, iDim), 2.0);
        }
        shearStress = sqrt(shearStress);

        const su2double FrictionVelocity = max(sqrt(shearStress/flowNodes->GetDensity(iPoint)), EPS);
        const su2double wall_dist = geometry->vertex[iMarker][iVertex]->GetNearestNeighborDistance();

        const su2double Derivative = flowNodes->GetLaminarViscosity(jPoint) * pow(nodes->GetSolution(jPoint, 0), 0.673) / wall_dist;
        const su2double turbulence_index = 6.1 * Derivative / pow(FrictionVelocity, 2.346);

        nodes->SetTurbIndex(iPoint, turbulence_index);
      }
      END_SU2_OMP_FOR
    }
  }

  AD::EndNoSharedReading();
}

void CTurbSSTSolver::Upwind_Residual(CGeometry* geometry, CSolver** solver_container, CNumerics**,
                                     CConfig* config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  const auto opt = ScalarFluxOptions::Interior(*config, config->GetBounded_Turb(),
                                               config->GetUse_Accurate_Turb_Jacobians());

  DispatchScheme<CScalarFlux_SST, 2>(config, [&](auto tag) {
    EdgeFluxResidual<typename decltype(tag)::type>(geometry, solver_container, config, opt);
  });
}

void CTurbSSTSolver::BoundaryFlux(CGeometry* geometry, CSolver** solver_container, CConfig* config,
                                  const ScalarFluxOptions& opt, unsigned short val_marker) {
  DispatchScheme<CScalarFlux_SST, 2>(config, [&](auto tag) {
    BoundaryFluxResidual<typename decltype(tag)::type>(geometry, solver_container, config, opt, val_marker);
  });
}

void CTurbSSTSolver::Source_Residual(CGeometry *geometry, CSolver **solver_container,
                                     CNumerics **numerics_container, CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  bool axisymmetric = config->GetAxisymmetric();

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solver_container[FLOW_SOL]->GetNodes());

  /*--- Pick one numerics object per thread. ---*/
  auto* numerics = numerics_container[SOURCE_FIRST_TERM + omp_get_thread_num()*MAX_TERMS];

  /*--- Loop over all points. ---*/

  AD::StartNoSharedReading();

  SU2_OMP_FOR_DYN(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {

    /*--- Conservative variables w/o reconstruction ---*/

    numerics->SetPrimitive(flowNodes->GetPrimitive(iPoint), nullptr);

    /*--- Gradient of the primitive and conservative variables ---*/

    numerics->SetPrimVarGradient(flowNodes->GetGradient_Primitive(iPoint), nullptr);

    /*--- Turbulent variables w/o reconstruction, and its gradient ---*/

    numerics->SetScalarVar(nodes->GetSolution(iPoint), nullptr);
    numerics->SetScalarVarGradient(nodes->GetGradient(iPoint), nullptr);

    /*--- Set volume ---*/

    numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

    /*--- Set distance to the surface ---*/

    numerics->SetDistance(geometry->nodes->GetWall_Distance(iPoint), 0.0);

    /*--- Menter's first blending function ---*/

    numerics->SetF1blending(nodes->GetF1blending(iPoint),0.0);

    /*--- Menter's second blending function ---*/

    numerics->SetF2blending(nodes->GetF2blending(iPoint));

    /*--- Set vorticity and strain rate magnitude ---*/

    numerics->SetVorticity(flowNodes->GetVorticity(iPoint), nullptr);

    numerics->SetStrainMag(flowNodes->GetStrainMag(iPoint), 0.0);

    /*--- Cross diffusion ---*/

    numerics->SetCrossDiff(nodes->GetCrossDiff(iPoint));

    /*--- Effective Intermittency ---*/
    if (config->GetKind_Trans_Model() == TURB_TRANS_MODEL::LM) {
      numerics->SetIntermittencyEff(solver_container[TRANS_SOL]->GetNodes()->GetIntermittencyEff(iPoint));
    }

    if (axisymmetric){
      /*--- Set y coordinate ---*/
      numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));
    }

    if (config->GetKind_HybridRANSLES() != NO_HYBRIDRANSLES) {
      numerics->SetHybridLengthScale(nodes->GetDES_LengthScale(iPoint));
    }

    /*--- Compute the source term ---*/

    auto residual = numerics->ComputeResidual(config);

    /*--- Store the intermittency ---*/

    if (config->GetKind_Trans_Model() != TURB_TRANS_MODEL::NONE) {
      nodes->SetIntermittency(iPoint, numerics->GetIntermittencyEff());
    }

    /*--- Subtract residual and the Jacobian ---*/

    LinSysRes.SubtractBlock(iPoint, residual);
    if (implicit) Jacobian.SubtractBlock2Diag(iPoint, residual.jacobian_i);

  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource()) {
    CustomSourceResidual(geometry, solver_container, numerics_container, config, iMesh);
  }

}

void CTurbSSTSolver::Source_Template(CGeometry *geometry, CSolver **solver_container, CNumerics *numerics,
                                     CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED
}

void CTurbSSTSolver::BC_HeatFlux_Wall(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                                      CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  string Marker_Tag = config->GetMarker_All_TagBound(val_marker);
  WALL_TYPE WallType; su2double Roughness_Height;
  tie(WallType, Roughness_Height) = config->GetWallRoughnessProperties(Marker_Tag);
  const bool rough_wall = WallType == WALL_TYPE::ROUGH;

  /*--- Evaluate nu tilde at the closest point to the surface using the wall functions. ---*/

  if (config->GetWall_Functions()) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(SetTurbVars_WF(geometry, solver_container, config, val_marker);)
    return;
  }

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- distance to closest neighbor ---*/
    su2double wall_dist = geometry->vertex[val_marker][iVertex]->GetNearestNeighborDistance();

    su2double solution[MAXNVAR];

    if (rough_wall) {
      /*--- Set wall values ---*/
      su2double density = solver_container[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      su2double laminar_viscosity = solver_container[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);
      su2double WallShearStress = solver_container[FLOW_SOL]->GetWallShearStress(val_marker, iVertex);

      /*--- Compute non-dimensional velocity ---*/
      su2double FrictionVel = sqrt(fabs(WallShearStress)/density);

      /*--- Compute roughness in wall units. ---*/
      su2double kPlus = FrictionVel*Roughness_Height*density/laminar_viscosity;

      /*--- Modify the omega and k to account for a rough wall. ---*/

      switch (config->GetKindRoughSSTModel()) {
        /*--- Reference 1 original Wilcox (1998). ---*/
        case ROUGHSST_MODEL::WILCOX1998: {
          su2double S_R = 0.0;
          if (kPlus <= 25)
            S_R = pow(50/(kPlus+EPS), 2);
          else
            S_R = 100/(kPlus+EPS);

          solution[0] = 0.0;
          solution[1] = FrictionVel*FrictionVel*S_R/(laminar_viscosity/density);
        } break;
        /*--- Reference 2 from D.C. Wilcox Turbulence Modeling for CFD (2006) ---*/
        case ROUGHSST_MODEL::WILCOX2006: {
          su2double S_R = 0.0;
          if (kPlus <= 5)
            S_R = pow(200/(kPlus+EPS),2);
          else
            S_R = 100/(kPlus+EPS) + (pow(200/(kPlus+EPS),2) - 100/(kPlus+EPS))*exp(5-kPlus);

          solution[0] = 0.0;
          solution[1] = FrictionVel*FrictionVel*S_R/(laminar_viscosity/density);
        } break;
        /*--- Knopp eddy viscosity limiter ---*/
        case ROUGHSST_MODEL::LIMITER_KNOPP: {
          su2double d0 = 0.03*Roughness_Height*min(1.0, pow((kPlus + EPS )/30.0, 2.0/3.0))*min(1.0, pow((kPlus + EPS)/45.0, 0.25))*min(1.0, pow((kPlus + EPS) /60, 0.25));
          solution[0] = (FrictionVel*FrictionVel / sqrt(constants[6]))*min(1.0, kPlus / 90.0);

          const su2double kappa = config->GetwallModel_Kappa();
          su2double beta_1 = constants[4];
          solution[1] = min( FrictionVel/(sqrt(constants[6])*d0*kappa), 60.0*laminar_viscosity/(density*beta_1*pow(wall_dist,2)));
        } break;
        /*--- Aupoix eddy viscosity limiter ---*/
        case (ROUGHSST_MODEL::LIMITER_AUPOIX): {
          su2double k0Plus = ( 1.0 /sqrt( constants[6])) * tanh((log10((kPlus +EPS ) / 30.0) + 1.0 - 1.0*tanh( (kPlus + EPS) / 125.0))*tanh((kPlus + EPS) / 125.0));
          su2double kwallPlus = max(0.0, k0Plus);
          su2double kwall = kwallPlus*FrictionVel*FrictionVel;

          su2double omegawallPlus = (300.0 / pow(kPlus + EPS, 2.0)) * pow(tanh(15.0 / (4.0*kPlus)), -1.0) + (191.0 / (kPlus + EPS))*(1.0 - exp(-kPlus / 250.0));

          solution[0] = kwall;
          solution[1] = omegawallPlus*FrictionVel*FrictionVel*density/laminar_viscosity;
        } break;
      }
    } else { // smooth wall
      /*--- Set wall values ---*/
      su2double density = solver_container[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      su2double laminar_viscosity = solver_container[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);

      su2double beta_1 = constants[4];
      solution[0] = 0.0;
      solution[1] = 60.0*laminar_viscosity/(density*beta_1*pow(wall_dist,2));
    }

    /*--- Set the solution values and zero the residual ---*/
    nodes->SetSolution_Old(iPoint, solution);
    nodes->SetSolution(iPoint, solution);
    LinSysRes.SetBlock_Zero(iPoint);

    if (implicit) {
      /*--- Change rows of the Jacobian (includes 1 in the diagonal) ---*/
      Jacobian.DeleteValsRowi(iPoint, 0);
      Jacobian.DeleteValsRowi(iPoint, 1);
    }
  }
  END_SU2_OMP_FOR
}


void CTurbSSTSolver::SetTurbVars_WF(CGeometry *geometry, CSolver **solver_container,
                                    const CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  /*--- von Karman constant from boundary layer theory ---*/
  const su2double kappa = config->GetwallModel_Kappa();
  const su2double minYPlus = config->GetwallModel_MinYPlus();
  /*--- relaxation factor for k-omega values ---*/
  const su2double relax = config->GetwallModel_RelFac();

  /*--- Loop over all of the vertices on this boundary marker ---*/

  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();
    const auto iPoint_Neighbor = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();
    if (!geometry->nodes->GetDomain(iPoint_Neighbor)) continue;

    su2double Y_Plus = solver_container[FLOW_SOL]->GetYPlus(val_marker, iVertex);
    su2double Lam_Visc_Wall = solver_container[FLOW_SOL]->GetNodes()->GetLaminarViscosity(iPoint);

    /*--- Do not use wall model at the ipoint when y+ < "limit", use zero flux (Neumann) conditions. ---*/

    if (Y_Plus < minYPlus) {
      /* --- Use zero flux (Neumann) conditions, i.e. nothing has to be done. --- */
      continue;
    }

    su2double Eddy_Visc = solver_container[FLOW_SOL]->GetEddyViscWall(val_marker, iVertex);
    su2double k = nodes->GetSolution(iPoint_Neighbor,0);
    su2double omega = nodes->GetSolution(iPoint_Neighbor,1);
    su2double Density_Wall = solver_container[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
    su2double U_Tau = solver_container[FLOW_SOL]->GetUTau(val_marker, iVertex);
    su2double y = Y_Plus*Lam_Visc_Wall/(Density_Wall*U_Tau);

    su2double omega1 = 6.0*Lam_Visc_Wall/(0.075*Density_Wall*y*y);  // eq. 19
    su2double omega0 = U_Tau/(sqrt(0.09)*kappa*y);                  // eq. 20
    su2double omega_new = sqrt(omega0*omega0 + omega1*omega1);      // eq. 21 Nichols & Nelson
    su2double k_new = omega_new * Eddy_Visc/Density_Wall;           // eq. 22 Nichols & Nelson
                                           // (is this the correct density? paper says rho and not rho_w)

    /*--- put some relaxation factor on the k-omega values ---*/
    k += relax*(k_new - k);
    omega += relax*(omega_new - omega);

    su2double solution[MAXNVAR] = {k, omega};

    nodes->SetSolution_Old(iPoint_Neighbor,solution);
    nodes->SetSolution(iPoint_Neighbor,solution);

    LinSysRes.SetBlock_Zero(iPoint_Neighbor);

    if (implicit) {
      /*--- includes 1 in the diagonal ---*/
      Jacobian.DeleteValsRowi(iPoint_Neighbor, 0);
      Jacobian.DeleteValsRowi(iPoint_Neighbor, 1);
    }
  }
}

void CTurbSSTSolver::BC_Isothermal_Wall(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                                        CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  BC_HeatFlux_Wall(geometry, solver_container, conv_numerics, visc_numerics, config, val_marker);

}

void CTurbSSTSolver::BC_Inlet(CGeometry *geometry, CSolver **solver_container, CNumerics*, CNumerics*,
                              CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solver_container[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    const auto* V_inlet = flowSolver->GetCharacPrimVar(val_marker, iVertex);

    su2double Inlet_Vars[MAXNVAR];
    if (config->GetInlet_Profile_From_File()) {
      /*--- Non-dimensionalize Inlet_TurbVars if Inlet-Files are used. ---*/
      Inlet_Vars[0] = Inlet_TurbVars[val_marker][iVertex][0] / pow(config->GetVelocity_Ref(), 2);
      Inlet_Vars[1] = Inlet_TurbVars[val_marker][iVertex][1] * config->GetViscosity_Ref() /
                      (config->GetDensity_Ref() * pow(config->GetVelocity_Ref(), 2));
    } else {
      /*--- Obtain fluid model for computing the  kine and omega to impose at the inlet boundary. ---*/
      CFluidModel* FluidModel = flowSolver->GetFluidModel();

      /*--- Obtain flow velocity vector at inlet boundary node ---*/

      const su2double* Velocity_Inlet = &V_inlet[prim_idx.Velocity()];
      su2double Density_Inlet;
      if (config->GetKind_Regime() == ENUM_REGIME::COMPRESSIBLE) {
        Density_Inlet = V_inlet[prim_idx.Density()];
        FluidModel->SetTDState_Prho(V_inlet[prim_idx.Pressure()], Density_Inlet);
      } else {
        const su2double* Scalar_Inlet = nullptr;
        if (config->GetKind_Species_Model() != SPECIES_MODEL::NONE) {
          Scalar_Inlet = config->GetInlet_SpeciesVal(config->GetMarker_All_TagBound(val_marker));
        }
        FluidModel->SetTDState_T(V_inlet[prim_idx.Temperature()], Scalar_Inlet);
        Density_Inlet = FluidModel->GetDensity();
      }
      const su2double Laminar_Viscosity_Inlet = FluidModel->GetLaminarViscosity();
      const su2double* Turb_Properties = config->GetInlet_TurbVal(config->GetMarker_All_TagBound(val_marker));
      const su2double Intensity = Turb_Properties[0];
      const su2double viscRatio = Turb_Properties[1];
      const su2double VelMag2 = GeometryToolbox::SquaredNorm(nDim, Velocity_Inlet);

      Inlet_Vars[0] = 3.0 / 2.0 * (VelMag2 * pow(Intensity, 2));
      Inlet_Vars[1] = Density_Inlet * Inlet_Vars[0] / (Laminar_Viscosity_Inlet * viscRatio);

      if (config->GetSSTFreeStreamFromOptions()) {
        const auto turbVars = config->GetSSTFreeStreamTurbVars(sqrt(VelMag2), Density_Inlet, Laminar_Viscosity_Inlet,
                                                               viscRatio, true);
        Inlet_Vars[0] = turbVars[0];
        Inlet_Vars[1] = turbVars[1];
      }
    }
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, Inlet_Vars[iVar]);

    SetGhostPrimitives(iVertex, V_inlet);

    SetGhostGeometry(geometry, val_marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solver_container, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBounded_Turb()), val_marker);
}

void CTurbSSTSolver::BC_Outlet(CGeometry *geometry, CSolver **solver_container, CNumerics*, CNumerics*,
                               CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solver_container[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Neumann: the turbulent variable is copied from the interior before computing the flux. ---*/
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, nodes->GetSolution(iPoint, iVar));

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(val_marker, iVertex));

    SetGhostGeometry(geometry, val_marker, iVertex);
  }
  END_SU2_OMP_FOR

  /*--- The diffusive term at this boundary causes serious convergence problems. ---*/
  BoundaryFlux(geometry, solver_container, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBounded_Turb()), val_marker);
}


void CTurbSSTSolver::BC_Far_Field(CGeometry *geometry, CSolver **solver_container, CNumerics*, CNumerics*,
                                  CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solver_container[FLOW_SOL];

  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(iVertex, iVar, Solution_Inf[iVar]);

    SetGhostPrimitives(iVertex, flowSolver->GetCharacPrimVar(val_marker, iVertex));

    SetGhostGeometry(geometry, val_marker, iVertex);
  }
  END_SU2_OMP_FOR

  BoundaryFlux(geometry, solver_container, config,
               ScalarFluxOptions::BoundaryConvective(*config, config->GetBounded_Turb()), val_marker);
}

void CTurbSSTSolver::BC_Inlet_MixingPlane(CGeometry *geometry, CSolver **solver_container, CNumerics*,
                                          CNumerics*, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solver_container[FLOW_SOL];
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  /*--- The span loop below reaches a vertex of val_marker through GetOldVertex, which need not
   * cover every one of them, so every vertex starts skipped and only the ones actually filled
   * are cleared. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) ghostSkip[iVertex] = true;
  END_SU2_OMP_FOR

  for (auto iSpan = 0u; iSpan < nSpanWiseSections; iSpan++){
    const auto extAverageKine = flowSolver->GetMixingState(val_marker, iSpan, 6);
    const auto extAverageOmega = flowSolver->GetMixingState(val_marker, iSpan, 7);
    const su2double solution_j[] = {extAverageKine, extAverageOmega};

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(val_marker,iSpan); iVertex++) {

      /*--- find the node related to the vertex ---*/
      const auto iPoint = geometry->turbovertex[val_marker][iSpan][iVertex]->GetNode();

      /*--- using the other vertex information for retrieving some information ---*/
      const auto oldVertex = geometry->turbovertex[val_marker][iSpan][iVertex]->GetOldVertex();

      /*--- Index of the closest interior node ---*/
      const auto Point_Normal = geometry->vertex[val_marker][oldVertex]->GetNormal_Neighbor();

      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(oldVertex, iVar, solution_j[iVar]);

      SetGhostPrimitives(oldVertex, flowSolver->GetCharacPrimVar(val_marker, oldVertex));

      SetGhostGeometry(geometry, val_marker, oldVertex);

      SetGhostDiffusionState(geometry, oldVertex, iPoint, Point_Normal);

      /*--- SetBlendingFunc derives F1 from the wall distance and the viscous state, neither of
       * which a ghost point has, so its row takes the interior point's own value. ---*/
      ghostNodes->SetF1blending(oldVertex, nodes->GetF1blending(iPoint));
    }
    END_SU2_OMP_FOR
  }

  BoundaryFlux(geometry, solver_container, config, ScalarFluxOptions::BoundaryFull(*config), val_marker);
}

void CTurbSSTSolver::BC_Inlet_Turbo(CGeometry *geometry, CSolver **solver_container, CNumerics*,
                                    CNumerics*, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  auto* flowSolver = solver_container[FLOW_SOL];
  const auto nSpanWiseSections = config->GetnSpanWiseSections();

  /*--- Quantities for computing the  kine and omega to impose at the inlet boundary. ---*/
  CFluidModel *FluidModel = flowSolver->GetFluidModel();

  su2double Intensity = config->GetTurbulenceIntensity_FreeStream();
  su2double viscRatio = config->GetTurb2LamViscRatio_FreeStream();

  /*--- The span loop below reaches a vertex of val_marker through GetOldVertex, which need not
   * cover every one of them, so every vertex starts skipped and only the ones actually filled
   * are cleared. ---*/
  SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[val_marker]; iVertex++) ghostSkip[iVertex] = true;
  END_SU2_OMP_FOR

  for (auto iSpan = 0u; iSpan < nSpanWiseSections; iSpan++){

    /*--- Compute the inflow kine and omega using the span wise averge quntities---*/

    su2double rho       = flowSolver->GetAverageDensity(val_marker, iSpan);
    su2double pressure  = flowSolver->GetAveragePressure(val_marker, iSpan);

    FluidModel->SetTDState_Prho(pressure, rho);
    su2double muLam = FluidModel->GetLaminarViscosity();

    su2double VelMag2 = GeometryToolbox::SquaredNorm(nDim, flowSolver->GetAverageTurboVelocity(val_marker, iSpan));

    /*--- Imposed k from the intensity, omega from the imposed k and the viscosity ratio. ---*/
    su2double kine_b  = 3.0/2.0*(VelMag2*Intensity*Intensity);
    su2double omega_b = rho*kine_b/(muLam*viscRatio);

    if (config->GetSSTFreeStreamFromOptions()) {
      const auto turbVars = config->GetSSTFreeStreamTurbVars(sqrt(VelMag2), rho, muLam, viscRatio, true);
      kine_b = turbVars[0];
      omega_b = turbVars[1];
    }

    const su2double solution_j[] = {kine_b, omega_b};

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->GetnVertexSpan(val_marker,iSpan); iVertex++) {

      /*--- find the node related to the vertex ---*/
      const auto iPoint = geometry->turbovertex[val_marker][iSpan][iVertex]->GetNode();

      /*--- using the other vertex information for retrieving some information ---*/
      const auto oldVertex = geometry->turbovertex[val_marker][iSpan][iVertex]->GetOldVertex();

      /*--- Index of the closest interior node ---*/
      const auto Point_Normal = geometry->vertex[val_marker][oldVertex]->GetNormal_Neighbor();

      for (auto iVar = 0u; iVar < nVar; iVar++) ghostNodes->SetSolution(oldVertex, iVar, solution_j[iVar]);

      SetGhostPrimitives(oldVertex, flowSolver->GetCharacPrimVar(val_marker, oldVertex));

      SetGhostGeometry(geometry, val_marker, oldVertex);

      SetGhostDiffusionState(geometry, oldVertex, iPoint, Point_Normal);

      /*--- SetBlendingFunc derives F1 from the wall distance and the viscous state, neither of
       * which a ghost point has, so its row takes the interior point's own value. ---*/
      ghostNodes->SetF1blending(oldVertex, nodes->GetF1blending(iPoint));
    }
    END_SU2_OMP_FOR
  }

  BoundaryFlux(geometry, solver_container, config, ScalarFluxOptions::BoundaryFull(*config), val_marker);
}

void CTurbSSTSolver::BC_Fluid_Interface(CGeometry *geometry, CSolver **solver_container, CNumerics*,
                                        CNumerics*, CConfig *config) {
  SU2_ZONE_SCOPED

  if (solver_container[FLOW_SOL] == nullptr) return;

  const auto optConv = ScalarFluxOptions::BoundaryConvective(*config, config->GetBounded_Turb());
  const auto optVisc = ScalarFluxOptions::BoundaryDiffusive(*config, true);

  /*--- SetBlendingFunc derives F1 from the wall distance and the viscous state, neither of which
   * a ghost point has, so its row takes the interior point's own value. ---*/
  const auto fillGhostExtras = [&](unsigned long iVertex, unsigned long iPoint) {
    ghostNodes->SetF1blending(iVertex, nodes->GetF1blending(iPoint));
  };

  DispatchScheme<CScalarFlux_SST, 2>(config, [&](auto tag) {
    FluidInterfaceFluxResidual<typename decltype(tag)::type>(geometry, solver_container, config, optConv, optVisc,
                                                             fillGhostExtras);
  });
}

void CTurbSSTSolver::SetInletAtVertex(const su2double *val_inlet,
                                     unsigned short iMarker,
                                     unsigned long iVertex) {
  SU2_ZONE_SCOPED

  Inlet_TurbVars[iMarker][iVertex][0] = val_inlet[nDim+2+nDim];
  Inlet_TurbVars[iMarker][iVertex][1] = val_inlet[nDim+2+nDim+1];

}

su2double CTurbSSTSolver::GetInletAtVertex(unsigned short iMarker, unsigned long iVertex,
                                           const CGeometry* geometry, su2double* val_inlet) const {
  SU2_ZONE_SCOPED
  const auto tke_position = nDim + 2 + nDim;
  const auto omega_position = tke_position + 1;
  val_inlet[tke_position] = Inlet_TurbVars[iMarker][iVertex][0];
  val_inlet[omega_position] = Inlet_TurbVars[iMarker][iVertex][1];

  /*--- Compute boundary face area for this vertex. ---*/

  su2double Normal[MAXNDIM] = {0.0};
  geometry->vertex[iMarker][iVertex]->GetNormal(Normal);
  return GeometryToolbox::Norm(nDim, Normal);}

void CTurbSSTSolver::SetUniformInlet(const CConfig* config, unsigned short iMarker) {
  SU2_ZONE_SCOPED
  if (config->GetMarker_All_KindBC(iMarker) == INLET_FLOW) {
    for (unsigned long iVertex = 0; iVertex < nVertex[iMarker]; iVertex++) {
      Inlet_TurbVars[iMarker][iVertex][0] = GetTke_Inf();
      Inlet_TurbVars[iMarker][iVertex][1] = GetOmega_Inf();
    }
  }

}


void CTurbSSTSolver::SetDES_LengthScale(CSolver **solver, CGeometry *geometry, CConfig *config){

  const auto kind_hybridRANSLES = config->GetKind_HybridRANSLES();

  auto* flowNodes = su2staticcast_p<CFlowVariable*>(solver[FLOW_SOL]->GetNodes());

  /*--- Work space of the EDDES length scale, private to each thread and reused for all its points. ---*/
  ShearLayerWorkspace slaWorkspace;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++){

    const su2double StrainMag = max(flowNodes->GetStrainMag(iPoint), 1e-12);
    const auto Vorticity      = flowNodes->GetVorticity(iPoint);
    const su2double VortMag   = max(GeometryToolbox::Norm(3, Vorticity), 1e-12);

    const su2double kappa2 = 0.41*0.41;
    const su2double wallDist2 = geometry->nodes->GetWall_Distance(iPoint)*geometry->nodes->GetWall_Distance(iPoint);

    const su2double eddyVisc = nodes->GetmuT(iPoint)/flowNodes->GetDensity(iPoint);
    const su2double lamVisc = flowNodes->GetLaminarViscosity(iPoint)/flowNodes->GetDensity(iPoint);

    const su2double C_DES1 = 0.78;
    const su2double C_DES2 = 0.61;

    const su2double h_max = geometry->nodes->GetMaxLength(iPoint);
    su2double h_wn = 0.0;
    if (kind_hybridRANSLES == SST_IDDES || kind_hybridRANSLES == SST_SIDDES) {
      const auto normal = geometry->nodes->GetWallNormal(iPoint);
      if (normal != nullptr) {
        const auto coord = geometry->nodes->GetCoord(iPoint);
        for (const auto neighbor : geometry->nodes->GetPoints(iPoint)) {
          const auto neighborCoord = geometry->nodes->GetCoord(neighbor);
          h_wn = max(h_wn, GeometryToolbox::WallNormalEdgeLength(nDim, coord, neighborCoord, normal));
        }
      }
    }
    const su2double C_DES = C_DES1 * nodes->GetF1blending(iPoint) + C_DES2 * (1-nodes->GetF1blending(iPoint));
    const su2double l_RANS = max(sqrt(max(nodes->GetSolution(iPoint, 0), 0.0)) /
                                 max(constants[6] * nodes->GetSolution(iPoint, 1), 1e-10), 1e-10);

    su2double DES_lengthScale = 0.0;

    /*--- DDES uses f_d only when the LES length is shorter. IDDES always blends the two lengths, so its
     LES weight is 1-ftilda_d even when the LES length exceeds the RANS length. ---*/
    su2double lesSensor = 0.0;

    switch(kind_hybridRANSLES){
      /*--- SST DDES and IDDES follow Gritskevich et al. (DOI:10.1007/s10494-011-9378-4). ---*/
      case SST_DDES: {

        const su2double r_d = (eddyVisc + lamVisc) / max((kappa2*wallDist2 * sqrt(0.5 * (StrainMag*StrainMag + VortMag*VortMag))), 1e-10);
        const su2double C_d1 = 20.0;
        const su2double C_d2 = 3.0;

        const su2double f_d = 1 - tanh(pow(C_d1 * r_d, C_d2));

        const su2double l_LES = C_DES * h_max;

        DES_lengthScale = l_RANS - f_d * max(0.0, l_RANS - l_LES);
        if (l_RANS > l_LES) lesSensor = f_d;

        break;
      }
      case SST_IDDES: {

        // Constants
        const su2double C_w = 0.15;
        const su2double C_dt1 = 20.0;
        const su2double C_dt2 = 3.0;
        const su2double C_l = 5.0;
        const su2double C_t = 1.87;

        const su2double alpha = 0.25 - sqrt(wallDist2) / h_max;
        const su2double f_b = min(2.0 * exp(-9.0 * alpha*alpha), 1.0);
        const su2double r_dt = eddyVisc / max((kappa2*wallDist2 * sqrt(0.5 * (StrainMag*StrainMag + VortMag*VortMag))), 1e-10);
        const su2double f_dt = 1 - tanh(pow(C_dt1 * r_dt, C_dt2));
        const su2double ftilda_d = max(1.0 - f_dt, f_b);

        const su2double r_dl = lamVisc / max((kappa2*wallDist2 * sqrt(0.5 * (StrainMag*StrainMag + VortMag*VortMag))), 1e-10);
        const su2double f_l = tanh(pow(C_l*C_l*r_dl, 10.0));
        const su2double f_t = tanh(pow(C_t*C_t*r_dt, 3.0));
        const su2double f_e2 = 1.0 - max(f_t, f_l);
        const su2double f_e1 = alpha >= 0.0 ? 2.0 * exp(-11.09*alpha*alpha) : 2.0 * exp(-9.0*alpha*alpha);
        const su2double f_e = f_e2 * max((f_e1 - 1.0), 0.0);

        const su2double Delta = min(max(C_w * max(sqrt(wallDist2), h_max), h_wn), h_max);
        const su2double l_LES = C_DES * Delta;

        DES_lengthScale = ftilda_d *(1.0+f_e)*l_RANS + (1.0 - ftilda_d) * l_LES;
        lesSensor = 1.0 - ftilda_d;

        break;
      }
      case SST_SIDDES: {
        /*--- Simplified IDDES of Gritskevich et al. (Section 5 and Eq. 12): IDDES without the elevating
         function f_e. ---*/

        // Constants
        const su2double C_w = 0.15;
        const su2double C_dt1 = 20.0;
        const su2double C_dt2 = 3.0;

        const su2double alpha = 0.25 - sqrt(wallDist2) / h_max;
        const su2double f_b = min(2.0 * exp(-9.0 * alpha*alpha), 1.0);
        const su2double r_dt = eddyVisc / max((kappa2*wallDist2 * sqrt(0.5 * (StrainMag*StrainMag + VortMag*VortMag))), 1e-10);
        const su2double f_dt = 1 - tanh(pow(C_dt1 * r_dt, C_dt2));
        const su2double ftilda_d = max(1.0 - f_dt, f_b);

        const su2double Delta = min(max(C_w * max(sqrt(wallDist2), h_max), h_wn), h_max);
        const su2double l_LES = C_DES * Delta;

        DES_lengthScale = ftilda_d*l_RANS + (1.0 - ftilda_d) * l_LES;
        lesSensor = 1.0 - ftilda_d;

        break;
      }
      case SST_EDDES: {
        /*--- DDES with the shear-layer-adapted subgrid length-scale of Shur et al. (An Enhanced Version of DES with
         Rapid Transition from RANS to LES in Separated Flows, Flow Turbulence Combust 95, 2015), applied to the SST model
         as in Guseva et al. (Flow Turbulence Combust 98, 2017) and Xiao et al. (Int. J. Heat Fluid Flow 85, 2020). ---*/

        const su2double r_d = (eddyVisc + lamVisc) / max((kappa2*wallDist2 * sqrt(0.5 * (StrainMag*StrainMag + VortMag*VortMag))), 1e-10);
        const su2double C_d1 = 20.0;
        const su2double C_d2 = 3.0;

        const su2double f_d = 1 - tanh(pow(C_d1 * r_d, C_d2));

        const su2double delta = ShearLayerAdaptedLengthScale(geometry, iPoint, Vorticity, f_d < 0.99, slaWorkspace);

        const su2double l_LES = C_DES * delta;
        DES_lengthScale = l_RANS - f_d * max(0.0, l_RANS - l_LES);
        if (l_RANS > l_LES) lesSensor = f_d;

        break;
      }
    }

    nodes->SetDES_LengthScale(iPoint, max(DES_lengthScale, 1e-10));
    nodes->SetLES_Mode(iPoint, lesSensor);

  }
  END_SU2_OMP_FOR
}

void CTurbSSTSolver::ComputeUnderRelaxationFactor(CSolver** solver_container, const CConfig *config) {
  SU2_ZONE_SCOPED

  const su2double allowableRatio = config->GetMaxUpdateFractionSST();

  ComputeUnderRelaxationFactorHelper(solver_container, allowableRatio);
}