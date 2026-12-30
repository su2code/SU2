/*!
 * \file CNEMONSSolver.cpp
 * \brief Headers of the CNEMONSSolver class
 * \author S. R. Copeland, F. Palacios, W. Maier.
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

#include "../../include/solvers/CNEMONSSolver.hpp"
#include "../../include/variables/CNEMONSVariable.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CFVMFlowSolverBase.inl"

/*--- Explicit instantiation of the parent class of CNEMOEulerSolver,
 *    to spread the compilation over two cpp files. ---*/
template class CFVMFlowSolverBase<CNEMOEulerVariable, ENUM_REGIME::COMPRESSIBLE>;

CNEMONSSolver::CNEMONSSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh) :
               CNEMOEulerSolver(geometry, config, iMesh, true) {
  SU2_ZONE_SCOPED

  Viscosity_Inf      = config->GetViscosity_FreeStreamND();
  Prandtl_Lam        = config->GetPrandtl_Lam();
  Prandtl_Turb       = config->GetPrandtl_Turb();

  /*--- Only the fine-grid wall vertices need storage when a component is requested. ---*/
  if (iMesh == MESH_0) {
    for (unsigned short iField = 0; iField < config->GetnVolumeOutput(); ++iField) {
      const auto field = config->GetVolumeOutput_Field(iField);
      if (field == "HEAT_FLUX_COMPONENTS" || field == "HEAT_FLUX_TR" || field == "HEAT_FLUX_VE" ||
          field == "HEAT_FLUX_DIFF") {
        HeatFluxComponents.resize(nMarker);
        for (unsigned long iMarker = 0; iMarker < nMarker; ++iMarker)
          if (config->GetViscous_Wall(iMarker)) HeatFluxComponents[iMarker].resize(nVertex[iMarker]);
        break;
      }
    }
  }

  /*--- Initialize the secondary values for direct derivative approximations ---*/
  switch(config->GetDirectDiff()) {
    case D_VISCOSITY:
      SU2_TYPE::SetDerivative(Viscosity_Inf, 1.0);
      break;
    default:
      /*--- Already done upstream. ---*/
      break;
  }

}

void CNEMONSSolver::Preprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config, unsigned short iMesh,
                              unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED

  const auto InnerIter = config->GetInnerIter();
  const bool limiter = (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE) && (InnerIter <= config->GetLimiterIter());
  const bool van_albada = config->GetKind_SlopeLimit_Flow() == LIMITER::VAN_ALBADA_EDGE;
  const bool muscl = config->GetMUSCL_Flow() && (iMesh == MESH_0);
  const bool center = config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED;
  const bool wall_functions = config->GetWall_Functions();

  /*--- Common preprocessing steps (implemented by CNEMOEulerSolver) ---*/

  CommonPreprocessing(geometry, solver_container, config, iMesh, iRKStep, RunTime_EqSystem, Output);

  /*--- Compute gradient for MUSCL reconstruction. ---*/

  if (config->GetReconstructionGradientRequired() && muscl && !center) {
    switch (config->GetKind_Gradient_Method_Recon()) {
      case GREEN_GAUSS:
        SetPrimitive_Gradient_GG(geometry, config, true); break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES:
        SetPrimitive_Gradient_LS(geometry, config, true); break;
      default: break;
    }
  }

  /*--- Compute gradient of the primitive variables ---*/

  if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
    SetPrimitive_Gradient_GG(geometry, config);
  }
  else if (config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
    SetPrimitive_Gradient_LS(geometry, config);
  }

  /*--- Compute the limiters ---*/

  if (muscl && !center && limiter && !van_albada && !Output) {
    SetPrimitive_Limiter(geometry, config);
  }

  /*--- Compute vorticity and strain mag. ---*/

  if (Output) ComputeVorticityAndStrainMag(*config, geometry, iMesh);

  /*--- Compute the TauWall from the wall functions ---*/

  if (wall_functions) {
    SetTau_Wall_WF(geometry, solver_container, config);
  }
}

unsigned long CNEMONSSolver::SetPrimitive_Variables(CSolver **solver_container,CConfig *config, bool Output) {
  SU2_ZONE_SCOPED

  /*--- Number of non-physical points, local to the thread, needs
   *    further reduction if function is called in parallel ---*/
  unsigned long nonPhysicalPoints = 0;

  const TURB_MODEL turb_model = config->GetKind_Turb_Model();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint ++) {

    /*--- Retrieve the value of the kinetic energy (if needed). ---*/

    su2double eddy_visc = 0.0;

    if (turb_model != TURB_MODEL::NONE && solver_container[TURB_SOL] != nullptr) {
      eddy_visc = solver_container[TURB_SOL]->GetNodes()->GetmuT(iPoint);

      nodes->SetEddyViscosity(iPoint, eddy_visc);
    }

    /*--- Compressible flow, primitive variables. ---*/

    bool nonphysical = nodes->SetPrimVar(iPoint,FluidModel);

    /* Check for non-realizable states for reporting. */

    nonPhysicalPoints += nonphysical;

  }
  END_SU2_OMP_FOR
  return nonPhysicalPoints;
}

void CNEMONSSolver::SetPrimitive_Gradient_GG(CGeometry *geometry, const CConfig *config, bool reconstruction) {
  SU2_ZONE_SCOPED

  auto& gradient = reconstruction ? nodes->GetGradient_Reconstruction() : nodes->GetGradient_Primitive();
  const auto comm = reconstruction? MPI_QUANTITIES::PRIMITIVE_GRAD_REC : MPI_QUANTITIES::PRIMITIVE_GRADIENT;
  const auto commPer = reconstruction? PERIODIC_PRIM_GG_R : PERIODIC_PRIM_GG;

  /*--- Get indices of species & mixture density ---*/
  const unsigned short RHOS_INDEX = nodes->GetRhosIndex();
  const unsigned short RHO_INDEX  = nodes->GetRhoIndex();

  /*--- Modify species density to mass concentration ---*/
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    su2double primitives_aux[MAXNVAR] = {0.0};
    for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
      primitives_aux[iVar] = nodes->GetPrimitive(iPoint, iVar);
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      primitives_aux[RHOS_INDEX+iSpecies] = primitives_aux[RHOS_INDEX+iSpecies]/primitives_aux[RHO_INDEX];
    for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
      nodes->SetPrimitive_Aux(iPoint, iVar, primitives_aux[iVar] );
  }

  const auto& primitives = nodes->GetPrimitive_Aux();

  computeGradientsGreenGauss(this, comm, commPer, *geometry, *config, primitives, 0, nPrimVarGrad, prim_idx.Velocity(), gradient);
}

void CNEMONSSolver::Viscous_Residual(CGeometry *geometry,
                                     CSolver **solver_container,
                                     CNumerics **numerics_container,
                                     CConfig *config, unsigned short iMesh,
                                     unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  CNumerics* numerics = numerics_container[VISC_TERM];

  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {

    /*--- Points, coordinates and normal vector in edge ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetCoord(geometry->nodes->GetCoord(iPoint),
                       geometry->nodes->GetCoord(jPoint) );
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Primitive variables, and gradient ---*/
    numerics->SetConservative   (nodes->GetSolution(iPoint),
                                 nodes->GetSolution(jPoint) );
    numerics->SetPrimitive      (nodes->GetPrimitive(iPoint),
                                 nodes->GetPrimitive(jPoint) );
    numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                 nodes->GetGradient_Primitive(jPoint) );

    /*--- Pass supplementary information to CNumerics ---*/
    SetNumericsThermoState(numerics, nodes, iPoint, nodes, jPoint);

    /*--- Transport properties ---*/
    SetNumericsTransportState(numerics, nodes, iPoint, nodes, jPoint);

    /*--- Compute and update residual ---*/
    auto residual = numerics->ComputeResidual(config);

    /*--- Check for NaNs before applying the residual to the linear system ---*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, residual);

    /*--- Update the residual and Jacobian ---*/
    if (!err) {
      LinSysRes.SubtractBlock(iPoint, residual);
      LinSysRes.AddBlock(jPoint, residual);
      if (implicit) {
        Jacobian.UpdateBlocksSub(iEdge, iPoint, jPoint, residual.jacobian_i, residual.jacobian_j);
      }
    }
  } //iEdge
}

void CNEMONSSolver::SetWallVelocity_Strong(const CConfig* config, unsigned long iPoint, const su2double* velocity) {

  /*--- Impose the wall velocity on one conserved state and keep its internal energy. ---*/
  auto UpdateWallState = [&](auto Get, auto Add) {
    su2double density = 0.0;
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      density += Get(iSpecies);

    su2double mom2 = 0.0;
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      const su2double mom = Get(nSpecies+iDim);
      mom2 += mom*mom;
    }
    su2double ke_old = 0.0;
    if (density > EPS) ke_old = 0.5*mom2/density;

    su2double vel2 = 0.0;
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      Add(nSpecies+iDim, density*velocity[iDim] - Get(nSpecies+iDim));
      vel2 += velocity[iDim]*velocity[iDim];
    }
    Add(nSpecies+nDim, 0.5*density*vel2 - ke_old);
  };

  UpdateWallState(
    [&](unsigned long iVar) -> su2double { return nodes->GetSolution_Old(iPoint, iVar); },
    [&](unsigned long iVar, su2double delta) {
      nodes->SetSolution_Old(iPoint, iVar, nodes->GetSolution_Old(iPoint, iVar) + delta);
    });

  /*--- Classical RK4 rebuilds the last stage from Solution_New, so that state needs the same wall velocity. ---*/
  if (config->GetKind_TimeIntScheme() == CLASSICAL_RK4_EXPLICIT) {
    UpdateWallState(
      [&](unsigned long iVar) -> su2double { return nodes->GetSolution_New(iPoint, iVar); },
      [&](unsigned long iVar, su2double delta) { nodes->AddSolution_New(iPoint, iVar, delta); });
  }

  /*--- Remove any contribution to the momentum residual and truncation error at this node. ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++)
    LinSysRes(iPoint, nSpecies+iDim) = 0.0;
  nodes->SetVel_ResTruncError_Zero(iPoint);
}

void CNEMONSSolver::SetWallEnergyFlux_Weak(unsigned long iPoint, unsigned long jPoint, su2double Twall,
                                           su2double Tvewall, su2double pcontrol, su2double area,
                                           su2double dist, su2double *residual) const {

  /*--- Temperatures at the wall point (i) and at its closest normal neighbor (j) ---*/
  const su2double Ti   = nodes->GetTemperature(iPoint);
  const su2double Tj   = nodes->GetTemperature(jPoint);
  const su2double Tvei = nodes->GetTemperature_ve(iPoint);
  const su2double Tvej = nodes->GetTemperature_ve(jPoint);

  /*--- Thermal conductivities at the wall point ---*/
  const su2double ktr = nodes->GetThermalConductivity(iPoint);
  const su2double kve = nodes->GetThermalConductivity_ve(iPoint);

  /*--- Conductive heat flux from the normal neighbor, plus a term that is proportional
   to the difference between the target wall temperature and the current one. The
   second term drives the solution at the wall towards the target temperature. ---*/
  residual[nSpecies+nDim]   = ((ktr*(Ti-Tj)    + kve*(Tvei-Tvej)) +
                               (ktr*(Twall-Ti) + kve*(Tvewall-Tvei))*pcontrol)*area/dist;
  residual[nSpecies+nDim+1] = (kve*(Tvei-Tvej) + kve*(Tvewall-Tvei)*pcontrol)*area/dist;
}

void CNEMONSSolver::BC_HeatFluxNonCatalytic_Wall(CGeometry *geometry,
                                                 CSolver **solver_container,
                                                 CNumerics *conv_numerics,
                                                 CNumerics *sour_numerics,
                                                 CConfig *config,
                                                 unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/
  const auto Marker_Tag = config->GetMarker_All_TagBound(val_marker);
  su2double Wall_HeatFlux = config->GetWall_HeatFlux(Marker_Tag) / config->GetHeat_Flux_Ref();
  if (config->GetIntegrated_HeatFlux()) {
    Wall_HeatFlux /= geometry->GetSurfaceArea(config, val_marker);
  }
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  /*--- Loop over all of the vertices on this boundary marker ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
    const su2double Area = GeometryToolbox::Norm(nDim, Normal);

    /*--- Initialize the convective & viscous residuals to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++) {Res_Visc[iVar] = 0.0;}

    /*--- Use the specified total heat flux and split off the vib.-el. contribution
     assuming equal normal temperature gradients. ---*/
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double kve = nodes->GetThermalConductivity_ve(iPoint);

    Res_Visc[nSpecies+nDim]   = Wall_HeatFlux*Area;
    Res_Visc[nSpecies+nDim+1] = Wall_HeatFlux*Area * kve/(ktr+kve);

    /*--- Impose the value of the velocity as a strong boundary
    condition (Dirichlet). Fix the velocity and remove any
    contribution to the residual at this node. ---*/
    const su2double zero[MAXNDIM] = {0.0};
    SetWallVelocity_Strong(config, iPoint, zero);

    /*--- Apply viscous residual to the linear system ---*/
    LinSysRes.SubtractBlock(iPoint, Res_Visc);

    if (implicit) {
      /*--- Enforce the no-slip boundary condition in a strong way ---*/
      for (int iVar = nSpecies; iVar < nSpecies+nDim; iVar++) {
        Jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }

  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::BC_HeatFlux_Wall(CGeometry *geometry,
                                     CSolver **solver_container,
                                     CNumerics *conv_numerics,
                                     CNumerics *sour_numerics,
                                     CConfig *config,
                                     unsigned short val_marker) {
  SU2_ZONE_SCOPED

  bool catalytic = config->GetCatalytic_Wall(val_marker);

  if (catalytic) { BC_HeatFluxCatalytic_Wall(geometry, solver_container, conv_numerics,
                                             sour_numerics, config, val_marker);

  } else { BC_HeatFluxNonCatalytic_Wall(geometry, solver_container, conv_numerics,
                                        sour_numerics, config, val_marker);
  }
}

void CNEMONSSolver::BC_HeatFluxCatalytic_Wall(CGeometry *geometry,
                                              CSolver **solver_container,
                                              CNumerics *conv_numerics,
                                              CNumerics *sour_numerics,
                                              CConfig *config,
                                              unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- The catalytic contribution to a heat-flux wall is not implemented. ---*/
  SU2_MPI::Error("BC_HEATFLUX with catalytic wall: Not operational in NEMO.", CURRENT_FUNCTION);
}

void CNEMONSSolver::BC_Isothermal_Wall(CGeometry *geometry, CSolver **solver_container,
                                       CNumerics *conv_numerics, CNumerics *sour_numerics,
                                       CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  bool catalytic = config->GetCatalytic_Wall(val_marker);

  if (catalytic) { BC_IsothermalCatalytic_Wall(geometry, solver_container, conv_numerics,
                                             sour_numerics, config, val_marker);

  } else { BC_IsothermalNonCatalytic_Wall(geometry, solver_container, conv_numerics,
                                          sour_numerics, config, val_marker);
  }
}

void CNEMONSSolver::BC_IsothermalNonCatalytic_Wall(CGeometry *geometry,
                                                   CSolver **solver_container,
                                                   CNumerics *conv_numerics,
                                                   CNumerics *sour_numerics,
                                                   CConfig *config,
                                                   unsigned short val_marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool ionization = config->GetIonization();

  if (ionization) {
    SU2_MPI::Error("NEED TO TAKE A CLOSER LOOK AT THE JACOBIAN W/ IONIZATION",CURRENT_FUNCTION);
  }

  /*--- Define 'proportional control' constant ---*/
  const su2double C = 5;

  /*--- Identify the boundary ---*/
  const auto Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  /*--- Retrieve the specified wall temperature ---*/
  const su2double Twall = config->GetIsothermal_Temperature(Marker_Tag);

  /*--- Loop over boundary points to calculate energy flux ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
    const su2double Area = GeometryToolbox::Norm(nDim, Normal);
    su2double UnitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      UnitNormal[iDim] = Normal[iDim]/Area;

    /*--- Compute closest normal neighbor ---*/
    const auto Point_Normal = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Compute distance between wall & normal neighbor ---*/
    const auto Coord_i = geometry->nodes->GetCoord(iPoint);
    const auto Coord_j = geometry->nodes->GetCoord(Point_Normal);

    const su2double dist_ij = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

    /*--- Store the corrected velocity at the wall which will
     be zero (v = 0), unless there is grid motion (v = u_wall)---*/
    const su2double zero[MAXNDIM] = {0.0};
    SetWallVelocity_Strong(config, iPoint, zero);

    /*--- Initialize viscous residual to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar ++) {Res_Visc[iVar] = 0.0;}

    /*--- Rename variables for convenience ---*/
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double kve = nodes->GetThermalConductivity_ve(iPoint);

    /*--- Weak enforcement of the wall temperature on both energy equations ---*/
    SetWallEnergyFlux_Weak(iPoint, Point_Normal, Twall, Twall, C, Area, dist_ij, Res_Visc);

    /*--- Convective and viscous contributions to the residual at the wall ---*/
    LinSysRes.SubtractBlock(iPoint, Res_Visc);

    /*--- Calculate Jacobian for implicit time stepping ---*/
    if (implicit) {
      su2double Jacobian_i[MAXNVAR][MAXNVAR] = {{0.0}};

      /*--- Add contributions to the Jacobian from the weak enforcement of the energy equations.
       The residual depends on the temperatures of the wall point through the conduction
       term (factor 1) and through the proportional control term (factor -C). ---*/
      const auto dTdU   = nodes->GetdTdU(iPoint);
      const auto dTvedU = nodes->GetdTvedU(iPoint);
      const su2double theta = GeometryToolbox::SquaredNorm(nDim, UnitNormal);

      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        Jacobian_i[nSpecies+nDim][iVar]   = -(C-1.0)*(ktr*theta/dist_ij*dTdU[iVar] +
                                                      kve*theta/dist_ij*dTvedU[iVar])*Area;
        Jacobian_i[nSpecies+nDim+1][iVar] = -(C-1.0)*kve*theta/dist_ij*dTvedU[iVar]*Area;
      }

      /*--- Enforce the no-slip boundary condition in a strong way by
       modifying the velocity-rows of the Jacobian (1 on the diagonal).
       And add the contributions to the Jacobian due to energy. ---*/
      Jacobian.SubtractBlock2Diag(iPoint, Jacobian_i);

      for (unsigned long iVar = nSpecies; iVar < nSpecies+nDim; iVar++) {
        Jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }
  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::BC_IsothermalCatalytic_Wall(CGeometry *geometry,
                                                CSolver **solver_container,
                                                CNumerics *conv_numerics,
                                                CNumerics *sour_numerics,
                                                CConfig *config,
                                                unsigned short val_marker) {
  SU2_ZONE_SCOPED

  /*--- Call standard isothermal BC to apply no-slip and energy b.c.'s ---*/
  BC_IsothermalNonCatalytic_Wall(geometry, solver_container, conv_numerics,
                                 sour_numerics, config, val_marker);

  /*--- Transformation matrix from conservative to primitive variables ---*/
  su2double dVdU[MAXNVAR][MAXNVAR] = {{0.0}};

  /*--- Assign booleans ---*/
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool Supercatalytic_Wall = config->GetSupercatalytic_Wall();

  /*--- Get universal information ---*/
  const su2double RuSI = UNIVERSAL_GAS_CONSTANT;
  const su2double Ru = 1000.0*RuSI;
  const auto& Ms = FluidModel->GetSpeciesMolarMass();

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short RHOS_INDEX  = nodes->GetRhosIndex();
  const unsigned short RHO_INDEX   = nodes->GetRhoIndex();
  const unsigned short T_INDEX     = nodes->GetTIndex();
  const unsigned short TVE_INDEX   = nodes->GetTveIndex();

  /*--- Loop over all of the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Compute closest normal neighbor ---*/
      const auto jPoint = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

      /*--- Compute distance between wall & normal neighbor ---*/
      const auto Coord_i = geometry->nodes->GetCoord(iPoint);
      const auto Coord_j = geometry->nodes->GetCoord(jPoint);
      const su2double dij = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

      /*--- Compute dual-grid area and boundary normal ---*/
      const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
      const su2double Area = GeometryToolbox::Norm(nDim, Normal);

      /*--- Initialize the viscous residual to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) Res_Visc[iVar] = 0.0;

      /*--- Get primitive information ---*/
      const auto& Vi = nodes->GetPrimitive(iPoint);
      const auto& Vj = nodes->GetPrimitive(jPoint);
      const auto& Di = nodes->GetDiffusionCoeff(iPoint);
      const auto& eves = nodes->GetEve(iPoint);
      const auto& hs = FluidModel->ComputeSpeciesEnthalpy(Vi[T_INDEX], Vi[TVE_INDEX], eves);
      const su2double rho = Vi[RHO_INDEX];
      const auto& dTdU = nodes->GetdTdU(iPoint);
      const auto& dTvedU = nodes->GetdTvedU(iPoint);

      if (Supercatalytic_Wall) {

        const auto& Yst = config->GetSupercatalytic_Wall_Composition();

        /*--- Calculate supplementary quantities ---*/
        su2double dYdn = 0.0, SdYdn = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          dYdn = (Yst[iSpecies]-Vj[RHOS_INDEX+iSpecies]/Vj[RHO_INDEX])/dij;
          SdYdn += rho*Di[iSpecies]*dYdn;
        }

        /*--- Calculate species residual at wall ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          dYdn = (Yst[iSpecies]-Vj[RHOS_INDEX+iSpecies]/Vj[RHO_INDEX])/dij;
          Res_Visc[iSpecies]  = -(-rho*Di[iSpecies]*dYdn+Yst[iSpecies]*SdYdn)*Area;
        }

        if (implicit) {
          /*--- Initialize the transformation matrix ---*/
          for (auto iVar = 0ul; iVar < nVar; iVar++)
            for (auto jVar = 0ul; jVar < nVar; jVar++) {
              dVdU[iVar][jVar] = 0.0;
              Jacobian_j[iVar][jVar] = 0.0;
              Jacobian_i[iVar][jVar] = 0.0;
            }

          /*--- Populate transformation matrix ---*/
          // dYsdrk
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              dVdU[iSpecies][jSpecies] += -1.0/rho*Yst[iSpecies];
            dVdU[iSpecies][iSpecies] += 1.0/rho;
          }
          for (auto iVar = 0ul; iVar < nVar; iVar++) {
            dVdU[nSpecies+nDim][iVar]   = dTdU[iVar];
            dVdU[nSpecies+nDim+1][iVar] = dTvedU[iVar];
          }

          /*--- Calculate supplementary quantities ---*/
          const auto& Cvtrs = FluidModel->GetSpeciesCvTraRot();
          const auto& Cvve = nodes->GetCvve(iPoint);

          /*--- Take the primitive var. Jacobian & store in Jac. jj ---*/
          // Species mass fraction
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              Jacobian_j[iSpecies][jSpecies] += -Yst[iSpecies]*rho*Di[jSpecies]/dij;
            Jacobian_j[iSpecies][iSpecies] += rho*Di[iSpecies]/dij - SdYdn;
          }

          // Temperature
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
              Jacobian_j[nSpecies+nDim][iSpecies] += Jacobian_j[jSpecies][iSpecies]*hs[jSpecies];
            }
            Jacobian_j[nSpecies+nDim][nSpecies+nDim] += Res_Visc[iSpecies]/Area*(Ru/Ms[iSpecies] +
                                                                                 Cvtrs[iSpecies]  );
            Jacobian_j[nSpecies+nDim][nSpecies+nDim+1] += Res_Visc[iSpecies]/Area*Cvve[iSpecies];
          }

          // Vib.-El. Temperature
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              Jacobian_j[nSpecies+nDim+1][iSpecies] += Jacobian_j[jSpecies][iSpecies]*eves[jSpecies];
            Jacobian_j[nSpecies+nDim+1][nSpecies+nDim+1] += Res_Visc[iSpecies]/Area*Cvve[iSpecies];
          }

          /*--- Multiply by the transformation matrix and store in Jac. ii ---*/
          for (auto iVar = 0ul; iVar < nVar; iVar++)
            for (auto jVar = 0ul; jVar < nVar; jVar++)
              for (auto kVar = 0ul; kVar < nVar; kVar++)
                Jacobian_i[iVar][jVar] += Jacobian_j[iVar][kVar]*dVdU[kVar][jVar]*Area;

          /*--- Apply to the linear system ---*/
          Jacobian.SubtractBlock2Diag(iPoint, Jacobian_i);
        }

      } else {

        if (implicit) {
          SU2_MPI::Error("Implicit not currently available for partially catalytic wall.",CURRENT_FUNCTION);
        }

        /*--- Identify the boundary ---*/
        string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

        /*--- Get isothermal wall temp ----*/
        const su2double Tw = config->GetIsothermal_Temperature(Marker_Tag);

        /*--- Get wall catalytic efficiency ----*/
        const su2double gam = config->GetCatalytic_Efficiency();

        /*--- Get cataltyic reaction map ---*/
        const auto& RxnTable = FluidModel->GetCatalyticRecombination();

        /*--- Common catalytic flux factor ---*/
        const su2double factor = gam*rho*sqrt(Ru*Tw/2/PI_NUMBER)*Area;

        /*--- Compute catalytic recombination flux ---*/
        // Ref: 10.2514/6.2022-1636
        // ws = gam_s*Ys*rho_wall*sqrt(Ru*Tw/(2*Pi*M_combine)*Area
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          int Index = SU2_TYPE::Int(RxnTable(iSpecies,1));
          Res_Visc[iSpecies] = RxnTable(iSpecies,0)*factor*Vi[Index]/Vi[RHO_INDEX]*sqrt(1/Ms[Index]);
        }
      }

      /*--- Energy carried by the species fluxes. The species residuals already include the area. ---*/
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
        Res_Visc[nSpecies+nDim]   += Res_Visc[iSpecies]*hs[iSpecies];
        Res_Visc[nSpecies+nDim+1] += Res_Visc[iSpecies]*eves[iSpecies];
      }

      /*--- Viscous contribution to the residual at the wall ---*/
      LinSysRes.SubtractBlock(iPoint, Res_Visc);
    }
  }
}

void CNEMONSSolver::BC_Smoluchowski_Maxwell(CGeometry *geometry,
                                            CSolver **solver_container,
                                            CNumerics *conv_numerics,
                                            CNumerics *visc_numerics,
                                            CConfig *config,
                                            unsigned short val_marker) {
  SU2_ZONE_SCOPED


  const bool ionization = config->GetIonization();
  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);

  if (ionization) {
    SU2_MPI::Error("NEED TO TAKE A CLOSER LOOK AT THE JACOBIAN W/ IONIZATION", CURRENT_FUNCTION);
  }

  /*--- Define 'proportional control' constant ---*/
  const su2double C = 1;

  /*---Define under-relaxation factors --- */
  const su2double alpha_V = 0.1;
  const su2double alpha_T = 1.0;

  /*--- Identify the boundary ---*/
  string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  /*--- Retrieve the specified wall temperature and accomodation coefficients---*/
  const su2double Twall = config->GetIsothermal_Temperature(Marker_Tag);
  const su2double TMAC  = 1.0;
  const su2double TAC   = 1.0;

  /*--- Extract necessary indices ---*/
  const unsigned short T_INDEX   = nodes->GetTIndex();
  const unsigned short VEL_INDEX = nodes->GetVelIndex();
  const unsigned short TVE_INDEX = nodes->GetTveIndex();
  const unsigned short RHOS_INDEX = nodes->GetRhosIndex();

  /*--- Universal gas constant [J/(kmol*K)] and molar masses [kg/kmol] ---*/
  const su2double Ru = 1000.0*UNIVERSAL_GAS_CONSTANT;
  const auto& Ms = FluidModel->GetSpeciesMolarMass();

  /*--- Loop over boundary points to calculate energy flux ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for(auto iVertex = 0ul; iVertex < geometry->nVertex[val_marker]; iVertex++) {

    const auto iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto Normal = geometry->vertex[val_marker][iVertex]->GetNormal();
    const su2double Area = GeometryToolbox::Norm(nDim, Normal);

    su2double UnitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      UnitNormal[iDim] = Normal[iDim]/Area;

    /*--- Compute closest normal neighbor ---*/
    const auto jPoint = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Compute distance between wall & normal neighbor ---*/
    const auto Coord_i = geometry->nodes->GetCoord(iPoint);
    const auto Coord_j = geometry->nodes->GetCoord(jPoint);

    const su2double dij = GeometryToolbox::Distance(nDim, Coord_i, Coord_j);

    /*--- Calculate Pressure ---*/
    const su2double Pi   = nodes->GetPressure(iPoint);

    /*--- Temperature at the wall point ---*/
    const su2double Ti   = nodes->GetTemperature(iPoint);

    /*--- Rename variables for convenience ---*/
    const su2double ktr  = nodes->GetThermalConductivity(iPoint);
    const su2double kve  = nodes->GetThermalConductivity_ve(iPoint);

    /*--- Retrieve Cv*density ---*/
    const su2double rhoCvtr = nodes->GetRhoCv_tr(iPoint);
    const su2double rhoCvve = nodes->GetRhoCv_ve(iPoint);

    /*--- Retrieve Flow Data ---*/
    const  su2double Viscosity = nodes->GetLaminarViscosity(iPoint);
    const su2double Density   = nodes->GetDensity(iPoint);
    const su2double Gamma     = nodes->GetGamma(iPoint);

    /*--- Retrieve Primitive Gradients ---*/
    const auto Grad_PrimVar = nodes->GetGradient_Primitive(iPoint);

    /*--- Calculate specific gas constant of the mixture at the wall point --- */
    su2double GasConstant = 0.0;
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      GasConstant += nodes->GetPrimitive(iPoint, RHOS_INDEX+iSpecies)/Density * Ru/Ms[iSpecies];

    /*--- Calculate temperature gradients normal to surface---*/
    const su2double dTn = GeometryToolbox::DotProduct(nDim, Grad_PrimVar[T_INDEX], UnitNormal);
    const su2double dTven = GeometryToolbox::DotProduct(nDim, Grad_PrimVar[TVE_INDEX], UnitNormal);

    /*--- Calculate molecular mean free path ---*/
    const su2double Lambda = Viscosity/Density*sqrt(PI_NUMBER/(2.0*GasConstant*Ti));

    /*--- Local Prandtl number from the wall viscosity and conductivity. ---*/
    const su2double Prandtl_Local = Viscosity*Gamma*rhoCvtr/(Density*ktr);

    /*--- Use the vib.-el. temperature gradient directly so the slip is defined when dTn is zero. ---*/
    const su2double SlipCoeff = ((2.0-TAC)/TAC)*2.0*Gamma/(Gamma+1.0)/Prandtl_Local*Lambda;

    su2double Tslip = SlipCoeff*dTn+Twall;

    su2double Tslip_ve = Twall;
    if (rhoCvve > EPS) Tslip_ve = SlipCoeff*dTven*(kve*rhoCvtr)/(ktr*rhoCvve)+Twall;

    /*--- Calculate temperature gradients tangent to surface ---*/
    su2double Vector_Tangent_dT[MAXNDIM] = {0.0}, Vector_Tangent_dTve[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      Vector_Tangent_dT[iDim]   = Grad_PrimVar[T_INDEX][iDim] - dTn * UnitNormal[iDim];
      Vector_Tangent_dTve[iDim] = Grad_PrimVar[TVE_INDEX][iDim] - dTven * UnitNormal[iDim];
    }

    /*--- Calculate Heatflux tangent to surface ---*/
    su2double Vector_Tangent_HF[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      Vector_Tangent_HF[iDim] = -ktr*Vector_Tangent_dT[iDim]-kve*Vector_Tangent_dTve[iDim];

    /*--- Initialize viscous residual to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar ++) Res_Visc[iVar] = 0.0;

    /*--- Compute wall shear stress (using the stress tensor) ---*/
    su2double Tau[MAXNDIM][MAXNDIM] = {{0.0}};
    CNumerics::ComputeStressTensor(nDim, Tau, Grad_PrimVar+VEL_INDEX, Viscosity);

    su2double TauTangent[MAXNDIM] = {0.0};
    GeometryToolbox::TangentProjection(nDim,Tau,UnitNormal,TauTangent);

    /*--- Store the Slip Velocity at the wall */
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      Vector[iDim] = Lambda/Viscosity*(2.0-TMAC)/TMAC*(TauTangent[iDim])-3.0/4.0*(Gamma-1.0)/Gamma*Prandtl_Local/Pi*Vector_Tangent_HF[iDim];

    /*--- Local 1D Robin slopes. Bound the relaxation so large Lambda/d cannot overshoot. ---*/
    const su2double beta_V = ((2.0 - TMAC) / TMAC) * Lambda / dij;
    const su2double beta_T = SlipCoeff / dij;
    su2double beta_Tve = 0.0;
    if (rhoCvve > EPS) beta_Tve = SlipCoeff * (kve * rhoCvtr) / (ktr * rhoCvve) / dij;

    const su2double alpha_V_eff = min(alpha_V, 1.0 / (1.0 + beta_V));
    const su2double alpha_T_eff = min(alpha_T, 1.0 / (1.0 + beta_T));
    const su2double alpha_Tve_eff = min(alpha_T, 1.0 / (1.0 + beta_Tve));

    /*--- Apply under-relaxation ---*/
    Tslip    = (1.0-alpha_T_eff)*Ti+(alpha_T_eff)*Tslip;
    Tslip_ve = (1.0-alpha_Tve_eff)*nodes->GetTemperature_ve(iPoint)+(alpha_Tve_eff)*Tslip_ve;

    for (auto iDim = 0ul; iDim < nDim; iDim++){
      Vector[iDim] = (1.0-alpha_V_eff)*nodes->GetVelocity(iPoint,iDim)+(alpha_V_eff)*Vector[iDim];
    }

    /*--- Keep the slip velocity tangent to the wall. ---*/
    const su2double vDotN = GeometryToolbox::DotProduct(nDim, Vector, UnitNormal);
    for (auto iDim = 0ul; iDim < nDim; iDim++) Vector[iDim] -= vDotN * UnitNormal[iDim];

    /*--- Restriction and prolongation keep the wall momentum of coarse grids at zero. ---*/
    if (geometry->GetMGLevel() != MESH_0) for (auto iDim = 0ul; iDim < nDim; iDim++) Vector[iDim] = 0.0;

    /*--- Impose the slip velocity as a strong boundary condition ---*/
    SetWallVelocity_Strong(config, iPoint, Vector);

    /*--- Weak enforcement of the slip temperatures on both energy equations ---*/
    SetWallEnergyFlux_Weak(iPoint, jPoint, Tslip, Tslip_ve, C, Area, dij, Res_Visc);

    /*--- Work of the wall shear stress on the slipping gas. ---*/
    Res_Visc[nSpecies+nDim] -= GeometryToolbox::DotProduct(nDim, TauTangent, Vector) * Area;

    /*--- Apply to the linear system ---*/
    LinSysRes.SubtractBlock(iPoint, Res_Visc);

    /*--- Keep u = Vector after the density update, in both implicit and explicit steps. ---*/
    if (implicit) {
      su2mixedfloat* Jacobian_ii = Jacobian.GetBlock(iPoint, iPoint);
      /*--- PrepareImplicitIteration later adds Vol/dt to the diagonal, so scale the species
       * couplings by that same factor. The solved row then keeps d(rho u) = u_slip * d(rho). ---*/
      su2double diagScale = 1.0;
      const su2double dt = nodes->GetDelta_Time(iPoint);
      if (dt != 0.0) {
        const su2double vol = geometry->nodes->GetVolume(iPoint) + geometry->nodes->GetPeriodicVolume(iPoint);
        diagScale += vol / dt;
      }
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        Jacobian.DeleteValsRowi(iPoint, nSpecies+iDim);
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
          Jacobian_ii[(nSpecies+iDim)*nVar + iSpecies] = SU2_TYPE::GetValue(-diagScale * Vector[iDim]);
      }
    } else {
      su2double sumMassRes = 0.0;
      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
        sumMassRes += LinSysRes(iPoint, iSpecies);
      for (auto iDim = 0ul; iDim < nDim; iDim++)
        LinSysRes(iPoint, nSpecies+iDim) = Vector[iDim] * sumMassRes;
    }
  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::SetTau_Wall_WF(CGeometry *geometry, CSolver **solver_container, const CConfig *config) {
  SU2_ZONE_SCOPED
    SU2_MPI::Error("Wall Functions not yet operational in NEMO.", CURRENT_FUNCTION);
}

