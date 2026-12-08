/*!
 * \file CIncEulerSolver.cpp
 * \brief Main subroutines for solving incompressible flow (Euler, Navier-Stokes, etc.).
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

#include "../../include/solvers/CIncEulerSolver.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../include/fluid/CConstantDensity.hpp"
#include "../../include/fluid/CIncIdealGas.hpp"
#include "../../include/fluid/CIncIdealGasPolynomial.hpp"
#include "../../include/variables/CIncNSVariable.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/fluid/CFluidScalar.hpp"
#include "../../include/fluid/CFluidCantera.hpp"
#include "../../include/fluid/CFluidFlamelet.hpp"
#include "../../include/fluid/CFluidModel.hpp"


CIncEulerSolver::CIncEulerSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh,
                                 const bool navier_stokes) :
  CFVMFlowSolverBase<CIncEulerVariable, ENUM_REGIME::INCOMPRESSIBLE>(*geometry, *config),
  pressure_based(config->GetKind_Incomp_System() == INCOMP_SYSTEM::PRESSURE_BASED) {
  SU2_ZONE_SCOPED

  /*--- Based on the navier_stokes boolean, determine if this constructor is
   *    being called by itself, or by its derived class CIncNSSolver. ---*/
  const string description = navier_stokes? "Navier-Stokes" : "Euler";

  unsigned short iMarker;
  ifstream restart_file;
  bool restart = (config->GetRestart() || config->GetRestart_Flow());
  int Unst_RestartIter = 0;
  bool dual_time = ((config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST) ||
                    (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND));
  bool time_stepping = config->GetTime_Marching() == TIME_MARCHING::TIME_STEPPING;
  bool adjoint = (config->GetContinuous_Adjoint()) || (config->GetDiscrete_Adjoint());
  const bool centered = config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED;
  const su2double* scalar_init = nullptr;

  /* A grid is defined as dynamic if there's rigid grid movement or grid deformation AND the problem is time domain */
  dynamic_grid = config->GetDynamic_Grid();

  /*--- Store the multigrid level. ---*/
  MGLevel = iMesh;

  /*--- Check for a restart file to evaluate if there is a change in the angle of attack
   before computing all the non-dimesional quantities. ---*/

  if (restart) {

    if (iMesh == MESH_0) {

      /*--- Modify file name for a dual-time unsteady restart ---*/

      if (dual_time) {
        if (adjoint) Unst_RestartIter = SU2_TYPE::Int(config->GetUnst_AdjointIter())-1;
        else if (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST)
          Unst_RestartIter = SU2_TYPE::Int(config->GetRestart_Iter())-1;
        else Unst_RestartIter = SU2_TYPE::Int(config->GetRestart_Iter())-2;
      }

      /*--- Modify file name for a time stepping unsteady restart ---*/

      if (time_stepping) {
        if (adjoint) Unst_RestartIter = SU2_TYPE::Int(config->GetUnst_AdjointIter())-1;
        else Unst_RestartIter = SU2_TYPE::Int(config->GetRestart_Iter())-1;
      }

    }

    if (config->GetKind_Streamwise_Periodic() == ENUM_STREAMWISE_PERIODIC::MASSFLOW) {
      if (rank==MASTER_NODE) cout << "Setting streamwise periodic pressure drop from restart metadata file." << endl;
    }

    auto filename_ = config->GetFilename("flow", ".meta", Unst_RestartIter);
    Read_SU2_Restart_Metadata(geometry, config, adjoint, filename_);
  }


  /*--- Set the gamma value ---*/

  Gamma = config->GetGamma();
  Gamma_Minus_One = Gamma - 1.0;

  /*--- Define geometry constants in the solver structure.
   * Incompressible flow, primitive variables (P, vx, vy, vz, T, rho, beta, lamMu, EddyMu, Kt_eff, Cp, Cv) ---*/

  nDim = geometry->GetnDim();

  /*--- Make sure to align the sizes with the constructor of CIncEulerVariable. ---*/
  nVar = nDim + 2;
  nPrimVar = nDim + 10;
  /*--- Centered schemes only need gradients for viscous fluxes (T and v, but we need also to include P). ---*/
  nPrimVarGrad = nDim + (centered ? 2 : 4);

  /*--- Initialize nVarGrad for deallocation ---*/

  nVarGrad = nPrimVarGrad;

  nMarker      = config->GetnMarker_All();
  nPoint       = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  /*--- Store the number of vertices on each marker for deallocation later ---*/

  nVertex.resize(nMarker);
  for (iMarker = 0; iMarker < nMarker; iMarker++)
    nVertex[iMarker] = geometry->nVertex[iMarker];

  /*--- Perform the non-dimensionalization for the flow equations using the
   specified reference values. ---*/

  SetNondimensionalization(config, iMesh);

  /*--- Activate the closed-domain formulation if requested. ---*/

  closed_domain = config->GetInc_Closed_Domain();
  closed_domain_restart_pending = closed_domain && config->GetRestart();

  /*--- Initialize the thermodynamic pressure at previous time levels. ---*/

  Pressure_Thermodynamic_time_n =
      config->GetPressure_ThermodynamicND();

  Pressure_Thermodynamic_time_n1 =
      Pressure_Thermodynamic_time_n;

  Pressure_Thermodynamic_TimeIter = config->GetTimeIter();

  /*--- Check if we are executing a verification case. If so, the
   VerificationSolution object will be instantiated for a particular
   option from the available library of verification solutions. Note
   that this is done after SetNondim(), as problem-specific initial
   parameters are needed by the solution constructors. ---*/

  SetVerificationSolution(nDim, nVar, config);

  /*--- Allocate base class members. ---*/

  Allocate(*config);

  /*--- MPI + OpenMP initialization. ---*/

  HybridParallelInitialization(*config, *geometry);

  /*--- Jacobians and vector structures for implicit computations ---*/

  if (config->GetKind_TimeIntScheme_Flow() == EULER_IMPLICIT) {

    if (rank == MASTER_NODE)
      cout << "Initialize Jacobian structure (" << description << "). MG level: " << iMesh <<"." << endl;

    Jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, true, geometry, config, ReducerStrategy, true);
    if (config->GetInc_Closed_Domain_Implicit_Pressure()) Jacobian.EnablePressureCorrection();
  }
  else {
    if (rank == MASTER_NODE)
      cout << "Explicit scheme. No Jacobian structure (" << description << "). MG level: " << iMesh <<"." << endl;
  }

  /*--- Read farfield conditions ---*/

  Density_Inf     = config->GetDensity_FreeStreamND();
  Pressure_Inf    = config->GetPressure_FreeStreamND();
  Velocity_Inf    = config->GetVelocity_FreeStreamND();
  Temperature_Inf = config->GetTemperature_FreeStreamND();
  if (config->GetKind_Species_Model() != SPECIES_MODEL::NONE) scalar_init = config->GetSpecies_Init();
  GetFluidModel()->SetTDState_T(Temperature_Inf, scalar_init);
  Enthalpy_Inf = GetFluidModel()->GetEnthalpy();

  /*--- Initialize the secondary values for direct derivative approximations ---*/

  switch (config->GetDirectDiff()) {
    case NO_DERIVATIVE:
      /*--- Default ---*/
      break;
    case D_DENSITY:
      SU2_TYPE::SetDerivative(Density_Inf, 1.0);
      break;
    case D_PRESSURE:
      SU2_TYPE::SetDerivative(Pressure_Inf, 1.0);
      break;
    case D_TEMPERATURE:
      SU2_TYPE::SetDerivative(Temperature_Inf, 1.0);
      break;
    case D_MACH: case D_AOA:
    case D_SIDESLIP: case D_REYNOLDS:
    case D_TURB2LAM: case D_DESIGN:
      /*--- Already done in postprocessing of config ---*/
      break;
    default:
      break;
  }

  SetReferenceValues(*config);

  /*--- Initialize the solution to the far-field state everywhere. ---*/

  if (navier_stokes) {
    nodes = new CIncNSVariable(Pressure_Inf, Velocity_Inf, Enthalpy_Inf, nPoint, nDim, nVar, config);
  } else {
    nodes = new CIncEulerVariable(Pressure_Inf, Velocity_Inf, Enthalpy_Inf, nPoint, nDim, nVar, config);
  }
  SetBaseClassPointerToNodes();

  if (iMesh == MESH_0) {
    nodes->NonPhysicalEdgeCounter.resize(geometry->GetnEdge()) = 0;
  }

  /*--- Initial comms. ---*/

  CommunicateInitialState(geometry, config);

  /*--- Sizing edge mass flux array ---*/
  if (config->GetBounded_Scalar() || pressure_based)
    EdgeMassFluxes.resize(geometry->GetnEdge()) = su2double(0.0);

  /*--- Pressure based solver specific allocations ---*/
  if (pressure_based) {

    /*--- Initialize the edge mass flux array ---*/

    for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {

      EdgeMassFluxes[iEdge] = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        EdgeMassFluxes[iEdge] += Density_Inf * Velocity_Inf[iDim] * geometry->edges->GetNormal(iEdge)[iDim];

    }

    /*--- Allocate corrections and relaxation ---*/

    pressureCorrection.resize(nPointDomain) = su2double(0.0);
    momentumCorrection.resize(nPointDomain,nDim) = su2double(0.0);
    EdgeMassFluxCorrection.resize(geometry->GetnEdge()) =  su2double(0.0);
    alpha_p.resize(nPointDomain)  = su2double(1.0);

  }

  /*--- Add the solver name. ---*/
  SolverName = "INC.FLOW";

  /*--- Finally, check that the static arrays will be large enough (keep this
   *    check at the bottom to make sure we consider the "final" values). ---*/
  if((nDim > MAXNDIM) || (nPrimVar > MAXNVAR))
    SU2_MPI::Error("Oops! The CIncEulerSolver static array sizes are not large enough.", CURRENT_FUNCTION);
}

CIncEulerSolver::~CIncEulerSolver() {
  SU2_ZONE_SCOPED

  for(auto& model : FluidModel) delete model;
}

void CIncEulerSolver::SetNondimensionalization(CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  su2double Temperature_FreeStream = 0.0,  ModVel_FreeStream = 0.0,Energy_FreeStream = 0.0,
  ModVel_FreeStreamND = 0.0, Omega_FreeStream = 0.0, Omega_FreeStreamND = 0.0, Viscosity_FreeStream = 0.0,
  Thermal_Conductivity_FreeStream = 0.0, SpecificHeat_Cp_FreeStream = 0.0,
  Density_FreeStream = 0.0, Pressure_FreeStream = 0.0, Pressure_Thermodynamic = 0.0, Tke_FreeStream = 0.0,
  Length_Ref = 0.0, Density_Ref = 0.0, Pressure_Ref = 0.0, Temperature_Ref = 0.0, Velocity_Ref = 0.0, Time_Ref = 0.0,
  Gas_Constant_Ref = 0.0, Omega_Ref = 0.0, Force_Ref = 0.0, Viscosity_Ref = 0.0, Conductivity_Ref = 0.0, Heat_Flux_Ref = 0.0, Energy_Ref= 0.0, Pressure_FreeStreamND = 0.0, Pressure_ThermodynamicND = 0.0, Density_FreeStreamND = 0.0,
  Temperature_FreeStreamND = 0.0, Gas_ConstantND = 0.0, Specific_Heat_CpND = 0.0, Thermal_Expansion_CoeffND = 0.0,
  Velocity_FreeStreamND[3] = {0.0, 0.0, 0.0}, Viscosity_FreeStreamND = 0.0,
  Thermal_Conductivity_FreeStreamND = 0.0, SpecificHeat_Cp_FreeStreamND = 0.0,
  Tke_FreeStreamND = 0.0, Energy_FreeStreamND = 0.0,
  Total_UnstTimeND = 0.0, Delta_UnstTimeND = 0.0;

  unsigned short iDim, iVar;

  /*--- Local variables ---*/

  su2double Mach     = config->GetMach();
  su2double Reynolds = config->GetReynolds();

  bool unsteady      = (config->GetTime_Marching() != TIME_MARCHING::STEADY);
  bool viscous       = config->GetViscous();
  bool turbulent     = ((config->GetKind_Solver() == MAIN_SOLVER::INC_RANS) ||
                        (config->GetKind_Solver() == MAIN_SOLVER::DISC_ADJ_INC_RANS));
  bool tkeNeeded     = ((turbulent) && ((config->GetKind_Turb_Model() == TURB_MODEL::SST)));
  bool energy        = config->GetEnergy_Equation();
  bool boussinesq    = (config->GetKind_DensityModel() == INC_DENSITYMODEL::BOUSSINESQ);
  bool density_init  = (config->GetKind_InitOption_Inc() == INIT_OPTION_INC::DENSITY_INIT);

  /*--- Compute dimensional free-stream values. ---*/

  Density_FreeStream     = config->GetInc_Density_Init();     config->SetDensity_FreeStream(Density_FreeStream);
  Temperature_FreeStream = config->GetInc_Temperature_Init(); config->SetTemperature_FreeStream(Temperature_FreeStream);
  Pressure_FreeStream    = 0.0; config->SetPressure_FreeStream(Pressure_FreeStream);

  /*--- The dimensional viscosity is needed to determine the free-stream conditions.
    To accomplish this, simply set the non-dimensional coefficients to the
    dimensional ones. This will be overruled later.---*/

  config->SetTemperature_Ref(1.0);
  config->SetViscosity_Ref(1.0);
  config->SetConductivity_Ref(1.0);
  config->SetGas_Constant_Ref(1.0);

  ModVel_FreeStream   = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) {
    ModVel_FreeStream += config->GetInc_Velocity_Init()[iDim]*config->GetInc_Velocity_Init()[iDim];
    config->SetVelocity_FreeStream(config->GetInc_Velocity_Init()[iDim],iDim);
  }
  ModVel_FreeStream = sqrt(ModVel_FreeStream); config->SetModVel_FreeStream(ModVel_FreeStream);

  const su2double* scalar_init = nullptr;
  if (config->GetKind_Species_Model() != SPECIES_MODEL::NONE) scalar_init = config->GetSpecies_Init();

  /*--- Build the fluid model at the operating pressure, it is rescaled below for density initialization. ---*/

  const bool constant_density = (config->GetKind_FluidModel() == CONSTANT_DENSITY);
  if (!constant_density) {
    config->SetGas_Constant(UNIVERSAL_GAS_CONSTANT/(config->GetMolecular_Weight()/1000.0));
    Pressure_Thermodynamic = config->GetPressure_Thermodynamic();
  }

  CFluidModel* auxFluidModel = nullptr;

  switch (config->GetKind_FluidModel()) {

    case CONSTANT_DENSITY:

      auxFluidModel = new CConstantDensity(Density_FreeStream, config->GetSpecific_Heat_Cp(), Temperature_FreeStream);
      break;

    case INC_IDEAL_GAS:

      auxFluidModel = new CIncIdealGas(config->GetSpecific_Heat_Cp(), config->GetGas_Constant(), Pressure_Thermodynamic, STD_REF_TEMP);
      break;

    case INC_IDEAL_GAS_POLY:

      auxFluidModel = new CIncIdealGasPolynomial<N_POLY_COEFFS>(config->GetGas_Constant(), Pressure_Thermodynamic, STD_REF_TEMP);
      if (viscous) {
        /*--- Variable Cp model via polynomial. ---*/
        for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++)
          config->SetCp_PolyCoeffND(config->GetCp_PolyCoeff(iVar), iVar);
        auxFluidModel->SetCpModel(config, Temperature_FreeStream);
      }
      break;

    case FLUID_MIXTURE:

      auxFluidModel = new CFluidScalar(Pressure_Thermodynamic, config);
      break;

    case FLUID_FLAMELET:

      auxFluidModel = new CFluidFlamelet(config, Pressure_Thermodynamic);
      break;

    case FLUID_CANTERA:

      auxFluidModel = new CFluidCantera(Pressure_Thermodynamic, config);
      auxFluidModel->SetTDState_T(Temperature_FreeStream, config->GetSpecies_Init());
      break;

    default:

      SU2_MPI::Error("Fluid model not implemented for incompressible solver.", CURRENT_FUNCTION);
      break;
  }

  auxFluidModel->SetTDState_T(Temperature_FreeStream, scalar_init);

  /*--- Density is proportional to the thermodynamic pressure, match one of the two to the initial value.
        The flamelet manifold tabulates the density, there the pressure cannot change it. ---*/

  const bool tabulated_density = (config->GetKind_DensityModel() == INC_DENSITYMODEL::FLAMELET);

  if (!constant_density) {
    if (density_init && !tabulated_density) {
      Pressure_Thermodynamic *= Density_FreeStream/auxFluidModel->GetDensity();
      auxFluidModel->SetPressure(Pressure_Thermodynamic);
      auxFluidModel->SetTDState_T(Temperature_FreeStream, scalar_init);
    } else {
      Density_FreeStream = auxFluidModel->GetDensity();
      config->SetDensity_FreeStream(Density_FreeStream);
    }
    config->SetPressure_Thermodynamic(Pressure_Thermodynamic);
  }

  if (viscous) {

    for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++)
      config->SetMu_PolyCoeffND(config->GetMu_PolyCoeff(iVar), iVar);

    /*--- Use the fluid model to compute the dimensional viscosity/conductivity. ---*/

    auxFluidModel->SetLaminarViscosityModel(config);
    auxFluidModel->SetThermalConductivityModel(config);
    Viscosity_FreeStream = auxFluidModel->GetLaminarViscosity();
    config->SetViscosity_FreeStream(Viscosity_FreeStream);
    Thermal_Conductivity_FreeStream = auxFluidModel->GetThermalConductivity();
    config->SetThermalConductivity_FreeStream(Thermal_Conductivity_FreeStream);
    SpecificHeat_Cp_FreeStream = auxFluidModel->GetCp();
    config->SetSpecificHeatCp_FreeStream(SpecificHeat_Cp_FreeStream);

    Reynolds = Density_FreeStream*ModVel_FreeStream/Viscosity_FreeStream; config->SetReynolds(Reynolds);

    /*--- Turbulence kinetic energy ---*/

    Tke_FreeStream  = 3.0/2.0*(ModVel_FreeStream*ModVel_FreeStream*config->GetTurbulenceIntensity_FreeStream()*config->GetTurbulenceIntensity_FreeStream());

  }

  /*--- The non-dim. scheme for incompressible flows uses the following ref. values:
     Reference length      = 1 m (fixed by default, grid in meters)
     Reference density     = liquid density or freestream (input)
     Reference velocity    = liquid velocity or freestream (input)
     Reference temperature = liquid temperature or freestream (input)
     Reference pressure    = Reference density * Reference velocity * Reference velocity
     Reference viscosity   = Reference Density * Reference velocity * Reference length
     This is the same non-dim. scheme as in the compressible solver.
     Note that the Re and Re Length are not used as part of initialization. ---*/

  if (config->GetRef_Inc_NonDim() == DIMENSIONAL) {
    Density_Ref     = 1.0;
    Velocity_Ref    = 1.0;
    Temperature_Ref = 1.0;
    Pressure_Ref    = 1.0;
  }
  else if (config->GetRef_Inc_NonDim() == INITIAL_VALUES) {
    Density_Ref     = Density_FreeStream;
    Velocity_Ref    = ModVel_FreeStream;
    Temperature_Ref = Temperature_FreeStream;
    Pressure_Ref    = Density_Ref*Velocity_Ref*Velocity_Ref;
  }
  else if (config->GetRef_Inc_NonDim() == REFERENCE_VALUES) {
    Density_Ref     = config->GetInc_Density_Ref();
    Velocity_Ref    = config->GetInc_Velocity_Ref();
    Temperature_Ref = config->GetInc_Temperature_Ref();
    Pressure_Ref    = Density_Ref*Velocity_Ref*Velocity_Ref;
  }
  config->SetDensity_Ref(Density_Ref);
  config->SetVelocity_Ref(Velocity_Ref);
  config->SetTemperature_Ref(Temperature_Ref);
  config->SetPressure_Ref(Pressure_Ref);

  /*--- More derived reference values ---*/

  Length_Ref       = 1.0;                                                config->SetLength_Ref(Length_Ref);
  Time_Ref         = Length_Ref/Velocity_Ref;                            config->SetTime_Ref(Time_Ref);
  Omega_Ref        = Velocity_Ref/Length_Ref;                            config->SetOmega_Ref(Omega_Ref);
  Force_Ref        = Velocity_Ref*Velocity_Ref/Length_Ref;               config->SetForce_Ref(Force_Ref);
  Heat_Flux_Ref    = Density_Ref*Velocity_Ref*Velocity_Ref*Velocity_Ref; config->SetHeat_Flux_Ref(Heat_Flux_Ref);
  Gas_Constant_Ref = Velocity_Ref*Velocity_Ref/Temperature_Ref;          config->SetGas_Constant_Ref(Gas_Constant_Ref);
  Viscosity_Ref    = Density_Ref*Velocity_Ref*Length_Ref;                config->SetViscosity_Ref(Viscosity_Ref);
  Conductivity_Ref = Viscosity_Ref*Gas_Constant_Ref;                     config->SetConductivity_Ref(Conductivity_Ref);

  /*--- Get the freestream energy. Only useful if energy equation is active. ---*/

  Energy_FreeStream = auxFluidModel->GetStaticEnergy() + 0.5*ModVel_FreeStream*ModVel_FreeStream;
  if (tkeNeeded) { Energy_FreeStream += Tke_FreeStream; };
  config->SetEnergy_FreeStream(Energy_FreeStream);

  /*--- Auxilary (dimensional) FluidModel no longer needed. ---*/
  delete auxFluidModel;

  /*--- Compute Mach number ---*/

  if (config->GetKind_FluidModel() == CONSTANT_DENSITY) {
    Mach = ModVel_FreeStream / sqrt(config->GetBulk_Modulus()/Density_FreeStream);
  } else {
    Mach = 0.0;
  }
  config->SetMach(Mach);

  /*--- Divide by reference values, to compute the non-dimensional free-stream values ---*/

  Pressure_FreeStreamND = Pressure_FreeStream/config->GetPressure_Ref();       config->SetPressure_FreeStreamND(Pressure_FreeStreamND);
  Pressure_ThermodynamicND = Pressure_Thermodynamic/config->GetPressure_Ref(); config->SetPressure_ThermodynamicND(Pressure_ThermodynamicND);
  Density_FreeStreamND  = Density_FreeStream/config->GetDensity_Ref();         config->SetDensity_FreeStreamND(Density_FreeStreamND);

  for (iDim = 0; iDim < nDim; iDim++) {
    Velocity_FreeStreamND[iDim] = config->GetVelocity_FreeStream()[iDim]/Velocity_Ref; config->SetVelocity_FreeStreamND(Velocity_FreeStreamND[iDim], iDim);
  }

  Temperature_FreeStreamND = Temperature_FreeStream/config->GetTemperature_Ref(); config->SetTemperature_FreeStreamND(Temperature_FreeStreamND);
  Gas_ConstantND      = config->GetGas_Constant()/Gas_Constant_Ref;               config->SetGas_ConstantND(Gas_ConstantND);
  Specific_Heat_CpND  = config->GetSpecific_Heat_CpND();

  Thermal_Expansion_CoeffND = config->GetThermal_Expansion_Coeff()*config->GetTemperature_Ref(); config->SetThermal_Expansion_CoeffND(Thermal_Expansion_CoeffND);

  ModVel_FreeStreamND = 0.0;
  for (iDim = 0; iDim < nDim; iDim++) ModVel_FreeStreamND += Velocity_FreeStreamND[iDim]*Velocity_FreeStreamND[iDim];
  ModVel_FreeStreamND    = sqrt(ModVel_FreeStreamND); config->SetModVel_FreeStreamND(ModVel_FreeStreamND);

  Viscosity_FreeStreamND = Viscosity_FreeStream / Viscosity_Ref;   config->SetViscosity_FreeStreamND(Viscosity_FreeStreamND);
  Thermal_Conductivity_FreeStreamND = Thermal_Conductivity_FreeStream / Conductivity_Ref;
  config->SetThermalConductivity_FreeStreamND(Thermal_Conductivity_FreeStreamND);
  SpecificHeat_Cp_FreeStreamND = SpecificHeat_Cp_FreeStream / Gas_Constant_Ref;
  config->SetSpecificHeatCp_FreeStreamND(SpecificHeat_Cp_FreeStreamND);

  Tke_FreeStream  = 3.0/2.0*(ModVel_FreeStream*ModVel_FreeStream*config->GetTurbulenceIntensity_FreeStream()*config->GetTurbulenceIntensity_FreeStream());
  config->SetTke_FreeStream(Tke_FreeStream);

  Tke_FreeStreamND  = 3.0/2.0*(ModVel_FreeStreamND*ModVel_FreeStreamND*config->GetTurbulenceIntensity_FreeStream()*config->GetTurbulenceIntensity_FreeStream());
  config->SetTke_FreeStreamND(Tke_FreeStreamND);

  Omega_FreeStream = Density_FreeStream*Tke_FreeStream/max(Viscosity_FreeStream*config->GetTurb2LamViscRatio_FreeStream(), EPS);
  config->SetOmega_FreeStream(Omega_FreeStream);

  Omega_FreeStreamND = Density_FreeStreamND*Tke_FreeStreamND/max(Viscosity_FreeStreamND*config->GetTurb2LamViscRatio_FreeStream(), EPS);
  config->SetOmega_FreeStreamND(Omega_FreeStreamND);

  const su2double MassDiffusivityND = config->GetDiffusivity_Constant() / (Velocity_Ref * Length_Ref);
  config->SetDiffusivity_ConstantND(MassDiffusivityND);

  /*--- Create one final fluid model object per OpenMP thread to be able to use them in parallel.
   *    GetFluidModel() should be used to automatically access the "right" object of each thread. ---*/

  assert(FluidModel.empty() && "Potential memory leak!");
  FluidModel.resize(omp_get_max_threads());

  for (auto& fluidModel : FluidModel) {

    switch (config->GetKind_FluidModel()) {

      case CONSTANT_DENSITY:
        fluidModel = new CConstantDensity(Density_FreeStreamND, Specific_Heat_CpND, STD_REF_TEMP / config->GetTemperature_Ref());
        break;

      case INC_IDEAL_GAS:
        fluidModel = new CIncIdealGas(Specific_Heat_CpND, Gas_ConstantND, Pressure_ThermodynamicND, STD_REF_TEMP / config->GetTemperature_Ref());
        fluidModel->SetTDState_T(Temperature_FreeStreamND);
        break;

      case FLUID_MIXTURE:
        fluidModel = new CFluidScalar(Pressure_ThermodynamicND, config);
        fluidModel->SetTDState_T(Temperature_FreeStreamND, config->GetSpecies_Init());
        break;

      case FLUID_FLAMELET:
        fluidModel = new CFluidFlamelet(config, Pressure_Thermodynamic);
        fluidModel->SetTDState_T(Temperature_FreeStreamND, config->GetSpecies_Init());
        break;

      case FLUID_CANTERA:
        fluidModel = new CFluidCantera(Pressure_ThermodynamicND, config);
        fluidModel->SetTDState_T(Temperature_FreeStreamND, config->GetSpecies_Init());
        break;

      case INC_IDEAL_GAS_POLY:
        fluidModel = new CIncIdealGasPolynomial<N_POLY_COEFFS>(Gas_ConstantND, Pressure_ThermodynamicND, STD_REF_TEMP / config->GetTemperature_Ref());
        if (viscous) {
          /*--- Variable Cp model via polynomial. ---*/
          config->SetCp_PolyCoeffND(config->GetCp_PolyCoeff(0)/Gas_Constant_Ref, 0);
          for (iVar = 1; iVar < config->GetnPolyCoeffs(); iVar++)
            config->SetCp_PolyCoeffND(config->GetCp_PolyCoeff(iVar)*pow(Temperature_Ref,iVar)/Gas_Constant_Ref, iVar);
          fluidModel->SetCpModel(config, Temperature_FreeStreamND);
        }
        fluidModel->SetTDState_T(Temperature_FreeStreamND);
        break;

    }

    if (viscous) {

      /*--- Viscosity model via polynomial. ---*/

      config->SetMu_PolyCoeffND(config->GetMu_PolyCoeff(0)/Viscosity_Ref, 0);
      for (iVar = 1; iVar < config->GetnPolyCoeffs(); iVar++)
        config->SetMu_PolyCoeffND(config->GetMu_PolyCoeff(iVar)*pow(Temperature_Ref,iVar)/Viscosity_Ref, iVar);

      /*--- Conductivity model via polynomial. ---*/

      config->SetKt_PolyCoeffND(config->GetKt_PolyCoeff(0)/Conductivity_Ref, 0);
      for (iVar = 1; iVar < config->GetnPolyCoeffs(); iVar++)
        config->SetKt_PolyCoeffND(config->GetKt_PolyCoeff(iVar)*pow(Temperature_Ref,iVar)/Conductivity_Ref, iVar);

      /*--- Set up the transport property models. ---*/

      fluidModel->SetLaminarViscosityModel(config);
      fluidModel->SetThermalConductivityModel(config);
      fluidModel->SetMassDiffusivityModel(config);
    }

  }

  Energy_FreeStreamND = GetFluidModel()->GetStaticEnergy() + 0.5*ModVel_FreeStreamND*ModVel_FreeStreamND;

  if (tkeNeeded) { Energy_FreeStreamND += Tke_FreeStreamND; };  config->SetEnergy_FreeStreamND(Energy_FreeStreamND);

  Energy_Ref = Energy_FreeStream/Energy_FreeStreamND; config->SetEnergy_Ref(Energy_Ref);

  Total_UnstTimeND = config->GetTotal_UnstTime() / Time_Ref;    config->SetTotal_UnstTimeND(Total_UnstTimeND);
  Delta_UnstTimeND = config->GetDelta_UnstTime() / Time_Ref;    config->SetDelta_UnstTimeND(Delta_UnstTimeND);

  /*--- Write output to the console if this is the master node and first domain ---*/

  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {

    cout.precision(6);

    if (config->GetRef_Inc_NonDim() == DIMENSIONAL) {
      cout << "Incompressible flow: rho_ref, vel_ref, temp_ref, p_ref" << endl;
      cout << "are set to 1.0 in order to perform a dimensional calculation." << endl;
      if (dynamic_grid) cout << "Force coefficients computed using MACH_MOTION." << endl;
      else cout << "Force coefficients computed using initial values." << endl;
    }
    else if (config->GetRef_Inc_NonDim() == INITIAL_VALUES) {
      cout << "Incompressible flow: rho_ref, vel_ref, and temp_ref" << endl;
      cout << "are based on the initial values, p_ref = rho_ref*vel_ref^2." << endl;
      if (dynamic_grid) cout << "Force coefficients computed using MACH_MOTION." << endl;
      else cout << "Force coefficients computed using initial values." << endl;
    }
    else if (config->GetRef_Inc_NonDim() == REFERENCE_VALUES) {
      cout << "Incompressible flow: rho_ref, vel_ref, and temp_ref" << endl;
      cout << "are user-provided reference values, p_ref = rho_ref*vel_ref^2." << endl;
      if (dynamic_grid) cout << "Force coefficients computed using MACH_MOTION." << endl;
      else cout << "Force coefficients computed using reference values." << endl;
    }
    cout << "The reference area for force coeffs. is " << config->GetRefArea() << " m^2." << endl;
    cout << "The reference length for force coeffs. is " << config->GetRefLength() << " m." << endl;

    cout << "The pressure is decomposed into thermodynamic and dynamic components." << endl;
    cout << "The initial value of the dynamic pressure is 0." << endl;

    cout << "Mach number: "<< config->GetMach();
    if (config->GetKind_FluidModel() == CONSTANT_DENSITY) {
      cout << ", computed using the Bulk modulus." << endl;
    } else {
      cout << ", computed using fluid speed of sound." << endl;
    }

    cout << "For external flows, the initial state is imposed at the far-field." << endl;
    cout << "Angle of attack (deg): "<< config->GetAoA() << ", computed using the initial velocity." << endl;
    cout << "Side slip angle (deg): "<< config->GetAoS() << ", computed using the initial velocity." << endl;

    if (viscous) {
      cout << "Reynolds number per meter: " << config->GetReynolds() << ", computed using initial values."<< endl;
      cout << "Reynolds number is a byproduct of inputs only (not used internally)." << endl;
    }
    cout << "SI units only. The grid should be dimensional (meters)." << endl;

    switch (config->GetKind_DensityModel()) {

      case INC_DENSITYMODEL::CONSTANT:
        if (energy) cout << "Energy equation is active and decoupled." << endl;
        else cout << "No energy equation." << endl;
        break;

      case INC_DENSITYMODEL::BOUSSINESQ:
        if (energy) cout << "Energy equation is active and coupled through Boussinesq approx." << endl;
        break;

      case INC_DENSITYMODEL::VARIABLE:
        if (energy) cout << "Energy equation is active and coupled for variable density." << endl;
        break;

      case INC_DENSITYMODEL::FLAMELET:
        cout << "Energy equation is disabled and density is obtained through flamelet manifold." << endl;
        if (config->OptionIsSet("INIT_OPTION_INC"))
          cout << "INIT_OPTION_INC is not used, the density is looked up in the flamelet manifold." << endl;
        break;
    }

    stringstream NonDimTableOut, ModelTableOut;
    stringstream Unit;

    cout << endl;
    PrintingToolbox::CTablePrinter ModelTable(&ModelTableOut);
    ModelTableOut <<"-- Models:"<< endl;

    ModelTable.AddColumn("Viscosity Model", 25);
    ModelTable.AddColumn("Conductivity Model", 26);
    ModelTable.AddColumn("Fluid Model", 25);
    ModelTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);
    ModelTable.PrintHeader();

    PrintingToolbox::CTablePrinter NonDimTable(&NonDimTableOut);
    NonDimTable.AddColumn("Name", 22);
    NonDimTable.AddColumn("Dim. value", 14);
    NonDimTable.AddColumn("Ref. value", 14);
    NonDimTable.AddColumn("Unit", 10);
    NonDimTable.AddColumn("Non-dim. value", 14);
    NonDimTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);

    NonDimTableOut <<"-- Fluid properties:"<< endl;

    NonDimTable.PrintHeader();

    if (viscous){

      switch(config->GetKind_ViscosityModel()){
      case VISCOSITYMODEL::CONSTANT:
        ModelTable << "CONSTANT_VISCOSITY";
        if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
        else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
        NonDimTable << "Viscosity" << config->GetMu_Constant() << config->GetMu_Constant()/config->GetMu_ConstantND() << Unit.str() << config->GetMu_ConstantND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;

      case VISCOSITYMODEL::FLAMELET:
        ModelTable << "FLAMELET";
        if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
        else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
        NonDimTable << "Viscosity" << "--" << "--" << Unit.str() << config->GetMu_ConstantND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;

      case VISCOSITYMODEL::COOLPROP:
        ModelTable << "COOLPROP_VISCOSITY";
        if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
        else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
        NonDimTable << "Viscosity" << "--" << "--" << Unit.str() << config->GetMu_ConstantND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;
      
      case VISCOSITYMODEL::CANTERA:
        ModelTable << "CANTERA";
        if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
        else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
        NonDimTable << "Viscosity" << "--" << "--" << Unit.str() << config->GetMu_ConstantND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;

      case VISCOSITYMODEL::SUTHERLAND:
        ModelTable << "SUTHERLAND";
        if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
        else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
        NonDimTable << "Ref. Viscosity" <<  config->GetMu_Ref() <<  config->GetViscosity_Ref() << Unit.str() << config->GetMu_RefND();
        Unit.str("");
        if      (config->GetSystemMeasurements() == SI) Unit << "K";
        else if (config->GetSystemMeasurements() == US) Unit << "R";
        NonDimTable << "Sutherland Temp." << config->GetMu_Temperature_Ref() <<  config->GetTemperature_Ref() << Unit.str() << config->GetMu_Temperature_RefND();
        Unit.str("");
        if      (config->GetSystemMeasurements() == SI) Unit << "K";
        else if (config->GetSystemMeasurements() == US) Unit << "R";
        NonDimTable << "Sutherland Const." << config->GetMu_S() << config->GetTemperature_Ref() << Unit.str() << config->GetMu_SND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;

      case VISCOSITYMODEL::POLYNOMIAL:
        ModelTable << "POLYNOMIAL_VISCOSITY";
        for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
          stringstream ss;
          ss << iVar;
          if (config->GetMu_PolyCoeff(iVar) != 0.0)
            NonDimTable << "Mu(T) Poly. Coeff. " + ss.str()  << config->GetMu_PolyCoeff(iVar) << config->GetMu_PolyCoeff(iVar)/config->GetMu_PolyCoeffND(iVar) << "-" << config->GetMu_PolyCoeffND(iVar);
        }
        Unit.str("");
        NonDimTable.PrintFooter();
        break;
      }

      switch(config->GetKind_ConductivityModel()){
      case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
        ModelTable << "CONSTANT_PRANDTL";
        NonDimTable << "Prandtl (Lam.)"  << "-" << "-" << "-" << config->GetPrandtl_Lam();
        Unit.str("");
        NonDimTable << "Prandtl (Turb.)" << "-" << "-" << "-" << config->GetPrandtl_Turb();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;

      case CONDUCTIVITYMODEL::CONSTANT:
        ModelTable << "CONSTANT";
        Unit << "W/m^2.K";
        NonDimTable << "Molecular Cond." << config->GetThermal_Conductivity_Constant() << config->GetThermal_Conductivity_Constant()/config->GetThermal_Conductivity_ConstantND() << Unit.str() << config->GetThermal_Conductivity_ConstantND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;

      case CONDUCTIVITYMODEL::FLAMELET:
        ModelTable << "FLAMELET";
        Unit << "W/m^2.K";
        NonDimTable << "Molecular Cond." << "--" << "--" << Unit.str() << config->GetThermal_Conductivity_ConstantND();
        Unit.str("");
        break;

      case CONDUCTIVITYMODEL::COOLPROP:
        ModelTable << "COOLPROP";
        Unit << "W/m^2.K";
        NonDimTable << "Molecular Cond." << "--" << "--" << Unit.str() << config->GetThermal_Conductivity_ConstantND();
        Unit.str("");
        NonDimTable.PrintFooter();
        break;
      
      case CONDUCTIVITYMODEL::CANTERA:
        ModelTable << "CANTERA";
        Unit << "W/m^2.K";
        NonDimTable << "Molecular Cond." << "--" << "--" << Unit.str() << config->GetThermal_Conductivity_ConstantND();
        Unit.str("");
        break;

      case CONDUCTIVITYMODEL::POLYNOMIAL:
        ModelTable << "POLYNOMIAL";
        for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
          stringstream ss;
          ss << iVar;
          if (config->GetKt_PolyCoeff(iVar) != 0.0)
            NonDimTable << "Kt(T) Poly. Coeff. " + ss.str()  << config->GetKt_PolyCoeff(iVar) << config->GetKt_PolyCoeff(iVar)/config->GetKt_PolyCoeffND(iVar) << "-" << config->GetKt_PolyCoeffND(iVar);
        }
        Unit.str("");
        NonDimTable.PrintFooter();
        break;
      }
    } else {
      ModelTable << "-" << "-";
    }

    switch (config->GetKind_FluidModel()){
    case CONSTANT_DENSITY:
      ModelTable << "CONSTANT_DENSITY";
      if (energy){
        Unit << "N.m/kg.K";
        NonDimTable << "Spec. Heat (Cp)" << config->GetSpecific_Heat_Cp() << config->GetSpecific_Heat_Cp()/config->GetSpecific_Heat_CpND() << Unit.str() << config->GetSpecific_Heat_CpND();
        Unit.str("");
      }
      if (boussinesq){
        Unit << "K^-1";
        NonDimTable << "Thermal Exp." << config->GetThermal_Expansion_Coeff() << config->GetThermal_Expansion_Coeff()/config->GetThermal_Expansion_CoeffND() << Unit.str() <<  config->GetThermal_Expansion_CoeffND();
        Unit.str("");
      }
      Unit << "Pa";
      NonDimTable << "Bulk Modulus" << config->GetBulk_Modulus() << 1.0 << Unit.str() <<  config->GetBulk_Modulus();
      Unit.str("");
      NonDimTable.PrintFooter();
      break;

    case INC_IDEAL_GAS:
      ModelTable << "INC_IDEAL_GAS";
      Unit << "N.m/kg.K";
      NonDimTable << "Spec. Heat (Cp)" << config->GetSpecific_Heat_Cp() << config->GetSpecific_Heat_Cp()/config->GetSpecific_Heat_CpND() << Unit.str() << config->GetSpecific_Heat_CpND();
      Unit.str("");
      Unit << "g/mol";
      NonDimTable << "Molecular weight" << config->GetMolecular_Weight()<< 1.0 << Unit.str() << config->GetMolecular_Weight();
      Unit.str("");
      Unit << "N.m/kg.K";
      NonDimTable << "Gas Constant" << config->GetGas_Constant() << config->GetGas_Constant_Ref() << Unit.str() << config->GetGas_ConstantND();
      Unit.str("");
      Unit << "Pa";
      NonDimTable << "Therm. Pressure" << config->GetPressure_Thermodynamic() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_ThermodynamicND();
      Unit.str("");
      NonDimTable.PrintFooter();
      break;

    case FLUID_MIXTURE:
      ModelTable << "FLUID_MIXTURE";
      Unit << "N.m/kg.K";
      NonDimTable << "Spec. Heat (Cp)" << config->GetSpecific_Heat_Cp() << config->GetSpecific_Heat_Cp() / config->GetSpecific_Heat_CpND() << Unit.str() << config->GetSpecific_Heat_CpND();
      Unit.str("");
      Unit << "g/mol";
      NonDimTable << "Molecular weight" << config->GetMolecular_Weight() << 1.0 << Unit.str() << config->GetMolecular_Weight();
      Unit.str("");
      Unit << "N.m/kg.K";
      NonDimTable << "Gas Constant" << config->GetGas_Constant() << config->GetGas_Constant_Ref() << Unit.str() << config->GetGas_ConstantND();
      Unit.str("");
      Unit << "Pa";
      NonDimTable << "Therm. Pressure" << config->GetPressure_Thermodynamic() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_ThermodynamicND();
      Unit.str("");
      NonDimTable.PrintFooter();
      break;

    case FLUID_FLAMELET:
      ModelTable << "FLAMELET";
      Unit << "N.m/kg.K";
      NonDimTable << "Spec. Heat (Cp)" << "--" << "--" << Unit.str() << config->GetSpecific_Heat_CpND();
      Unit.str("");
      Unit << "g/mol";
      NonDimTable << "Molecular weight" << "--" << "--" << Unit.str() << config->GetMolecular_Weight();
      Unit.str("");
      Unit << "N.m/kg.K";
      NonDimTable << "Gas Constant" << "--" << config->GetGas_Constant_Ref() << Unit.str() << config->GetGas_ConstantND();
      Unit.str("");
      Unit << "Pa";
      NonDimTable << "Therm. Pressure" << config->GetPressure_Thermodynamic() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_ThermodynamicND();
      Unit.str("");
      NonDimTable.PrintFooter();
      break;

    case FLUID_CANTERA:
      ModelTable << "CANTERA";
      if (viscous) {
        Unit << "N.m/kg.K";
        NonDimTable << "Spec. Heat (Cp)" << config->GetSpecificHeatCp_FreeStream() << 1.0 << Unit.str() << config->GetSpecificHeatCp_FreeStream();
        Unit.str("");
      }
      Unit << "Pa";
      NonDimTable << "Therm. Pressure" << config->GetPressure_Thermodynamic() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_ThermodynamicND();
      Unit.str("");
      NonDimTable.PrintFooter();
      break;

    case INC_IDEAL_GAS_POLY:
      ModelTable << "INC_IDEAL_GAS_POLY";
      Unit.str("");
      Unit << "g/mol";
      NonDimTable << "Molecular weight" << config->GetMolecular_Weight()<< 1.0 << Unit.str() << config->GetMolecular_Weight();
      Unit.str("");
      Unit << "N.m/kg.K";
      NonDimTable << "Gas Constant" << config->GetGas_Constant() << config->GetGas_Constant_Ref() << Unit.str() << config->GetGas_ConstantND();
      Unit.str("");
      Unit << "Pa";
      NonDimTable << "Therm. Pressure" << config->GetPressure_Thermodynamic() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_ThermodynamicND();
      Unit.str("");
      for (iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
        stringstream ss;
        ss << iVar;
        if (config->GetCp_PolyCoeff(iVar) != 0.0)
          NonDimTable << "Cp(T) Poly. Coeff. " + ss.str()  << config->GetCp_PolyCoeff(iVar) << config->GetCp_PolyCoeff(iVar)/config->GetCp_PolyCoeffND(iVar) << "-" << config->GetCp_PolyCoeffND(iVar);
      }
      Unit.str("");
      NonDimTable.PrintFooter();
      break;

    }


    NonDimTableOut <<"-- Initial and free-stream conditions:"<< endl;
    NonDimTable.PrintHeader();

    if      (config->GetSystemMeasurements() == SI) Unit << "Pa";
    else if (config->GetSystemMeasurements() == US) Unit << "psf";
    NonDimTable << "Dynamic Pressure" << config->GetPressure_FreeStream() << config->GetPressure_Ref() << Unit.str() << config->GetPressure_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "Pa";
    else if (config->GetSystemMeasurements() == US) Unit << "psf";
    NonDimTable << "Total Pressure" << config->GetPressure_FreeStream() + 0.5*config->GetDensity_FreeStream()*config->GetModVel_FreeStream()*config->GetModVel_FreeStream()
                << config->GetPressure_Ref() << Unit.str() << config->GetPressure_FreeStreamND() + 0.5*config->GetDensity_FreeStreamND()*config->GetModVel_FreeStreamND()*config->GetModVel_FreeStreamND();
    Unit.str("");
    if      (config->GetSystemMeasurements() == SI) Unit << "kg/m^3";
    else if (config->GetSystemMeasurements() == US) Unit << "slug/ft^3";
    NonDimTable << "Density" << config->GetDensity_FreeStream() << config->GetDensity_Ref() << Unit.str() << config->GetDensity_FreeStreamND();
    Unit.str("");
    if (energy){
      if      (config->GetSystemMeasurements() == SI) Unit << "K";
      else if (config->GetSystemMeasurements() == US) Unit << "R";
      NonDimTable << "Temperature" << config->GetTemperature_FreeStream() << config->GetTemperature_Ref() << Unit.str() << config->GetTemperature_FreeStreamND();
      Unit.str("");
    }
    if      (config->GetSystemMeasurements() == SI) Unit << "m/s";
    else if (config->GetSystemMeasurements() == US) Unit << "ft/s";
    NonDimTable << "Velocity-X" << config->GetVelocity_FreeStream()[0] << config->GetVelocity_Ref() << Unit.str() << config->GetVelocity_FreeStreamND()[0];
    NonDimTable << "Velocity-Y" << config->GetVelocity_FreeStream()[1] << config->GetVelocity_Ref() << Unit.str() << config->GetVelocity_FreeStreamND()[1];
    if (nDim == 3){
      NonDimTable << "Velocity-Z" << config->GetVelocity_FreeStream()[2] << config->GetVelocity_Ref() << Unit.str() << config->GetVelocity_FreeStreamND()[2];
    }
    NonDimTable << "Velocity Magnitude" << config->GetModVel_FreeStream() << config->GetVelocity_Ref() << Unit.str() << config->GetModVel_FreeStreamND();
    Unit.str("");

    if (viscous){
      NonDimTable.PrintFooter();
      if      (config->GetSystemMeasurements() == SI) Unit << "N.s/m^2";
      else if (config->GetSystemMeasurements() == US) Unit << "lbf.s/ft^2";
      NonDimTable << "Viscosity" << config->GetViscosity_FreeStream() << config->GetViscosity_Ref() << Unit.str() << config->GetViscosity_FreeStreamND();
      Unit.str("");
      if      (config->GetSystemMeasurements() == SI) Unit << "W/m^2.K";
      else if (config->GetSystemMeasurements() == US) Unit << "lbf/ft.s.R";
      NonDimTable << "Conductivity" << "-" << config->GetThermal_Conductivity_Ref() << Unit.str() << "-";
      Unit.str("");
      if (turbulent){
        if      (config->GetSystemMeasurements() == SI) Unit << "m^2/s^2";
        else if (config->GetSystemMeasurements() == US) Unit << "ft^2/s^2";
        NonDimTable << "Turb. Kin. Energy" << config->GetTke_FreeStream() << config->GetTke_FreeStream()/config->GetTke_FreeStreamND() << Unit.str() << config->GetTke_FreeStreamND();
        Unit.str("");
        if      (config->GetSystemMeasurements() == SI) Unit << "1/s";
        else if (config->GetSystemMeasurements() == US) Unit << "1/s";
        NonDimTable << "Spec. Dissipation" << config->GetOmega_FreeStream() << config->GetOmega_FreeStream()/config->GetOmega_FreeStreamND() << Unit.str() << config->GetOmega_FreeStreamND();
        Unit.str("");
      }
      if (config->GetKind_Species_Model() != SPECIES_MODEL::NONE) {
        if      (config->GetSystemMeasurements() == SI) Unit << "m^2/s";
        else if (config->GetSystemMeasurements() == US) Unit << "ft^2/s";
        NonDimTable << "Mass Diffusivity" << config->GetDiffusivity_Constant() << config->GetDiffusivity_Constant()/config->GetDiffusivity_ConstantND() << Unit.str() << config->GetDiffusivity_ConstantND();
        Unit.str("");
      }
    }

    NonDimTable.PrintFooter();
    NonDimTable << "Mach Number" << "-" << "-" << "-" << config->GetMach();
    if (viscous){
      NonDimTable << "Reynolds Number" << "-" << "-" << "-" << config->GetReynolds();
    }

    NonDimTable.PrintFooter();
    ModelTable.PrintFooter();

    if (unsteady){
      NonDimTableOut << "-- Unsteady conditions" << endl;
      NonDimTable.PrintHeader();
      NonDimTable << "Total Time" << config->GetMax_Time() << config->GetTime_Ref() << "s" << config->GetMax_Time()/config->GetTime_Ref();
      Unit.str("");
      NonDimTable << "Time Step" << config->GetTime_Step() << config->GetTime_Ref() << "s" << config->GetDelta_UnstTimeND();
      Unit.str("");
      NonDimTable.PrintFooter();
    }


    cout << ModelTableOut.str();
    cout << NonDimTableOut.str();
  }

}

void CIncEulerSolver::SetReferenceValues(const CConfig& config) {
  SU2_ZONE_SCOPED

  /*--- Evaluate reference values for non-dimensionalization. For dimensional or non-dim
   based on initial values, use the far-field state (inf). For a custom non-dim based
   on user-provided reference values, use the ref values to compute the forces. ---*/

  su2double RefDensity, RefVel2;

  if ((config.GetRef_Inc_NonDim() == DIMENSIONAL) ||
      (config.GetRef_Inc_NonDim() == INITIAL_VALUES)) {
    RefDensity = Density_Inf;
    RefVel2 = GeometryToolbox::SquaredNorm(nDim, Velocity_Inf);
  }
  else {
    RefDensity = config.GetInc_Density_Ref();
    RefVel2 = pow(config.GetInc_Velocity_Ref(), 2);
  }

  DynamicPressureRef = 0.5 * RefDensity * RefVel2;

  if (DynamicPressureRef < EPS) {
    DynamicPressureRef = 1.0;
  }

  AeroCoeffForceRef =  DynamicPressureRef * config.GetRefArea();

}

void CIncEulerSolver::CommonPreprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config, unsigned short iMesh,
                                          unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED

  const bool implicit   = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool center     = (config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED);
  const bool center_jst = (config->GetKind_Centered_Flow() == CENTERED::JST || config->GetKind_Centered_Flow() == CENTERED::LD2) && (iMesh == MESH_0);
  const bool outlet     = (config->GetnMarker_Outlet() != 0);
  const bool dual_time  = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST) ||
                          (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND);

  /*--- Adjust the thermodynamic pressure to conserve the total
        mass in closed-domain ideal-gas simulations. ---*/

  if (closed_domain && (!Output || closed_domain_restart_pending)) {

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    {
      /*--- Restart loading also invokes output preprocessing, before the
            historical solution fields have been initialized. Only reconstruct
            their pressures on the first actual residual preprocessing. ---*/
      const bool restoreHistory = closed_domain_restart_pending && !Output;
      const bool secondOrder = config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND;
      su2double local[4]  = {0.0, 0.0, 0.0, 0.0};
      su2double global[4] = {0.0, 0.0, 0.0, 0.0};

      const su2double gasConstant = config->GetGas_ConstantND();
      const su2double Cp = config->GetSpecific_Heat_CpND();

      const su2double Tref = STD_REF_TEMP / config->GetTemperature_Ref();

      /*--- Integrate the volume and the inverse temperature
            over the physical domain. ---*/

      for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {
        const su2double volume = geometry->nodes->GetVolume(iPoint);
        const su2double h = nodes->GetSolution(iPoint, nDim+1);
        const su2double T = h/Cp + Tref;

        local[0] += volume;
        local[1] += volume/T;
        if (restoreHistory) {
          local[2] += volume/(nodes->GetSolution_time_n(iPoint, nDim+1)/Cp + Tref);
          if (secondOrder)
            local[3] += volume/(nodes->GetSolution_time_n1(iPoint, nDim+1)/Cp + Tref);
        }
      }

      SU2_MPI::Allreduce(local, global, restoreHistory ? 4 : 2, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

      /*--- Initial mass for a uniform-density initialization on a static mesh. ---*/

      const su2double massInitial = config->GetDensity_FreeStreamND()*global[0];

      /*--- Thermodynamic pressure required to conserve mass. ---*/

      const su2double Pressure_ThermodynamicND = massInitial*gasConstant/global[1];
      const su2double Pressure_Thermodynamic = Pressure_ThermodynamicND*config->GetPressure_Ref();

      if (!Output && Jacobian.HasPressureCorrection()) {
        for (unsigned long i = 0; i < nPointDomain; ++i) {
          for (unsigned short v = 0; v < nVar; ++v) Jacobian.PressureLeft(i, v) = 0.0;
          const su2double T = nodes->GetSolution(i, nDim+1)/Cp + Tref;
          Jacobian.PressureRight(i, nDim+1) = SU2_TYPE::GetValue(
              Pressure_ThermodynamicND*geometry->nodes->GetVolume(i)/(global[1]*Cp*T*T));
        }
      }

      /*--- Advance the thermodynamic pressure history once per
            physical time step. ---*/

      if (restoreHistory) {
        Pressure_Thermodynamic_time_n = massInitial*gasConstant/global[2];
        Pressure_Thermodynamic_time_n1 = secondOrder ? massInitial*gasConstant/global[3]
                                                     : Pressure_Thermodynamic_time_n;
        Pressure_Thermodynamic_TimeIter = config->GetTimeIter();
        closed_domain_restart_pending = false;
      } else if (!Output && config->GetTimeIter() != Pressure_Thermodynamic_TimeIter) {
        Pressure_Thermodynamic_time_n1 = Pressure_Thermodynamic_time_n;
        Pressure_Thermodynamic_time_n = Pressure_ThermodynamicND;
        Pressure_Thermodynamic_TimeIter = config->GetTimeIter();
      }

      /*--- Update the configuration. ---*/

      config->SetPressure_ThermodynamicND(Pressure_ThermodynamicND);
      config->SetPressure_Thermodynamic(Pressure_Thermodynamic);

      /*--- Update the fluid model of every OpenMP thread. ---*/

      for (auto& fluidModel : FluidModel) {
        fluidModel->SetPressure(Pressure_ThermodynamicND);
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Set the primitive variables ---*/

  ompMasterAssignBarrier(ErrorCounter, 0);

  SU2_OMP_ATOMIC
  ErrorCounter += SetPrimitive_Variables(solver_container, config);

  /*--- InnerIter is not reset while recording the discrete adjoint tape. ---*/
  if (dual_time && !closed_domain_restart_pending && (config->GetInnerIter() == 0 || AD::TapeActive())) {
    RecomputeDensity_time_n(solver_container, config);
  }

  if ((iMesh == MESH_0) && (config->GetComm_Level() == COMM_FULL)) {
    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    {
      unsigned long tmp = ErrorCounter;
      SU2_MPI::Allreduce(&tmp, &ErrorCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      config->SetNonphysical_Points(ErrorCounter);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Artificial dissipation ---*/

  if (center && !Output) {
    SetMax_Eigenvalue(geometry, config);
    if (center_jst) {
      SetCentered_Dissipation_Sensor(geometry, config);
      SetUndivided_Laplacian(geometry, config);
    }
  }

  /*--- Update the beta value based on the maximum velocity. ---*/

  if (!pressure_based) SetBeta_Parameter(geometry, solver_container, config, iMesh);

  /*--- Update the pressure range in the domain for target outflow mass flow rate. ---*/

  SetRangePressure(geometry, solver_container, config, iMesh);

  /*--- Compute properties needed for mass flow BCs. ---*/

  if (outlet) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(GetOutlet_Properties(geometry, config, iMesh, Output);)
  }

  /*--- Reset flag for strong BCs. Not on the Output call at the end of the momentum iteration: the
   *    flags set by the BCs are used afterwards by the momentum coefficients and the corrections. ---*/
  if (pressure_based && !Output) {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++)
      nodes->ResetStrongBC(iPoint);
    END_SU2_OMP_FOR
  }

  /*--- Initialize the Jacobian matrix and residual, not needed for the reducer strategy
   *    as we set blocks (including diagonal ones) and completely overwrite. ---*/

  if(!ReducerStrategy && !Output) {
    LinSysRes.SetValZero();
    if (implicit) Jacobian.SetValDiagonalZero();
    else {SU2_OMP_BARRIER} // because of "nowait" in LinSysRes
  }
}

void CIncEulerSolver::Preprocessing(CGeometry *geometry, CSolver **solver_container, CConfig *config, unsigned short iMesh,
                                    unsigned short iRKStep, unsigned short RunTime_EqSystem, bool Output) {
  SU2_ZONE_SCOPED
  const auto InnerIter = config->GetInnerIter();
  const bool muscl = config->GetMUSCL_Flow() && (iMesh == MESH_0);
  const bool center = (config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED);
  const bool limiter = (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE) && (InnerIter <= config->GetLimiterIter());
  const bool van_albada = (config->GetKind_SlopeLimit_Flow() == LIMITER::VAN_ALBADA_EDGE);

  /*--- Common preprocessing steps. ---*/

  CommonPreprocessing(geometry, solver_container, config, iMesh, iRKStep, RunTime_EqSystem, Output);

  /*--- Source_Residual needs the pressure gradient to build the pressure-based solver's
  momentum source term. For a viscous run CIncNSSolver::Preprocessing computes it unconditionally,
  but this inviscid path otherwise only computes Gradient_Reconstruction, and only when MUSCL is
  on - which silently leaves the pressure gradient at zero for an inviscid PB run with
  MUSCL_FLOW=NO, or with mismatched reconstruction/base gradient methods. ---*/

  if (pressure_based) {
    switch (config->GetKind_Gradient_Method()) {
      case GREEN_GAUSS: SetPrimitive_Gradient_GG(geometry, config); break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES: SetPrimitive_Gradient_LS(geometry, config); break;
      default: break;
    }
  }

  /*--- Upwind second order reconstruction ---*/

  if (!Output && muscl && !center) {

    /*--- Gradient computation for MUSCL reconstruction. ---*/

    switch (config->GetKind_Gradient_Method_Recon()) {
      case GREEN_GAUSS:
        SetPrimitive_Gradient_GG(geometry, config, true); break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES:
        SetPrimitive_Gradient_LS(geometry, config, true); break;
      default: break;
    }

    /*--- Limiter computation ---*/

    if (limiter && !van_albada) SetPrimitive_Limiter(geometry, config);
  }
}

unsigned long CIncEulerSolver::SetPrimitive_Variables(CSolver **solver_container, const CConfig *config) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, nonPhysicalPoints = 0;

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPoint; iPoint ++) {

    /*--- Incompressible flow, primitive variables ---*/

    auto physical = nodes->SetPrimVar(iPoint,GetFluidModel());

    /* Check for non-realizable states for reporting. */

    if (!physical) nonPhysicalPoints++;
  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  return nonPhysicalPoints;
}

void CIncEulerSolver::RecomputeDensity_time_n(CSolver **solver_container, const CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Only variable-density (non-constant) cases allocate the density history. ---*/
  if (config->GetKind_DensityModel() == INC_DENSITYMODEL::CONSTANT) return;

  const bool second_order = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND);

  /*--- Reconstruct historical densities using the thermodynamic
        pressure at the corresponding physical time level. ---*/
  if (closed_domain) {

    const su2double gasConstant = config->GetGas_ConstantND();
    const su2double Cp = config->GetSpecific_Heat_CpND();
    const su2double Tref = STD_REF_TEMP/config->GetTemperature_Ref();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
      const su2double h_n = nodes->GetSolution_time_n(iPoint, nDim+1);
      const su2double T_n = h_n/Cp + Tref;
      nodes->SetDensity_time_n(iPoint, Pressure_Thermodynamic_time_n/(gasConstant*T_n));

      if (second_order) {
        const su2double h_n1 = nodes->GetSolution_time_n1(iPoint, nDim+1);
        const su2double T_n1 = h_n1/Cp + Tref;
        nodes->SetDensity_time_n1(iPoint, Pressure_Thermodynamic_time_n1/(gasConstant*T_n1));
      }
    }
    END_SU2_OMP_FOR
    return;
  }

  CVariable* speciesNodes = (solver_container[SPECIES_SOL] != nullptr)
                              ? solver_container[SPECIES_SOL]->GetNodes() : nullptr;

  /*--- The species solver only exists on the fine grid; MG with scalar-dependent density is rejected in CConfig. ---*/
  const bool needs_scalars = (config->GetKind_Species_Model() != SPECIES_MODEL::NONE);
  if (needs_scalars && speciesNodes == nullptr) return;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {

    /*--- Per-thread fluid model, mirroring the recipe in SetPrimitive_Variables. ---*/
    CFluidModel* fluidModel = GetFluidModel();

    const su2double* scalar_n = speciesNodes ? speciesNodes->GetSolution_time_n(iPoint) : nullptr;
    const su2double Enthalpy_n = nodes->GetSolution_time_n(iPoint, nDim + 1);
    fluidModel->SetTDState_h(Enthalpy_n, scalar_n);
    nodes->SetDensity_time_n(iPoint, fluidModel->GetDensity());

    if (second_order) {
      const su2double* scalar_n1 = speciesNodes ? speciesNodes->GetSolution_time_n1(iPoint) : nullptr;
      const su2double Enthalpy_n1 = nodes->GetSolution_time_n1(iPoint, nDim + 1);
      fluidModel->SetTDState_h(Enthalpy_n1, scalar_n1);
      nodes->SetDensity_time_n1(iPoint, fluidModel->GetDensity());
    }
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::SetTime_Step(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                                   unsigned short iMesh, unsigned long Iteration) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the viscous eigenvalue. ---*/
  struct LambdaVisc {
    const bool energy;

    LambdaVisc(bool e) : energy(e) {}

    FORCEINLINE su2double lambda(su2double lamVisc, su2double eddyVisc, su2double rho, su2double k, su2double cv) const {
      su2double Lambda_1 = (4.0/3.0)*(lamVisc + eddyVisc);
      su2double Lambda_2 = 0.0;
      if (energy) Lambda_2 = k / cv;
      return (Lambda_1 + Lambda_2) / rho;
    }

    FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      su2double thermalCond = 0.5*(nodes.GetThermalConductivity(iPoint) + nodes.GetThermalConductivity(jPoint));
      su2double laminarVisc = 0.5*(nodes.GetLaminarViscosity(iPoint) + nodes.GetLaminarViscosity(jPoint));
      su2double eddyVisc = 0.5*(nodes.GetEddyViscosity(iPoint) + nodes.GetEddyViscosity(jPoint));
      su2double density = 0.5*(nodes.GetDensity(iPoint) + nodes.GetDensity(jPoint));
      su2double cv = 0.5*(nodes.GetSpecificHeatCv(iPoint) + nodes.GetSpecificHeatCv(jPoint));
      return lambda(laminarVisc, eddyVisc, density, thermalCond, cv);
    }

    FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint) const {
      su2double thermalCond = nodes.GetThermalConductivity(iPoint);
      su2double laminarVisc = nodes.GetLaminarViscosity(iPoint);
      su2double eddyVisc = nodes.GetEddyViscosity(iPoint);
      su2double density = nodes.GetDensity(iPoint);
      su2double cv = nodes.GetSpecificHeatCv(iPoint);
      return lambda(laminarVisc, eddyVisc, density, thermalCond, cv);
    }

  } lambdaVisc(config->GetEnergy_Equation());

  if (pressure_based) {
    /* Define an object to compute the speed of sound, as the speed of sound is theoretically infinite,
    this makes no sense. However to be able to reuse the time step routine we artificially define the speed of sound
    to be zero such that a regular advective time step is computed */
    struct SoundSpeed {
      FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint = 0) const {
        return 0.0;
      }

    } soundSpeed;

    /*--- Now instantiate the generic implementation with the two functors above. ---*/

    SetTime_Step_impl(soundSpeed, lambdaVisc, geometry, solver_container, config, iMesh, Iteration);

  } else {
    /*--- Define an object to compute the speed of sound. ---*/
    struct SoundSpeed {
      FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
        return sqrt(0.5 * (nodes.GetBetaInc2(iPoint) + nodes.GetBetaInc2(jPoint)));
      }

      FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint) const {
        return sqrt(nodes.GetBetaInc2(iPoint));
      }

    } soundSpeed;

    /*--- Now instantiate the generic implementation with the two functors above. ---*/

    SetTime_Step_impl(soundSpeed, lambdaVisc, geometry, solver_container, config, iMesh, Iteration);
  }

}

void CIncEulerSolver::Centered_Residual(CGeometry *geometry, CSolver **solver_container, CNumerics **numerics_container,
                                     CConfig *config, unsigned short iMesh, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numerics_container[CONV_TERM + omp_get_thread_num()*MAX_TERMS];

  unsigned long iPoint, jPoint;

  const bool implicit    = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool jst_scheme  = ((config->GetKind_Centered_Flow() == CENTERED::JST || config->GetKind_Centered_Flow() == CENTERED::LD2) && (iMesh == MESH_0));
  const bool bounded_scalar = config->GetBounded_Scalar();
  const bool LD2_Scheme = (config->GetKind_Centered_Flow() == CENTERED::LD2);

  /*--- For hybrid parallel AD, pause preaccumulation if there is shared reading of
  * variables, otherwise switch to the faster adjoint evaluation mode. ---*/
  bool pausePreacc = false;
  if (ReducerStrategy) pausePreacc = AD::PausePreaccumulation();
  else AD::StartNoSharedReading();

  /*--- Loop over edge colors. ---*/
  for (auto color : EdgeColoring)
  {
  /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
  SU2_OMP_FOR_DYN(nextMultiple(OMP_MIN_SIZE, color.groupSize))
  for(auto k = 0ul; k < color.size; ++k) {

    auto iEdge = color.indices[k];

    /*--- Points in edge, set normal vectors, and number of neighbors ---*/

    iPoint = geometry->edges->GetNode(iEdge,0); jPoint = geometry->edges->GetNode(iEdge,1);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));
    numerics->SetNeighbor(geometry->nodes->GetnNeighbor(iPoint), geometry->nodes->GetnNeighbor(jPoint));

    /*--- Set primitive variables w/o reconstruction ---*/

    numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nodes->GetPrimitive(jPoint));

    /*--- Set the largest convective eigenvalue ---*/

    numerics->SetLambda(nodes->GetLambda(iPoint), nodes->GetLambda(jPoint));

    /*--- Set undivided laplacian and pressure-based sensor ---*/

    if (jst_scheme) {
      numerics->SetUndivided_Laplacian(nodes->GetUndivided_Laplacian(iPoint), nodes->GetUndivided_Laplacian(jPoint));
      numerics->SetSensor(nodes->GetSensor(iPoint), nodes->GetSensor(jPoint));
    }

    if (LD2_Scheme) {
      numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint), nodes->GetGradient_Primitive(jPoint));
      if (!geometry->nodes->GetPeriodicBoundary(iPoint) || (geometry->nodes->GetPeriodicBoundary(iPoint)
          && !geometry->nodes->GetPeriodicBoundary(jPoint))) {
        numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(jPoint));
      } else {
        numerics->SetCoord(geometry->nodes->GetCoord(iPoint), geometry->nodes->GetCoord(iPoint));
      }
    }

    /*--- Grid movement ---*/

    if (dynamic_grid) {
      numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));
    }

    /*--- Set the edge mass flux ---*/

    if (pressure_based) numerics->SetMassFlux(EdgeMassFluxes[iEdge]);

    /*--- Compute residuals, and Jacobians ---*/

    auto conv_residual = numerics->ComputeResidual(config);

    if (bounded_scalar) EdgeMassFluxes[iEdge] = conv_residual[0];

    /*--- Update residual value ---*/

    if (ReducerStrategy) {
      EdgeFluxes.SetBlock(iEdge, conv_residual);
    } else {
      LinSysRes.AddBlock(iPoint, conv_residual);
      LinSysRes.SubtractBlock(jPoint, conv_residual);
    }

    /*--- Viscous contribution, returns its Jacobians so that the matrix is updated once. ---*/

    const auto visc_residual = Viscous_Residual(
        iEdge, geometry, solver_container, numerics_container[VISC_TERM + omp_get_thread_num()*MAX_TERMS], config);

    if (implicit) UpdateJacobian(iEdge, iPoint, jPoint, conv_residual, visc_residual);
  }
  END_SU2_OMP_FOR
  } // end color loop

  /*--- Restore preaccumulation and adjoint evaluation state. ---*/
  AD::ResumePreaccumulation(pausePreacc);
  if (!ReducerStrategy) AD::EndNoSharedReading();

  if (ReducerStrategy) {
    SumEdgeFluxes(geometry);
    if (implicit)
      Jacobian.SetDiagonalAsColumnSum();
  }

}

void CIncEulerSolver::Upwind_Residual(CGeometry *geometry, CSolver **solver_container,
                                      CNumerics **numerics_container, CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  CNumerics* numerics = numerics_container[CONV_TERM + omp_get_thread_num()*MAX_TERMS];

  /*--- Static arrays of MUSCL-reconstructed primitives and secondaries (thread safety). ---*/
  su2double Primitive_i[MAXNVAR] = {0.0}, Primitive_j[MAXNVAR] = {0.0};

  unsigned long iPoint, jPoint, counter_local = 0;

  SU2_OMP_MASTER
  ErrorCounter = 0;
  END_SU2_OMP_MASTER

  const bool implicit   = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool muscl      = (config->GetMUSCL_Flow() && (iMesh == MESH_0));
  const bool limiter    = (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE);
  const bool van_albada = (config->GetKind_SlopeLimit_Flow() == LIMITER::VAN_ALBADA_EDGE);
  const bool bounded_scalar = config->GetBounded_Scalar();
  const bool multicomponent = config->GetMulticomponentFluid();

  const su2double kappa = config->GetMUSCL_Kappa_Flow();
  const su2double musclRamp = config->GetMUSCLRampValue() * config->GetNewtonKrylovRelaxation();

  /*--- For hybrid parallel AD, pause preaccumulation if there is shared reading of
  * variables, otherwise switch to the faster adjoint evaluation mode. ---*/
  bool pausePreacc = false;
  if (ReducerStrategy) pausePreacc = AD::PausePreaccumulation();
  else AD::StartNoSharedReading();

  /*--- Loop over edge colors. ---*/
  for (auto color : EdgeColoring)
  {
  /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
  SU2_OMP_FOR_DYN(nextMultiple(OMP_MIN_SIZE, color.groupSize))
  for(auto k = 0ul; k < color.size; ++k) {

    auto iEdge = color.indices[k];

    /*--- Points in edge and normal vectors ---*/

    iPoint = geometry->edges->GetNode(iEdge,0); jPoint = geometry->edges->GetNode(iEdge,1);
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Grid movement ---*/

    if (dynamic_grid)
      numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint), geometry->nodes->GetGridVel(jPoint));

    /*--- Get primitive variables ---*/

    auto V_i = nodes->GetPrimitive(iPoint);
    auto V_j = nodes->GetPrimitive(jPoint);

    /*--- High order reconstruction using MUSCL strategy ---*/

    if (muscl) {

      auto Coord_i = geometry->nodes->GetCoord(iPoint);
      auto Coord_j = geometry->nodes->GetCoord(jPoint);

      su2double Vector_ij[MAXNDIM] = {0.0};
      GeometryToolbox::Distance(nDim, Coord_j, Coord_i, Vector_ij);

      auto Gradient_i = nodes->GetGradient_Reconstruction(iPoint);
      auto Gradient_j = nodes->GetGradient_Reconstruction(jPoint);

      for (auto iVar = 0u; iVar < nPrimVarGrad; iVar++) {
        const su2double V_ij = V_j[iVar] - V_i[iVar];

        const su2double Project_Grad_i = MUSCL_Reconstruction(Gradient_i[iVar], Vector_ij, V_ij, kappa, musclRamp);
        const su2double Project_Grad_j = MUSCL_Reconstruction(Gradient_j[iVar], Vector_ij, V_ij, kappa, musclRamp);

        su2double lim_i = 1.0;
        su2double lim_j = 1.0;
        if (van_albada) {
          lim_i = LimiterHelpers<>::vanAlbadaFunction(Project_Grad_i, V_ij, EPS);
          lim_j = LimiterHelpers<>::vanAlbadaFunction(Project_Grad_j, V_ij, EPS);
        }
        else if (limiter) {
          lim_i = nodes->GetLimiter_Primitive(iPoint, iVar);
          lim_j = nodes->GetLimiter_Primitive(jPoint, iVar);
        }

        Primitive_i[iVar] = V_i[iVar] + 0.5 * lim_i * Project_Grad_i;
        Primitive_j[iVar] = V_j[iVar] - 0.5 * lim_j * Project_Grad_j;
      }

      for (auto iVar = nPrimVarGrad; iVar < nPrimVar; iVar++) {
        Primitive_i[iVar] = V_i[iVar];
        Primitive_j[iVar] = V_j[iVar];
      }
      /*--- A failed evaluation of the fluid state is a non-physical reconstruction, like a negative temperature. ---*/
      bool temperature_failed = false;
      if (multicomponent) {
        const su2double* scalar_i = solver_container[SPECIES_SOL]->GetNodes()->GetSolution(iPoint);
        const su2double* scalar_j = solver_container[SPECIES_SOL]->GetNodes()->GetSolution(jPoint);
        const bool failed_i = ComputeConsistentExtrapolation(GetFluidModel(), nDim, scalar_i, Primitive_i);
        const bool failed_j = ComputeConsistentExtrapolation(GetFluidModel(), nDim, scalar_j, Primitive_j);
        temperature_failed = failed_i || failed_j;
      }

      /*--- Check for non-physical solutions after reconstruction. If found,
       use the cell-average value of the solution. This results in a locally
       first-order approximation, but this is typically only active
       during the start-up of a calculation or difficult transients. For
       incompressible flow, only the temperature and density need to be
       checked. Pressure is the dynamic pressure (can be negative). ---*/

      if (config->GetEnergy_Equation() || temperature_failed) {
        bool bad_recon = temperature_failed;
        if (config->GetEnergy_Equation()) {
          const bool neg_temperature_i = (Primitive_i[prim_idx.Temperature()] < 0.0);
          const bool neg_temperature_j = (Primitive_j[prim_idx.Temperature()] < 0.0);

          const bool neg_density_i  = (Primitive_i[prim_idx.Density()] < 0.0);
          const bool neg_density_j  = (Primitive_j[prim_idx.Density()] < 0.0);

          bad_recon = bad_recon || neg_temperature_i || neg_temperature_j || neg_density_i || neg_density_j;
        }
        bad_recon = nodes->UpdateNonPhysicalEdgeCounter(iEdge, bad_recon);
        counter_local += bad_recon;

        if (bad_recon) {
          for (auto iVar = 0u; iVar < nPrimVar; iVar++) {
            Primitive_i[iVar] = V_i[iVar];
            Primitive_j[iVar] = V_j[iVar];
          }
        }
      }

      numerics->SetPrimitive(Primitive_i, Primitive_j);

    } else {

      /*--- Set primitive variables without reconstruction ---*/

      numerics->SetPrimitive(V_i, V_j);

    }

    /*--- Set the edge mass flux ---*/

    if (pressure_based) numerics->SetMassFlux(EdgeMassFluxes[iEdge]);

    /*--- Compute the residual ---*/

    auto conv_residual = numerics->ComputeResidual(config);

    if (config->GetInc_Closed_Domain_Spatial_Pressure()) {
      /*--- At fixed velocity, enthalpy and beta, the FDS flux is affine in
            thermodynamic pressure. Only the central dynamic pressure flux
            and the pressure-jump column of the dissipation are independent
            of density. Remove these before dividing by thermodynamic pressure.
            The central Jacobian uses artificial compressibility, so subtract
            its pressure column to isolate half the dissipation matrix. ---*/
      const auto* vi = muscl ? Primitive_i : V_i;
      const auto* vj = muscl ? Primitive_j : V_j;
      const auto* normal = geometry->edges->GetNormal(iEdge);
      su2double un = 0.0;
      for (unsigned short d = 0; d < nDim; ++d) un += vi[d+1]*normal[d];
      const su2double dp = vj[0] - vi[0];
      const su2double pmean = 0.5*(vi[0] + vj[0]);
      const su2double pth = config->GetPressure_ThermodynamicND();
      for (unsigned short v = 0; v < nVar; ++v) {
        const su2double q = v == 0 ? 1.0 : (v == nDim+1 ? vi[prim_idx.Enthalpy()] : vi[v]);
        const su2double pn = (v > 0 && v <= nDim) ? normal[v-1] : 0.0;
        const su2double centralJac = 0.5*(pn + q*un/vi[prim_idx.Beta()]);
        const su2double derivative = (conv_residual[v] - pmean*pn +
                                      (conv_residual.jacobian_i[v][0] - centralJac)*dp)/pth;
        /*--- Reducer strategy can process edges sharing a node concurrently. ---*/
        if (iPoint < nPointDomain) {
          auto& entry = Jacobian.PressureLeft(iPoint, v);
          SU2_OMP_ATOMIC
          entry += SU2_TYPE::GetValue(derivative);
        }
        if (jPoint < nPointDomain) {
          auto& entry = Jacobian.PressureLeft(jPoint, v);
          SU2_OMP_ATOMIC
          entry -= SU2_TYPE::GetValue(derivative);
        }
      }
    }

    if (bounded_scalar) EdgeMassFluxes[iEdge] = conv_residual[0];

    /*--- Update residual value ---*/

    if (ReducerStrategy) {
      EdgeFluxes.SetBlock(iEdge, conv_residual);
    }
    else {
      LinSysRes.AddBlock(iPoint, conv_residual);
      LinSysRes.SubtractBlock(jPoint, conv_residual);
    }

    /*--- Viscous contribution, returns its Jacobians so that the matrix is updated once. ---*/

    const auto visc_residual = Viscous_Residual(
        iEdge, geometry, solver_container, numerics_container[VISC_TERM + omp_get_thread_num()*MAX_TERMS], config);

    if (implicit) UpdateJacobian(iEdge, iPoint, jPoint, conv_residual, visc_residual);

  }
  END_SU2_OMP_FOR
  } // end color loop

  FinalizeResidualComputation(geometry, pausePreacc, counter_local, config);
}

bool CIncEulerSolver::ComputeConsistentExtrapolation(CFluidModel* fluidModel, unsigned short nDim,
                                                     const su2double* scalar, su2double* primitive) {
  SU2_ZONE_SCOPED
  const CIncEulerVariable::CIndices<unsigned short> prim_idx(nDim, 0);
  const su2double enthalpy = primitive[prim_idx.Enthalpy()];
  fluidModel->SetTemperatureGuess(primitive[prim_idx.Temperature()]);
  fluidModel->SetTDState_h(enthalpy, scalar);

  primitive[prim_idx.Temperature()] = fluidModel->GetTemperature();
  primitive[prim_idx.Density()] = fluidModel->GetDensity();

  return fluidModel->GetTemperatureIterationFailed();
}

void CIncEulerSolver::Source_Residual(CGeometry *geometry, CSolver **solver_container,
                                      CNumerics **numerics_container, CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /*--- Pick one numerics object per thread. ---*/
  CNumerics* numerics = numerics_container[SOURCE_FIRST_TERM + omp_get_thread_num()*MAX_TERMS];

  const bool implicit       = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool rotating_frame = config->GetRotating_Frame();
  const bool axisymmetric   = config->GetAxisymmetric();
  const bool body_force     = config->GetBody_Force();
  const bool boussinesq     = (config->GetKind_DensityModel() == INC_DENSITYMODEL::BOUSSINESQ);
  const bool viscous        = config->GetViscous();
  const bool radiation      = config->AddRadiation();
  const bool vol_heat       = config->GetHeatSource();
  const bool turbulent      = (config->GetKind_Turb_Model() != TURB_MODEL::NONE);
  const bool energy         = config->GetEnergy_Equation();
  const bool streamwise_periodic             = (config->GetKind_Streamwise_Periodic() != ENUM_STREAMWISE_PERIODIC::NONE);
  const bool streamwise_periodic_temperature = config->GetStreamwise_Periodic_Temperature();
  const bool multicomponent = config->GetMulticomponentFluid();

  AD::StartNoSharedReading();

  if (pressure_based) {

    /*--- Add pressure source term (V * gradp) ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        LinSysRes(iPoint, iDim + 1) += geometry->nodes->GetVolume(iPoint) * nodes->GetGradient_Primitive(iPoint,prim_idx.Pressure(),iDim);

    }
    END_SU2_OMP_FOR
  }

  if (body_force) {

    /*--- Loop over all points ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      /*--- Load the conservative variables ---*/

      numerics->SetConservative(nodes->GetSolution(iPoint),
                                nodes->GetSolution(iPoint));

      /*--- Set incompressible density  ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint),
                           nodes->GetDensity(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the body force source residual ---*/

      auto residual = numerics->ComputeResidual(config);

      /*--- Add the source residual to the total ---*/

      LinSysRes.AddBlock(iPoint, residual);

      if (config->GetInc_Closed_Domain_Spatial_Pressure()) {
        const su2double factor = -geometry->nodes->GetVolume(iPoint)*nodes->GetDensity(iPoint) /
                                 (config->GetForce_Ref()*config->GetPressure_ThermodynamicND());
        for (unsigned short d = 0; d < nDim; ++d)
          Jacobian.PressureLeft(iPoint, d+1) += SU2_TYPE::GetValue(factor*config->GetBody_Force_Vector()[d]);
      }

    }
    END_SU2_OMP_FOR
  }

  if (boussinesq) {

    /*--- Loop over all points ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      /*--- Load the conservative variables ---*/

      numerics->SetConservative(nodes->GetSolution(iPoint),
                                nodes->GetSolution(iPoint));

      /*--- Set incompressible density  ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint),
                           nodes->GetDensity(iPoint));

      /*--- Load the volume of the dual mesh cell ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the boussinesq source residual ---*/

      auto residual = numerics->ComputeResidual(config);

      /*--- Add the source residual to the total ---*/

      LinSysRes.AddBlock(iPoint, residual);

    }
    END_SU2_OMP_FOR
  }

  if (rotating_frame) {

    /*--- Loop over all points ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      /*--- Load the primitive variables ---*/

      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

      /*--- Set incompressible density ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint), 0.0);

      /*--- Load the volume of the dual mesh cell ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Compute the rotating frame source residual ---*/

      auto residual = numerics->ComputeResidual(config);

      /*--- Add the source residual to the total ---*/

      LinSysRes.AddBlock(iPoint, residual);

      /*--- Add the implicit Jacobian contribution ---*/

      if (implicit) Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

    }
    END_SU2_OMP_FOR
  }

  AD::EndNoSharedReading();

  if (axisymmetric) {

    /*--- For viscous problems, we need an additional gradient. ---*/

    if (viscous) {

      AD::StartNoSharedReading();

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {

        su2double yCoord          = geometry->nodes->GetCoord(iPoint, 1);
        su2double yVelocity       = nodes->GetVelocity(iPoint,1);
        su2double Total_Viscosity = (nodes->GetLaminarViscosity(iPoint) +
                                     nodes->GetEddyViscosity(iPoint));
        su2double AuxVar = 0.0;
        if (yCoord > EPS)
          AuxVar = Total_Viscosity*yVelocity/yCoord;

        /*--- Set the auxiliary variable for this node. ---*/

        nodes->SetAuxVar(iPoint, 0, AuxVar);

      }
      END_SU2_OMP_FOR

      AD::EndNoSharedReading();

      /*--- Compute the auxiliary variable gradient with GG or WLS. ---*/

      if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
        SetAuxVar_Gradient_GG(geometry, config);
      }
      if (config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
        SetAuxVar_Gradient_LS(geometry, config);
      }

    }

    /*--- loop over points ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      /*--- Conservative variables w/o reconstruction ---*/

      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

      /*--- Set incompressible density  ---*/

      numerics->SetDensity(nodes->GetDensity(iPoint),
                           nodes->GetDensity(iPoint));

      /*--- Set control volume ---*/

      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Set y coordinate ---*/

      numerics->SetCoord(geometry->nodes->GetCoord(iPoint),
                         geometry->nodes->GetCoord(iPoint));

      /*--- If viscous, we need gradients for extra terms. ---*/

      if (viscous) {

        /*--- Gradient of the primitive variables ---*/

        numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint), nullptr);

        /*--- Load the aux variable gradient that we already computed. ---*/

        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

        if(multicomponent && energy){
          /*--- retrieve number of species that are solved and set maximum static array ---*/
          int n_species = config->GetnSpecies();
          /*--- Obtain fluid model for computing the enthalpy diffusion terms. ---*/
          CFluidModel* FluidModel = solver_container[FLOW_SOL]->GetFluidModel();
          /*--- retrieve species gradient needed for multicomponent. ---*/
          CMatrixView<const su2double> Species_Grad_i = solver_container[SPECIES_SOL]->GetNodes()->GetGradient(iPoint);
          /*--- Set thermodynamic state. ---*/
          FluidModel->SetTDState_T(nodes->GetTemperature(iPoint),solver_container[SPECIES_SOL]->GetNodes()->GetSolution(iPoint));
          /*--- Get enthalpy diffusion terms and its gradients(for implicit). ---*/
          su2double EnthalpyDiffusion_i[MAX_TRANSPORTED_SPECIES]{0.0};
          su2double GradEnthalpyDiffusion_i[MAX_TRANSPORTED_SPECIES]{0.0};
          FluidModel->GetEnthalpyDiffusivity(EnthalpyDiffusion_i);
          if (implicit) FluidModel->GetGradEnthalpyDiffusivity(GradEnthalpyDiffusion_i);
          /*--- Compute Enthalpy diffusion flux and its jacobian (for implicit iterations) ---*/
          su2double flux_enthalpy_diffusion = 0.0;
          su2double jac_flux_enthalpy_diffusion = 0.0;
          for (int i_species = 0; i_species < n_species; i_species++) {
            flux_enthalpy_diffusion += EnthalpyDiffusion_i[i_species]* Species_Grad_i[i_species][1];
            if (implicit)
              jac_flux_enthalpy_diffusion += GradEnthalpyDiffusion_i[i_species] * Species_Grad_i[i_species][1];
          }

          /*--- Set heat flux and jacobian (for implicit) due to enthalpy diffusion ---*/

          numerics->SetHeatFluxDiffusion(flux_enthalpy_diffusion);
          if (implicit) numerics->SetJacHeatFluxDiffusion(jac_flux_enthalpy_diffusion);
        }
      }

      /*--- Compute Source term Residual ---*/

      auto residual = numerics->ComputeResidual(config);

      /*--- Add Residual ---*/

      LinSysRes.AddBlock(iPoint, residual);

      /*--- Implicit part ---*/

      if (implicit)
        Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }

  if (radiation) {

    AD::StartNoSharedReading();

    CNumerics* second_numerics = numerics_container[SOURCE_SECOND_TERM + omp_get_thread_num()*MAX_TERMS];

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      /*--- Store the radiation source term ---*/

      second_numerics->SetRadVarSource(solver_container[RAD_SOL]->GetNodes()->GetRadiative_SourceTerm(iPoint));

      /*--- Set control volume ---*/

      second_numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Set Cp (for implicit) ---*/

      if (implicit) second_numerics->SetSpecificHeat(nodes->GetSpecificHeatCp(iPoint), 0.0);

      /*--- Compute the residual ---*/

      auto residual = second_numerics->ComputeResidual(config);

      /*--- Add Residual ---*/

      LinSysRes.AddBlock(iPoint, residual);

      /*--- Implicit part ---*/

      if (implicit) Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

      if (vol_heat) {

        if(solver_container[RAD_SOL]->GetNodes()->GetVol_HeatSource(iPoint)) {

          auto Volume = geometry->nodes->GetVolume(iPoint);

          /*--- Subtract integrated source from the residual. ---*/
          LinSysRes(iPoint, nDim+1) -= config->GetHeatSource_Val()*Volume;
        }

      }

    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }

  if (streamwise_periodic) {

    /*--- For turbulent streamwise periodic problems w/ energy eq, we need an additional gradient of Eddy viscosity. ---*/
    if (streamwise_periodic_temperature && turbulent) {

      AD::StartNoSharedReading();

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
        /*--- Set the auxiliary variable, Eddy viscosity mu_t, for this node. ---*/
        nodes->SetAuxVar(iPoint, 0, nodes->GetEddyViscosity(iPoint));
      }
      END_SU2_OMP_FOR

      AD::EndNoSharedReading();

      /*--- Compute the auxiliary variable gradient with GG or WLS. ---*/
      if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
        SetAuxVar_Gradient_GG(geometry, config);
      }
      if (config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
        SetAuxVar_Gradient_LS(geometry, config);
      }

    } // if turbulent

    if (config->GetKind_Streamwise_Periodic() == ENUM_STREAMWISE_PERIODIC::MASSFLOW) {
      /*---------------------------------------------------------------------------------------------*/
      /*--- Update the Pressure Drop [Pa] for the Momentum source term if Massflow is prescribed. ---*/
      /*--- The Pressure drop is iteratively adapted to result in the prescribed Target-Massflow. ---*/
      /*---------------------------------------------------------------------------------------------*/

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
      {
        /*--- Compute update to Delta p based on massflow-difference ---*/
        const su2double Average_Density_Global = SPvals.Streamwise_Periodic_AvgDensity;
        const su2double Area_Global = SPvals.Streamwise_Periodic_BoundaryArea;
        const su2double TargetMassFlow = config->GetStreamwise_Periodic_TargetMassFlow() / (config->GetDensity_Ref() * config->GetVelocity_Ref());
        const su2double MassFlow_Global = SPvals.Streamwise_Periodic_MassFlow;
        const su2double ddP = 0.5 / ( Average_Density_Global * pow(Area_Global, 2)) * (pow(TargetMassFlow, 2) - pow(MassFlow_Global, 2));

        /*--- Store updated pressure difference ---*/
        const su2double damping_factor = config->GetInc_Outlet_Damping();
        SPvalsUpdated = SPvals;
        SPvalsUpdated.Streamwise_Periodic_PressureDrop += damping_factor*ddP;
        if (!config->GetDiscrete_Adjoint())
          SPvals = SPvalsUpdated;
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS

      /*--- Set delta_p, m_dot, inlet_T, integrated_heat ---*/
      numerics->SetStreamwisePeriodicValues(SPvalsUpdated);
    }
    else {
      numerics->SetStreamwisePeriodicValues(SPvals);
    }

    AD::StartNoSharedReading();

    /*--- Loop over all points ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

      /*--- Load the primitive variables ---*/
      numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

      /*--- Set incompressible density ---*/
      numerics->SetDensity(nodes->GetDensity(iPoint), 0.0);

      /*--- Load the volume of the dual mesh cell ---*/
      numerics->SetVolume(geometry->nodes->GetVolume(iPoint));

      /*--- Load the aux variable gradient that we already computed. ---*/
      if(streamwise_periodic_temperature && turbulent)
        numerics->SetAuxVarGrad(nodes->GetAuxVarGradient(iPoint), nullptr);

      /*--- Compute the streamwise periodic source residual and add to the total ---*/
      auto residual = numerics->ComputeResidual(config);
      LinSysRes.AddBlock(iPoint, residual);

      /*--- Add the implicit Jacobian contribution ---*/
      if (implicit) Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

    } // for iPoint
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();

    if(!streamwise_periodic_temperature && energy) {

      CNumerics* second_numerics = numerics_container[SOURCE_SECOND_TERM + omp_get_thread_num()*MAX_TERMS];

      /*--- Set delta_p, m_dot, inlet_T, integrated_heat ---*/
      second_numerics->SetStreamwisePeriodicValues(SPvals);

      /*--- This bit acts as a boundary condition rather than a source term. But logically it fits better here. ---*/
      for (auto iMarker = 0ul; iMarker < config->GetnMarker_All(); iMarker++) {

        /*--- Only "inlet"/donor periodic marker ---*/
        if (config->GetMarker_All_KindBC(iMarker) == PERIODIC_BOUNDARY &&
            config->GetMarker_All_PerBound(iMarker) == 1) {

          SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
          for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {

            auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

            if (!geometry->nodes->GetDomain(iPoint)) continue;

            /*--- Load the primitive variables ---*/
            second_numerics->SetPrimitive(nodes->GetPrimitive(iPoint), nullptr);

            /*--- Set incompressible density ---*/
            second_numerics->SetDensity(nodes->GetDensity(iPoint), 0.0);

            /*--- Set the specific heat ---*/
            second_numerics->SetSpecificHeat(nodes->GetSpecificHeatCp(iPoint), 0.0);

            /*--- Set the area normal ---*/
            second_numerics->SetNormal(geometry->vertex[iMarker][iVertex]->GetNormal());

            /*--- Compute the streamwise periodic source residual and add to the total ---*/
            auto residual = second_numerics->ComputeResidual(config);
            LinSysRes.AddBlock(iPoint, residual);

          }// for iVertex
          END_SU2_OMP_FOR
        }// if periodic inlet boundary
      }// for iMarker
    }// if !streamwise_periodic_temperature
  }// if streamwise_periodic

  /*--- Check if a verification solution is to be computed. ---*/

  if (VerificationSolution) {
    if ( VerificationSolution->IsManufacturedSolution() ) {

      /*--- Get the physical time. ---*/
      su2double time = 0.0;
      if (config->GetTime_Marching() != TIME_MARCHING::STEADY) time = config->GetPhysicalTime();

      AD::StartNoSharedReading();

      /*--- Loop over points ---*/
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {

        /*--- Get control volume size. ---*/
        su2double Volume = geometry->nodes->GetVolume(iPoint);

        /*--- Get the current point coordinates. ---*/
        const su2double *coor = geometry->nodes->GetCoord(iPoint);

        /*--- Get the MMS source term. ---*/
        vector<su2double> sourceMan(nVar,0.0);
        VerificationSolution->GetMMSSourceTerm(coor, time, sourceMan.data());

        /*--- Compute the residual for this control volume and subtract. ---*/
        for (auto iVar = 0; iVar < nVar; iVar++) {
          LinSysRes[iPoint*nVar+iVar] -= sourceMan[iVar]*Volume;
        }

      }
      END_SU2_OMP_FOR

      AD::EndNoSharedReading();
    }
  }

  /*--- Custom user defined source term (from the python wrapper) ---*/
  if (config->GetPyCustomSource() ) {
    CustomSourceResidual(geometry, solver_container, numerics_container, config, iMesh);
  }

}

void CIncEulerSolver::Source_Template(CGeometry *geometry, CSolver **solver_container, CNumerics *numerics,
                                   CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED

  /* This method should be used to call any new source terms for a particular problem*/
  /* This method calls the new child class in CNumerics, where the new source term should be implemented.  */

  /* Next we describe how to get access to some important quanties for this method */
  /* Access to all points in the current geometric mesh by saying: nPointDomain */
  /* Get the vector of conservative variables at some point iPoint = nodes->GetSolution(iPoint) */
  /* Get the volume (or area in 2D) associated with iPoint = nodes->GetVolume(iPoint) */
  /* Get the vector of geometric coordinates of point iPoint = nodes->GetCoord(iPoint) */

}

void CIncEulerSolver::SetMax_Eigenvalue(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Define an object to compute the speed of sound. ---*/
  struct SoundSpeed {
    FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint, unsigned long jPoint) const {
      return sqrt(0.5 * (nodes.GetBetaInc2(iPoint) + nodes.GetBetaInc2(jPoint)));
    }

    FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint) const {
      return sqrt(nodes.GetBetaInc2(iPoint));
    }

  } soundSpeed;

  /*--- Instantiate generic implementation. ---*/

  SetMax_Eigenvalue_impl(soundSpeed, geometry, config);

}

void CIncEulerSolver::SetCentered_Dissipation_Sensor(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Define an object for the sensor variable, density. ---*/
  struct SensVar {
    FORCEINLINE su2double operator() (const CIncEulerVariable& nodes, unsigned long iPoint) const {
      return nodes.GetDensity(iPoint);
    }
  } sensVar;

  /*--- Instantiate generic implementation. ---*/
  SetCentered_Dissipation_Sensor_impl(sensVar, geometry, config);

}

template<ENUM_TIME_INT IntegrationType>
FORCEINLINE void CIncEulerSolver::Explicit_Iteration(CGeometry *geometry, CSolver **solver_container,
                                                     CConfig *config, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  if (pressure_based) {
    CFVMFlowSolverBase<CIncEulerVariable, ENUM_REGIME::INCOMPRESSIBLE>::Explicit_Iteration<IntegrationType>(geometry, solver_container, config, iRKStep);
    return;
  }

  struct Precond {
    const CIncEulerSolver* solver;
    su2activematrix matrix;
    unsigned short nVar;

    Precond(const CIncEulerSolver* s, unsigned short n) : solver(s), nVar(n) {
      matrix.resize(nVar,nVar);
    }

    FORCEINLINE void compute(const CConfig* config, unsigned long iPoint) {
      solver->SetPreconditioner(config, iPoint, 1.0, matrix);
    }

    FORCEINLINE su2double apply(unsigned short iVar, const su2double* res, const su2double* resTrunc) const {
      su2double resPrec = 0.0;
      for (unsigned short jVar = 0; jVar < nVar; ++jVar)
        resPrec += matrix(iVar,jVar) * (res[jVar] + resTrunc[jVar]);
      return resPrec;
    }
  } precond(this, nVar);

  Explicit_Iteration_impl<IntegrationType>(precond, geometry, solver_container, config, iRKStep);
}

void CIncEulerSolver::ExplicitRK_Iteration(CGeometry *geometry, CSolver **solver_container,
                                           CConfig *config, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  Explicit_Iteration<RUNGE_KUTTA_EXPLICIT>(geometry, solver_container, config, iRKStep);
}

void CIncEulerSolver::ClassicalRK4_Iteration(CGeometry *geometry, CSolver **solver_container,
                                             CConfig *config, unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  Explicit_Iteration<CLASSICAL_RK4_EXPLICIT>(geometry, solver_container, config, iRKStep);
}

void CIncEulerSolver::ExplicitEuler_Iteration(CGeometry *geometry, CSolver **solver_container, CConfig *config) {
  SU2_ZONE_SCOPED

  Explicit_Iteration<EULER_EXPLICIT>(geometry, solver_container, config, 0);
}

void CIncEulerSolver::PrepareImplicitIteration(CGeometry *geometry, CSolver**, CConfig *config) {
  SU2_ZONE_SCOPED

  struct IncPrec {
    const CIncEulerSolver* solver;
    const bool active = true;
    su2activematrix matrix;

    IncPrec(const CIncEulerSolver* s, unsigned short nVar) : solver(s) {
      matrix.resize(nVar,nVar);
    }

    FORCEINLINE const su2activematrix& operator() (const CConfig* config, unsigned long iPoint, su2double delta) {
      if (solver->pressure_based) {
        /*--- The Jacobian of the pressure-based solver is per unit velocity and enthalpy, the
         *    pseudo-time term is rho*V/dt (the continuity row is deleted below). ---*/
        matrix = su2double(0.0);
        matrix(0,0) = delta;
        for (auto iVar = 1ul; iVar < matrix.rows(); iVar++)
          matrix(iVar,iVar) = solver->nodes->GetDensity(iPoint) * delta;
      } else {
        solver->SetPreconditioner(config, iPoint, delta, matrix);
      }
      return matrix;
    }

  } precond(this, nVar);

  PrepareImplicitIteration_impl(precond, geometry, config);

  /*--- Delete pressure rows for segregated solver type. ---*/
  if (pressure_based) {
    SU2_OMP_FOR_(schedule(static,omp_chunk_size) SU2_NOWAIT)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
      Jacobian.DeleteValsRowi(iPoint, 0);
      LinSysRes(iPoint,0) = 0.0;
      LinSysSol(iPoint,0) = 0.0;
    }
    END_SU2_OMP_FOR
  }
}

void CIncEulerSolver::SetBeta_Parameter(CGeometry *geometry, CSolver **solver_container,
                                        CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED
  static su2double MaxVel2;
  const su2double epsilon2_default = 4.1;

  /*--- For now, only the finest active mesh level stores the Beta for all levels. ---*/

  if (iMesh == config->GetFinestMesh()) {
    SU2_OMP_MASTER
    MaxVel2 = 0.0;
    END_SU2_OMP_MASTER
    su2double maxVel2 = 0.0;

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
      maxVel2 = max(maxVel2, nodes->GetVelocity2(iPoint));
    END_SU2_OMP_FOR

    atomicMax(maxVel2, MaxVel2);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    {
      maxVel2 = MaxVel2;
      SU2_MPI::Allreduce(&maxVel2, &MaxVel2, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

      config->SetMax_Vel2(max(1e-10, MaxVel2));
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

  /*--- Allow an override if user supplies a large epsilon^2. ---*/

  su2double BetaInc2 = max(epsilon2_default, config->GetBeta_Factor()) * config->GetMax_Vel2();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
    nodes->SetBetaInc2(iPoint, BetaInc2);
  END_SU2_OMP_FOR

}

void CIncEulerSolver::SetRangePressure(CGeometry *geometry, CSolver **solver_container,
                                        CConfig *config, unsigned short iMesh) {
  SU2_ZONE_SCOPED
  static su2double MinP, MaxP;

  if (iMesh == MESH_0) {
    SU2_OMP_MASTER {
      MinP = std::numeric_limits<su2double>::max();
      MaxP = std::numeric_limits<su2double>::lowest();
    }
    END_SU2_OMP_MASTER
    su2double minP = std::numeric_limits<su2double>::max();
    su2double maxP = std::numeric_limits<su2double>::lowest();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      minP = min(minP, nodes->GetPressure(iPoint));
      maxP = max(maxP, nodes->GetPressure(iPoint));
    }
    END_SU2_OMP_FOR

    atomicMin(minP, MinP);
    atomicMax(maxP, MaxP);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      minP = MinP;
      SU2_MPI::Allreduce(&minP, &MinP, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
      maxP = MaxP;
      SU2_MPI::Allreduce(&maxP, &MaxP, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

      config->SetRangePressure(MinP,MaxP);
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

}

void CIncEulerSolver::SetPreconditioner(const CConfig *config, unsigned long iPoint,
                                        su2double delta, su2activematrix& Preconditioner) const {
  SU2_ZONE_SCOPED

  unsigned short iDim, jDim, iVar, jVar;

  su2double  BetaInc2, Density, dRhodh, Temperature, Cp, Enthalpy;
  su2double  Velocity[MAXNDIM] = {0.0};

  bool variable_density = (config->GetVariable_Density_Model());
  bool implicit         = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  bool energy           = config->GetEnergy_Equation();

  /*--- Access the primitive variables at this node. ---*/

  Density     = nodes->GetDensity(iPoint);
  BetaInc2    = nodes->GetBetaInc2(iPoint);
  Cp          = nodes->GetSpecificHeatCp(iPoint);
  Temperature = nodes->GetTemperature(iPoint);
  Enthalpy = nodes->GetEnthalpy(iPoint);

  for (iDim = 0; iDim < nDim; iDim++)
    Velocity[iDim] = nodes->GetVelocity(iPoint,iDim);

  /*--- We need the derivative of the equation of state to build the
   preconditioning matrix. For now, the only option is the ideal gas
   law, but in the future, dRhodh should be in the fluid model. ---*/

  if (variable_density) {
    dRhodh = -Density / (Cp * Temperature);
  } else {
    dRhodh = 0.0;
  }

  /*--- Calculating the inverse of the preconditioning matrix
   that multiplies the time derivative during time integration. ---*/

  if (implicit) {

    /*--- For implicit calculations, we multiply the preconditioner
     by the cell volume over the time step and add to the Jac diagonal. ---*/

    Preconditioner[0][0] = 1.0/BetaInc2;
    for (iDim = 0; iDim < nDim; iDim++)
      Preconditioner[iDim+1][0] = Velocity[iDim]/BetaInc2;

    if (energy) {
      Preconditioner[nDim+1][0] = Enthalpy / BetaInc2;
    } else {
      Preconditioner[nDim+1][0] = 0.0;
    }

    for (jDim = 0; jDim < nDim; jDim++) {
      Preconditioner[0][jDim+1] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        if (iDim == jDim) Preconditioner[iDim+1][jDim+1] = Density;
        else Preconditioner[iDim+1][jDim+1] = 0.0;
      }
      Preconditioner[nDim+1][jDim+1] = 0.0;
    }

    Preconditioner[0][nDim+1] = dRhodh;
    for (iDim = 0; iDim < nDim; iDim++) Preconditioner[iDim+1][nDim+1] = Velocity[iDim] * dRhodh;

    if (energy) {
      Preconditioner[nDim+1][nDim+1] = dRhodh * Enthalpy + Density;
    } else {
      Preconditioner[nDim+1][nDim+1] = 1.0;
    }

    for (iVar = 0; iVar < nVar; iVar ++ )
      for (jVar = 0; jVar < nVar; jVar ++ )
        Preconditioner[iVar][jVar] = delta*Preconditioner[iVar][jVar];

  } else {
    /*--- For explicit calculations, we move the residual to the
     right-hand side and pre-multiply by the preconditioner inverse.
     Therefore, we build inv(Precon) here and multiply by the residual
     later in the R-K and Euler Explicit time integration schemes. ---*/


    Preconditioner[0][0] = Enthalpy * BetaInc2 * dRhodh / Density + BetaInc2;

    for (iDim = 0; iDim < nDim; iDim++) Preconditioner[iDim + 1][0] = -1.0 * Velocity[iDim] / Density;

    if (energy) {
      Preconditioner[nDim+1][0] = -1.0 * Enthalpy / Density;
    } else {
      Preconditioner[nDim+1][0] = 0.0;
    }

    for (jDim = 0; jDim < nDim; jDim++) {
      Preconditioner[0][jDim+1] = 0.0;
      for (iDim = 0; iDim < nDim; iDim++) {
        if (iDim == jDim)
          Preconditioner[iDim+1][jDim+1] = 1.0 / Density;
        else
          Preconditioner[iDim+1][jDim+1] = 0.0;
      }
      Preconditioner[nDim+1][jDim+1] = 0.0;
    }

    Preconditioner[0][nDim+1] = -1.0 * BetaInc2 * dRhodh / Density;
    for (iDim = 0; iDim < nDim; iDim++) Preconditioner[iDim+1][nDim+1] = 0.0;

    if (energy) {
      Preconditioner[nDim+1][nDim+1] = 1 / Density;
    } else {
      Preconditioner[nDim+1][nDim+1] = 0.0;
    }
  }
}

void CIncEulerSolver::BC_Far_Field(CGeometry *geometry, CSolver **solver_container, CNumerics *conv_numerics,
                                CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED

  unsigned short iDim;
  unsigned long iVertex, iPoint, Point_Normal;

  const bool implicit = config->GetKind_TimeIntScheme() == EULER_IMPLICIT;
  const bool viscous = config->GetViscous();
  const bool energy_multicomponent = config->GetMulticomponentFluid() && config->GetEnergy_Equation();
  const bool species_model = config->GetKind_Species_Model() != SPECIES_MODEL::NONE;

  su2double Normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Allocate the value at the infinity ---*/

    auto V_infty = GetCharacPrimVar(val_marker, iVertex);

    /*--- Index of the closest interior node ---*/

    Point_Normal = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
    for (iDim = 0; iDim < nDim; iDim++) Normal[iDim] = -Normal[iDim];
    conv_numerics->SetNormal(Normal);

    /*--- Retrieve solution at the farfield boundary node ---*/

    auto V_domain = nodes->GetPrimitive(iPoint);

    /*--- Recompute and store the velocity in the primitive variable vector. ---*/

    for (iDim = 0; iDim < nDim; iDim++)
      V_infty[iDim+prim_idx.Velocity()] = GetVelocity_Inf(iDim);

    /*--- Far-field pressure set to static pressure (0.0). ---*/

    V_infty[prim_idx.Pressure()] = GetPressure_Inf();

    /*--- Dirichlet condition for temperature at far-field (if energy is active). ---*/
    V_infty[prim_idx.Temperature()] = GetTemperature_Inf();

    /*-- Enthalpy at far-field. ---*/
    const su2double* scalar_infty = nullptr;
    if (species_model) scalar_infty = config->GetSpecies_Init();
    CFluidModel* auxFluidModel = solver_container[FLOW_SOL]->GetFluidModel();
    auxFluidModel->SetTDState_T(V_infty[prim_idx.Temperature()], scalar_infty);
    V_infty[prim_idx.Enthalpy()] = auxFluidModel->GetEnthalpy();

    /*--- Store the density.  ---*/

    V_infty[prim_idx.Density()] = GetDensity_Inf();

    /*--- Beta coefficient stored at the node ---*/

    if (!pressure_based) V_infty[prim_idx.Beta()] = nodes->GetBetaInc2(iPoint);

    /*--- Cp is needed for Temperature equation. ---*/

    V_infty[prim_idx.CpTotal()] = nodes->GetSpecificHeatCp(iPoint);

    /*--- Set various quantities in the numerics class ---*/

    conv_numerics->SetPrimitive(V_domain, V_infty);

    if (dynamic_grid)
      conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint),
                                geometry->nodes->GetGridVel(iPoint));

    if (pressure_based) {

      /*--- Decide if the boundary should be an inlet or an outlet ---*/

      su2double Face_Flux = 0.0;
      if (dynamic_grid)
        for (iDim = 0; iDim < nDim; iDim++)
          Face_Flux += nodes->GetDensity(iPoint)*(V_domain[iDim+1]-geometry->nodes->GetGridVel(iPoint)[iDim])*Normal[iDim];
      else
        for (iDim = 0; iDim < nDim; iDim++)
          Face_Flux += nodes->GetDensity(iPoint)*V_domain[iDim+1]*Normal[iDim];

      bool inflow = false;
      if ((Face_Flux < 0.0) && (fabs(Face_Flux) > EPS)) inflow = true;

      if (inflow) {

        /*--- Set this face as an inlet via a strong BC, the free-stream velocity and enthalpy are imposed. ---*/

        nodes->SetVelocity_Old(iPoint, V_infty+prim_idx.Velocity());
        if (config->GetEnergy_Equation())
          nodes->SetSolution_Old(iPoint, nDim+1, V_infty[prim_idx.Enthalpy()]);

        LinSysRes.SetBlock_Zero(iPoint);

        /*--- Mark as a strong BC which is important for deciding if a velocity correction should be applied ---*/

        nodes->SetStrongBC(iPoint);

        if (implicit) {
          for (iDim = 0; iDim < nDim; iDim++)
            Jacobian.DeleteValsRowi(iPoint, iDim+1);
          if (config->GetEnergy_Equation())
            Jacobian.DeleteValsRowi(iPoint, nDim+1);
        }

      } else {

        /*--- Set the edge mass flux ---*/

        conv_numerics->SetMassFlux(Face_Flux);

        /*--- Compute the residual using an upwind scheme ---*/

        conv_numerics->SetPrimitive(V_domain, V_domain);

        auto residual = conv_numerics->ComputeResidual(config);

        LinSysRes.AddBlock(iPoint, residual);
        nodes->SetSolution(iPoint, 0, GetPressure_Inf());
        nodes->SetPressure(iPoint);

        if (implicit)
          Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

      }
    } else {

      /*--- Compute the convective residual using an upwind scheme ---*/

      auto residual = conv_numerics->ComputeResidual(config);

      /*--- Update residual value ---*/

      LinSysRes.AddBlock(iPoint, residual);

      /*--- Convective Jacobian contribution for implicit integration ---*/

      if (implicit)
        Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

    }

    /*--- Viscous residual contribution ---*/

    if (!viscous || energy_multicomponent || pressure_based) continue;

    /*--- Set transport properties at infinity. ---*/

    V_infty[prim_idx.LaminarViscosity()] = nodes->GetLaminarViscosity(iPoint);
    V_infty[prim_idx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
    V_infty[prim_idx.ThermalConductivity()] = nodes->GetThermalConductivity(iPoint);

    /*--- Set the normal vector and the coordinates ---*/

    visc_numerics->SetNormal(Normal);
    su2double Coord_Reflected[MAXNDIM];
    GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
                                             geometry->nodes->GetCoord(iPoint), Coord_Reflected);
    visc_numerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);

    /*--- Primitive variables, and gradient ---*/

    visc_numerics->SetPrimitive(V_domain, V_infty);
    visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                      nodes->GetGradient_Primitive(iPoint));

    /*--- Turbulent kinetic energy ---*/

    if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
      visc_numerics->SetTurbKineticEnergy(solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
                                          solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));

    /*--- Compute and update viscous residual ---*/

    auto residual_v = visc_numerics->ComputeResidual(config);
    LinSysRes.SubtractBlock(iPoint, residual_v);

    /*--- Viscous Jacobian contribution for implicit integration ---*/

    if (implicit)
      Jacobian.SubtractBlock2Diag(iPoint, residual_v.jacobian_i);

  }
  END_SU2_OMP_FOR

}

void CIncEulerSolver::BC_Inlet(CGeometry *geometry, CSolver **solver_container,
                            CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED
  unsigned short iDim;
  unsigned long iVertex, iPoint;
  unsigned long Point_Normal;
  su2double *Flow_Dir, Flow_Dir_Mag, Vel_Mag, Area, P_total, P_domain, Vn;
  su2double *V_inlet, *V_domain;
  su2double UnitFlowDir[MAXNDIM] = {0.0}, dV[MAXNDIM] = {0.0};
  su2double Damping = config->GetInc_Inlet_Damping();

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool viscous = config->GetViscous();
  const bool energy_multicomponent = config->GetMulticomponentFluid() && config->GetEnergy_Equation();
  const bool species_model = config->GetKind_Species_Model() != SPECIES_MODEL::NONE;

  string Marker_Tag = config->GetMarker_All_TagBound(val_marker);

  INLET_TYPE Kind_Inlet = config->GetKind_Inc_Inlet(Marker_Tag);

  su2double Normal[MAXNDIM] = {0.0};

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Allocate the value at the inlet ---*/

    V_inlet = GetCharacPrimVar(val_marker, iVertex);

    /*--- Index of the closest interior node ---*/

    Point_Normal = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
    for (iDim = 0; iDim < nDim; iDim++) Normal[iDim] = -Normal[iDim];
    conv_numerics->SetNormal(Normal);

    Area = GeometryToolbox::Norm(nDim, Normal);

    /*--- Both types of inlets may use the prescribed flow direction.
     Ensure that the flow direction is a unit vector. ---*/

    Flow_Dir = Inlet_FlowDir[val_marker][iVertex];
    Flow_Dir_Mag = GeometryToolbox::Norm(nDim, Flow_Dir);

    /*--- Store the unit flow direction vector.
     If requested, use the local boundary normal (negative),
     instead of the prescribed flow direction in the config. ---*/

    if (config->GetInletUseNormal()) {
      for (iDim = 0; iDim < nDim; iDim++)
        UnitFlowDir[iDim] = -Normal[iDim]/Area;
    } else {
      for (iDim = 0; iDim < nDim; iDim++)
        UnitFlowDir[iDim] = Flow_Dir[iDim]/Flow_Dir_Mag;
    }

    /*--- Retrieve solution at this boundary node. ---*/

    V_domain = nodes->GetPrimitive(iPoint);

    /*--- Neumann condition for dynamic pressure ---*/

    V_inlet[prim_idx.Pressure()] = nodes->GetPressure(iPoint);

    /*--- The velocity is either prescribed or computed from total pressure. ---*/

    switch (Kind_Inlet) {

        /*--- Velocity and temperature (if required) been specified at the inlet. ---*/

      case INLET_TYPE::VELOCITY_INLET:

        /*--- Retrieve the specified velocity and temperature for the inlet. ---*/

        Vel_Mag  = Inlet_Ptotal[val_marker][iVertex]/config->GetVelocity_Ref();

        /*--- Store the velocity in the primitive variable vector. ---*/

        for (iDim = 0; iDim < nDim; iDim++)
          V_inlet[iDim+prim_idx.Velocity()] = Vel_Mag*UnitFlowDir[iDim];

        /*--- Dirichlet condition for temperature (if energy is active) ---*/

        V_inlet[prim_idx.Temperature()] = Inlet_Ttotal[val_marker][iVertex]/config->GetTemperature_Ref();

        break;

        /*--- Stagnation pressure has been specified at the inlet. ---*/

      case INLET_TYPE::PRESSURE_INLET:

        if (pressure_based)
          SU2_MPI::Error("Pressure Inlet is currently an unsupported INC_INLET_TYPE for pressure based solver.", CURRENT_FUNCTION);

        /*--- Retrieve the specified total pressure for the inlet. ---*/

        P_total = Inlet_Ptotal[val_marker][iVertex]/config->GetPressure_Ref();

        /*--- Store the current static pressure for clarity. ---*/

        P_domain = nodes->GetPressure(iPoint);

        /*--- Check for back flow through the inlet. ---*/

        Vn = -GeometryToolbox::DotProduct(nDim, &V_domain[prim_idx.Velocity()], Normal) / Area;

        /*--- If the local static pressure is larger than the specified
         total pressure or the velocity is directed upstream, we have a
         back flow situation. The specified total pressure should be used
         as a static pressure condition and the velocity from the domain
         is used for the BC. ---*/

        if ((P_domain > P_total) || (Vn < 0.0)) {

          /*--- Back flow: use the prescribed P_total as static pressure. ---*/

          V_inlet[prim_idx.Pressure()] = Inlet_Ptotal[val_marker][iVertex]/config->GetPressure_Ref();

          /*--- Neumann condition for velocity. ---*/

          for (iDim = 0; iDim < nDim; iDim++)
            V_inlet[iDim+prim_idx.Velocity()] = V_domain[iDim+prim_idx.Velocity()];

          /*--- Neumann condition for the temperature. ---*/

          V_inlet[prim_idx.Temperature()] = nodes->GetTemperature(iPoint);

        } else {

          /*--- Update the velocity magnitude using the total pressure. ---*/

          Vel_Mag = sqrt((P_total - P_domain)/(0.5*nodes->GetDensity(iPoint)));

          /*--- Compute the delta change in velocity in each direction. ---*/

          for (iDim = 0; iDim < nDim; iDim++)
            dV[iDim] = Vel_Mag*UnitFlowDir[iDim] - V_domain[iDim+prim_idx.Velocity()];

          /*--- Update the velocity in the primitive variable vector.
           Note we use damping here to improve stability/convergence. ---*/

          for (iDim = 0; iDim < nDim; iDim++)
            V_inlet[iDim+prim_idx.Velocity()] = V_domain[iDim+prim_idx.Velocity()] + Damping*dV[iDim];

          /*--- Dirichlet condition for temperature (if energy is active) ---*/

          V_inlet[prim_idx.Temperature()] = Inlet_Ttotal[val_marker][iVertex]/config->GetTemperature_Ref();

        }

        break;

      default:
        SU2_MPI::Error("Unsupported INC_INLET_TYPE.", CURRENT_FUNCTION);
        break;
    }

    /*--- check if the inlet node is shared with a viscous wall ---*/

    if (geometry->nodes->GetViscousBoundary(iPoint)) {

      /*--- match the velocity and pressure for the viscous wall---*/

      for (iDim = 0; iDim < nDim; iDim++)
        V_inlet[iDim+prim_idx.Velocity()] = nodes->GetVelocity(iPoint,iDim);

      /*--- pressure obtained from interior ---*/

      V_inlet[prim_idx.Pressure()] = nodes->GetPressure(iPoint);
    }

    if (pressure_based) {

      /*--- Directly overwrite the velocity at the boundary nodes as a dirichlet boundary condition ---*/

      nodes->SetVelocity_Old(iPoint,V_inlet+prim_idx.Velocity());

      /*--- Same for the enthalpy, from the inlet temperature. ---*/

      const bool inlet_enthalpy = config->GetEnergy_Equation() &&
          !(config->GetKind_Species_Model() == SPECIES_MODEL::FLAMELET &&
            config->GetFlamelet_Enthalpy_BC() == FLAMELET_ENTHALPY_BC::FLOW_MARKERS);
      if (inlet_enthalpy) {
        const su2double* scalar_inlet = nullptr;
        if (species_model) scalar_inlet = config->GetInlet_SpeciesVal(config->GetMarker_All_TagBound(val_marker));
        CFluidModel* auxFluidModel = solver_container[FLOW_SOL]->GetFluidModel();
        auxFluidModel->SetTDState_T(V_inlet[prim_idx.Temperature()], scalar_inlet);
        nodes->SetSolution_Old(iPoint, nDim+1, auxFluidModel->GetEnthalpy());
      }

      LinSysRes.SetBlock_Zero(iPoint);

      if (pressure_based) nodes->SetStrongBC(iPoint);

      if (implicit) {
        for (iDim = 0; iDim < nDim; iDim++)
          Jacobian.DeleteValsRowi(iPoint, iDim+1);
        if (inlet_enthalpy)
          Jacobian.DeleteValsRowi(iPoint, nDim+1);
      }

    } else {

      /*-- Enthalpy is needed for energy equation. ---*/
      const su2double* scalar_inlet = nullptr;
      if (species_model) scalar_inlet = config->GetInlet_SpeciesVal(config->GetMarker_All_TagBound(val_marker));
      CFluidModel* auxFluidModel = solver_container[FLOW_SOL]->GetFluidModel();
      auxFluidModel->SetTDState_T(V_inlet[prim_idx.Temperature()], scalar_inlet);

      /*--- For the flamelet model with FLOW_MARKERS enthalpy BC, we obtain the inlet enthalpy
      from the flamelet species solver  With SPECIES_MARKERS, the enthalpy in MARKER_INLET_SPECIES
      is used directly. ---*/
      if (config->GetKind_Species_Model() == SPECIES_MODEL::FLAMELET &&
          config->GetFlamelet_Enthalpy_BC() == FLAMELET_ENTHALPY_BC::FLOW_MARKERS)
        V_inlet[prim_idx.Enthalpy()] = nodes->GetEnthalpy(iPoint);
      else
        V_inlet[prim_idx.Enthalpy()] = auxFluidModel->GetEnthalpy();

      /*--- Access density at the node. This is either constant by
      construction, or will be set fixed implicitly by the temperature
      and equation of state. ---*/

      V_inlet[prim_idx.Density()] = nodes->GetDensity(iPoint);

      /*--- Beta coefficient from the config file ---*/

      V_inlet[prim_idx.Beta()] = nodes->GetBetaInc2(iPoint);

      /*--- Cp is needed for Temperature equation. ---*/

      V_inlet[prim_idx.CpTotal()] = nodes->GetSpecificHeatCp(iPoint);

      /*--- Set various quantities in the solver class ---*/

      conv_numerics->SetPrimitive(V_domain, V_inlet);

      if (dynamic_grid)
        conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint),
                                  geometry->nodes->GetGridVel(iPoint));

      /*--- Compute the residual using an upwind scheme ---*/

      auto residual = conv_numerics->ComputeResidual(config);

      /*--- Update residual value ---*/

      LinSysRes.AddBlock(iPoint, residual);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit)
        Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);

      /*--- Viscous contribution, commented out because serious convergence problems ---*/

      if (!viscous || energy_multicomponent) continue;

      /*--- Set transport properties at the inlet ---*/

      V_inlet[prim_idx.LaminarViscosity()] = nodes->GetLaminarViscosity(iPoint);
      V_inlet[prim_idx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
      V_inlet[prim_idx.ThermalConductivity()] = nodes->GetThermalConductivity(iPoint);

      /*--- Set the normal vector and the coordinates ---*/

      visc_numerics->SetNormal(Normal);
      su2double Coord_Reflected[MAXNDIM];
      GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
                                              geometry->nodes->GetCoord(iPoint), Coord_Reflected);
      visc_numerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);

      /*--- Primitive variables, and gradient ---*/

      visc_numerics->SetPrimitive(V_domain, V_inlet);
      visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                        nodes->GetGradient_Primitive(iPoint));

      /*--- Turbulent kinetic energy ---*/

      if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
        visc_numerics->SetTurbKineticEnergy(solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
                                            solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));

      /*--- Compute and update residual ---*/

      auto residual_v = visc_numerics->ComputeResidual(config);

      LinSysRes.SubtractBlock(iPoint, residual_v);

      /*--- Jacobian contribution for implicit integration ---*/

      if (implicit)
        Jacobian.SubtractBlock2Diag(iPoint, residual_v.jacobian_i);
    }
  }
  END_SU2_OMP_FOR
}

void CIncEulerSolver::BC_Outlet(CGeometry *geometry, CSolver **solver_container,
                             CNumerics *conv_numerics, CNumerics *visc_numerics, CConfig *config, unsigned short val_marker) {
  SU2_ZONE_SCOPED
  unsigned short iDim;
  unsigned long iVertex, iPoint, Point_Normal;
  su2double *V_outlet, *V_domain, P_Outlet = 0.0, P_domain;
  su2double mDot_Target, mDot_Old, dP, Density_Avg, Area_Outlet;
  su2double Damping = config->GetInc_Outlet_Damping();

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool viscous = config->GetViscous();
  const bool energy_multicomponent = config->GetMulticomponentFluid() && config->GetEnergy_Equation();
  string Marker_Tag  = config->GetMarker_All_TagBound(val_marker);

  su2double Normal[MAXNDIM] = {0.0};

  INC_OUTLET_TYPE Kind_Outlet = config->GetKind_Inc_Outlet(Marker_Tag);

  /*--- Loop over all the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (iVertex = 0; iVertex < geometry->nVertex[val_marker]; iVertex++) {
    iPoint = geometry->vertex[val_marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e., not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Allocate the value at the outlet ---*/

    V_outlet = GetCharacPrimVar(val_marker, iVertex);

    /*--- Index of the closest interior node ---*/

    Point_Normal = geometry->vertex[val_marker][iVertex]->GetNormal_Neighbor();

    /*--- Normal vector for this vertex (negate for outward convention) ---*/

    geometry->vertex[val_marker][iVertex]->GetNormal(Normal);
    for (iDim = 0; iDim < nDim; iDim++) Normal[iDim] = -Normal[iDim];
    conv_numerics->SetNormal(Normal);

    /*--- Current solution at this boundary node ---*/

    V_domain = nodes->GetPrimitive(iPoint);

    /*--- Store the current static pressure for clarity. ---*/

    P_domain = nodes->GetPressure(iPoint);

    /*--- Compute a boundary value for the pressure depending on whether
     we are prescribing a back pressure or a mass flow target. ---*/

    switch (Kind_Outlet) {

        /*--- Velocity and temperature (if required) been specified at the inlet. ---*/

      case INC_OUTLET_TYPE::PRESSURE_OUTLET:

        /*--- Retrieve the specified back pressure for this outlet. ---*/

        P_Outlet = config->GetOutlet_Pressure(Marker_Tag)/config->GetPressure_Ref();

        /*--- The pressure is prescribed at the outlet. ---*/

        V_outlet[prim_idx.Pressure()] = P_Outlet;

        /*--- Neumann condition for the velocity. ---*/

        for (iDim = 0; iDim < nDim; iDim++) {
          V_outlet[iDim+prim_idx.Velocity()] = nodes->GetVelocity(iPoint,iDim);
        }

        break;

        /*--- A mass flow target has been specified for the outlet. ---*/

      case INC_OUTLET_TYPE::MASS_FLOW_OUTLET:

        if (pressure_based)
          SU2_MPI::Error("Mass Flow Outlet is currently an unsupported INC_OUTLET_TYPE for pressure based solver.", CURRENT_FUNCTION);

        /*--- Retrieve the specified target mass flow at the outlet. ---*/

        mDot_Target = config->GetOutlet_Pressure(Marker_Tag)/(config->GetDensity_Ref() * config->GetVelocity_Ref());

        /*--- Retrieve the old mass flow, density, and area of the outlet,
         which has been computed in a preprocessing step. These values
         were stored in non-dim. form in the config container. ---*/

        mDot_Old    = config->GetOutlet_MassFlow(Marker_Tag);
        Density_Avg = config->GetOutlet_Density(Marker_Tag);
        Area_Outlet = config->GetOutlet_Area(Marker_Tag);

        /*--- Compute the pressure increment based on the difference
         between the current and target mass flow. Note that increasing
         pressure decreases flow speed. ---*/

        dP = 0.5*Density_Avg*(mDot_Old*mDot_Old - mDot_Target*mDot_Target)/((Density_Avg*Area_Outlet)*(Density_Avg*Area_Outlet));

        su2double P_domain_min = config->GetRangePressure(0);

        /*--- Do not relax when dP is relatively small compared to the pressure range dp = (P-P_min). ---*/

        if (abs(dP) < abs(Damping * (P_domain-P_domain_min)))
          Damping = 1.0;

        P_Outlet = P_domain + Damping * dP;

        /*--- The pressure is prescribed at the outlet. ---*/

        V_outlet[prim_idx.Pressure()] = P_Outlet;

        /*--- Neumann condition for the velocity ---*/

        for (iDim = 0; iDim < nDim; iDim++) {
          V_outlet[iDim+prim_idx.Velocity()] = nodes->GetVelocity(iPoint,iDim);
        }

        break;

    }

    /*--- Neumann condition for the temperature. ---*/

    V_outlet[prim_idx.Temperature()] = nodes->GetTemperature(iPoint);

    /*--- Access density at the interior node. This is either constant by
      construction, or will be set fixed implicitly by the temperature
      and equation of state. ---*/

    V_outlet[prim_idx.Density()] = nodes->GetDensity(iPoint);

    /*--- Beta coefficient from the config file ---*/

    if (!pressure_based) V_outlet[prim_idx.Beta()] = nodes->GetBetaInc2(iPoint);

    /*--- Cp is needed for Temperature equation. ---*/

    V_outlet[prim_idx.CpTotal()] = nodes->GetSpecificHeatCp(iPoint);

    /*-- Neumann condition for Enthalpy in energy equation. ---*/
    V_outlet[prim_idx.Enthalpy()] = nodes->GetEnthalpy(iPoint);

    /*--- Set various quantities in the solver class ---*/

    conv_numerics->SetPrimitive(V_domain, V_outlet);

    if (dynamic_grid)
      conv_numerics->SetGridVel(geometry->nodes->GetGridVel(iPoint),
                                geometry->nodes->GetGridVel(iPoint));

    /*--- Set the edge mass flux ---*/

    if (pressure_based) {
      su2double ProjVelocity = 0.0;
      if (dynamic_grid)
        for (iDim = 0; iDim < nDim; iDim++)
          ProjVelocity += (V_domain[iDim+prim_idx.Velocity()] - geometry->nodes->GetGridVel(iPoint)[iDim]) * Normal[iDim];
      else
        for (iDim = 0; iDim < nDim; iDim++)
          ProjVelocity += V_domain[iDim+prim_idx.Velocity()] * Normal[iDim];
      su2double MeanDensity = 0.5 * (V_domain[prim_idx.Density()] + V_outlet[prim_idx.Density()]);
      su2double MassFlux = MeanDensity * ProjVelocity;
      conv_numerics->SetMassFlux(MassFlux);
    }

    /*--- Compute the residual using an upwind scheme ---*/

    auto residual = conv_numerics->ComputeResidual(config);

    /*--- Update residual value ---*/

    LinSysRes.AddBlock(iPoint, residual);

    /*--- Jacobian contribution for implicit integration ---*/

    if (implicit) {
      Jacobian.AddBlock2Diag(iPoint, residual.jacobian_i);
    }

    /*--- Viscous contribution, commented out because serious convergence problems ---*/

    if (!viscous || energy_multicomponent) continue;

    /*--- Set transport properties at the outlet. ---*/

    V_outlet[prim_idx.LaminarViscosity()] = nodes->GetLaminarViscosity(iPoint);
    V_outlet[prim_idx.EddyViscosity()] = nodes->GetEddyViscosity(iPoint);
    V_outlet[prim_idx.ThermalConductivity()] = nodes->GetThermalConductivity(iPoint);

    /*--- Set the normal vector and the coordinates ---*/

    visc_numerics->SetNormal(Normal);
    su2double Coord_Reflected[MAXNDIM];
    GeometryToolbox::PointPointReflect(nDim, geometry->nodes->GetCoord(Point_Normal),
                                             geometry->nodes->GetCoord(iPoint), Coord_Reflected);
    visc_numerics->SetCoord(geometry->nodes->GetCoord(iPoint), Coord_Reflected);

    /*--- Primitive variables, and gradient ---*/

    visc_numerics->SetPrimitive(V_domain, V_outlet);
    visc_numerics->SetPrimVarGradient(nodes->GetGradient_Primitive(iPoint),
                                      nodes->GetGradient_Primitive(iPoint));

    /*--- Turbulent kinetic energy ---*/

    if (config->GetKind_Turb_Model() == TURB_MODEL::SST)
      visc_numerics->SetTurbKineticEnergy(solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0),
                                          solver_container[TURB_SOL]->GetNodes()->GetSolution(iPoint,0));

    /*--- Compute and update residual ---*/

    auto residual_v = visc_numerics->ComputeResidual(config);

    LinSysRes.SubtractBlock(iPoint, residual_v);

    /*--- Jacobian contribution for implicit integration ---*/
    if (implicit)
      Jacobian.SubtractBlock2Diag(iPoint, residual_v.jacobian_i);

  }
  END_SU2_OMP_FOR

}

void CIncEulerSolver::SetResidual_DualTime(CGeometry *geometry, CSolver **solver_container, CConfig *config,
                                        unsigned short iRKStep, unsigned short iMesh, unsigned short RunTime_EqSystem) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/

  unsigned short iVar, iMarker, iDim, iNeigh;
  unsigned long iPoint, jPoint, iEdge, iVertex;

  const su2double *V_time_nM1 = nullptr, *V_time_n = nullptr, *V_time_nP1 = nullptr;
  su2double U_time_nM1[MAXNVAR], U_time_n[MAXNVAR], U_time_nP1[MAXNVAR];
  su2double Volume_nM1, Volume_nP1, TimeStep;
  const su2double *Normal = nullptr, *GridVel_i = nullptr, *GridVel_j = nullptr;
  su2double Density;

  const bool implicit = (config->GetKind_TimeIntScheme() == EULER_IMPLICIT);
  const bool first_order = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST);
  const bool second_order = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND);
  const bool energy = config->GetEnergy_Equation();

  const int nvar = nVar;
  auto V2U = [nvar](su2double Density, const su2double* V, su2double* U) {
    U[0] = Density;
    for (int iVar = 1; iVar < nvar; ++iVar) U[iVar] = Density * V[iVar];
  };

  /*--- Store the physical time step ---*/

  TimeStep = config->GetDelta_UnstTimeND();

  /*--- Physical time derivative of the thermodynamic pressure. ---*/

  su2double dPressureThermodynamic_dt = 0.0;
  if (closed_domain && energy) {
    const su2double pressure = config->GetPressure_ThermodynamicND();

    if (first_order) {
      dPressureThermodynamic_dt = (pressure - Pressure_Thermodynamic_time_n)/TimeStep;
    }
    if (second_order) {
      dPressureThermodynamic_dt = (3.0*(pressure - Pressure_Thermodynamic_time_n)
                                - (Pressure_Thermodynamic_time_n
                                - Pressure_Thermodynamic_time_n1))/(2.0*TimeStep);
    }
  }

  /*--- Compute the dual time-stepping source term for static meshes ---*/

  if (!dynamic_grid) {

    /*--- Loop over all nodes (excluding halos) ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {

      /*--- Retrieve the solution at time levels n-1, n, and n+1. Note that
       we are currently iterating on U^n+1 and that U^n & U^n-1 are fixed,
       previous solutions that are stored in memory. These are actually
       the primitive values, but we will convert to conservatives. ---*/

      V_time_nM1 = nodes->GetSolution_time_n1(iPoint);
      V_time_n   = nodes->GetSolution_time_n(iPoint);
      V_time_nP1 = nodes->GetSolution(iPoint);

      /*--- Access the density at different time levels for non-constant density. ---*/

      su2double Density_nM1 = nodes->GetDensity_time_n1(iPoint);
      su2double Density_n = nodes->GetDensity_time_n(iPoint);
      Density = nodes->GetDensity(iPoint);  // Density at n+1

      /*--- Compute the conservative variable vector for all time levels.
       Use the density from the corresponding time level. ---*/

      V2U(Density_nM1, V_time_nM1, U_time_nM1);
      V2U(Density_n, V_time_n, U_time_n);
      V2U(Density, V_time_nP1, U_time_nP1);

      /*--- CV volume at time n+1. As we are on a static mesh, the volume
       of the CV will remained fixed for all time steps. ---*/

      Volume_nP1 = geometry->nodes->GetVolume(iPoint);

      /*--- Compute the dual time-stepping source term based on the chosen
       time discretization scheme (1st- or 2nd-order).---*/

      for (iVar = 0; iVar < nVar-!energy; iVar++) {
        if (first_order)
          LinSysRes(iPoint,iVar) += (U_time_nP1[iVar] - U_time_n[iVar])*Volume_nP1 / TimeStep;
        if (second_order)
          LinSysRes(iPoint,iVar) += ( 3.0*U_time_nP1[iVar] - 4.0*U_time_n[iVar]
                                     +1.0*U_time_nM1[iVar])*Volume_nP1 / (2.0*TimeStep);
      }

      /*--- Thermodynamic pressure contribution to the enthalpy equation. ---*/
      if (closed_domain && energy) {
        LinSysRes(iPoint,nDim+1) -= Volume_nP1*dPressureThermodynamic_dt;
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/

      if (implicit) {
        const su2double factor = (second_order ? 1.5 : 1.0) * Volume_nP1 / TimeStep;
        const su2double delta = factor * Density;

        if (Jacobian.HasPressureCorrection()) {
          const su2double p = config->GetPressure_ThermodynamicND();
          for (iVar = 0; iVar < nVar; ++iVar)
            Jacobian.PressureLeft(iPoint, iVar) += SU2_TYPE::GetValue(factor*U_time_nP1[iVar]/p);
          Jacobian.PressureLeft(iPoint, nDim+1) -= SU2_TYPE::GetValue(factor);
        }

        /*--- Diagonal contribution assuming constant density. ---*/

        for (iVar = 1; iVar < nVar; ++iVar)
          Jacobian.AddVal2Diag(iPoint, iVar, delta);

        /*--- Additional contribution due to the dependence of the density
              on the enthalpy at constant thermodynamic pressure. ---*/

        if (!pressure_based && energy && config->GetVariable_Density_Model() &&
            (config->GetKind_FluidModel() == INC_IDEAL_GAS ||
             config->GetKind_FluidModel() == INC_IDEAL_GAS_POLY)) {

          const su2double Cp = nodes->GetSpecificHeatCp(iPoint);
          const su2double Temperature = nodes->GetTemperature(iPoint);

          const su2double dRhodh = -Density / (Cp * Temperature);
          const su2double deltaRho = factor * dRhodh;

          su2double JacobianTime[MAXNVAR][MAXNVAR] = {};
          JacobianTime[0][nVar-1] = deltaRho;

          for (iVar = 1; iVar < nVar; ++iVar)
            JacobianTime[iVar][nVar-1] = V_time_nP1[iVar] * deltaRho;
          Jacobian.AddBlock2Diag(iPoint, JacobianTime);
        }
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }

  else {

    /*--- For unsteady flows on dynamic meshes (rigidly transforming or
     dynamically deforming), the Geometric Conservation Law (GCL) should be
     satisfied in conjunction with the ALE formulation of the governing
     equations. The GCL prevents accuracy issues caused by grid motion, i.e.
     a uniform free-stream should be preserved through a moving grid. First,
     we will loop over the edges and boundaries to compute the GCL component
     of the dual time source term that depends on grid velocities. ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; ++iPoint) {

      /*--- Compute the conservative variables. ---*/

      V_time_n = nodes->GetSolution_time_n(iPoint);
      su2double Density_n = nodes->GetDensity_time_n(iPoint);
      V2U(Density_n, V_time_n, U_time_n);

      GridVel_i = geometry->nodes->GetGridVel(iPoint);

      for (iNeigh = 0; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {

        iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
        Normal = geometry->edges->GetNormal(iEdge);

        jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
        GridVel_j = geometry->nodes->GetGridVel(jPoint);

        /*--- Determine whether to consider the normal outward or inward. ---*/
        su2double dir = (iPoint < jPoint)? 0.5 : -0.5;

        su2double Residual_GCL = 0.0;
        for (iDim = 0; iDim < nDim; iDim++)
          Residual_GCL += dir*(GridVel_i[iDim]+GridVel_j[iDim])*Normal[iDim];

        for (iVar = 0; iVar < nVar-!energy; iVar++)
          LinSysRes(iPoint,iVar) += U_time_n[iVar]*Residual_GCL;
      }
    }
    END_SU2_OMP_FOR

    /*--- Loop over the boundary edges ---*/

    for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
      if ((config->GetMarker_All_KindBC(iMarker) != INTERNAL_BOUNDARY) &&
          (config->GetMarker_All_KindBC(iMarker) != NEARFIELD_BOUNDARY) &&
          (config->GetMarker_All_KindBC(iMarker) != PERIODIC_BOUNDARY)) {

        SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {

          /*--- Get the index for node i plus the boundary face normal ---*/

          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          Normal = geometry->vertex[iMarker][iVertex]->GetNormal();

          /*--- Grid velocities stored at boundary node i ---*/

          GridVel_i = geometry->nodes->GetGridVel(iPoint);

          /*--- Compute the GCL term by dotting the grid velocity with the face
           normal. The normal is negated to match the boundary convention. ---*/

          su2double Residual_GCL = 0.0;
          for (iDim = 0; iDim < nDim; iDim++)
            Residual_GCL -= 0.5*(GridVel_i[iDim]+GridVel_i[iDim])*Normal[iDim];

          /*--- Compute the GCL component of the source term for node i ---*/

          V_time_n = nodes->GetSolution_time_n(iPoint);
          su2double Density_n = nodes->GetDensity_time_n(iPoint);
          V2U(Density_n, V_time_n, U_time_n);

          for (iVar = 0; iVar < nVar-!energy; iVar++)
            LinSysRes(iPoint,iVar) += U_time_n[iVar]*Residual_GCL;
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Loop over all nodes (excluding halos) to compute the remainder
     of the dual time-stepping source term. ---*/

    AD::StartNoSharedReading();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPointDomain; iPoint++) {

      /*--- Retrieve the solution at time levels n-1, n, and n+1. Note that
       we are currently iterating on U^n+1 and that U^n & U^n-1 are fixed,
       previous solutions that are stored in memory. These are actually
       the primitive values, but we will convert to conservatives. ---*/

      V_time_nM1 = nodes->GetSolution_time_n1(iPoint);
      V_time_n   = nodes->GetSolution_time_n(iPoint);
      V_time_nP1 = nodes->GetSolution(iPoint);

      /*--- Access the density at different time levels for non-constant density. ---*/

      su2double Density_nM1 = nodes->GetDensity_time_n1(iPoint);
      su2double Density_n = nodes->GetDensity_time_n(iPoint);
      Density = nodes->GetDensity(iPoint);  // Density at n+1

      /*--- Compute the conservative variable vector for all time levels.
       Use the density from the corresponding time level. ---*/

      V2U(Density_nM1, V_time_nM1, U_time_nM1);
      V2U(Density_n, V_time_n, U_time_n);
      V2U(Density, V_time_nP1, U_time_nP1);

      /*--- CV volume at time n-1 and n+1. In the case of dynamically deforming
       grids, the volumes will change. On rigidly transforming grids, the
       volumes will remain constant. ---*/

      Volume_nM1 = geometry->nodes->GetVolume_nM1(iPoint);
      Volume_nP1 = geometry->nodes->GetVolume(iPoint);

      /*--- Compute the dual time-stepping source residual. Due to the
       introduction of the GCL term above, the remainder of the source residual
       due to the time discretization has a new form.---*/

      for (iVar = 0; iVar < nVar-!energy; iVar++) {
        if (first_order)
          LinSysRes(iPoint,iVar) += (U_time_nP1[iVar] - U_time_n[iVar])*(Volume_nP1/TimeStep);
        if (second_order)
          LinSysRes(iPoint,iVar) += (U_time_nP1[iVar] - U_time_n[iVar])*(3.0*Volume_nP1/(2.0*TimeStep))
                                     + (U_time_nM1[iVar] - U_time_n[iVar])*(Volume_nM1/(2.0*TimeStep));
      }

      /*--- Compute the Jacobian contribution due to the dual time source term. ---*/

      if (implicit) {
        su2double delta = (second_order? 1.5 : 1.0) * Volume_nP1 * Density / TimeStep;

        for (iVar = 1; iVar < nVar; ++iVar)
          Jacobian.AddVal2Diag(iPoint, iVar, delta);
      }
    }
    END_SU2_OMP_FOR

    AD::EndNoSharedReading();
  }

}

void CIncEulerSolver::GetOutlet_Properties(CGeometry *geometry, CConfig *config, unsigned short iMesh, bool Output) {
  SU2_ZONE_SCOPED

  unsigned short iDim, iMarker;
  unsigned long iVertex, iPoint;
  su2double *V_outlet = nullptr, Velocity[3], MassFlow,
  Velocity2, Density, Area;
  unsigned short iMarker_Outlet, nMarker_Outlet;
  string Inlet_TagBound, Outlet_TagBound;
  su2double Vector[MAXNDIM] = {0.0};

  bool axisymmetric = config->GetAxisymmetric();

  bool write_heads = ((((config->GetInnerIter() % (config->GetScreen_Wrt_Freq(2)*40)) == 0)
                       && (config->GetInnerIter()!= 0))
                      || (config->GetInnerIter() == 1));

  /*--- Get the number of outlet markers and check for any mass flow BCs. ---*/

  nMarker_Outlet = config->GetnMarker_Outlet();
  bool Evaluate_BC = false;
  for (iMarker_Outlet = 0; iMarker_Outlet < nMarker_Outlet; iMarker_Outlet++) {
    Outlet_TagBound = config->GetMarker_Outlet_TagBound(iMarker_Outlet);
    if (config->GetKind_Inc_Outlet(Outlet_TagBound) == INC_OUTLET_TYPE::MASS_FLOW_OUTLET)
      Evaluate_BC = true;
  }

  /*--- If we have a massflow outlet BC, then we need to compute and
   communicate the total massflow, density, and area through each outlet
   boundary, so that it can be used in the iterative procedure to update
   the back pressure until we converge to the desired mass flow. This
   routine is called only once per iteration as a preprocessing and the
   values for all outlets are stored and retrieved later in the BC_Outlet
   routines. ---*/

  if (Evaluate_BC) {

    auto *Outlet_MassFlow = new su2double[config->GetnMarker_All()];
    auto *Outlet_Density  = new su2double[config->GetnMarker_All()];
    auto *Outlet_Area     = new su2double[config->GetnMarker_All()];

    /*--- Comute MassFlow, average temp, press, etc. ---*/

    for (iMarker = 0; iMarker < config->GetnMarker_All(); iMarker++) {

      Outlet_MassFlow[iMarker] = 0.0;
      Outlet_Density[iMarker]  = 0.0;
      Outlet_Area[iMarker]     = 0.0;

      if ((config->GetMarker_All_KindBC(iMarker) == OUTLET_FLOW) ) {

        for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {

          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (geometry->nodes->GetDomain(iPoint)) {

            geometry->vertex[iMarker][iVertex]->GetNormal(Vector);

            su2double AxiFactor = 1.0;
            if (axisymmetric) {
              if (geometry->nodes->GetCoord(iPoint, 1) > EPS)
                AxiFactor = 2.0*PI_NUMBER*geometry->nodes->GetCoord(iPoint, 1);
              else {
                for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
                  if (geometry->nodes->GetVertex(jPoint,iMarker) >= 0) {
                    AxiFactor = PI_NUMBER * geometry->nodes->GetCoord(jPoint, 1);
                  }
                }
              }
            }

            V_outlet = nodes->GetPrimitive(iPoint);

            Density = V_outlet[prim_idx.Density()];

            Velocity2 = 0.0; Area = 0.0; MassFlow = 0.0;

            for (iDim = 0; iDim < nDim; iDim++) {
              Area += (Vector[iDim] * AxiFactor) * (Vector[iDim] * AxiFactor);
              Velocity[iDim] = V_outlet[iDim+1];
              Velocity2 += Velocity[iDim] * Velocity[iDim];
              MassFlow += Vector[iDim] * AxiFactor * Density * Velocity[iDim];
            }

            Area = sqrt (Area);

            Outlet_MassFlow[iMarker] += MassFlow;
            Outlet_Density[iMarker]  += Density*Area;
            Outlet_Area[iMarker]     += Area;

          }
        }
      }
    }

    /*--- Copy to the appropriate structure ---*/

    auto *Outlet_MassFlow_Local = new su2double[nMarker_Outlet];
    auto *Outlet_Density_Local  = new su2double[nMarker_Outlet];
    auto *Outlet_Area_Local     = new su2double[nMarker_Outlet];

    auto *Outlet_MassFlow_Total = new su2double[nMarker_Outlet];
    auto *Outlet_Density_Total  = new su2double[nMarker_Outlet];
    auto *Outlet_Area_Total     = new su2double[nMarker_Outlet];

    for (iMarker_Outlet = 0; iMarker_Outlet < nMarker_Outlet; iMarker_Outlet++) {
      Outlet_MassFlow_Local[iMarker_Outlet] = 0.0;
      Outlet_Density_Local[iMarker_Outlet]  = 0.0;
      Outlet_Area_Local[iMarker_Outlet]     = 0.0;

      Outlet_MassFlow_Total[iMarker_Outlet] = 0.0;
      Outlet_Density_Total[iMarker_Outlet]  = 0.0;
      Outlet_Area_Total[iMarker_Outlet]     = 0.0;
    }

    /*--- Copy the values to the local array for MPI ---*/

    for (iMarker = 0; iMarker < config->GetnMarker_All(); iMarker++) {
      if ((config->GetMarker_All_KindBC(iMarker) == OUTLET_FLOW)) {
        for (iMarker_Outlet = 0; iMarker_Outlet < nMarker_Outlet; iMarker_Outlet++) {
          Outlet_TagBound = config->GetMarker_Outlet_TagBound(iMarker_Outlet);
          if (config->GetMarker_All_TagBound(iMarker) == Outlet_TagBound) {
            Outlet_MassFlow_Local[iMarker_Outlet] += Outlet_MassFlow[iMarker];
            Outlet_Density_Local[iMarker_Outlet]  += Outlet_Density[iMarker];
            Outlet_Area_Local[iMarker_Outlet]     += Outlet_Area[iMarker];
          }
        }
      }
    }

    /*--- All the ranks to compute the total value ---*/

    SU2_MPI::Allreduce(Outlet_MassFlow_Local, Outlet_MassFlow_Total, nMarker_Outlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(Outlet_Density_Local, Outlet_Density_Total, nMarker_Outlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(Outlet_Area_Local, Outlet_Area_Total, nMarker_Outlet, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    for (iMarker_Outlet = 0; iMarker_Outlet < nMarker_Outlet; iMarker_Outlet++) {
      if (Outlet_Area_Total[iMarker_Outlet] != 0.0) {
        Outlet_Density_Total[iMarker_Outlet] /= Outlet_Area_Total[iMarker_Outlet];
      }
      else {
        Outlet_Density_Total[iMarker_Outlet] = 0.0;
      }

      if (iMesh == MESH_0) {
        config->SetOutlet_MassFlow(iMarker_Outlet, Outlet_MassFlow_Total[iMarker_Outlet]);
        config->SetOutlet_Density(iMarker_Outlet, Outlet_Density_Total[iMarker_Outlet]);
        config->SetOutlet_Area(iMarker_Outlet, Outlet_Area_Total[iMarker_Outlet]);
      }
    }

    /*--- Screen output using the values already stored in the config container ---*/

    if ((rank == MASTER_NODE) && (iMesh == MESH_0) ) {

      cout.precision(5);
      cout.setf(ios::fixed, ios::floatfield);

      if (write_heads && Output && !config->GetDiscrete_Adjoint()) {
        cout << endl   << "---------------------------- Outlet properties --------------------------" << endl;
      }

      for (iMarker_Outlet = 0; iMarker_Outlet < nMarker_Outlet; iMarker_Outlet++) {
        Outlet_TagBound = config->GetMarker_Outlet_TagBound(iMarker_Outlet);
        if (write_heads && Output && !config->GetDiscrete_Adjoint()) {

          /*--- Geometry defintion ---*/

          cout <<"Outlet surface: " << Outlet_TagBound << "." << endl;

          if ((nDim ==3) || axisymmetric) {
            cout <<"Area (m^2): " << config->GetOutlet_Area(Outlet_TagBound) << endl;
          }
          if (nDim == 2) {
            cout <<"Length (m): " << config->GetOutlet_Area(Outlet_TagBound) << "." << endl;
          }

          cout << setprecision(5) << "Outlet Avg. Density (kg/m^3): " << config->GetOutlet_Density(Outlet_TagBound) * config->GetDensity_Ref() << endl;
          su2double Outlet_mDot = fabs(config->GetOutlet_MassFlow(Outlet_TagBound)) * config->GetDensity_Ref() * config->GetVelocity_Ref();
          su2double Outlet_mDot_Target = fabs(config->GetOutlet_Pressure(Outlet_TagBound)) / (config->GetDensity_Ref() * config->GetVelocity_Ref());
          cout << "Outlet mass flow (kg/s): " << setprecision(5) << Outlet_mDot << endl;
          cout << "target mass flow (kg/s): " << setprecision(5) << Outlet_mDot_Target << endl;
          su2double goal = 100.0*Outlet_mDot/Outlet_mDot_Target;
          cout << "Target achieved:" << setprecision(5) << goal << " % "<< endl;
        }
      }

      if (write_heads && Output && !config->GetDiscrete_Adjoint()) {cout << endl;
        cout << "-------------------------------------------------------------------------" << endl << endl;
      }

      cout.unsetf(ios_base::floatfield);

    }

    delete [] Outlet_MassFlow_Local;
    delete [] Outlet_Density_Local;
    delete [] Outlet_Area_Local;

    delete [] Outlet_MassFlow_Total;
    delete [] Outlet_Density_Total;
    delete [] Outlet_Area_Total;

    delete [] Outlet_MassFlow;
    delete [] Outlet_Density;
    delete [] Outlet_Area;

  }

}

void CIncEulerSolver::PrintVerificationError(const CConfig *config) const {
  SU2_ZONE_SCOPED

  if ((rank != MASTER_NODE) || (MGLevel != MESH_0)) return;

  if (config && !config->GetDiscrete_Adjoint()) {

    cout.precision(6);
    cout.setf(ios::scientific, ios::floatfield);

    cout << endl   << "------------------------ Global Error Analysis --------------------------" << endl;

    cout << setw(20) << "RMS Error [P]: " << setw(12) << VerificationSolution->GetError_RMS(0) << "     | ";
    cout << setw(20) << "Max Error [P]: " << setw(12) << VerificationSolution->GetError_Max(0);
    cout << endl;

    cout << setw(20) << "RMS Error [U]: " << setw(12) << VerificationSolution->GetError_RMS(1) << "     | ";
    cout << setw(20) << "Max Error [U]: " << setw(12) << VerificationSolution->GetError_Max(1);
    cout << endl;

    cout << setw(20) << "RMS Error [V]: " << setw(12) << VerificationSolution->GetError_RMS(2) << "     | ";
    cout << setw(20) << "Max Error [V]: " << setw(12) << VerificationSolution->GetError_Max(2);
    cout << endl;

    if (nDim == 3) {
      cout << setw(20) << "RMS Error [W]: " << setw(12) << VerificationSolution->GetError_RMS(3) << "     | ";
      cout << setw(20) << "Max Error [W]: " << setw(12) << VerificationSolution->GetError_Max(3);
      cout << endl;
    }

    if (config->GetEnergy_Equation()) {
      cout << setw(20) << "RMS Error [T]: " << setw(12) << VerificationSolution->GetError_RMS(nDim+1) << "     | ";
      cout << setw(20) << "Max Error [T]: " << setw(12) << VerificationSolution->GetError_Max(nDim+1);
      cout << endl;
    }

    cout << "-------------------------------------------------------------------------" << endl << endl;
    cout.unsetf(ios_base::floatfield);
  }
}

void CIncEulerSolver::LoadRestart(CGeometry **geometry, CSolver ***solver, CConfig *config, int val_iter, bool val_update_geo) {
  SU2_ZONE_SCOPED

  /*--- Adjust the number of solution variables in the restart. We always
   carry a space in nVar for the energy equation in the solver, but we only
   write it to the restart if it is active. Therefore, we must reduce nVar
   here if energy is inactive so that the restart is read correctly. ---*/

  su2double Solution[MAXNVAR] = {0.0};

  auto nVar_Restart = nVar;
  if (!(config->GetEnergy_Equation() || config->GetWeakly_Coupled_Heat())) {
    nVar_Restart--;
    Solution[nVar-1] = GetTemperature_Inf();
  }

  LoadRestart_impl(geometry, solver, config, val_iter, val_update_geo, Solution, nVar_Restart);

  if (pressure_based) {

    /*--- Initialize the edge mass flux array ---*/

    unsigned long iEdge, iPoint, jPoint;
    su2double MeanVelocity[MAXNDIM], MeanDensity;

    for (iEdge = 0; iEdge < geometry[MESH_0]->GetnEdge(); iEdge++) {

      iPoint = geometry[MESH_0]->edges->GetNode(iEdge,0); jPoint = geometry[MESH_0]->edges->GetNode(iEdge,1);

      /*--- Compute average velocities and density between two nodes ---*/

      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        MeanVelocity[iDim] = 0.5 * (nodes->GetVelocity(iPoint, iDim) + nodes->GetVelocity(jPoint, iDim));

      MeanDensity = 0.5 * (nodes->GetDensity(iPoint) + nodes->GetDensity(jPoint));

      /*--- Initialize the edge mass flux ---*/

      EdgeMassFluxes[iEdge] = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        EdgeMassFluxes[iEdge] += MeanDensity * MeanVelocity[iDim] * geometry[MESH_0]->edges->GetNormal(iEdge)[iDim];
    }
  }
}

void CIncEulerSolver::SetFreeStream_Solution(const CConfig *config){
  SU2_ZONE_SCOPED
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++){
    nodes->SetSolution(iPoint,0, Pressure_Inf);
    for (unsigned short iDim = 0; iDim < nDim; iDim++){
      nodes->SetSolution(iPoint,iDim+1, Velocity_Inf[iDim]);
    }
    nodes->SetSolution(iPoint,nDim+1, Temperature_Inf);
  }
  END_SU2_OMP_FOR

}

unsigned long CIncEulerSolver::RegisterSolutionExtra(bool input, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (config->GetKind_Streamwise_Periodic() == ENUM_STREAMWISE_PERIODIC::MASSFLOW) {
    if (input) AD::RegisterInput(SPvals.Streamwise_Periodic_PressureDrop);
    else AD::RegisterOutput(SPvalsUpdated.Streamwise_Periodic_PressureDrop);
    return 1;
  }
  return 0;
}

void CIncEulerSolver::SetAdjoint_SolutionExtra(const su2activevector& adj_sol, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (config->GetKind_Streamwise_Periodic() == ENUM_STREAMWISE_PERIODIC::MASSFLOW) {
    SU2_TYPE::SetDerivative(SPvalsUpdated.Streamwise_Periodic_PressureDrop, SU2_TYPE::GetValue(adj_sol[0]));
  }
}

void CIncEulerSolver::ExtractAdjoint_SolutionExtra(su2activevector& adj_sol, const CConfig* config) {
  SU2_ZONE_SCOPED
  if (config->GetKind_Streamwise_Periodic() == ENUM_STREAMWISE_PERIODIC::MASSFLOW) {
    adj_sol[0] = SU2_TYPE::GetDerivative(SPvals.Streamwise_Periodic_PressureDrop);
  }
}

void CIncEulerSolver::CorrectPressureGradient(su2double* corrected_grad_pressure,
                                              const su2double* avg_grad_pressure,
                                              const su2double val_pressure_i,
                                              const su2double val_pressure_j,
                                              const su2double* val_edge_vector,
                                              const su2double val_dist_ij_2) {

  /*--- Eq 15.62 F Moukalled, L Mangani M. Darwish OpenFOAM and uFVM book. ---*/
  su2double Proj_Mean_Grad_Pressure_Edge = 0.0;
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    Proj_Mean_Grad_Pressure_Edge += avg_grad_pressure[iDim]*val_edge_vector[iDim];
  }
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    corrected_grad_pressure[iDim] = avg_grad_pressure[iDim] - (Proj_Mean_Grad_Pressure_Edge -
                                (val_pressure_j-val_pressure_i))*val_edge_vector[iDim] / val_dist_ij_2;
  }
}

void CIncEulerSolver::ComputeEdgeMassFluxesRhieChow(CGeometry *geometry, CSolver **solver_container, CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Compute gradients to be used in Rhie Chow interpolation ---*/

  if (config->GetKind_Gradient_Method() == GREEN_GAUSS) {
    SetPrimitive_Gradient_GG(geometry, config);
  }
  if (config->GetKind_Gradient_Method() == LEAST_SQUARES ||
      config->GetKind_Gradient_Method() == WEIGHTED_LEAST_SQUARES) {
    SetPrimitive_Gradient_LS(geometry, config);
  }

  unsigned short iDim;
  unsigned long iPoint, jPoint;
  const su2double *Normal = nullptr, *Coord_i, *Coord_j, *GridVel_i,*GridVel_j;
  su2double GradPressure_f[MAXNDIM], GradPressure_avg[MAXNDIM], Edge_Vector[MAXNDIM], dist_ij_2, Coeff_Mom;

  CSolver* poisson_solver = solver_container[POISSON_SOL];
  CVariable* poisson_nodes = poisson_solver->GetNodes();

  /*--- Mass flux is computed over all edges. Each edge writes only its own slot of
  EdgeMassFluxes, so no coloring is needed to avoid races between edges sharing a point. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {

    iPoint = geometry->edges->GetNode(iEdge,0); jPoint = geometry->edges->GetNode(iEdge,1);

    Normal = geometry->edges->GetNormal(iEdge);

    if (dynamic_grid) {
      GridVel_i = geometry->nodes->GetGridVel(iPoint);
      GridVel_j = geometry->nodes->GetGridVel(jPoint);
    }

    /*--- Correct pressure gradient ---*/

    Coord_i = geometry->nodes->GetCoord(iPoint);
    Coord_j = geometry->nodes->GetCoord(jPoint);
    dist_ij_2 = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      Edge_Vector[iDim] = Coord_j[iDim]-Coord_i[iDim];
      dist_ij_2 += Edge_Vector[iDim]*Edge_Vector[iDim];
    }

    /*--- 1. Interpolate the pressure gradient based on node values ---*/

    for (iDim = 0; iDim < nDim; iDim++)
      GradPressure_avg[iDim] = 0.5 * (nodes->GetGradient_Primitive(iPoint,prim_idx.Pressure(),iDim) + nodes->GetGradient_Primitive(jPoint,prim_idx.Pressure(),iDim));

    /*--- 2. Compute pressure gradient at the face ---*/

    CorrectPressureGradient(GradPressure_f, GradPressure_avg, nodes->GetPressure(iPoint), nodes->GetPressure(jPoint), Edge_Vector, dist_ij_2);

    /*--- Linearly interpolated coefficient. ---*/

    Coeff_Mom = 0.5*(poisson_nodes->GetMomCoeff(iPoint) + poisson_nodes->GetMomCoeff(jPoint));

    /*--- Initialize mass flux ---*/

    EdgeMassFluxes[iEdge] = 0.0;

    for (iDim = 0; iDim < nDim; iDim++) {

      /*--- Face average mass flux. ---*/

      su2double meanMassFlux = 0.5 * (nodes->GetDensity(iPoint) * nodes->GetVelocity(iPoint,iDim)
                                    + nodes->GetDensity(jPoint) * nodes->GetVelocity(jPoint,iDim));

      if (dynamic_grid) {
        meanMassFlux -= 0.5 * (nodes->GetDensity(iPoint) * GridVel_i[iDim] + nodes->GetDensity(jPoint) * GridVel_j[iDim]);
      }

      /*--- Correction based on Rhie-Chow. ---*/

      su2double RhieChowCorrection = Coeff_Mom * (GradPressure_f[iDim] - GradPressure_avg[iDim]);

      su2double CorrectedMassFlux = meanMassFlux - RhieChowCorrection;

      /*--- Update edge mass flux ---*/

      EdgeMassFluxes[iEdge] += CorrectedMassFlux * Normal[iDim];

    }
  }
  END_SU2_OMP_FOR
}


void CIncEulerSolver::ApplyPressureVelocityCorrection(CGeometry *geometry, CSolver **solver_container, CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Start of computing the corrections ---*/
  unsigned long iPoint, jPoint, iMarker, iVertex;
  unsigned short iDim, KindBC;
  su2double Current_Pressure, factor, PCorr_Ref, Vol, delT;
  string Marker_Tag;
  const su2double *Normal = nullptr;

  bool AutomaticURF = config->GetSIMPLE_Options().AutomaticRelaxationFactors;

  CSolver* poisson_solver = solver_container[POISSON_SOL];
  CVariable* poisson_nodes = poisson_solver->GetNodes();

  /*--- Combine all pressure corrections into a vector for easy access ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    pressureCorrection[iPoint] = poisson_nodes->GetSolution(iPoint,0);
  }
  END_SU2_OMP_FOR

  /*--- Define a reference pressure. Fixed at 0 for now: for a domain with at least one
  Dirichlet pressure boundary (an outlet or a far-field with outflow) this reference is
  unused (the boundary loop below overwrites pressureCorrection at those points instead),
  but for a fully closed domain (walls only) the Poisson system is pure-Neumann and has no
  pressure datum, so pinning a single point's correction to a real reference value would be
  needed there instead of leaving it at 0. ---*/

  PCorr_Ref = 0.0;

  /*--- Compute Velocity Corrections and under relaxation factor for the pressure. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      momentumCorrection[iPoint][iDim] = - poisson_nodes->GetMomCoeff(iPoint) * poisson_nodes->GetGradient(iPoint,0,iDim);
    }

    if (AutomaticURF) {
      /*--- a_P = dR/d(rho u) has mass/time units, so it needs the same /density SetMomCoeff
       * applies for the same reason. Block row 0 is the continuity/pressure row, not a velocity
       * direction - starting the diagonal sum from iDim=0 mixed it into a_P, and summing every
       * velocity direction's diagonal made alpha_p dimension-dependent. Use the x-momentum row
       * alone, matching SetMomCoeff's own convention that this coefficient is the same in every
       * direction. ---*/
      const auto view = Jacobian.GetBlockView(iPoint, iPoint);
      factor = view(1, 1) / nodes->GetDensity(iPoint);
      Vol = geometry->nodes->GetVolume(iPoint);
      delT = nodes->GetDelta_Time(iPoint);
      alpha_p[iPoint] = (Vol / delT) / (factor + (Vol / delT));
    } else {
      alpha_p[iPoint] = config->GetSIMPLE_Options().Relaxation_Factor_Pressure;
    }

  }
  END_SU2_OMP_FOR

  // TODO: The HbyA correction is always zero during the first PISO correction, therefore this can be skipped.
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      momentumCorrection[iPoint][iDim] += poisson_nodes->GetHbyACorrection(iPoint, iDim);
    }
  }
  END_SU2_OMP_FOR

  /*--- Compute the edge corrections based on the average of the momentum coefficients and the average of the p' gradient. ---*/

  su2double* Coord_i,* Coord_j;
  su2double GradPressure_f[MAXNDIM], GradPressure_avg[MAXNDIM], Edge_Vector[MAXNDIM], dist_ij_2;
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++) {

    iPoint = geometry->edges->GetNode(iEdge,0); jPoint = geometry->edges->GetNode(iEdge,1);

    Normal = geometry->edges->GetNormal(iEdge);

    /*--- Correct pressure deviation (p') gradient ---*/

    Coord_i = geometry->nodes->GetCoord(iPoint);
    Coord_j = geometry->nodes->GetCoord(jPoint);
    dist_ij_2 = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) {
      Edge_Vector[iDim] = Coord_j[iDim]-Coord_i[iDim];
      dist_ij_2 += Edge_Vector[iDim]*Edge_Vector[iDim];
    }

    /*--- 1. Interpolate the p' gradient based on node values - deliberately zero: this is a
    compact (orthogonal-only) mass-flux correction, not an oversight. Feeding the real,
    node-averaged p' gradient here (available via GetGradient(), already used correctly a few
    lines above for the interior velocity correction) was tried and measured to reintroduce
    checkerboard-style pressure-velocity decoupling - the 3D sphere case diverges from the first
    iteration regardless of CFL, with the same sign-flipping, magnitude-growing oscillation
    signature as the unrelated broken-SIMPLEC finding. A node-averaged gradient is exactly the
    kind of quantity Rhie-Chow interpolation exists to avoid using directly in a face mass flux.
    Kept explicitly zero (rather than reachable only by accident through
    GetGradient_Primitive's unrelated always-0.0 base-class stub) so a future refactor cannot
    silently reintroduce this instability by "fixing" what looks like a missing override. ---*/

    for (iDim = 0; iDim < nDim; iDim++)
      GradPressure_avg[iDim] = 0.0;

    /*--- 2. Compute p' at the face ---*/

    CorrectPressureGradient(GradPressure_f, GradPressure_avg, poisson_nodes->GetSolution(iPoint, 0), poisson_nodes->GetSolution(jPoint, 0), Edge_Vector, dist_ij_2);

    /*--- Initialize projected velocity and density ---*/

    su2double ProjMassFluxCorrection = 0.0;

    for (iDim = 0; iDim < nDim; iDim++) {

      su2double MassFluxCorrection =
          -0.5 * (poisson_nodes->GetMomCoeff(iPoint) + poisson_nodes->GetMomCoeff(jPoint)) * GradPressure_f[iDim];

      /*--- 2nd piso correction term (HbyA') --- (TODO: this is zero for the first correction and can thus also be skipped) ---*/

      MassFluxCorrection += 0.5*(poisson_nodes->GetHbyACorrection(iPoint, iDim)
                                                  +poisson_nodes->GetHbyACorrection(jPoint, iDim));

      /*--- Accumulate into the edge mass flux correction ---*/

      ProjMassFluxCorrection += MassFluxCorrection * Normal[iDim];
    }

    /*--- Set the mass flux correction ---*/

    EdgeMassFluxCorrection[iEdge] = ProjMassFluxCorrection;
  }
  END_SU2_OMP_FOR

  /*--- Reassign strong boundary conditions ---*/
  /*--- For now I only have velocity inlet and fully developed outlet. Will need to add other types of inlet/outlet conditions
   *  where different treatment of pressure might be needed. Symmetry and Euler wall are weak BCs. ---*/
  for (iMarker = 0; iMarker < geometry->GetnMarker(); iMarker++) {
    KindBC = config->GetMarker_All_KindBC(iMarker);
    Marker_Tag  = config->GetMarker_All_TagBound(iMarker);
    switch (KindBC) {
      case EULER_WALL: case SYMMETRY_PLANE:
        break;

      /*--- Nothing at MPI boundaries ---*/
      case SEND_RECEIVE:
        break;

      /*--- Only a fully developed outlet is implemented. For pressure, a dirichlet
            BC has to be applied and no correction is necessary. Velocity has a neumann BC. ---*/
      case OUTLET_FLOW:{
        auto Kind_Outlet = config->GetKind_Inc_Outlet(Marker_Tag);
        switch (Kind_Outlet) {
          case INC_OUTLET_TYPE::PRESSURE_OUTLET:{
            SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
            for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
              iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
              if (geometry->nodes->GetDomain(iPoint))
                pressureCorrection[iPoint] = PCorr_Ref;
            }
            END_SU2_OMP_FOR
            break;
          }
          //TODO: other outlet types
          default:
            SU2_MPI::Error("The requested outflow boundary condition has not yet been implemented for the pressure based poisson solver", CURRENT_FUNCTION);
            break;
        }
        break;
      }

      /*--- Only a fixed velocity inlet is implemented now. Along with the wall boundaries,
        * the velocity is known and thus no correction is necessary.---*/
      case ISOTHERMAL: case HEAT_FLUX: case INLET_FLOW: {
        SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (geometry->nodes->GetDomain(iPoint)) {
            for (iDim = 0; iDim < nDim; iDim++)
              momentumCorrection[iPoint][iDim] = 0.0;
            alpha_p[iPoint] = 1.0;
            }
        }
        END_SU2_OMP_FOR
        break;
      }

      /*--- Farfield is treated as a fully developed flow for pressure and a fixed pressure is
      * used, thus no correction is necessary. The treatment for velocity depends on whether the
      * flow is into the domain or out. If flow is in, a dirichlet bc is applied and no correction
      * is made, otherwise a Neumann BC is used and velocity is adjusted. ---*/

      case FAR_FIELD:
        SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
        for (iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (geometry->nodes->GetDomain(iPoint)) {
            // Check if the boundary condition is an inlet or not
            if (nodes->GetStrongBC(iPoint)) {
              for (iDim = 0; iDim < nDim; iDim++)
                momentumCorrection[iPoint][iDim] = 0.0;
            }
            pressureCorrection[iPoint] = PCorr_Ref;
          }
        }
        END_SU2_OMP_FOR
        break;

      default:
        SU2_MPI::Error("The requested boundary condition has not yet been implemented for the pressure based poisson solver", CURRENT_FUNCTION);
        break;
    }
  }

  /*--- Apply corrections to the nodal solution ---*/
  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPointDomain; iPoint++) {

    /*--- Pressure corrections ---*/

    Current_Pressure = nodes->GetPressure(iPoint);
    Current_Pressure += alpha_p[iPoint] * (pressureCorrection[iPoint] - PCorr_Ref);
    nodes->SetSolution(iPoint, 0, Current_Pressure);

    /*--- Velocity corrections ---*/

    for (iDim = 0; iDim < nDim; ++iDim) {
      nodes->SetSolution(iPoint, iDim + 1, nodes->GetSolution(iPoint,iDim + 1) + momentumCorrection[iPoint][iDim] / nodes->GetDensity(iPoint));
      poisson_nodes->SetMomentumCorrection(iPoint,iDim,momentumCorrection[iPoint][iDim]);
    }

    /*--- Update primitive variables ---*/

    nodes->SetPressure(iPoint);
    nodes->SetVelocity(iPoint);

  }
  END_SU2_OMP_FOR

  /*--- Add corrections to the edge velocities. Each edge accumulates only into its own slot,
  so partitioning by edge index is race-free. ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iEdge = 0; iEdge < geometry->GetnEdge(); iEdge++)
    EdgeMassFluxes[iEdge] += EdgeMassFluxCorrection[iEdge];
  END_SU2_OMP_FOR

  /*--- Reset HbyA for next iteration ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++)
      poisson_nodes->SetHbyACorrection(iPoint, iDim, 0.0);
  }
  END_SU2_OMP_FOR


  /*--- periodic communication for both the momentum and the poisson equations as both are now updated ---*/
  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarker_Periodic()/2; iPeriodic++) {
   InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
   CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_IMPLICIT);
  }

  /*--- Communicate updated velocities and pressure ---*/
  InitiateComms(geometry, config, MPI_QUANTITIES::SOLUTION);
  CompleteComms(geometry, config, MPI_QUANTITIES::SOLUTION);

}
