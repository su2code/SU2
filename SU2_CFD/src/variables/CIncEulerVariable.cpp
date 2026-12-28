/*!
 * \file CIncEulerVariable.cpp
 * \brief Definition of the variable classes for incompressible flow.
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

#include "../../include/variables/CIncEulerVariable.hpp"
#include "../../include/fluid/CFluidModel.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

CIncEulerVariable::CIncEulerVariable(su2double pressure, const su2double *velocity, su2double enthalpy,
                                     unsigned long npoint, unsigned long ndim, unsigned long nvar, const CConfig *config)
  : CFlowVariable(npoint, ndim, nvar, ndim + 10,
                  ndim + (config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED ? 2 : 4), config),
    indices(ndim, 0) {

  const bool dual_time = (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST) ||
                         (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND);
  const bool classical_rk4 = (config->GetKind_TimeIntScheme_Flow() == CLASSICAL_RK4_EXPLICIT);
  TemperatureLimits[0]= config->GetTemperatureLimits(0);
  TemperatureLimits[1]= config->GetTemperatureLimits(1);

  /*--- Solution initialization ---*/

  su2double val_solution[5] = {pressure, velocity[0], velocity[1], enthalpy, enthalpy};
  if(nDim==3) val_solution[3] = velocity[2];

  for(unsigned long iPoint=0; iPoint<nPoint; ++iPoint)
    for (unsigned long iVar = 0; iVar < nVar; iVar++)
      Solution(iPoint,iVar) = val_solution[iVar];

  Solution_Old = Solution;

  if (classical_rk4) Solution_New = Solution;

  /*--- Allocate and initialize solution for dual time strategy ---*/

  if (dual_time) {
    Solution_time_n = Solution;
    Solution_time_n1 = Solution;

    if (config->GetKind_DensityModel() != INC_DENSITYMODEL::CONSTANT) {
      Density_time_n.resize(nPoint) = su2double(0.0);
      Density_time_n1.resize(nPoint) = su2double(0.0);
    }
  }

  if (config->GetKind_Streamwise_Periodic() != ENUM_STREAMWISE_PERIODIC::NONE) {
    Streamwise_Periodic_RecoveredPressure.resize(nPoint) = su2double(0.0);
    if (config->GetStreamwise_Periodic_Temperature())
      Streamwise_Periodic_RecoveredTemperature.resize(nPoint) = su2double(0.0);
  }

  /*--- Allocate strong BC vector for pressure-based solver ---*/

  if (config->GetKind_Incomp_System() == INCOMP_SYSTEM::PRESSURE_BASED) {
    strongBC.resize(nPoint) = false;
  }
}

bool CIncEulerVariable::SetThermodynamicState(unsigned long iPoint, CFluidModel* FluidModel, const su2double* scalar) {

  /*--- Set the value of the pressure ---*/

  SetPressure(iPoint);

  /*--- The temperature of the last valid state is the guess for both solves below. It is passive because
   the converged temperature does not depend on it. It is read by reference, a copy would be recorded. ---*/
  const su2double Temperature_Old = SU2_TYPE::GetValue(Primitive(iPoint, indices.Temperature()));

  su2double Enthalpy = Solution(iPoint, nDim + 1);
  const bool temperature_failed = !FluidModel->SolveTDState_h(Enthalpy, Temperature_Old, scalar);

  const auto check_temp = SetTemperature(iPoint, FluidModel->GetTemperature(), TemperatureLimits);

  /*--- Use the fluid model to compute the new value of density.
  Note that the thermodynamic pressure is constant and decoupled
  from the dynamic pressure being iterated. ---*/

  /*--- Set the value of the density ---*/

  const auto check_dens = check_temp || SetDensity(iPoint, FluidModel->GetDensity());

  if (!(check_dens || check_temp || temperature_failed)) return true;

  /*--- Non-physical solution found. Revert to old values. ---*/

  for (auto iVar = 0ul; iVar < nVar; iVar++)
    Solution(iPoint, iVar) = Solution_Old(iPoint, iVar);

  /*--- Recompute the primitive variables. The old solution was valid at Temperature_Old, if the
   solve still fails keep that temperature rather than an unconverged state. ---*/

  Enthalpy = Solution(iPoint, nDim + 1);
  if (!FluidModel->SolveTDState_h(Enthalpy, Temperature_Old, scalar) && Temperature_Old > 0.0) {
    FluidModel->SetTDState_T(Temperature_Old, scalar);
  }
  SetTemperature(iPoint, FluidModel->GetTemperature(), TemperatureLimits);
  SetDensity(iPoint, FluidModel->GetDensity());

  return false;
}

bool CIncEulerVariable::SetPrimVar(unsigned long iPoint, CFluidModel *FluidModel) {

  /*--- Pressure, temperature and density, the solution is reverted if the state is not physical. ---*/

  const bool physical = SetThermodynamicState(iPoint, FluidModel, nullptr);

  /*--- Set the value of the velocity and velocity^2 (requires density) ---*/

  SetVelocity(iPoint);

  /*--- Set specific heats ---*/

  SetSpecificHeatCp(iPoint, FluidModel->GetCp());
  SetSpecificHeatCv(iPoint, FluidModel->GetCv());

  /*--- Set enthalpy ---*/

  SetEnthalpy(iPoint, FluidModel->GetEnthalpy());

  return physical;

}

