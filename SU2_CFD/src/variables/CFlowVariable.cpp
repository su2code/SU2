/*!
 * \file CFlowVariable.cpp
 * \brief Definition of common solution fields for flow solvers.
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

#include "../../include/variables/CFlowVariable.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

CFlowVariable::CFlowVariable(unsigned long npoint, unsigned long ndim, unsigned long nvar, unsigned long nprimvar,
                             unsigned long nprimvargrad, const CConfig* config)
    : CVariable(npoint, ndim, nvar, config),
      Gradient_Reconstruction(config->GetReconstructionGradientRequired() ? Gradient_Aux : Gradient_Primitive) {
  nPrimVar = nprimvar;
  nPrimVarGrad = nprimvargrad;

  /*--- Allocate residual structures for multigrid. ---*/

  Res_TruncError.resize(nPoint, nVar) = su2double(0.0);

  for (unsigned long iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
    if (config->GetMGOptions().MG_CorrecSmooth[iMesh] > 0) {
      Residual_Sum.resize(nPoint, nVar);
      Residual_Old.resize(nPoint, nVar);
      break;
    }
  }

  /*--- Primitive variables and gradients (see derived classes for what is stored each column) ---*/

  Primitive.resize(nPoint, nPrimVar) = su2double(0.0);

  /*--- LD2 and KEEP with the Ducros sensor need the gradient also in inviscid (Euler) runs. ---*/
  if (config->GetMUSCL_Flow() || config->GetViscous() || config->GetContinuous_Adjoint() ||
      config->GetKind_Incomp_System() == INCOMP_SYSTEM::PRESSURE_BASED || config->GetCentered_Gradient()) {
    Gradient_Primitive.resize(nPoint, nPrimVarGrad, nDim, 0.0);
  }

  if (config->GetReconstructionGradientRequired() && config->GetKind_ConvNumScheme_Flow() != SPACE_CENTERED) {
    Gradient_Aux.resize(nPoint, nPrimVarGrad, nDim, 0.0);
  }

  if (config->GetLeastSquaresRequired()) {
    Rmatrix.resize(nPoint, nDim, nDim, 0.0);
  }

  /*--- Allocate undivided laplacian (centered) ---*/

  if (config->GetKind_ConvNumScheme_Flow() == SPACE_CENTERED) {
    Undivided_Laplacian.resize(nPoint, nVar);
  }

  /*--- Allocate the slope limiter (MUSCL upwind) ---*/

  if (config->GetKind_SlopeLimit_Flow() != LIMITER::NONE && config->GetKind_SlopeLimit_Flow() != LIMITER::VAN_ALBADA_EDGE) {
    Limiter_Primitive.resize(nPoint, nPrimVarGrad) = su2double(0.0);
    Solution_Max.resize(nPoint, nPrimVarGrad) = su2double(0.0);
    Solution_Min.resize(nPoint, nPrimVarGrad) = su2double(0.0);
  }

  Velocity2.resize(nPoint) = su2double(0.0);
  Max_Lambda_Inv.resize(nPoint) = su2double(0.0);
  Delta_Time.resize(nPoint) = su2double(0.0);
  Lambda.resize(nPoint) = su2double(0.0);
  Sensor.resize(nPoint) = su2double(0.0);

  /* Under-relaxation parameter. */
  UnderRelaxation.resize(nPoint) = su2double(1.0);
  LocalCFL.resize(nPoint) = su2double(0.0);

  /* Non-physical point (first-order) initialization. */
  Non_Physical.resize(nPoint) = false;
  Non_Physical_Counter.resize(nPoint) = 0;

  if (config->GetMultizone_Problem()) {
    Set_BGSSolution_k();
  }

  if (config->GetTime_Marching() == TIME_MARCHING::HARMONIC_BALANCE) {
    HB_Source.resize(nPoint, nVar) = su2double(0.0);
  }
}

void CFlowVariable::SetSolution_New() {
  assert(Solution_New.size() == Solution.size());
  parallelCopy(Solution.size(), Solution.data(), Solution_New.data());
}

su2double CFlowVariable::RoeDissipationNTS(const su2double* vorticity, su2double strainMag, su2double delta,
                                           su2double constDES, su2double nu, su2double nu_t, su2double invTimeScale) {
  const su2double cnu = pow(0.09, 1.5), ch1 = 3.0, ch2 = 1.0, ch3 = 2.0, sigma_max = 1.0;

  su2double Omega_2 = 0.0;
  for (unsigned long iDim = 0; iDim < 3; iDim++) {
    Omega_2 += pow(vorticity[iDim], 2);
  }
  const su2double Omega = sqrt(Omega_2);

  const su2double Baux = (ch3 * Omega * max(strainMag, Omega)) / max((pow(strainMag, 2) + Omega_2) * 0.5, 1E-20);
  const su2double Gaux = tanh(pow(Baux, 4.0));

  const su2double Kaux = max(sqrt((Omega_2 + pow(strainMag, 2)) * 0.5), 0.1 * invTimeScale);

  const su2double Lturb = sqrt((nu + nu_t) / (cnu * Kaux));

  const su2double Aaux = ch2 * max((constDES * delta / Lturb) / Gaux - 0.5, 0.0);

  return sigma_max * tanh(pow(Aaux, ch1));
}
