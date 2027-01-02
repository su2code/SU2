/*!
 * \file CTurbSSTVariable.cpp
 * \brief Definition of the solution fields.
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


#include "../../include/variables/CTurbSSTVariable.hpp"
#include "../../include/numerics/turbulent/turb_geko.hpp"


CTurbSSTVariable::CTurbSSTVariable(su2double kine, su2double omega, su2double mut, unsigned long npoint, unsigned long ndim, unsigned long nvar, const su2double* constants, CConfig *config)
  : CTurbVariable(npoint, ndim, nvar, config) {

  sstParsedOptions = config->GetSSTParsedOptions();

  for(unsigned long iPoint=0; iPoint<nPoint; ++iPoint)
  {
    Solution(iPoint,0) = kine;
    Solution(iPoint,1) = omega;
  }

  Solution_Old = Solution;

  sigma_om2 = constants[3];
  beta_star = constants[6];
  prod_lim_const = constants[10];

  F1.resize(nPoint) = su2double(1.0);
  F2.resize(nPoint) = su2double(0.0);
  CDkw.resize(nPoint) = su2double(0.0);
  if (sstParsedOptions.geko) GEKOFunc.resize(nPoint, GEKO::N_FUNCTIONS) = su2double(1.0);

  muT.resize(nPoint) = mut;
}

void CTurbSSTVariable::SetBlendingFunc(unsigned long iPoint, su2double val_viscosity,
                                       su2double val_dist, su2double val_density, TURB_TRANS_MODEL trans_model) {
  su2double arg2, arg2A, arg2B, arg1;

  AD::StartPreacc();
  AD::SetPreaccIn(val_viscosity);  AD::SetPreaccIn(val_dist);
  AD::SetPreaccIn(val_density);
  AD::SetPreaccIn(Solution[iPoint], nVar);
  AD::SetPreaccIn(Gradient[iPoint], nVar, nDim);

  /*--- Cross diffusion ---*/

  CDkw(iPoint) = 0.0;
  for (unsigned long iDim = 0; iDim < nDim; iDim++)
    CDkw(iPoint) += Gradient(iPoint,0,iDim)*Gradient(iPoint,1,iDim);
  CDkw(iPoint) *= 2.0*val_density*sigma_om2/Solution(iPoint,1);
  CDkw(iPoint) = max(CDkw(iPoint), pow(10.0, -prod_lim_const));

  /*--- F1 ---*/

  arg2A = sqrt(Solution(iPoint,0))/(beta_star*Solution(iPoint,1)*val_dist+EPS*EPS);
  arg2B = 500.0*val_viscosity / (val_density*val_dist*val_dist*Solution(iPoint,1)+EPS*EPS);
  arg2 = max(arg2A, arg2B);
  arg1 = min(arg2, 4.0*val_density*sigma_om2*Solution(iPoint,0) / (CDkw(iPoint)*val_dist*val_dist+EPS*EPS));
  F1(iPoint) = tanh(pow(arg1, 4.0));

  /*--- F2 ---*/

  arg2 = max(2.0*arg2A, arg2B);
  F2(iPoint) = tanh(pow(arg2, 2.0));

  /*--- LM model for F1 ---*/
  if (trans_model == TURB_TRANS_MODEL::LM) {
    su2double Ry = val_density*val_dist*sqrt(Solution(iPoint,0))/val_viscosity;
    su2double F3 = exp(-pow(Ry/120.0, 8.0));
    F1(iPoint) = max(F1(iPoint), F3);
  }

  AD::SetPreaccOut(F1(iPoint)); AD::SetPreaccOut(F2(iPoint)); AD::SetPreaccOut(CDkw(iPoint));
  AD::EndPreacc();

}

void CTurbSSTVariable::SetGEKOFunctions(unsigned long iPoint, su2double val_viscosity, su2double val_dist,
                                        su2double val_density, su2double val_strainMag, su2double val_vorticityMag) {
  const su2double Csep = sstParsedOptions.gekoCsep;
  const su2double Cnw = sstParsedOptions.gekoCnw;
  const su2double Cmix = sstParsedOptions.gekoCmix;
  const su2double Cjet = sstParsedOptions.gekoCjet;

  AD::StartPreacc();
  AD::SetPreaccIn(val_viscosity);  AD::SetPreaccIn(val_dist);
  AD::SetPreaccIn(val_density);
  AD::SetPreaccIn(val_strainMag);  AD::SetPreaccIn(val_vorticityMag);
  AD::SetPreaccIn(Solution[iPoint], nVar);
  AD::SetPreaccIn(Gradient[iPoint], nVar, nDim);

  const su2double k = Solution(iPoint, 0);
  const su2double omega = Solution(iPoint, 1);
  const su2double nu = val_viscosity / val_density;

  /*--- Shielding function, MM: Eq. A8. Beyond xBlend = 10 it is 1 to machine precision. ---*/
  const su2double kTilde = max(k, GEKO::CFbLam * nu * omega);
  const su2double xBlend = GEKO::CFbTurb * sqrt(kTilde) / (GEKO::Cmu * omega * val_dist + EPS * EPS);
  const su2double FBlend = tanh(pow(min(xBlend, su2double(10.0)), 4));

  /*--- Separation function, MM: Eqs. A9-A10. ---*/
  const su2double yTildePlus = k / (omega * GEKO::kappa * nu);
  const su2double fD = 1.0 / (1.0 + pow(yTildePlus / GEKO::Aplus, 2));
  const su2double FSep = 1.0 + fD * GEKO::Psi(Csep) * FBlend;

  /*--- Jet function, MM: Eq. A14. ---*/
  const su2double Soo = min(min(val_strainMag, val_vorticityMag), omega) / (0.3 * omega);
  const su2double xJet = 4.0 * ((Soo - 0.9) / 0.15 - 0.5);
  const su2double FJet = 0.5 * (1.0 + tanh(xJet));

  /*--- Mixing function, MM: Eq. A13. ---*/
  const su2double FMix = FSep + (Cmix + 0.13 * Cjet * (FJet - 1.0)) * (1.0 - FBlend);

  /*--- Cross diffusion and its near-wall function, MM: Eqs. A6, A11, A12. ---*/
  su2double gradKgradW = 0.0;
  for (unsigned long iDim = 0; iDim < nDim; iDim++)
    gradKgradW += Gradient(iPoint, 0, iDim) * Gradient(iPoint, 1, iDim);
  const su2double CD = 2.0 * val_density * GEKO::DiffusionOmega(FBlend, Csep) * gradKgradW / omega;

  const su2double Destr = GEKO::Comega2 * FMix * val_density * omega * omega;
  /*--- F_Lim is 1 for negative cross diffusion, unless the limiter on its magnitude is requested. ---*/
  const su2double FLim = sstParsedOptions.gekoLimitCrossDiff ? su2double(Destr / max(Destr, 2.0 * fabs(CD))) : su2double(1.0);
  const su2double FNw = (CD > 0.0) ? su2double(1.0) : su2double((Cnw - (GEKO::Cc1 + GEKO::Cc2 * Cnw) * fD) * FLim);

  F1(iPoint) = FBlend;
  CDkw(iPoint) = CD;
  GEKOFunc(iPoint, GEKO::F_SEP) = FSep;
  GEKOFunc(iPoint, GEKO::F_JET) = FJet;
  GEKOFunc(iPoint, GEKO::F_MIX) = FMix;
  GEKOFunc(iPoint, GEKO::F_NW) = FNw;

  AD::SetPreaccOut(F1(iPoint)); AD::SetPreaccOut(CDkw(iPoint));
  AD::SetPreaccOut(GEKOFunc[iPoint], GEKO::F_NW + 1);
  AD::EndPreacc();
}
