/*!
 * \file CSpeciesFlameletVariable.cpp
 * \brief Definition of the variable fields for the flamelet class.
 * \author D. Mayer, T. Economon, N. Beishuizen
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

#include "../../include/variables/CSpeciesFlameletVariable.hpp"

CSpeciesFlameletVariable::CSpeciesFlameletVariable(const su2double* species_inf, unsigned long npoint,
                                                   unsigned long ndim, unsigned long nvar, const CConfig* config)
    : CSpeciesVariable(species_inf, npoint, ndim, nvar, config) {
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++)
    for (unsigned long iVar = 0; iVar < nVar; iVar++) Solution(iPoint, iVar) = species_inf[iVar];

  Solution_Old = Solution;

  /*--- Allocate and initialize solution for the dual time strategy ---*/
  bool dual_time = ((config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_1ST) ||
                    (config->GetTime_Marching() == TIME_MARCHING::DT_STEPPING_2ND));

  if (dual_time) {
    Solution_time_n = Solution;
    Solution_time_n1 = Solution;
  }

  /*--- Allocate residual structures ---*/

  Res_TruncError.resize(nPoint, nVar) = su2double(0.0);

  /* Allocate space for the source and scalars for visualization */
  const auto& flamelet_config_options = config->GetFlameletParsedOptions();
  source_scalar.resize(nPoint, flamelet_config_options.n_scalars) = su2double(0.0);
  lookup_scalar.resize(nPoint, flamelet_config_options.n_lookups) = su2double(0.0);
  table_misses.resize(nPoint) = 0;
  source_cons_jac.resize(nPoint, flamelet_config_options.n_user_scalars) = su2double(0.0);

  const bool implicit = (config->GetKind_TimeIntScheme_Species() == EULER_IMPLICIT);
  if (implicit) SpeciesSourceJacobian.resize(nPoint, nVar) = su2double(0.0);

  if (flamelet_config_options.preferential_diffusion) {
    nAuxVar = FLAMELET_PREF_DIFF_SCALARS::N_BETA_TERMS;
    AuxVar.resize(nPoint, FLAMELET_PREF_DIFF_SCALARS::N_BETA_TERMS) = su2double(0.0);
    Grad_AuxVar.resize(nPoint, FLAMELET_PREF_DIFF_SCALARS::N_BETA_TERMS, nDim, 0.0);
    if (implicit) {
      const auto n_cv = flamelet_config_options.n_control_vars;
      PrefDiffJacobian.resize(nPoint, static_cast<unsigned long>(n_cv) * n_cv + n_cv) = su2double(0.0);
      /*--- Identity beta block, the value used where no derivative is available. ---*/
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++)
        for (auto i_cv = 0u; i_cv < n_cv; i_cv++) PrefDiffJacobian(iPoint, i_cv * n_cv + i_cv) = 1.0;
    }
  }
}
