/*!
 * \file CfluidFlamelet.cpp
 * \brief Main subroutines of CFluidFlamelet class
 * \author D. Mayer, T. Economon, N. Beishuizen, E. Bunschoten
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

#include <limits>
#include <memory>
#include <string>
#include "../../include/fluid/CFluidFlamelet.hpp"
#include "../../../Common/include/containers/CLookUpTable.hpp"
#if defined(HAVE_MLPCPP)
#include "../../../subprojects/MLPCpp/include/CLookUp_ANN.hpp"
#define USE_MLPCPP
#endif

CFluidFlamelet::CFluidFlamelet(CConfig* config, su2double value_pressure_operating) : CFluidModel() {
  rank = SU2_MPI::GetRank();
  datadriven_fluid_options = config->GetDataDrivenParsedOptions();
  flamelet_options = config->GetFlameletParsedOptions();

  Kind_DataDriven_Method = datadriven_fluid_options.interp_algorithm_type;

  /* -- number of auxiliary species transport equations, e.g. 1=CO, 2=NOx  --- */
  n_user_scalars = flamelet_options.n_user_scalars;
  n_control_vars = flamelet_options.n_control_vars;
  n_scalars = flamelet_options.n_scalars;

  if (rank == MASTER_NODE) {
    cout << "Number of scalars:           " << n_scalars << endl;
    cout << "Number of user scalars:      " << n_user_scalars << endl;
    cout << "Number of control variables: " << n_control_vars << endl;
  }
  scalars_vector.resize(n_scalars);
  manifold_inputs.resize(n_control_vars);
  bounds_key.resize(n_control_vars);

  table_scalar_names.resize(n_scalars);
  for (auto iCV = 0u; iCV < n_control_vars; iCV++)
    table_scalar_names[iCV] = flamelet_options.controlling_variable_names[iCV];

  /*--- auxiliary species transport equations---*/
  for (auto i_aux = 0u; i_aux < n_user_scalars; i_aux++) {
    table_scalar_names[n_control_vars + i_aux] = flamelet_options.user_scalar_names[i_aux];
  }

  controlling_variable_names.resize(n_control_vars);
  for (auto iCV = 0u; iCV < n_control_vars; iCV++)
    controlling_variable_names[iCV] = flamelet_options.controlling_variable_names[iCV];

  passive_specie_names.resize(n_user_scalars);
  for (auto i_aux = 0u; i_aux < n_user_scalars; i_aux++)
    passive_specie_names[i_aux] = flamelet_options.user_scalar_names[i_aux];

  switch (Kind_DataDriven_Method) {
    case ENUM_DATADRIVEN_METHOD::LUT:
      if (n_control_vars > 3)
        SU2_MPI::Error("The look-up table supports at most three controlling variables.", CURRENT_FUNCTION);
      if (rank == MASTER_NODE) {
        cout << "*****************************************" << endl;
        cout << "***   initializing the lookup table   ***" << endl;
        cout << "*****************************************" << endl;
      }
      look_up_table = new CLookUpTable(datadriven_fluid_options.datadriven_filenames[0], table_scalar_names[0],
                                       table_scalar_names[1]);
      break;

    default:
      if (rank == MASTER_NODE) {
        cout << "***********************************************" << endl;
        cout << "*** initializing the multi-layer perceptron ***" << endl;
        cout << "***********************************************" << endl;
      }
#ifdef USE_MLPCPP
      lookup_mlp = new MLPToolbox::CLookUp_ANN(datadriven_fluid_options.n_filenames,
                                               datadriven_fluid_options.datadriven_filenames);
      if ((rank == MASTER_NODE)) lookup_mlp->DisplayNetworkInfo();
#else
      SU2_MPI::Error("SU2 was not compiled with MLPCpp enabled (-Denable-mlpcpp=true).", CURRENT_FUNCTION);
#endif
      break;
  }

  Pressure = value_pressure_operating;

  PreprocessLookUp(config);

  if (rank == MASTER_NODE) {
    cout << "Preferential diffusion: " << (preferential_diffusion ? "Enabled" : "Disabled") << endl;
  }
}

unsigned short CFluidFlamelet::BetaIndex(unsigned short i_cv) const {
  if (static_cast<int>(i_cv) == flamelet_options.idx_progvar) return I_BETA_PROGVAR;
  if (static_cast<int>(i_cv) == flamelet_options.idx_enth) return I_BETA_ENTH;
  return I_BETA_MIXFRAC;
}

CFluidFlamelet::~CFluidFlamelet() {
  if (Kind_DataDriven_Method == ENUM_DATADRIVEN_METHOD::LUT) delete look_up_table;
#ifdef USE_MLPCPP
  if (Kind_DataDriven_Method == ENUM_DATADRIVEN_METHOD::MLP) {
    delete iomap_TD;
    delete iomap_Sources;
    delete iomap_LookUp;
    delete iomap_SourcesJacobian;
    delete lookup_mlp;
    if (preferential_diffusion) {
      delete iomap_PD;
      delete iomap_PDJacobian;
      delete iomap_TempJacobian;
    }
    if (flamelet_options.idx_progvar_var >= 0) delete iomap_ProgVarBounds;
  }
#endif
}

void CFluidFlamelet::SetTDState_h(su2double val_enthalpy, const su2double* val_scalars) {
  /*--- For the fluid flamelet model, the enthalpy (and the temperature) are passive scalars.
  val_scalars contains the enthalpy at the index of EnthalpyTot in CONTROLLING_VARIABLE_NAMES.
  Consequently, the energy equation is not solved when the fluid flamelet model is used; instead the energy equation for
  enthalpy is solved in the species flamelet solver, and the enthalpy solution is overwritten in the CIncEulerSolver.
  Likewise, The temperature is retrieved from the look up table. Then, the thermodynamics state is fully determined with
  the val_scalars. This is the reason why enthalpy (or temperature) can be passed in either SetTDSTtate_T or
  SetTDState_h without affecting the solution.---*/
  SetTDState_T(val_enthalpy, val_scalars);
}

void CFluidFlamelet::SetTDState_T(su2double val_temperature, const su2double* val_scalars) {
  for (auto iVar = 0u; iVar < n_scalars; iVar++) scalars_vector[iVar] = val_scalars[iVar];

  /*--- Add all quantities and their names to the look up vectors. ---*/
  EvaluateDataSet(scalars_vector, FLAMELET_LOOKUP_OPS::THERMO, val_vars_TD);

  Enthalpy = scalars_vector[flamelet_options.idx_enth];
  Temperature = val_vars_TD[LOOKUP_TD::TEMPERATURE];
  Cp = val_vars_TD[LOOKUP_TD::HEATCAPACITY];
  Mu = val_vars_TD[LOOKUP_TD::VISCOSITY];
  Kt = val_vars_TD[LOOKUP_TD::CONDUCTIVITY];
  mass_diffusivity = val_vars_TD[LOOKUP_TD::DIFFUSIONCOEFFICIENT];
  switch (density_model) {
    case INC_DENSITYMODEL::FLAMELET:
      Density = val_vars_TD[LOOKUP_TD::MOLARWEIGHT];
      molar_weight = Pressure / (Density * UNIVERSAL_GAS_CONSTANT * Temperature);
      break;
    case INC_DENSITYMODEL::VARIABLE:
      molar_weight = val_vars_TD[LOOKUP_TD::MOLARWEIGHT];
      Density = (molar_weight / 1000) * Pressure / (UNIVERSAL_GAS_CONSTANT * Temperature);
      break;
    default:
      break;
  }
  /*--- Compute Cv from Cp and molar weight of the mixture (ideal gas). ---*/
  Cv = Cp - UNIVERSAL_GAS_CONSTANT / molar_weight;
}

void CFluidFlamelet::PreprocessLookUp(CConfig* config) {
  density_model = config->GetKind_DensityModel();
  /*--- Thermodynamic state variables and names. ---*/
  varnames_TD.resize(LOOKUP_TD::SIZE);
  val_vars_TD.resize(LOOKUP_TD::SIZE);

  /*--- The string in varnames_TD as it appears in the LUT file. ---*/
  varnames_TD[LOOKUP_TD::TEMPERATURE] = "Temperature";
  varnames_TD[LOOKUP_TD::HEATCAPACITY] = "Cp";
  varnames_TD[LOOKUP_TD::VISCOSITY] = "ViscosityDyn";
  varnames_TD[LOOKUP_TD::CONDUCTIVITY] = "Conductivity";
  varnames_TD[LOOKUP_TD::DIFFUSIONCOEFFICIENT] = "DiffusionCoefficient";

  /*--- In case of FLAMELET density model, the density is directly interpolated from the manifold.---*/
  switch (density_model) {
    case INC_DENSITYMODEL::FLAMELET:
      varnames_TD[LOOKUP_TD::MOLARWEIGHT] = "Density";
      break;
    case INC_DENSITYMODEL::VARIABLE:
      varnames_TD[LOOKUP_TD::MOLARWEIGHT] = "MolarWeightMix";
      break;
    default:
      break;
  }
  /*--- Scalar source term variables and names. ---*/
  size_t n_sources = n_control_vars + 2 * n_user_scalars;
  varnames_Sources.resize(n_sources);
  val_vars_Sources.resize(n_sources);
  for (auto iCV = 0u; iCV < n_control_vars; iCV++) varnames_Sources[iCV] = flamelet_options.cv_source_names[iCV];
  /*--- No source term for enthalpy ---*/

  /*--- For the auxiliary equations, we use a positive (production) and a negative (consumption) term:
        S_tot = S_PROD + S_CONS * Y ---*/

  for (size_t i_aux = 0; i_aux < n_user_scalars; i_aux++) {
    /*--- Order of the source terms: S_prod_1, S_cons_1, S_prod_2, S_cons_2, ...---*/
    varnames_Sources[n_control_vars + 2 * i_aux] = flamelet_options.user_source_names[2 * i_aux];
    varnames_Sources[n_control_vars + 2 * i_aux + 1] = flamelet_options.user_source_names[2 * i_aux + 1];
  }

  /*--- Passive look-up terms ---*/
  size_t n_lookups = flamelet_options.n_lookups;
  if (n_lookups == 0) {
    varnames_LookUp.resize(1);
    val_vars_LookUp.resize(1);
    varnames_LookUp[0] = "NULL";
  } else {
    varnames_LookUp.resize(n_lookups);
    val_vars_LookUp.resize(n_lookups);
    for (auto iLookup = 0u; iLookup < n_lookups; iLookup++)
      varnames_LookUp[iLookup] = flamelet_options.lookup_names[iLookup];
  }

  /*--- Preferential diffusion scalars ---*/
  varnames_PD.resize(FLAMELET_PREF_DIFF_SCALARS::N_BETA_TERMS);
  val_vars_PD.resize(FLAMELET_PREF_DIFF_SCALARS::N_BETA_TERMS);

  /*--- Beta scalars of absent controlling variables are not in the manifold. ---*/
  const string suffix_PD = flamelet_options.preferential_diffusion_excess ? "_Excess" : "";
  varnames_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_PROGVAR] = (flamelet_options.idx_progvar >= 0) ? "Beta_ProgVar" + suffix_PD : "NULL";
  varnames_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_ENTH_THERMAL] = "Beta_Enth_Thermal" + suffix_PD;
  varnames_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_ENTH] = "Beta_Enth" + suffix_PD;
  varnames_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_MIXFRAC] = (flamelet_options.idx_mixfrac >= 0) ? "Beta_MixFrac" + suffix_PD : "NULL";

  val_vars_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_PROGVAR] = beta_progvar;
  val_vars_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_ENTH_THERMAL] = beta_enth_thermal;
  val_vars_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_ENTH] = beta_enth;
  val_vars_PD[FLAMELET_PREF_DIFF_SCALARS::I_BETA_MIXFRAC] = beta_mixfrac;

  /*--- The progress variable range normalizes its variance. ---*/
  if (flamelet_options.idx_progvar_var >= 0) {
    varnames_ProgVarBounds = {FLAMELET_PROGVAR_BOUNDS::MIN, FLAMELET_PROGVAR_BOUNDS::MAX};
    val_vars_ProgVarBounds.resize(varnames_ProgVarBounds.size());
  }

  /*--- Sources with this suffix are divided by c*(1-c*), so they vanish at the progress variable bounds. ---*/
  const string reduced_suffix = "_Reduced";
  reduced_sources.resize(n_sources);
  for (auto iVar = 0u; iVar < n_sources; iVar++) {
    const string& name = varnames_Sources[iVar];
    reduced_sources[iVar] = (name.size() > reduced_suffix.size()) &&
                            (name.compare(name.size() - reduced_suffix.size(), reduced_suffix.size(), reduced_suffix) == 0);
    if (reduced_sources[iVar] && varnames_ProgVarBounds.empty())
      SU2_MPI::Error(string("The reduced source ") + name + " requires transport of " + FLAMELET_CV_NAME::PROGVAR_VAR +
                         ", which provides the progress variable range.",
                     CURRENT_FUNCTION);
  }

  preferential_diffusion = flamelet_options.preferential_diffusion;

  if (!preferential_diffusion && flamelet_options.preferential_diffusion)
    SU2_MPI::Error("Preferential diffusion scalars not included in flamelet manifold.", CURRENT_FUNCTION);

  if (Kind_DataDriven_Method == ENUM_DATADRIVEN_METHOD::MLP) {
#ifdef USE_MLPCPP
    iomap_TD = new MLPToolbox::CIOMap(controlling_variable_names, varnames_TD);
    iomap_Sources = new MLPToolbox::CIOMap(controlling_variable_names, varnames_Sources);
    iomap_LookUp = new MLPToolbox::CIOMap(controlling_variable_names, varnames_LookUp);
    lookup_mlp->PairVariableswithMLPs(*iomap_TD);
    lookup_mlp->PairVariableswithMLPs(*iomap_Sources);
    if (n_lookups > 0)
      lookup_mlp->PairVariableswithMLPs(*iomap_LookUp);
    if (preferential_diffusion) {
      iomap_PD = new MLPToolbox::CIOMap(controlling_variable_names, varnames_PD);
      lookup_mlp->PairVariableswithMLPs(*iomap_PD);
    }
    if (!varnames_ProgVarBounds.empty()) {
      iomap_ProgVarBounds = new MLPToolbox::CIOMap(controlling_variable_names, varnames_ProgVarBounds);
      lookup_mlp->PairVariableswithMLPs(*iomap_ProgVarBounds);
    }
    const int i_c = flamelet_options.idx_progvar;
    iomap_SourcesJacobian = new MLPToolbox::CIOMap(controlling_variable_names, varnames_Sources);
    if (i_c >= 0 && !noSource(varnames_Sources[i_c]))
      iomap_SourcesJacobian->AddQueryJacobian(varnames_Sources[i_c], controlling_variable_names[i_c], &source_pv_jac);
    lookup_mlp->PairVariableswithMLPs(*iomap_SourcesJacobian);

    if (preferential_diffusion) {
      /*--- A derivative is queried only where a network has the controlling variable as input, else it is zero. ---*/
      auto has_derivative = [](const MLPToolbox::CIOMap& map, const string& output, const string& input) {
        for (const auto& network : map.GetNetworksInQuery()) {
          const auto network_inputs = network.MLP->GetInputVars();
          const auto network_outputs = network.MLP->GetOutputVars();
          if (find(network_outputs.begin(), network_outputs.end(), output) != network_outputs.end() &&
              find(network_inputs.begin(), network_inputs.end(), input) != network_inputs.end())
            return true;
        }
        return false;
      };

      pd_jac_beta.assign(n_control_vars * n_control_vars, 0.0);
      pd_jac_temperature.assign(n_control_vars, 0.0);
      pd_values_temperature.assign(1, 0.0);
      pd_refs_temperature = {&pd_values_temperature[0]};

      vector<string> beta_names;
      for (auto i_cv = 0u; i_cv < n_control_vars; i_cv++) beta_names.push_back(varnames_PD[BetaIndex(i_cv)]);
      iomap_PDJacobian = new MLPToolbox::CIOMap(controlling_variable_names, varnames_PD);
      iomap_TempJacobian = new MLPToolbox::CIOMap(controlling_variable_names, {varnames_TD[LOOKUP_TD::TEMPERATURE]});
      for (auto j_cv = 0u; j_cv < n_control_vars; j_cv++) {
        for (auto i_cv = 0u; i_cv < n_control_vars; i_cv++) {
          if (has_derivative(*iomap_PD, beta_names[i_cv], controlling_variable_names[j_cv]))
            iomap_PDJacobian->AddQueryJacobian(beta_names[i_cv], controlling_variable_names[j_cv],
                                               &pd_jac_beta[i_cv * n_control_vars + j_cv]);
        }
        if (has_derivative(*iomap_TD, varnames_TD[LOOKUP_TD::TEMPERATURE], controlling_variable_names[j_cv]))
          iomap_TempJacobian->AddQueryJacobian(varnames_TD[LOOKUP_TD::TEMPERATURE], controlling_variable_names[j_cv],
                                               &pd_jac_temperature[j_cv]);
      }
      lookup_mlp->PairVariableswithMLPs(*iomap_PDJacobian);
      lookup_mlp->PairVariableswithMLPs(*iomap_TempJacobian);
    }
#endif
  } else {
    for (auto iVar = 0u; iVar < varnames_TD.size(); iVar++) {
      LUT_idx_TD.push_back(look_up_table->GetIndexOfVar(varnames_TD[iVar]));
    }
    for (auto iVar = 0u; iVar < varnames_Sources.size(); iVar++) {
      unsigned long LUT_idx;
      if (noSource(varnames_Sources[iVar])) {
        LUT_idx = look_up_table->GetNullIndex();
      } else {
        LUT_idx = look_up_table->GetIndexOfVar(varnames_Sources[iVar]);
      }
      LUT_idx_Sources.push_back(LUT_idx);
    }
    for (auto iVar = 0u; iVar < varnames_LookUp.size(); iVar++) {
      unsigned long LUT_idx;
      if (noSource(varnames_LookUp[iVar]))
        LUT_idx = look_up_table->GetNullIndex();
      else
        LUT_idx = look_up_table->GetIndexOfVar(varnames_LookUp[iVar]);
      LUT_idx_LookUp.push_back(LUT_idx);
    }
    if (preferential_diffusion) {
      for (auto iVar = 0u; iVar < varnames_PD.size(); iVar++) {
        LUT_idx_PD.push_back(noSource(varnames_PD[iVar]) ? look_up_table->GetNullIndex()
                                                         : look_up_table->GetIndexOfVar(varnames_PD[iVar]));
      }
    }
    /*--- Difference step of the source Jacobian, a fraction of the progress variable range of the table. ---*/
    if (flamelet_options.idx_progvar >= 0) {
      const auto range = look_up_table->GetRangeCV(flamelet_options.idx_progvar);
      progvar_fd_step = 1e-3 * (range.second - range.first);
    }
    if (!varnames_ProgVarBounds.empty()) {
      if (!look_up_table->CheckForVariables(varnames_ProgVarBounds))
        SU2_MPI::Error(string("Transporting ") + FLAMELET_CV_NAME::PROGVAR_VAR + " requires the variables " +
                           FLAMELET_PROGVAR_BOUNDS::MIN + " and " + FLAMELET_PROGVAR_BOUNDS::MAX + " in the table.",
                       CURRENT_FUNCTION);
      for (const auto& name : varnames_ProgVarBounds) LUT_idx_ProgVarBounds.push_back(look_up_table->GetIndexOfVar(name));
      /*--- When the progress variable is the first table axis, the table edge also bounds it. ---*/
      progvar_range_from_table = (flamelet_options.idx_progvar == 0);
    }
  }
}

su2double CFluidFlamelet::GetScalarVarianceLimit(const su2double* scalars, unsigned short i_var) {
  SetManifoldInputs(scalars);
  if (i_var == flamelet_options.idx_progvar_var) return limit_progvar_var;
  if (i_var == flamelet_options.idx_mixfrac_var) return limit_mixfrac_var;
  return CFluidModel::GetScalarVarianceLimit(scalars, i_var);
}

bool CFluidFlamelet::GetProgressVariableBounds(const su2double* scalars, su2double& c_min, su2double& c_max) {
  if (varnames_ProgVarBounds.empty()) return false;
  SetManifoldInputs(scalars);
  c_min = val_vars_ProgVarBounds[0];
  c_max = val_vars_ProgVarBounds[1];
  return true;
}

su2double CFluidFlamelet::ProgVarSourceJacobian(const vector<su2double>& scalars, su2double source_unscaled) {
  const int i_c = flamelet_options.idx_progvar;

  if (Kind_DataDriven_Method == ENUM_DATADRIVEN_METHOD::MLP) {
    if (!reduced_sources[i_c]) return source_pv_jac;
    /*--- Product rule with the reduction factor c*(1-c*). ---*/
    const su2double c_min = val_vars_ProgVarBounds[0], c_range = val_vars_ProgVarBounds[1] - c_min;
    if (c_range <= 0) return 0.0;
    const su2double c_star = (scalars[i_c] - c_min) / c_range;
    if (c_star <= 0 || c_star >= 1) return 0.0;
    return c_star * (1.0 - c_star) * source_pv_jac + source_unscaled * (1.0 - 2.0 * c_star) / c_range;
  }

  const int idx_var = flamelet_options.idx_progvar_var;
  if (idx_var < 0 && !reduced_sources[i_c]) {
    /*--- Forward difference of the table source, backward at the manifold edge. ---*/
    const su2double delta = 1e-6;
    vector<su2double> inputs(manifold_inputs), sources_shifted(varnames_Sources.size());
    inputs[i_c] += delta;
    if (LookUpManifold(FLAMELET_LOOKUP_OPS::SOURCES, inputs, sources_shifted))
      return (sources_shifted[i_c] - source_unscaled) / delta;
    inputs[i_c] -= 2 * delta;
    if (LookUpManifold(FLAMELET_LOOKUP_OPS::SOURCES, inputs, sources_shifted))
      return (source_unscaled - sources_shifted[i_c]) / delta;
    return 0.0;
  }

  const su2double c = scalars[i_c];
  su2double c_min, c_max;
  su2double c_lo = c - progvar_fd_step, c_hi = c + progvar_fd_step, s_var = 0.0;
  const bool bounded = GetProgressVariableBounds(scalars.data(), c_min, c_max) && (c_max > c_min);
  if (bounded) {
    /*--- Both points lie inside the range, a hundredth of the step away from its ends, at the normalized
     *   variance of the node. ---*/
    const su2double delta = 1e-3 * (c_max - c_min);
    const su2double lower = c_min + 1e-2 * delta, upper = c_max - 1e-2 * delta;
    const su2double c_in = fmin(fmax(c, lower), upper);
    c_lo = fmax(c_in - delta, lower);
    c_hi = fmin(c_in + delta, upper);
    const su2double room = (c - c_min) * (c_max - c);
    if (idx_var >= 0 && room > 0) s_var = fmin(fmax(scalars[idx_var] / room, su2double(0.0)), su2double(1.0));
  }
  const unsigned long extrapolation_state = extrapolation;
  vector<su2double> shifted(scalars), sources_shifted(varnames_Sources.size());
  su2double source_pm[2];
  for (int side = 0; side < 2; side++) {
    shifted[i_c] = (side == 0) ? c_hi : c_lo;
    if (bounded && idx_var >= 0) shifted[idx_var] = s_var * (shifted[i_c] - c_min) * (c_max - shifted[i_c]);
    EvaluateDataSet(shifted, FLAMELET_LOOKUP_OPS::SOURCES, sources_shifted);
    source_pm[side] = fmax(0, sources_shifted[i_c]);
  }
  extrapolation = extrapolation_state;
  return (source_pm[0] - source_pm[1]) / (c_hi - c_lo);
}

bool CFluidFlamelet::SetManifoldInputs(const su2double* scalars) {
  for (auto iCV = 0u; iCV < n_control_vars; iCV++) manifold_inputs[iCV] = scalars[iCV];

  /*--- Variance divided by its upper limit plus an offset that keeps the ratio continuous at the bounds of the mean. ---*/
  auto normalize = [](su2double variance, su2double limit, su2double range) {
    const su2double denominator = limit + 1e-12 * range * range;
    return (denominator > 0) ? fmin(fmax(variance / denominator, su2double(0.0)), su2double(1.0)) : su2double(0.0);
  };

  const int i_zvar = flamelet_options.idx_mixfrac_var;
  if (i_zvar >= 0) {
    const su2double z = scalars[flamelet_options.idx_mixfrac];
    limit_mixfrac_var = fmax(z * (1.0 - z), su2double(0.0));
    manifold_inputs[i_zvar] = normalize(scalars[i_zvar], limit_mixfrac_var, 1.0);
  }

  /*--- Moves the progress variable of the lookup just inside the table edge and below c_max.
   *   The margin keeps the query off the edge, where the point location is ambiguous. ---*/
  const int i_c = flamelet_options.idx_progvar;
  bool outside_edge = false;
  auto clamp_to_table = [&](su2double c_max) {
    su2double edge_min, edge_max;
    const su2double val_CV3 = (n_control_vars > 2) ? manifold_inputs[2] : su2double(0.0);
    if (!look_up_table->GetRangeCV1(manifold_inputs[1], val_CV3, edge_min, edge_max)) return c_max;
    const su2double margin = 1e-10 * (edge_max - edge_min);
    outside_edge = (scalars[i_c] < edge_min) || (scalars[i_c] > edge_max);
    manifold_inputs[i_c] = fmin(fmax(scalars[i_c], edge_min + margin), fmin(edge_max, c_max) - margin);
    return edge_max;
  };

  bool inside{true};
  const int i_cvar = flamelet_options.idx_progvar_var;
  if (i_cvar >= 0) {
    /*--- The range of the progress variable does not depend on its variance. ---*/
    manifold_inputs[i_cvar] = 0.0;
    if (!ProgVarBoundsCached(scalars)) {
      su2double edge_max{0};
      if (progvar_range_from_table) edge_max = clamp_to_table(std::numeric_limits<passivedouble>::max());
      bounds_inside = LookUpManifold(FLAMELET_LOOKUP_OPS::PROGVAR_BOUNDS, manifold_inputs, val_vars_ProgVarBounds);
      if (progvar_range_from_table) val_vars_ProgVarBounds[1] = fmin(val_vars_ProgVarBounds[1], edge_max);
    }
    inside = bounds_inside;
    const su2double c = scalars[i_c];
    limit_progvar_var = fmax((c - val_vars_ProgVarBounds[0]) * (val_vars_ProgVarBounds[1] - c), su2double(0.0));
    manifold_inputs[i_cvar] = normalize(scalars[i_cvar], limit_progvar_var,
                                        val_vars_ProgVarBounds[1] - val_vars_ProgVarBounds[0]);
    if (progvar_range_from_table) clamp_to_table(val_vars_ProgVarBounds[1]);
  }
  /*--- A progress variable beyond the table edge is outside the manifold, although the lookup is clamped. ---*/
  return inside && !outside_edge;
}

bool CFluidFlamelet::ProgVarBoundsCached(const su2double* scalars) {
#ifdef CODI_REVERSE_TYPE
  return false;
#else
  /*--- The range depends on all controlling variables except the progress variable variance. ---*/
  bool same = bounds_cached;
  for (auto iCV = 0u; iCV < n_control_vars; iCV++) {
    if (static_cast<int>(iCV) == flamelet_options.idx_progvar_var) continue;
    same = same && (bounds_key[iCV] == scalars[iCV]);
    bounds_key[iCV] = scalars[iCV];
  }
  bounds_cached = true;
  return same;
#endif
}

void CFluidFlamelet::ScaleReducedSources(const su2double* scalars, vector<su2double>& sources) const {
  if (varnames_ProgVarBounds.empty()) return;
  const su2double c_min = val_vars_ProgVarBounds[0];
  const su2double c_range = val_vars_ProgVarBounds[1] - c_min;
  const su2double c_star =
      (c_range > 0) ? fmin(fmax((scalars[flamelet_options.idx_progvar] - c_min) / c_range, su2double(0.0)), su2double(1.0))
                    : su2double(0.0);
  const su2double factor = c_star * (1.0 - c_star);
  for (auto iVar = 0u; iVar < sources.size(); iVar++)
    if (reduced_sources[iVar]) sources[iVar] *= factor;
}

bool CFluidFlamelet::LookUpManifold(unsigned short lookup_type, const vector<su2double>& inputs,
                                    vector<su2double>& output_refs) {
  vector<unsigned long>* LUT_idx = nullptr;
#ifdef USE_MLPCPP
  MLPToolbox::CIOMap* iomap = nullptr;
#endif
  switch (lookup_type) {
    case FLAMELET_LOOKUP_OPS::THERMO:
      LUT_idx = &LUT_idx_TD;
#ifdef USE_MLPCPP
      iomap = iomap_TD;
#endif
      break;
    case FLAMELET_LOOKUP_OPS::PREFDIF:
      LUT_idx = &LUT_idx_PD;
#ifdef USE_MLPCPP
      iomap = iomap_PD;
#endif
      break;
    case FLAMELET_LOOKUP_OPS::SOURCES:
      LUT_idx = &LUT_idx_Sources;
#ifdef USE_MLPCPP
      iomap = iomap_Sources;
#endif
      break;
    case FLAMELET_LOOKUP_OPS::SOURCES_JACOBIAN:
      LUT_idx = &LUT_idx_Sources;
#ifdef USE_MLPCPP
      iomap = iomap_SourcesJacobian;
#endif
      break;
    case FLAMELET_LOOKUP_OPS::PREFDIF_JACOBIAN:
      LUT_idx = &LUT_idx_PD;
#ifdef USE_MLPCPP
      iomap = iomap_PDJacobian;
#endif
      break;
    case FLAMELET_LOOKUP_OPS::LOOKUP:
      LUT_idx = &LUT_idx_LookUp;
#ifdef USE_MLPCPP
      iomap = iomap_LookUp;
#endif
      break;
    case FLAMELET_LOOKUP_OPS::PROGVAR_BOUNDS:
      LUT_idx = &LUT_idx_ProgVarBounds;
#ifdef USE_MLPCPP
      iomap = iomap_ProgVarBounds;
#endif
      break;
    default:
      SU2_MPI::Error("Unknown manifold look-up operation.", CURRENT_FUNCTION);
  }

  bool inside{true};
  switch (Kind_DataDriven_Method) {
    case ENUM_DATADRIVEN_METHOD::LUT:
      if (output_refs.size() != LUT_idx->size())
        SU2_MPI::Error(string("Output vector size incompatible with manifold lookup operation."), CURRENT_FUNCTION);
      /*--- The table axes follow the order of the controlling variables, the third one is the table level. ---*/
      if (n_control_vars == 3) {
        inside = look_up_table->LookUp_XYZ(*LUT_idx, output_refs, inputs[0], inputs[1], inputs[2]);
      } else {
        inside = look_up_table->LookUp_XY(*LUT_idx, output_refs, inputs[0], inputs[1]);
      }
      break;
    case ENUM_DATADRIVEN_METHOD::MLP: {
#ifdef USE_MLPCPP
      vector<su2double*> refs_vars(output_refs.size());
      for (auto iVar = 0u; iVar < output_refs.size(); iVar++) refs_vars[iVar] = &output_refs[iVar];
      inside = lookup_mlp->Predict(*iomap, inputs, refs_vars);
#endif
      break;
    }
    default:
      break;
  }
  return inside;
}

unsigned long CFluidFlamelet::EvaluateDataSet(const vector<su2double>& input_scalar, unsigned short lookup_type,
                                              vector<su2double>& output_refs) {
  AD::StartPreacc();
  for (auto iVar = 0u; iVar < input_scalar.size(); iVar++) AD::SetPreaccIn(input_scalar[iVar]);

  const bool with_source_jacobian = (lookup_type == FLAMELET_LOOKUP_OPS::SOURCES_JACOBIAN);
  const bool prefdif = (lookup_type == FLAMELET_LOOKUP_OPS::PREFDIF) || (lookup_type == FLAMELET_LOOKUP_OPS::PREFDIF_JACOBIAN);
  const int i_c = flamelet_options.idx_progvar;
  if (with_source_jacobian) source_pv_jac = 0.0;
  if (lookup_type == FLAMELET_LOOKUP_OPS::PREFDIF_JACOBIAN) fill(pd_jac_beta.begin(), pd_jac_beta.end(), su2double(0.0));

  bool inside = SetManifoldInputs(input_scalar.data());
  inside = LookUpManifold(lookup_type, manifold_inputs, output_refs) && inside;

  /*--- Beyond the outer levels of a mixture fraction table, beta_Z - Z keeps its boundary value. ---*/
  if (prefdif && (Kind_DataDriven_Method == ENUM_DATADRIVEN_METHOD::LUT) && (n_control_vars == 3) &&
      (flamelet_options.idx_mixfrac == 2)) {
    const auto limits_z = look_up_table->GetTableLimitsZ();
    const su2double mixfrac = manifold_inputs[2];
    const su2double mixfrac_bound = min(max(mixfrac, limits_z.first), limits_z.second);
    output_refs[FLAMELET_PREF_DIFF_SCALARS::I_BETA_MIXFRAC] += mixfrac - mixfrac_bound;
  }

  const su2double pv_source_unscaled = (with_source_jacobian && i_c >= 0) ? output_refs[i_c] : su2double(0.0);
  if ((lookup_type == FLAMELET_LOOKUP_OPS::SOURCES) || with_source_jacobian)
    ScaleReducedSources(input_scalar.data(), output_refs);

  extrapolation = inside ? 0 : 1;
  for (auto iVar = 0u; iVar < output_refs.size(); iVar++) AD::SetPreaccOut(output_refs[iVar]);
  AD::EndPreacc();

  if (with_source_jacobian && i_c >= 0)
    source_pv_jac = (inside && output_refs[i_c] > 0) ? ProgVarSourceJacobian(input_scalar, pv_source_unscaled) : 0.0;
  return extrapolation;
}

void CFluidFlamelet::EvaluatePrefDiffJacobian(const vector<su2double>& input_scalar, const vector<su2double>& beta,
                                              const passivedouble* step, su2double* dbeta, su2double* dtemperature,
                                              bool* usable) {
  const auto n_cv = n_control_vars;

  if (Kind_DataDriven_Method == ENUM_DATADRIVEN_METHOD::MLP) {
#ifdef USE_MLPCPP
    fill(pd_jac_temperature.begin(), pd_jac_temperature.end(), su2double(0.0));
    const bool inside = SetManifoldInputs(input_scalar.data()) &&
                        lookup_mlp->Predict(*iomap_TempJacobian, manifold_inputs, pd_refs_temperature);
    for (auto j_cv = 0u; j_cv < n_cv; j_cv++) {
      usable[j_cv] = inside;
      dtemperature[j_cv] = pd_jac_temperature[j_cv];
      for (auto i_cv = 0u; i_cv < n_cv; i_cv++) dbeta[i_cv * n_cv + j_cv] = pd_jac_beta[i_cv * n_cv + j_cv];
    }
#endif
    return;
  }

  /*--- Central differences, one-sided where a perturbed state is outside the manifold. ---*/
  const unsigned long extrapolation_state = extrapolation;
  vector<su2double> state(input_scalar), beta_plus(beta.size()), beta_minus(beta.size()), thermo(LOOKUP_TD::SIZE);

  auto evaluate = [&](vector<su2double>& beta_out, su2double& temperature_out) {
    bool inside = EvaluateDataSet(state, FLAMELET_LOOKUP_OPS::PREFDIF, beta_out) == 0;
    inside = (EvaluateDataSet(state, FLAMELET_LOOKUP_OPS::THERMO, thermo) == 0) && inside;
    temperature_out = thermo[LOOKUP_TD::TEMPERATURE];
    return inside;
  };

  for (auto j_cv = 0u; j_cv < n_cv; j_cv++) {
    su2double temperature_plus, temperature_minus;
    state[j_cv] = input_scalar[j_cv] + step[j_cv];
    bool inside_plus = evaluate(beta_plus, temperature_plus);
    state[j_cv] = input_scalar[j_cv] - step[j_cv];
    bool inside_minus = evaluate(beta_minus, temperature_minus);
    state[j_cv] = input_scalar[j_cv];

    su2double span = 2 * step[j_cv];
    if (!inside_plus) {
      beta_plus = beta;
      temperature_plus = Temperature;
      span = step[j_cv];
    }
    if (!inside_minus) {
      beta_minus = beta;
      temperature_minus = Temperature;
      span = step[j_cv];
    }
    usable[j_cv] = inside_plus || inside_minus;
    for (auto i_cv = 0u; i_cv < n_cv; i_cv++)
      dbeta[i_cv * n_cv + j_cv] = (beta_plus[BetaIndex(i_cv)] - beta_minus[BetaIndex(i_cv)]) / span;
    dtemperature[j_cv] = (temperature_plus - temperature_minus) / span;
  }
  extrapolation = extrapolation_state;
}
