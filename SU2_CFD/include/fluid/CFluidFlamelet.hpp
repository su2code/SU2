/*!
 * \file CFluidFlamelet.hpp
 * \brief  Defines the flamelet fluid model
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

#pragma once

#include "../../../Common/include/containers/CLookUpTable.hpp"
#if defined(HAVE_MLPCPP)
#define MLP_CUSTOM_TYPE su2double
#include "../../../subprojects/MLPCpp/include/CLookUp_ANN.hpp"
#define USE_MLPCPP
#endif
#include "CFluidModel.hpp"

class CFluidFlamelet final : public CFluidModel {
 private:
  DataDrivenFluid_ParsedOptions datadriven_fluid_options;
  FluidFlamelet_ParsedOptions flamelet_options;

  ENUM_DATADRIVEN_METHOD Kind_DataDriven_Method =
      ENUM_DATADRIVEN_METHOD::LUT; /*!< \brief Interpolation method for data set evaluation. */

  enum LOOKUP_TD { TEMPERATURE, HEATCAPACITY, VISCOSITY, CONDUCTIVITY, DIFFUSIONCOEFFICIENT, MOLARWEIGHT, SIZE };

  su2double beta_progvar, beta_enth_thermal, beta_enth, beta_mixfrac;
  int rank;

  bool preferential_diffusion = false; /*!< \brief use preferential diffusion physics. */

  unsigned short n_scalars, n_lookups, n_user_scalars, /*!< \brief number of passive reactant species. */
      n_control_vars;                                  /*!< \brief number of controlling variables. */

  unsigned long extrapolation;

  INC_DENSITYMODEL density_model;
  vector<string> controlling_variable_names, passive_specie_names;
  vector<string> table_scalar_names; /*!< \brief vector to store names of scalar variables.   */

  su2double mass_diffusivity, /*!< \brief local mass diffusivity of the mixture */
      molar_weight;           /*!< \brief local molar weight of the mixture */

  CLookUpTable* look_up_table;

  vector<unsigned long> LUT_idx_TD,
                        LUT_idx_Sources,
                        LUT_idx_LookUp,
                        LUT_idx_PD,
                        LUT_idx_ProgVarBounds;

  vector<su2double> manifold_inputs; /*!< \brief Controlling variables with the variances normalized. */
  su2double limit_progvar_var = 0,   /*!< \brief Upper limit of the progress variable variance. */
      limit_mixfrac_var = 0;         /*!< \brief Upper limit of the mixture fraction variance. */
  bool progvar_range_from_table = false; /*!< \brief Bound the progress variable by the edge of the table. */
  su2double progvar_fd_step = 0; /*!< \brief Difference step of the progress variable source Jacobian of the table. */
  vector<su2double> bounds_key;  /*!< \brief Controlling variables of the last progress variable range lookup. */
  bool bounds_cached = false;    /*!< \brief Whether bounds_key and val_vars_ProgVarBounds hold a lookup. */
  bool bounds_inside = true;     /*!< \brief Whether the last progress variable range lookup was inside. */

  /*!
   * \brief Whether the progress variable range of the last lookup applies to these scalars, which become the key.
   * \note Always false for reverse mode AD, where a stored value would not be part of the recorded preaccumulation.
   */
  bool ProgVarBoundsCached(const su2double* scalars);

  /*--- Class variables for the multi-layer perceptron method ---*/
#ifdef USE_MLPCPP
  size_t n_betas;
  MLPToolbox::CLookUp_ANN* lookup_mlp; /*!< \brief Multi-layer perceptron collection. */
  MLPToolbox::CIOMap* iomap_TD;        /*!< \brief Input-output map for thermochemical properties. */
  MLPToolbox::CIOMap* iomap_PD;        /*!< \brief Input-output map for the preferential diffusion scalars. */
  MLPToolbox::CIOMap* iomap_Sources;   /*!< \brief Input-output map for species source terms. */
  MLPToolbox::CIOMap* iomap_LookUp;    /*!< \brief Input-output map for passive look-up terms. */
  MLPToolbox::CIOMap* iomap_ProgVarBounds; /*!< \brief Input-output map for the progress variable range. */
  MLPToolbox::CIOMap* iomap_SourcesJacobian; /*!< \brief Map for source terms and the progress variable source Jacobian. */
  MLPToolbox::CIOMap* iomap_PDJacobian;      /*!< \brief Map for preferential diffusion scalars and their Jacobian. */
  MLPToolbox::CIOMap* iomap_TempJacobian;    /*!< \brief Map for the temperature and its Jacobian. */
#endif

  vector<su2double> scalars_vector;

  vector<string> varnames_TD, /*!< \brief Lookup names for thermodynamic state variables. */
      varnames_Sources,       /*!< \brief Lookup names for source terms. */
      varnames_LookUp,        /*!< \brief Lookup names for passive look-up terms. */
      varnames_PD,            /*!< \brief Lookup names for preferential diffusion scalars. */
      varnames_ProgVarBounds; /*!< \brief Lookup names for the minimum and maximum progress variable. */

  vector<su2double> val_vars_TD, /*!< \brief References to thermodynamic state variables. */
      val_vars_Sources,          /*!< \brief References to source terms. */
      val_vars_LookUp,           /*!< \brief References passive look-up terms. */
      val_vars_PD,               /*!< \brief References to preferential diffusion scalars. */
      val_vars_ProgVarBounds;    /*!< \brief References to the minimum and maximum progress variable. */

  su2double source_pv_jac = 0.0; /*!< \brief Derivative of the progress variable source to the progress variable. */

  vector<su2double> pd_jac_beta, /*!< \brief Row-major d(beta_i)/d(phi_j) of the MLP, zero where unsupported. */
      pd_jac_temperature,        /*!< \brief dT/d(phi_j) of the MLP, zero where unsupported. */
      pd_values_temperature;     /*!< \brief Temperature returned alongside the MLP Jacobian. */
  vector<su2double*> pd_refs_temperature; /*!< \brief Reference to the temperature value above. */

  void PreprocessLookUp(CConfig* config);

  /*!
   * \brief Interpolate the manifold, without normalizing the inputs.
   * \param[in] lookup_type - Look-up operation to be performed (FLAMELET_LOOKUP_OPS).
   * \param[in] inputs - Manifold inputs in the order of the controlling variables.
   * \param[out] output_refs - Interpolated output variables.
   * \returns Whether the query is inside the manifold.
   */
  bool LookUpManifold(unsigned short lookup_type, const vector<su2double>& inputs, vector<su2double>& output_refs);

  /*!
   * \brief Set manifold_inputs to the controlling variables, each variance divided by its upper limit.
   * \param[in] scalars - Transported scalars.
   * \returns Whether the look-up of the progress variable range is inside the manifold.
   */
  bool SetManifoldInputs(const su2double* scalars);

  /*!
   * \brief Multiply the reduced sources by c*(1-c*), with c* the progress variable scaled to [0,1] by its range.
   * \param[in] scalars - Transported scalars, after SetManifoldInputs.
   * \param[in,out] sources - Source terms of the manifold.
   */
  void ScaleReducedSources(const su2double* scalars, vector<su2double>& sources) const;

  vector<bool> reduced_sources; /*!< \brief Whether a source is given divided by c*(1-c*). */

  /*!
   * \brief Derivative of the progress variable source at constant normalized variance, zero where it is clipped.
   * \note For the implicit diagonal only. Analytic for the MLP method, with the product rule for a reduced source.
   *       For the table, a forward difference of the table source, or with a variance or a reduced source a
   *       difference inside the progress variable range.
   * \param[in] scalars - Transported scalars.
   * \param[in] source_unscaled - Progress variable source before the reduction factor.
   */
  su2double ProgVarSourceJacobian(const vector<su2double>& scalars, su2double source_unscaled);

  /*!
   * \brief Index of the preferential diffusion scalar belonging to a controlling variable.
   */
  unsigned short BetaIndex(unsigned short i_cv) const;

  /*! \brief
   * Returns true if the string is null or zero (ignores case).
   */
  inline bool noSource(const std::string& name_var) const {
    if (name_var.compare("NULL") == 0 || name_var.compare("Null") == 0 || name_var.compare("null") == 0 ||
        name_var.compare("ZERO") == 0 || name_var.compare("Zero") == 0 || name_var.compare("zero") == 0) {
      return true;
    } else {
      return false;
    }
  }
 public:
  CFluidFlamelet(CConfig* config, su2double value_pressure_operating);

  ~CFluidFlamelet();

  /*!
   * \brief Set the thermodynamic state.
   * \param[in] val_temperature - temperature
   * \param[in] val_scalars - pointer to species mass fractions
   */
  void SetTDState_T(su2double val_temperature, const su2double* val_scalars = nullptr) override;

  /*!
   * \brief Set the thermodynamic state.
   * \param[in] val_enthalpy - enthalpy
   * \param[in] val_scalars - pointer to species mass fractions
   */
  void SetTDState_h(su2double val_enthalpy, const su2double* val_scalars = nullptr) override;

  /*!
   * \brief Evaluate data-set for flamelet simulations.
   * \param[in] input_scalar - controlling variables used to interpolate manifold.
   * \param[in] lookup_type - look-up operation to be performed (FLAMELET_LOOKUP_OPS)
   * \param[in] output_refs - output variables where interpolated results are stored.
   * \param[out] Extrapolation - query data is within manifold bounds (0) or out of bounds (1).
   */
  unsigned long EvaluateDataSet(const vector<su2double>& input_scalar, unsigned short lookup_type,
                                       vector<su2double>& output_refs);

  /*!
   * \brief Largest value a scalar variance can take, (mean - min)(max - mean) for its mean.
   * \param[in] scalars - Transported scalars.
   * \param[in] i_var - Index of the variance.
   * \returns Upper limit of the variance.
   */
  su2double GetScalarVarianceLimit(const su2double* scalars, unsigned short i_var) override;

  /*!
   * \brief Minimum and maximum progress variable at the state of the transported scalars.
   * \returns Whether the manifold provides the progress variable range.
   */
  bool GetProgressVariableBounds(const su2double* scalars, su2double& c_min, su2double& c_max) override;

  /*!
   * \brief Derivatives of the preferential diffusion scalars and of the temperature to the controlling variables.
   * \note The thermodynamic state must be set for input_scalar. For MLP, dbeta is taken from the preceding
   *       EvaluateDataSet with PREFDIF_JACOBIAN at input_scalar. Central differences for LUT.
   * \param[in] input_scalar - controlling variables used to interpolate manifold.
   * \param[in] beta - preferential diffusion scalars at input_scalar.
   * \param[in] step - finite difference step per controlling variable.
   * \param[out] dbeta - row-major d(beta_i)/d(phi_j), with beta_i the scalar of controlling variable i.
   * \param[out] dtemperature - dT/d(phi_j).
   * \param[out] usable - whether column j holds a derivative, false at the edge of the manifold.
   */
  void EvaluatePrefDiffJacobian(const vector<su2double>& input_scalar, const vector<su2double>& beta,
                                const passivedouble* step, su2double* dbeta, su2double* dtemperature, bool* usable);

  /*!
   * \brief Derivative of the progress variable source with respect to the progress variable.
   * \note Set by EvaluateDataSet with SOURCES_JACOBIAN, zero where the source is not positive.
   */
  inline su2double GetChemicalSourceJacobian(int iVar) override {
    return (iVar == flamelet_options.idx_progvar) ? source_pv_jac : 0.0;
  }

  /*!
   * \brief Check for out-of-bounds condition for data set interpolation.
   * \return - within bounds (0) or out of bounds (1).
   */
  unsigned long GetExtrapolation() const override { return extrapolation; }

  /*!
   * \brief Get the mass diffusivity of the species.
   * \param[in] iVar - index to the species
   * \param[out] mass_diffusivity - value of the mass diffusivity
   */
  inline su2double GetMassDiffusivity(int iVar) override { return mass_diffusivity; }

  /*!
   * \brief Get the thermal conductivity of the species.
   * \param[in] iVar - index to the species
   * \param[out] Kt - value of the thermal conductivity
   */
  inline su2double GetThermalConductivity() override { return Kt; }

  /*!
   * \brief Get the laminar viscosity of the species.
   * \param[in] iVar - index to the species
   * \param[out] Mu - value of the laminar viscosity
   */
  inline su2double GetLaminarViscosity() override { return Mu; }

  /*!
   * \brief Preferential diffusion as relevant phenomenon in flamelet simulations.
   * \return Inclusion of preferential diffusion model.
   */
  inline bool GetPreferentialDiffusion() const override { return preferential_diffusion; }
};
