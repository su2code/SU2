/*!
 * \file CFluidCantera.hpp
 * \brief  Defines the multicomponent Ideal Gas model for reacting flows.
 * \author T. Economon, Cristopher Morales Ubal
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

#include <memory>
#include <string>
#include <vector>

#include "CFluidModel.hpp"

#ifdef HAVE_CANTERA
namespace Cantera {
class Solution;
class ThermoPhase;
}
#endif


/*!
 * \class CFluidCantera
 * \brief Child class for defining reacting ideal gas mixture model, for the incompressible and compressible solvers.
 * \author: T. Economon, Cristopher Morales Ubal
 */
class CFluidCantera final : public CFluidModel {
 private:
#ifdef HAVE_CANTERA
  const size_t n_species_mixture;           /*!< \brief Number of species in mixture. */
  const su2double Pressure_Thermodynamic; /*!< \brief Constant pressure thermodynamic. */
  const su2double Prandtl_Turb_Number;    /*!< \brief Prandlt turbulent number.*/
  const bool turbulent_conductivity;      /*!< \brief Add the eddy conductivity (incompressible, CONSTANT_PRANDTL_TURB). */
  const su2double Schmidt_Turb_Number;    /*!< \brief Schmidt turbulent number.*/
  const string Transport_Model;           /*!< \brief Transport model used for computing mixture properties*/
  const string Chemical_MechanismFile;    /*!< \brief Chemical reaction mechanism used for in cantera*/
  const string Phase_Name;                /*!< \brief Name of the phase used for in cantera*/
  const bool Combustion;                  /*!< \brief Flag for problems involving combustion.*/
  const su2double Chemistry_Min_Temperature; /*!< \brief Temperature below which the chemistry is skipped. */
  const bool Correction_Velocity;            /*!< \brief The diffusive species fluxes are corrected to sum to zero. */
  const bool Constant_Energy;                /*!< \brief The source Jacobian is at constant internal energy (compressible). */
  const bool Source_Jacobian;                /*!< \brief Compute the species block of the source Jacobian. */

  su2double Heat_Release{0.0};                 /*!< \brief heat release due to combustion */
  double minTemperature{0.0};                  /*!< \brief Lower temperature bound of the Newton iteration. */
  double maxTemperature{0.0};                  /*!< \brief Upper temperature bound of the Newton iteration. */
  const std::shared_ptr<Cantera::Solution> sol;      /*!< \brief Object needed to describe a chemically-reacting solution*/
  std::shared_ptr<Cantera::ThermoPhase> equilibriumPhase; /*!< \brief Phase of only the transported species, for the spark. */
  std::vector<size_t> speciesIndices;          /*!< \brief Mechanism index of each transported species. */
  std::vector<su2double> chemicalSourceTerm;   /*!< \brief Chemical source term of the transported species. */
  std::vector<su2double> chemicalSourceJacobianBlock; /*!< \brief Row-major species block of the source Jacobian. */
  std::vector<double> netProductionRatesDdT;   /*!< \brief Temperature derivative of the net production rates. */
  std::vector<long> transportedIndex;          /*!< \brief Index of each mechanism species among the independent species, -1 if none. */
  std::vector<double> energyDifference;        /*!< \brief Mass enthalpy or internal energy of each independent species minus that of the last. */
  std::vector<su2double> enthalpyFormation;    /*!< \brief Enthalpy of formation of the transported species. */
  const std::vector<double> molarMasses;             /*!< \brief Molar masses of all mechanism species. */
  std::vector<double> massFractions;           /*!< \brief Mass fractions of all mechanism species. */
  std::vector<double> netProductionRates;      /*!< \brief Net production rates of all mechanism species. */
  mutable std::vector<double> massDiffusivity; /*!< \brief Mass diffusivity of all mechanism species. */
  mutable std::vector<double> enthalpiesSpecies;   /*!< \brief Molar enthalpies of all mechanism species. */
  mutable std::vector<double> specificHeatSpecies; /*!< \brief Molar heat capacities of all mechanism species. */
  mutable su2double laminarViscosity{0.0};         /*!< \brief Laminar viscosity at the current state. */
  mutable su2double laminarConductivity{0.0};      /*!< \brief Laminar thermal conductivity at the current state. */
  mutable bool transportValid{false};              /*!< \brief Viscosity and conductivity match the current state. */
  mutable bool diffusivityValid{false};            /*!< \brief Mass diffusivities match the current state. */

  /*!
   * \brief Set enthalpies of formation.
   */
  void SetEnthalpyFormation();

  /*!
   * \brief Compute the full species block of the chemical source Jacobian from the current state.
   */
  void ComputeChemicalSourceJacobianBlock();

  /*!
   * \brief Set species mass fraction array for Cantera.
   * \param[in] val_scalars - Scalar mass fractions.
   */
  void SetMassFractions(const su2double* val_scalars);

  /*!
   * \brief Set the thermodynamic state at the given temperature and the current composition.
   */
  void SetThermoState(double val_temperature);

  /*!
   * \brief Copy the thermodynamic properties and their derivatives at frozen composition from the Cantera state.
   */
  void ReadThermoState();

  /*!
   * \brief Newton iteration on temperature for value(T) = target inside the temperature bounds.
   * \note Without a positive initial temperature, the start is one Newton step from the reference temperature.
   * \return Whether the iteration converged.
   */
  template <class SetState, class Value, class Slope>
  bool SolveTemperature(double target, double& temperature, const SetState& setState, const Value& value,
                        const Slope& slope) const;

  /*!
   * \brief Evaluate viscosity and conductivity of the current state when they are out of date.
   */
  void UpdateTransport() const;

  /*!
   * \brief Evaluate the mass diffusivities of the current state when they are out of date.
   */
  void UpdateDiffusivity() const;
#endif

 public:
  /*!
   * \brief Constructor of the class.
   */
  CFluidCantera(su2double val_operating_pressure, const CConfig* config);

#ifdef HAVE_CANTERA
  /*!
   * \brief Get fluid laminar viscosity.
   */
  inline su2double GetLaminarViscosity() override {
    UpdateTransport();
    return laminarViscosity;
  }

  /*!
   * \brief Get fluid thermal conductivity.
   */
  inline su2double GetThermalConductivity() override {
    UpdateTransport();
    return turbulent_conductivity ? laminarConductivity + Mu_Turb * Cp / Prandtl_Turb_Number : laminarConductivity;
  }

  /*!
   * \brief Get fluid mass diffusivity.
   * \param[in] ivar - index of species.
   */
  inline su2double GetMassDiffusivity(int ivar) override {
    UpdateDiffusivity();
    return massDiffusivity[speciesIndices[ivar]];
  }

  /*!
   * \brief Compute chemical source term, its Jacobian and the heat release from the current state, zero below the
   *        minimum temperature.
   */
  void ComputeChemicalSourceTerm() override;

  /*!
   * \brief Get Chemical source term species.
   * \param[in] ivar - index of species.
   */
  inline su2double GetChemicalSourceTerm(int ivar) override { return chemicalSourceTerm[ivar]; }

  /*!
   * \brief Get the row-major block of derivatives of the independent species sources with respect to their
   *        density-weighted mass fractions, at constant density and enthalpy (internal energy if compressible).
   */
  inline const su2double* GetChemicalSourceJacobianBlock() const override {
    return Source_Jacobian ? chemicalSourceJacobianBlock.data() : nullptr;
  }

  /*!
   * \brief Get Heat release due to combustion.
   */
  inline su2double GetHeatRelease() override { return Heat_Release; }

  /*!
   * \brief Get enthalpy diffusivity terms.
   */
  void GetEnthalpyDiffusivity(su2double* enthalpy_diffusions) const override;

  /*!
   * \brief Get gradient enthalpy diffusivity terms.
   */
  void GetGradEnthalpyDiffusivity(su2double* grad_enthalpy_diffusions) const override;

  /*!
   * \brief Set the Dimensionless State using Temperature.
   * \param[in] val_temperature - Temperature value at the point.
   * \param[in] val_scalars - Scalar mass fractions.
   */
  void SetTDState_T(su2double val_temperature, const su2double* val_scalars) override;

  /*!
   * \brief Set the state from enthalpy, starting the temperature iteration from the reference temperature.
   * \note A failed iteration is not reported, use SolveTDState_h where that matters.
   * \param[in] val_enthalpy - Enthalpy value at the point.
   * \param[in] val_scalars - Scalar mass fractions.
   */
  void SetTDState_h(su2double val_enthalpy, const su2double* val_scalars) override;

  /*!
   * \brief Set the state from enthalpy by Newton iteration on temperature.
   * \param[in] val_enthalpy - Enthalpy value at the point.
   * \param[in] val_temperature_guess - Start of the iteration, <= 0 to start from the reference temperature.
   * \param[in] val_scalars - Scalar mass fractions.
   * \return True if the iteration converged inside the range of the thermodynamic data.
   */
  bool SolveTDState_h(su2double val_enthalpy, su2double val_temperature_guess,
                      const su2double* val_scalars) override;

  /*!
   * \brief Set the mixture composition used by the state evaluations without scalar arguments.
   * \param[in] val_scalars - Scalar mass fractions.
   */
  void SetComposition(const su2double* val_scalars) override;

  /*!
   * \brief Set the state from density and internal energy, starting the temperature iteration from the reference.
   */
  inline void SetTDState_rhoe(su2double rho, su2double e) override { SolveTDState_rhoe(rho, e, 0.0); }

  /*!
   * \brief Set the state from density and internal energy by Newton iteration on temperature.
   * \return True if the iteration converged inside the range of the thermodynamic data.
   */
  bool SolveTDState_rhoe(su2double rho, su2double e, su2double val_temperature_guess) override;

  /*!
   * \brief Set the state from pressure and temperature.
   */
  void SetTDState_PT(su2double P, su2double T) override;

  /*!
   * \brief Set the state from pressure and density.
   */
  void SetTDState_Prho(su2double P, su2double rho) override;

  /*!
   * \brief Set the state from pressure and density.
   */
  inline void SetEnergy_Prho(su2double P, su2double rho) override { SetTDState_Prho(P, rho); }

  /*!
   * \brief Set the state from density and temperature.
   */
  void SetTDState_rhoT(su2double rho, su2double T) override;

  /*!
   * \brief Set the state from enthalpy and entropy, with the ideal gas pressure dependence of the entropy.
   */
  void SetTDState_hs(su2double h, su2double s) override;

  /*!
   * \brief Set the state from pressure and entropy.
   */
  void SetTDState_Ps(su2double P, su2double s) override;

  /*!
   * \brief Set the equilibrium state of the transported species at constant enthalpy and pressure.
   * \param[in] val_enthalpy - Enthalpy value at the point.
   * \param[in,out] val_scalars - Scalar mass fractions, replaced by those of the equilibrium state.
   * \return True if the equilibrium and its temperature converged.
   */
  bool SetTDState_Equilibrium_h(su2double val_enthalpy, su2double* val_scalars) override;
#endif
};
