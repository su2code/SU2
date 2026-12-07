/*!
 * \file CSpeciesVariable.hpp
 * \brief Base class for defining the variables of the species transport model.
 * \author T. Kattmann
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

#include "CScalarVariable.hpp"

/*!
 * \class CSpeciesVariable
 * \brief Base class for defining the variables of the species transport.
 */
class CSpeciesVariable : public CScalarVariable {
 protected:
  MatrixType Diffusivity; /*!< \brief Matrix (nPoint,nVar) of mass diffusivities for scalar transport. */
  MatrixType SpeciesSourceTerm; /*!< \brief Matrix (nPoint, nVar) of chemical source terms for species transport*/
  MatrixType SpeciesSourceJacobian; /*!< \brief Matrix (nPoint, nVar) of the diagonal chemical source Jacobian. */
  VectorType HeatRelease; /*!< \brief Vector of heat release due to combustion for species transport*/
  MatrixType PrefDiffJacobian; /*!< \brief Matrix (nPoint, nCV*nCV + nCV): row-major d(beta_i - phi_i)/d(phi_j), then dT/d(phi_j). */

 public:
  static constexpr size_t MAXNVAR = MAX_TRANSPORTED_SPECIES; /*!< \brief Max number of variables for static arrays. */

  /*!
   * \brief Derivatives of the preferential diffusion states to the controlling variables, row-major per point.
   */
  inline const MatrixType& GetPrefDiffJacobian() const { return PrefDiffJacobian; }

  /*!
   * \brief Set one derivative: entry iCV*nCV + jCV of the beta block, or nCV*nCV + jCV for temperature.
   */
  inline void SetPrefDiffJacobian(unsigned long iPoint, unsigned long iEntry, su2double val) {
    PrefDiffJacobian(iPoint, iEntry) = val;
  }

  /*!
   * \brief Constructor of the class.
   * \param[in] species_inf - species variable values (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSpeciesVariable(const su2double* species_inf, unsigned long npoint, unsigned long ndim, unsigned long nvar,
                   const CConfig* config);

  /*!
   * \brief Set the value of the mass diffusivity
   * \param[in] val_diffusivity - the mass diffusivity.
   * \param[in] val_ivar        - eqn. index to the mass diffusivity.
   */
  inline void SetDiffusivity(unsigned long iPoint, su2double val_diffusivity, unsigned short val_ivar) {
    Diffusivity(iPoint, val_ivar) = val_diffusivity;
  }

  /*!
   * \brief Get the value of the mass diffusivity
   * \param[in] val_ivar - eqn. index to the mass diffusivity.
   * \return Value of the mass diffusivity
   */
  inline su2double GetDiffusivity(unsigned long iPoint, unsigned short val_ivar) const {
    return Diffusivity(iPoint, val_ivar);
  }

  /*!
   * \brief Get the value of the mass diffusivities
   * \return Pointer to the mass diffusivities
   */
  inline const su2double* GetDiffusivity(unsigned long iPoint) const { return Diffusivity[iPoint]; }

  /*!
   * \brief Set the value of the chemical source term for species transport
   * \param[in] val_sourceTerm - the chemical source term.
   * \param[in] val_ivar        - eqn. index to the chemical source term.
   */
  inline void SetChemicalSourceTerm(unsigned long iPoint, su2double val_sourceTerm, unsigned short val_ivar) {
    SpeciesSourceTerm(iPoint, val_ivar) = val_sourceTerm;
  }

  /*!
   * \brief Get the value of the chemical source term for species transport
   * \param[in] val_ivar - eqn. index to the chemical source term.
   * \return Value of the chemical source term.
   */
  inline su2double GetChemicalSourceTerm(unsigned long iPoint, unsigned short val_ivar) const {
    return SpeciesSourceTerm(iPoint, val_ivar);
  }

  /*!
   * \brief Get the value of the chemical source term for species transport
   * \return Pointer to the chemical source term
   */
  inline const su2double* GetChemicalSourceTerm(unsigned long iPoint) const { return SpeciesSourceTerm[iPoint]; }

  /*!
   * \brief Set the derivative of the chemical source term of a species with respect to its own mass fraction.
   * \param[in] val_jacobian - the derivative.
   * \param[in] val_ivar - species index.
   */
  inline void SetChemicalSourceJacobian(unsigned long iPoint, su2double val_jacobian, unsigned short val_ivar) {
    SpeciesSourceJacobian(iPoint, val_ivar) = val_jacobian;
  }

  /*!
   * \brief Get the diagonal chemical source Jacobian of a point.
   * \return Pointer to the derivatives of the species source terms with respect to their own mass fractions.
   */
  inline const su2double* GetChemicalSourceJacobian(unsigned long iPoint) const { return SpeciesSourceJacobian[iPoint]; }

  /*!
   * \brief Get heat release due to combustion
   * \param[in] iPoint - Point index.
   * \return Value of the heat release due to combustion.
   */
  inline su2double GetHeatRelease(unsigned long iPoint) const { return HeatRelease(iPoint); }

  /*!
   * \brief Set heat release due to combustion.
   * \param[in] iPoint - Point index.
   */
  inline void SetHeatRelease(unsigned long iPoint, su2double val_heatRelease) { HeatRelease(iPoint) = val_heatRelease; }

  /*!
   * \brief Get the mass diffusivity container, for a per-species gather by point and equation.
   */
  inline const MatrixType& GetDiffusivity() const { return Diffusivity; }
};
