/*!
 * \file CIncIdealGasNASA.hpp
 * \brief Defines the ideal gas with NASA 9-coefficient polynomial model.
 * \author E. L. Gevard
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

#include "CFluidModel.hpp"

using namespace std;

/*!
 * \class CIncIdealGasNASA
 * \brief Child class for defining the ideal gas with NASA 9-coefficient polynomial model (https://ntrs.nasa.gov/citations/20020085330)
 * \author: E. L. Gevard
 */

class CIncIdealGasNASA final : public CFluidModel{
 public:
  CIncIdealGasNASA(su2double val_gas_constant, su2double val_operating_pressure, su2double val_Temperature_Ref);

  /*!
  * \brief Set the non-dimensional NASA coefficients in config from the dimensional ones.
  * \param[in] config - configuration container for the problem.
  * \param[in] Temperature_Ref - reference temperature value
  */
  static void SetNonDimCoefficients(CConfig* config, su2double Temperature_Ref);

  /*!
   * \brief Set the NASA temperature polynomial coefficients for variable Cp.
   * \param[in] config - configuration container for the problem.
   * \param[in] val_Temperature_Ref - reference temperature value
  */
  void SetCpModel(const CConfig* config, su2double val_Temperature_Ref) override;

  /*!
   * \brief Set the Dimensionless State using Temperature.
   * \param[in] t - Temperature value at the point.
   */
  void SetTDState_T(su2double t, const su2double *val_scalars = nullptr) override;

  /*!
   * \brief Set the Dimensionless State using enthalpy.
   * \param[in] val_enthalpy - Enthalpy value at the point.
   */
  void SetTDState_h(su2double val_enthalpy, const su2double* val_scalars = nullptr) override;

  /*!
   * \brief Set the Dimensionless State using enthalpy, by Newton-Raphson iteration on temperature.
   * \param[in] val_enthalpy - Enthalpy value at the point.
   * \param[in] val_temperature_guess - Start of the iteration, <= 0 to start from the reference temperature.
   * \param[in] val_scalars - Scalar mass fractions (not used).
   * \return True if the iteration converged within the temperature range.
   */
  bool SolveTDState_h(su2double val_enthalpy, su2double val_temperature_guess,
                      const su2double* val_scalars = nullptr) override;
  
 private:
  su2double Gas_Constant{0.0}; /*!< \brief Specific Gas Constant. */
  su2double Gamma{0.0};        /*!< \brief Ratio of specific heats. */
  su2double Std_Ref_Temp_ND{0.0}; /*!< \brief Nondimensional standard reference temperature for enthalpy. */
  std::vector<su2double> coeffs_; /*!< \brief Polynomial coefficients for heat capacity as a function of temperature. */
  std::vector<su2double> limits_; /*!< \brief Temperature limits for the polynomial regression.*/
  su2double Enthalpy_Ref{0}; /*!< \brief Nondimensional standard reference enthalpy.*/
  /*!
   * \brief Compute dimensionless Cp and Enthalpy given a dimensionless temperature based on NASA 9-coefficient model
   * \param[in] t - static temperature
   * \param[out] cp - reference to specific heat Cp
   * \param[out] h - reference to specific enthalpy h
  */
  void ComputeCaloricProperties(su2double t, su2double& cp, su2double& h);

  /*!
   * \brief Find which interval of temperature ranges a given temperature is (zero-indexed). Returns first or last index accordingly if temperature is off-limits.
   * \param[in] t - static temperature
  */
  int GetRangeIndex(su2double t)
  {
    int index = 0;
    /*--- The loop skips the first and last elements so that the off-limits temperatures use the 
          boundary ranges. ---*/
    for (unsigned int i = 1; i < limits_.size() - 1; i++) {
      index += (t > limits_[i]);
    }
    /*--- In the case that the temperature is outside the limits, this causes 
          ComputeCaloricProperties to extrapolate. Whenever SolveTDState_h is called,
          it will catch the off-limits temperature. ---*/
    return index * N_NASA_COEFFS;  
  }
};
