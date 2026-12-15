/*!
 * \file CRestartFields.hpp
 * \brief Centralized definitions of restart/solution field names shared by output writers and solver restart loaders.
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

#include <string>
#include <vector>

#include "../../../Common/include/CConfig.hpp"

namespace RestartFields {

/*!
 * \brief Metadata for a single restart/solution volume field.
 */
struct FieldDef {
  std::string key;          /*!< \brief Config / volume-output identifier (e.g. "DENSITY"). */
  std::string header;       /*!< \brief Restart file header name (e.g. "Density"). */
  std::string description;  /*!< \brief Human-readable description for volume output. */
};

/*!
 * \brief Extract just the restart header names from a list of FieldDefs.
 */
inline std::vector<std::string> GetHeaders(const std::vector<FieldDef>& defs) {
  std::vector<std::string> headers;
  headers.reserve(defs.size());
  for (const auto& def : defs) headers.push_back(def.header);
  return headers;
}

inline std::vector<std::string> GetCoordHeaders(unsigned short nDim) {
  if (nDim == 3) return {"x", "y", "z"};
  return {"x", "y"};
}

inline std::vector<FieldDef> GetGridVelocityFields(unsigned short nDim) {
  std::vector<FieldDef> defs = {
      {"GRID_VELOCITY-X", "Grid_Velocity_x", "x-component of the grid velocity vector"},
      {"GRID_VELOCITY-Y", "Grid_Velocity_y", "y-component of the grid velocity vector"},
  };
  if (nDim == 3) {
    defs.push_back({"GRID_VELOCITY-Z", "Grid_Velocity_z", "z-component of the grid velocity vector"});
  }
  return defs;
}

inline std::vector<FieldDef> GetFlowCompFields(unsigned short nDim) {
  std::vector<FieldDef> defs = {
      {"DENSITY", "Density", "Density"},
      {"MOMENTUM-X", "Momentum_x", "x-component of the momentum vector"},
      {"MOMENTUM-Y", "Momentum_y", "y-component of the momentum vector"},
  };
  if (nDim == 3) {
    defs.push_back({"MOMENTUM-Z", "Momentum_z", "z-component of the momentum vector"});
  }
  defs.push_back({"ENERGY", "Energy", "Energy"});
  return defs;
}

inline std::vector<FieldDef> GetFlowIncFields(const CConfig* config, unsigned short nDim) {
  std::vector<FieldDef> defs = {
      {"PRESSURE", "Pressure", "Pressure"},
      {"VELOCITY-X", "Velocity_x", "x-component of the velocity vector"},
      {"VELOCITY-Y", "Velocity_y", "y-component of the velocity vector"},
  };
  if (nDim == 3) {
    defs.push_back({"VELOCITY-Z", "Velocity_z", "z-component of the velocity vector"});
  }
  if (config->GetWeakly_Coupled_Heat()) {
    defs.push_back({"TEMPERATURE", "Temperature", "Temperature"});
  } else if (config->GetEnergy_Equation()) {
    defs.push_back({"ENTHALPY", "Enthalpy", "Enthalpy"});
  }
  return defs;
}

inline std::vector<FieldDef> GetNEMOCompFields(const CConfig* config, unsigned short nDim) {
  std::vector<FieldDef> defs;
  const unsigned short nSpecies = config->GetnSpecies();
  defs.reserve(nSpecies + nDim + 2);
  for (unsigned short iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
    const std::string s = std::to_string(iSpecies);
    defs.push_back({"DENSITY_" + s, "Density_" + s, "Density_" + s});
  }
  defs.push_back({"MOMENTUM-X", "Momentum_x", "x-component of the momentum vector"});
  defs.push_back({"MOMENTUM-Y", "Momentum_y", "y-component of the momentum vector"});
  if (nDim == 3) {
    defs.push_back({"MOMENTUM-Z", "Momentum_z", "z-component of the momentum vector"});
  }
  defs.push_back({"ENERGY", "Energy", "Energy"});
  defs.push_back({"ENERGY_VE", "Energy_ve", "Energy_ve"});
  return defs;
}

inline std::vector<FieldDef> GetTurbFields(const CConfig* config) {
  std::vector<FieldDef> defs;
  switch (TurbModelFamily(config->GetKind_Turb_Model())) {
    case TURB_FAMILY::SA:
      defs.push_back({"NU_TILDE", "Nu_Tilde", "Spalart-Allmaras variable"});
      break;
    case TURB_FAMILY::KW:
      defs.push_back({"TKE", "Turb_Kin_Energy", "Turbulent kinetic energy"});
      defs.push_back({"DISSIPATION", "Omega", "Rate of dissipation"});
      break;
    case TURB_FAMILY::NONE:
      break;
  }
  return defs;
}

inline std::vector<FieldDef> GetTransLMFields(const CConfig* config) {
  std::vector<FieldDef> defs;
  if (config->GetKind_Trans_Model() == TURB_TRANS_MODEL::LM) {
    defs.push_back({"INTERMITTENCY", "LM_gamma", "LM intermittency"});
    defs.push_back({"RE_THETA_T", "LM_Re_t", "LM RE_THETA_T"});
  }
  return defs;
}

inline std::vector<FieldDef> GetSpeciesFields(const CConfig* config) {
  std::vector<FieldDef> defs;
  switch (config->GetKind_Species_Model()) {
    case SPECIES_MODEL::SPECIES_TRANSPORT:
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); ++iVar) {
        const std::string label = config->GetSpecies_Label(iVar);
        defs.push_back({"SPECIES_" + label, "Species_" + label,
                        "Species_" + label + " mass fraction"});
      }
      break;
    case SPECIES_MODEL::FLAMELET: {
      const auto& fl = config->GetFlameletParsedOptions();
      for (unsigned int iCV = 0; iCV < fl.n_control_vars; ++iCV) {
        const auto& cv_name = fl.controlling_variable_names[iCV];
        defs.push_back({cv_name, cv_name, cv_name + " solution."});
      }
      for (unsigned int iScalar = 0; iScalar < fl.n_user_scalars; ++iScalar) {
        const auto& scalar_name = fl.user_scalar_names[iScalar];
        defs.push_back({scalar_name, scalar_name, scalar_name + "Mass fraction solution"});
      }
      break;
    }
    case SPECIES_MODEL::NONE:
      break;
  }
  return defs;
}

inline std::vector<FieldDef> GetHeatFields() {
  return {{"TEMPERATURE", "Temperature", "Temperature"}};
}

inline std::vector<FieldDef> GetRadiationFields() {
  return {{"P1-RAD", "Radiative_Energy(P1)", "Radiative Energy"}};
}

inline std::vector<FieldDef> GetFEAFields(unsigned short nDim, bool dynamic, bool includeTemp = false) {
  std::vector<FieldDef> defs = {
      {"DISPLACEMENT-X", "Displacement_x", "x-component of the displacement vector"},
      {"DISPLACEMENT-Y", "Displacement_y", "y-component of the displacement vector"},
  };
  if (nDim == 3) {
    defs.push_back({"DISPLACEMENT-Z", "Displacement_z", "z-component of the displacement vector"});
  }
  if (dynamic) {
    defs.push_back({"VELOCITY-X", "Velocity_x", "x-component of the velocity vector"});
    defs.push_back({"VELOCITY-Y", "Velocity_y", "y-component of the velocity vector"});
    if (nDim == 3) {
      defs.push_back({"VELOCITY-Z", "Velocity_z", "z-component of the velocity vector"});
    }
    defs.push_back({"ACCELERATION-X", "Acceleration_x", "x-component of the acceleration vector"});
    defs.push_back({"ACCELERATION-Y", "Acceleration_y", "y-component of the acceleration vector"});
    if (nDim == 3) {
      defs.push_back({"ACCELERATION-Z", "Acceleration_z", "z-component of the acceleration vector"});
    }
  }
  if (includeTemp) {
    defs.push_back({"TEMPERATURE", "Temperature", "Temperature"});
  }
  return defs;
}

inline std::vector<FieldDef> GetAdjFlowCompFields(unsigned short nDim) {
  std::vector<FieldDef> defs = {
      {"ADJ_DENSITY", "Adjoint_Density", "Adjoint density"},
      {"ADJ_MOMENTUM-X", "Adjoint_Momentum_x", "x-component of the adjoint momentum vector"},
      {"ADJ_MOMENTUM-Y", "Adjoint_Momentum_y", "y-component of the adjoint momentum vector"},
  };
  if (nDim == 3) {
    defs.push_back({"ADJ_MOMENTUM-Z", "Adjoint_Momentum_z", "z-component of the adjoint momentum vector"});
  }
  defs.push_back({"ADJ_ENERGY", "Adjoint_Energy", "Adjoint energy"});
  return defs;
}

inline std::vector<FieldDef> GetAdjFlowIncFields(const CConfig* config, unsigned short nDim) {
  std::vector<FieldDef> defs = {
      {"ADJ_PRESSURE", "Adjoint_Pressure", "Adjoint pressure"},
      {"ADJ_VELOCITY-X", "Adjoint_Velocity_x", "x-component of the adjoint velocity vector"},
      {"ADJ_VELOCITY-Y", "Adjoint_Velocity_y", "y-component of the adjoint velocity vector"},
  };
  if (nDim == 3) {
    defs.push_back({"ADJ_VELOCITY-Z", "Adjoint_Velocity_z", "z-component of the adjoint velocity vector"});
  }
  if (config->GetWeakly_Coupled_Heat()) {
    defs.push_back({"ADJ_TEMPERATURE", "Adjoint_Temperature", "Adjoint temperature"});
  } else if (config->GetEnergy_Equation()) {
    defs.push_back({"ADJ_ENTHALPY", "Adjoint_Enthalpy", "Adjoint_Enthalpy"});
  }
  return defs;
}

inline std::vector<FieldDef> GetAdjTurbFields(const CConfig* config) {
  std::vector<FieldDef> defs;
  switch (TurbModelFamily(config->GetKind_Turb_Model())) {
    case TURB_FAMILY::SA:
      defs.push_back({"ADJ_NU_TILDE", "Adjoint_Nu_Tilde", "Adjoint Spalart-Allmaras variable"});
      break;
    case TURB_FAMILY::KW:
      defs.push_back({"ADJ_TKE", "Adjoint_TKE", "Adjoint turbulent kinetic energy"});
      defs.push_back({"ADJ_DISSIPATION", "Adjoint_Omega", "Adjoint rate of dissipation"});
      break;
    case TURB_FAMILY::NONE:
      break;
  }
  return defs;
}

inline std::vector<FieldDef> GetAdjSpeciesFields(const CConfig* config) {
  std::vector<FieldDef> defs;
  switch (config->GetKind_Species_Model()) {
    case SPECIES_MODEL::SPECIES_TRANSPORT:
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); ++iVar) {
        const std::string s = std::to_string(iVar);
        defs.push_back({"ADJ_SPECIES_" + s, "Adjoint_Species_" + s,
                        "Adjoint of species " + s + " mass fraction"});
      }
      break;
    case SPECIES_MODEL::FLAMELET: {
      const auto& fl = config->GetFlameletParsedOptions();
      for (unsigned int iCV = 0; iCV < fl.n_control_vars; ++iCV) {
        const auto& cv_name = fl.controlling_variable_names[iCV];
        defs.push_back({"ADJ_" + cv_name, "Adjoint_" + cv_name,
                        "Adjoint of the " + cv_name + " controlling variable."});
      }
      for (unsigned int iScalar = 0; iScalar < fl.n_user_scalars; ++iScalar) {
        const auto& scalar_name = fl.user_scalar_names[iScalar];
        defs.push_back({"ADJ_" + scalar_name, "Adjoint_" + scalar_name,
                        "Adjoint of " + scalar_name});
      }
      break;
    }
    case SPECIES_MODEL::NONE:
      break;
  }
  return defs;
}

inline std::vector<FieldDef> GetAdjRadiationFields() {
  return {{"ADJ_P1_ENERGY", "Adjoint_Energy(P1)", "Adjoint radiative energy"}};
}

inline std::vector<FieldDef> GetAdjHeatFields() {
  return {{"ADJ_TEMPERATURE", "Adjoint_Temperature", "Adjoint Temperature"}};
}

inline std::vector<FieldDef> GetAdjElasticityFields(const CConfig* config, unsigned short nDim) {
  std::vector<FieldDef> defs = {
      {"ADJOINT-X", "Adjoint_x", "adjoint of displacement in the x direction"},
      {"ADJOINT-Y", "Adjoint_y", "adjoint of displacement in the y direction"},
  };
  if (nDim == 3) {
    defs.push_back({"ADJOINT-Z", "Adjoint_z", "adjoint of displacement in the z direction"});
  }
  if (config->GetWeakly_Coupled_Heat()) {
    defs.push_back({"ADJ_TEMPERATURE", "Adjoint_Temperature", "Adjoint Temperature"});
  }
  return defs;
}

}  // namespace RestartFields
