/*!
 * \file CMultizoneOutput.cpp
 * \brief Main subroutines for multizone output
 * \author R. Sanchez, T. Albring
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

#include "../../include/output/CMultizoneOutput.hpp"

CMultizoneOutput::CMultizoneOutput(const CConfig* driver_config, const CConfig* const* config, unsigned short nDim) :
  COutput(driver_config, nDim, false) {

  unsigned short iZone = 0;

  nZone = driver_config->GetnZone();

  bgs_res_name = "BGS_RES";

  write_zone = false;

  /*--- If the zone output is disabled for every zone ---*/
  for (iZone = 0; iZone < nZone; iZone++){
    write_zone = config[iZone]->GetWrt_ZoneConv();
  }

  if (nRequestedHistoryFields == 0){
    requestedHistoryFields.emplace_back("ITER");
    if (config[ZONE_0]->GetTime_Domain()) requestedHistoryFields.emplace_back("CUR_TIME");
    for (iZone = 0; iZone < nZone; iZone++){
      requestedHistoryFields.emplace_back(bgs_res_name + "[" + PrintingToolbox::to_string(iZone) + "]");
      requestedHistoryFields.emplace_back("AVG_RES[" + PrintingToolbox::to_string(iZone) + "]");
    }
    nRequestedHistoryFields = requestedHistoryFields.size();
  }

  if (nRequestedScreenFields == 0){
    if (config[ZONE_0]->GetTime_Domain()) requestedScreenFields.emplace_back("TIME_ITER");
    requestedScreenFields.emplace_back("OUTER_ITER");
    for (iZone = 0; iZone < nZone; iZone++){
      requestedScreenFields.emplace_back("AVG_" + bgs_res_name + "[" + PrintingToolbox::to_string(iZone) + "]");
    }
    nRequestedScreenFields = requestedScreenFields.size();
  }

  multiZoneHeaderString = "Multizone Summary";

  historyFilename = driver_config->GetCaseName();

  /*--- Add the correct file extension depending on the file format ---*/

  string hist_ext = ".csv";
  if (driver_config->GetTabular_FileFormat() == TAB_OUTPUT::TAB_TECPLOT) hist_ext = ".dat";

  historyFilename += hist_ext;

  /*--- Set the default convergence field --- */

  if (convFields.empty()) convFields.emplace_back("AVG_BGS_RES[0]");

}

void CMultizoneOutput::LoadMultizoneHistoryData(const COutput* const* output, const CConfig* const* config) {

  string nameMultizone, zoneIndex;
  su2double comboValue = 0;

  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    zoneIndex = "[" + PrintingToolbox::to_string(iZone) + "]";

    /*--- For all the variables per solver ---*/
    for (const auto& item : output[iZone]->GetHistoryFields()) {
      const auto& name = item.first;
      if (name != "TIME_ITER" && name != "OUTER_ITER") {
        nameMultizone = name + zoneIndex;
        SetHistoryOutputValue(nameMultizone, item.second.value);
      }
      if (name == "COMBO") {
        comboValue += item.second.value;
      }
    }

    /*-- Load the PerSurface values.- ---*/
    for (const auto& item : output[iZone]->GetHistoryPerSurfaceFields()) {
      const auto& name = item.first;
      nameMultizone = name + zoneIndex;

      unsigned short iMarker = 0;
      for (const auto& field : item.second) {
        SetHistoryOutputPerSurfaceValue(nameMultizone, field.value, iMarker++);
      }
    }
  }
  SetHistoryOutputValue("COMBO", comboValue);

  if (!interfaceBalance) return;

  /*--- INTERFACE_BALANCE (see SetMultizoneHistoryOutputFields): flux of a fluid-interface marker, summed over the
   * zones (the zones without that marker report 0), and totals of all zones. ---*/
  auto markerFlux = [&](const string& field, const string& header, const string& tag) {
    su2double flux = 0.0;
    for (unsigned short iZone = 0; iZone < nZone; iZone++) {
      const auto& fields = output[iZone]->GetHistoryPerSurfaceFields();
      const auto it = fields.find(field);
      if (it == fields.end()) continue;
      for (const auto& surface : it->second)
        if (surface.fieldName == header + "(" + tag + ")") flux += surface.value;
    }
    return flux;
  };
  auto imbalance = [](su2double fluxA, su2double fluxB) {
    const su2double scale = max(fabs(fluxA), fabs(fluxB));
    return scale > 0.0 ? su2double(fabs(fluxA + fluxB) / scale) : su2double(0.0);
  };
  for (size_t i = 0; i < fluidInterfacePairs.size(); i++) {
    const auto idx = "[" + PrintingToolbox::to_string(i) + "]";
    const auto& tagA = fluidInterfacePairs[i].first;
    const auto& tagB = fluidInterfacePairs[i].second;
    const su2double massA = markerFlux("INTERFACE_FLUX_MASS", "Flux_Mass", tagA);
    const su2double massB = markerFlux("INTERFACE_FLUX_MASS", "Flux_Mass", tagB);
    const su2double energyA = markerFlux("INTERFACE_FLUX_ENERGY", "Flux_Energy", tagA);
    const su2double energyB = markerFlux("INTERFACE_FLUX_ENERGY", "Flux_Energy", tagB);
    SetHistoryOutputValue("IMBALANCE_MASS" + idx, imbalance(massA, massB));
    SetHistoryOutputValue("IMBALANCE_ENERGY" + idx, imbalance(energyA, energyB));
    SetHistoryOutputValue("IFACE_MASS_FLUX" + idx, massA);
  }

  su2double mass = 0.0, energy = 0.0;
  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    const auto& fields = output[iZone]->GetHistoryFields();
    const auto itMass = fields.find("TOTAL_MASS");
    const auto itEnergy = fields.find("TOTAL_ENERGY");
    if (itMass != fields.end()) mass += itMass->second.value;
    if (itEnergy != fields.end()) energy += itEnergy->second.value;
  }
  /*--- Reference totals: the last output of the first time step, i.e. its converged state (an unconverged inner
   * state does not conserve the totals; in steady runs the drift stays 0). ---*/
  if (!initialTotalsSet) {
    initialTimeIter = curTimeIter;
    initialTotalsSet = true;
  }
  if (curTimeIter == initialTimeIter) {
    initialMass = mass;
    initialEnergy = energy;
  }
  auto drift = [](su2double value, su2double reference) {
    return reference != 0.0 ? su2double(fabs(value - reference) / fabs(reference)) : su2double(0.0);
  };
  SetHistoryOutputValue("MASS_DRIFT", drift(mass, initialMass));
  SetHistoryOutputValue("ENERGY_DRIFT", drift(energy, initialEnergy));
}

void CMultizoneOutput::SetMultizoneHistoryOutputFields(const COutput* const* output, const CConfig* const* config) {

  string name, header, group, zoneIndex;

  /*--- Set the fields ---*/
  for (unsigned short iZone = 0; iZone < nZone; iZone++) {

    const auto& ZoneHistoryFields = output[iZone]->GetHistoryFields();
    zoneIndex = "[" + PrintingToolbox::to_string(iZone) + "]";

    /*--- For all the variables per solver ---*/
    for (const auto& nameSinglezone : output[iZone]->GetHistoryOutputList()) {

      if (nameSinglezone != "TIME_ITER" && nameSinglezone != "OUTER_ITER") {

        const auto& field = ZoneHistoryFields.at(nameSinglezone);

        name   = nameSinglezone + zoneIndex;
        header = field.fieldName + zoneIndex;
        group  = field.outputGroup + zoneIndex;

        AddHistoryOutput(name, header, field.screenFormat, group, "", field.fieldType );
      }
    }

    /*--- Prepare Marker lists that are passed to 'AddHistoryOutputPerSurface'. ---*/
    vector<string> Marker_Analyze;
    for (unsigned short iMarker_Analyze = 0; iMarker_Analyze < config[iZone]->GetnMarker_Analyze(); iMarker_Analyze++) {
      Marker_Analyze.push_back(config[iZone]->GetMarker_Analyze_TagBound(iMarker_Analyze));
    }

    vector<string> Marker_Monitoring;
    for (unsigned short iMarker_Monitoring = 0; iMarker_Monitoring < config[iZone]->GetnMarker_Monitoring(); iMarker_Monitoring++) {
      Marker_Monitoring.push_back(config[iZone]->GetMarker_Monitoring_TagBound(iMarker_Monitoring));
    }

    /*--- Fluid-interface markers declared in the config file (fields INTERFACE_FLUX_*, see CFlowCompOutput). ---*/
    vector<string> Marker_FluidInterface;
    for (unsigned short iMarker = 0; iMarker < config[iZone]->GetnMarker_CfgFile(); iMarker++) {
      const string tag = config[iZone]->GetMarker_CfgFile_TagBound(iMarker);
      if (config[iZone]->GetMarker_CfgFile_KindBC(tag) == FLUID_INTERFACE) Marker_FluidInterface.push_back(tag);
    }

    /*--- Add the PerSurface outputs. ---*/
    const auto& ZoneHistoryPerSurfaceFields = output[iZone]->GetHistoryPerSurfaceFields();

    for (const auto& nameSinglezone : output[iZone]->GetHistoryOutputPerSurfaceList()) {

      const auto& field = ZoneHistoryPerSurfaceFields.at(nameSinglezone);

      name = nameSinglezone + zoneIndex;

      /*--- Remove the unnecessary Marker name from the fieldName, i.e. "Avg_Massflow(inlet)"->"Avg_Massflow". ---*/
      /*--- Note that index zero in 'field[0]' refers to a specific Marker. Some attributes remain constant over the markers
            like the first part of the name, the screenFormat and the fieldType. ---*/
      string baseheader;
      const auto pos = field[0].fieldName.find('(');
      if (pos != std::string::npos)
        baseheader = field[0].fieldName.substr(0, pos);
      else
        SU2_MPI::Error("Cannot process PerSurface *_SURF history output: " + baseheader, CURRENT_FUNCTION);

      header = baseheader + zoneIndex;
      /*--- Attach zone-index to the group after determining which group it is. ---*/
      group = field[0].outputGroup;

      /*--- Determine whether Maker_Analyze/Monitoring has to be used. ---*/
      auto* Marker = &Marker_Monitoring;
      if ((group == "FLOW_COEFF_SURF") || (group == "SPECIES_COEFF_SURF") )
        Marker = &Marker_Analyze;
      else if (group == "INTERFACE_FLUX")
        Marker = &Marker_FluidInterface;
      else if (group != "AERO_COEFF_SURF" && group != "HEAT_SURF")
        SU2_MPI::Error("Per Surface output group unknown: " + group, CURRENT_FUNCTION);

      group += zoneIndex;

      AddHistoryOutputPerSurface(name, header, field[0].screenFormat, group, *Marker, field[0].fieldType );
    }
  }
  AddHistoryOutput("COMBO", "ComboObj", ScreenOutputFormat::SCIENTIFIC, "COMBO", "Combined obj. function value.", HistoryFieldType::COEFFICIENT);

  /*--- INTERFACE_BALANCE: conservation check of the fluid zone interfaces of MARKER_ZONE_INTERFACE. For interface i,
   * IMBALANCE_MASS[i] and IMBALANCE_ENERGY[i] are |F_A + F_B| / max(|F_A|, |F_B|) of the numerical fluxes exchanged on
   * its two sides (INTERFACE_FLUX of the zones, both outward: 0 if the interface is conservative), IFACE_MASS_FLUX[i]
   * is F_A; MASS_DRIFT and ENERGY_DRIFT are |M - M0| / |M0| of the totals of all zones (CONSERVED_TOTALS), M0 being
   * the totals at the end of the first time step. Needs zones that provide those fields (compressible flow). ---*/
  interfaceBalance = false;
  for (unsigned short iZone = 0; iZone < nZone; iZone++)
    if (output[iZone]->GetHistoryPerSurfaceFields().count("INTERFACE_FLUX_MASS") &&
        output[iZone]->GetHistoryFields().count("TOTAL_MASS"))
      interfaceBalance = true;

  fluidInterfacePairs.clear();
  if (!interfaceBalance) return;
  const CConfig* cfg = config[ZONE_0];
  for (unsigned short iMarker = 0; iMarker + 1 < cfg->GetnMarker_ZoneInterface(); iMarker += 2) {
    const auto tagA = cfg->GetMarkerTag_ZoneInterface(iMarker);
    const auto tagB = cfg->GetMarkerTag_ZoneInterface(iMarker + 1);
    if (cfg->GetMarker_CfgFile_KindBC(tagA) == FLUID_INTERFACE &&
        cfg->GetMarker_CfgFile_KindBC(tagB) == FLUID_INTERFACE)
      fluidInterfacePairs.emplace_back(tagA, tagB);
  }
  for (size_t i = 0; i < fluidInterfacePairs.size(); i++) {
    const auto idx = "[" + PrintingToolbox::to_string(i) + "]";
    const auto pair = fluidInterfacePairs[i].first + "/" + fluidInterfacePairs[i].second;
    AddHistoryOutput("IMBALANCE_MASS" + idx, "Imb_Mass" + idx, ScreenOutputFormat::SCIENTIFIC, "INTERFACE_BALANCE",
                     "Relative mass-flux imbalance of fluid interface " + pair, HistoryFieldType::COEFFICIENT);
    AddHistoryOutput("IMBALANCE_ENERGY" + idx, "Imb_Energy" + idx, ScreenOutputFormat::SCIENTIFIC, "INTERFACE_BALANCE",
                     "Relative energy-flux imbalance of fluid interface " + pair, HistoryFieldType::COEFFICIENT);
    AddHistoryOutput("IFACE_MASS_FLUX" + idx, "IFlux_Mass" + idx, ScreenOutputFormat::SCIENTIFIC, "INTERFACE_BALANCE",
                     "Mass flux through side " + fluidInterfacePairs[i].first + " of fluid interface " + pair,
                     HistoryFieldType::COEFFICIENT);
  }
  AddHistoryOutput("MASS_DRIFT", "Mass_Drift", ScreenOutputFormat::SCIENTIFIC, "INTERFACE_BALANCE",
                   "Relative change of the total mass of all zones since the first time step",
                   HistoryFieldType::COEFFICIENT);
  AddHistoryOutput("ENERGY_DRIFT", "Energy_Drift", ScreenOutputFormat::SCIENTIFIC, "INTERFACE_BALANCE",
                   "Relative change of the total energy of all zones since the first time step",
                   HistoryFieldType::COEFFICIENT);
}

bool CMultizoneOutput::WriteScreenHeader(const CConfig *config) {

  /*--- Print header if the outer iteration is zero or zonal convergence is printed ---*/

  return curOuterIter == 0 || write_zone;

  /*--- Always print header if it is forced ---*/

  if (headerNeeded){
    headerNeeded = false;
    return true;
  }

  return false;
}

bool CMultizoneOutput::WriteScreenOutput(const CConfig *config) {

  unsigned long ScreenWrt_Freq_Outer = config->GetScreen_Wrt_Freq(1);
  unsigned long ScreenWrt_Freq_Time  = config->GetScreen_Wrt_Freq(0);

  /*--- Check if screen output should be written --- */

  if (!PrintOutput(curTimeIter, ScreenWrt_Freq_Time)&&
      !(curTimeIter == config->GetnTime_Iter() - 1)){

    return false;

  }

  if (convergence) {return true;}

  if (!PrintOutput(curOuterIter, ScreenWrt_Freq_Outer) &&
      !(curOuterIter == config->GetnOuter_Iter() - 1)){

    return false;

  }

  return true;
}

bool CMultizoneOutput::WriteHistoryFileOutput(const CConfig *config){

  unsigned long HistoryWrt_Freq_Outer = config->GetHistory_Wrt_Freq(1);
  unsigned long HistoryWrt_Freq_Time  = config->GetHistory_Wrt_Freq(0);

  /*--- Check if screen output should be written --- */

  if (!PrintOutput(curTimeIter, HistoryWrt_Freq_Time)&&
      !(curTimeIter == config->GetnTime_Iter() - 1)){

    return false;

  }

  if (convergence) {return true;}

  if (!PrintOutput(curOuterIter, HistoryWrt_Freq_Outer) &&
      !(curOuterIter == config->GetnOuter_Iter() - 1)){

    return false;

  }

  return true;
}
