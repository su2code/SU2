#!/usr/bin/env python

## \file parallel_regression.py
#  \brief Python script for automated regression testing of SU2 examples
#  \author A. Aranake, A. Campos, T. Economon, T. Lukaczyk, S. Padron
#  \version 8.6.0 "Harrier"
#
# SU2 Project Website: https://su2code.github.io
#
# The SU2 Project is maintained by the SU2 Foundation
# (http://su2foundation.org)
#
# Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
#
# SU2 is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation; either
# version 2.1 of the License, or (at your option) any later version.
#
# SU2 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with SU2. If not, see <http://www.gnu.org/licenses/>.

# make print(*args) function available in PY2.6+, does'nt work on PY < 2.6
from __future__ import print_function

import os
import sys
from TestCase import TestCase

def main():
    '''This program runs SU2 and ensures that the output matches specified values.
       This will be used to do checks when code is pushed to github
       to make sure nothing is broken. '''

    test_list = []

    ######################################
    ### RUN TUTORIAL CASES             ###
    ######################################

    ### CHT

    # CHT incompressible unsteady
    cht_incompressible_unsteady           = TestCase('cht_incompressible_unsteady')
    cht_incompressible_unsteady.cfg_dir   = "../Tutorials/multiphysics/unsteady_cht/"
    cht_incompressible_unsteady.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_incompressible_unsteady.test_iter = 2
    cht_incompressible_unsteady.test_vals = [-3.204738, -0.080399, -0.080399, -0.080399, -11.531676, 0.000000, 0.000000, 0.000000, 0.000000, 0.000000, 238.240000]
    cht_incompressible_unsteady.multizone = True
    cht_incompressible_unsteady.unsteady  = True
    test_list.append(cht_incompressible_unsteady)

    # CHT incompressible, 2D, 3 pins in crossflow
    cht_incompressible           = TestCase('cht_incompressible')
    cht_incompressible.cfg_dir   = "../Tutorials/multiphysics/steady_cht"
    cht_incompressible.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_incompressible.test_iter = 10
    cht_incompressible.test_vals = [-1.376345, -0.591212, -0.591212, -0.591212]
    cht_incompressible.command   = TestCase.Command(exec = "SU2_CFD")
    cht_incompressible.multizone = True
    test_list.append(cht_incompressible)

    # Solid-to-solid and solid-to-fluid CHT with contact resistance
    cht_CR           = TestCase('cht_solid_solid')
    cht_CR.cfg_dir   = "../Tutorials/multiphysics/contact_resistance_cht"
    cht_CR.cfg_file  = "master.cfg"
    cht_CR.test_iter = 80
    cht_CR.test_vals = [-8.606938, -9.227901, -10.410107, -2.129377]
    cht_CR.multizone = True
    test_list.append(cht_CR)

    ### Incompressible Flow

    # 2D pin case massflow periodic with heatflux BC and prescribed extracted outlet heat
    sp_pinArray_2d_mf_hf           = TestCase('sp_pinArray_2d_mf_hf')
    sp_pinArray_2d_mf_hf.cfg_dir   = "../Tutorials/incompressible_flow/Inc_Streamwise_Periodic"
    sp_pinArray_2d_mf_hf.cfg_file  = "sp_pinArray_2d_mf_hf.cfg"
    sp_pinArray_2d_mf_hf.test_iter = 25
    sp_pinArray_2d_mf_hf.test_vals = [-4.674156, 0.512176, -0.756308, 241.767693]
    sp_pinArray_2d_mf_hf.test_vals_aarch64 = [-4.683630, -0.755570, 241.872160]
    test_list.append(sp_pinArray_2d_mf_hf)

    # 2D pin case pressure drop periodic with heatflux BC and temperature periodicity
    sp_pinArray_2d_dp_hf_tp           = TestCase('sp_pinArray_2d_dp_hf_tp')
    sp_pinArray_2d_dp_hf_tp.cfg_dir   = "../Tutorials/incompressible_flow/Inc_Streamwise_Periodic"
    sp_pinArray_2d_dp_hf_tp.cfg_file  = "sp_pinArray_2d_dp_hf_tp.cfg"
    sp_pinArray_2d_dp_hf_tp.test_iter = 25
    sp_pinArray_2d_dp_hf_tp.test_vals = [-4.727585, 0.453521, -0.714476, 208.023676]
    sp_pinArray_2d_dp_hf_tp.test_vals_aarch64 = [-4.739709, 0.520033, -0.713547, 208.023676]
    test_list.append(sp_pinArray_2d_dp_hf_tp)

    # 90 degree pipe bend with wall functions from the experiments of Sudo et al.
    sudo_tutorial = TestCase('sudo_bend')
    sudo_tutorial.cfg_dir = "../Tutorials/incompressible_flow/Inc_Turbulent_Bend_Wallfunctions"
    sudo_tutorial.cfg_file = "sudo.cfg"
    sudo_tutorial.test_iter = 10
    sudo_tutorial.test_vals = [-13.915346, -12.254867, -12.576343, -12.499551, -12.584750, -8.937530, 15.000000, -1.803861]
    sudo_tutorial.command = TestCase.Command("mpirun -n 2", "SU2_CFD")
    test_list.append(sudo_tutorial)

    # design-primal: 90 degree pipe bend with wall functions from the experiments of Sudo et al.
    sudo_design_primal = TestCase('sudo_bend_design_primal')
    sudo_design_primal.cfg_dir = "../Tutorials/design/Inc_Turbulent_Bend_Wallfunctions"
    sudo_design_primal.cfg_file = "sudo_primal.cfg"
    sudo_design_primal.test_iter = 10
    sudo_design_primal.test_vals = [-12.284057, -10.882408, -11.358456, -10.866265, -11.009547, -7.753843, 64.578000]
    sudo_design_primal.command  = TestCase.Command("mpirun -n 2", "SU2_CFD")
    test_list.append(sudo_design_primal)

    # design-adjoint: 90 degree pipe bend with wall functions from the experiments of Sudo et al.
    sudo_design_adjoint = TestCase('sudo_bend_design_adjoint')
    sudo_design_adjoint.cfg_dir = "../Tutorials/design/Inc_Turbulent_Bend_Wallfunctions"
    sudo_design_adjoint.cfg_file = "sudo_adjoint.cfg"
    sudo_design_adjoint.test_iter = 10
    sudo_design_adjoint.test_vals = [-4.352938, -3.312788, -3.140720, -3.237621, -3.789619, -7.366722]
    sudo_design_adjoint.command  = TestCase.Command("mpirun -n 2", "SU2_CFD_AD")
    test_list.append(sudo_design_adjoint)

    # Laminar vortex shedding behind a cylinder (Re=120)
    von_karman_cylinder = TestCase('von_karman_cylinder')
    von_karman_cylinder.cfg_dir = "../Tutorials/incompressible_flow/Inc_Von_Karman_Cylinder"
    von_karman_cylinder.cfg_file  = "unsteady_incomp_cylinder.cfg"
    von_karman_cylinder.test_iter = 10
    von_karman_cylinder.test_vals = [-7.845765, -7.681042, -8.736704, -0.002581, 1.423652]
    test_list.append(von_karman_cylinder)

    # Lid Driven Cavity Flow (Re=400), pressure-based. Disabled: the config and mesh live in
    # su2code/Tutorials#86, which had not landed as of this commit - ../Tutorials/incompressible_flow/
    # Inc_Lid_Driven_Cavity/incomp_pb_liddrivencavity.cfg does not exist yet, and enabling this
    # entry would fail CI outright rather than fail the regression check. Re-enable once that PR
    # merges (test_vals recorded below were measured against the config in that PR).
    # lid_driven_cavity = TestCase('lid_driven_cavity')
    # lid_driven_cavity.cfg_dir = "../Tutorials/incompressible_flow/Inc_Lid_Driven_Cavity"
    # lid_driven_cavity.cfg_file  = "incomp_pb_liddrivencavity.cfg"
    # lid_driven_cavity.test_iter = 2
    # lid_driven_cavity.test_vals = [-5.798956, -4.393539, -5.070494]
    # test_list.append(lid_driven_cavity)


    ### Species Transport

    # 3 species (2 eq) primitive venturi mixing
    species3_primitiveVenturi           = TestCase('species3_primitiveVenturi')
    species3_primitiveVenturi.cfg_dir   = "../Tutorials/incompressible_flow/Inc_Species_Transport"
    species3_primitiveVenturi.cfg_file  = "species3_primitiveVenturi.cfg"
    species3_primitiveVenturi.test_iter = 50
    species3_primitiveVenturi.test_vals = [-5.679419, -4.675598, -4.699798, -5.463760, -1.072282, -5.965552, -6.075164, 5.000000, -0.558583, 5.000000, -2.514945, 5.000000, -0.514439, 1.660063, 0.502195, 0.603290, 0.554578]
    test_list.append(species3_primitiveVenturi)

    # 3 species (2 eq) primitive venturi mixing
    DAspecies3_primitiveVenturi           = TestCase('DAspecies3_primitiveVenturi')
    DAspecies3_primitiveVenturi.cfg_dir   = "../Tutorials/incompressible_flow/Inc_Species_Transport"
    DAspecies3_primitiveVenturi.cfg_file  = "DAspecies3_primitiveVenturi.cfg"
    DAspecies3_primitiveVenturi.test_iter = 50
    DAspecies3_primitiveVenturi.test_vals = [-9.819107, -8.643459, -8.676921, -8.347339, -12.926241, -9.739487, -8.947991]
    DAspecies3_primitiveVenturi.command   = TestCase.Command("mpirun -n 2", "SU2_CFD_AD")
    test_list.append(DAspecies3_primitiveVenturi)

    # 2 species (1 eq) kenics static mixer for composition-dependent model
    kenics_mixer_tutorial           = TestCase('kenics_mixer_tutorial')
    kenics_mixer_tutorial.cfg_dir   = "../Tutorials/incompressible_flow/Inc_Species_Transport_Composition_Dependent_Model"
    kenics_mixer_tutorial.cfg_file  = "kenics_mixer_tutorial.cfg"
    kenics_mixer_tutorial.test_iter = 10
    kenics_mixer_tutorial.test_vals = [-7.490463, -6.823949, -6.838579, -6.383927, -7.879236, -3.003913, -7.452024, 5.000000, -1.857322, 4.000000, -5.342039, 3.000000, -6.366408, 0.025672, 0.000000, 0.025672, 0.000000, 62.693000, 8.462600, 46.701000, 7.529400]
    kenics_mixer_tutorial.command   = TestCase.Command("mpirun -n 2", "SU2_CFD")
    test_list.append(kenics_mixer_tutorial)


    ### Incompressible Combustion

    # Pre-mixed, laminar hydrogen flame with heat loss
    premixed_hydrogen = TestCase('premixed_hydrogen')
    premixed_hydrogen.cfg_dir = "../Tutorials/incompressible_flow/Inc_Combustion/1__premixed_hydrogen"
    premixed_hydrogen.cfg_file = "H2_burner.cfg"
    premixed_hydrogen.test_iter = 10
    premixed_hydrogen.test_vals = [-8.769564, -9.719765, -10.153710, -3.439336, -11.528098]
    test_list.append(premixed_hydrogen)

    ### Compressible Flow

    # Inviscid Bump
    tutorial_inv_bump            = TestCase('inviscid_bump_tutorial')
    tutorial_inv_bump.cfg_dir    = "../Tutorials/compressible_flow/Inviscid_Bump"
    tutorial_inv_bump.cfg_file   = "inv_channel.cfg"
    tutorial_inv_bump.test_iter  = 0
    tutorial_inv_bump.test_vals = [-1.437425, 4.075857, 0.085905, 0.123625]
    test_list.append(tutorial_inv_bump)

    # Inviscid Wedge
    tutorial_inv_wedge            = TestCase('inviscid_wedge_tutorial')
    tutorial_inv_wedge.cfg_dir    = "../Tutorials/compressible_flow/Inviscid_Wedge"
    tutorial_inv_wedge.cfg_file   = "inv_wedge_HLLC.cfg"
    tutorial_inv_wedge.test_iter  = 0
    tutorial_inv_wedge.test_vals = [-0.481460, 5.253008, -0.191841, 0.033699]
    tutorial_inv_wedge.no_restart = True
    test_list.append(tutorial_inv_wedge)

    # Sod shock tube, last 10 time steps from the restart at step 990 (solution_flow_00990.csv in
    # the tutorial folder). Write a copy of the tutorial config that restarts from that file.
    # CUR_TIME counts from the restart, so it shows 10 time steps.
    sod_dir = "../Tutorials/compressible_flow/Sod_Shock_Tube"
    if os.path.isfile(sod_dir + "/sod.cfg"):
        with open(sod_dir + "/sod.cfg") as f:
            sod_cfg = f.read()
        with open(sod_dir + "/sod_restart.cfg", "w") as f:
            f.write(sod_cfg.replace("RESTART_ITER= 1\n", "RESTART_ITER= 991\n"))

    tutorial_sod_shock_tube = TestCase('sod_shock_tube_tutorial')
    tutorial_sod_shock_tube.cfg_dir = sod_dir
    tutorial_sod_shock_tube.cfg_file = "sod_restart.cfg"
    tutorial_sod_shock_tube.test_iter = 1000
    tutorial_sod_shock_tube.test_vals = [0.000006, -2.501790]
    tutorial_sod_shock_tube.unsteady = True
    test_list.append(tutorial_sod_shock_tube)

    # Inviscid ONERA M6
    tutorial_inv_onera            = TestCase('inviscid_onera_tutorial')
    tutorial_inv_onera.cfg_dir    = "../Tutorials/compressible_flow/Inviscid_ONERAM6"
    tutorial_inv_onera.cfg_file   = "inv_ONERAM6.cfg"
    tutorial_inv_onera.test_iter  = 0
    tutorial_inv_onera.test_vals = [-5.204928, -4.597762, 0.243858, 0.110778]
    tutorial_inv_onera.no_restart = True
    test_list.append(tutorial_inv_onera)

    # Laminar Cylinder
    tutorial_lam_cylinder            = TestCase('laminar_cylinder_tutorial')
    tutorial_lam_cylinder.cfg_dir    = "../Tutorials/compressible_flow/Laminar_Cylinder"
    tutorial_lam_cylinder.cfg_file   = "lam_cylinder.cfg"
    tutorial_lam_cylinder.test_iter  = 0
    tutorial_lam_cylinder.test_vals = [-6.162141, -0.699617, -0.080602, 42.990503]
    tutorial_lam_cylinder.no_restart = True
    test_list.append(tutorial_lam_cylinder)

    # Laminar Flat Plate
    tutorial_lam_flatplate            = TestCase('laminar_flatplate_tutorial')
    tutorial_lam_flatplate.cfg_dir    = "../Tutorials/compressible_flow/Laminar_Flat_Plate"
    tutorial_lam_flatplate.cfg_file   = "lam_flatplate.cfg"
    tutorial_lam_flatplate.test_iter  = 0
    tutorial_lam_flatplate.test_vals  = [-2.821818, 2.657591, -0.400044, 0.029365] #last 4 columns
    tutorial_lam_flatplate.no_restart = True
    test_list.append(tutorial_lam_flatplate)

    # Turbulent Flat Plate
    tutorial_turb_flatplate            = TestCase('turbulent_flatplate_tutorial')
    tutorial_turb_flatplate.cfg_dir    = "../Tutorials/compressible_flow/Turbulent_Flat_Plate"
    tutorial_turb_flatplate.cfg_file   = "turb_SA_flatplate.cfg"
    tutorial_turb_flatplate.test_iter  = 0
    tutorial_turb_flatplate.test_vals  = [-2.258584, -4.901015, -0.429401, 0.201034]
    tutorial_turb_flatplate.no_restart = True
    test_list.append(tutorial_turb_flatplate)

    # Transitional FlatPlate
    tutorial_trans_flatplate            = TestCase('transitional_flatplate_tutorial')
    tutorial_trans_flatplate.cfg_dir    = "../Tutorials/compressible_flow/Transitional_Flat_Plate"
    tutorial_trans_flatplate.cfg_file   = "transitional_BC_model_ConfigFile.cfg"
    tutorial_trans_flatplate.test_iter  = 0
    tutorial_trans_flatplate.test_vals  = [-22.025101, -15.330766, 0.000000, 0.023944]
    tutorial_trans_flatplate.no_restart = True
    test_list.append(tutorial_trans_flatplate)

    # Transitional FlatPlate T3A
    tutorial_trans_flatplate_T3A            = TestCase('transitional_flatplate_tutorial_T3A')
    tutorial_trans_flatplate_T3A.cfg_dir    = "../Tutorials/compressible_flow/Transitional_Flat_Plate/Langtry_and_Menter/T3A"
    tutorial_trans_flatplate_T3A.cfg_file   = "transitional_LM_model_ConfigFile.cfg"
    tutorial_trans_flatplate_T3A.test_iter  = 20
    tutorial_trans_flatplate_T3A.test_vals  = [-5.788197, -2.055990, -3.938197, -0.253450, -1.933841, 1.803425, -3.493389, 0.392254]
    tutorial_trans_flatplate_T3A.test_vals_aarch64 = [-5.808996, -2.070606, -3.969765, -0.277943, -1.953289, 1.708472, -3.514943, 0.357411]
    tutorial_trans_flatplate_T3A.no_restart = True
    test_list.append(tutorial_trans_flatplate_T3A)

    # Transitional FlatPlate T3Am
    tutorial_trans_flatplate_T3Am            = TestCase('transitional_flatplate_tutorial_T3Am')
    tutorial_trans_flatplate_T3Am.cfg_dir    = "../Tutorials/compressible_flow/Transitional_Flat_Plate/Langtry_and_Menter/T3A-"
    tutorial_trans_flatplate_T3Am.cfg_file   = "transitional_LM_model_ConfigFile.cfg"
    tutorial_trans_flatplate_T3Am.test_iter  = 20
    tutorial_trans_flatplate_T3Am.test_vals = [-5.589221, -1.700900, -3.101441, -0.104205, -3.690983, 3.287539, -2.394493, 1.119670]
    tutorial_trans_flatplate_T3Am.test_vals_aarch64 = [-5.540938, -1.681627, -2.878831, -0.058224, -3.695533, 3.413628, -2.385345, 1.103633]
    tutorial_trans_flatplate_T3Am.no_restart = True
    test_list.append(tutorial_trans_flatplate_T3Am)

    # Transitional E387 SA
    tutorial_trans_e387_sa            = TestCase('tutorial_trans_e387_sa')
    tutorial_trans_e387_sa.cfg_dir    = "../Tutorials/compressible_flow/Transitional_Airfoil/Langtry_and_Menter/E387"
    tutorial_trans_e387_sa.cfg_file   = "transitional_SA_LM_model_ConfigFile.cfg"
    tutorial_trans_e387_sa.test_iter  = 20
    tutorial_trans_e387_sa.test_vals  = [-6.527027, -5.082048, -0.795021, 1.022607, 0.150183, 2.000000, -9.581276]
    tutorial_trans_e387_sa.no_restart = True
    test_list.append(tutorial_trans_e387_sa)

    # Transitional E387 SST
    tutorial_trans_e387_sst            = TestCase('tutorial_trans_e387_sst')
    tutorial_trans_e387_sst.cfg_dir    = "../Tutorials/compressible_flow/Transitional_Airfoil/Langtry_and_Menter/E387"
    tutorial_trans_e387_sst.cfg_file   = "transitional_SST_LM_model_ConfigFile.cfg"
    tutorial_trans_e387_sst.test_iter  = 20
    tutorial_trans_e387_sst.test_vals  = [-6.532415, -5.082018, -0.789469, 1.078293, 0.188166, 2.000000, -9.567996]
    tutorial_trans_e387_sst.no_restart = True
    test_list.append(tutorial_trans_e387_sst)

    # Turbulent ONERA M6
    tutorial_turb_oneram6            = TestCase('turbulent_oneram6_tutorial')
    tutorial_turb_oneram6.cfg_dir    = "../Tutorials/compressible_flow/Turbulent_ONERAM6"
    tutorial_turb_oneram6.cfg_file   = "turb_ONERAM6.cfg"
    tutorial_turb_oneram6.test_iter  = 0
    tutorial_turb_oneram6.test_vals = [-4.564441, -11.533717, 0.251049, 0.081260]
    test_list.append(tutorial_turb_oneram6)

    # NICFD Nozzle
    tutorial_nicfd_nozzle           = TestCase('nicfd_nozzle')
    tutorial_nicfd_nozzle.cfg_dir   = "../Tutorials/compressible_flow/NICFD_nozzle"
    tutorial_nicfd_nozzle.cfg_file  = "NICFD_nozzle.cfg"
    tutorial_nicfd_nozzle.test_iter = 20
    tutorial_nicfd_nozzle.test_vals = [-1.794103, -6.051098, 4.640218, 0.000000, 0.000000]
    tutorial_nicfd_nozzle.no_restart = True
    test_list.append(tutorial_nicfd_nozzle)

    # NICFD Nozzle using PINN
    tutorial_nicfd_nozzle_pinn           = TestCase('nicfd_nozzle_pinn')
    tutorial_nicfd_nozzle_pinn.cfg_dir   = "../Tutorials/compressible_flow/NICFD_nozzle/PhysicsInformed"
    tutorial_nicfd_nozzle_pinn.cfg_file  = "config_NICFD_PINN.cfg"
    tutorial_nicfd_nozzle_pinn.test_iter = 20
    tutorial_nicfd_nozzle_pinn.test_vals = [-2.728179, -0.849337, -1.224543, 2.898995, -11.420290]
    tutorial_nicfd_nozzle_pinn.no_restart = True
    test_list.append(tutorial_nicfd_nozzle_pinn)


    # Unsteady NACA0012
    tutorial_unst_naca0012               = TestCase('unsteady_naca0012')
    tutorial_unst_naca0012.cfg_dir       = "../Tutorials/compressible_flow/Unsteady_NACA0012"
    tutorial_unst_naca0012.cfg_file      = "unsteady_naca0012.cfg"
    tutorial_unst_naca0012.test_iter     = 520
    tutorial_unst_naca0012.test_vals = [520.000000, 0.000000, -5.301055, 0.000000, 0.310659, 0.771706, 0.001852, 0.004784]
    tutorial_unst_naca0012.test_vals_aarch64 = [520, 0, -5.292359, 0, 0.284720, 0.766329, 0.000954, 0.007565]
    tutorial_unst_naca0012.unsteady      = True
    test_list.append(tutorial_unst_naca0012)

    # PROPELLER VARIBLE LOAD
    propeller_var_load           = TestCase('propeller_variable_load')
    propeller_var_load.cfg_dir   = "../Tutorials/compressible_flow/ActuatorDisk_VariableLoad"
    propeller_var_load.cfg_file  = "propeller_variable_load.cfg"
    propeller_var_load.test_iter = 20
    propeller_var_load.test_vals = [-1.832778, -4.534987, -0.000338, 0.171481]
    propeller_var_load.timeout   = 3200
    test_list.append(propeller_var_load)

    ### Design

    # Inviscid NACA 0012 Design
    tutorial_design_inv_naca0012            = TestCase('design_inv_naca0012')
    tutorial_design_inv_naca0012.cfg_dir    = "../Tutorials/design/Inviscid_2D_Unconstrained_NACA0012"
    tutorial_design_inv_naca0012.cfg_file   = "inv_NACA0012_basic.cfg"
    tutorial_design_inv_naca0012.test_iter  = 0
    tutorial_design_inv_naca0012.test_vals = [-3.585391, -2.989014, 0.142510, 0.172748]
    tutorial_design_inv_naca0012.no_restart = True
    test_list.append(tutorial_design_inv_naca0012)

    # Turbulent RAE 2822 Design
    tutorial_design_turb_rae2822            = TestCase('design_turb_rae2822')
    tutorial_design_turb_rae2822.cfg_dir    = "../Tutorials/design/Turbulent_2D_Constrained_RAE2822"
    tutorial_design_turb_rae2822.cfg_file   = "turb_SA_RAE2822.cfg"
    tutorial_design_turb_rae2822.test_iter  = 0
    tutorial_design_turb_rae2822.test_vals = [-1.700114, -4.941788, 0.160858, 0.170753]
    tutorial_design_turb_rae2822.no_restart = True
    test_list.append(tutorial_design_turb_rae2822)

    # Multi Objective Design
    tutorial_design_multiobj            = TestCase('design_multiobj')
    tutorial_design_multiobj.cfg_dir    = "../Tutorials/design/Multi_Objective_Shape_Design"
    tutorial_design_multiobj.cfg_file   = "inv_wedge_ROE_multiobj_combo.cfg"
    tutorial_design_multiobj.test_iter  = 0
    tutorial_design_multiobj.test_vals  = [2.657333, -3.020635, 370220.000000, -0.000000]
    tutorial_design_multiobj.no_restart = True
    test_list.append(tutorial_design_multiobj)

    # custom source: turbulent flamespeed closure (Zimont model) for PSI testcase
    pywrapper_psi = TestCase('psi_adiabatic')
    pywrapper_psi.cfg_dir = "../Tutorials/multiphysics/TFC_python/adiabatic"
    pywrapper_psi.cfg_file = "psi.cfg"
    pywrapper_psi.test_iter = 0
    pywrapper_psi.test_vals = [-2.682653, -0.994981, -2.221252, -2.401462, 3.597559, -3.369865]
    pywrapper_psi.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_psi)

    # custom source: including source term for enthalpy equations
    pywrapper_psi_hl = TestCase('psi_enthalpy')
    pywrapper_psi_hl.cfg_dir = "../Tutorials/multiphysics/TFC_python/enthalpy"
    pywrapper_psi_hl.cfg_file = "psi.cfg"
    pywrapper_psi_hl.test_iter = 0
    pywrapper_psi_hl.test_vals = [-6.211126, -4.025898, -5.405635, -3.743101, -1.314498, -3.948690]
    pywrapper_psi_hl.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_psi_hl)

    # custom source: including custom BC and source term
    pywrapper_psi_quench = TestCase('psi_quench')
    pywrapper_psi_quench.cfg_dir = "../Tutorials/multiphysics/TFC_python/quench"
    pywrapper_psi_quench.cfg_file = "psi.cfg"
    pywrapper_psi_quench.test_iter = 0
    pywrapper_psi_quench.test_vals = [-7.370108, -6.688806, -7.839519, -4.086479, -1.223314, -4.022876]
    pywrapper_psi_quench.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_psi_quench)

    # custom source: volumetric heat source with the P1 radiation model
    pywrapper_p1_cavity = TestCase('p1_radiation_python')
    pywrapper_p1_cavity.cfg_dir = "../Tutorials/multiphysics/P1_radiation_python"
    pywrapper_p1_cavity.cfg_file = "cavity.cfg"
    pywrapper_p1_cavity.test_iter = 20
    pywrapper_p1_cavity.test_vals = [-7.708332, -8.047920, -7.885417, -2.607572, -3.352777, 9.108100]
    pywrapper_p1_cavity.test_vals_aarch64 = [-7.710578, -8.043164, -7.883466, -2.603692, -3.354051, 9.082500]
    pywrapper_p1_cavity.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_p1_cavity)


    ######################################
    ### RUN TESTS                      ###
    ######################################

    # set suitable defaults unless something else has been specified
    # command: "mpirun -n 2 SU2_CFD"
    # timeout: 1600
    # tol:     0.00001
    for test in test_list:
        if test.command.empty():
            test.command = TestCase.Command("mpirun -n 2", "SU2_CFD")
        if test.timeout == 0:
            test.timeout = 1600
        if test.tol == 0.0:
            test.tol = 0.00001

    pass_list = [ test.run_test() for test in test_list ]


    # design-FADO: 90 degree pipe bend optimization
    sudo_design_fado = TestCase('sudo_bend_design_fado')
    sudo_design_fado.command  = TestCase.Command(exec = "python", param = "optimization.py")
    sudo_design_fado.cfg_dir = "../Tutorials/design/Inc_Turbulent_Bend_Wallfunctions"
    sudo_design_fado.cfg_file = "sudo.cfg"
    sudo_design_fado.multizone = False
    sudo_design_fado.test_iter = 10
    sudo_design_fado.timeout = 1600
    sudo_design_fado.reference_file   = "../../../TestCases/Tutorials/design/Inc_Turbulent_Bend_Wallfunctions/optim.csv.ref"
    sudo_design_fado.test_file        = "optim.csv"
    sudo_design_fado.comp_threshold   = 1e-6
    sudo_design_fado.tol_file_percent = 0.1
    pass_list.append(sudo_design_fado.run_filediff())
    test_list.append(sudo_design_fado)

    # Tests summary
    print('==================================================================')
    print('Summary of the parallel tests')
    print('python version:', sys.version)
    for i, test in enumerate(test_list):
        if (pass_list[i]):
            print('  passed - %s'%test.tag)
        else:
            print('* FAILED - %s'%test.tag)

    if all(pass_list):
        sys.exit(0)
    else:
        sys.exit(1)
    # done

if __name__ == '__main__':
    main()
