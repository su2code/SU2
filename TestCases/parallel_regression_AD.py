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

import sys
from TestCase import TestCase

def main():
    '''This program runs SU2 and ensures that the output matches specified values.
       This will be used to do checks when code is pushed to github
       to make sure nothing is broken. '''

    test_list = []

    #####################################
    ### Disc. adj. compressible Euler ###
    #####################################

    # Inviscid NACA0012
    discadj_naca0012           = TestCase('discadj_naca0012')
    discadj_naca0012.cfg_dir   = "cont_adj_euler/naca0012"
    discadj_naca0012.cfg_file  = "inv_NACA0012_discadj.cfg"
    discadj_naca0012.test_iter = 100
    discadj_naca0012.test_vals = [-3.560131, -8.932096, -0.000000, 0.005610]
    test_list.append(discadj_naca0012)

    # Inviscid Cylinder 3D (multiple markers)
    discadj_cylinder3D           = TestCase('discadj_cylinder3D')
    discadj_cylinder3D.cfg_dir   = "disc_adj_euler/cylinder3D"
    discadj_cylinder3D.cfg_file  = "inv_cylinder3D.cfg"
    discadj_cylinder3D.test_iter = 5
    discadj_cylinder3D.test_vals = [-3.693899, -3.890421, 0.000000, 0.000000]
    test_list.append(discadj_cylinder3D)

    # Arina nozzle 2D
    discadj_arina2k              = TestCase('discadj_arina2k')
    discadj_arina2k.cfg_dir      = "disc_adj_euler/arina2k"
    discadj_arina2k.cfg_file     = "Arina2KRS.cfg"
    discadj_arina2k.test_iter    = 20
    discadj_arina2k.test_vals    = [-2.934279, -3.357527, 0.073374, 0.000000]
    test_list.append(discadj_arina2k)

    # Equivalent area NACA64-206
    ea_naca64206              = TestCase('ea_naca64206')
    ea_naca64206.cfg_dir      = "optimization_euler/equivalentarea_naca64206"
    ea_naca64206.cfg_file     = "NACA64206.cfg"
    ea_naca64206.test_iter    = 10
    ea_naca64206.test_vals    = [3.117653, 2.396440, 334.750000, 11.585000]
    test_list.append(ea_naca64206)

    ####################################
    ### Disc. adj. compressible RANS ###
    ####################################

    # Adjoint turbulent NACA0012 SA
    discadj_rans_naca0012_sa           = TestCase('discadj_rans_naca0012_sa')
    discadj_rans_naca0012_sa.cfg_dir   = "disc_adj_rans/naca0012"
    discadj_rans_naca0012_sa.cfg_file  = "turb_NACA0012_sa.cfg"
    discadj_rans_naca0012_sa.test_iter = 10
    discadj_rans_naca0012_sa.test_vals = [-2.987053, 0.533213, 0.000004, -0.000000, 5.000000, -3.450037, 5.000000, -7.820204]
    test_list.append(discadj_rans_naca0012_sa)

    # Adjoint turbulent NACA0012 SST
    discadj_rans_naca0012_sst           = TestCase('discadj_rans_naca0012_sst')
    discadj_rans_naca0012_sst.cfg_dir   = "disc_adj_rans/naca0012"
    discadj_rans_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    discadj_rans_naca0012_sst.test_iter = 10
    discadj_rans_naca0012_sst.test_vals         = [-2.226827, -0.253089, -2.299100, -0.003174]
    test_list.append(discadj_rans_naca0012_sst)

    #######################################
    ### Disc. adj. incompressible Euler ###
    #######################################

    # Adjoint Incompressible Inviscid NACA0012
    discadj_incomp_NACA0012           = TestCase('discadj_incomp_NACA0012')
    discadj_incomp_NACA0012.cfg_dir   = "disc_adj_incomp_euler/naca0012"
    discadj_incomp_NACA0012.cfg_file  = "incomp_NACA0012_disc.cfg"
    discadj_incomp_NACA0012.test_iter = 20
    discadj_incomp_NACA0012.test_vals = [20.000000, -3.126694, -2.284263, 0.000000]
    test_list.append(discadj_incomp_NACA0012)

    #####################################
    ### Disc. adj. incompressible N-S ###
    #####################################

    # Adjoint Incompressible Viscous Cylinder (Heated)
    discadj_incomp_cylinder           = TestCase('discadj_incomp_cylinder')
    discadj_incomp_cylinder.cfg_dir   = "disc_adj_incomp_navierstokes/cylinder"
    discadj_incomp_cylinder.cfg_file  = "heated_cylinder.cfg"
    discadj_incomp_cylinder.test_iter = 20
    discadj_incomp_cylinder.test_vals = [20.000000, -1.749849, -6.382845, 0.000000]
    test_list.append(discadj_incomp_cylinder)

    ######################################
    ### Disc. adj. incompressible RANS ###
    ######################################

    # Adjoint Incompressible Turbulent NACA 0012 SA
    discadj_incomp_turb_NACA0012_sa           = TestCase('discadj_incomp_turb_NACA0012_sa')
    discadj_incomp_turb_NACA0012_sa.cfg_dir   = "disc_adj_incomp_rans/naca0012"
    discadj_incomp_turb_NACA0012_sa.cfg_file  = "turb_naca0012_sa.cfg"
    discadj_incomp_turb_NACA0012_sa.test_iter = 10
    discadj_incomp_turb_NACA0012_sa.test_vals         = [10.000000, -3.846020, -1.023517, 0.000000]
    test_list.append(discadj_incomp_turb_NACA0012_sa)

    # Adjoint Incompressible Turbulent NACA 0012 SST
    discadj_incomp_turb_NACA0012_sst           = TestCase('discadj_incomp_turb_NACA0012_sst')
    discadj_incomp_turb_NACA0012_sst.cfg_dir   = "disc_adj_incomp_rans/naca0012"
    discadj_incomp_turb_NACA0012_sst.cfg_file  = "turb_naca0012_sst.cfg"
    discadj_incomp_turb_NACA0012_sst.test_iter = 10
    discadj_incomp_turb_NACA0012_sst.test_vals         = [-4.294502, -3.069650, -7.086569, 0.000000, -1.151213]
    test_list.append(discadj_incomp_turb_NACA0012_sst)

    # Adjoint Incompressible Turbulent Morse swirling jet, SA, one-cell periodic wedge
    discadj_incomp_turb_morse_swirl_jet           = TestCase('discadj_incomp_turb_morse_swirl_jet')
    discadj_incomp_turb_morse_swirl_jet.cfg_dir   = "incomp_rans/morse_swirl_jet"
    discadj_incomp_turb_morse_swirl_jet.cfg_file  = "morse_sa_adjoint.cfg"
    discadj_incomp_turb_morse_swirl_jet.test_iter = 10
    discadj_incomp_turb_morse_swirl_jet.test_vals = [10.000000, -5.548801, -3.649226, -1.128723]
    discadj_incomp_turb_morse_swirl_jet.test_vals_aarch64 = [10.000000, -5.548813, -3.649165, -1.128723]
    test_list.append(discadj_incomp_turb_morse_swirl_jet)

    ####################################################################
    ###  Disc. Adj. Axisymmetric RANS                                ###
    ####################################################################

    # Adjoint Axisymmetric RANS
    discadj_axisymmetric_rans_nozzle            = TestCase('discadj_axisymmetric_rans')
    discadj_axisymmetric_rans_nozzle.cfg_dir    = "axisymmetric_rans/air_nozzle"
    discadj_axisymmetric_rans_nozzle.cfg_file   = "air_nozzle_restart.cfg"
    discadj_axisymmetric_rans_nozzle.test_iter  = 10
    discadj_axisymmetric_rans_nozzle.test_vals = [9.738539, 5.135055, 7.100324, 2.487206]
    discadj_axisymmetric_rans_nozzle.no_restart = True
    test_list.append(discadj_axisymmetric_rans_nozzle)

    #######################################################
    ### Unsteady Disc. adj. compressible RANS           ###
    #######################################################

    # Turbulent Cylinder
    discadj_cylinder           = TestCase('unsteady_cylinder')
    discadj_cylinder.cfg_dir   = "disc_adj_rans/cylinder"
    discadj_cylinder.cfg_file  = "cylinder.cfg"
    discadj_cylinder.test_iter = 9
    discadj_cylinder.test_vals = [1.639372, -2.834293, -0.009538, 0.000020]
    discadj_cylinder.unsteady  = True
    test_list.append(discadj_cylinder)

    ##############################################################
    ### Unsteady Disc. adj. compressible RANS Windowed Average ###
    ##############################################################

    # Turbulent Cylinder
    discadj_cylinder           = TestCase('unsteady_cylinder_windowed_average_AD')
    discadj_cylinder.cfg_dir   = "disc_adj_rans/cylinder"
    discadj_cylinder.cfg_file  = "cylinder_Windowing_AD.cfg"
    discadj_cylinder.test_iter = 9
    discadj_cylinder.test_vals = [2.183361]
    discadj_cylinder.unsteady  = True
    test_list.append(discadj_cylinder)

    ##############################################################
    ### Unsteady Disc. adj. compressible RANS Windowed Average ###
    ##############################################################

    # Turbulent Cylinder
    discadj_cylinder           = TestCase('unsteady_cylinder_windowed_average')
    discadj_cylinder.cfg_dir   = "disc_adj_rans/cylinder"
    discadj_cylinder.cfg_file  = "cylinder_Windowing.cfg"
    discadj_cylinder.test_iter = 6
    discadj_cylinder.test_vals = [0.238134, -0.000245, 1.926672, -0.000097, 1.062800]
    discadj_cylinder.tol       = 0.0001
    discadj_cylinder.command   = TestCase.Command("mpirun -n 2", "SU2_CFD_DIRECTDIFF")
    discadj_cylinder.unsteady  = True
    test_list.append(discadj_cylinder)

    ##########################################################################
    ### Unsteady Disc. adj. compressible RANS DualTimeStepping 1st order   ###
    ##########################################################################

    # Turbulent Cylinder
    discadj_DT_1ST_cylinder           = TestCase('unsteady_cylinder_DT_1ST')
    discadj_DT_1ST_cylinder.cfg_dir   = "disc_adj_rans/cylinder_DT_1ST"
    discadj_DT_1ST_cylinder.cfg_file  = "cylinder.cfg"
    discadj_DT_1ST_cylinder.test_iter = 9
    discadj_DT_1ST_cylinder.test_vals = [1.196414, -3.339029, -0.006212, 0.000020]
    discadj_DT_1ST_cylinder.unsteady  = True
    test_list.append(discadj_DT_1ST_cylinder)

    ######################################################
    ### Unsteady Disc. adj. compressible pitching NACA ###
    ######################################################

    # compressible pitching NACA0012
    discadj_pitchingNACA0012           = TestCase('pitchingNACA0012')
    discadj_pitchingNACA0012.cfg_dir   = "disc_adj_euler/naca0012_pitching"
    discadj_pitchingNACA0012.cfg_file  = "inv_NACA0012_pitching.cfg"
    discadj_pitchingNACA0012.test_iter = 4
    discadj_pitchingNACA0012.test_vals = [-1.081610, -1.545200, -0.006287, 0.000011]
    discadj_pitchingNACA0012.tol = 0.01
    discadj_pitchingNACA0012.unsteady  = True
    test_list.append(discadj_pitchingNACA0012)

    # Aeroelastic NACA64A010, writes the flow files for the adjoint case below
    aeroelastic_primal           = TestCase('aeroelastic_NACA64A010_primal')
    aeroelastic_primal.cfg_dir   = "aeroelastic"
    aeroelastic_primal.cfg_file  = "aeroelastic_NACA64A010_primal.cfg"
    aeroelastic_primal.test_iter = 4
    aeroelastic_primal.test_vals = [-1.731729, 4.191910, 0.098672, 0.025428, -0.006316, -0.000907]
    aeroelastic_primal.command   = TestCase.Command("mpirun -n 2", "SU2_CFD")
    aeroelastic_primal.unsteady  = True
    test_list.append(aeroelastic_primal)

    # Adjoint of the aeroelastic NACA64A010, the grid deforms in time (test depends on "aeroelastic_NACA64A010_primal")
    discadj_aeroelastic           = TestCase('discadj_aeroelastic_NACA64A010')
    discadj_aeroelastic.cfg_dir   = "aeroelastic"
    discadj_aeroelastic.cfg_file  = "aeroelastic_NACA64A010_ad.cfg"
    discadj_aeroelastic.test_iter = 2
    discadj_aeroelastic.test_vals = [-3.326583, -8.873864, 2.234100]
    discadj_aeroelastic.unsteady  = True
    test_list.append(discadj_aeroelastic)

    #######################################################
    ### Disc. adj. multizone interfaces                 ###
    #######################################################

    # Mixing plane interface
    discadj_mixing_plane           = TestCase('discadj_mixing_plane')
    discadj_mixing_plane.cfg_dir   = "disc_adj_ffi/mixing_plane"
    discadj_mixing_plane.cfg_file  = "circles.cfg"
    discadj_mixing_plane.test_iter = 10
    discadj_mixing_plane.test_vals = [10.000000, -4.714607, -4.479606]
    test_list.append(discadj_mixing_plane)

    # Sliding interface
    discadj_sliding_interface           = TestCase('discadj_sliding_interface')
    discadj_sliding_interface.cfg_dir   = "disc_adj_ffi/sliding_interface"
    discadj_sliding_interface.cfg_file  = "circles.cfg"
    discadj_sliding_interface.test_iter = 10
    discadj_sliding_interface.test_vals = [10.000000, -4.403529, -4.419435]
    test_list.append(discadj_sliding_interface)

    # Primal of a static, a rotating and a rotating-frame zone, writes the solution files used by the adjoint test below
    rot_cylinders_primal           = TestCase('rot_cylinders_primal')
    rot_cylinders_primal.cfg_dir   = "sliding_interface/rotating_cylinders"
    rot_cylinders_primal.cfg_file  = "rot_cylinders_primal.cfg"
    rot_cylinders_primal.test_iter = 4
    rot_cylinders_primal.test_vals = [1.416450, 1.844549, 2.024864]
    rot_cylinders_primal.command   = TestCase.Command("mpirun -n 2", "SU2_CFD")
    rot_cylinders_primal.multizone = True
    rot_cylinders_primal.unsteady  = True
    test_list.append(rot_cylinders_primal)

    # Adjoint of a static, a rotating and a rotating-frame zone (test depends on "rot_cylinders_primal")
    discadj_rot_cylinders           = TestCase('discadj_rot_cylinders')
    discadj_rot_cylinders.cfg_dir   = "sliding_interface/rotating_cylinders"
    discadj_rot_cylinders.cfg_file  = "rot_cylinders_ad.cfg"
    discadj_rot_cylinders.test_iter = 2
    discadj_rot_cylinders.test_vals = [-6.805407, -7.160261, -7.418582]
    discadj_rot_cylinders.multizone = True
    discadj_rot_cylinders.unsteady  = True
    test_list.append(discadj_rot_cylinders)

    # Primal of two rotating boxes, 3D weighted average, writes the solution files used by the adjoint test below
    quad_interface_rigid           = TestCase('quad_interface_rigid')
    quad_interface_rigid.cfg_dir   = "sliding_interface/quad_interface"
    quad_interface_rigid.cfg_file  = "quad_interface_rigid.cfg"
    quad_interface_rigid.test_iter = 4
    quad_interface_rigid.test_vals = [0.945714, 1.079098]
    quad_interface_rigid.command   = TestCase.Command("mpirun -n 2", "SU2_CFD")
    quad_interface_rigid.multizone = True
    quad_interface_rigid.unsteady  = True
    test_list.append(quad_interface_rigid)

    # Adjoint of two rotating boxes, 3D weighted average (test depends on "quad_interface_rigid")
    discadj_quad_interface           = TestCase('discadj_quad_interface')
    discadj_quad_interface.cfg_dir   = "sliding_interface/quad_interface"
    discadj_quad_interface.cfg_file  = "quad_interface_rigid_ad.cfg"
    discadj_quad_interface.test_iter = 2
    discadj_quad_interface.test_vals = [-6.503152, -6.681383]
    discadj_quad_interface.multizone = True
    discadj_quad_interface.unsteady  = True
    test_list.append(discadj_quad_interface)

    #######################################################
    ### Disc. adj. turbomachinery                       ###
    #######################################################

    # Transonic Stator 2D
    discadj_trans_stator           = TestCase('transonic_stator')
    discadj_trans_stator.cfg_dir   = "disc_adj_turbomachinery/transonic_stator_2D"
    discadj_trans_stator.cfg_file  = "transonic_stator.cfg"
    discadj_trans_stator.test_iter = 79
    discadj_trans_stator.test_vals = [79.000000, -5.943370, -8.884298, -8.579467, -12.057806]
    test_list.append(discadj_trans_stator)

    # Axial stage 2D
    discadj_axial_stage           = TestCase('axial_stage_2D')
    discadj_axial_stage.cfg_dir   = "disc_adj_turbomachinery/axial_stage_2D"
    discadj_axial_stage.cfg_file  = "Axial_stage2D.cfg"
    discadj_axial_stage.test_iter = 79
    discadj_axial_stage.test_vals = [79.000000, -6.500066, -6.635655]
    test_list.append(discadj_axial_stage)

    ###################################
    ### Structural Adjoint          ###
    ###################################

    # Structural model
    discadj_fea           = TestCase('discadj_fea')
    discadj_fea.cfg_dir   = "disc_adj_fea"
    discadj_fea.cfg_file  = "configAD_fem.cfg"
    discadj_fea.test_iter = 4
    discadj_fea.test_vals         = [-2.849677, -3.238583, -0.000364, -8.708700]
    discadj_fea.test_vals_aarch64 = [-2.849661, -3.238538, -0.000364, -8.708700] #last 4 columns
    test_list.append(discadj_fea)

    # Thermoelastic problem
    # Derivative of heat flux wrt Poisson's ratio (due to increase in cross section) verified via finite differences.
    discadj_thermoelastic = TestCase('discadj_thermoelastic')
    discadj_thermoelastic.cfg_dir = "fea_fsi/ThermalBeam_3d"
    discadj_thermoelastic.cfg_file = "configBeamNonlinear_3d_ad.cfg"
    discadj_thermoelastic.test_iter = 10
    discadj_thermoelastic.test_vals = [-5.355530, -5.293381, -6.164472, -6.433864, 43, -4.049760, 27, -4.164193, 0, 0.192640, 0]
    test_list.append(discadj_thermoelastic)

    ###################################
    ### Disc. adj. heat             ###
    ###################################

    # Discrete adjoint for heated cylinder
    discadj_heat           = TestCase('discadj_heat')
    discadj_heat.cfg_dir   = "disc_adj_heat"
    discadj_heat.cfg_file  = "disc_adj_heat.cfg"
    discadj_heat.test_iter = 10
    discadj_heat.test_vals = [-2.344276, 0.759978, 0.000000, -3.967600]
    test_list.append(discadj_heat)

    ###################################
    ### Coupled FSI Adjoint         ###
    ###################################

    # Legacy driver
    discadj_fsi           = TestCase('discadj_fsi')
    discadj_fsi.cfg_dir   = "disc_adj_fsi"
    discadj_fsi.cfg_file  = "config.cfg"
    discadj_fsi.test_iter = 9
    discadj_fsi.test_vals = [-3.166421, -4.160938, 0.000439, -1.061900]
    test_list.append(discadj_fsi)

    # Multi physics framework
    discadj_fsi2           = TestCase('discadj_fsi_airfoil')
    discadj_fsi2.cfg_dir   = "disc_adj_fsi/Airfoil_2d"
    discadj_fsi2.cfg_file  = "config.cfg"
    discadj_fsi2.test_iter = 8
    discadj_fsi2.test_vals         = [-4.139885, 1.365904, -3.864241, 0.295450, 3.839800]
    discadj_fsi2.test_vals_aarch64 = [-4.139883, 1.366024, -3.864241, 0.295450, 3.839800]
    discadj_fsi2.tol       = 0.00001
    test_list.append(discadj_fsi2)

    ###################################
    ### Coupled CHT Adjoint         ###
    ###################################

    # Coupled discrete adjoint for heatflux in heated cylinder array
    discadj_cht           = TestCase('discadj_cht')
    discadj_cht.cfg_dir   = "coupled_cht/disc_adj_incomp_2d"
    discadj_cht.cfg_file  = "cht_2d_3cylinders.cfg"
    discadj_cht.test_iter = 10
    discadj_cht.test_vals = [-6.308199, -3.086021, -3.086022, -3.086022]
    test_list.append(discadj_cht)

    # 2D DA cht streamwise periodic case, 2 zones, avg temp objective
    da_sp_pinArray_cht_2d_dp_hf           = TestCase('da_sp_pinArray_cht_2d_dp_hf')
    da_sp_pinArray_cht_2d_dp_hf.cfg_dir   = "incomp_navierstokes/streamwise_periodic/chtPinArray_2d"
    da_sp_pinArray_cht_2d_dp_hf.cfg_file  = "DA_configMaster.cfg"
    da_sp_pinArray_cht_2d_dp_hf.test_iter = 100
    da_sp_pinArray_cht_2d_dp_hf.tol = 5e-4
    da_sp_pinArray_cht_2d_dp_hf.test_vals = [-11.620815, -6.488915, -13.316583]
    da_sp_pinArray_cht_2d_dp_hf.multizone = True
    test_list.append(da_sp_pinArray_cht_2d_dp_hf)

    # 2D DA cht streamwise periodic case, 2 zones, PressureDrop objective, additional pressure drop adjoint equation
    da_sp_pinArray_cht_2d_mf           = TestCase('da_sp_pinArray_cht_2d_mf')
    da_sp_pinArray_cht_2d_mf.cfg_dir   = "incomp_navierstokes/streamwise_periodic/dp-adjoint_chtPinArray_2d"
    da_sp_pinArray_cht_2d_mf.cfg_file  = "configMaster.cfg"
    da_sp_pinArray_cht_2d_mf.test_iter = 100
    da_sp_pinArray_cht_2d_mf.test_vals = [-4.544489, -1.200740, -1.451677, -0.809551, -5.998322, -15.723654, -49.833480]
    da_sp_pinArray_cht_2d_mf.multizone = True
    test_list.append(da_sp_pinArray_cht_2d_mf)

    # 2D unsteady CHT vortex shedding at RE=200. TAVG_Temperature OF
    da_unsteadyCHT_cylinder           = TestCase('da_unsteadyCHT_cylinder')
    da_unsteadyCHT_cylinder.cfg_dir   = "coupled_cht/disc_adj_unsteadyCHT_cylinder"
    da_unsteadyCHT_cylinder.cfg_file  = "chtMaster.cfg"
    da_unsteadyCHT_cylinder.test_iter = 2
    da_unsteadyCHT_cylinder.tol = 2e-5
    da_unsteadyCHT_cylinder.test_vals         = [-8.479629, -9.239920, -9.234868, -15.934511, -13.662008, 0.000000, 10.627000, 0.295190]
    da_unsteadyCHT_cylinder.unsteady  = True
    da_unsteadyCHT_cylinder.multizone = True
    test_list.append(da_unsteadyCHT_cylinder)

    ##################################
    ### Disc. adj. flamelet solver ###
    ##################################

    # 2D planar laminar premixed flame on isothermal burner (restart)
    discadj_flamelet_ch4_hx                  = TestCase('discadj_flamelet_ch4_hx')
    discadj_flamelet_ch4_hx.cfg_dir          = "flamelet/02_laminar_premixed_ch4_flame_hx_ad"
    discadj_flamelet_ch4_hx.cfg_file         = "lam_prem_ch4_hx_ad.cfg"
    discadj_flamelet_ch4_hx.multizone        = False
    discadj_flamelet_ch4_hx.test_iter        = 10
    discadj_flamelet_ch4_hx.test_vals = [-9.079012, -9.032987, -9.517245, -7.478949, -15.369708, -6.169865, -18.876518]
    test_list.append(discadj_flamelet_ch4_hx)

    # 2D planar laminar premixed flame on isothermal burner with conjugate heat transfer (restart)
    discadj_flamelet_ch4_cht                  = TestCase('discadj_flamelet_ch4_cht')
    discadj_flamelet_ch4_cht.cfg_dir          = "flamelet/04_laminar_premixed_ch4_flame_cht_ad"
    discadj_flamelet_ch4_cht.cfg_file         = "lam_prem_ch4_cht_ad_master.cfg"
    discadj_flamelet_ch4_cht.multizone        = True
    discadj_flamelet_ch4_cht.test_iter        = 10
    discadj_flamelet_ch4_cht.test_vals        = [-1.545086, 0.628721, -6.533534, -18.651002, -18.648552, -3.794724, -6.572494, 11.000000]
    test_list.append(discadj_flamelet_ch4_cht)

    ######################################
    ### RUN TESTS                      ###
    ######################################

    # set suitable defaults unless something else has been specified
    # command: "mpirun -n 2 SU2_CFD_AD"
    # timeout: 1600
    # tol:     0.00001
    for test in test_list:
        if test.command.empty():
            test.command = TestCase.Command("mpirun -n 2", "SU2_CFD_AD")
        if test.timeout == 0:
            test.timeout = 1600
        if test.tol == 0.0:
            test.tol = 0.00001

    pass_list = [ test.run_test() for test in test_list ]

    ################################################
    ### Gradient check (dot) for flamelet solver ###
    ################################################

    # 2D planar laminar premixed flame on isothermal burner (restart)
    # This test restarts on the output of test discadj_flamelet_ch4_hx and
    # will only pass if test discadj_flamelet_ch4_hx passes.
    dot_flamelet_ch4_hx                  = TestCase('dot_flamelet_ch4_hx')
    dot_flamelet_ch4_hx.cfg_dir          = "flamelet/02_laminar_premixed_ch4_flame_hx_ad"
    dot_flamelet_ch4_hx.cfg_file         = "lam_prem_ch4_hx_dot.cfg"
    dot_flamelet_ch4_hx.test_iter        = 10
    dot_flamelet_ch4_hx.command          = TestCase.Command("mpirun -n 2", "SU2_DOT_AD")
    dot_flamelet_ch4_hx.timeout          = 20000
    dot_flamelet_ch4_hx.reference_file   = "of_grad.csv.ref"
    dot_flamelet_ch4_hx.test_file        = "of_grad.csv"
    dot_flamelet_ch4_hx.comp_threshold   = 1e-6
    dot_flamelet_ch4_hx.tol_file_percent = 0.1
    pass_list.append(dot_flamelet_ch4_hx.run_filediff())
    test_list.append(dot_flamelet_ch4_hx)

    # 2D planar laminar premixed flame on isothermal burner with conjugate heat transfer (restart)
    # This test restarts on the output of test discadj_flamelet_ch4_cht and
    # will only pass if test discadj_flamelet_ch4_cht passes.
    dot_flamelet_ch4_cht                  = TestCase('dot_flamelet_ch4_cht')
    dot_flamelet_ch4_cht.cfg_dir          = "flamelet/04_laminar_premixed_ch4_flame_cht_ad"
    dot_flamelet_ch4_cht.cfg_file         = "lam_prem_ch4_cht_dot_master.cfg"
    dot_flamelet_ch4_cht.multizone        = True
    dot_flamelet_ch4_cht.test_iter        = 10
    dot_flamelet_ch4_cht.command          = TestCase.Command("mpirun -n 2", "SU2_DOT_AD")
    dot_flamelet_ch4_cht.timeout          = 20000
    dot_flamelet_ch4_cht.reference_file   = "of_grad.csv.ref"
    dot_flamelet_ch4_cht.test_file        = "of_grad.csv"
    dot_flamelet_ch4_cht.comp_threshold   = 1e-6
    dot_flamelet_ch4_cht.tol_file_percent = 0.1
    pass_list.append(dot_flamelet_ch4_cht.run_filediff())
    test_list.append(dot_flamelet_ch4_cht)

    ##################################################
    ### Structural Adjoint - Topology Optimization ###
    ##################################################

    # test discrete_adjoint.py
    discadj_topol_optim = TestCase('discadj_topol_optim')
    discadj_topol_optim.cfg_dir = "fea_topology"
    discadj_topol_optim.cfg_file  = "config.cfg"
    discadj_topol_optim.test_iter = 0
    discadj_topol_optim.command = TestCase.Command("mpirun -n 2", "SU2_CFD_AD")
    discadj_topol_optim.timeout   = 1600
    discadj_topol_optim.reference_file         = "grad_ref_node.dat.ref"
    discadj_topol_optim.reference_file_aarch64 = "grad_ref_node_aarch64.dat.ref"
    discadj_topol_optim.test_file = "grad_ref_node.dat"
    pass_list.append(discadj_topol_optim.run_filediff())
    test_list.append(discadj_topol_optim)

    ####################################################################################
    ### Unsteady Disc. adj. compressible RANS Windowed Average with restart solution ###
    ####################################################################################

    # NACA0012 Airfoil
    unsteady_naca0012           = TestCase('unsteady_NACA0012_restart_adjoint')
    unsteady_naca0012.cfg_dir   = "disc_adj_rans/naca0012"
    unsteady_naca0012.cfg_file  = "naca0012.cfg"
    unsteady_naca0012.test_iter = 14
    unsteady_naca0012.command   = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    unsteady_naca0012.timeout   = 1600
    unsteady_naca0012.reference_file = "of_grad_cd.csv.ref"
    unsteady_naca0012.test_file = "of_grad_cd.csv"
    unsteady_naca0012.unsteady  = True
    pass_list.append(unsteady_naca0012.run_filediff())
    test_list.append(unsteady_naca0012)

    ####################################################################################
    ### Unsteady Disc. adj. compressible RANS Windowed Average  only adjoint 		 ###
    ####################################################################################

    # NACA0012 Airfoil (Test depends on results of "unsteady_NACA0012_restart_adjoint")
    unsteady_naca0012           = TestCase('unsteady_NACA0012_adjoint_only')
    unsteady_naca0012.cfg_dir   = "disc_adj_rans/naca0012"
    unsteady_naca0012.cfg_file  = "naca0012.cfg"
    unsteady_naca0012.test_iter = 14
    unsteady_naca0012.command   = TestCase.Command(exec = "discrete_adjoint.py", param = "-m adj -f")
    unsteady_naca0012.timeout   = 1600
    unsteady_naca0012.reference_file = "of_grad_cd.csv.ref"
    unsteady_naca0012.test_file = "of_grad_cd.csv"
    unsteady_naca0012.unsteady  = True
    pass_list.append(unsteady_naca0012.run_filediff())
    test_list.append(unsteady_naca0012)

    ####################################################################
    ###  Python Wrapper                                              ###
    ####################################################################

    # FEA AD Flow Load Sensitivity
    pywrapper_FEA_AD_FlowLoad               = TestCase('pywrapper_FEA_AD_FlowLoad')
    pywrapper_FEA_AD_FlowLoad.cfg_dir       = "py_wrapper/disc_adj_fea/flow_load_sens"
    pywrapper_FEA_AD_FlowLoad.cfg_file      = "configAD_fem.cfg"
    pywrapper_FEA_AD_FlowLoad.test_iter     = 100
    pywrapper_FEA_AD_FlowLoad.test_vals     = [-0.13945587401785386, -0.5859858866132448, -0.00036377840086080694, -0.0031005670174756366] #last 4 columns
    pywrapper_FEA_AD_FlowLoad.command       = TestCase.Command("mpirun -n 2", "python", "run_adjoint.py --parallel -f")
    pywrapper_FEA_AD_FlowLoad.timeout       = 1600
    pywrapper_FEA_AD_FlowLoad.tol           = 0.000001
    pywrapper_FEA_AD_FlowLoad.new_output    = False
    test_list.append(pywrapper_FEA_AD_FlowLoad)
    pass_list.append(pywrapper_FEA_AD_FlowLoad.run_test())

    # FEA unsteady AD Load Sensitivity
    pywrapper_Unst_FEA_AD = TestCase('pywrapper_Unst_FEA_AD')
    pywrapper_Unst_FEA_AD.cfg_dir = "py_wrapper/custom_load_fea"
    pywrapper_Unst_FEA_AD.cfg_file = "config.cfg"
    pywrapper_Unst_FEA_AD.test_iter = 100
    pywrapper_Unst_FEA_AD.test_vals = [0.262441, 0.262444, 0.324361, 0.324640, -0.188221, -0.188238]
    pywrapper_Unst_FEA_AD.command = TestCase.Command("mpirun -n 2", "python", "run_ad.py")
    pywrapper_Unst_FEA_AD.timeout = 1600
    pywrapper_Unst_FEA_AD.tol = 0.00001
    pywrapper_Unst_FEA_AD.new_output = False
    test_list.append(pywrapper_Unst_FEA_AD)
    pass_list.append(pywrapper_Unst_FEA_AD.run_test())

    # Heat solver unsteady AD
    pywrapper_Unst_Heat_AD = TestCase('pywrapper_Unst_Heat_AD')
    pywrapper_Unst_Heat_AD.cfg_dir = "py_wrapper/custom_heat_flux"
    pywrapper_Unst_Heat_AD.cfg_file = "run_ad.py"
    pywrapper_Unst_Heat_AD.test_iter = 100
    pywrapper_Unst_Heat_AD.test_vals = [0.776365, 0.776430, 1.000003]
    pywrapper_Unst_Heat_AD.command = TestCase.Command("mpirun -n 2", "python", "run_ad.py")
    pywrapper_Unst_Heat_AD.timeout = 1600
    pywrapper_Unst_Heat_AD.tol = 0.00001
    pywrapper_Unst_Heat_AD.new_output = False
    test_list.append(pywrapper_Unst_Heat_AD)
    pass_list.append(pywrapper_Unst_Heat_AD.run_test())

    # Flow AD Mesh Displacement Sensitivity
    pywrapper_CFD_AD_MeshDisp               = TestCase('pywrapper_CFD_AD_MeshDisp')
    pywrapper_CFD_AD_MeshDisp.cfg_dir       = "py_wrapper/disc_adj_flow/mesh_disp_sens"
    pywrapper_CFD_AD_MeshDisp.cfg_file      = "configAD_flow.cfg"
    pywrapper_CFD_AD_MeshDisp.test_iter     = 1000
    pywrapper_CFD_AD_MeshDisp.test_vals     = [30.000000, -2.496452, 1.441022, 0.000000]
    pywrapper_CFD_AD_MeshDisp.command       = TestCase.Command("mpirun -n 2", "python", "run_adjoint.py --parallel -f")
    pywrapper_CFD_AD_MeshDisp.timeout       = 1600
    pywrapper_CFD_AD_MeshDisp.tol           = 0.000001
    pywrapper_CFD_AD_MeshDisp.new_output    = False
    test_list.append(pywrapper_CFD_AD_MeshDisp)
    pass_list.append(pywrapper_CFD_AD_MeshDisp.run_test())

    # Flow AD Mesh Displacement and Initial Coordinates Sensitivity
    pywrapper_wavy_wall_steady = TestCase('pywrapper_wavy_wall_steady')
    pywrapper_wavy_wall_steady.cfg_dir = "py_wrapper/wavy_wall"
    pywrapper_wavy_wall_steady.cfg_file = "run_steady.py"
    pywrapper_wavy_wall_steady.test_iter = 100
    pywrapper_wavy_wall_steady.test_vals = [-1.353007, 2.581051, -2.900574]
    pywrapper_wavy_wall_steady.command = TestCase.Command("mpirun -n 2", "python", "run_steady.py")
    pywrapper_wavy_wall_steady.timeout = 1600
    pywrapper_wavy_wall_steady.tol = 0.00001
    pywrapper_wavy_wall_steady.new_output = False
    test_list.append(pywrapper_wavy_wall_steady)
    pass_list.append(pywrapper_wavy_wall_steady.run_test())

    ####################################################################
    ###  Unsteady Disc. adj. compressible RANS restart optimization  ###
    ####################################################################

    # test shape_optimization.py
    naca_restart_shape_opt      = TestCase('restart_shape_optimization')
    naca_restart_shape_opt.cfg_dir    = "optimization_rans/naca0012"
    naca_restart_shape_opt.cfg_file   = "naca0012.cfg"
    naca_restart_shape_opt.test_iter  = 1
    naca_restart_shape_opt.test_vals  = [1.000000, 1.000000, 0.007047, 0.196668]
    naca_restart_shape_opt.command    = TestCase.Command(exec = "shape_optimization.py", param = "-f")
    naca_restart_shape_opt.timeout    = 1600
    naca_restart_shape_opt.tol       = 0.00001
    pass_list.append(naca_restart_shape_opt.run_opt())
    test_list.append(naca_restart_shape_opt)

    ####################################################################
    ###  Unsteady Disc. Adj. Coupled FSI                             ###
    ####################################################################

    # Unsteady multi physics framework
    dyn_discadj_fsi           = TestCase('dyn_discadj_fsi')
    dyn_discadj_fsi.cfg_dir   = "disc_adj_fsi/dyn_fsi"
    dyn_discadj_fsi.cfg_file  = "config.cfg"
    dyn_discadj_fsi.test_iter = 2
    dyn_discadj_fsi.command = TestCase.Command("mpirun -n 2", "SU2_CFD_AD")
    dyn_discadj_fsi.timeout   = 1600
    dyn_discadj_fsi.reference_file = "grad_dv.opt.ref"
    dyn_discadj_fsi.test_file = "grad_young.opt"
    dyn_discadj_fsi.comp_threshold = 1e-6
    dyn_discadj_fsi.tol_file_percent = 0.1
    dyn_discadj_fsi.unsteady  = True
    pass_list.append(dyn_discadj_fsi.run_filediff())
    test_list.append(dyn_discadj_fsi)

    ####################################################################
    ###  Sobolev Gradient Smoothing                                  ###
    ####################################################################

    # Sobolev gradient smoothing solver
    grad_smooth_oneram6           = TestCase('grad_smooth_sob')
    grad_smooth_oneram6.cfg_dir   = "grad_smooth/oneram6"
    grad_smooth_oneram6.cfg_file  = "ONERAM6_gradsmooth.cfg"
    grad_smooth_oneram6.test_iter = 2
    grad_smooth_oneram6.command   = TestCase.Command("mpirun -n 2", "SU2_DOT_AD")
    grad_smooth_oneram6.timeout   = 1600
    grad_smooth_oneram6.reference_file = "of_hess.dat.ref"
    grad_smooth_oneram6.reference_file_aarch64 = "of_hess_aarch64.dat.ref"
    grad_smooth_oneram6.test_file = "of_hess.dat"
    pass_list.append(grad_smooth_oneram6.run_filediff())
    test_list.append(grad_smooth_oneram6)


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
