#!/usr/bin/env python

## \file hybrid_regression.py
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
from TestCase import parse_args

def main():
    '''This program runs SU2 and ensures that the output matches specified values.
       This will be used to do checks when code is pushed to github
       to make sure nothing is broken. '''

    args = parse_args('Hybrid Regression Tests')

    test_list = []
    file_diff_list = []

    #######################
    ### Flamelet solver ###
    #######################

    # 2D planar laminar premixed methane flame on isothermal burner (restart)
    cfd_flamelet_ch4 = TestCase('cfd_flamelet_ch4')
    cfd_flamelet_ch4.cfg_dir = "flamelet/01_laminar_premixed_ch4_flame_cfd"
    cfd_flamelet_ch4.cfg_file = "lam_prem_ch4_cfd.cfg"
    cfd_flamelet_ch4.test_iter = 10
    cfd_flamelet_ch4.test_vals = [-10.540768, -12.636252, -5.648494, -13.455936, -17.235451, 95.802000]
    cfd_flamelet_ch4.new_output = True
    test_list.append(cfd_flamelet_ch4)

    ###################
    ### NEMO solver ###
    ###################

    # Exercise NEMO point loops in an OpenMP build, including the first time step.
    thermalbath           = TestCase('thermalbath')
    thermalbath.cfg_dir   = "nonequilibrium/thermalbath/finitechemistry"
    thermalbath.cfg_file  = "thermalbath.cfg"
    thermalbath.unsteady  = True
    thermalbath.test_iter = 10
    thermalbath.test_vals = [0.945997, 0.945997, -11.897761, -11.867806, -32.000000, 10.013239]
    thermalbath.timeout   = 60
    test_list.append(thermalbath)

    ##########################
    ### Compressible Euler ###
    ##########################

    # Channel
    channel           = TestCase('channel')
    channel.cfg_dir   = "euler/channel"
    channel.cfg_file  = "inv_channel_RK.cfg"
    channel.test_iter = 20
    channel.test_vals = [3.601531, 0.116605, 0.168986, 1.000000]
    test_list.append(channel)

    # Sharp wall wedge, the last value (speed at the tip) must be zero
    sharp_corner = TestCase('sharp_corner')
    sharp_corner.cfg_dir = "euler/sharp_corner"
    sharp_corner.cfg_file = "sharp_corner.cfg"
    sharp_corner.test_iter = 9
    sharp_corner.test_vals = [0.783803, 6.253844, 6.334815, 0.000000]
    test_list.append(sharp_corner)

    # NACA0012
    naca0012           = TestCase('naca0012')
    naca0012.cfg_dir   = "euler/naca0012"
    naca0012.cfg_file  = "inv_NACA0012_Roe.cfg"
    naca0012.test_iter = 20
    naca0012.test_vals = [-4.029205, -3.521852, 0.272095, 0.009425]
    test_list.append(naca0012)

    # Supersonic wedge
    wedge           = TestCase('wedge')
    wedge.cfg_dir   = "euler/wedge"
    wedge.cfg_file  = "inv_wedge_HLLC.cfg"
    wedge.test_iter = 20
    wedge.test_vals = [-4.286768, 1.443233, -0.249526, 0.043953]
    test_list.append(wedge)

    # ONERA M6 Wing
    oneram6           = TestCase('oneram6')
    oneram6.cfg_dir   = "euler/oneram6"
    oneram6.cfg_file  = "inv_ONERAM6.cfg"
    oneram6.test_iter = 10
    oneram6.test_vals = [0.277060, 0.006086]
    test_list.append(oneram6)

    # Fixed CL NACA0012
    fixedCL_naca0012           = TestCase('fixedcl_naca0012')
    fixedCL_naca0012.cfg_dir   = "fixed_cl/naca0012"
    fixedCL_naca0012.cfg_file  = "inv_NACA0012.cfg"
    fixedCL_naca0012.test_iter = 10
    fixedCL_naca0012.test_vals = [-3.935633, 1.578848, 0.300929, 0.019471]
    test_list.append(fixedCL_naca0012)

    # HYPERSONIC FLOW PAST BLUNT BODY
    bluntbody           = TestCase('bluntbody')
    bluntbody.cfg_dir   = "euler/bluntbody"
    bluntbody.cfg_file  = "blunt.cfg"
    bluntbody.test_iter = 20
    bluntbody.test_vals = [0.565173, 6.945846, 0.000171, 1.970669]
    test_list.append(bluntbody)

    ##########################
    ###  Compressible N-S  ###
    ##########################

    # Laminar flat plate
    flatplate           = TestCase('flatplate')
    flatplate.cfg_dir   = "navierstokes/flatplate"
    flatplate.cfg_file  = "lam_flatplate.cfg"
    flatplate.test_iter = 100
    flatplate.test_vals = [-8.237049, -2.763841, 0.001084, 0.036278, 2.361500, -2.325300, 0.000000, 0.000000]
    flatplate.test_vals_aarch64 = [-8.265382, -2.790578, 0.001084, 0.036280, 2.361500, -2.325300, 0.000000, 0.000000]
    test_list.append(flatplate)

    # Laminar flat plate with level-scheduled ILU
    flatplate_ilu_levels           = TestCase('flatplate_ilu_levels')
    flatplate_ilu_levels.cfg_dir   = "navierstokes/flatplate"
    flatplate_ilu_levels.cfg_file  = "lam_flatplate_ilu_levels.cfg"
    flatplate_ilu_levels.test_iter = 20
    flatplate_ilu_levels.test_vals = [-5.088985, 0.389237, 0.001151, 0.029938, 2.361000, -2.331000, 0.000000, 0.000000]
    test_list.append(flatplate_ilu_levels)

    # Same case on two ranks, for the level-scheduled ILU with halo points
    flatplate_ilu_levels_mpi           = TestCase('flatplate_ilu_levels_mpi')
    flatplate_ilu_levels_mpi.cfg_dir   = "navierstokes/flatplate"
    flatplate_ilu_levels_mpi.cfg_file  = "lam_flatplate_ilu_levels.cfg"
    flatplate_ilu_levels_mpi.test_iter = 20
    flatplate_ilu_levels_mpi.test_vals = [-5.335171, 0.143048, 0.001147, 0.029444, 2.361100, -2.331700, 0.000000, 0.000000]
    flatplate_ilu_levels_mpi.command   = TestCase.Command("mpirun --bind-to none -n 2", "SU2_CFD", "-t 2")
    flatplate_ilu_levels_mpi.enabled_with_tsan = False
    test_list.append(flatplate_ilu_levels_mpi)

    # Laminar cylinder (steady)
    cylinder           = TestCase('cylinder')
    cylinder.cfg_dir   = "navierstokes/cylinder"
    cylinder.cfg_file  = "lam_cylinder.cfg"
    cylinder.test_iter = 25
    cylinder.test_vals = [-8.662301, -3.178906, 0.040399, 1.616108, 0.000000]
    test_list.append(cylinder)

    # Laminar cylinder (low Mach correction)
    cylinder_lowmach           = TestCase('cylinder_lowmach')
    cylinder_lowmach.cfg_dir   = "navierstokes/cylinder"
    cylinder_lowmach.cfg_file  = "cylinder_lowmach.cfg"
    cylinder_lowmach.test_iter = 25
    cylinder_lowmach.test_vals = [-8.731352, -3.269256, 0.317748, 1.767829, 0.000000]
    test_list.append(cylinder_lowmach)

    # 2D Poiseuille flow (body force driven with periodic inlet / outlet)
    poiseuille           = TestCase('poiseuille')
    poiseuille.cfg_dir   = "navierstokes/poiseuille"
    poiseuille.cfg_file  = "lam_poiseuille.cfg"
    poiseuille.test_iter = 10
    poiseuille.test_vals = [-7.595535, -6.993332, 0.007670, 13.591507, 0]
    test_list.append(poiseuille)

    # 2D Poiseuille flow (inlet profile file)
    poiseuille_profile           = TestCase('poiseuille_profile')
    poiseuille_profile.cfg_dir   = "navierstokes/poiseuille"
    poiseuille_profile.cfg_file  = "profile_poiseuille.cfg"
    poiseuille_profile.test_iter = 10
    poiseuille_profile.test_vals         = [-12.004259, -7.638565, -0.000000, 2.089953]
    poiseuille_profile.test_vals_aarch64 = [-12.004085, -7.637685, -0.000000, 2.089953]
    test_list.append(poiseuille_profile)

    # Streamwise periodic pressure-drop update with two OpenMP threads.
    sp_massflow_box = TestCase('sp_massflow_box')
    sp_massflow_box.cfg_dir = "incomp_navierstokes/streamwise_periodic"
    sp_massflow_box.cfg_file = "massflow_box.cfg"
    sp_massflow_box.test_iter = 4
    sp_massflow_box.test_vals = [-4.914357, 0.248162, -0.092770]
    test_list.append(sp_massflow_box)

    # 2D Rotational Periodic
    periodic2d           = TestCase('periodic2d')
    periodic2d.cfg_dir   = "navierstokes/periodic2D"
    periodic2d.cfg_file  = "config.cfg"
    periodic2d.test_iter = 1400
    periodic2d.test_vals = [-10.314544, -8.056213, -7.708669, -4.833053, -1.059806, -2953.400000]
    test_list.append(periodic2d)

    ##########################
    ### Compressible RANS  ###
    ##########################

    # RAE2822 SA
    rae2822_sa           = TestCase('rae2822_sa')
    rae2822_sa.cfg_dir   = "rans/rae2822"
    rae2822_sa.cfg_file  = "turb_SA_RAE2822.cfg"
    rae2822_sa.test_iter = 20
    rae2822_sa.test_vals = [-2.935132, -5.306940, 0.801568, 0.019639, 1000.000000]
    test_list.append(rae2822_sa)

    # RAE2822 SST
    rae2822_sst           = TestCase('rae2822_sst')
    rae2822_sst.cfg_dir   = "rans/rae2822"
    rae2822_sst.cfg_file  = "turb_SST_RAE2822.cfg"
    rae2822_sst.test_iter = 20
    rae2822_sst.test_vals = [-1.446125, 5.877611, 0.598661, 0.025366, 100.000000]
    test_list.append(rae2822_sst)

    # RAE2822 SST_SUST
    rae2822_sst_sust           = TestCase('rae2822_sst_sust')
    rae2822_sst_sust.cfg_dir   = "rans/rae2822"
    rae2822_sst_sust.cfg_file  = "turb_SST_SUST_RAE2822.cfg"
    rae2822_sst_sust.test_iter = 20
    rae2822_sst_sust.test_vals = [-2.468337, 5.844807, 0.494139, 0.041743]
    test_list.append(rae2822_sst_sust)

    # Flat plate
    turb_flatplate           = TestCase('turb_flatplate')
    turb_flatplate.cfg_dir   = "rans/flatplate"
    turb_flatplate.cfg_file  = "turb_SA_flatplate.cfg"
    turb_flatplate.test_iter = 20
    turb_flatplate.test_vals = [-0.187365, 0.003696, 10.000000, -1.401064]
    turb_flatplate.test_vals_aarch64 = [-0.187373, 0.003723, 10.000000, -1.444705]
    test_list.append(turb_flatplate)

    # ONERA M6 Wing
    turb_oneram6           = TestCase('turb_oneram6')
    turb_oneram6.cfg_dir   = "rans/oneram6"
    turb_oneram6.cfg_file  = "turb_ONERAM6.cfg"
    turb_oneram6.test_iter = 10
    turb_oneram6.test_vals = [-2.420036, -6.632013, 0.238584, 0.159689, 0.000000]
    test_list.append(turb_oneram6)

    # NACA0012 (SA, FUN3D finest grid results: CL=1.0983, CD=0.01242)
    turb_naca0012_sa           = TestCase('turb_naca0012_sa')
    turb_naca0012_sa.cfg_dir   = "rans/naca0012"
    turb_naca0012_sa.cfg_file  = "turb_NACA0012_sa.cfg"
    turb_naca0012_sa.test_iter = 5
    turb_naca0012_sa.test_vals = [-12.037943, -16.332090, 1.080346, 0.018385, 20.000000, -2.873615, 0.000000, -14.250271, 0.000000]
    turb_naca0012_sa.test_vals_aarch64 = [-12.038021, -16.332088, 1.080346, 0.018385, 20.000000, -2.873614, 0.000000, -14.250270, 0.000000]
    test_list.append(turb_naca0012_sa)

    # NACA0012 (SST, FUN3D finest grid results: CL=1.0840, CD=0.01253)
    turb_naca0012_sst           = TestCase('turb_naca0012_sst')
    turb_naca0012_sst.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    turb_naca0012_sst.test_iter = 10
    turb_naca0012_sst.test_vals = [-5.948964, -10.295280, -3.740014, 1.069295, 0.015905, -3.049395, 0.000000]
    test_list.append(turb_naca0012_sst)

    # NACA0012 (SST_SUST, FUN3D finest grid results: CL=1.0840, CD=0.01253)
    turb_naca0012_sst_sust           = TestCase('turb_naca0012_sst_sust')
    turb_naca0012_sst_sust.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_sust.cfg_file  = "turb_NACA0012_sst_sust.cfg"
    turb_naca0012_sst_sust.test_iter = 10
    turb_naca0012_sst_sust.test_vals = [-9.951719, -11.674782, -5.092203, 1.000888, 0.019126, -1.639021]
    test_list.append(turb_naca0012_sst_sust)

    # NACA0012 (SST, fixed values for turbulence quantities)
    turb_naca0012_sst_fixedvalues           = TestCase('turb_naca0012_sst_fixedvalues')
    turb_naca0012_sst_fixedvalues.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_fixedvalues.cfg_file  = "turb_NACA0012_sst_fixedvalues.cfg"
    turb_naca0012_sst_fixedvalues.test_iter = 10
    turb_naca0012_sst_fixedvalues.test_vals = [-5.192391, -10.448217, 0.773965, 1.022535, 0.040529, -2.383382]
    test_list.append(turb_naca0012_sst_fixedvalues)

    # NACA0012 (SST, explicit Euler for flow and turbulence equations)
    turb_naca0012_sst_expliciteuler           = TestCase('turb_naca0012_sst_expliciteuler')
    turb_naca0012_sst_expliciteuler.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_expliciteuler.cfg_file  = "turb_NACA0012_sst_expliciteuler.cfg"
    turb_naca0012_sst_expliciteuler.test_iter = 10
    turb_naca0012_sst_expliciteuler.test_vals = [-3.408464, -3.157224, 3.743383, 1.124819, 0.501553, -16.000000]
    test_list.append(turb_naca0012_sst_expliciteuler)

    # PROPELLER
    propeller           = TestCase('propeller')
    propeller.cfg_dir   = "rans/propeller"
    propeller.cfg_file  = "propeller.cfg"
    propeller.test_iter = 10
    propeller.test_vals = [-3.389718, -8.410477, 0.000048, 0.056343]
    test_list.append(propeller)

    #######################################
    ### Axisymmetric Compressible RANS  ###
    #######################################

    # Axisymmetric air nozzle (transonic)
    axi_rans_air_nozzle_restart           = TestCase('axi_rans_air_nozzle_restart')
    axi_rans_air_nozzle_restart.cfg_dir   = "axisymmetric_rans/air_nozzle"
    axi_rans_air_nozzle_restart.cfg_file  = "air_nozzle_restart.cfg"
    axi_rans_air_nozzle_restart.test_iter = 10
    axi_rans_air_nozzle_restart.test_vals = [-5.066104, 0.510545, -1.715019, 2.920832, 0.000000]
    test_list.append(axi_rans_air_nozzle_restart)

    #################################
    ## Compressible RANS Restart  ###
    #################################

    # NACA0012 SST Multigrid restart
    turb_naca0012_sst_restart_mg           = TestCase('turb_naca0012_sst_restart_mg')
    turb_naca0012_sst_restart_mg.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_restart_mg.cfg_file  = "turb_NACA0012_sst_multigrid_restart.cfg"
    turb_naca0012_sst_restart_mg.test_iter = 20
    turb_naca0012_sst_restart_mg.ntest_vals = 5
    turb_naca0012_sst_restart_mg.test_vals = [-3.690079, -5.056964, 0.830560, -0.008732, 0.078127]
    test_list.append(turb_naca0012_sst_restart_mg)

    # Restart conversion SA to SST and SST to SA (RESTART_TURB_CONVERSION= YES) with OpenMP threads
    turb_sst_from_sa_conversion           = TestCase('turb_sst_from_sa_conversion')
    turb_sst_from_sa_conversion.cfg_dir   = "rans/naca0012"
    turb_sst_from_sa_conversion.cfg_file  = "turb_NACA0012_sst_from_sa_conversion.cfg"
    turb_sst_from_sa_conversion.test_iter = 1
    turb_sst_from_sa_conversion.test_vals = [-5.305026, -2.051054, 6.037524, 1.080128, 0.018261]
    test_list.append(turb_sst_from_sa_conversion)

    turb_sa_from_sst_conversion           = TestCase('turb_sa_from_sst_conversion')
    turb_sa_from_sst_conversion.cfg_dir   = "rans/naca0012"
    turb_sa_from_sst_conversion.cfg_file  = "turb_NACA0012_sa_from_sst_conversion.cfg"
    turb_sa_from_sst_conversion.test_iter = 1
    turb_sa_from_sst_conversion.test_vals = [-4.319613, -7.366448, 1.070527, 0.015773]
    test_list.append(turb_sa_from_sst_conversion)

    #############################
    ### Compressibele RANS UQ ###
    #############################

    # NACA0012 1c
    turb_naca0012_1c           = TestCase('turb_naca0012_1c')
    turb_naca0012_1c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_1c.cfg_file  = "turb_NACA0012_uq_1c.cfg"
    turb_naca0012_1c.test_iter = 10
    turb_naca0012_1c.test_vals = [-4.964592, 1.345541, 0.446116, -0.028431]
    turb_naca0012_1c.test_vals_aarch64 = [-4.976620, 1.345983, 0.433171, -0.033685]
    test_list.append(turb_naca0012_1c)

    # NACA0012 2c
    turb_naca0012_2c           = TestCase('turb_naca0012_2c')
    turb_naca0012_2c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_2c.cfg_file  = "turb_NACA0012_uq_2c.cfg"
    turb_naca0012_2c.test_iter = 10
    turb_naca0012_2c.test_vals = [-5.482845, 1.260731, 0.404913, -0.040185]
    turb_naca0012_2c.test_vals_aarch64 = [-5.482825, 1.260726, 0.403815, -0.040489]
    test_list.append(turb_naca0012_2c)

    # NACA0012 3c
    turb_naca0012_3c           = TestCase('turb_naca0012_3c')
    turb_naca0012_3c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_3c.cfg_file  = "turb_NACA0012_uq_3c.cfg"
    turb_naca0012_3c.test_iter = 10
    turb_naca0012_3c.test_vals         = [-5.583734, 1.228655, 0.379715, -0.046996]
    test_list.append(turb_naca0012_3c)

    # NACA0012 p1c1
    turb_naca0012_p1c1           = TestCase('turb_naca0012_p1c1')
    turb_naca0012_p1c1.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_p1c1.cfg_file  = "turb_NACA0012_uq_p1c1.cfg"
    turb_naca0012_p1c1.test_iter = 10
    turb_naca0012_p1c1.test_vals = [-5.165271, 1.279523, 0.549245, 0.011001]
    test_list.append(turb_naca0012_p1c1)

    # NACA0012 p1c2
    turb_naca0012_p1c2           = TestCase('turb_naca0012_p1c2')
    turb_naca0012_p1c2.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_p1c2.cfg_file  = "turb_NACA0012_uq_p1c2.cfg"
    turb_naca0012_p1c2.test_iter = 10
    turb_naca0012_p1c2.test_vals         = [-5.553200, 1.234059, 0.424687, -0.033345]
    turb_naca0012_p1c2.test_vals_aarch64 = [-5.553139, 1.234068, 0.424872, -0.033289]
    test_list.append(turb_naca0012_p1c2)

    ######################################
    ### Harmonic Balance               ###
    ######################################

    # Description of the regression test
    harmonic_balance           = TestCase('harmonic_balance')
    harmonic_balance.cfg_dir   = "harmonic_balance"
    harmonic_balance.cfg_file  = "HB.cfg"
    harmonic_balance.test_iter = 25
    harmonic_balance.test_vals = [-1.557067, 0.839846, 0.943957, 3.956421]
    test_list.append(harmonic_balance)

    # Turbulent pitching NACA 64a010 airfoil
    hb_rans_preconditioning           = TestCase('hb_rans_preconditioning')
    hb_rans_preconditioning.cfg_dir   = "harmonic_balance/hb_rans_preconditioning"
    hb_rans_preconditioning.cfg_file  = "davis.cfg"
    hb_rans_preconditioning.test_iter = 25
    hb_rans_preconditioning.test_vals = [-1.905726, 0.481933, 0.598405, 3.604655, -5.946206]
    test_list.append(hb_rans_preconditioning)

    #############################
    ### Incompressible Euler  ###
    #############################

    # NACA0012 Hydrofoil
    inc_euler_naca0012           = TestCase('inc_euler_naca0012')
    inc_euler_naca0012.cfg_dir   = "incomp_euler/naca0012"
    inc_euler_naca0012.cfg_file  = "incomp_NACA0012.cfg"
    inc_euler_naca0012.test_iter = 20
    inc_euler_naca0012.test_vals = [-6.668256, -5.851153, 0.531532, 0.008487]
    test_list.append(inc_euler_naca0012)

    # NACA0012 Hydrofoil, pressure-based. Exercises the OpenMP path of the Poisson
    # solver's boundary flux corrections (inlet, far-field, pressure outlet).
    inc_euler_naca0012_pb = TestCase('inc_euler_naca0012_pb')
    inc_euler_naca0012_pb.cfg_dir = "incomp_euler/naca0012"
    inc_euler_naca0012_pb.cfg_file = "incomp_pb_NACA0012.cfg"
    inc_euler_naca0012_pb.test_iter = 20
    inc_euler_naca0012_pb.test_vals = [-4.454835, -4.784268, 0.427448, 0.012084]
    test_list.append(inc_euler_naca0012_pb)

    # Laminar cylinder, pressure-based. Viscous counterpart of the hydrofoil above, so the
    # threaded momentum and Rhie-Chow stages run with wall markers present.
    inc_lam_cylinder_pb = TestCase('inc_lam_cylinder_pb')
    inc_lam_cylinder_pb.cfg_dir = "incomp_navierstokes/cylinder"
    inc_lam_cylinder_pb.cfg_file = "incomp_pb_cylinder.cfg"
    inc_lam_cylinder_pb.test_iter = 10
    inc_lam_cylinder_pb.test_vals = [-3.486562, -3.776813, 0.012619, 6.205610]
    test_list.append(inc_lam_cylinder_pb)

    # Laminar sphere, pressure-based. The only 3D pressure-based case, and the one where the
    # alpha_p reduction sums over a different set of Jacobian diagonals per thread.
    inc_lam_sphere_pb = TestCase('inc_lam_sphere_pb')
    inc_lam_sphere_pb.cfg_dir = "incomp_navierstokes/sphere"
    inc_lam_sphere_pb.cfg_file = "pb_sphere.cfg"
    inc_lam_sphere_pb.test_iter = 9
    inc_lam_sphere_pb.test_vals = [-6.104969, -2.307895, -2.481829, -2.570423, 0.189098, 170.764342, -6.128569]
    test_list.append(inc_lam_sphere_pb)

    # Heated cylinder, pressure-based, coupled energy equation and variable density.
    inc_poly_cylinder_pb = TestCase('inc_poly_cylinder_pb')
    inc_poly_cylinder_pb.cfg_dir = "incomp_navierstokes/cylinder"
    inc_poly_cylinder_pb.cfg_file = "pb_poly_cylinder.cfg"
    inc_poly_cylinder_pb.test_iter = 20
    inc_poly_cylinder_pb.test_vals = [-9.564374, -3.013394, 0.000161, 1.778555, -172.280000]
    test_list.append(inc_poly_cylinder_pb)

    # C-D nozzle with pressure inlet and mass flow outlet
    inc_nozzle           = TestCase('inc_nozzle')
    inc_nozzle.cfg_dir   = "incomp_euler/nozzle"
    inc_nozzle.cfg_file  = "inv_nozzle.cfg"
    inc_nozzle.test_iter = 20
    inc_nozzle.test_vals = [-6.121917, -5.432144, 0.000056, 0.125551]
    test_list.append(inc_nozzle)

    #############################
    ### Incompressible N-S    ###
    #############################

    # Laminar cylinder
    inc_lam_cylinder          = TestCase('inc_lam_cylinder')
    inc_lam_cylinder.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_lam_cylinder.cfg_file  = "incomp_cylinder.cfg"
    inc_lam_cylinder.test_iter = 10
    inc_lam_cylinder.test_vals = [-4.814160, -5.008238, 0.001269, 3.114987]
    test_list.append(inc_lam_cylinder)

    # Buoyancy-driven cavity
    inc_buoyancy          = TestCase('inc_buoyancy')
    inc_buoyancy.cfg_dir   = "incomp_navierstokes/buoyancy_cavity"
    inc_buoyancy.cfg_file  = "lam_buoyancy_cavity.cfg"
    inc_buoyancy.test_iter = 20
    inc_buoyancy.test_vals = [-3.857930, -3.067458, 1.332557, -17.659000]
    test_list.append(inc_buoyancy)

    # Laminar heated cylinder with polynomial fluid model
    inc_poly_cylinder          = TestCase('inc_poly_cylinder')
    inc_poly_cylinder.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_poly_cylinder.cfg_file  = "poly_cylinder.cfg"
    inc_poly_cylinder.test_iter = 20
    inc_poly_cylinder.test_vals = [-8.272294, -2.483143, 0.010839, 1.744938, -176.530000]
    test_list.append(inc_poly_cylinder)

    # X-coarse laminar bend as a mixed element CGNS test
    inc_lam_bend          = TestCase('inc_lam_bend')
    inc_lam_bend.cfg_dir   = "incomp_navierstokes/bend"
    inc_lam_bend.cfg_file  = "lam_bend.cfg"
    inc_lam_bend.test_iter = 10
    inc_lam_bend.test_vals = [-3.558795, -3.051040, -0.014118, 1.101254]
    test_list.append(inc_lam_bend)

    ############################
    ### Incompressible RANS  ###
    ############################

    # NACA0012, SA
    inc_turb_naca0012           = TestCase('inc_turb_naca0012')
    inc_turb_naca0012.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012.cfg_file  = "naca0012.cfg"
    inc_turb_naca0012.test_iter = 20
    inc_turb_naca0012.test_vals = [-4.758114, -10.974548, -0.000006, -0.028637, 4.000000, -4.016947, 2.000000, -4.490161]
    inc_turb_naca0012.test_vals_aarch64 = [-4.758114, -10.974548, -0.000006, -0.028637, 4.000000, -4.016890, 2.000000, -4.493209]
    test_list.append(inc_turb_naca0012)

    # NACA0012, SST_SUST
    inc_turb_naca0012_sst_sust           = TestCase('inc_turb_naca0012_sst_sust')
    inc_turb_naca0012_sst_sust.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012_sst_sust.cfg_file  = "naca0012_SST_SUST.cfg"
    inc_turb_naca0012_sst_sust.test_iter = 20
    inc_turb_naca0012_sst_sust.test_vals = [-7.170018, 0.332638, 0.000002, 0.312117]
    test_list.append(inc_turb_naca0012_sst_sust)

    # Weakly coupled heat equation
    inc_weakly_coupled = TestCase('inc_weakly_coupled')
    inc_weakly_coupled.cfg_dir = "disc_adj_heat"
    inc_weakly_coupled.cfg_file = "primal.cfg"
    inc_weakly_coupled.test_iter = 10
    inc_weakly_coupled.test_vals = [-18.106270, -16.302974, -16.484882, -15.006575, -17.858050, -14.024836, 5.609100]
    test_list.append(inc_weakly_coupled)

    ######################################
    ### Moving Wall                    ###
    ######################################

    # Lid-driven cavity
    cavity           = TestCase('cavity')
    cavity.cfg_dir   = "moving_wall/cavity"
    cavity.cfg_file  = "lam_cavity.cfg"
    cavity.test_iter = 25
    cavity.test_vals = [-7.889095, -2.430770, 0.013648, 0.005537]
    test_list.append(cavity)

    # Spinning cylinder
    spinning_cylinder           = TestCase('spinning_cylinder')
    spinning_cylinder.cfg_dir   = "moving_wall/spinning_cylinder"
    spinning_cylinder.cfg_file  = "spinning_cylinder.cfg"
    spinning_cylinder.test_iter = 25
    spinning_cylinder.test_vals = [-7.619825, -2.160591, 1.826564, 1.851522]
    spinning_cylinder.test_vals_aarch64 = [-7.614778, -2.155924, 1.805142, 1.891571]
    test_list.append(spinning_cylinder)

    ######################################
    ### Unsteady                       ###
    ######################################

    # Square cylinder
    square_cylinder           = TestCase('square_cylinder')
    square_cylinder.cfg_dir   = "unsteady/square_cylinder"
    square_cylinder.cfg_file  = "turb_square.cfg"
    square_cylinder.test_iter = 3
    square_cylinder.test_vals = [-2.560698, -1.175955, 0.062131, 1.399398, 2.220358, 1.399347, 2.218597, 0.000000]
    square_cylinder.unsteady  = True
    test_list.append(square_cylinder)

    # Gust
    sine_gust           = TestCase('sine_gust')
    sine_gust.cfg_dir   = "gust"
    sine_gust.cfg_file  = "inv_gust_NACA0012.cfg"
    sine_gust.test_iter = 5
    sine_gust.test_vals = [-1.977498, 3.481833, -0.012152, -0.004132]
    sine_gust.unsteady  = True
    test_list.append(sine_gust)

    # Cosine gust in z-direction
    cosine_gust           = TestCase('cosine_gust_zdir')
    cosine_gust.cfg_dir   = "gust"
    cosine_gust.cfg_file  = "cosine_gust_zdir.cfg"
    cosine_gust.test_iter = 79
    cosine_gust.test_vals = [-2.418805, 0.003015, -0.001242, 0.000500, -0.000592]
    cosine_gust.unsteady  = True
    cosine_gust.enabled_with_tsan = False
    test_list.append(cosine_gust)

    # Gust with mesh deformation
    gust_mesh_defo           = TestCase('gust_with_mesh_deformation')
    gust_mesh_defo.cfg_dir   = "gust"
    gust_mesh_defo.cfg_file  = "gust_with_mesh_deformation.cfg"
    gust_mesh_defo.test_iter = 6
    gust_mesh_defo.test_vals = [-1.844761, 0.001449, -0.000344]
    gust_mesh_defo.unsteady  = True
    gust_mesh_defo.enabled_with_tsan = False
    test_list.append(gust_mesh_defo)

    # Aeroelastic
    aeroelastic           = TestCase('aeroelastic')
    aeroelastic.cfg_dir   = "aeroelastic"
    aeroelastic.cfg_file  = "aeroelastic_NACA64A010.cfg"
    aeroelastic.test_iter = 2
    aeroelastic.test_vals = [-1.876631, 4.021082, 0.082347, 0.026939, -0.001638, -0.000130, -1.043994]
    aeroelastic.unsteady  = True
    aeroelastic.enabled_on_cpu_arch = ["x86_64"] # Requires AVX-capable architecture
    test_list.append(aeroelastic)

    # Delayed Detached Eddy Simulation
    ddes_flatplate        = TestCase('ddes_flatplate')
    ddes_flatplate.cfg_dir   = "ddes/flatplate"
    ddes_flatplate.cfg_file  = "ddes_flatplate.cfg"
    ddes_flatplate.test_iter = 10
    ddes_flatplate.test_vals = [-2.714713, -5.938404, -0.214960, 0.023758, 0.000000]
    ddes_flatplate.unsteady  = True
    test_list.append(ddes_flatplate)

    # Hybrid RANS/LES models on the ONERA M6 wing, restarting from a RANS solution
    ddes_oneram6_vals = {"sst_ddes": [-2.221793, -0.757252, 2.506767, 0.261418, 0.022680],
                         "sst_iddes": [-2.226164, 3.063400, 2.594601, 0.261433, 0.022683],
                         "sst_siddes": [-2.226164, 3.063400, 2.594653, 0.261418, 0.022680],
                         "sst_eddes": [-2.221791, 0.258731, 2.506752, 0.261418, 0.022680],
                         "sa_eddes": [-3.510006, -3.683557, 0.266420, 0.023471]}
    for model, vals in ddes_oneram6_vals.items():
        ddes_oneram6 = TestCase('ddes_oneram6_' + model)
        ddes_oneram6.cfg_dir = "ddes/oneram6"
        ddes_oneram6.cfg_file = "ddes_oneram6_" + model + ".cfg"
        ddes_oneram6.test_iter = 5
        ddes_oneram6.test_vals = vals
        ddes_oneram6.unsteady = True
        test_list.append(ddes_oneram6)

    # unsteady pitching NACA0015, SA
    unst_inc_turb_naca0015_sa           = TestCase('unst_inc_turb_naca0015_sa')
    unst_inc_turb_naca0015_sa.cfg_dir   = "unsteady/pitching_naca0015_rans_inc"
    unst_inc_turb_naca0015_sa.cfg_file  = "config_incomp_turb_sa.cfg"
    unst_inc_turb_naca0015_sa.test_iter = 1
    unst_inc_turb_naca0015_sa.test_vals = [-3.007258, -6.887901, 1.435511, 0.433955]
    unst_inc_turb_naca0015_sa.unsteady  = True
    test_list.append(unst_inc_turb_naca0015_sa)

    # unsteady pitching NACA0012, Euler, Deforming
    unst_deforming_naca0012           = TestCase('unst_deforming_naca0012')
    unst_deforming_naca0012.cfg_dir   = "disc_adj_euler/naca0012_pitching_def"
    unst_deforming_naca0012.cfg_file  = "inv_NACA0012_pitching_deform.cfg"
    unst_deforming_naca0012.test_iter = 5
    unst_deforming_naca0012.test_vals = [-3.666017, -3.794928, -3.717606, -3.149231]
    unst_deforming_naca0012.unsteady  = True
    unst_deforming_naca0012.enabled_with_tsan = False
    test_list.append(unst_deforming_naca0012)

    ######################################
    ### NICFD                          ###
    ######################################

    # Rarefaction shock wave edge_VW
    edge_VW           = TestCase('edge_VW')
    edge_VW.cfg_dir   = "nicf/edge"
    edge_VW.cfg_file  = "edge_VW.cfg"
    edge_VW.test_iter = 25
    edge_VW.test_vals = [-11.723639, -5.537067, -0.000009, 0.000000]
    edge_VW.test_vals_aarch64 = [-11.722592, -5.536173, -0.000009, 0.000000]
    test_list.append(edge_VW)

    # Rarefaction shock wave edge_PPR
    edge_PPR           = TestCase('edge_PPR')
    edge_PPR.cfg_dir   = "nicf/edge"
    edge_PPR.cfg_file  = "edge_PPR.cfg"
    edge_PPR.test_iter = 20
    edge_PPR.test_vals = [-10.993286, -4.827527, -0.000034, 0.000000]
    edge_PPR.test_vals_aarch64 = [-10.993511, -4.827731, -0.000034, 0.000000]
    test_list.append(edge_PPR)

    ######################################
    ### Turbomachinery                 ###
    ######################################

	# Jones APU Turbocharger restart
    Jones_tc_restart           = TestCase('jones_turbocharger_restart')
    Jones_tc_restart.cfg_dir   = "turbomachinery/APU_turbocharger"
    Jones_tc_restart.cfg_file  = "Jones_restart.cfg"
    Jones_tc_restart.test_iter = 5
    Jones_tc_restart.test_vals = [-0.147513, 0.287741, -8.178116, -2.484708, -7.128925, -1.875717, 73303.000000, 73303.000000, 0.020074, 82.376000]
    test_list.append(Jones_tc_restart)

    # 2D axial stage
    axial_stage2D           = TestCase('axial_stage2D')
    axial_stage2D.cfg_dir   = "turbomachinery/axial_stage_2D"
    axial_stage2D.cfg_file  = "Axial_stage2D.cfg"
    axial_stage2D.test_iter = 20
    axial_stage2D.test_vals = [1.165816, 1.601645, -2.927033, 2.574993, -2.531940, 3.010985, 106370.000000, 106370.000000, 5.726800, 64.384000]
    test_list.append(axial_stage2D)

    # 2D transonic stator restart
    transonic_stator_restart           = TestCase('transonic_stator_restart')
    transonic_stator_restart.cfg_dir   = "turbomachinery/transonic_stator_2D"
    transonic_stator_restart.cfg_file  = "transonic_stator_restart.cfg"
    transonic_stator_restart.test_iter = 20
    transonic_stator_restart.test_vals         = [-4.363520, -2.484348, -2.078340, 1.730610, -1.464945, 3.223265, -471620.000000, 94.839000, -0.070684, 1184.300000, 592.290000, 592.010000, 2753800.000000, 1386900.000000, 1367000.000000]
    test_list.append(transonic_stator_restart)

    # Multiple turbomachinery interface restart
    multi_interface                    = TestCase('multi_interface')
    multi_interface.cfg_dir            = "turbomachinery/multi_interface"
    multi_interface.cfg_file           = "multi_interface_rst.cfg"
    multi_interface.test_iter          = 5
    multi_interface.test_vals = [-8.634571, -8.895558, -9.348754]
    test_list.append(multi_interface)

    ######################################
    ### Sliding Mesh                   ###
    ######################################

    # Uniform flow
    uniform_flow         = TestCase('uniform_flow')
    uniform_flow.cfg_dir   = "sliding_interface/uniform_flow"
    uniform_flow.cfg_file  = "uniform_NN.cfg"
    uniform_flow.test_iter = 5
    uniform_flow.test_vals = [5.000000, 0.000000, -0.193990, -10.624456]
    uniform_flow.unsteady  = True
    uniform_flow.multizone = True
    test_list.append(uniform_flow)

    # Channel_2D, native SU2 binary mesh format (.su2b)
    # channel_2D_WA.cfg loads channel_2D_su2bin.su2b directly, so SU2_DEF must
    # first convert channel_2D.su2 (3 zones) into that binary mesh.
    channel_2D_su2bin_convert = TestCase('channel_2D_su2bin_convert')
    channel_2D_su2bin_convert.cfg_dir = "sliding_interface/channel_2D"
    channel_2D_su2bin_convert.cfg_file = "mesh_su2_to_su2bin.cfg"
    channel_2D_su2bin_convert.command = TestCase.Command(exec = "SU2_DEF")
    channel_2D_su2bin_convert.timeout = 600
    test_list.append(channel_2D_su2bin_convert)

    channel_2D           = TestCase('channel_2D')
    channel_2D.cfg_dir   = "sliding_interface/channel_2D"
    channel_2D.cfg_file  = "channel_2D_WA.cfg"
    channel_2D.test_iter = 2
    channel_2D.test_vals = [2.000000, 0.000000, 0.399108, 0.350302, 0.405584]
    channel_2D.unsteady  = True
    channel_2D.multizone = True
    test_list.append(channel_2D)

    # Channel_3D
    channel_3D           = TestCase('channel_3D')
    channel_3D.cfg_dir   = "sliding_interface/channel_3D"
    channel_3D.cfg_file  = "channel_3D_WA.cfg"
    channel_3D.test_iter = 2
    channel_3D.test_vals = [2.000000, 0.000000, 0.632775, 0.522730, 0.423287]
    channel_3D.unsteady  = True
    channel_3D.multizone = True
    channel_3D.enabled_with_tsan = False
    test_list.append(channel_3D)

    # Pipe
    pipe           = TestCase('pipe')
    pipe.cfg_dir   = "sliding_interface/pipe"
    pipe.cfg_file  = "pipe_NN.cfg"
    pipe.test_iter = 2
    pipe.test_vals = [0.024970, 0.452310, 0.562858, 0.974611, 1.031083]
    pipe.unsteady  = True
    pipe.multizone = True
    test_list.append(pipe)

    # Rotating cylinders
    rotating_cylinders           = TestCase('rotating_cylinders')
    rotating_cylinders.cfg_dir   = "sliding_interface/rotating_cylinders"
    rotating_cylinders.cfg_file  = "rot_cylinders_WA.cfg"
    rotating_cylinders.test_iter = 3
    rotating_cylinders.test_vals = [3.000000, 0.000000, 0.686419, 1.152596, 1.145896]
    rotating_cylinders.unsteady  = True
    rotating_cylinders.multizone  = True
    test_list.append(rotating_cylinders)

    # Supersonic vortex shedding
    supersonic_vortex_shedding           = TestCase('supersonic_vortex_shedding')
    supersonic_vortex_shedding.cfg_dir   = "sliding_interface/supersonic_vortex_shedding"
    supersonic_vortex_shedding.cfg_file  = "sup_vor_shed_WA.cfg"
    supersonic_vortex_shedding.test_iter = 5
    supersonic_vortex_shedding.test_vals = [5.000000, 0.000000, 1.128138, 1.064251]
    supersonic_vortex_shedding.unsteady  = True
    supersonic_vortex_shedding.multizone  = True
    test_list.append(supersonic_vortex_shedding)

    # Bars_SST_2D
    bars_SST_2D           = TestCase('bars_SST_2D')
    bars_SST_2D.cfg_dir   = "sliding_interface/bars_SST_2D"
    bars_SST_2D.cfg_file  = "bars.cfg"
    bars_SST_2D.test_iter = 13
    bars_SST_2D.test_vals = [13.000000, -0.462562, -1.525524]
    bars_SST_2D.multizone = True
    test_list.append(bars_SST_2D)

    # Sliding mesh with incompressible flows (steady)
    slinc_steady           = TestCase('slinc_steady')
    slinc_steady.cfg_dir   = "sliding_interface/incompressible_steady"
    slinc_steady.cfg_file  = "config.cfg"
    slinc_steady.test_iter = 19
    slinc_steady.test_vals = [19.000000, -1.140790, -1.136991]
    slinc_steady.multizone = True
    test_list.append(slinc_steady)

    ##########################
    ### FEA - FSI          ###
    ##########################

    # Static beam, 3d
    statbeam3d           = TestCase('statbeam3d')
    statbeam3d.cfg_dir   = "fea_fsi/StatBeam_3d"
    statbeam3d.cfg_file  = "configBeam_3d.cfg"
    statbeam3d.test_iter = 0
    statbeam3d.test_vals = [-2.862081, -1.795143, -2.380136, 110350.000000]
    statbeam3d.test_vals_aarch64 = [-2.842437, -1.744113, -2.361164, 110350.000000]
    test_list.append(statbeam3d)

    # Dynamic beam, 2d
    dynbeam2d           = TestCase('dynbeam2d')
    dynbeam2d.cfg_dir   = "fea_fsi/DynBeam_2d"
    dynbeam2d.cfg_file  = "configBeam_2d.cfg"
    dynbeam2d.test_iter = 6
    dynbeam2d.test_vals = [-3.240013, 2.895060, -0.353141, 76220]
    dynbeam2d.unsteady  = True
    test_list.append(dynbeam2d)

    # FSI, 2d
    fsi2d           = TestCase('fsi2d')
    fsi2d.cfg_dir   = "fea_fsi/WallChannel_2d"
    fsi2d.cfg_file  = "configFSI.cfg"
    fsi2d.test_iter = 4
    fsi2d.test_vals = [4.000000, 0.000000, -3.725536, -4.278769]
    fsi2d.multizone= True
    fsi2d.unsteady = True
    fsi2d.enabled_with_tsan = False
    test_list.append(fsi2d)

    # FSI, Dynamic, 2D, new mesh solver
    dyn_fsi           = TestCase('dyn_fsi')
    dyn_fsi.cfg_dir   = "fea_fsi/dyn_fsi"
    dyn_fsi.cfg_file  = "config.cfg"
    dyn_fsi.test_iter = 4
    dyn_fsi.test_vals = [-4.328791, -4.152997, 0.000000, 102.000000]
    dyn_fsi.multizone = True
    dyn_fsi.unsteady  = True
    test_list.append(dyn_fsi)

    # FSI+CHT, Static, 2D, new mesh solver, restart
    fsi_cht_restart = TestCase('fsi_cht_restart')
    fsi_cht_restart.cfg_dir = "fea_fsi/stat_fsi"
    fsi_cht_restart.cfg_file = "config_restart.cfg"
    fsi_cht_restart.test_iter = 0
    fsi_cht_restart.test_vals = [5.000000, 0.006352, -1.960362, -9.327033, -9.655433, -9.318698, 608.380000, -0.012974, 0.000000, 20.000000]
    fsi_cht_restart.test_vals_aarch64 = [5.000000, 0.006352, -1.960362, -9.327033, -9.651105, -9.318697, 608.380000, -0.012974, 0.000000, 20.000000]
    fsi_cht_restart.multizone = True
    test_list.append(fsi_cht_restart)

    ##############################################
    ### Method of Manufactured Solutions (MMS) ###
    ##############################################

    # FVM, compressible, laminar N-S
    mms_fvm_ns           = TestCase('mms_fvm_ns')
    mms_fvm_ns.cfg_dir   = "mms/fvm_navierstokes"
    mms_fvm_ns.cfg_file  = "lam_mms_roe.cfg"
    mms_fvm_ns.test_iter = 20
    mms_fvm_ns.test_vals = [-2.808514, 2.152654, 0.000000, 0.000000]
    test_list.append(mms_fvm_ns)

    # FVM, incompressible, euler
    mms_fvm_inc_euler           = TestCase('mms_fvm_inc_euler')
    mms_fvm_inc_euler.cfg_dir   = "mms/fvm_incomp_euler"
    mms_fvm_inc_euler.cfg_file  = "inv_mms_jst.cfg"
    mms_fvm_inc_euler.test_iter = 20
    mms_fvm_inc_euler.test_vals = [-9.128034, -9.441406, 0.000000, 0.000000]
    test_list.append(mms_fvm_inc_euler)

    # FVM, incompressible, laminar N-S
    mms_fvm_inc_ns           = TestCase('mms_fvm_inc_ns')
    mms_fvm_inc_ns.cfg_dir   = "mms/fvm_incomp_navierstokes"
    mms_fvm_inc_ns.cfg_file  = "lam_mms_fds.cfg"
    mms_fvm_inc_ns.test_iter = 20
    mms_fvm_inc_ns.test_vals = [-7.414944, -7.631546, 0.000000, 0.000000]
    test_list.append(mms_fvm_inc_ns)

    ##########################
    ###   Python wrapper   ###
    ##########################

    # NACA0012
    pywrapper_translating_naca0012 = TestCase('pywrapper_translating_naca0012')
    pywrapper_translating_naca0012.cfg_dir = "py_wrapper/translating_NACA0012"
    pywrapper_translating_naca0012.cfg_file = "config.cfg"
    pywrapper_translating_naca0012.command = TestCase.Command(exec = "python", param = "run_su2.py")
    pywrapper_translating_naca0012.timeout = 60
    pywrapper_translating_naca0012.reference_file = "forces_0.csv.ref"
    pywrapper_translating_naca0012.reference_file_aarch64 = "forces_0_aarch64.csv.ref"
    pywrapper_translating_naca0012.test_file = "forces_0.csv"
    pywrapper_translating_naca0012.tol_file_percent = 5.0
    pywrapper_translating_naca0012.enabled_on_cpu_arch = ["x86_64"]
    pywrapper_translating_naca0012.enabled_with_tsan = False
    file_diff_list.append(pywrapper_translating_naca0012)

    # NACA0012 with updated moving frame
    pywrapper_updated_moving_frame_naca0012 = TestCase('pywrapper_updated_moving_frame_naca0012')
    pywrapper_updated_moving_frame_naca0012.cfg_dir = "py_wrapper/updated_moving_frame_NACA12"
    pywrapper_updated_moving_frame_naca0012.cfg_file = "config.cfg"
    pywrapper_updated_moving_frame_naca0012.command = TestCase.Command(exec = "python", param = "run_su2.py")
    pywrapper_updated_moving_frame_naca0012.timeout = 60
    pywrapper_updated_moving_frame_naca0012.reference_file = "forces_0.csv.ref"
    pywrapper_updated_moving_frame_naca0012.reference_file_aarch64 = "forces_0_aarch64.csv.ref"
    pywrapper_updated_moving_frame_naca0012.test_file = "forces_0.csv"
    pywrapper_updated_moving_frame_naca0012.tol_file_percent = 5.0
    pywrapper_updated_moving_frame_naca0012.enabled_on_cpu_arch = ["x86_64"]
    pywrapper_updated_moving_frame_naca0012.enabled_with_tsan = False
    file_diff_list.append(pywrapper_updated_moving_frame_naca0012)

    ######################################
    ### RUN TESTS                      ###
    ######################################

    for test in test_list:
        if test.command.empty():
            test.command = TestCase.Command(exec = "SU2_CFD", param = "-t 2")
        if test.timeout == 0:
            test.timeout = 600
        test.tol = 1e-4
    #end
    # The second BGS residual is near the numerical floor and varies between builds.
    Jones_tc_restart.tol = [1e-4, 5e-4] + [1e-4] * 8

    pass_list = [ test.run_test(args.tsan) for test in test_list ]
    pass_list += [ test.run_filediff(args.tsan) for test in file_diff_list ]

    # Tests summary
    print('==================================================================')
    print('Summary of the hybrid parallel tests')
    print('python version:', sys.version)
    for i, test in enumerate(test_list+file_diff_list):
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
