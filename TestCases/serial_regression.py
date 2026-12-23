#!/usr/bin/env python

## \file serial_regression.py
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

from __future__ import print_function, division, absolute_import
import os
import subprocess
import sys
from TestCase import TestCase
from TestCase import parse_args

def main():
    '''This program runs SU2 and ensures that the output matches specified values.
       This will be used to do checks when code is pushed to github
       to make sure nothing is broken. '''

    args = parse_args('Serial Regression Tests')

    test_list = []

    #########################
    ## NEMO solver ###
    #########################

    # Adiabatic thermal bath
    thermalbath           = TestCase('thermalbath')
    thermalbath.cfg_dir   = "nonequilibrium/thermalbath/finitechemistry"
    thermalbath.cfg_file  = "thermalbath.cfg"
    thermalbath.test_iter = 10
    thermalbath.test_vals = [0.945997, 0.945997, -11.897761, -11.867806, -32.000000, 10.013239]
    test_list.append(thermalbath)

    # Adiabatic frozen thermal bath
    thermalbath_frozen           = TestCase('thermalbath_frozen')
    thermalbath_frozen.cfg_dir   = "nonequilibrium/thermalbath/frozen"
    thermalbath_frozen.cfg_file  = "thermalbath_frozen.cfg"
    thermalbath_frozen.test_iter = 10
    thermalbath_frozen.test_vals = [-32.000000, -32.000000, -11.810719, -11.867806, -32.000000, 10.013545]
    test_list.append(thermalbath_frozen)

    # Inviscid single wedge, implicit
    invwedge = TestCase('invwedge')
    invwedge.cfg_dir = "nonequilibrium/invwedge"
    invwedge.cfg_file = "invwedge_ausm.cfg"
    invwedge.test_iter = 10
    invwedge.test_vals = [-1.088336, -1.613099, -18.301530, -18.628913, -18.574957, 2.228646, 1.836898, 5.270311, 0.829094]
    invwedge.test_vals_aarch64 = [-1.085516, -1.610279, -18.299901, -18.627313, -18.573325, 2.230829, 1.850866, 5.274272, 0.833227]
    test_list.append(invwedge)

    # Viscous single cone - axisymmetric
    visc_cone = TestCase('visc_cone')
    visc_cone.cfg_dir = "nonequilibrium/visc_wedge"
    visc_cone.cfg_file = "axi_visccone.cfg"
    visc_cone.test_iter = 10
    visc_cone.test_vals = [-5.263455, -5.788218, -20.187879, -20.186425, -20.125264, 1.210221, -3.204979, -0.015101, 0.094345, 29052.000000]
    visc_cone.test_vals_aarch64 = [-5.263455, -5.788218, -20.187879, -20.186425, -20.125264, 1.210221, -3.204979, -0.015101, 0.094345, 29052.000000]
    test_list.append(visc_cone)

    #########################
    ## Compressible Euler ###
    #########################

    # Dry run test Euler
    channel_d           = TestCase('dry run Euler')
    channel_d.cfg_dir   = "euler/channel"
    channel_d.cfg_file  = "inv_channel_RK.cfg"
    channel_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(channel_d)

    # Channel
    channel           = TestCase('channel')
    channel.cfg_dir   = "euler/channel"
    channel.cfg_file  = "inv_channel_RK.cfg"
    channel.test_iter = 10
    channel.test_vals = [-1.906687, 3.625653, -0.011054, 0.205254, 1.000000]
    test_list.append(channel)

    # NACA0012
    naca0012           = TestCase('naca0012')
    naca0012.cfg_dir   = "euler/naca0012"
    naca0012.cfg_file  = "inv_NACA0012_Roe.cfg"
    naca0012.test_iter = 20
    naca0012.test_vals = [-4.031446, -3.524530, 0.273056, 0.009703]
    test_list.append(naca0012)

    # NACA0012 - FMG test
    naca0012_FMG = TestCase('naca0012_FMG')
    naca0012_FMG.cfg_dir = "euler/naca0012"
    naca0012_FMG.cfg_file = "inv_NACA0012.cfg"
    naca0012_FMG.test_iter = 20
    naca0012_FMG.test_vals = [-4.166393, -3.569881, 0.297999, 0.017053]
    test_list.append(naca0012_FMG)

    # Supersonic wedge
    wedge           = TestCase('wedge')
    wedge.cfg_dir   = "euler/wedge"
    wedge.cfg_file  = "inv_wedge_HLLC.cfg"
    wedge.test_iter = 20
    wedge.test_vals = [-4.350229, 1.379632, -0.249526, 0.043953]
    test_list.append(wedge)

    # Supersonic biparabolic airfoil
    biparabolic = TestCase('biparabolic')
    biparabolic.cfg_dir = "euler/biparabolic"
    biparabolic.cfg_file = "BIPARABOLIC.cfg"
    biparabolic.test_iter = 25
    biparabolic.test_vals = [-2.171577, 0.466003, 0.284966, 3.430832]
    test_list.append(biparabolic)

    # ONERA M6 Wing
    oneram6           = TestCase('oneram6')
    oneram6.cfg_dir   = "euler/oneram6"
    oneram6.cfg_file  = "inv_ONERAM6.cfg"
    oneram6.test_iter = 10
    oneram6.test_vals = [-4.810596, -4.204431, 0.276777, 0.006518]
    oneram6.timeout   = 9600
    test_list.append(oneram6)

    # Fixed CL NACA0012
    fixedCL_naca0012           = TestCase('fixedcl_naca0012')
    fixedCL_naca0012.cfg_dir   = "fixed_cl/naca0012"
    fixedCL_naca0012.cfg_file  = "inv_NACA0012.cfg"
    fixedCL_naca0012.test_iter = 10
    fixedCL_naca0012.test_vals = [-3.872581, 1.641257, 0.301006, 0.019480]
    test_list.append(fixedCL_naca0012)

    # Polar sweep of the inviscid NACA0012
    polar_naca0012           = TestCase('polar_naca0012')
    polar_naca0012.cfg_dir   = "polar/naca0012"
    polar_naca0012.cfg_file  = "inv_NACA0012.cfg"
    polar_naca0012.polar     = True
    polar_naca0012.test_iter = 10
    polar_naca0012.test_vals = [-1.312269, 4.164334, -0.000071, 0.113101]
    polar_naca0012.test_vals_aarch64 = [-1.063447, 4.401847, 0.000291, 0.031696]
    polar_naca0012.command   = TestCase.Command(exec = "compute_polar.py", param = "-n 1 -i 11")
    # flaky test on arm64
    polar_naca0012.enabled_on_cpu_arch = ["x86_64"]
    test_list.append(polar_naca0012)

    # HYPERSONIC FLOW PAST BLUNT BODY
    bluntbody           = TestCase('bluntbody')
    bluntbody.cfg_dir   = "euler/bluntbody"
    bluntbody.cfg_file  = "blunt.cfg"
    bluntbody.test_iter = 20
    bluntbody.test_vals = [0.565185, 6.945875, 0.000007, 1.970309]
    test_list.append(bluntbody)

    # Inviscid channel with bump, subsonic
    inv_channel           = TestCase('inv_channel')
    inv_channel.cfg_dir   = "euler/channel"
    inv_channel.cfg_file  = "inv_channel.cfg"
    inv_channel.test_iter = 20
    inv_channel.test_vals = [-4.418376, -1.269655, -2.009395, 1.032228, 5.000000, -0.424585, 0.000080, -0.002653, 1000.000000]
    test_list.append(inv_channel)

    # Horizontal channel with gravity, hydrostatic pressure on the Riemann inlet and the outlet
    gravity_channel           = TestCase('gravity_channel')
    gravity_channel.cfg_dir   = "euler/gravity_channel"
    gravity_channel.cfg_file  = "gravity_channel.cfg"
    gravity_channel.test_iter = 200
    gravity_channel.test_vals = [-5.483688, -0.018436, -39318.000000, -39318.000000, 288.460000, 288.460000]
    test_list.append(gravity_channel)

    # Same channel with a total conditions inlet and a static pressure Riemann outlet
    gravity_channel_inlet           = TestCase('gravity_channel_inlet')
    gravity_channel_inlet.cfg_dir   = "euler/gravity_channel"
    gravity_channel_inlet.cfg_file  = "gravity_channel_inlet.cfg"
    gravity_channel_inlet.test_iter = 200
    gravity_channel_inlet.test_vals = [-7.703811, -2.238996, -39311.000000, -39311.000000, 288.460000, 288.460000]
    test_list.append(gravity_channel_inlet)

    # CRM DPW4 wing-body, transonic
    inv_crm_jst           = TestCase('inv_crm_jst')
    inv_crm_jst.cfg_dir   = "euler/CRM"
    inv_crm_jst.cfg_file  = "inv_CRM_JST.cfg"
    inv_crm_jst.test_iter = 20
    inv_crm_jst.test_vals = [-2.057543, -1.908317, -1.902763, -1.770370, -1.455672]
    test_list.append(inv_crm_jst)

    ##########################
    ###  Compressible N-S  ###
    ##########################

    # Dry run test NS
    flatplate_d           = TestCase('dry run NS')
    flatplate_d.cfg_dir   = "navierstokes/flatplate"
    flatplate_d.cfg_file  = "lam_flatplate.cfg"
    flatplate_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(flatplate_d)

    # Laminar flat plate
    flatplate           = TestCase('flatplate')
    flatplate.cfg_dir   = "navierstokes/flatplate"
    flatplate.cfg_file  = "lam_flatplate.cfg"
    flatplate.test_iter = 20
    flatplate.test_vals = [-5.623336, -0.144687, 0.001202, 0.028141, 2.361500, -2.333400, 0.000000, 0.000000]
    test_list.append(flatplate)

    # Laminar cylinder (steady)
    cylinder           = TestCase('cylinder')
    cylinder.cfg_dir   = "navierstokes/cylinder"
    cylinder.cfg_file  = "lam_cylinder.cfg"
    cylinder.test_iter = 25
    cylinder.test_vals = [-8.725171, -3.234867, -0.028017, 1.605526, 0.000000]
    test_list.append(cylinder)

    # Laminar cylinder (low Mach correction)
    cylinder_lowmach           = TestCase('cylinder_lowmach')
    cylinder_lowmach.cfg_dir   = "navierstokes/cylinder"
    cylinder_lowmach.cfg_file  = "cylinder_lowmach.cfg"
    cylinder_lowmach.test_iter = 25
    cylinder_lowmach.test_vals = [-8.698687, -3.236566, 0.401347, 1.754864, 0.000000]
    test_list.append(cylinder_lowmach)

    # Laminar NACA0012 with linelet preconditioner (see #2877)
    lam_naca0012_linelet = TestCase('lam_naca0012_linelet')
    lam_naca0012_linelet.cfg_dir = "navierstokes/naca0012"
    lam_naca0012_linelet.cfg_file = "lam_NACA0012_LINELET.cfg"
    lam_naca0012_linelet.test_iter = 20
    lam_naca0012_linelet.test_vals = [-5.345007, -2.936878, -2.943454, 0.096356]
    test_list.append(lam_naca0012_linelet)

    # 2D Poiseuille flow (body force driven with periodic inlet / outlet)
    poiseuille           = TestCase('poiseuille')
    poiseuille.cfg_dir   = "navierstokes/poiseuille"
    poiseuille.cfg_file  = "lam_poiseuille.cfg"
    poiseuille.test_iter = 10
    poiseuille.test_vals = [-7.597002, -6.994814, 0.012154, 13.596296, 0]
    test_list.append(poiseuille)

    # 2D Poiseuille flow (inlet profile file)
    poiseuille_profile           = TestCase('poiseuille_profile')
    poiseuille_profile.cfg_dir   = "navierstokes/poiseuille"
    poiseuille_profile.cfg_file  = "profile_poiseuille.cfg"
    poiseuille_profile.test_iter = 10
    poiseuille_profile.test_vals         = [-12.003100, -7.625521, -0.000000, 2.089953]
    poiseuille_profile.test_vals_aarch64 = [-12.009012, -7.262299, -0.000000, 2.089953] #last 4 columns
    test_list.append(poiseuille_profile)

    # Laminar NACA0012
    lam_naca0012           = TestCase('lam_naca0012')
    lam_naca0012.cfg_dir   = "navierstokes/naca0012"
    lam_naca0012.cfg_file  = "lam_NACA0012.cfg"
    lam_naca0012.test_iter = 20
    lam_naca0012.test_vals = [-5.476452, -3.192160, -3.250578, -0.070055]
    test_list.append(lam_naca0012)

    ##########################
    ### Compressible RANS  ###
    ##########################

    # Dry run RANS
    rae2822_sa_d           = TestCase('dry run RANS')
    rae2822_sa_d .cfg_dir   = "rans/rae2822"
    rae2822_sa_d .cfg_file  = "turb_SA_RAE2822.cfg"
    rae2822_sa_d .command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(rae2822_sa_d)

    # RAE2822 SA
    rae2822_sa           = TestCase('rae2822_sa')
    rae2822_sa.cfg_dir   = "rans/rae2822"
    rae2822_sa.cfg_file  = "turb_SA_RAE2822.cfg"
    rae2822_sa.test_iter = 20
    rae2822_sa.test_vals = [-3.113327, -5.315736, 0.778701, 0.019425, 1000.000000]
    test_list.append(rae2822_sa)

    # RAE2822 SST
    rae2822_sst           = TestCase('rae2822_sst')
    rae2822_sst.cfg_dir   = "rans/rae2822"
    rae2822_sst.cfg_file  = "turb_SST_RAE2822.cfg"
    rae2822_sst.test_iter = 20
    rae2822_sst.test_vals = [-1.855554, -1.481446, 5.882734, 0.596351, 0.018839, 100.000000]
    test_list.append(rae2822_sst)

    # RAE2822 SST_SUST
    rae2822_sst_sust           = TestCase('rae2822_sst_sust')
    rae2822_sst_sust.cfg_dir   = "rans/rae2822"
    rae2822_sst_sust.cfg_file  = "turb_SST_SUST_RAE2822.cfg"
    rae2822_sst_sust.test_iter = 20
    rae2822_sst_sust.test_vals = [-2.464280, 5.853495, 0.490541, 0.042528]
    test_list.append(rae2822_sst_sust)

    # Flat plate
    turb_flatplate           = TestCase('turb_flatplate')
    turb_flatplate.cfg_dir   = "rans/flatplate"
    turb_flatplate.cfg_file  = "turb_SA_flatplate.cfg"
    turb_flatplate.test_iter = 20
    turb_flatplate.test_vals = [-5.286997, -6.483481, -0.187358, 0.003712, 10.000000, -2.181754]
    test_list.append(turb_flatplate)

    # FLAT PLATE, WALL FUNCTIONS, COMPRESSIBLE SST
    turb_wallfunction_flatplate_sst           = TestCase('turb_sst_wallfunction_flatplate')
    turb_wallfunction_flatplate_sst.cfg_dir   = "wallfunctions/flatplate/compressible_SST"
    turb_wallfunction_flatplate_sst.cfg_file  = "turb_SST_flatplate.cfg"
    turb_wallfunction_flatplate_sst.test_iter = 10
    turb_wallfunction_flatplate_sst.test_vals = [-4.021553, -1.941020, -1.835893, 1.458328, -1.581320, 1.513861, 10.000000, -2.562956, 0.029270, 0.002412]
    test_list.append(turb_wallfunction_flatplate_sst)

    # FLAT PLATE, ROUGHNESS BC WILCOX2006 SST
    turb_flatplate_sst_roughBCWilcox2006 = TestCase('turb_sst_flatplate_roughBCWilcox2006')
    turb_flatplate_sst_roughBCWilcox2006.cfg_dir = "rans/flatplate/roughness/bc_wilcox2006"
    turb_flatplate_sst_roughBCWilcox2006.cfg_file = "turb_SST_flatplate_roughBCWilcox2006.cfg"
    turb_flatplate_sst_roughBCWilcox2006.test_iter = 10
    turb_flatplate_sst_roughBCWilcox2006.test_vals = [-4.679459, -2.104822, -2.446835, 0.818054, -2.775001, 1.266518, -0.188523, 0.004029]
    test_list.append(turb_flatplate_sst_roughBCWilcox2006)

    # FLAT PLATE, WALL FUNCTIONS, COMPRESSIBLE SA
    turb_wallfunction_flatplate_sa           = TestCase('turb_sa_wallfunction_flatplate')
    turb_wallfunction_flatplate_sa.cfg_dir   = "wallfunctions/flatplate/compressible_SA"
    turb_wallfunction_flatplate_sa.cfg_file  = "turb_SA_flatplate.cfg"
    turb_wallfunction_flatplate_sa.test_iter = 10
    turb_wallfunction_flatplate_sa.test_vals = [-3.580017, -1.860982, -1.506109, 1.898317, -5.258602, 10.000000, -2.557123, -0.295793, 0.002533]
    test_list.append(turb_wallfunction_flatplate_sa)

    # ONERA M6 Wing
    turb_oneram6           = TestCase('turb_oneram6')
    turb_oneram6.cfg_dir   = "rans/oneram6"
    turb_oneram6.cfg_file  = "turb_ONERAM6.cfg"
    turb_oneram6.test_iter = 10
    turb_oneram6.test_vals = [-2.419977, -6.631993, 0.238577, 0.159694, 0.000000]
    turb_oneram6.timeout   = 3200
    test_list.append(turb_oneram6)

    # NACA0012 (SA, FUN3D results for finest grid: CL=1.0983, CD=0.01242)
    turb_naca0012_sa           = TestCase('turb_naca0012_sa')
    turb_naca0012_sa.cfg_dir   = "rans/naca0012"
    turb_naca0012_sa.cfg_file  = "turb_NACA0012_sa.cfg"
    turb_naca0012_sa.test_iter = 5
    turb_naca0012_sa.test_vals = [-12.037301, -16.384159, 1.080346, 0.018385, 20.000000, -3.457102, 20.000000, -4.641255, 0.000000]
    turb_naca0012_sa.test_vals_aarch64 = [-12.037297, -16.384158, 1.080346, 0.018385, 20.000000, -3.455886, 20.000000, -4.641247, 0.000000]
    turb_naca0012_sa.timeout   = 3200
    test_list.append(turb_naca0012_sa)

    # NACA0012 (SST, FUN3D results for finest grid: CL=1.0840, CD=0.01253)
    turb_naca0012_sst           = TestCase('turb_naca0012_sst')
    turb_naca0012_sst.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    turb_naca0012_sst.test_iter = 10
    turb_naca0012_sst.test_vals = [-5.948789, -10.293776, -3.762067, 1.069269, 0.015902, -3.345367, 0.000000]
    turb_naca0012_sst.test_vals_aarch64 = [-12.076068, -15.246740, -5.861280, 1.070036, 0.015841, -3.297854, 0.000000]
    turb_naca0012_sst.timeout   = 3200
    test_list.append(turb_naca0012_sst)

    # E387 transitional SST+LM tutorial config, re-run here as a sanitizer-only probe.
    # Covers the density gradient not being available for MUSCL_TURB=YES with a flow scheme
    # that does not store that gradient.
    tutorial_trans_e387_sst_asan = TestCase('tutorial_trans_e387_sst_asan')
    tutorial_trans_e387_sst_asan.cfg_dir = "../Tutorials/compressible_flow/Transitional_Airfoil/Langtry_and_Menter/E387"
    tutorial_trans_e387_sst_asan.cfg_file = "transitional_SST_LM_model_ConfigFile.cfg"
    tutorial_trans_e387_sst_asan.test_iter = 2
    tutorial_trans_e387_sst_asan.test_vals = [-6.418119, -4.827573, -2.220229, 3.029787, 3.123846, 5.000000, -5.604338]
    tutorial_trans_e387_sst_asan.timeout = 1600
    tutorial_trans_e387_sst_asan.no_restart = True
    tutorial_trans_e387_sst_asan.enabled_with_regular = False
    test_list.append(tutorial_trans_e387_sst_asan)

    # NACA0012 (SST V2003m, FUN3D results for finest grid: CL=1.0840, CD=0.01253)
    turb_naca0012_sst_2003m           = TestCase('turb_naca0012_sst_2003m')
    turb_naca0012_sst_2003m.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_2003m.cfg_file  = "turb_NACA0012_sst_2003m.cfg"
    turb_naca0012_sst_2003m.test_iter = 10
    turb_naca0012_sst_2003m.test_vals = [-5.953767, -10.205843, -3.595874, 1.060514, 0.019139, -3.188840, 0.000000]
    turb_naca0012_sst_2003m.timeout   = 3200
    test_list.append(turb_naca0012_sst_2003m)

    # NACA0012 (SST_SUST, FUN3D results for finest grid: CL=1.0840, CD=0.01253) restart
    turb_naca0012_sst_sust_restart           = TestCase('turb_naca0012_sst_sust')
    turb_naca0012_sst_sust_restart.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_sust_restart.cfg_file  = "turb_NACA0012_sst_sust.cfg"
    turb_naca0012_sst_sust_restart.test_iter = 10
    turb_naca0012_sst_sust_restart.test_vals = [-9.962094, -11.675499, -5.093415, 1.000888, 0.019126, -1.923274]
    turb_naca0012_sst_sust_restart.test_vals_aarch64 = [-12.074189, -14.836725, -5.732398, 1.000050, 0.019144, -3.315560]
    turb_naca0012_sst_sust_restart.timeout   = 3200
    test_list.append(turb_naca0012_sst_sust_restart)

    # NACA0012 (SST, fixed values for turbulence quantities)
    turb_naca0012_sst_fixedvalues           = TestCase('turb_naca0012_sst_fixedvalues')
    turb_naca0012_sst_fixedvalues.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_fixedvalues.cfg_file  = "turb_NACA0012_sst_fixedvalues.cfg"
    turb_naca0012_sst_fixedvalues.test_iter = 10
    turb_naca0012_sst_fixedvalues.test_vals = [-5.206619, -10.436774, 0.774095, 1.021995, 0.040553, -3.477596]
    turb_naca0012_sst_fixedvalues.timeout   = 3200
    test_list.append(turb_naca0012_sst_fixedvalues)

    # PROPELLER
    propeller           = TestCase('propeller')
    propeller.cfg_dir   = "rans/propeller"
    propeller.cfg_file  = "propeller.cfg"
    propeller.test_iter = 10
    propeller.test_vals = [-3.389724, -8.410479, 0.000048, 0.056344]
    propeller.timeout   = 3200
    test_list.append(propeller)

    # SST flat plate
    turb_sst_flatplate           = TestCase('turb_sst_flatplate')
    turb_sst_flatplate.cfg_dir   = "rans/flatplate"
    turb_sst_flatplate.cfg_file  = "turb_SST_flatplate.cfg"
    turb_sst_flatplate.test_iter = 20
    turb_sst_flatplate.test_vals = [-5.355794, -2.389965, -2.978049, 0.128709, -2.673536, 5.640896]
    test_list.append(turb_sst_flatplate)

    # S809 wind turbine airfoil, SA
    turb_s809           = TestCase('turb_s809')
    turb_s809.cfg_dir   = "rans/s809"
    turb_s809.cfg_file  = "turb_S809.cfg"
    turb_s809.test_iter = 20
    turb_s809.test_vals = [-4.630441, -3.675887, -3.599443, -2.233596, -10.265408]
    test_list.append(turb_s809)

    #######################################
    ### Axisymmetric Compressible RANS  ###
    #######################################

    # Axisymmetric air nozzle (transonic) restart
    axi_rans_air_nozzle_restart           = TestCase('axi_rans_air_nozzle_restart')
    axi_rans_air_nozzle_restart.cfg_dir   = "axisymmetric_rans/air_nozzle"
    axi_rans_air_nozzle_restart.cfg_file  = "air_nozzle_restart.cfg"
    axi_rans_air_nozzle_restart.test_iter = 10
    axi_rans_air_nozzle_restart.test_vals = [-5.118831, 0.457732, -1.640628, 2.890364, 0.000000]
    axi_rans_air_nozzle_restart.test_vals_aarch64 = [-14.143715, -9.170705, -10.848554, -5.776746, 0.000000]
    axi_rans_air_nozzle_restart.tol       = 0.0001
    test_list.append(axi_rans_air_nozzle_restart)

    # Riemann DENSITY_VELOCITY inlet with SST: k of the node in the energy of the boundary state
    axi_rans_air_nozzle_density_velocity = TestCase('axi_rans_air_nozzle_density_velocity')
    axi_rans_air_nozzle_density_velocity.cfg_dir = "axisymmetric_rans/air_nozzle"
    axi_rans_air_nozzle_density_velocity.cfg_file = "air_nozzle_density_velocity.cfg"
    axi_rans_air_nozzle_density_velocity.test_iter = 10
    axi_rans_air_nozzle_density_velocity.test_vals = [704.800000, -1.879849, 4.023872, 0.501073, 4.420427]
    test_list.append(axi_rans_air_nozzle_density_velocity)

    # Axisymmetric air nozzle species
    axi_rans_air_nozzle_species = TestCase('axi_rans_air_nozzle_species')
    axi_rans_air_nozzle_species.cfg_dir = "axisymmetric_rans/air_nozzle"
    axi_rans_air_nozzle_species.cfg_file = "air_nozzle_species.cfg"
    axi_rans_air_nozzle_species.test_iter = 10
    axi_rans_air_nozzle_species.test_vals = [-2.815444, 2.750418, -2.610818, 5.885227, -3.280961, 0.000000]
    axi_rans_air_nozzle_species.tol       = 0.0001
    test_list.append(axi_rans_air_nozzle_species)

    #################################
    ## Compressible RANS Restart  ###
    #################################

    # NACA0012 SST Multigrid restart
    turb_naca0012_sst_restart_mg           = TestCase('turb_naca0012_sst_restart_mg')
    turb_naca0012_sst_restart_mg.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_restart_mg.cfg_file  = "turb_NACA0012_sst_multigrid_restart.cfg"
    turb_naca0012_sst_restart_mg.test_iter = 50
    turb_naca0012_sst_restart_mg.ntest_vals = 5
    turb_naca0012_sst_restart_mg.test_vals = [-3.651425, -5.081632, 0.810583, -0.009209, 0.078505]
    turb_naca0012_sst_restart_mg.timeout   = 3200
    turb_naca0012_sst_restart_mg.tol       = 0.000001
    test_list.append(turb_naca0012_sst_restart_mg)

    #############################
    ### Incompressible Euler  ###
    #############################

    # Dry run Inc Euler
    inc_euler_naca0012_d           = TestCase('dry run Inc Euler')
    inc_euler_naca0012_d.cfg_dir   = "incomp_euler/naca0012"
    inc_euler_naca0012_d.cfg_file  = "incomp_NACA0012.cfg"
    inc_euler_naca0012_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(inc_euler_naca0012_d)

    # NACA0012 Hydrofoil
    inc_euler_naca0012           = TestCase('inc_euler_naca0012')
    inc_euler_naca0012.cfg_dir   = "incomp_euler/naca0012"
    inc_euler_naca0012.cfg_file  = "incomp_NACA0012.cfg"
    inc_euler_naca0012.test_iter = 20
    inc_euler_naca0012.test_vals = [-6.814482, -6.001232, 0.531760, 0.008476]
    test_list.append(inc_euler_naca0012)

    # NACA0012 Hydrofoil, pressure-based
    inc_euler_naca0012_pb = TestCase('inc_euler_naca0012_pb')
    inc_euler_naca0012_pb.cfg_dir = "incomp_euler/naca0012"
    inc_euler_naca0012_pb.cfg_file = "incomp_pb_NACA0012.cfg"
    inc_euler_naca0012_pb.test_iter = 20
    inc_euler_naca0012_pb.test_vals = [-4.454834, -4.784268, 0.427449, 0.012084]
    test_list.append(inc_euler_naca0012_pb)

    # C-D nozzle with pressure inlet and mass flow outlet
    inc_nozzle           = TestCase('inc_nozzle')
    inc_nozzle.cfg_dir   = "incomp_euler/nozzle"
    inc_nozzle.cfg_file  = "inv_nozzle.cfg"
    inc_nozzle.test_iter = 20
    inc_nozzle.test_vals = [-6.331969, -5.586818, -0.024387, 0.126306]
    test_list.append(inc_nozzle)

    #############################
    ### Incompressible N-S    ###
    #############################

    # Dry Run Inc. NS
    inc_lam_cylinder_d          = TestCase('dry run Inc. NS')
    inc_lam_cylinder_d.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_lam_cylinder_d.cfg_file  = "incomp_cylinder.cfg"
    inc_lam_cylinder_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(inc_lam_cylinder_d)

    # Laminar cylinder
    inc_lam_cylinder          = TestCase('inc_lam_cylinder')
    inc_lam_cylinder.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_lam_cylinder.cfg_file  = "incomp_cylinder.cfg"
    inc_lam_cylinder.test_iter = 10
    inc_lam_cylinder.test_vals = [-4.809141, -5.026921, 0.000880, 3.118344]
    test_list.append(inc_lam_cylinder)

    # Laminar cylinder, pressure-based
    inc_lam_cylinder_pb = TestCase('inc_lam_cylinder_pb')
    inc_lam_cylinder_pb.cfg_dir = "incomp_navierstokes/cylinder"
    inc_lam_cylinder_pb.cfg_file = "incomp_pb_cylinder.cfg"
    inc_lam_cylinder_pb.test_iter = 10
    inc_lam_cylinder_pb.test_vals = [-3.486587, -3.776864, 0.012396, 6.205509]
    test_list.append(inc_lam_cylinder_pb)


    # Buoyancy-driven cavity
    inc_buoyancy          = TestCase('inc_buoyancy')
    inc_buoyancy.cfg_dir   = "incomp_navierstokes/buoyancy_cavity"
    inc_buoyancy.cfg_file  = "lam_buoyancy_cavity.cfg"
    inc_buoyancy.test_iter = 20
    inc_buoyancy.test_vals = [-3.860466, -3.122403, 1.322721, -23.413000]
    test_list.append(inc_buoyancy)

    # Laminar heated cylinder with polynomial fluid model
    inc_poly_cylinder          = TestCase('inc_poly_cylinder')
    inc_poly_cylinder.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_poly_cylinder.cfg_file  = "poly_cylinder.cfg"
    inc_poly_cylinder.test_iter = 20
    inc_poly_cylinder.test_vals = [-8.081227, -2.399756, 0.009794, 1.900988, -172.970000]
    test_list.append(inc_poly_cylinder)

    # X-coarse laminar bend as a mixed element CGNS test
    inc_lam_bend          = TestCase('inc_lam_bend')
    inc_lam_bend.cfg_dir   = "incomp_navierstokes/bend"
    inc_lam_bend.cfg_file  = "lam_bend.cfg"
    inc_lam_bend.test_iter = 10
    inc_lam_bend.test_vals = [-3.639664, -3.218039, -0.016067, 1.090645]
    test_list.append(inc_lam_bend)


    ############################
    ### Incompressible RANS  ###
    ############################

    # Dry run Inc. RANS
    inc_turb_naca0012_d           = TestCase('dry run Inc. RANS')
    inc_turb_naca0012_d.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012_d.cfg_file  = "naca0012.cfg"
    inc_turb_naca0012_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(inc_turb_naca0012_d)

    # NACA0012, SA
    inc_turb_naca0012           = TestCase('inc_turb_naca0012')
    inc_turb_naca0012.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012.cfg_file  = "naca0012.cfg"
    inc_turb_naca0012.test_iter = 20
    inc_turb_naca0012.test_vals = [-4.758064, -10.974498, -0.000003, -0.028654, 3.000000, -4.499423, 2.000000, -4.951202]
    test_list.append(inc_turb_naca0012)

    # NACA0012, SST_SUST
    inc_turb_naca0012_sst_sust           = TestCase('inc_turb_naca0012_sst_sust')
    inc_turb_naca0012_sst_sust.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012_sst_sust.cfg_file  = "naca0012_SST_SUST.cfg"
    inc_turb_naca0012_sst_sust.test_iter = 20
    inc_turb_naca0012_sst_sust.test_vals = [-7.169704, 0.332779, 0.000021, 0.312114]
    test_list.append(inc_turb_naca0012_sst_sust)

    # Flat plate, pressure-based
    inc_flatplate_pb = TestCase('inc_flatplate_pb')
    inc_flatplate_pb.cfg_dir = "incomp_rans/rough_flatplate"
    inc_flatplate_pb.cfg_file = "pb_rough_flatplate_incomp.cfg"
    inc_flatplate_pb.test_iter = 10
    inc_flatplate_pb.test_vals = [-4.063342, -9.884401, 0.000010, 0.228472]
    test_list.append(inc_flatplate_pb)

    # FLAT PLATE, WALL FUNCTIONS, INCOMPRESSIBLE SST
    inc_turb_wallfunction_flatplate_sst           = TestCase('inc_turb_sst_wallfunction_flatplate')
    inc_turb_wallfunction_flatplate_sst.cfg_dir   = "wallfunctions/flatplate/incompressible_SST"
    inc_turb_wallfunction_flatplate_sst.cfg_file  = "turb_SST_flatplate.cfg"
    inc_turb_wallfunction_flatplate_sst.test_iter = 10
    inc_turb_wallfunction_flatplate_sst.test_vals = [-6.879863, -5.731934, -6.732450, -4.240641, -7.189679, -2.050873, 10.000000, -4.007590, 0.001161, 0.003172, 0.000000]
    test_list.append(inc_turb_wallfunction_flatplate_sst)

    # FLAT PLATE, WALL FUNCTIONS, INCOMPRESSIBLE SA
    inc_turb_wallfunction_flatplate_sa           = TestCase('inc_turb_sa_wallfunction_flatplate')
    inc_turb_wallfunction_flatplate_sa.cfg_dir   = "wallfunctions/flatplate/incompressible_SA"
    inc_turb_wallfunction_flatplate_sa.cfg_file  = "turb_SA_flatplate.cfg"
    inc_turb_wallfunction_flatplate_sa.test_iter = 10
    inc_turb_wallfunction_flatplate_sa.test_vals = [-6.892366, -5.716008, -6.750391, -4.240551, -9.549816, 10.000000, -4.008735, 0.001030, 0.003759]
    test_list.append(inc_turb_wallfunction_flatplate_sa)

    ####################
    ### DG-FEM Euler ###
    ####################

    # Dry run DG Euler
    fem_euler_naca0012_d           = TestCase('dry run DG Euler')
    fem_euler_naca0012_d.cfg_dir   = "hom_euler/NACA0012_5thOrder"
    fem_euler_naca0012_d.cfg_file  = "fem_NACA0012_reg.cfg"
    fem_euler_naca0012_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(fem_euler_naca0012_d)

    # NACA0012
    fem_euler_naca0012           = TestCase('fem_euler_naca0012')
    fem_euler_naca0012.cfg_dir   = "hom_euler/NACA0012_5thOrder"
    fem_euler_naca0012.cfg_file  = "fem_NACA0012_reg.cfg"
    fem_euler_naca0012.test_iter = 10
    fem_euler_naca0012.test_vals = [-6.519946, -5.976944, 0.255551, 0.000028]
    test_list.append(fem_euler_naca0012)

    ############################
    ### DG-FEM Navier-Stokes ###
    ############################

    # Dry run DG NS
    fem_ns_flatplate_d           = TestCase('dry run DG NS')
    fem_ns_flatplate_d.cfg_dir   = "hom_navierstokes/FlatPlate/nPoly4"
    fem_ns_flatplate_d.cfg_file  = "lam_flatplate_reg.cfg"
    fem_ns_flatplate_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(fem_ns_flatplate_d)

    # Flat plate
    fem_ns_flatplate           = TestCase('fem_ns_flatplate')
    fem_ns_flatplate.cfg_dir   = "hom_navierstokes/FlatPlate/nPoly4"
    fem_ns_flatplate.cfg_file  = "lam_flatplate_reg.cfg"
    fem_ns_flatplate.test_iter = 25
    fem_ns_flatplate.test_vals = [1.383727, 3.175247, 0.058387, 0.257951]
    test_list.append(fem_ns_flatplate)

    # Steady cylinder
    fem_ns_cylinder           = TestCase('fem_ns_cylinder')
    fem_ns_cylinder.cfg_dir   = "hom_navierstokes/CylinderViscous/nPoly3"
    fem_ns_cylinder.cfg_file  = "fem_Cylinder_reg.cfg"
    fem_ns_cylinder.test_iter = 10
    fem_ns_cylinder.test_vals = [0.454960, 0.979123, -0.000028, 79.984799]
    test_list.append(fem_ns_cylinder)

    # Steady sphere
    fem_ns_sphere           = TestCase('fem_ns_sphere')
    fem_ns_sphere.cfg_dir   = "hom_navierstokes/SphereViscous/nPoly3_QuadDominant"
    fem_ns_sphere.cfg_file  = "fem_Sphere_reg.cfg"
    fem_ns_sphere.test_iter = 10
    fem_ns_sphere.test_vals = [-0.288121, 0.240324, 0.000258, 21.797363]
    test_list.append(fem_ns_sphere)

    # Unsteady sphere ADER
    fem_ns_sphere_ader           = TestCase('fem_ns_sphere_ader')
    fem_ns_sphere_ader.cfg_dir   = "hom_navierstokes/SphereViscous/nPoly3_QuadDominant"
    fem_ns_sphere_ader.cfg_file  = "fem_Sphere_reg_ADER.cfg"
    fem_ns_sphere_ader.test_iter = 10
    fem_ns_sphere_ader.test_vals = [-35.000000, -35.000000, 0.000047, 31.110911]
    fem_ns_sphere_ader.unsteady   = True
    test_list.append(fem_ns_sphere_ader)

    # Unsteady cylinder
    fem_ns_unsteady_cylinder           = TestCase('fem_ns_unsteady_cylinder')
    fem_ns_unsteady_cylinder.cfg_dir   = "hom_navierstokes/UnsteadyCylinder/nPoly4"
    fem_ns_unsteady_cylinder.cfg_file  = "fem_unst_cylinder.cfg"
    fem_ns_unsteady_cylinder.test_iter = 11
    fem_ns_unsteady_cylinder.test_vals = [-3.558582, -3.014464, -0.038927, 1.383983]
    fem_ns_unsteady_cylinder.unsteady   = True
    test_list.append(fem_ns_unsteady_cylinder)

    # Unsteady cylinder ADER
    fem_ns_unsteady_cylinder_ader           = TestCase('fem_ns_unsteady_cylinder_ader')
    fem_ns_unsteady_cylinder_ader.cfg_dir   = "hom_navierstokes/UnsteadyCylinder/nPoly4"
    fem_ns_unsteady_cylinder_ader.cfg_file  = "fem_unst_cylinder_ADER.cfg"
    fem_ns_unsteady_cylinder_ader.test_iter = 11
    fem_ns_unsteady_cylinder_ader.test_vals = [-35.000000, -35.000000, -0.041003, 1.391339]
    fem_ns_unsteady_cylinder_ader.unsteady   = True
    test_list.append(fem_ns_unsteady_cylinder_ader)

    #########################
    ###    Transition     ###
    #########################

    # Schubauer-Klebanoff Natural Transition
    schubauer_klebanoff_transition              = TestCase('Schubauer_Klebanoff')
    schubauer_klebanoff_transition.cfg_dir      = "transition/Schubauer_Klebanoff"
    schubauer_klebanoff_transition.cfg_file     = "transitional_BC_model_ConfigFile.cfg"
    schubauer_klebanoff_transition.test_iter    = 10
    schubauer_klebanoff_transition.test_vals    = [-8.284308, -13.239421, 0.000057, 0.007982]
    test_list.append(schubauer_klebanoff_transition)

    #####################################
    ### Cont. adj. compressible Euler ###
    #####################################

    # Dry run Cont. Adj. Euler
    contadj_naca0012_d           = TestCase('dry run Cont. Adj. Euler')
    contadj_naca0012_d.cfg_dir   = "cont_adj_euler/naca0012"
    contadj_naca0012_d.cfg_file  = "inv_NACA0012.cfg"
    contadj_naca0012_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(contadj_naca0012_d)

    # Inviscid NACA0012
    contadj_naca0012           = TestCase('contadj_naca0012')
    contadj_naca0012.cfg_dir   = "cont_adj_euler/naca0012"
    contadj_naca0012.cfg_file  = "inv_NACA0012.cfg"
    contadj_naca0012.test_iter = 5
    contadj_naca0012.test_vals = [-9.552105, -15.069398, -0.726250, 0.020280]
    contadj_naca0012.tol       = 0.001
    test_list.append(contadj_naca0012)

    # Inviscid ONERA M6
    contadj_oneram6           = TestCase('contadj_oneram6')
    contadj_oneram6.cfg_dir   = "cont_adj_euler/oneram6"
    contadj_oneram6.cfg_file  = "inv_ONERAM6.cfg"
    contadj_oneram6.test_iter = 10
    contadj_oneram6.test_vals = [-12.083324, -12.644564, -1.086100, 0.007556]
    test_list.append(contadj_oneram6)

    # Inviscid WEDGE: tests averaged outflow total pressure adjoint
    contadj_wedge             = TestCase('contadj_wedge')
    contadj_wedge.cfg_dir   = "cont_adj_euler/wedge"
    contadj_wedge.cfg_file  = "inv_wedge_ROE.cfg"
    contadj_wedge.test_iter = 10
    contadj_wedge.test_vals = [2.872066, -2.756215, 1010800.000000, -0.000000]
    test_list.append(contadj_wedge)

    # Inviscid fixed CL NACA0012
    contadj_fixedCL_naca0012           = TestCase('contadj_fixedcl_naca0012')
    contadj_fixedCL_naca0012.cfg_dir   = "fixed_cl/naca0012"
    contadj_fixedCL_naca0012.cfg_file  = "inv_NACA0012_ContAdj.cfg"
    contadj_fixedCL_naca0012.test_iter = 100
    contadj_fixedCL_naca0012.test_vals = [1.408733, -4.007034, -0.024992, 0.004182]
    test_list.append(contadj_fixedCL_naca0012)

    ###################################
    ### Cont. adj. compressible N-S ###
    ###################################

    # Dry run Cont. Adj. NS
    contadj_ns_cylinder_d           = TestCase('dry run Cont. Adj. NS')
    contadj_ns_cylinder_d.cfg_dir   = "cont_adj_navierstokes/cylinder"
    contadj_ns_cylinder_d.cfg_file  = "lam_cylinder.cfg"
    contadj_ns_cylinder_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(contadj_ns_cylinder_d)

    # Adjoint laminar cylinder
    contadj_ns_cylinder           = TestCase('contadj_ns_cylinder')
    contadj_ns_cylinder.cfg_dir   = "cont_adj_navierstokes/cylinder"
    contadj_ns_cylinder.cfg_file  = "lam_cylinder.cfg"
    contadj_ns_cylinder.test_iter = 20
    contadj_ns_cylinder.test_vals = [-3.634026, -9.089553, 2.056700, -0.000000]
    test_list.append(contadj_ns_cylinder)

    # Adjoint laminar naca0012 subsonic
    contadj_ns_naca0012_sub           = TestCase('contadj_ns_naca0012_sub')
    contadj_ns_naca0012_sub.cfg_dir   = "cont_adj_navierstokes/naca0012_sub"
    contadj_ns_naca0012_sub.cfg_file  = "lam_NACA0012.cfg"
    contadj_ns_naca0012_sub.test_iter = 20
    contadj_ns_naca0012_sub.test_vals = [-2.743268, -8.215193, 0.518810, 0.001210]
    test_list.append(contadj_ns_naca0012_sub)

    # Adjoint laminar naca0012 transonic
    contadj_ns_naca0012_trans           = TestCase('contadj_ns_naca0012_trans')
    contadj_ns_naca0012_trans.cfg_dir   = "cont_adj_navierstokes/naca0012_trans"
    contadj_ns_naca0012_trans.cfg_file  = "lam_NACA0012.cfg"
    contadj_ns_naca0012_trans.test_iter = 20
    contadj_ns_naca0012_trans.test_vals = [-1.039664, -6.575019, 1.772300, 0.012495]
    test_list.append(contadj_ns_naca0012_trans)

    #######################################################
    ### Cont. adj. compressible RANS (frozen viscosity) ###
    #######################################################

    # Adjoint turbulent NACA0012
    contadj_rans_naca0012           = TestCase('contadj_rans_naca0012')
    contadj_rans_naca0012.cfg_dir   = "cont_adj_rans/naca0012"
    contadj_rans_naca0012.cfg_file  = "turb_nasa.cfg"
    contadj_rans_naca0012.test_iter = 20
    contadj_rans_naca0012.test_vals = [-0.794162, -5.761722, 19.214000, -0.000000]
    test_list.append(contadj_rans_naca0012)

    # Adjoint turbulent NACA0012 with binary restarts
    contadj_rans_naca0012_bin           = TestCase('contadj_rans_naca0012_bin')
    contadj_rans_naca0012_bin.cfg_dir   = "cont_adj_rans/naca0012"
    contadj_rans_naca0012_bin.cfg_file  = "turb_nasa_binary.cfg"
    contadj_rans_naca0012_bin.test_iter = 18
    contadj_rans_naca0012_bin.test_vals = [-0.794169, -5.761671, 19.214000, -0.000000]
    test_list.append(contadj_rans_naca0012_bin)

    # Adjoint turbulent RAE2822
    contadj_rans_rae2822           = TestCase('contadj_rans_rae2822')
    contadj_rans_rae2822.cfg_dir   = "cont_adj_rans/rae2822"
    contadj_rans_rae2822.cfg_file  = "turb_SA_RAE2822.cfg"
    contadj_rans_rae2822.test_iter = 20
    contadj_rans_rae2822.test_vals = [-5.399078, -10.904106, -0.212470, 0.005448]
    test_list.append(contadj_rans_rae2822)

    #############################
    ### Compressibele RANS UQ ###
    #############################

    # NACA0012 1c
    turb_naca0012_1c           = TestCase('turb_naca0012_1c')
    turb_naca0012_1c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_1c.cfg_file  = "turb_NACA0012_uq_1c.cfg"
    turb_naca0012_1c.test_iter = 10
    turb_naca0012_1c.test_vals = [-4.964305, 1.346025, 0.604241, 0.019693]
    turb_naca0012_1c.test_vals_aarch64 = [-4.992791, 1.342873, 0.557941, 0.003269]
    test_list.append(turb_naca0012_1c)

    # NACA0012 2c
    turb_naca0012_2c           = TestCase('turb_naca0012_2c')
    turb_naca0012_2c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_2c.cfg_file  = "turb_NACA0012_uq_2c.cfg"
    turb_naca0012_2c.test_iter = 10
    turb_naca0012_2c.test_vals = [-5.482904, 1.261984, 0.464231, -0.024984]
    test_list.append(turb_naca0012_2c)

    # NACA0012 3c
    turb_naca0012_3c           = TestCase('turb_naca0012_3c')
    turb_naca0012_3c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_3c.cfg_file  = "turb_NACA0012_uq_3c.cfg"
    turb_naca0012_3c.test_iter = 10
    turb_naca0012_3c.test_vals = [-5.583772, 1.229781, 0.426469, -0.033207]
    test_list.append(turb_naca0012_3c)

    # NACA0012 p1c1
    turb_naca0012_p1c1           = TestCase('turb_naca0012_p1c1')
    turb_naca0012_p1c1.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_p1c1.cfg_file  = "turb_NACA0012_uq_p1c1.cfg"
    turb_naca0012_p1c1.test_iter = 10
    turb_naca0012_p1c1.test_vals = [-5.163575, 1.280570, 0.794472, 0.091341]
    turb_naca0012_p1c1.test_vals_aarch64 = [-5.119942, 1.283920, 0.486264, -0.021518]
    test_list.append(turb_naca0012_p1c1)

    # NACA0012 p1c2
    turb_naca0012_p1c2           = TestCase('turb_naca0012_p1c2')
    turb_naca0012_p1c2.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_p1c2.cfg_file  = "turb_NACA0012_uq_p1c2.cfg"
    turb_naca0012_p1c2.test_iter = 10
    turb_naca0012_p1c2.test_vals = [-5.553130, 1.235035, 0.577646, 0.018241]
    test_list.append(turb_naca0012_p1c2)

    ######################################
    ### Harmonic Balance               ###
    ######################################

    # Description of the regression test
    harmonic_balance           = TestCase('harmonic_balance')
    harmonic_balance.cfg_dir   = "harmonic_balance"
    harmonic_balance.cfg_file  = "HB.cfg"
    harmonic_balance.test_iter = 25
    harmonic_balance.test_vals = [-1.557067, 0.839847, 0.943959, 3.956421]
    test_list.append(harmonic_balance)

    # Restart of the case above: each time instance must read its own file (solution_flow_<iInst>.dat)
    harmonic_balance_restart           = TestCase('harmonic_balance_restart')
    harmonic_balance_restart.cfg_dir   = "harmonic_balance"
    harmonic_balance_restart.cfg_file  = "HB_restart.cfg"
    harmonic_balance_restart.test_iter = 5
    harmonic_balance_restart.test_vals = [-1.394572, 1.126219, 0.985799, 4.105452, 0.005689]
    test_list.append(harmonic_balance_restart)

    # Turbulent pitching NACA 64a010 airfoil
    hb_rans_preconditioning           = TestCase('hb_rans_preconditioning')
    hb_rans_preconditioning.cfg_dir   = "harmonic_balance/hb_rans_preconditioning"
    hb_rans_preconditioning.cfg_file  = "davis.cfg"
    hb_rans_preconditioning.test_iter = 25
    hb_rans_preconditioning.test_vals = [-1.905713, 0.481923, 0.598418, 3.604667, -5.946193]
    test_list.append(hb_rans_preconditioning)

    ######################################
    ### Moving Wall                    ###
    ######################################

    # Rotating NACA 0012
    rot_naca0012           = TestCase('rot_naca0012')
    rot_naca0012.cfg_dir   = "rotating/naca0012"
    rot_naca0012.cfg_file  = "rot_NACA0012.cfg"
    rot_naca0012.test_iter = 25
    rot_naca0012.test_vals = [-1.281731, 4.222906, -0.027650, 0.059278, 2.000000, -1.218436]
    test_list.append(rot_naca0012)

    # Lid-driven cavity
    cavity           = TestCase('cavity')
    cavity.cfg_dir   = "moving_wall/cavity"
    cavity.cfg_file  = "lam_cavity.cfg"
    cavity.test_iter = 25
    cavity.test_vals = [-8.032742, -2.589249, 0.015257, 0.007688]
    test_list.append(cavity)

    # Spinning cylinder
    spinning_cylinder           = TestCase('spinning_cylinder')
    spinning_cylinder.cfg_dir   = "moving_wall/spinning_cylinder"
    spinning_cylinder.cfg_file  = "spinning_cylinder.cfg"
    spinning_cylinder.test_iter = 25
    spinning_cylinder.test_vals = [-7.634797, -2.176937, 1.860210, 1.939647]
    test_list.append(spinning_cylinder)

    ######################################
    ### Unsteady                       ###
    ######################################

    # Square cylinder
    square_cylinder           = TestCase('square_cylinder')
    square_cylinder.cfg_dir   = "unsteady/square_cylinder"
    square_cylinder.cfg_file  = "turb_square.cfg"
    square_cylinder.test_iter = 3
    square_cylinder.test_vals = [-2.560698, -1.175954, 0.062130, 1.399399, 2.220367, 1.399347, 2.218605, 0.000000]
    square_cylinder.unsteady  = True
    test_list.append(square_cylinder)

    # Gust
    sine_gust           = TestCase('sine_gust')
    sine_gust.cfg_dir   = "gust"
    sine_gust.cfg_file  = "inv_gust_NACA0012.cfg"
    sine_gust.test_iter = 5
    sine_gust.test_vals = [-1.977498, 3.481833, -0.012952, -0.003623]
    sine_gust.unsteady  = True
    test_list.append(sine_gust)

    # Aeroelastic
    aeroelastic         = TestCase('aeroelastic')
    aeroelastic.cfg_dir   = "aeroelastic"
    aeroelastic.cfg_file  = "aeroelastic_NACA64A010.cfg"
    aeroelastic.test_iter = 2
    aeroelastic.test_vals = [-1.876630, 4.021084, 0.082512, 0.026836, -0.001638, -0.000130, -1.102875]
    aeroelastic.unsteady  = True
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
    ddes_oneram6_vals = {"sst_ddes": [-2.221793, -0.757241, 2.506746, 0.261418, 0.022680],
                         "sst_iddes": [-2.226164, 3.063400, 2.594586, 0.261433, 0.022683],
                         "sst_siddes": [-2.226164, 3.063400, 2.594638, 0.261418, 0.022680],
                         "sst_eddes": [-2.221792, 0.258724, 2.506730, 0.261418, 0.022680],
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
    unst_inc_turb_naca0015_sa.test_vals = [-3.005435, -6.878657, 1.445291, 0.420526]
    unst_inc_turb_naca0015_sa.unsteady  = True
    test_list.append(unst_inc_turb_naca0015_sa)
    # unsteady pitching NACA64A010, RANS, SA
    unst_pitching_naca64a010_rans = TestCase('unst_pitching_naca64a010_rans')
    unst_pitching_naca64a010_rans.cfg_dir = "unsteady/pitching_naca64a010_rans"
    unst_pitching_naca64a010_rans.cfg_file = "turb_NACA64A010.cfg"
    unst_pitching_naca64a010_rans.test_iter = 2
    unst_pitching_naca64a010_rans.test_vals = [-1.299045, -3.951325, 0.011217, 0.008239]
    unst_pitching_naca64a010_rans.unsteady = True
    test_list.append(unst_pitching_naca64a010_rans)
    # unsteady pitching NACA64A010, Euler
    unst_pitching_naca64a010_euler = TestCase('unst_pitching_naca64a010_euler')
    unst_pitching_naca64a010_euler.cfg_dir = "unsteady/pitching_naca64a010_euler"
    unst_pitching_naca64a010_euler.cfg_file = "pitching_NACA64A010.cfg"
    unst_pitching_naca64a010_euler.test_iter = 2
    unst_pitching_naca64a010_euler.test_vals = [-1.186839, 4.280671, -0.026418, 0.000937]
    unst_pitching_naca64a010_euler.unsteady  = True
    test_list.append(unst_pitching_naca64a010_euler)
    # unsteady plunging NACA0012, Laminar NS
    unst_plunging_naca0012 = TestCase('unst_plunging_naca0012')
    unst_plunging_naca0012.cfg_dir = "unsteady/plunging_naca0012"
    unst_plunging_naca0012.cfg_file = "plunging_NACA0012.cfg"
    unst_plunging_naca0012.test_iter = 2
    unst_plunging_naca0012.test_vals = [-4.083462, 1.366757, -3.455802, -0.097062]
    unst_plunging_naca0012.unsteady = True
    test_list.append(unst_plunging_naca0012)

    # unsteady pitching NACA0012, Euler, Deforming
    unst_deforming_naca0012           = TestCase('unst_deforming_naca0012')
    unst_deforming_naca0012.cfg_dir   = "disc_adj_euler/naca0012_pitching_def"
    unst_deforming_naca0012.cfg_file  = "inv_NACA0012_pitching_deform.cfg"
    unst_deforming_naca0012.test_iter = 5
    unst_deforming_naca0012.test_vals = [-3.666074, -3.794974, -3.717659, -3.149285]
    unst_deforming_naca0012.unsteady  = True
    test_list.append(unst_deforming_naca0012)

    ######################################
    ### NICFD                          ###
    ######################################

    # ls89_sa
    ls89_sa           = TestCase('ls89_sa')
    ls89_sa.cfg_dir   = "nicf/LS89"
    ls89_sa.cfg_file  = "turb_SA_PR.cfg"
    ls89_sa.test_iter = 20
    ls89_sa.test_vals = [-5.041528, -13.379614, 0.179019, 0.420831]
    test_list.append(ls89_sa)

    # Rarefaction shock wave edge_VW
    edge_VW           = TestCase('edge_VW')
    edge_VW.cfg_dir   = "nicf/edge"
    edge_VW.cfg_file  = "edge_VW.cfg"
    edge_VW.test_iter = 20
    edge_VW.test_vals = [-8.901513, -2.707051, -0.000009, 0.000000]
    test_list.append(edge_VW)

    # Rarefaction shock wave edge_PPR
    edge_PPR           = TestCase('edge_PPR')
    edge_PPR.cfg_dir   = "nicf/edge"
    edge_PPR.cfg_file  = "edge_PPR.cfg"
    edge_PPR.test_iter = 20
    edge_PPR.test_vals = [-12.051128, -5.877603, -0.000034, 0.000000]
    test_list.append(edge_PPR)


    ######################################
    ### Turbomachinery                 ###
    ######################################

    # Aachen Turbine restart
    Aachen_3D_restart           = TestCase('aachen_turbine_restart')
    Aachen_3D_restart.cfg_dir   = "turbomachinery/Aachen_turbine"
    Aachen_3D_restart.cfg_file  = "aachen_3D_MP_restart.cfg"
    Aachen_3D_restart.test_iter = 5
    Aachen_3D_restart.test_vals = [-7.701521, -8.504903, -6.015989, -6.472108, -5.802011, -4.610460, -5.550750, -5.300715, -3.805240, -5.255179, -5.762910, -3.608951, -2.229611, -2.880310, -0.565038]
    Aachen_3D_restart.enabled_with_asan = False
    test_list.append(Aachen_3D_restart)

    # Jones APU Turbocharger restart
    Jones_tc_restart           = TestCase('jones_turbocharger_restart')
    Jones_tc_restart.cfg_dir   = "turbomachinery/APU_turbocharger"
    Jones_tc_restart.cfg_file  = "Jones_restart.cfg"
    Jones_tc_restart.test_iter = 5
    Jones_tc_restart.test_vals = [-0.151366, -0.171658, -8.195252, -2.499024, -7.362886, -1.883840, 73291.000000, 73291.000000, 0.020062, 82.380000]
    test_list.append(Jones_tc_restart)

    # 2D axial stage
    axial_stage2D           = TestCase('axial_stage2D')
    axial_stage2D.cfg_dir   = "turbomachinery/axial_stage_2D"
    axial_stage2D.cfg_file  = "Axial_stage2D.cfg"
    axial_stage2D.test_iter = 20
    axial_stage2D.test_vals = [1.166034, 1.598537, -2.928569, 2.573646, -2.527330, 3.016254, 106370.000000, 106370.000000, 5.726800, 64.384000]
    test_list.append(axial_stage2D)

    # 2D transonic stator restart
    transonic_stator_restart           = TestCase('transonic_stator_restart')
    transonic_stator_restart.cfg_dir   = "turbomachinery/transonic_stator_2D"
    transonic_stator_restart.cfg_file  = "transonic_stator_restart.cfg"
    transonic_stator_restart.test_iter = 20
    transonic_stator_restart.test_vals         = [-4.364091, -2.489509, -2.081581, 1.729990, -1.467009, 3.223101, -471620.000000, 94.839000, -0.071910]
    transonic_stator_restart.test_vals_aarch64 = [-4.367784, -2.492912, -2.082414, 1.727491, -1.466974, 3.224730, -471620.000000, 94.839000, -0.052082]
    test_list.append(transonic_stator_restart)

    # Multiple turbomachinery interface restart
    multi_interface                    = TestCase('multi_interface')
    multi_interface.cfg_dir            = "turbomachinery/multi_interface"
    multi_interface.cfg_file           = "multi_interface_rst.cfg"
    multi_interface.test_iter          = 5
    multi_interface.test_vals = [-8.634558, -8.895554, -9.348754]
    multi_interface.test_vals_aarch64 = [-8.632227, -8.894736, -9.348706]
    test_list.append(multi_interface)


    ######################################
    ### Sliding Mesh                   ###
    ######################################

    # Dry run Multizone
    uniform_flow_d         = TestCase('dry run Multizone')
    uniform_flow_d.cfg_dir   = "sliding_interface/uniform_flow"
    uniform_flow_d.cfg_file  = "uniform_NN.cfg"
    uniform_flow_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(uniform_flow_d)

    # Uniform flow
    uniform_flow         = TestCase('uniform_flow')
    uniform_flow.cfg_dir   = "sliding_interface/uniform_flow"
    uniform_flow.cfg_file  = "uniform_NN.cfg"
    uniform_flow.test_iter = 2
    uniform_flow.test_vals = [2.000000, 0.000000, -0.230680, -13.250344]
    uniform_flow.test_vals_aarch64 = [2.000000, 0.000000, -0.230641, -13.249000]
    uniform_flow.tol       = 0.000001
    uniform_flow.unsteady  = True
    uniform_flow.multizone = True
    test_list.append(uniform_flow)

    # Uniform flow, sliding mesh (WEIGHTED_AVERAGE)
    uniform_flow_WA = TestCase('uniform_flow_WA')
    uniform_flow_WA.cfg_dir = "sliding_interface/uniform_flow"
    uniform_flow_WA.cfg_file = "uniform_WA.cfg"
    uniform_flow_WA.test_iter = 2
    uniform_flow_WA.test_vals = [2.000000, 0.000000, -0.230680, -13.279104]
    uniform_flow_WA.tol = [0.0, 0.0, 1e-5, 1.0]  # last column: zone-2 residual at round-off level (uniform flow)
    uniform_flow_WA.unsteady = True
    uniform_flow_WA.multizone = True
    test_list.append(uniform_flow_WA)

    # Channel_2D, native SU2 binary mesh format (.su2b)
    # channel_2D_WA.cfg loads channel_2D_su2bin.su2b directly, so SU2_DEF must
    # first convert channel_2D.su2 (3 zones) into that binary mesh.
    channel_2D_su2bin_convert = TestCase('channel_2D_su2bin_convert')
    channel_2D_su2bin_convert.cfg_dir = "sliding_interface/channel_2D"
    channel_2D_su2bin_convert.cfg_file = "mesh_su2_to_su2bin.cfg"
    channel_2D_su2bin_convert.command = TestCase.Command(exec = "SU2_DEF")
    test_list.append(channel_2D_su2bin_convert)

    # Channel_2D
    channel_2D           = TestCase('channel_2D')
    channel_2D.cfg_dir   = "sliding_interface/channel_2D"
    channel_2D.cfg_file  = "channel_2D_WA.cfg"
    channel_2D.test_iter = 2
    channel_2D.test_vals = [2.000000, 0.000000, 0.399122, 0.350309, 0.405616]
    channel_2D.timeout   = 100
    channel_2D.unsteady  = True
    channel_2D.multizone = True
    test_list.append(channel_2D)

    # Channel_3D
    channel_3D           = TestCase('channel_3D')
    channel_3D.cfg_dir   = "sliding_interface/channel_3D"
    channel_3D.cfg_file  = "channel_3D_WA.cfg"
    channel_3D.test_iter = 1
    channel_3D.test_vals = [1.000000, 0.000000, 0.620565, 0.810174, 0.719150]
    channel_3D.test_vals_aarch64 = [1.000000, 0.000000, 0.620565, 0.810174, 0.719150]
    channel_3D.unsteady  = True
    channel_3D.multizone = True
    channel_3D.enabled_with_asan = False
    test_list.append(channel_3D)

    # Pipe
    pipe           = TestCase('pipe')
    pipe.cfg_dir   = "sliding_interface/pipe"
    pipe.cfg_file  = "pipe_NN.cfg"
    pipe.test_iter = 2
    pipe.test_vals = [0.452310, 0.562852, 0.974610, 1.031075]
    pipe.unsteady  = True
    pipe.multizone = True
    test_list.append(pipe)

    # Pipe, sliding mesh (WEIGHTED_AVERAGE)
    pipe_WA = TestCase('pipe_WA')
    pipe_WA.cfg_dir = "sliding_interface/pipe"
    pipe_WA.cfg_file = "pipe_WA.cfg"
    pipe_WA.test_iter = 2
    pipe_WA.test_vals = [2.000000, 0.000000, -1.566763, -0.408645, -0.407399, -0.040690, -0.267289]
    pipe_WA.unsteady = True
    pipe_WA.multizone = True
    test_list.append(pipe_WA)

    # Single stage, sliding mesh (WEIGHTED_AVERAGE)
    single_stage_WA = TestCase('single_stage_WA')
    single_stage_WA.cfg_dir = "sliding_interface/single_stage"
    single_stage_WA.cfg_file = "single_stage_WA.cfg"
    single_stage_WA.test_iter = 2
    single_stage_WA.test_vals = [2.000000, 0.000000, -0.831978, 0.066459]
    single_stage_WA.unsteady = True
    single_stage_WA.multizone = True
    test_list.append(single_stage_WA)

    # Rotating cylinders
    rotating_cylinders           = TestCase('rotating_cylinders')
    rotating_cylinders.cfg_dir   = "sliding_interface/rotating_cylinders"
    rotating_cylinders.cfg_file  = "rot_cylinders_WA.cfg"
    rotating_cylinders.test_iter = 3
    rotating_cylinders.test_vals = [3.000000, 0.000000, 0.686419, 1.152594, 1.145895]
    rotating_cylinders.unsteady  = True
    rotating_cylinders.multizone = True
    test_list.append(rotating_cylinders)

    # Supersonic vortex shedding
    supersonic_vortex_shedding           = TestCase('supersonic_vortex_shedding')
    supersonic_vortex_shedding.cfg_dir   = "sliding_interface/supersonic_vortex_shedding"
    supersonic_vortex_shedding.cfg_file  = "sup_vor_shed_WA.cfg"
    supersonic_vortex_shedding.test_iter = 5
    supersonic_vortex_shedding.test_vals = [5.000000, 0.000000, 1.128138, 1.064261]
    supersonic_vortex_shedding.unsteady  = True
    supersonic_vortex_shedding.multizone = True
    test_list.append(supersonic_vortex_shedding)

    # Bars_SST_2D
    bars_SST_2D           = TestCase('bars_SST_2D')
    bars_SST_2D.cfg_dir   = "sliding_interface/bars_SST_2D"
    bars_SST_2D.cfg_file  = "bars.cfg"
    bars_SST_2D.test_iter = 13
    bars_SST_2D.test_vals = [13.000000, -0.462805, -1.525513]
    bars_SST_2D.multizone = True
    test_list.append(bars_SST_2D)

    # Partially overlapping interface, 3D extrusion (quadrilateral interface faces, targets without overlap)
    partial_overlap_3D = TestCase('partial_overlap_3D')
    partial_overlap_3D.cfg_dir = "sliding_interface/partial_overlap"
    partial_overlap_3D.cfg_file = "partial_3D_WA_inclined.cfg"
    partial_overlap_3D.test_iter = 10
    partial_overlap_3D.test_vals = [10.000000, -2.337170, -2.272903]
    partial_overlap_3D.multizone = True
    test_list.append(partial_overlap_3D)

    # Sliding interface across a rotational periodic boundary (rotor-stator sector, inlet profile)
    periodic_rotation_3D = TestCase('periodic_rotation_3D')
    periodic_rotation_3D.cfg_dir = "sliding_interface/periodic_sector"
    periodic_rotation_3D.cfg_file = "sector_WA.cfg"
    periodic_rotation_3D.test_iter = 3
    periodic_rotation_3D.test_vals = [3.000000, 0.000000, -0.283622, -1.170123]
    periodic_rotation_3D.unsteady = True
    periodic_rotation_3D.multizone = True
    test_list.append(periodic_rotation_3D)

    # Same sector with three passive species (RANS SA): the species, not only the flow, cross the rotated periodic images
    periodic_species_3D = TestCase('periodic_species_3D')
    periodic_species_3D.cfg_dir = "sliding_interface/periodic_sector"
    periodic_species_3D.cfg_file = "sector_species_WA.cfg"
    periodic_species_3D.test_iter = 3
    periodic_species_3D.test_vals = [3.000000, 9.000000, 0.200001, 0.200001, 0.500002, 0.500002]
    periodic_species_3D.tol = [0.0, 0.0, 1e-5, 1e-5, 1e-5, 1e-5]  # a priori the inflow values 0.2 and 0.5; rotating the species of image donors gives 0.4904
    periodic_species_3D.unsteady = True
    periodic_species_3D.multizone = True
    test_list.append(periodic_species_3D)

    # Conservation of the sliding interface: INTERFACE_BALANCE fields (relative imbalance |F_A + F_B| / max(|F_A|, |F_B|)
    # of the fluxes exchanged on the two sides of each interface), converged coupling, last outer iteration only.

    # Interface conservation, planar interface sliding across a translational periodic boundary (exact: machine zero)
    conservation_translating_2D = TestCase('conservation_translating_2D')
    conservation_translating_2D.cfg_dir = "sliding_interface/bars_SST_2D"
    conservation_translating_2D.cfg_file = "conservation_translating_WA.cfg"
    conservation_translating_2D.test_iter = 11
    conservation_translating_2D.test_vals = [11.000000, 99.000000, 2.824900, 0.000000, 0.000000]
    conservation_translating_2D.tol = [0.0, 0.0, 1e-3, 1e-10, 1e-10]  # 12 steps (1.1 pitches): imbalances must be at machine zero (|.| <= 1e-10; 1.3e-13 here)
    conservation_translating_2D.unsteady = True
    conservation_translating_2D.multizone = True
    test_list.append(conservation_translating_2D)

    # Viscous part of the interface fluxes: same interface, RANS SA (mass imbalance at machine zero, energy imbalance from the viscous part)
    conservation_viscous_2D = TestCase('conservation_viscous_2D')
    conservation_viscous_2D.cfg_dir = "sliding_interface/bars_SST_2D"
    conservation_viscous_2D.cfg_file = "conservation_viscous_WA.cfg"
    conservation_viscous_2D.test_iter = 3
    conservation_viscous_2D.test_vals = [3.000000, 99.000000, 2.253800, 0.000000, 1.8696e-07]
    conservation_viscous_2D.tol = [0.0, 0.0, 1e-3, 1e-10, 2e-10]  # mass imbalance at machine zero (6.8e-14 here); energy ~0.1 %: x86, arm64, serial and parallel agree in every printed digit
    conservation_viscous_2D.unsteady = True
    conservation_viscous_2D.multizone = True
    test_list.append(conservation_viscous_2D)

    # Same, laminar NAVIER_STOKES (the donor zone's primitives are read before that zone iterates)
    conservation_laminar_2D = TestCase('conservation_laminar_2D')
    conservation_laminar_2D.cfg_dir = "sliding_interface/bars_SST_2D"
    conservation_laminar_2D.cfg_file = "conservation_laminar_WA.cfg"
    conservation_laminar_2D.test_iter = 1
    conservation_laminar_2D.test_vals = [1.000000, 99.000000, 2.068400, 0.000000, 1.7515e-07]
    conservation_laminar_2D.tol = [0.0, 0.0, 1e-3, 1e-10, 2e-10]  # as conservation_viscous_2D (1.1e-13 here); without initial primitives the run stops with NaN
    conservation_laminar_2D.unsteady = True
    conservation_laminar_2D.multizone = True
    test_list.append(conservation_laminar_2D)

    # Interface conservation, rotor-stator sector across a rotational periodic boundary (floor from the hub/casing arcs)
    conservation_sector_3D = TestCase('conservation_sector_3D')
    conservation_sector_3D.cfg_dir = "sliding_interface/periodic_sector"
    conservation_sector_3D.cfg_file = "conservation_sector_WA.cfg"
    conservation_sector_3D.test_iter = 11
    conservation_sector_3D.test_vals = [11.000000, 199.000000, 13.492000, 1.1568e-04, 1.1396e-04]
    conservation_sector_3D.tol = [0.0, 0.0, 1e-2, 1e-7, 1e-7]  # ~0.1 % of the values: x86, arm64, serial and parallel agree in every printed digit
    conservation_sector_3D.unsteady = True
    conservation_sector_3D.multizone = True
    test_list.append(conservation_sector_3D)

    # Same, nearest neighbour (control)
    conservation_sector_3D_NN = TestCase('conservation_sector_3D_NN')
    conservation_sector_3D_NN.cfg_dir = "sliding_interface/periodic_sector"
    conservation_sector_3D_NN.cfg_file = "conservation_sector_NN.cfg"
    conservation_sector_3D_NN.test_iter = 11
    conservation_sector_3D_NN.test_vals = [11.000000, 199.000000, 13.544000, 7.7500e-03, 2.4248e-03]
    conservation_sector_3D_NN.tol = [0.0, 0.0, 1e-2, 8e-6, 3e-6]
    conservation_sector_3D_NN.unsteady = True
    conservation_sector_3D_NN.multizone = True
    test_list.append(conservation_sector_3D_NN)

    # Interface conservation, curved non-matching interfaces in a closed box (geometric floors, global mass drift)
    conservation_closed_2D = TestCase('conservation_closed_2D')
    conservation_closed_2D.cfg_dir = "sliding_interface/closed_rotating_cylinders"
    conservation_closed_2D.cfg_file = "conservation_closed_WA.cfg"
    conservation_closed_2D.test_iter = 3
    conservation_closed_2D.test_vals = [3.000000, 99.000000, 2.8785e-04, 3.4763e-04, 1.3342e-07, 3.3995e-07]
    conservation_closed_2D.tol = [0.0, 0.0, 3e-7, 4e-7, 2e-10, 4e-10]  # ~0.1 % of the values: x86, arm64, serial and parallel agree in every printed digit
    conservation_closed_2D.unsteady = True
    conservation_closed_2D.multizone = True
    test_list.append(conservation_closed_2D)

    # Same, nearest neighbour (control)
    conservation_closed_2D_NN = TestCase('conservation_closed_2D_NN')
    conservation_closed_2D_NN.cfg_dir = "sliding_interface/closed_rotating_cylinders"
    conservation_closed_2D_NN.cfg_file = "conservation_closed_NN.cfg"
    conservation_closed_2D_NN.test_iter = 3
    conservation_closed_2D_NN.test_vals = [3.000000, 99.000000, 2.2389e-02, 8.3413e-03, 9.7284e-06]
    conservation_closed_2D_NN.tol = [0.0, 0.0, 3e-5, 9e-6, 1e-8]
    conservation_closed_2D_NN.unsteady = True
    conservation_closed_2D_NN.multizone = True
    test_list.append(conservation_closed_2D_NN)

    # Interface conservation, curved non-matching circle in a closed annulus box (2D; own light mesh)
    conservation_annulus_2D = TestCase('conservation_annulus_2D')
    conservation_annulus_2D.cfg_dir = "sliding_interface/closed_rotating_cylinders"
    conservation_annulus_2D.cfg_file = "conservation_annulus_2D_WA.cfg"
    conservation_annulus_2D.test_iter = 11
    conservation_annulus_2D.test_vals = [11.000000, 99.000000, 4.208200, 1.1453e-03, 8.4384e-04, 3.3850e-05]
    conservation_annulus_2D.tol = [0.0, 0.0, 5e-3, 2e-6, 9e-7, 4e-8]  # ~0.1 % of the values: x86, arm64, serial and parallel agree in every printed digit
    conservation_annulus_2D.unsteady = True
    conservation_annulus_2D.multizone = True
    test_list.append(conservation_annulus_2D)

    # Interface conservation, curved non-matching circle in a closed annulus box (3D, extruded, quadrilateral faces; own light mesh)
    conservation_annulus_3D = TestCase('conservation_annulus_3D')
    conservation_annulus_3D.cfg_dir = "sliding_interface/closed_rotating_cylinders"
    conservation_annulus_3D.cfg_file = "conservation_annulus_3D_WA.cfg"
    conservation_annulus_3D.test_iter = 11
    conservation_annulus_3D.test_vals = [11.000000, 99.000000, 0.204860, 1.1890e-03, 1.0562e-03, 3.3312e-05]
    conservation_annulus_3D.tol = [0.0, 0.0, 3e-4, 2e-6, 2e-6, 4e-8]
    conservation_annulus_3D.unsteady = True
    conservation_annulus_3D.multizone = True
    test_list.append(conservation_annulus_3D)

    # Interface conservation, partial overlap (imbalance = share of the flux through the part that overlaps nothing)
    conservation_partial_2D = TestCase('conservation_partial_2D')
    conservation_partial_2D.cfg_dir = "sliding_interface/partial_overlap"
    conservation_partial_2D.cfg_file = "conservation_partial_2D_WA.cfg"
    conservation_partial_2D.test_iter = 299
    conservation_partial_2D.test_vals = [299.000000, 122.560000, 0.184810, 0.184200]
    conservation_partial_2D.tol = [0.0, 0.1, 2e-4, 2e-4]
    conservation_partial_2D.multizone = True
    test_list.append(conservation_partial_2D)

    # Consistency, uniform flow through a partial overlap: residuals at round-off, imbalance exactly the uncovered fraction 0.2
    consistency_partial_2D = TestCase('consistency_partial_2D')
    consistency_partial_2D.cfg_dir = "sliding_interface/partial_overlap"
    consistency_partial_2D.cfg_file = "consistency_partial_2D_WA.cfg"
    consistency_partial_2D.test_iter = 99
    consistency_partial_2D.test_vals = [99.000000, -15.000000, -15.000000, 0.200000]
    consistency_partial_2D.tol = [0.0, 2.5, 2.5, 1e-5]  # 100 iterations: residuals at round-off (log10 in [-17.5, -12.5]), imbalance = uncovered fraction 0.2
    consistency_partial_2D.multizone = True
    test_list.append(consistency_partial_2D)

    # Same, 3D extrusion
    consistency_partial_3D = TestCase('consistency_partial_3D')
    consistency_partial_3D.cfg_dir = "sliding_interface/partial_overlap"
    consistency_partial_3D.cfg_file = "consistency_partial_3D_WA.cfg"
    consistency_partial_3D.test_iter = 99
    consistency_partial_3D.test_vals = [99.000000, -16.000000, -15.500000, 0.200000]
    consistency_partial_3D.tol = [0.0, 2.5, 2.5, 1e-5]  # 100 iterations: residuals at round-off, imbalance = uncovered fraction 0.2
    consistency_partial_3D.multizone = True
    test_list.append(consistency_partial_3D)

    # Sliding mesh with incompressible flows (steady)
    slinc_steady           = TestCase('slinc_steady')
    slinc_steady.cfg_dir   = "sliding_interface/incompressible_steady"
    slinc_steady.cfg_file  = "config.cfg"
    slinc_steady.test_iter = 19
    slinc_steady.test_vals = [19.000000, -1.204477, -1.488901]
    slinc_steady.timeout   = 100
    slinc_steady.multizone = True
    test_list.append(slinc_steady)

    # Sliding mesh with incompressible flows (unsteady)
    slinc_unsteady = TestCase('slinc_unsteady')
    slinc_unsteady.cfg_dir = "sliding_interface/incompressible_unsteady"
    slinc_unsteady.cfg_file = "config.cfg"
    slinc_unsteady.test_iter = 2
    slinc_unsteady.test_vals = [2.000000, 0.000000, -0.067471, -1.527360]
    slinc_unsteady.unsteady = True
    slinc_unsteady.multizone = True
    test_list.append(slinc_unsteady)

    ##########################
    ### FEA - FSI          ###
    ##########################

    # Dry run FEA
    statbeam3d_d           = TestCase('dry run FEA')
    statbeam3d_d.cfg_dir   = "fea_fsi/StatBeam_3d"
    statbeam3d_d.cfg_file  = "configBeam_3d.cfg"
    statbeam3d_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(statbeam3d_d)

    # Static beam, 3d
    statbeam3d           = TestCase('statbeam3d')
    statbeam3d.cfg_dir   = "fea_fsi/StatBeam_3d"
    statbeam3d.cfg_file  = "configBeam_3d.cfg"
    statbeam3d.test_iter = 0
    statbeam3d.test_vals = [-6.192310, -5.950395, -6.079363, 110190.000000]
    statbeam3d.test_vals_aarch64 = [-6.166287, -5.938291, -6.069768, 110190] #last 4 columns
    test_list.append(statbeam3d)

    # Mix elem, 3d beam, Knowles
    knowlesbeam           = TestCase('mixelemknowles')
    knowlesbeam.cfg_dir   = "fea_fsi/MixElemsKnowles"
    knowlesbeam.cfg_file  = "config.cfg"
    knowlesbeam.test_iter = 0
    knowlesbeam.test_vals = [-14.472698, -13.540078, -28.049079, 0.445030, 9.730600]
    knowlesbeam.test_vals_aarch64 = [-14.475326, -13.54641, -28.057487, 0.44503, 9.7306] #last 5 columns
    knowlesbeam.tol       = 0.0001
    test_list.append(knowlesbeam)

    # Dynamic beam, 2d
    dynbeam2d           = TestCase('dynbeam2d')
    dynbeam2d.cfg_dir   = "fea_fsi/DynBeam_2d"
    dynbeam2d.cfg_file  = "configBeam_2d.cfg"
    dynbeam2d.unsteady  = True
    dynbeam2d.test_iter = 6
    dynbeam2d.test_vals = [-3.240012, 2.895060, -0.353140, 76220]
    test_list.append(dynbeam2d)

    # FSI, 2d
    fsi2d           = TestCase('fsi2d')
    fsi2d.cfg_dir   = "fea_fsi/WallChannel_2d"
    fsi2d.cfg_file  = "configFSI.cfg"
    fsi2d.test_iter = 4
    fsi2d.test_vals = [4.000000, 0.000000, -3.725521, -4.278759]
    fsi2d.multizone = True
    fsi2d.unsteady  = True
    test_list.append(fsi2d)

    # FSI+CHT, Static, 2D, new mesh solver
    fsi_cht = TestCase('fsi_cht')
    fsi_cht.cfg_dir = "fea_fsi/stat_fsi"
    fsi_cht.cfg_file = "config.cfg"
    fsi_cht.test_iter = 20
    fsi_cht.test_vals = [5.000000, -5.077017, -5.379790, -9.247806, -9.320697, -9.185010, 608.350000, -0.012973, 0.000000, 29.000000]
    fsi_cht.multizone = True
    test_list.append(fsi_cht)

    # FSI, Dynamic, 2D, new mesh solver
    dyn_fsi           = TestCase('dyn_fsi')
    dyn_fsi.cfg_dir   = "fea_fsi/dyn_fsi"
    dyn_fsi.cfg_file  = "config.cfg"
    dyn_fsi.test_iter = 4
    dyn_fsi.test_vals = [-4.328792, -4.153004, 0.000000, 85.000000]
    dyn_fsi.multizone = True
    dyn_fsi.unsteady  = True
    test_list.append(dyn_fsi)

    # FSI, 2D airfoil with RBF interpolation
    airfoilRBF           = TestCase('airfoil_fsi_rbf')
    airfoilRBF.cfg_dir   = "fea_fsi/Airfoil_RBF"
    airfoilRBF.cfg_file  = "config.cfg"
    airfoilRBF.test_iter = 1
    airfoilRBF.test_vals = [1.000000, 0.030416, -3.530954]
    airfoilRBF.tol       = 0.0001
    airfoilRBF.multizone = True
    test_list.append(airfoilRBF)

    # ###############################
    # ### Radiative Heat Transfer ###
    # ###############################]

    # Radiative heat transfer
    p1rad           = TestCase('p1rad')
    p1rad.cfg_dir   = "radiation/p1model"
    p1rad.cfg_file  = "configp1.cfg"
    p1rad.test_iter = 50
    p1rad.test_vals = [-8.284673, -8.008659, -2.424204, 0.389030, -56.560000]
    test_list.append(p1rad)

    # ###############################
    # ### Conjugate heat transfer ###
    # ###############################

    # Dry run CHT
    cht_incompressible_d           = TestCase('dry run CHT')
    cht_incompressible_d.cfg_dir   = "coupled_cht/incomp_2d"
    cht_incompressible_d.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_incompressible_d.command   = TestCase.Command(exec = "SU2_CFD", param = "-d")
    test_list.append(cht_incompressible_d)

    # CHT incompressible
    cht_incompressible           = TestCase('cht_incompressible')
    cht_incompressible.cfg_dir   = "coupled_cht/incomp_2d"
    cht_incompressible.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_incompressible.test_iter = 10
    cht_incompressible.test_vals = [-1.376345, -0.591212, -0.591212, -0.591212]
    cht_incompressible.multizone = True
    test_list.append(cht_incompressible)

     # CHT compressible
    cht_incompressible           = TestCase('cht_compressible')
    cht_incompressible.cfg_dir   = "coupled_cht/comp_2d"
    cht_incompressible.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_incompressible.test_iter = 10
    cht_incompressible.test_vals = [-4.256042, -0.532747, -0.532747, -0.532747]
    cht_incompressible.multizone = True
    test_list.append(cht_incompressible)

    ##############################################
    ### Method of Manufactured Solutions (MMS) ###
    ##############################################

    # FVM, compressible, euler (periodic isentropic vortex)
    mms_fvm_vortex           = TestCase('mms_fvm_vortex')
    mms_fvm_vortex.cfg_dir   = "mms/fvm_euler"
    mms_fvm_vortex.cfg_file  = "inv_mms_vortex.cfg"
    mms_fvm_vortex.test_iter = 10
    mms_fvm_vortex.test_vals = [-5.704300, -4.848072, 0.000000, 0.000000]
    mms_fvm_vortex.unsteady  = True
    test_list.append(mms_fvm_vortex)

    # FVM, compressible, laminar N-S
    mms_fvm_ns           = TestCase('mms_fvm_ns')
    mms_fvm_ns.cfg_dir   = "mms/fvm_navierstokes"
    mms_fvm_ns.cfg_file  = "lam_mms_roe.cfg"
    mms_fvm_ns.test_iter = 20
    mms_fvm_ns.test_vals = [-2.808514, 2.152654, 0.000000, 0.000000]
    mms_fvm_ns.tol       = 0.0001
    test_list.append(mms_fvm_ns)

    # FVM, incompressible, euler
    mms_fvm_inc_euler           = TestCase('mms_fvm_inc_euler')
    mms_fvm_inc_euler.cfg_dir   = "mms/fvm_incomp_euler"
    mms_fvm_inc_euler.cfg_file  = "inv_mms_jst.cfg"
    mms_fvm_inc_euler.test_iter = 20
    mms_fvm_inc_euler.test_vals = [-9.128345, -9.441741, 0.000000, 0.000000]
    mms_fvm_inc_euler.tol       = 0.0001
    test_list.append(mms_fvm_inc_euler)

    # FVM, incompressible, laminar N-S
    mms_fvm_inc_ns           = TestCase('mms_fvm_inc_ns')
    mms_fvm_inc_ns.cfg_dir   = "mms/fvm_incomp_navierstokes"
    mms_fvm_inc_ns.cfg_file  = "lam_mms_fds.cfg"
    mms_fvm_inc_ns.test_iter = 20
    mms_fvm_inc_ns.test_vals = [-7.414944, -7.631546, 0.000000, 0.000000]
    mms_fvm_inc_ns.tol       = 0.0001
    test_list.append(mms_fvm_inc_ns)

    # DG, compressible, euler
    ringleb_dg_euler           = TestCase('ringleb_dg_euler')
    ringleb_dg_euler.cfg_dir   = "mms/dg_ringleb"
    ringleb_dg_euler.cfg_file  = "ringleb_dg.cfg"
    ringleb_dg_euler.test_iter = 100
    ringleb_dg_euler.test_vals = [-5.136652, -4.724941, 0.000000, 0.000000]
    ringleb_dg_euler.tol       = 0.0001
    test_list.append(ringleb_dg_euler)

    # DG, compressible, laminar N-S
    mms_dg_ns           = TestCase('mms_dg_ns')
    mms_dg_ns.cfg_dir   = "mms/dg_navierstokes"
    mms_dg_ns.cfg_file  = "lam_mms_dg.cfg"
    mms_dg_ns.test_iter = 100
    mms_dg_ns.test_vals = [-1.845393, 3.520699, 0.000000, 0.000000]
    mms_dg_ns.tol       = 0.0001
    test_list.append(mms_dg_ns)

    # DG, compressible, laminar N-S 3D
    mms_dg_ns_3d           = TestCase('mms_dg_ns_3d')
    mms_dg_ns_3d.cfg_dir   = "mms/dg_navierstokes_3d"
    mms_dg_ns_3d.cfg_file  = "lam_mms_dg_3d.cfg"
    mms_dg_ns_3d.test_iter = 100
    mms_dg_ns_3d.test_vals = [-0.146826, 5.356413, 0.000000, 0.000000]
    mms_dg_ns_3d.tol       = 0.0001
    test_list.append(mms_dg_ns_3d)

    ######################################
    ### CGNS writer                    ###
    ######################################

    # The CGNS output of a 2D mesh is read back as mesh, with the restart written by the same run.
    # The read-back test must run after the test that writes the files.
    cgns_output = TestCase('cgns_output')
    cgns_output.cfg_dir = "output_writers"
    cgns_output.cfg_file = "cgns_output.cfg"
    cgns_output.test_iter = 2
    cgns_output.test_vals = [-1.684071, 0.454658, 3.802835, -2.624573, 6.956844, 0.091480]
    test_list.append(cgns_output)

    cgns_mesh_readback = TestCase('cgns_mesh_readback')
    cgns_mesh_readback.cfg_dir = "output_writers"
    cgns_mesh_readback.cfg_file = "cgns_mesh_readback.cfg"
    cgns_mesh_readback.test_iter = 2
    cgns_mesh_readback.test_vals = [-2.480775, 0.352445, 2.998807, -3.103293, 6.892515, 0.085107]
    test_list.append(cgns_mesh_readback)

    # Same for a 3D mesh with mixed elements, whose boundaries are written as MIXED sections.
    cgns_output_bend = TestCase('cgns_output_bend')
    cgns_output_bend.cfg_dir = "output_writers"
    cgns_output_bend.cfg_file = "cgns_output_bend.cfg"
    cgns_output_bend.test_iter = 2
    cgns_output_bend.test_vals = [-2.420818, -2.225454, -2.551501, -3.067128, 2.673612]
    test_list.append(cgns_output_bend)

    cgns_mesh_readback_bend = TestCase('cgns_mesh_readback_bend')
    cgns_mesh_readback_bend.cfg_dir = "output_writers"
    cgns_mesh_readback_bend.cfg_file = "cgns_mesh_readback_bend.cfg"
    cgns_mesh_readback_bend.test_iter = 2
    cgns_mesh_readback_bend.test_vals = [-3.254168, -2.756564, -3.006605, -3.572686, 4.308287]
    test_list.append(cgns_mesh_readback_bend)

    # CGNS mesh whose boundaries are split in several sections, grouped into markers by the ZoneBC.
    cgns_reader_sections = TestCase('cgns_reader_sections')
    cgns_reader_sections.cfg_dir = "cgns_reader"
    cgns_reader_sections.cfg_file = "channel_sections.cfg"
    cgns_reader_sections.test_iter = 9
    cgns_reader_sections.test_vals = [-4.344864, -1.284117, -3.081432, 0.924734]
    test_list.append(cgns_reader_sections)

    # Same case with the default marker names, one marker per section. Same results as cgns_reader_sections.
    cgns_reader_section_names = TestCase('cgns_reader_section_names')
    cgns_reader_section_names.cfg_dir = "cgns_reader"
    cgns_reader_section_names.cfg_file = "channel_section_names.cfg"
    cgns_reader_section_names.test_iter = 9
    cgns_reader_section_names.test_vals = [-4.344864, -1.284117, -3.081432, 0.924734]
    test_list.append(cgns_reader_section_names)

    # Same case with boundary conditions given by lists, partly covered sections and conflicting names.
    # Same results as cgns_reader_sections.
    cgns_reader_lists = TestCase('cgns_reader_lists')
    cgns_reader_lists.cfg_dir = "cgns_reader"
    cgns_reader_lists.cfg_file = "channel_lists.cfg"
    cgns_reader_lists.test_iter = 9
    cgns_reader_lists.test_vals = [-4.344864, -1.284117, -3.081432, 0.924734]
    test_list.append(cgns_reader_lists)

    ######################################
    ### RUN TESTS                      ###
    ######################################

    # set suitable defaults unless something else has been specified
    # command: "SU2_CFD"
    # timeout: 1600
    # tol:     0.00001
    for test in test_list:
        if test.command.empty():
            test.command = TestCase.Command(exec = "SU2_CFD")
        if test.timeout == 0:
            test.timeout = 1600
        if test.tol == 0.0:
            test.tol = 0.00001

    pass_list = [ test.run_test(args.tsan, args.asan) for test in test_list ]

    # Check the surface CSV header and values when COMPACT omits SOLUTION.
    surface_csv = TestCase('surface_csv_compact')
    surface_csv.cfg_dir = "output_writers"
    surface_csv.cfg_file = "surface_csv_compact.cfg"
    surface_csv.test_iter = 0
    surface_csv.command = TestCase.Command(exec = "SU2_CFD")
    surface_csv.timeout = 1600
    surface_csv.reference_file = "surface_csv_compact.csv.ref"
    surface_csv.test_file = "surface_csv_compact.csv"
    surface_csv.tol_file_percent = 0.00001
    pass_list.append(surface_csv.run_filediff(args.tsan, args.asan))
    test_list.append(surface_csv)

    # Nastran bulk data parser unit tests
    nastran_parser = TestCase('pysu2_nastran')
    # The CI container runs this script from a copied tests/TestCases tree, so
    # the repo-relative path does not exist there; use the installed copy that
    # SU2_RUN points to and fall back to the source tree for local runs.
    nastran_test = os.path.join(
        os.environ.get('SU2_RUN', ''),
        'SU2_Nastran',
        'test_pysu2_nastran.py',
    )
    if not os.path.isfile(nastran_test):
        nastran_test = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            'SU2_PY',
            'SU2_Nastran',
            'test_pysu2_nastran.py',
        )
    pass_list.append(subprocess.call([sys.executable, nastran_test]) == 0)
    test_list.append(nastran_parser)


    ######################################
    ### RUN SU2_GEO TESTS              ###
    ######################################

    # NACA0012
    naca0012_geo           = TestCase('naca0012_geo')
    naca0012_geo.cfg_dir   = "optimization_euler/steady_naca0012"
    naca0012_geo.cfg_file  = "inv_NACA0012_adv.cfg"
    naca0012_geo.test_vals = [1.000000, 62.045500, 0.120011, 0.000000]
    naca0012_geo.command   =  TestCase.Command(exec = "SU2_GEO")
    naca0012_geo.timeout   = 1600
    naca0012_geo.tol       = 0.00001
    pass_list.append(naca0012_geo.run_geo(args.tsan, args.asan))
    test_list.append(naca0012_geo)

    ######################################
    ### RUN SU2_DEF TESTS              ###
    ######################################

    # intersection prevention
    intersect_def            = TestCase('intersectionprevention')
    intersect_def.cfg_dir   = "deformation/intersection_prevention"
    intersect_def.cfg_file  = "def_intersect.cfg"
    intersect_def.test_iter = 10
    intersect_def.test_vals = [0.000112]
    intersect_def.command   =  TestCase.Command(exec = "SU2_DEF")
    intersect_def.timeout   = 1600
    intersect_def.tol       = 1e-04

    pass_list.append(intersect_def.run_def(args.tsan, args.asan))
    test_list.append(intersect_def)

    # Inviscid NACA0012 (triangles)
    naca0012_def            = TestCase('naca0012_def')
    naca0012_def.cfg_dir   = "deformation/naca0012"
    naca0012_def.cfg_file  = "def_NACA0012.cfg"
    naca0012_def.test_iter = 10
    naca0012_def.test_vals = [0.0034470]
    naca0012_def.command   =  TestCase.Command(exec = "SU2_DEF")
    naca0012_def.timeout   = 1600
    naca0012_def.tol       = 1e-06

    pass_list.append(naca0012_def.run_def(args.tsan, args.asan))
    test_list.append(naca0012_def)

    # Inviscid NACA0012 based on SURFACE_FILE input (surface_bump.dat)
    naca0012_def_file            = TestCase('naca0012_def_file')
    naca0012_def_file.cfg_dir   = "deformation/naca0012"
    naca0012_def_file.cfg_file  = "surface_file_NACA0012.cfg"
    naca0012_def_file.test_iter = 10
    naca0012_def_file.test_vals = [0.0034470]
    naca0012_def_file.command   =  TestCase.Command(exec = "SU2_DEF")
    naca0012_def_file.timeout   = 1600
    naca0012_def_file.tol       = 1e-6

    pass_list.append(naca0012_def_file.run_def(args.tsan, args.asan))
    test_list.append(naca0012_def_file)

    # RAE2822 (mixed tris + quads)
    rae2822_def            = TestCase('rae2822_def')
    rae2822_def.cfg_dir   = "deformation/rae2822"
    rae2822_def.cfg_file  = "def_RAE2822.cfg"
    rae2822_def.test_iter = 10
    rae2822_def.test_vals = [0.0000000]
    rae2822_def.command   =  TestCase.Command(exec = "SU2_DEF")
    rae2822_def.timeout   = 1600
    rae2822_def.tol       = 1e-06

    pass_list.append(rae2822_def.run_def(args.tsan, args.asan))
    test_list.append(rae2822_def)

    # Turb NACA4412 (quads, wall distance)
    naca4412_def            = TestCase('naca4412_def')
    naca4412_def.cfg_dir   = "deformation/naca4412"
    naca4412_def.cfg_file  = "def_NACA4412.cfg"
    naca4412_def.test_iter = 10
    naca4412_def.test_vals = [0.0000000]
    naca4412_def.command   =  TestCase.Command(exec = "SU2_DEF")
    naca4412_def.timeout   = 1600
    naca4412_def.tol       = 1e-06

    pass_list.append(naca4412_def.run_def(args.tsan, args.asan))
    test_list.append(naca4412_def)

    # Brick of tets (inverse volume)
    brick_tets_def            = TestCase('brick_tets_def')
    brick_tets_def.cfg_dir   = "deformation/brick_tets"
    brick_tets_def.cfg_file  = "def_brick_tets.cfg"
    brick_tets_def.test_iter = 10
    brick_tets_def.test_vals = [0.0008970]
    brick_tets_def.command   =  TestCase.Command(exec = "SU2_DEF")
    brick_tets_def.timeout   = 1600
    brick_tets_def.tol       = 1e-06

    pass_list.append(brick_tets_def.run_def(args.tsan, args.asan))
    test_list.append(brick_tets_def)

    # Brick of isotropic hexas (inverse volume)
    brick_hex_def           = TestCase('brick_hex_def')
    brick_hex_def.cfg_dir   = "deformation/brick_hex"
    brick_hex_def.cfg_file  = "def_brick_hex.cfg"
    brick_hex_def.test_iter = 10
    brick_hex_def.test_vals = [0.0002080]
    brick_hex_def.command   =  TestCase.Command(exec = "SU2_DEF")
    brick_hex_def.timeout   = 1600
    brick_hex_def.tol       = 1e-06

    pass_list.append(brick_hex_def.run_def(args.tsan, args.asan))
    test_list.append(brick_hex_def)

    # Brick with a pyramid layer (inverse volume)
    brick_pyra_def           = TestCase('brick_pyra_def')
    brick_pyra_def.cfg_dir   = "deformation/brick_pyra"
    brick_pyra_def.cfg_file  = "def_brick_pyra.cfg"
    brick_pyra_def.test_iter = 10
    brick_pyra_def.test_vals = [0.0015010]
    brick_pyra_def.command   =  TestCase.Command(exec = "SU2_DEF")
    brick_pyra_def.timeout   = 1600
    brick_pyra_def.tol       = 1e-06

    pass_list.append(brick_pyra_def.run_def(args.tsan, args.asan))
    test_list.append(brick_pyra_def)

    # Brick of isotropic prisms (inverse volume)
    brick_prism_def           = TestCase('brick_prism_def')
    brick_prism_def.cfg_dir   = "deformation/brick_prism"
    brick_prism_def.cfg_file  = "def_brick_prism.cfg"
    brick_prism_def.test_iter = 10
    brick_prism_def.test_vals = [0.0021210]
    brick_prism_def.command   =  TestCase.Command(exec = "SU2_DEF")
    brick_prism_def.timeout   = 1600
    brick_prism_def.tol       = 1e-06

    pass_list.append(brick_prism_def.run_def(args.tsan, args.asan))
    test_list.append(brick_prism_def)

    # Brick of prisms with high aspect ratio cells near the wall (wall distance)
    brick_prism_rans_def           = TestCase('brick_prism_rans_def')
    brick_prism_rans_def.cfg_dir   = "deformation/brick_prism_rans"
    brick_prism_rans_def.cfg_file  = "def_brick_prism_rans.cfg"
    brick_prism_rans_def.test_iter = 10
    brick_prism_rans_def.test_vals = [0.0000000]
    brick_prism_rans_def.command   =  TestCase.Command(exec = "SU2_DEF")
    brick_prism_rans_def.timeout   = 1600
    brick_prism_rans_def.tol       = 1e-06

    pass_list.append(brick_prism_rans_def.run_def(args.tsan, args.asan))
    test_list.append(brick_prism_rans_def)

    # Brick of hexas with high aspect ratio cells near the wall (inverse volume)
    brick_hex_rans_def           = TestCase('brick_hex_rans_def')
    brick_hex_rans_def.cfg_dir   = "deformation/brick_hex_rans"
    brick_hex_rans_def.cfg_file  = "def_brick_hex_rans.cfg"
    brick_hex_rans_def.test_iter = 10
    brick_hex_rans_def.test_vals = [0.0000000]
    brick_hex_rans_def.command   =  TestCase.Command(exec = "SU2_DEF")
    brick_hex_rans_def.timeout   = 1600
    brick_hex_rans_def.tol       = 1e-06

    pass_list.append(brick_hex_rans_def.run_def(args.tsan, args.asan))
    test_list.append(brick_hex_rans_def)

    # Cylindrical FFD test
    cylinder_ffd_def           = TestCase('cylinder_ffd_def')
    cylinder_ffd_def.cfg_dir   = "deformation/cylindrical_ffd"
    cylinder_ffd_def.cfg_file  = "def_cylindrical.cfg"
    cylinder_ffd_def.test_iter = 10
    cylinder_ffd_def.test_vals = [0.0004700]
    cylinder_ffd_def.command   =  TestCase.Command(exec = "SU2_DEF")
    cylinder_ffd_def.timeout   = 1600
    cylinder_ffd_def.tol       = 1e-06

    pass_list.append(cylinder_ffd_def.run_def(args.tsan, args.asan))
    test_list.append(cylinder_ffd_def)

    # Spherical FFD test
    sphere_ffd_def           = TestCase('sphere_ffd_def')
    sphere_ffd_def.cfg_dir   = "deformation/spherical_ffd"
    sphere_ffd_def.cfg_file  = "def_spherical.cfg"
    sphere_ffd_def.test_iter = 10
    sphere_ffd_def.test_vals = [0.0035670]
    sphere_ffd_def.command   =  TestCase.Command(exec = "SU2_DEF")
    sphere_ffd_def.timeout   = 1600
    sphere_ffd_def.tol       = 1e-06

    pass_list.append(sphere_ffd_def.run_def(args.tsan, args.asan))
    test_list.append(sphere_ffd_def)

    # Spherical FFD test using BSplines
    sphere_ffd_def_bspline           = TestCase('sphere_ffd_def_bspline')
    sphere_ffd_def_bspline.cfg_dir   = "deformation/spherical_ffd"
    sphere_ffd_def_bspline.cfg_file  = "def_spherical_bspline.cfg"
    sphere_ffd_def_bspline.test_iter = 10
    sphere_ffd_def_bspline.test_vals = [0.0020680]
    sphere_ffd_def_bspline.command   =  TestCase.Command(exec = "SU2_DEF")
    sphere_ffd_def_bspline.timeout   = 1600
    sphere_ffd_def_bspline.tol       = 1e-06

    pass_list.append(sphere_ffd_def_bspline.run_def(args.tsan, args.asan))
    test_list.append(sphere_ffd_def_bspline)

    ######################################
    ### RUN PYTHON TESTS               ###
    ######################################

    # test continuous_adjoint.py
    contadj_euler_py = TestCase('contadj_euler_py')
    contadj_euler_py.cfg_dir = "cont_adj_euler/naca0012"
    contadj_euler_py.cfg_file  = "inv_NACA0012.cfg"
    contadj_euler_py.test_iter = 10
    contadj_euler_py.command   =  TestCase.Command(exec = "continuous_adjoint.py", param = "-f")
    contadj_euler_py.timeout   = 1600
    contadj_euler_py.reference_file = "of_grad_cd.dat.ref"
    contadj_euler_py.test_file = "of_grad_cd.dat"
    contadj_euler_py.enabled_with_asan = False
    pass_list.append(contadj_euler_py.run_filediff(args.tsan, args.asan))
    test_list.append(contadj_euler_py)

    # test shape_optimization.py
    shape_opt_euler_py           = TestCase('shape_opt_euler_py')
    shape_opt_euler_py.cfg_dir   = "optimization_euler/steady_naca0012"
    shape_opt_euler_py.cfg_file  = "inv_NACA0012_adv.cfg"
    shape_opt_euler_py.test_iter = 1
    shape_opt_euler_py.test_vals = [1.000000, 1.000000, 0.000021, 0.003642]
    shape_opt_euler_py.command   =  TestCase.Command(exec = "shape_optimization.py", param = "-g CONTINUOUS_ADJOINT -f")
    shape_opt_euler_py.timeout   = 1600
    shape_opt_euler_py.tol       = 0.00001
    shape_opt_euler_py.enabled_with_asan = False
    pass_list.append(shape_opt_euler_py.run_opt(args.tsan, args.asan))
    test_list.append(shape_opt_euler_py)

    # Multiple functionals with the continuous adjoint
    contadj_multi_py            = TestCase('contadj_multi_py')
    contadj_multi_py.cfg_dir    = "cont_adj_euler/wedge"
    contadj_multi_py.cfg_file   = "inv_wedge_ROE_multiobj.cfg"
    contadj_multi_py.test_iter  = 10
    contadj_multi_py.command    =  TestCase.Command(exec = "continuous_adjoint.py", param = "-f")
    contadj_multi_py.timeout    = 1600
    contadj_multi_py.reference_file = "of_grad_combo.dat.ref"
    contadj_multi_py.test_file  = "of_grad_combo.dat"
    contadj_multi_py.enabled_with_asan = False
    pass_list.append(contadj_multi_py.run_filediff(args.tsan, args.asan))
    test_list.append(contadj_multi_py)

    # Optimization with multiple objectives, with gradients evaluated individually
    # the difference in gradient value relative to combined case
    # is due to lack of solution file for the adjoint and small number of iterations
#    opt_multiobj_py            = TestCase('opt_multiobj_py')
#    opt_multiobj_py.cfg_dir    = "optimization_euler/multiobjective_wedge"
#    opt_multiobj_py.cfg_file   = "inv_wedge_ROE_multiobj.cfg"
#    opt_multiobj_py.test_iter  = 1
#    opt_multiobj_py.test_vals = [1, 1, 1.084701E+02, 3.799222E+00] #last 4 columns
#    opt_multiobj_py.command    =  TestCase.Command(exec = "shape_optimization.py", param = "-g CONTINUOUS_ADJOINT -f")
#    opt_multiobj_py.timeout    = 1600
#    opt_multiobj_py.tol       = 0.00001
#    pass_list.append(opt_multiobj_py.run_opt())
#    test_list.append(opt_multiobj_py)
#
#    # test optimization, with multiple objectives and gradient evaluated as 'combo'
#    opt_multiobjcombo_py            = TestCase('opt_multiobjcombo_py')
#    opt_multiobjcombo_py.cfg_dir    = "optimization_euler/multiobjective_wedge"
#    opt_multiobjcombo_py.cfg_file   = "inv_wedge_ROE_multiobj_combo.cfg"
#    opt_multiobjcombo_py.test_iter  = 1
#    opt_multiobjcombo_py.test_vals = [1, 1, 1.084701E+02, 3.789322E+00] #last 4 columns
#    opt_multiobjcombo_py.command    =  TestCase.Command(exec = "shape_optimization.py", param = "-g CONTINUOUS_ADJOINT -f")
#    opt_multiobjcombo_py.timeout    = 1600
#    opt_multiobjcombo_py.tol       = 0.00001
#    pass_list.append(opt_multiobjcombo_py.run_opt())
#    test_list.append(opt_multiobjcombo_py)

    # test optimization, with multiple objectives evaluated on a single surface
    opt_multiobj1surf_py            = TestCase('opt_multiobj1surf_py')
    opt_multiobj1surf_py.cfg_dir    = "optimization_euler/multiobjective_wedge"
    opt_multiobj1surf_py.cfg_file   = "inv_wedge_ROE_multiobj_1surf.cfg"
    opt_multiobj1surf_py.test_iter  = 1
    opt_multiobj1surf_py.test_vals = [1.000000, 1.000000, 36.586730, 5.593636]
    opt_multiobj1surf_py.command    =  TestCase.Command(exec = "shape_optimization.py", param = "-g CONTINUOUS_ADJOINT -f")
    opt_multiobj1surf_py.timeout    = 1600
    opt_multiobj1surf_py.tol       = 0.00001
    opt_multiobj1surf_py.enabled_with_asan = False
    pass_list.append(opt_multiobj1surf_py.run_opt(args.tsan, args.asan))
    test_list.append(opt_multiobj1surf_py)

    # test optimization, with a single objective evaluated on multiple surfaces
    opt_2surf1obj_py            = TestCase('opt_2surf1obj_py')
    opt_2surf1obj_py.cfg_dir    = "optimization_euler/multiobjective_wedge"
    opt_2surf1obj_py.cfg_file   = "inv_wedge_ROE_2surf_1obj.cfg"
    opt_2surf1obj_py.test_iter  = 1
    opt_2surf1obj_py.test_vals = [1.000000, 1.000000, 2.005039, 0.000462]
    opt_2surf1obj_py.command    =  TestCase.Command(exec = "shape_optimization.py", param = "-g CONTINUOUS_ADJOINT -f")
    opt_2surf1obj_py.timeout    = 1600
    opt_2surf1obj_py.tol       = 0.00001
    opt_2surf1obj_py.enabled_with_asan = False
    pass_list.append(opt_2surf1obj_py.run_opt(args.tsan, args.asan))
    test_list.append(opt_2surf1obj_py)

    ##########################
    ###   Python wrapper   ###
    ##########################

    # NACA0012
    pywrapper_naca0012           = TestCase('pywrapper_naca0012')
    pywrapper_naca0012.cfg_dir   = "euler/naca0012"
    pywrapper_naca0012.cfg_file  = "inv_NACA0012_Roe.cfg"
    pywrapper_naca0012.test_iter = 20
    pywrapper_naca0012.test_vals = [-4.031446, -3.524530, 0.273056, 0.009703]
    pywrapper_naca0012.command   =  TestCase.Command(exec = "SU2_CFD.py", param = "-f")
    pywrapper_naca0012.timeout   = 1600
    pywrapper_naca0012.tol       = 0.00001
    pywrapper_naca0012.enabled_with_asan = False
    test_list.append(pywrapper_naca0012)
    pass_list.append(pywrapper_naca0012.run_test(args.tsan, args.asan))

    # NACA0012 (SST, FUN3D results for finest grid: CL=1.0840, CD=0.01253)
    pywrapper_turb_naca0012_sst           = TestCase('pywrapper_turb_naca0012_sst')
    pywrapper_turb_naca0012_sst.cfg_dir   = "rans/naca0012"
    pywrapper_turb_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    pywrapper_turb_naca0012_sst.test_iter = 10
    pywrapper_turb_naca0012_sst.test_vals = [-5.948789, -10.293776, -3.762067, 1.069269, 0.015902, -3.345367, 0.000000]
    pywrapper_turb_naca0012_sst.test_vals_aarch64 = [-12.076068, -15.246740, -5.861280, 1.070036, 0.015841, -3.297854, 0.000000]
    pywrapper_turb_naca0012_sst.command   =  TestCase.Command(exec = "SU2_CFD.py", param = "-f")
    pywrapper_turb_naca0012_sst.timeout   = 3200
    pywrapper_turb_naca0012_sst.tol       = 0.00001
    pywrapper_turb_naca0012_sst.enabled_with_asan = False
    test_list.append(pywrapper_turb_naca0012_sst)
    pass_list.append(pywrapper_turb_naca0012_sst.run_test(args.tsan, args.asan))

    # Square cylinder
    pywrapper_square_cylinder           = TestCase('pywrapper_square_cylinder')
    pywrapper_square_cylinder.cfg_dir   = "unsteady/square_cylinder"
    pywrapper_square_cylinder.cfg_file  = "turb_square.cfg"
    pywrapper_square_cylinder.test_iter = 3
    pywrapper_square_cylinder.test_vals = [-2.560698, -1.175954, 0.062130, 1.399399, 2.220367, 1.399347, 2.218605, 0.000000]
    pywrapper_square_cylinder.command   =  TestCase.Command(exec = "SU2_CFD.py", param = "-f")
    pywrapper_square_cylinder.timeout   = 1600
    pywrapper_square_cylinder.tol       = 0.00001
    pywrapper_square_cylinder.unsteady  = True
    pywrapper_square_cylinder.enabled_with_asan = False
    test_list.append(pywrapper_square_cylinder)
    pass_list.append(pywrapper_square_cylinder.run_test(args.tsan, args.asan))

    # FSI, 2d
    pywrapper_fsi2d           = TestCase('pywrapper_fsi2d')
    pywrapper_fsi2d.cfg_dir   = "fea_fsi/WallChannel_2d"
    pywrapper_fsi2d.cfg_file  = "configFSI.cfg"
    pywrapper_fsi2d.test_iter = 4
    pywrapper_fsi2d.test_vals = [4.000000, 0.000000, -3.725521, -4.278759]
    pywrapper_fsi2d.command   =  TestCase.Command(exec = "SU2_CFD.py", param = "--nZone 2 --fsi True -f")
    pywrapper_fsi2d.unsteady  = True
    pywrapper_fsi2d.multizone = True
    pywrapper_fsi2d.timeout   = 1600
    pywrapper_fsi2d.tol       = 0.00001
    pywrapper_fsi2d.enabled_with_asan = False
    test_list.append(pywrapper_fsi2d)
    pass_list.append(pywrapper_fsi2d.run_test(args.tsan, args.asan))

    # Unsteady CHT
    pywrapper_unsteadyCHT               = TestCase('pywrapper_unsteadyCHT')
    pywrapper_unsteadyCHT.cfg_dir       = "py_wrapper/flatPlate_unsteady_CHT"
    pywrapper_unsteadyCHT.cfg_file      = "unsteady_CHT_FlatPlate_Conf.cfg"
    pywrapper_unsteadyCHT.test_iter     = 5
    pywrapper_unsteadyCHT.test_vals = [-1.614168, 2.259817, -0.009951, 0.169563]
    pywrapper_unsteadyCHT.command       =  TestCase.Command(exec = "python", param = "launch_unsteady_CHT_FlatPlate.py -f")
    pywrapper_unsteadyCHT.timeout       = 1600
    pywrapper_unsteadyCHT.tol           = 0.00001
    pywrapper_unsteadyCHT.unsteady      = True
    pywrapper_unsteadyCHT.enabled_with_asan = False
    test_list.append(pywrapper_unsteadyCHT)
    pass_list.append(pywrapper_unsteadyCHT.run_test(args.tsan, args.asan))

    # Rigid motion
    pywrapper_rigidMotion               = TestCase('pywrapper_rigidMotion')
    pywrapper_rigidMotion.cfg_dir       = "py_wrapper/flatPlate_rigidMotion"
    pywrapper_rigidMotion.cfg_file      = "flatPlate_rigidMotion_Conf.cfg"
    pywrapper_rigidMotion.test_iter     = 5
    pywrapper_rigidMotion.test_vals = [-1.607008, 2.260791, 0.350208, 0.089496]
    pywrapper_rigidMotion.command       = TestCase.Command(exec = "python", param = "launch_flatPlate_rigidMotion.py -f")
    pywrapper_rigidMotion.timeout       = 1600
    pywrapper_rigidMotion.tol           = 0.00001
    pywrapper_rigidMotion.unsteady      = True
    pywrapper_rigidMotion.enabled_with_asan = False
    test_list.append(pywrapper_rigidMotion)
    pass_list.append(pywrapper_rigidMotion.run_test(args.tsan, args.asan))

    # Custom inlet
    pywrapper_custom_inlet = TestCase('pywrapper_custom_inlet')
    pywrapper_custom_inlet.cfg_dir = "py_wrapper/custom_inlet"
    pywrapper_custom_inlet.cfg_file = "lam_flatplate.cfg"
    pywrapper_custom_inlet.test_iter = 20
    pywrapper_custom_inlet.test_vals = [-4.123921, -1.544230, -3.886906, 1.338713, -0.688132, 0.160844, -0.009845, 0.520880, -0.530730]
    pywrapper_custom_inlet.command = TestCase.Command(exec = "python", param = "run.py")
    pywrapper_custom_inlet.timeout = 1600
    pywrapper_custom_inlet.tol = 0.0001
    pywrapper_custom_inlet.unsteady = True
    pywrapper_custom_inlet.enabled_with_asan = False
    test_list.append(pywrapper_custom_inlet)
    pass_list.append(pywrapper_custom_inlet.run_test(args.tsan, args.asan))

    # Bounds checks of the matrix views
    pywrapper_matrix_view_bounds = TestCase('pywrapper_matrix_view_bounds')
    pywrapper_matrix_view_bounds.cfg_dir = "py_wrapper/matrix_view_bounds"
    pywrapper_matrix_view_bounds.cfg_file = "heat_rectangle.cfg"
    pywrapper_matrix_view_bounds.test_iter = 10
    pywrapper_matrix_view_bounds.test_vals = [-5.122599, -4.820574, 127.760000]
    pywrapper_matrix_view_bounds.command = TestCase.Command(exec = "python", param = "run.py")
    pywrapper_matrix_view_bounds.timeout = 1600
    pywrapper_matrix_view_bounds.tol = 0.00001
    pywrapper_matrix_view_bounds.enabled_with_asan = False
    test_list.append(pywrapper_matrix_view_bounds)
    pass_list.append(pywrapper_matrix_view_bounds.run_test(args.tsan, args.asan))

    # Tests summary
    print('==================================================================')
    print('Summary of the serial tests')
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
