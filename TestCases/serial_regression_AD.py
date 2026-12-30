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

# make print(*args) function available in PY2.6+, does'nt work on PY < 2.6
from __future__ import print_function

import sys
from TestCase import TestCase
from TestCase import parse_args

def main():
    '''This program runs SU2 and ensures that the output matches specified values.
       This will be used to do checks when code is pushed to github
       to make sure nothing is broken. '''

    args = parse_args('Serial Regression AD Tests')

    test_list = []

    #####################################
    ### Disc. adj. compressible Euler ###
    #####################################

    # Inviscid NACA0012
    discadj_naca0012           = TestCase('discadj_naca0012')
    discadj_naca0012.cfg_dir   = "cont_adj_euler/naca0012"
    discadj_naca0012.cfg_file  = "inv_NACA0012_discadj.cfg"
    discadj_naca0012.test_iter = 100
    discadj_naca0012.test_vals = [-3.560182, -8.932173, -0.000000, 0.005610]
    test_list.append(discadj_naca0012)

    # Inviscid NACA0012 (via discadj multizone driver)
    discadj_naca0012_via_mz = TestCase('discadj_naca0012_via_mz')
    discadj_naca0012_via_mz.cfg_dir = "cont_adj_euler/naca0012"
    discadj_naca0012_via_mz.cfg_file = "inv_NACA0012_discadj_multizone.cfg"
    discadj_naca0012_via_mz.test_iter = 100
    discadj_naca0012_via_mz.test_vals = [-3.561302, -5.975311, -6.325761, -8.929119]
    discadj_naca0012_via_mz.enabled_with_tapetests = True
    discadj_naca0012_via_mz.tapetest_vals = [0]
    test_list.append(discadj_naca0012_via_mz)

    # Inviscid Cylinder 3D (multiple markers)
    discadj_cylinder3D           = TestCase('discadj_cylinder3D')
    discadj_cylinder3D.cfg_dir   = "disc_adj_euler/cylinder3D"
    discadj_cylinder3D.cfg_file  = "inv_cylinder3D.cfg"
    discadj_cylinder3D.test_iter = 5
    discadj_cylinder3D.test_vals = [-3.702245, -3.896200, -0.000000, 0.000000]
    test_list.append(discadj_cylinder3D)

    # Arina nozzle 2D
    discadj_arina2k              = TestCase('discadj_arina2k')
    discadj_arina2k.cfg_dir      = "disc_adj_euler/arina2k"
    discadj_arina2k.cfg_file     = "Arina2KRS.cfg"
    discadj_arina2k.test_iter    = 20
    discadj_arina2k.test_vals    = [-2.929403, -3.352210, 0.073398, 0.000000]
    test_list.append(discadj_arina2k)

    #######################################################
    ### Disc. adj. compressible RANS                    ###
    #######################################################

    # Adjoint turbulent NACA0012 SA
    discadj_rans_naca0012_sa           = TestCase('discadj_rans_naca0012_sa')
    discadj_rans_naca0012_sa.cfg_dir   = "disc_adj_rans/naca0012"
    discadj_rans_naca0012_sa.cfg_file  = "turb_NACA0012_sa.cfg"
    discadj_rans_naca0012_sa.test_iter = 10
    discadj_rans_naca0012_sa.test_vals = [-2.987064, 0.533204, 0.000004, -0.000000, 5.000000, -3.986546, 5.000000, -10.908535]
    test_list.append(discadj_rans_naca0012_sa)

    # Adjoint turbulent NACA0012 SST
    discadj_rans_naca0012_sst           = TestCase('discadj_rans_naca0012_sst')
    discadj_rans_naca0012_sst.cfg_dir   = "disc_adj_rans/naca0012"
    discadj_rans_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    discadj_rans_naca0012_sst.test_iter = 10
    discadj_rans_naca0012_sst.test_vals = [-2.096038, -0.178557, 0.351620, -0.023443]
    test_list.append(discadj_rans_naca0012_sst)

    #######################################
    ### Disc. adj. incompressible Euler ###
    #######################################

    # Adjoint Incompressible Inviscid NACA0012
    discadj_incomp_NACA0012           = TestCase('discadj_incomp_NACA0012')
    discadj_incomp_NACA0012.cfg_dir   = "disc_adj_incomp_euler/naca0012"
    discadj_incomp_NACA0012.cfg_file  = "incomp_NACA0012_disc.cfg"
    discadj_incomp_NACA0012.test_iter = 20
    discadj_incomp_NACA0012.test_vals = [20.000000, -3.134591, -2.294901, 0.000000]
    test_list.append(discadj_incomp_NACA0012)

    #####################################
    ### Disc. adj. incompressible N-S ###
    #####################################

    # Adjoint Incompressible Viscous Cylinder (Heated)
    discadj_incomp_cylinder           = TestCase('discadj_incomp_cylinder')
    discadj_incomp_cylinder.cfg_dir   = "disc_adj_incomp_navierstokes/cylinder"
    discadj_incomp_cylinder.cfg_file  = "heated_cylinder.cfg"
    discadj_incomp_cylinder.test_iter = 20
    discadj_incomp_cylinder.test_vals = [20.000000, -1.666057, -6.234535, 0.000000]
    test_list.append(discadj_incomp_cylinder)

    #######################################################
    ### Unsteady Disc. adj. compressible RANS           ###
    #######################################################

    # Turbulent Cylinder
    discadj_cylinder           = TestCase('unsteady_cylinder')
    discadj_cylinder.cfg_dir   = "disc_adj_rans/cylinder"
    discadj_cylinder.cfg_file  = "cylinder.cfg"
    discadj_cylinder.test_iter = 9
    discadj_cylinder.test_vals = [1.639373, -2.834286, -0.009537, 0.000020]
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
    discadj_DT_1ST_cylinder.test_vals = [1.196421, -3.339044, -0.006211, 0.000020]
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
    discadj_pitchingNACA0012.test_vals = [-1.097006, -1.542945, -0.005065, 0.000008]
    discadj_pitchingNACA0012.unsteady  = True
    test_list.append(discadj_pitchingNACA0012)

    # deforming pitching NACA0012
    unst_deforming_naca0012           = TestCase('unst_deforming_naca0012')
    unst_deforming_naca0012.cfg_dir   = "disc_adj_euler/naca0012_pitching_def"
    unst_deforming_naca0012.cfg_file  = "inv_NACA0012_pitching_deform_ad.cfg"
    unst_deforming_naca0012.test_iter = 4
    unst_deforming_naca0012.test_vals = [-1.887695, -1.775300, 4443.200000, 0.000003]
    unst_deforming_naca0012.unsteady  = True
    test_list.append(unst_deforming_naca0012)

    #######################################################
    ### Disc. adj. multizone interfaces                 ###
    #######################################################

    # Mixing plane interface
    discadj_mixing_plane           = TestCase('discadj_mixing_plane')
    discadj_mixing_plane.cfg_dir   = "disc_adj_ffi/mixing_plane"
    discadj_mixing_plane.cfg_file  = "circles.cfg"
    discadj_mixing_plane.test_iter = 10
    discadj_mixing_plane.test_vals = [10.000000, -4.714573, -4.479609]
    test_list.append(discadj_mixing_plane)

    # Sliding interface
    discadj_sliding_interface           = TestCase('discadj_sliding_interface')
    discadj_sliding_interface.cfg_dir   = "disc_adj_ffi/sliding_interface"
    discadj_sliding_interface.cfg_file  = "circles.cfg"
    discadj_sliding_interface.test_iter = 10
    discadj_sliding_interface.test_vals = [10.000000, -4.403519, -4.419431]
    test_list.append(discadj_sliding_interface)

    #######################################################
    ### Disc. adj. turbomachinery                       ###
    #######################################################

    # Transonic Stator 2D
    discadj_trans_stator           = TestCase('transonic_stator')
    discadj_trans_stator.cfg_dir   = "disc_adj_turbomachinery/transonic_stator_2D"
    discadj_trans_stator.cfg_file  = "transonic_stator.cfg"
    discadj_trans_stator.test_iter = 79
    discadj_trans_stator.test_vals = [79.000000, -5.696470, -8.530050, -8.456571, -11.791459]
    test_list.append(discadj_trans_stator)

    # Axial stage 2D
    discadj_axial_stage           = TestCase('axial_stage_2D')
    discadj_axial_stage.cfg_dir   = "disc_adj_turbomachinery/axial_stage_2D"
    discadj_axial_stage.cfg_file  = "Axial_stage2D.cfg"
    discadj_axial_stage.test_iter = 79
    discadj_axial_stage.test_vals = [79.000000, -6.499520, -6.634634]
    test_list.append(discadj_axial_stage)

    ###################################
    ### Structural Adjoint          ###
    ###################################

    # Structural model
    discadj_fea           = TestCase('discadj_fea')
    discadj_fea.cfg_dir   = "disc_adj_fea"
    discadj_fea.cfg_file  = "configAD_fem.cfg"
    discadj_fea.test_iter = 4
    discadj_fea.test_vals = [-2.849715, -3.238627, -0.000364, -8.708700]
    discadj_fea.test_vals_aarch64 = [-2.849289, -3.238312, -0.000364, -8.708700]
    discadj_fea.tol               = 0.00007
    test_list.append(discadj_fea)

    ###################################
    ### Disc. adj. heat             ###
    ###################################

    # Discrete adjoint for heated cylinder
    discadj_heat           = TestCase('discadj_heat')
    discadj_heat.cfg_dir   = "disc_adj_heat"
    discadj_heat.cfg_file  = "disc_adj_heat.cfg"
    discadj_heat.test_iter = 10
    discadj_heat.test_vals = [-2.707965, 0.684019, 0.000000, -9.483400]
    test_list.append(discadj_heat)

    ###################################
    ### Coupled FSI Adjoint         ###
    ###################################

    # Structural model
    discadj_fsi           = TestCase('discadj_fsi')
    discadj_fsi.cfg_dir   = "disc_adj_fsi"
    discadj_fsi.cfg_file  = "config.cfg"
    discadj_fsi.test_iter = 6
    discadj_fsi.test_vals = [6.000000, -1.956662, -3.071318, 0.000440, -1.062800]
    test_list.append(discadj_fsi)

    ###################################
    ### Coupled CHT Adjoint         ###
    ###################################

    # Coupled discrete adjoint for heatflux in heated cylinder array
    discadj_cht           = TestCase('discadj_cht')
    discadj_cht.cfg_dir   = "coupled_cht/disc_adj_incomp_2d"
    discadj_cht.cfg_file  = "cht_2d_3cylinders.cfg"
    discadj_cht.test_iter = 10
    discadj_cht.test_vals = [-6.308199, -3.086023, -3.086024, -3.086024]
    test_list.append(discadj_cht)

    ######################################
    ### RUN TESTS                      ###
    ######################################

    # set suitable defaults unless something else has been specified
    # command: "SU2_CFD_AD"
    # timeout: 1600
    # tol:     0.00001
    for test in test_list:
        if test.command.empty():
            test.command = TestCase.Command(exec = "SU2_CFD_AD")
        if test.timeout == 0:
            test.timeout = 1600
        if test.tol == 0.0:
            test.tol = 0.00001

    pass_list = [ test.run_test(args.tsan, args.asan, args.tapetests) for test in test_list ]

    ###################################
    ### Coupled RHT-CFD Adjoint     ###
    ###################################

    # Coupled discrete adjoint for radiative heat transfer in heated cylinder
    discadj_rht                = TestCase('discadj_rht')
    discadj_rht.cfg_dir        = "radiation/p1adjoint"
    discadj_rht.cfg_file       = "configp1adjoint.cfg"
    discadj_rht.test_iter      = 10
    discadj_rht.command        = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_rht.timeout        = 1600
    discadj_rht.reference_file = "of_grad_cd.csv.ref"
    discadj_rht.test_file      = "of_grad_cd.csv"
    discadj_rht.enabled_with_asan = False
    pass_list.append(discadj_rht.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_rht)

    # Shape gradient of discadj_incomp_NACA0012. With multigrid, the adjoint and the
    # mesh-coordinate recordings must use the same MG cycle; its residuals do not check that.
    discadj_incomp_NACA0012_grad                = TestCase('discadj_incomp_NACA0012_grad')
    discadj_incomp_NACA0012_grad.cfg_dir        = "disc_adj_incomp_euler/naca0012"
    discadj_incomp_NACA0012_grad.cfg_file       = "incomp_NACA0012_disc.cfg"
    discadj_incomp_NACA0012_grad.test_iter      = 20
    discadj_incomp_NACA0012_grad.command        = TestCase.Command(exec = "discrete_adjoint.py", param = "-m adj -f")
    discadj_incomp_NACA0012_grad.timeout        = 1600
    discadj_incomp_NACA0012_grad.reference_file = "of_grad_cl.csv.ref"
    discadj_incomp_NACA0012_grad.test_file      = "of_grad_cl.csv"
    discadj_incomp_NACA0012_grad.tol_file_percent = 0.1
    discadj_incomp_NACA0012_grad.enabled_with_asan = False
    pass_list.append(discadj_incomp_NACA0012_grad.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_incomp_NACA0012_grad)

    # Shape gradient in a rotating frame, the grid velocities depend on the mesh coordinates.
    # The adjoint residuals do not check this.
    discadj_rotating_naca0012_grad                = TestCase('discadj_rotating_naca0012_grad')
    discadj_rotating_naca0012_grad.cfg_dir        = "optimization_euler/rotating_naca0012"
    discadj_rotating_naca0012_grad.cfg_file       = "rotating_NACA0012_gradient.cfg"
    discadj_rotating_naca0012_grad.test_iter      = 20
    discadj_rotating_naca0012_grad.command        = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_rotating_naca0012_grad.timeout        = 1600
    discadj_rotating_naca0012_grad.reference_file = "of_grad_cl_rotating.csv.ref"
    discadj_rotating_naca0012_grad.test_file      = "of_grad_cl.csv"
    discadj_rotating_naca0012_grad.tol_file_percent = 0.1
    discadj_rotating_naca0012_grad.enabled_with_asan = False
    pass_list.append(discadj_rotating_naca0012_grad.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_rotating_naca0012_grad)

    # Shape gradient next to a supersonic outlet, where the variables of the node are used for
    # both sides of the face, i.e. they are repeated inputs of the preaccumulation.
    discadj_supersonic_outlet_grad                = TestCase('discadj_supersonic_outlet_grad')
    discadj_supersonic_outlet_grad.cfg_dir        = "cont_adj_euler/wedge"
    discadj_supersonic_outlet_grad.cfg_file       = "inv_wedge_supersonic_outlet_gradient.cfg"
    discadj_supersonic_outlet_grad.test_iter      = 200
    discadj_supersonic_outlet_grad.command        = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_supersonic_outlet_grad.timeout        = 1600
    discadj_supersonic_outlet_grad.reference_file = "of_grad_cd_supersonic_outlet.csv.ref"
    discadj_supersonic_outlet_grad.test_file      = "of_grad_cd.csv"
    discadj_supersonic_outlet_grad.tol_file_percent = 0.1
    discadj_supersonic_outlet_grad.enabled_with_asan = False
    pass_list.append(discadj_supersonic_outlet_grad.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_supersonic_outlet_grad)

    # Coupled CFD-RHT adjoint with the total heat flux, including radiation, as objective
    discadj_rht_heatflux                = TestCase('discadj_rht_heatflux')
    discadj_rht_heatflux.cfg_dir        = "radiation/p1adjoint"
    discadj_rht_heatflux.cfg_file       = "configp1adjoint_heatflux.cfg"
    discadj_rht_heatflux.test_iter      = 10
    discadj_rht_heatflux.command        = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_rht_heatflux.timeout        = 1600
    discadj_rht_heatflux.reference_file = "of_grad_totheat.csv.ref"
    discadj_rht_heatflux.test_file      = "of_grad_totheat.csv"
    discadj_rht_heatflux.enabled_with_asan = False
    pass_list.append(discadj_rht_heatflux.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_rht_heatflux)

    ######################################
    ### RUN PYTHON TESTS               ###
    ######################################

    # test discrete_adjoint.py
    discadj_euler_py = TestCase('discadj_euler_py')
    discadj_euler_py.cfg_dir = "cont_adj_euler/naca0012"
    discadj_euler_py.cfg_file  = "inv_NACA0012.cfg"
    discadj_euler_py.test_iter = 10
    discadj_euler_py.command   = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_euler_py.timeout   = 1600
    discadj_euler_py.reference_file = "of_grad_cd_disc.dat.ref"
    discadj_euler_py.test_file = "of_grad_cd.dat"
    discadj_euler_py.enabled_with_asan = False
    pass_list.append(discadj_euler_py.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_euler_py)

    # test discrete_adjoint.py with outlet backflow from a reservoir (MARKER_OUTLET_BACKFLOW)
    discadj_outlet_backflow_py = TestCase('discadj_outlet_backflow_py')
    discadj_outlet_backflow_py.cfg_dir = "navierstokes/periodic2D"
    discadj_outlet_backflow_py.cfg_file  = "no_limiter_backflow_tangential.cfg"
    discadj_outlet_backflow_py.test_iter = 20
    discadj_outlet_backflow_py.command   = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_outlet_backflow_py.timeout   = 1600
    discadj_outlet_backflow_py.reference_file = "of_grad_mfr_backflow.csv.ref"
    discadj_outlet_backflow_py.test_file = "of_grad_mfr.csv"
    discadj_outlet_backflow_py.tol_file_percent = 0.1
    discadj_outlet_backflow_py.enabled_with_asan = False
    pass_list.append(discadj_outlet_backflow_py.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_outlet_backflow_py)

    # test discrete_adjoint with multiple ffd boxes
    discadj_multiple_ffd_py = TestCase('discadj_multiple_ffd_py')
    discadj_multiple_ffd_py.cfg_dir = "multiple_ffd/naca0012"
    discadj_multiple_ffd_py.cfg_file  = "inv_NACA0012_ffd.cfg"
    discadj_multiple_ffd_py.test_iter = 9
    discadj_multiple_ffd_py.command   = TestCase.Command(exec = "discrete_adjoint.py", param = "-f")
    discadj_multiple_ffd_py.timeout   = 1600
    discadj_multiple_ffd_py.reference_file = "of_grad_cd.dat.ref"
    discadj_multiple_ffd_py.test_file = "of_grad_cd.dat"
    discadj_multiple_ffd_py.enabled_with_asan = False
    pass_list.append(discadj_multiple_ffd_py.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(discadj_multiple_ffd_py)

    # test direct_differentiation.py
    directdiff_euler_py = TestCase('directdiff_euler_py')
    directdiff_euler_py.cfg_dir = "cont_adj_euler/naca0012"
    directdiff_euler_py.cfg_file  = "inv_NACA0012_FD.cfg"
    directdiff_euler_py.test_iter = 10
    directdiff_euler_py.command   = TestCase.Command(exec = "direct_differentiation.py", param = "-f")
    directdiff_euler_py.timeout   = 1600
    directdiff_euler_py.reference_file = "of_grad_directdiff.dat.ref"
    directdiff_euler_py.test_file = "DIRECTDIFF/of_grad_directdiff.dat"
    directdiff_euler_py.enabled_with_asan = False
    pass_list.append(directdiff_euler_py.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(directdiff_euler_py)

    # test direct_differentiation.py with multiple ffd boxes
    directdiff_multiple_ffd_py = TestCase('directdiff_multiple_ffd_py')
    directdiff_multiple_ffd_py.cfg_dir = "multiple_ffd/naca0012"
    directdiff_multiple_ffd_py.cfg_file  = "inv_NACA0012_ffd.cfg"
    directdiff_multiple_ffd_py.test_iter = 9
    directdiff_multiple_ffd_py.command   = TestCase.Command(exec = "direct_differentiation.py", param = "-f")
    directdiff_multiple_ffd_py.timeout   = 1600
    directdiff_multiple_ffd_py.reference_file = "of_grad_directdiff.dat.ref"
    directdiff_multiple_ffd_py.test_file = "DIRECTDIFF/of_grad_directdiff.dat"
    directdiff_multiple_ffd_py.enabled_with_asan = False
    pass_list.append(directdiff_multiple_ffd_py.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(directdiff_multiple_ffd_py)

    # test continuous_adjoint.py, with multiple objectives
#    discadj_multi_py            = TestCase('discadj_multi_py')
#    discadj_multi_py.cfg_dir    = "cont_adj_euler/wedge"
#    discadj_multi_py.cfg_file   = "inv_wedge_ROE_multiobj.cfg"
#    discadj_multi_py.test_iter  = 10
#    discadj_multi_py.command    = TestCase.Command(exec = "discrete_adjoint.py")
#    discadj_multi_py.timeout    = 1600
#    discadj_multi_py.reference_file = "of_grad_combo.dat.refdiscrete"
#    discadj_multi_py.test_file  = "of_grad_combo.dat"
#    pass_list.append(discadj_multi_py.run_filediff())
#    test_list.append(discadj_multi_py)

    # FEA AD Flow Load Sensitivity
    pywrapper_FEA_AD_FlowLoad               = TestCase('pywrapper_FEA_AD_FlowLoad')
    pywrapper_FEA_AD_FlowLoad.cfg_dir       = "py_wrapper/disc_adj_fea/flow_load_sens"
    pywrapper_FEA_AD_FlowLoad.cfg_file      = "configAD_fem.cfg"
    pywrapper_FEA_AD_FlowLoad.test_iter     = 100
    pywrapper_FEA_AD_FlowLoad.test_vals     = [-0.139456, -0.585986, -0.000364, -0.003101]
    pywrapper_FEA_AD_FlowLoad.command       = TestCase.Command(exec = "python", param = "run_adjoint.py -f")
    pywrapper_FEA_AD_FlowLoad.timeout       = 1600
    pywrapper_FEA_AD_FlowLoad.tol           = 0.000001
    pywrapper_FEA_AD_FlowLoad.new_output    = False
    pywrapper_FEA_AD_FlowLoad.enabled_with_asan = False
    test_list.append(pywrapper_FEA_AD_FlowLoad)
    pass_list.append(pywrapper_FEA_AD_FlowLoad.run_test(args.tsan, args.asan, args.tapetests))

    # Flow AD Mesh Displacement Sensitivity
    pywrapper_CFD_AD_MeshDisp               = TestCase('pywrapper_CFD_AD_MeshDisp')
    pywrapper_CFD_AD_MeshDisp.cfg_dir       = "py_wrapper/disc_adj_flow/mesh_disp_sens"
    pywrapper_CFD_AD_MeshDisp.cfg_file      = "configAD_flow.cfg"
    pywrapper_CFD_AD_MeshDisp.test_iter     = 1000
    pywrapper_CFD_AD_MeshDisp.test_vals     = [30.000000, -2.496258, 1.441670, 0.000000]
    pywrapper_CFD_AD_MeshDisp.command       = TestCase.Command(exec = "python", param = "run_adjoint.py -f")
    pywrapper_CFD_AD_MeshDisp.timeout       = 1600
    pywrapper_CFD_AD_MeshDisp.tol           = 0.000001
    pywrapper_CFD_AD_MeshDisp.new_output    = False
    pywrapper_CFD_AD_MeshDisp.enabled_with_asan = False
    test_list.append(pywrapper_CFD_AD_MeshDisp)
    pass_list.append(pywrapper_CFD_AD_MeshDisp.run_test(args.tsan, args.asan, args.tapetests))


    ###################################
    ### Sobolev Gradient Smoothing  ###
    ###################################

    grad_smooth_naca0012           = TestCase('grad_smooth_naca0012')
    grad_smooth_naca0012.cfg_dir   = "grad_smooth/naca0012"
    grad_smooth_naca0012.cfg_file  = "inv_NACA0012_gradsmooth.cfg"
    grad_smooth_naca0012.test_iter = 1
    grad_smooth_naca0012.command   = TestCase.Command(exec = "SU2_DOT_AD")
    grad_smooth_naca0012.timeout   = 1600
    grad_smooth_naca0012.reference_file = "of_hess.dat.ref"
    grad_smooth_naca0012.reference_file_aarch64 = "of_hess_aarch64.dat.ref"
    grad_smooth_naca0012.test_file = "of_hess.dat"
    grad_smooth_naca0012.enabled_with_asan = False
    pass_list.append(grad_smooth_naca0012.run_filediff(args.tsan, args.asan, args.tapetests))
    test_list.append(grad_smooth_naca0012)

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
