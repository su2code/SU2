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

# make print(*args) function available in PY2.6+, doesn't work on PY < 2.6
from __future__ import print_function

import sys
from TestCase import TestCase

def main():
    '''This program runs SU2 and ensures that the output matches specified values.
       This will be used to do checks when code is pushed to github
       to make sure nothing is broken. '''

    test_list = []

    ##########################################
    ### Combustion with Detailed Chemistry ###
    ##########################################

    # 2D planar laminar premixed methane flame on isothermal burner
    cfd_cantera_dc_ch4 = TestCase('cfd_cantera_dc_ch4')
    cfd_cantera_dc_ch4.cfg_dir = "combustion/1step_methane_air"
    cfd_cantera_dc_ch4.cfg_file = "2d_slit_burner_fluid.cfg"
    cfd_cantera_dc_ch4.test_iter = 10
    cfd_cantera_dc_ch4.test_vals = [-10.321425, -10.672808, -10.234548, 10.000000, -1.454126, 1000.000000]
    cfd_cantera_dc_ch4.new_output = True
    test_list.append(cfd_cantera_dc_ch4)

    # 2D planar laminar premixed hydrogen flame on isothermal burner (restart, equilibrium spark from iteration 5)
    cfd_cantera_dc_h2 = TestCase('cfd_cantera_dc_h2')
    cfd_cantera_dc_h2.cfg_dir = "combustion/h2o2_hydrogen_air"
    cfd_cantera_dc_h2.cfg_file = "2d_slit_burner_h2.cfg"
    cfd_cantera_dc_h2.test_iter = 10
    cfd_cantera_dc_h2.test_vals = [-9.450119, -10.516947, -32.000000, 5.000000, -2.124081, 100.000000]
    cfd_cantera_dc_h2.new_output = True
    test_list.append(cfd_cantera_dc_h2)

    # 3-species mixing with Cantera and unity Lewis number, species linear systems solved one at a time
    species3_primitiveVenturi_CANTERA = TestCase('species3_primitiveVenturi_CANTERA')
    species3_primitiveVenturi_CANTERA.cfg_dir = "species_transport/venturi_primitive_3species"
    species3_primitiveVenturi_CANTERA.cfg_file = "species3_primitiveVenturi_CANTERA.cfg"
    species3_primitiveVenturi_CANTERA.test_iter = 50
    species3_primitiveVenturi_CANTERA.test_vals = [-5.572621, -5.074973, -5.051679, -0.613919, -6.787625, 0.191080, -5.943803, -6.528830, 5.000000, -1.676242, 5.000000, -5.116470, 5.000000, -2.425771, 0.000002, 0.000002, 0.000000, 0.000000]
    species3_primitiveVenturi_CANTERA.new_output = True
    test_list.append(species3_primitiveVenturi_CANTERA)

    # 2D supersonic channel, autoignition of lean premixed hydrogen-air (compressible solver)
    cfd_cantera_dc_h2_supersonic = TestCase('cfd_cantera_dc_h2_supersonic')
    cfd_cantera_dc_h2_supersonic.cfg_dir = "combustion/supersonic_h2_channel"
    cfd_cantera_dc_h2_supersonic.cfg_file = "supersonic_h2_channel.cfg"
    cfd_cantera_dc_h2_supersonic.test_iter = 100
    cfd_cantera_dc_h2_supersonic.test_vals = [-3.651786, 2.428359, -8.248384, -5.730912, -5.522953, 10.000000]
    cfd_cantera_dc_h2_supersonic.new_output = True
    test_list.append(cfd_cantera_dc_h2_supersonic)

    # Same case with multigrid
    cfd_cantera_dc_h2_supersonic_mg = TestCase('cfd_cantera_dc_h2_supersonic_mg')
    cfd_cantera_dc_h2_supersonic_mg.cfg_dir = "combustion/supersonic_h2_channel"
    cfd_cantera_dc_h2_supersonic_mg.cfg_file = "supersonic_h2_channel_mg.cfg"
    cfd_cantera_dc_h2_supersonic_mg.test_iter = 100
    cfd_cantera_dc_h2_supersonic_mg.test_vals = [-3.678021, 2.402132, -8.261177, -5.754253, -5.537074, 10.000000]
    cfd_cantera_dc_h2_supersonic_mg.new_output = True
    test_list.append(cfd_cantera_dc_h2_supersonic_mg)

    # Same case restarted from a partially ignited solution
    cfd_cantera_dc_h2_supersonic_restart = TestCase('cfd_cantera_dc_h2_supersonic_restart')
    cfd_cantera_dc_h2_supersonic_restart.cfg_dir = "combustion/supersonic_h2_channel"
    cfd_cantera_dc_h2_supersonic_restart.cfg_file = "supersonic_h2_channel_restart.cfg"
    cfd_cantera_dc_h2_supersonic_restart.test_iter = 20
    cfd_cantera_dc_h2_supersonic_restart.test_vals = [-4.317541, 1.777572, -7.595376, -6.329614, -5.194720, 10.000000]
    cfd_cantera_dc_h2_supersonic_restart.new_output = True
    test_list.append(cfd_cantera_dc_h2_supersonic_restart)

    # 2D laminar channel, isothermal wall, O2/N2 (compressible solver, Riemann inlet/outlet)
    cfd_cantera_channel_isothermal = TestCase('cfd_cantera_channel_isothermal')
    cfd_cantera_channel_isothermal.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_channel_isothermal.cfg_file = "channel_isothermal.cfg"
    cfd_cantera_channel_isothermal.test_iter = 100
    cfd_cantera_channel_isothermal.test_vals = [-5.436595, -0.595737, -18.583730, -6.026886, 1434.300000]
    # The O2 residual is at round-off level, the composition is uniform.
    cfd_cantera_channel_isothermal.tol = [1e-5, 1e-5, 0.1, 1e-5, 1e-5]
    cfd_cantera_channel_isothermal.new_output = True
    test_list.append(cfd_cantera_channel_isothermal)

    # Same channel with the SST model and an inlet composition that differs from the initial one
    cfd_cantera_channel_sst = TestCase('cfd_cantera_channel_sst')
    cfd_cantera_channel_sst.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_channel_sst.cfg_file = "channel_isothermal_sst.cfg"
    cfd_cantera_channel_sst.test_iter = 100
    cfd_cantera_channel_sst.test_vals = [-5.405464, -0.566380, -4.205428, -6.447971, -6.542197, 1492.600000]
    cfd_cantera_channel_sst.new_output = True
    test_list.append(cfd_cantera_channel_sst)

    # 2D laminar channel, uniform wall heat flux, O2/N2 (compressible solver)
    cfd_cantera_channel_heatflux = TestCase('cfd_cantera_channel_heatflux')
    cfd_cantera_channel_heatflux.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_channel_heatflux.cfg_file = "channel_heatflux.cfg"
    cfd_cantera_channel_heatflux.test_iter = 100
    cfd_cantera_channel_heatflux.test_vals = [-6.360539, -1.088154, -18.613339, -6.025363, -200.000000]
    # The O2 residual is at round-off level, the composition is uniform.
    cfd_cantera_channel_heatflux.tol = [1e-5, 1e-5, 0.1, 1e-5, 1e-5]
    cfd_cantera_channel_heatflux.new_output = True
    test_list.append(cfd_cantera_channel_heatflux)

    # 2D laminar channel at Mach 0.01 with low-Mach correction (compressible solver)
    cfd_cantera_channel_lowmach = TestCase('cfd_cantera_channel_lowmach')
    cfd_cantera_channel_lowmach.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_channel_lowmach.cfg_file = "channel_lowmach.cfg"
    cfd_cantera_channel_lowmach.test_iter = 100
    cfd_cantera_channel_lowmach.test_vals = [-5.425097, -0.603555, -18.597440, -6.205809, 1409.000000]
    # The O2 residual is at round-off level, the composition is uniform.
    cfd_cantera_channel_lowmach.tol = [1e-5, 1e-5, 0.1, 1e-5, 1e-5]
    cfd_cantera_channel_lowmach.new_output = True
    test_list.append(cfd_cantera_channel_lowmach)

    # Axisymmetric pipe with radial H2 diffusion, adiabatic wall (compressible solver)
    cfd_cantera_pipe_axisymmetric = TestCase('cfd_cantera_pipe_axisymmetric')
    cfd_cantera_pipe_axisymmetric.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_pipe_axisymmetric.cfg_file = "pipe_h2_axisymmetric.cfg"
    cfd_cantera_pipe_axisymmetric.test_iter = 100
    cfd_cantera_pipe_axisymmetric.test_vals = [-8.102641, -3.080263, -10.421194, -1.781048, 399.540000, 399.540000]
    cfd_cantera_pipe_axisymmetric.new_output = True
    test_list.append(cfd_cantera_pipe_axisymmetric)

    # Same pipe with the HLLC scheme
    cfd_cantera_pipe_axisymmetric_hllc = TestCase('cfd_cantera_pipe_axisymmetric_hllc')
    cfd_cantera_pipe_axisymmetric_hllc.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_pipe_axisymmetric_hllc.cfg_file = "pipe_h2_axisymmetric_hllc.cfg"
    cfd_cantera_pipe_axisymmetric_hllc.test_iter = 100
    cfd_cantera_pipe_axisymmetric_hllc.test_vals = [-8.102477, -3.080337, -10.424651, -1.751210, 399.660000, 399.660000]
    cfd_cantera_pipe_axisymmetric_hllc.new_output = True
    test_list.append(cfd_cantera_pipe_axisymmetric_hllc)

    # Conjugate heat transfer, laminar channel (compressible solver) and solid wall
    cfd_cantera_channel_cht = TestCase('cfd_cantera_channel_cht')
    cfd_cantera_channel_cht.cfg_dir = "combustion/channel_heat_transfer"
    cfd_cantera_channel_cht.cfg_file = "cht_channel.cfg"
    cfd_cantera_channel_cht.test_iter = 100
    cfd_cantera_channel_cht.test_vals = [-3.118449, 1.931716, -1.193970, 760.760000, -834.610000]
    cfd_cantera_channel_cht.multizone = True
    test_list.append(cfd_cantera_channel_cht)

    #######################
    ### Flamelet solver ###
    #######################

    # 2D planar laminar premixed methane flame on isothermal burner (restart)
    cfd_flamelet_ch4 = TestCase('cfd_flamelet_ch4')
    cfd_flamelet_ch4.cfg_dir = "flamelet/01_laminar_premixed_ch4_flame_cfd"
    cfd_flamelet_ch4.cfg_file = "lam_prem_ch4_cfd.cfg"
    cfd_flamelet_ch4.test_iter = 10
    cfd_flamelet_ch4.test_vals = [-10.539588, -12.650795, -5.649832, -13.470508, -17.249269, 94.854000]
    cfd_flamelet_ch4.new_output = True
    test_list.append(cfd_flamelet_ch4)

    # 2D planar laminar premixed methane flame, outlet backflow prevention for the first 5 iterations
    cfd_flamelet_ch4_backflow = TestCase('cfd_flamelet_ch4_backflow')
    cfd_flamelet_ch4_backflow.cfg_dir = "flamelet/01_laminar_premixed_ch4_flame_cfd"
    cfd_flamelet_ch4_backflow.cfg_file = "lam_prem_ch4_cfd_backflow.cfg"
    cfd_flamelet_ch4_backflow.test_iter = 10
    cfd_flamelet_ch4_backflow.test_vals = [-7.333368, -8.008769, -6.883737, -5.320382, -1.457503, 41.000000]
    cfd_flamelet_ch4_backflow.new_output = True
    test_list.append(cfd_flamelet_ch4_backflow)

   # axisymmetric 2D planar laminar premixed methane flame on isothermal burner (restart)
    cfd_flamelet_ch4_axi = TestCase('cfd_flamelet_ch4_axi')
    cfd_flamelet_ch4_axi.cfg_dir = "flamelet/05_laminar_premixed_ch4_flame_cfd_axi"
    cfd_flamelet_ch4_axi.cfg_file = "lam_prem_ch4_cfd_axi.cfg"
    cfd_flamelet_ch4_axi.test_iter = 10
    cfd_flamelet_ch4_axi.test_vals = [-9.774149, -11.256095, -10.017959, -11.850546, -4.916270, 72.669000]

    cfd_flamelet_ch4_axi.new_output = True
    test_list.append(cfd_flamelet_ch4_axi)

    # 2D planar laminar partially premixed flame on isothermal burner and heat exchanger (restart)
    cfd_flamelet_ch4_partial_premix = TestCase('cfd_flamelet_ch4_partial_premix')
    cfd_flamelet_ch4_partial_premix.cfg_dir = "flamelet/06_laminar_partial_premixed_ch4_flame_cfd"
    cfd_flamelet_ch4_partial_premix.cfg_file = "lam_partial_prem_ch4_cfd.cfg"
    cfd_flamelet_ch4_partial_premix.test_iter = 10
    cfd_flamelet_ch4_partial_premix.test_vals = [-10.482684, -3.621055, -12.932224, -10.154389, 10.000000]
    cfd_flamelet_ch4_partial_premix.new_output = True
    test_list.append(cfd_flamelet_ch4_partial_premix)

    # 2D planar laminar partially premixed methane flame, outlet backflow prevention with mixture fraction
    cfd_flamelet_ch4_partial_premix_backflow = TestCase('cfd_flamelet_ch4_partial_premix_backflow')
    cfd_flamelet_ch4_partial_premix_backflow.cfg_dir = "flamelet/06_laminar_partial_premixed_ch4_flame_cfd"
    cfd_flamelet_ch4_partial_premix_backflow.cfg_file = "lam_partial_prem_ch4_cfd_backflow.cfg"
    cfd_flamelet_ch4_partial_premix_backflow.test_iter = 10
    cfd_flamelet_ch4_partial_premix_backflow.test_vals = [-6.123915, -7.071071, -6.877298, -7.214145, 0.343777, -9.145683, 87.000000]
    cfd_flamelet_ch4_partial_premix_backflow.new_output = True
    test_list.append(cfd_flamelet_ch4_partial_premix_backflow)

    # 2D planar laminar premixed hydrogen flame on isothermal burner with heat exchanger emulator (restart)
    cfd_flamelet_h2 = TestCase('cfd_flamelet_h2')
    cfd_flamelet_h2.cfg_dir = "flamelet/07_laminar_premixed_h2_flame_cfd"
    cfd_flamelet_h2.cfg_file = "laminar_premixed_h2_flame_cfd.cfg"
    cfd_flamelet_h2.test_iter = 5
    cfd_flamelet_h2.test_vals = [-8.036810, -8.328814, -1.805276, -8.959649]
    test_list.append(cfd_flamelet_h2)

    # Flame ignition methods
    flame_init_methods = TestCase("flame_init_methods")
    flame_init_methods.cfg_dir = "flamelet/08_flame_init_method"
    flame_init_methods.cfg_file ="flamelet_initialization.py"
    flame_init_methods.command = TestCase.Command("mpirun -np 2", "python", "flamelet_initialization.py")
    flame_init_methods.test_vals=[1600, 1595.83]
    flame_init_methods.new_output = True
    test_list.append(flame_init_methods)

    # 2D laminar premixed ch4-air flame, transient flame propagation
    cfd_flamelet_ch4_unsteady = TestCase('cfd_flamelet_ch4_unsteady')
    cfd_flamelet_ch4_unsteady.cfg_dir = "flamelet/09_laminar_premixed_ch4_flame_unsteady"
    cfd_flamelet_ch4_unsteady.cfg_file = "lam_prem_ch4_unsteady.cfg"
    cfd_flamelet_ch4_unsteady.test_iter = 5
    cfd_flamelet_ch4_unsteady.test_vals = [-8.854347, -8.095266, -9.153700, -9.321687]
    test_list.append(cfd_flamelet_ch4_unsteady)

    #########################
    ## NEMO solver ###
    #########################

    # Adiabatic thermal bath
    thermalbath = TestCase('thermalbath')
    thermalbath.cfg_dir = "nonequilibrium/thermalbath/finitechemistry"
    thermalbath.cfg_file = "thermalbath.cfg"
    thermalbath.test_iter = 10
    thermalbath.test_vals = [0.945997, 0.945997, -11.860991, -11.890652, -32.000000, 10.013239]
    test_list.append(thermalbath)

    # Adiabatic thermal bath
    ionized = TestCase('ionized')
    ionized.cfg_dir = "nonequilibrium/thermalbath/finitechemistry"
    ionized.cfg_file = "weakly_ionized.cfg"
    ionized.test_iter = 10
    ionized.test_vals = [-28.177121, -10.350255, -11.734901, -15.876139, -16.172326, -13.489288, -23.440207, -32.000000, -5.028066, 0.000000, 0.000000]
    ionized.test_vals_aarch64 = [-28.470068, -10.350255, -11.734901, -16.250110, -16.503886, -15.238603, -23.735639, -32.000000, -5.107782, 0.000000, 0.000000]
    test_list.append(ionized)

    # Adiabatic frozen thermal bath
    thermalbath_frozen = TestCase('thermalbath_frozen')
    thermalbath_frozen.cfg_dir = "nonequilibrium/thermalbath/frozen"
    thermalbath_frozen.cfg_file = "thermalbath_frozen.cfg"
    thermalbath_frozen.test_iter = 10
    thermalbath_frozen.test_vals = [-32.000000, -32.000000, -11.818647, -11.848553, -32.000000, 10.013545]
    test_list.append(thermalbath_frozen)

    # Inviscid single wedge, ausm, implicit
    invwedge_a = TestCase('invwedge_ausm')
    invwedge_a.cfg_dir = "nonequilibrium/invwedge"
    invwedge_a.cfg_file = "invwedge_ausm.cfg"
    invwedge_a.test_iter = 10
    invwedge_a.test_vals = [-1.087632, -1.612395, -18.301430, -18.628796, -18.574835, 2.229346, 1.837978, 5.271057, 0.829815]
    invwedge_a.test_vals_aarch64 = [-1.087632, -1.612395, -18.300342, -18.627725, -18.573744, 2.229346, 1.837978, 5.271057, 0.829815]
    test_list.append(invwedge_a)

    # Inviscid single wedge, ausm+-up2, implicit
    invwedge_ap2 = TestCase('invwedge_ap2')
    invwedge_ap2.cfg_dir = "nonequilibrium/invwedge"
    invwedge_ap2.cfg_file = "invwedge_ausmplusup2.cfg"
    invwedge_ap2.test_iter = 10
    invwedge_ap2.test_vals = [-0.982059, -1.506822, -16.735977, -17.063993, -17.009083, 2.354326, 1.482256, 5.373931, 0.927155]
    test_list.append(invwedge_ap2)

    # Inviscid single wedge, msw, implicit
    invwedge_msw = TestCase('invwedge_msw')
    invwedge_msw.cfg_dir = "nonequilibrium/invwedge"
    invwedge_msw.cfg_file = "invwedge_msw.cfg"
    invwedge_msw.test_iter = 10
    invwedge_msw.test_vals = [-1.222769, -1.747532, -18.300847, -18.628240, -18.574247, 2.096021, 1.639402, 5.132485, 0.694112]
    invwedge_msw.test_vals_aarch64 = [-1.222769, -1.747532, -18.301597, -18.628956, -18.575001, 2.096021, 1.639402, 5.132485, 0.694112]
    test_list.append(invwedge_msw)

    # Inviscid single wedge, roe, implicit
    invwedge_roe = TestCase('invwedge_roe')
    invwedge_roe.cfg_dir = "nonequilibrium/invwedge"
    invwedge_roe.cfg_file = "invwedge_roe.cfg"
    invwedge_roe.test_iter = 10
    invwedge_roe.test_vals = [-1.090767, -1.615530, -18.300085, -18.627490, -18.573484, 2.225954, 1.809887, 5.266583, 0.823418]
    invwedge_roe.test_vals_aarch64 = [-1.090767, -1.615530, -18.301141, -18.628523, -18.574542, 2.225954, 1.809887, 5.266583, 0.823418]
    test_list.append(invwedge_roe)

    # Inviscid single wedge, lax, implicit
    invwedge_lax = TestCase('invwedge_lax')
    invwedge_lax.cfg_dir = "nonequilibrium/invwedge"
    invwedge_lax.cfg_file = "invwedge_lax.cfg"
    invwedge_lax.test_iter = 10
    invwedge_lax.test_vals = [-1.295406, -1.820168, -32.000000, -32.000000, -24.975383, 2.023336, 1.566831, 5.060207, 0.626734]
    test_list.append(invwedge_lax)

    # Inviscid single wedge, implicit, AUSM+M scheme
    invwedge_ausm_m = TestCase('invwedge_ausm_m')
    invwedge_ausm_m.cfg_dir = "nonequilibrium/invwedge"
    invwedge_ausm_m.cfg_file = "invwedge_am.cfg"
    invwedge_ausm_m.test_iter = 10
    invwedge_ausm_m.test_vals = [-1.152763, -1.677526, -16.739642, -17.063491, -17.012748, 2.145875, 1.977999, 5.202417, 0.766445]
    test_list.append(invwedge_ausm_m)

    # Inviscid wedge, AUSM+M scheme with a pressure outlet
    invwedge_ausm_m_outlet = TestCase('invwedge_ausm_m_outlet')
    invwedge_ausm_m_outlet.cfg_dir = "nonequilibrium/invwedge"
    invwedge_ausm_m_outlet.cfg_file = "invwedge_am_outlet.cfg"
    invwedge_ausm_m_outlet.test_iter = 10
    invwedge_ausm_m_outlet.test_vals = [-1.152763, -1.677526, -16.739642, -17.063491, -17.012748, 2.145875, 1.977999, 5.202417, 0.766445]
    test_list.append(invwedge_ausm_m_outlet)

    # Inviscid single wedge, implicit, NEMO supersonic inlet
    invwedge_ss_inlet = TestCase('invwedge_ss_inlet')
    invwedge_ss_inlet.cfg_dir = "nonequilibrium/invwedge"
    invwedge_ss_inlet.cfg_file = "invwedge_ss_inlet.cfg"
    invwedge_ss_inlet.test_iter = 10
    invwedge_ss_inlet.test_vals = [-1.087632, -1.612395, -18.246250, -18.575514, -18.519323, 2.229347, 1.837978, 5.271057, 0.829815]
    invwedge_ss_inlet.test_vals_aarch64 = [-1.087632, -1.612395, -18.246252, -18.575540, -18.519325, 2.229347, 1.837978, 5.271057, 0.829815]
    test_list.append(invwedge_ss_inlet)

    # Inviscid single wedge, multigrid, implicit
    invwedge_mg = TestCase('invwedge_mg')
    invwedge_mg.cfg_dir = "nonequilibrium/invwedge"
    invwedge_mg.cfg_file = "invwedge_mg.cfg"
    invwedge_mg.test_iter = 10
    invwedge_mg.test_vals = [-1.244127, -1.768890, -32.000000, -32.000000, -24.982809, 2.073686, 1.628242, 5.110438, 0.674006]
    test_list.append(invwedge_mg)

    # Viscous single cone - axisymmetric
    visc_cone = TestCase('visc_cone')
    visc_cone.cfg_dir = "nonequilibrium/visc_wedge"
    visc_cone.cfg_file = "axi_visccone.cfg"
    visc_cone.test_iter = 10
    visc_cone.test_vals = [-5.292896, -5.817659, -20.301783, -20.280809, -20.962854, 0.957156, -3.186674, -0.021363, 0.102662, 20815.000000]
    visc_cone.test_vals_aarch64 = [-5.292896, -5.817659, -20.301783, -20.280809, -20.962854, 0.957156, -3.186674, -0.021363, 0.102662, 20815.000000]
    test_list.append(visc_cone)

    # Viscous single wedge with Mutation++
    viscwedge_mpp = TestCase('viscwedge_mpp')
    viscwedge_mpp.cfg_dir = "nonequilibrium/viscwedge_mpp"
    viscwedge_mpp.cfg_file = "viscwedge_mpp.cfg"
    viscwedge_mpp.test_iter = 10
    viscwedge_mpp.test_vals = [-20.749590, -27.162669, -20.806536, -5.129476, -5.654239, -1.850390, -2.343566, 1.182877, -2.729008]
    viscwedge_mpp.test_vals_aarch64 = [-20.749590, -27.162669, -20.806536, -5.129476, -5.654239, -1.850390, -2.343566, 1.182877, -2.729008]
    test_list.append(viscwedge_mpp)

    # Viscous single wedge - super catalytic walls
    super_cat = TestCase('super_cat')
    super_cat.cfg_dir = "nonequilibrium/visc_wedge"
    super_cat.cfg_file = "super_cat.cfg"
    super_cat.test_iter = 10
    super_cat.test_vals = [-5.302156, -5.826919, -32.000000, -32.000000, -32.000000, 0.973492, -3.196551, -0.034368, 0.265725, 20651.000000]
    test_list.append(super_cat)

    # Viscous single wedge - heat flux wall
    heatflux_wall = TestCase('heatflux_wall')
    heatflux_wall.cfg_dir = "nonequilibrium/visc_wedge"
    heatflux_wall.cfg_file = "heatflux_wall.cfg"
    heatflux_wall.test_iter = 10
    heatflux_wall.test_vals = [-5.237048, -5.761811, -32.000000, -32.000000, -32.000000, 1.274913, -2.882332, -0.138109, 0.440107, 1109.700000]
    test_list.append(heatflux_wall)

    # Viscous single wedge - heat flux wall, Green-Gauss gradients
    heatflux_wall_gg = TestCase('heatflux_wall_gg')
    heatflux_wall_gg.cfg_dir = "nonequilibrium/visc_wedge"
    heatflux_wall_gg.cfg_file = "heatflux_wall_gg.cfg"
    heatflux_wall_gg.test_iter = 10
    heatflux_wall_gg.test_vals = [-5.209380, -5.734143, 1.298473, -2.871504, -0.154363, 0.459011, 223.860000]
    test_list.append(heatflux_wall_gg)

    # Viscous single wedge - partially catalytic walls
    partial_cat = TestCase('partial_cat')
    partial_cat.cfg_dir = "nonequilibrium/visc_wedge"
    partial_cat.cfg_file = "partial_cat.cfg"
    partial_cat.test_iter = 10
    partial_cat.test_vals = [-5.187543, -5.724540, -6.819783, -6.975174, -6.920141, 1.048081, -2.405908, -0.050232, 0.402228, 14438.000000]
    test_list.append(partial_cat)

    # Viscous cylinder, ionization, Gupta-Yos, marched 100 iterations from its restart.
    ion_gy = TestCase('ion_gy')
    ion_gy.cfg_dir = "nonequilibrium/visc_cylinder"
    ion_gy.cfg_file = "cyl_ion_gy.cfg"
    ion_gy.test_iter = 99
    ion_gy.test_vals = [-12.188847, -4.246966, -4.906382, -5.584069, -5.471646, -5.057372, -7.441042, 3.424896, 3.430047, -0.014859, 0.000001, 90312.000000]
    ion_gy.tol = 0.01
    test_list.append(ion_gy)

    ##########################
    ### Compressible Euler ###
    ##########################

    # Channel
    channel           = TestCase('channel')
    channel.cfg_dir   = "euler/channel"
    channel.cfg_file  = "inv_channel_RK.cfg"
    channel.test_iter = 20
    channel.test_vals = [3.612169, 0.104888, 0.172110, 1.000000]
    test_list.append(channel)

    # Axisymmetric nozzle, inviscid
    axi_euler_nozzle           = TestCase('axi_euler_nozzle')
    axi_euler_nozzle.cfg_dir   = "euler/axisymmetric_nozzle"
    axi_euler_nozzle.cfg_file  = "axi_nozzle_euler.cfg"
    axi_euler_nozzle.test_iter = 20
    axi_euler_nozzle.test_vals = [-4.388443, -4.246817, -3.762953, 0.125669]
    test_list.append(axi_euler_nozzle)

    # SIGINT on one rank stops a steady and an unsteady run without writing result files
    interrupt = TestCase('interrupt')
    interrupt.cfg_dir = "euler/naca0012"
    interrupt.cfg_file = "inv_NACA0012_Roe.cfg"
    interrupt.test_iter = 0
    interrupt.test_vals = []
    interrupt.command = TestCase.Command(exec = "python", param = "run_interrupt.py")
    interrupt.timeout = 300
    test_list.append(interrupt)

    # NACA0012, native SU2 binary mesh format (.su2b)
    # First, SU2_DEF converts mesh_NACA0012_inv.su2 into the native SU2 binary
    # mesh format. The regression case below then loads that freshly generated
    # .su2b file, using a copy of inv_NACA0012_Roe.cfg with MESH_FILENAME and
    # MESH_FORMAT swapped to point at it.
    naca0012_su2bin_convert = TestCase('naca0012_su2bin_convert')
    naca0012_su2bin_convert.cfg_dir = "euler/naca0012"
    naca0012_su2bin_convert.cfg_file = "mesh_su2_to_su2bin.cfg"
    naca0012_su2bin_convert.command = TestCase.Command("mpirun -n 2", "SU2_DEF")
    test_list.append(naca0012_su2bin_convert)

    naca0012_su2bin_cfg_path = "euler/naca0012/inv_NACA0012_Roe_su2bin.cfg"
    with open("euler/naca0012/inv_NACA0012_Roe.cfg", 'r') as f:
        naca0012_su2bin_cfg = f.read()
    naca0012_su2bin_cfg = naca0012_su2bin_cfg.replace(
        "MESH_FILENAME= mesh_NACA0012_inv.su2", "MESH_FILENAME= mesh_NACA0012_inv_su2bin")
    naca0012_su2bin_cfg = naca0012_su2bin_cfg.replace(
        "MESH_FORMAT= SU2\n", "MESH_FORMAT= SU2B\n")
    with open(naca0012_su2bin_cfg_path, 'w') as f:
        f.write(naca0012_su2bin_cfg)

    naca0012           = TestCase('naca0012')
    naca0012.cfg_dir   = "euler/naca0012"
    naca0012.cfg_file = "inv_NACA0012_Roe_su2bin.cfg"
    naca0012.test_iter = 20
    naca0012.test_vals = [-4.024996, -3.520626, 0.275033, 0.009889]
    test_list.append(naca0012)

    # Supersonic wedge
    wedge           = TestCase('wedge')
    wedge.cfg_dir   = "euler/wedge"
    wedge.cfg_file  = "inv_wedge_HLLC.cfg"
    wedge.test_iter = 20
    wedge.test_vals = [-4.017584, 1.709444, -0.249527, 0.043953]
    test_list.append(wedge)

    # Vertical channel with gravity, adiabatic warming of the air on the way down
    gravity_column = TestCase('gravity_column')
    gravity_column.cfg_dir = "euler/gravity_column"
    gravity_column.cfg_file = "gravity_column.cfg"
    gravity_column.test_iter = 60
    gravity_column.test_vals = [-8.819275, -3.304998, 308.160000, 308.160000]
    gravity_column.test_vals_aarch64 = [-8.819313, -3.305010, 308.160000, 308.160000]
    test_list.append(gravity_column)

    # ONERA M6 Wing
    oneram6           = TestCase('oneram6')
    oneram6.cfg_dir   = "euler/oneram6"
    oneram6.cfg_file  = "inv_ONERAM6.cfg"
    oneram6.test_iter = 10
    oneram6.test_vals = [-4.761651, -4.155183, 0.277045, 0.006558]
    oneram6.timeout   = 3200
    test_list.append(oneram6)

    # Fixed CL NACA0012
    fixedCL_naca0012           = TestCase('fixedcl_naca0012')
    fixedCL_naca0012.cfg_dir   = "fixed_cl/naca0012"
    fixedCL_naca0012.cfg_file  = "inv_NACA0012.cfg"
    fixedCL_naca0012.test_iter = 10
    fixedCL_naca0012.test_vals = [-3.879989, 1.634337, 0.300975, 0.019477]
    test_list.append(fixedCL_naca0012)

    # Polar sweep of the inviscid NACA0012
    polar_naca0012           = TestCase('polar_naca0012')
    polar_naca0012.cfg_dir   = "polar/naca0012"
    polar_naca0012.cfg_file  = "inv_NACA0012.cfg"
    polar_naca0012.polar     = True
    polar_naca0012.test_iter = 10
    polar_naca0012.test_vals = [-1.316438, 4.156970, 0.002707, 0.114493]
    polar_naca0012.test_vals_aarch64 = [-1.083394, 4.386134, 0.001588, 0.033513]
    polar_naca0012.command   = TestCase.Command(exec = "compute_polar.py", param = "-i 11")
    # flaky test on arm64
    polar_naca0012.enabled_on_cpu_arch = ["x86_64"]
    test_list.append(polar_naca0012)

    # HYPERSONIC FLOW PAST BLUNT BODY
    bluntbody           = TestCase('bluntbody')
    bluntbody.cfg_dir   = "euler/bluntbody"
    bluntbody.cfg_file  = "blunt.cfg"
    bluntbody.test_iter = 20
    bluntbody.test_vals = [0.565207, 6.945909, -0.000001, 1.970304]
    test_list.append(bluntbody)

    # Equivalent area NACA64-206
    ea_naca64206           = TestCase('ea_naca64206')
    ea_naca64206.cfg_dir   = "optimization_euler/equivalentarea_naca64206"
    ea_naca64206.cfg_file  = "NACA64206.cfg"
    ea_naca64206.test_iter = 10
    ea_naca64206.test_vals = [-1.126282, -0.474499, -0.002405, 67775.000000]
    test_list.append(ea_naca64206)

    # SUPERSONIC FLOW PAST A RAMP IN A CHANNEL
    ramp = TestCase('ramp')
    ramp.cfg_dir = "euler/ramp"
    ramp.cfg_file = "inv_ramp.cfg"
    ramp.test_iter = 10
    ramp.test_vals = [-13.648025, -8.009780, -0.076277, 0.054839]
    ramp.test_vals_aarch64 = [-13.647514, -8.012041, -0.076277, 0.054839]
    test_list.append(ramp)

    # Supersonic ramp with the NISHIKAWA_R4 limiter
    ramp_r4 = TestCase('ramp_r4')
    ramp_r4.cfg_dir = "euler/ramp"
    ramp_r4.cfg_file = "inv_ramp_r4.cfg"
    ramp_r4.test_iter = 10
    ramp_r4.test_vals = [-2.786698, 2.796608, -0.076172, 0.054828]
    test_list.append(ramp_r4)

    ramp_msw = TestCase('ramp_msw')
    ramp_msw.cfg_dir = "euler/ramp"
    ramp_msw.cfg_file = "inv_ramp_msw.cfg"
    ramp_msw.test_iter = 100
    ramp_msw.test_vals = [-6.972874, -1.216000, -0.077507, 0.054419]
    # Newton-Krylov residual histories vary across MPI environments; keep force checks tight.
    ramp_msw.tol = [0.5, 0.5, 0.00001, 0.00001]
    test_list.append(ramp_msw)

    # MFR_coupling
    MFR_coupling = TestCase('MFR_coupling')
    MFR_coupling.cfg_dir = "euler/turbofan_MFR_coupling"
    MFR_coupling.cfg_file = "MFR_coupling.cfg"
    MFR_coupling.test_iter = 100
    MFR_coupling.test_vals = [-211.260000, 150.030000, 20.151000]
    test_list.append(MFR_coupling)

    ##########################
    ###  Compressible N-S  ###
    ##########################

    # Laminar flat plate
    flatplate           = TestCase('flatplate')
    flatplate.cfg_dir   = "navierstokes/flatplate"
    flatplate.cfg_file  = "lam_flatplate.cfg"
    flatplate.test_iter = 100
    flatplate.test_vals = [-8.098488, -2.626145, 0.001084, 0.036273, 2.361500, -2.325300, 0.000000, 0.000000]
    test_list.append(flatplate)

    # Laminar flat plate with the WALL_DISTANCE limiter
    flatplate_wall_limiter = TestCase('flatplate_wall_limiter')
    flatplate_wall_limiter.cfg_dir = "navierstokes/flatplate"
    flatplate_wall_limiter.cfg_file = "lam_flatplate_wall_limiter.cfg"
    flatplate_wall_limiter.test_iter = 20
    flatplate_wall_limiter.test_vals = [-5.374515, 0.104306, 0.001267, 0.027270, 2.361600, -2.334300, 0.000000, 0.000000]
    test_list.append(flatplate_wall_limiter)

    # Supersonic laminar flat plate
    flatplate_supersonic = TestCase('flatplate_supersonic')
    flatplate_supersonic.cfg_dir = "navierstokes/flatplate"
    flatplate_supersonic.cfg_file = "flatplate_supersonic.cfg"
    flatplate_supersonic.test_iter = 100
    flatplate_supersonic.test_vals = [100.000000, -9.034577, -8.611322, -9.029955, -3.700944, 0.002511]
    test_list.append(flatplate_supersonic)

    # Custom objective function
    flatplate_udobj           = TestCase('flatplate_udobj')
    flatplate_udobj.cfg_dir   = "user_defined_functions"
    flatplate_udobj.cfg_file  = "lam_flatplate.cfg"
    flatplate_udobj.test_iter = 20
    flatplate_udobj.test_vals = [-0.001015, 596.450000, 299.550000, 296.900000, 21.318000, 0.586640, 36.553000, 2.188800]
    test_list.append(flatplate_udobj)

    # Probe performance test (11 probes, ADT path)
    probe_performance_11 = TestCase('probe_performance_11')
    probe_performance_11.cfg_dir = "user_defined_functions"
    probe_performance_11.cfg_file = "test_11_probes.cfg"
    probe_performance_11.test_iter = 4
    probe_performance_11.test_vals = [-6.290748, 101020, 101050, 99123] # RMS_DENSITY, probe1, probe6, probe11
    # Tolerances are typically 0.001 in TestCase.py
    test_list.append(probe_performance_11)

    # Laminar cylinder (steady)
    cylinder           = TestCase('cylinder')
    cylinder.cfg_dir   = "navierstokes/cylinder"
    cylinder.cfg_file  = "lam_cylinder.cfg"
    cylinder.test_iter = 25
    cylinder.test_vals = [-8.584514, -3.100024, 0.005674, 1.611869, 0.000000]
    test_list.append(cylinder)

    # Laminar cylinder (low Mach correction)
    cylinder_lowmach           = TestCase('cylinder_lowmach')
    cylinder_lowmach.cfg_dir   = "navierstokes/cylinder"
    cylinder_lowmach.cfg_file  = "cylinder_lowmach.cfg"
    cylinder_lowmach.test_iter = 25
    cylinder_lowmach.test_vals = [-8.737915, -3.275776, 0.050077, 1.835383, 0.000000]

    test_list.append(cylinder_lowmach)

    # Laminar NACA0012 with linelet preconditioner (see #2877), 4 ranks so that some partitions have no linelets
    lam_naca0012_linelet = TestCase('lam_naca0012_linelet')
    lam_naca0012_linelet.cfg_dir = "navierstokes/naca0012"
    lam_naca0012_linelet.cfg_file = "lam_NACA0012_LINELET.cfg"
    lam_naca0012_linelet.test_iter = 20
    lam_naca0012_linelet.test_vals = [-5.312022, -2.912734, -2.914864, 0.123001]
    lam_naca0012_linelet.command = TestCase.Command("mpirun --oversubscribe -n 4", "SU2_CFD")
    test_list.append(lam_naca0012_linelet)

    # Laminar zero-thickness plate with the SHARP_EDGES limiter (cusps at the plate tips, unequal spacing at the leading edge)
    thin_plate_sharp_edges = TestCase('thin_plate_sharp_edges')
    thin_plate_sharp_edges.cfg_dir = "navierstokes/thin_plate"
    thin_plate_sharp_edges.cfg_file = "lam_thin_plate_sharp_edges.cfg"
    thin_plate_sharp_edges.test_iter = 20
    thin_plate_sharp_edges.test_vals = [-6.867938, -1.477303, 0.188446, 0.089481]
    test_list.append(thin_plate_sharp_edges)

    # 2D Poiseuille flow (body force driven with periodic inlet / outlet)
    poiseuille           = TestCase('poiseuille')
    poiseuille.cfg_dir   = "navierstokes/poiseuille"
    poiseuille.cfg_file  = "lam_poiseuille.cfg"
    poiseuille.test_iter = 10
    poiseuille.test_vals = [-6.994786, 0.000197, 13.596249, 0]
    poiseuille.tol       = 0.001
    test_list.append(poiseuille)

    # 2D Poiseuille flow, body force with freestream density 2 and non-dimensional reference values
    poiseuille_nondim = TestCase('poiseuille_nondim')
    poiseuille_nondim.cfg_dir = "navierstokes/poiseuille"
    poiseuille_nondim.cfg_file = "lam_poiseuille_nondim.cfg"
    poiseuille_nondim.test_iter = 1000
    poiseuille_nondim.test_vals = [-7.453323, -7.254303, 3.528609]
    test_list.append(poiseuille_nondim)

    # 2D Poiseuille flow (inlet profile file)
    poiseuille_profile           = TestCase('poiseuille_profile')
    poiseuille_profile.cfg_dir   = "navierstokes/poiseuille"
    poiseuille_profile.cfg_file  = "profile_poiseuille.cfg"
    poiseuille_profile.test_iter = 10
    poiseuille_profile.test_vals = [-12.003186, -7.623957, -0.000000, 2.089953]
    poiseuille_profile.tol = [0.001, 0.001, 1e-5, 1e-5, 1e-5]
    test_list.append(poiseuille_profile)

    # 2D rotational periodic sector without limiter (Jacobian of the periodic points)
    periodic2d_no_limiter = TestCase('periodic2d_no_limiter')
    periodic2d_no_limiter.cfg_dir = "navierstokes/periodic2D"
    periodic2d_no_limiter.cfg_file = "no_limiter.cfg"
    periodic2d_no_limiter.test_iter = 100
    periodic2d_no_limiter.test_vals = [-3.216881, -0.582813, -0.629049, 2.266141, -1.056877, -811.470000]
    test_list.append(periodic2d_no_limiter)

    # Same case with a Riemann static-pressure outlet
    periodic2d_no_limiter_riemann = TestCase('periodic2d_no_limiter_riemann')
    periodic2d_no_limiter_riemann.cfg_dir = "navierstokes/periodic2D"
    periodic2d_no_limiter_riemann.cfg_file = "no_limiter_riemann.cfg"
    periodic2d_no_limiter_riemann.test_iter = 100
    periodic2d_no_limiter_riemann.test_vals = [-3.216878, -0.582314, -0.628636, 2.266530, -1.057965, -811.500000]
    test_list.append(periodic2d_no_limiter_riemann)

    # Outlet backflow from a reservoir at the outlet pressure, keeping the interior swirl (MARKER_OUTLET_BACKFLOW).
    periodic2d_no_limiter_backflow_tangential = TestCase('periodic2d_no_limiter_backflow_tangential')
    periodic2d_no_limiter_backflow_tangential.cfg_dir = "navierstokes/periodic2D"
    periodic2d_no_limiter_backflow_tangential.cfg_file = "no_limiter_backflow_tangential.cfg"
    periodic2d_no_limiter_backflow_tangential.test_iter = 100
    periodic2d_no_limiter_backflow_tangential.test_vals = [-3.089328, -0.504312, -0.643132, 2.386211, -1.048886, -1083.800000]
    test_list.append(periodic2d_no_limiter_backflow_tangential)

    # TurboRiemann outlet of a laminar radial diffuser with steady backflow next to the walls (MARKER_OUTLET_BACKFLOW).
    turbo_diffuser_backflow = TestCase('turbo_diffuser_backflow')
    turbo_diffuser_backflow.cfg_dir = "navierstokes/periodic2D"
    turbo_diffuser_backflow.cfg_file = "turbo_diffuser_backflow.cfg"
    turbo_diffuser_backflow.test_iter = 100
    turbo_diffuser_backflow.test_vals = [-3.961110, -1.417861, -1.644499, 1.513234, -1.051147, -812.320000]
    test_list.append(turbo_diffuser_backflow)

    # Same diffuser with walls at 350 K; the backflow total temperature is taken from the outflow (zero T_total).
    turbo_diffuser_backflow_ttavg = TestCase('turbo_diffuser_backflow_ttavg')
    turbo_diffuser_backflow_ttavg.cfg_dir = "navierstokes/periodic2D"
    turbo_diffuser_backflow_ttavg.cfg_file = "turbo_diffuser_backflow_ttavg.cfg"
    turbo_diffuser_backflow_ttavg.test_iter = 100
    turbo_diffuser_backflow_ttavg.test_vals = [-3.905452, -1.390785, -1.612938, 1.542542, -1.037910, -757.480000]
    test_list.append(turbo_diffuser_backflow_ttavg)

    # 2D rotational periodic sector with multigrid
    periodic2d_multigrid = TestCase('periodic2d_multigrid')
    periodic2d_multigrid.cfg_dir = "navierstokes/periodic2D"
    periodic2d_multigrid.cfg_file = "multigrid.cfg"
    periodic2d_multigrid.test_iter = 300
    periodic2d_multigrid.test_vals = [-4.422738, -1.615191, -1.453759, 1.047406, -1.410319, -2060.600000]
    test_list.append(periodic2d_multigrid)

    # 2D rotational periodic sector with limiter
    periodic2d = TestCase('periodic2d')
    periodic2d.cfg_dir = "navierstokes/periodic2D"
    periodic2d.cfg_file = "config.cfg"
    periodic2d.test_iter = 100
    periodic2d.test_vals = [-3.266248, -0.617784, -0.620252, 2.216476, -1.007761, -1035.000000]
    test_list.append(periodic2d)

    # 3D rotational periodic pipe sector with nodes on the rotation axis
    periodic3d_axis = TestCase('periodic3d_axis')
    periodic3d_axis.cfg_dir = "navierstokes/periodic3D_axis"
    periodic3d_axis.cfg_file = "config.cfg"
    periodic3d_axis.test_iter = 100
    periodic3d_axis.test_vals = [-3.271569, -0.284345, 2.163829, -7.848400, -7.848400]
    test_list.append(periodic3d_axis)

    # Same, with least-squares gradients (cached LSQ metrics on the axis nodes)
    periodic3d_axis_lsq = TestCase('periodic3d_axis_lsq')
    periodic3d_axis_lsq.cfg_dir = "navierstokes/periodic3D_axis"
    periodic3d_axis_lsq.cfg_file = "wedge_lsq.cfg"
    periodic3d_axis_lsq.test_iter = 100
    periodic3d_axis_lsq.test_vals = [-3.226009, -0.258629, 2.211455, -7.607800, -7.607800]
    test_list.append(periodic3d_axis_lsq)

    ##########################
    ### Compressible RANS  ###
    ##########################

    # RAE2822 SA
    rae2822_sa           = TestCase('rae2822_sa')
    rae2822_sa.cfg_dir   = "rans/rae2822"
    rae2822_sa.cfg_file  = "turb_SA_RAE2822.cfg"
    rae2822_sa.test_iter = 20
    rae2822_sa.test_vals = [-3.047604, -5.305722, 0.788644, 0.019650, 1000.000000]
    test_list.append(rae2822_sa)

    # RAE2822 SST
    rae2822_sst           = TestCase('rae2822_sst')
    rae2822_sst.cfg_dir   = "rans/rae2822"
    rae2822_sst.cfg_file  = "turb_SST_RAE2822.cfg"
    rae2822_sst.test_iter = 20
    rae2822_sst.test_vals = [-1.368784, 5.877601, 0.694450, 0.029692, 100.000000]
    rae2822_sst.test_vals_aarch64 = [-1.490412, 5.887501, 0.612434, 0.020609, 100.000000]
    test_list.append(rae2822_sst)

    # RAE2822 SST with JST matrix dissipation (rho*k Laplacian and its MPI exchange)
    rae2822_sst_jst_mat           = TestCase('rae2822_sst_jst_mat')
    rae2822_sst_jst_mat.cfg_dir   = "rans/rae2822"
    rae2822_sst_jst_mat.cfg_file  = "turb_SST_JST_MAT_RAE2822.cfg"
    rae2822_sst_jst_mat.test_iter = 20
    rae2822_sst_jst_mat.test_vals = [-1.607531, 5.881301, 0.697400, 0.071272, 100.000000]
    test_list.append(rae2822_sst_jst_mat)

    # RAE2822 SST_SUST
    rae2822_sst_sust           = TestCase('rae2822_sst_sust')
    rae2822_sst_sust.cfg_dir   = "rans/rae2822"
    rae2822_sst_sust.cfg_file  = "turb_SST_SUST_RAE2822.cfg"
    rae2822_sst_sust.test_iter = 20
    rae2822_sst_sust.test_vals = [-2.467312, 5.851801, 0.493582, 0.041722]
    test_list.append(rae2822_sst_sust)

    # Flat plate
    turb_flatplate           = TestCase('turb_flatplate')
    turb_flatplate.cfg_dir   = "rans/flatplate"
    turb_flatplate.cfg_file  = "turb_SA_flatplate.cfg"
    turb_flatplate.test_iter = 20
    turb_flatplate.test_vals = [-0.187380, 0.003721, 10.000000, -1.371143]
    test_list.append(turb_flatplate)

    # Flat plate, ParMETIS partitioning weighted by the cell anisotropy
    turb_flatplate_parmetis           = TestCase('turb_flatplate_parmetis')
    turb_flatplate_parmetis.cfg_dir   = "rans/flatplate"
    turb_flatplate_parmetis.cfg_file  = "turb_SA_flatplate_parmetis.cfg"
    turb_flatplate_parmetis.test_iter = 20
    turb_flatplate_parmetis.test_vals = [-0.187367, 0.003713, 10.000000, -1.556592]
    turb_flatplate_parmetis.command   = TestCase.Command("mpirun --oversubscribe -n 4", "SU2_CFD")
    test_list.append(turb_flatplate_parmetis)

    # Flat plate with SA and the Full-MG startup
    turb_sa_flatplate_fullmg = TestCase('turb_sa_flatplate_fullmg')
    turb_sa_flatplate_fullmg.cfg_dir = "rans/flatplate"
    turb_sa_flatplate_fullmg.cfg_file = "turb_SA_flatplate_fullmg.cfg"
    turb_sa_flatplate_fullmg.test_iter = 25
    turb_sa_flatplate_fullmg.test_vals = [-5.372533, -6.951051, -0.187734, 0.003793]
    test_list.append(turb_sa_flatplate_fullmg)

    # Same case, stopped on the coarsest startup level, for the scalar residuals reduced over the ranks
    turb_sa_flatplate_fullmg_coarse = TestCase('turb_sa_flatplate_fullmg_coarse')
    turb_sa_flatplate_fullmg_coarse.cfg_dir = "rans/flatplate"
    turb_sa_flatplate_fullmg_coarse.cfg_file = "turb_SA_flatplate_fullmg.cfg"
    turb_sa_flatplate_fullmg_coarse.test_iter = 5
    turb_sa_flatplate_fullmg_coarse.test_vals = [-2.691769, -5.834548, -0.157710, 0.078050]
    test_list.append(turb_sa_flatplate_fullmg_coarse)

    # Flat plate, standard SST-2003 with the free-stream values of the NASA TMR (TMR_FREESTREAM)
    turb_flatplate_sst_tmr           = TestCase('turb_flatplate_sst_tmr')
    turb_flatplate_sst_tmr.cfg_dir   = "rans/flatplate"
    turb_flatplate_sst_tmr.cfg_file  = "turb_SST_flatplate_tmr.cfg"
    turb_flatplate_sst_tmr.test_iter = 19
    turb_flatplate_sst_tmr.test_vals = [-5.238989, 0.245677, -5.816220, 7.702329, -0.187500, 0.003588]
    test_list.append(turb_flatplate_sst_tmr)

    # Flat plate (compressible) with species inlet
    turb_flatplate_species           = TestCase('turb_flatplate_species')
    turb_flatplate_species.cfg_dir   = "rans/flatplate"
    turb_flatplate_species.cfg_file  = "turb_SA_flatplate_species.cfg"
    turb_flatplate_species.test_iter = 20
    turb_flatplate_species.test_vals = [-5.366931, -1.882735, -3.085816, 0.103791, -3.602240, 2.000000, -1.225654, 1.000000, -1.158263, 3.000000, -0.849064, 0.999878, 0.999878]
    test_list.append(turb_flatplate_species)

    # Flat plate SST compressibility correction Wilcox
    turb_flatplate_CC_Wilcox = TestCase('turb_flatplate_CC_Wilcox')
    turb_flatplate_CC_Wilcox.cfg_dir   = "rans/flatplate"
    turb_flatplate_CC_Wilcox.cfg_file  = "turb_SST_flatplate_compressibility_Wilcox.cfg"
    turb_flatplate_CC_Wilcox.test_iter = 20
    turb_flatplate_CC_Wilcox.test_vals = [-1.209772, 2.144482, 1.433487, 5.210979, -3.842475, 9.760448]
    test_list.append(turb_flatplate_CC_Wilcox)

    # Flat plate SST compressibility correction Sarkar
    turb_flatplate_CC_Sarkar = TestCase('turb_flatplate_CC_Sarkar')
    turb_flatplate_CC_Sarkar.cfg_dir   = "rans/flatplate"
    turb_flatplate_CC_Sarkar.cfg_file  = "turb_SST_flatplate_compressibility_Sarkar.cfg"
    turb_flatplate_CC_Sarkar.test_iter = 20
    turb_flatplate_CC_Sarkar.test_vals = [-1.209772, 2.144482, 1.433487, 5.210979, -3.842471, 9.760448]
    test_list.append(turb_flatplate_CC_Sarkar)

    # FLAT PLATE, ROUGHNESS BC KNOPP SST
    turb_flatplate_sst_roughBCKnopp = TestCase('turb_sst_flatplate_roughBCKnopp')
    turb_flatplate_sst_roughBCKnopp.cfg_dir = "rans/flatplate/roughness/bc_knopp"
    turb_flatplate_sst_roughBCKnopp.cfg_file = "turb_SST_flatplate_roughBCKnopp.cfg"
    turb_flatplate_sst_roughBCKnopp.test_iter = 10
    turb_flatplate_sst_roughBCKnopp.test_vals = [-4.619122, -2.026481, -2.392910, 0.885845, -2.501638, 1.532115, -0.188182, 0.004571]
    test_list.append(turb_flatplate_sst_roughBCKnopp)

    # FLAT PLATE, ROUGHNESS BC AUPOIX SST
    turb_flatplate_sst_roughBCAupoix = TestCase('turb_sst_flatplate_roughBCAupoix')
    turb_flatplate_sst_roughBCAupoix.cfg_dir = "rans/flatplate/roughness/bc_aupoix"
    turb_flatplate_sst_roughBCAupoix.cfg_file = "turb_SST_flatplate_roughBCAupoix.cfg"
    turb_flatplate_sst_roughBCAupoix.test_iter = 10
    turb_flatplate_sst_roughBCAupoix.test_vals = [-4.844108, -2.112938, -2.523195, 0.663960, -1.393641, 3.192483, -0.188503, 0.007182]
    test_list.append(turb_flatplate_sst_roughBCAupoix)

    # FLAT PLATE, WALL FUNCTIONS, COMPRESSIBLE SA, restart from a solution without wall functions
    turb_wallfunction_flatplate_sa_restart = TestCase('turb_sa_wallfunction_flatplate_restart')
    turb_wallfunction_flatplate_sa_restart.cfg_dir = "wallfunctions/flatplate/compressible_SA"
    turb_wallfunction_flatplate_sa_restart.cfg_file = "turb_SA_flatplate_restart.cfg"
    turb_wallfunction_flatplate_sa_restart.test_iter = 10
    turb_wallfunction_flatplate_sa_restart.test_vals = [-4.593755, -2.011601, -2.108201, 0.887447, -5.288544, 10.000000, -1.258912, 0.029314, 0.002001]
    test_list.append(turb_wallfunction_flatplate_sa_restart)

    # FLAT PLATE, WALL FUNCTIONS, COMPRESSIBLE SA, multigrid, converged lift and drag
    # rms[Rho] is checked loosely: it only shows that multigrid converges, its digits depend on round-off
    turb_wallfunction_flatplate_sa_mg = TestCase('turb_sa_wallfunction_flatplate_multigrid')
    turb_wallfunction_flatplate_sa_mg.cfg_dir = "wallfunctions/flatplate/compressible_SA"
    turb_wallfunction_flatplate_sa_mg.cfg_file = "turb_SA_flatplate_multigrid.cfg"
    turb_wallfunction_flatplate_sa_mg.test_iter = 150
    turb_wallfunction_flatplate_sa_mg.test_vals = [-11.976781, 0.033003, 0.002399]
    turb_wallfunction_flatplate_sa_mg.tol = [1.0, 1e-5, 1e-5]
    test_list.append(turb_wallfunction_flatplate_sa_mg)

    # FLAT PLATE, WALL FUNCTIONS, INCOMPRESSIBLE SA, high Reynolds number (large y+), converged lift and drag
    # rms[P] is checked loosely: it only shows that the solution converges, its digits depend on round-off
    turb_wallfunction_flatplate_inc_sa_high_re = TestCase('turb_sa_wallfunction_flatplate_inc_high_re')
    turb_wallfunction_flatplate_inc_sa_high_re.cfg_dir = "wallfunctions/flatplate/incompressible_SA"
    turb_wallfunction_flatplate_inc_sa_high_re.cfg_file = "turb_SA_flatplate_high_Re.cfg"
    turb_wallfunction_flatplate_inc_sa_high_re.test_iter = 400
    turb_wallfunction_flatplate_inc_sa_high_re.test_vals = [-14.491409, 0.000795, 0.001914]
    turb_wallfunction_flatplate_inc_sa_high_re.tol = [1.0, 1e-5, 1e-5]
    test_list.append(turb_wallfunction_flatplate_inc_sa_high_re)

    # FLAT PLATE, WALL FUNCTIONS, COMPRESSIBLE SA, plate sliding along itself (moving wall), converged lift and drag
    # rms[Rho] is checked loosely: it only shows that the solution converges, its digits depend on round-off
    turb_wallfunction_flatplate_sa_moving = TestCase('turb_sa_wallfunction_flatplate_moving')
    turb_wallfunction_flatplate_sa_moving.cfg_dir = "wallfunctions/flatplate/compressible_SA"
    turb_wallfunction_flatplate_sa_moving.cfg_file = "turb_SA_flatplate_moving.cfg"
    turb_wallfunction_flatplate_sa_moving.test_iter = 400
    turb_wallfunction_flatplate_sa_moving.test_vals = [-7.967399, 0.033228, 0.001334]
    turb_wallfunction_flatplate_sa_moving.tol = [1.0, 1e-5, 1e-5]
    test_list.append(turb_wallfunction_flatplate_sa_moving)

    # FLAT PLATE, WALL FUNCTIONS, INCOMPRESSIBLE SA, moving wall, converged lift and drag
    # rms[P] is checked loosely: it only shows that the solution converges, its digits depend on round-off
    turb_wallfunction_flatplate_inc_sa_moving = TestCase('turb_sa_wallfunction_flatplate_inc_moving')
    turb_wallfunction_flatplate_inc_sa_moving.cfg_dir = "wallfunctions/flatplate/incompressible_SA"
    turb_wallfunction_flatplate_inc_sa_moving.cfg_file = "turb_SA_flatplate_moving.cfg"
    turb_wallfunction_flatplate_inc_sa_moving.test_iter = 400
    turb_wallfunction_flatplate_inc_sa_moving.test_vals = [-14.602683, 0.000790, 0.001529]
    turb_wallfunction_flatplate_inc_sa_moving.tol = [1.0, 1e-5, 1e-5]
    test_list.append(turb_wallfunction_flatplate_inc_sa_moving)

    # FLAT PLATE, WALL FUNCTIONS, INCOMPRESSIBLE SA, moving wall, multigrid
    # At iteration 10 the residuals depend on round-off with multigrid, so they are checked loosely
    turb_wallfunction_flatplate_inc_sa_moving_mg = TestCase('turb_sa_wallfunction_flatplate_inc_moving_multigrid')
    turb_wallfunction_flatplate_inc_sa_moving_mg.cfg_dir = "wallfunctions/flatplate/incompressible_SA"
    turb_wallfunction_flatplate_inc_sa_moving_mg.cfg_file = "turb_SA_flatplate_moving_multigrid.cfg"
    turb_wallfunction_flatplate_inc_sa_moving_mg.test_iter = 10
    turb_wallfunction_flatplate_inc_sa_moving_mg.test_vals = [-7.045110, -5.967269, -6.955857, -4.344038, -9.797386, 10.000000, -3.995787, 0.001369, 0.002007]
    turb_wallfunction_flatplate_inc_sa_moving_mg.tol = [5e-2, 5e-2, 5e-2, 5e-2, 5e-2, 1e-5, 5e-2, 1e-5, 1e-5]
    test_list.append(turb_wallfunction_flatplate_inc_sa_moving_mg)

    # ONERA M6 Wing
    turb_oneram6           = TestCase('turb_oneram6')
    turb_oneram6.cfg_dir   = "rans/oneram6"
    turb_oneram6.cfg_file  = "turb_ONERAM6.cfg"
    turb_oneram6.test_iter = 10
    turb_oneram6.test_vals = [-2.419976, -6.631992, 0.238577, 0.159694, 0.000000]
    turb_oneram6.timeout   = 3200
    test_list.append(turb_oneram6)

    # ONERA M6 Wing, ParMETIS partitioning weighted by the cell anisotropy
    turb_oneram6_parmetis           = TestCase('turb_oneram6_parmetis')
    turb_oneram6_parmetis.cfg_dir   = "rans/oneram6"
    turb_oneram6_parmetis.cfg_file  = "turb_ONERAM6_parmetis.cfg"
    turb_oneram6_parmetis.test_iter = 10
    turb_oneram6_parmetis.test_vals = [-2.419977, -6.631995, 0.238576, 0.159694, 5.000000, -4.956478]
    turb_oneram6_parmetis.command   = TestCase.Command("mpirun --oversubscribe -n 4", "SU2_CFD")
    turb_oneram6_parmetis.timeout   = 3200
    test_list.append(turb_oneram6_parmetis)

    # ONERA M6 Wing - vorticity confinement
    turb_oneram6_vc = TestCase('turb_oneram6_vc')
    turb_oneram6_vc.cfg_dir = "rans/oneram6"
    turb_oneram6_vc.cfg_file = "turb_ONERAM6_vc.cfg"
    turb_oneram6_vc.test_iter = 15
    turb_oneram6_vc.test_vals = [-2.295077, -6.572734, 0.234428, 0.145063, 0.000000]
    turb_oneram6_vc.timeout = 3200
    test_list.append(turb_oneram6_vc)

    # ONERA M6 Wing - Newton-Krylov
    turb_oneram6_nk           = TestCase('turb_oneram6_nk')
    turb_oneram6_nk.cfg_dir   = "rans/oneram6"
    turb_oneram6_nk.cfg_file  = "turb_ONERAM6_nk.cfg"
    turb_oneram6_nk.test_iter = 20
    turb_oneram6_nk.test_vals = [-4.848121, -4.450658, -11.426212, 0.221522, 0.049358, 2.000000, -0.879182, 10.000000]
    turb_oneram6_nk.timeout   = 600
    turb_oneram6_nk.tol       = 0.0001
    test_list.append(turb_oneram6_nk)

    # NACA0012 (SA, FUN3D finest grid results: CL=1.0983, CD=0.01242)
    turb_naca0012_sa           = TestCase('turb_naca0012_sa')
    turb_naca0012_sa.cfg_dir   = "rans/naca0012"
    turb_naca0012_sa.cfg_file  = "turb_NACA0012_sa.cfg"
    turb_naca0012_sa.test_iter = 5
    turb_naca0012_sa.test_vals = [-12.037483, -16.376949, 1.080346, 0.018385, 20.000000, -1.564156, 20.000000, -4.180920, 0.000000]
    turb_naca0012_sa.test_vals_aarch64 = [-12.037559, -16.376950, 1.080346, 0.018385, 20.000000, -1.564051, 20.000000, -4.180911, 0.000000]
    turb_naca0012_sa.timeout   = 3200
    test_list.append(turb_naca0012_sa)

    # NACA0012 (SST, FUN3D finest grid results: CL=1.0840, CD=0.01253)
    turb_naca0012_sst           = TestCase('turb_naca0012_sst')
    turb_naca0012_sst.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    turb_naca0012_sst.test_iter = 10
    turb_naca0012_sst.test_vals = [-5.949151, -10.294577, -3.763019, 1.069291, 0.015902, -3.459014, 0.000000]
    turb_naca0012_sst.timeout   = 3200
    test_list.append(turb_naca0012_sst)

    # NACA0012 (SST, LD2: k in the total energy of the centered flux)
    turb_naca0012_sst_ld2           = TestCase('turb_naca0012_sst_ld2')
    turb_naca0012_sst_ld2.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_ld2.cfg_file  = "turb_NACA0012_sst_LD2.cfg"
    turb_naca0012_sst_ld2.test_iter = 10
    turb_naca0012_sst_ld2.test_vals = [-5.624926, -9.516439, -3.055303, 1.069024, 0.015858, -2.226859, 0.000000]
    turb_naca0012_sst_ld2.timeout   = 3200
    test_list.append(turb_naca0012_sst_ld2)

    # NACA0012 (SST, KEEP with JST dissipation: k in the total energy of the centered flux)
    turb_naca0012_sst_keep           = TestCase('turb_naca0012_sst_keep')
    turb_naca0012_sst_keep.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_keep.cfg_file  = "turb_NACA0012_sst_KEEP.cfg"
    turb_naca0012_sst_keep.test_iter = 10
    turb_naca0012_sst_keep.test_vals = [-5.631115, -9.558648, -3.059436, 1.076817, 0.014434, -2.244236, 0.000000]
    turb_naca0012_sst_keep.timeout   = 3200
    test_list.append(turb_naca0012_sst_keep)

    # Use the SA restart on the same mesh and check the first SST residuals.
    turb_sst_from_sa = TestCase('turb_sst_from_sa')
    turb_sst_from_sa.cfg_dir = "rans/naca0012"
    turb_sst_from_sa.cfg_file = "turb_NACA0012_sst_from_sa.cfg"
    turb_sst_from_sa.test_iter = 0
    turb_sst_from_sa.test_vals = [-3.822568, 0.145013, 6.637797, 1.080193, 0.018310]
    test_list.append(turb_sst_from_sa)

    # NACA0012 with SST and the Full-MG startup (curved wall)
    turb_naca0012_sst_fullmg = TestCase('turb_naca0012_sst_fullmg')
    turb_naca0012_sst_fullmg.cfg_dir = "rans/naca0012"
    turb_naca0012_sst_fullmg.cfg_file = "turb_NACA0012_sst_fullmg.cfg"
    turb_naca0012_sst_fullmg.test_iter = 25
    turb_naca0012_sst_fullmg.test_vals = [-5.871438, 0.674846, 0.124209, 0.052780]
    test_list.append(turb_naca0012_sst_fullmg)

    # NACA0012 (SST, MUSCL_TURB with edge limiting that remains active after LIMITER_ITER).
    turb_naca0012_sst_muscl_edge = TestCase('turb_naca0012_sst_muscl_edge')
    turb_naca0012_sst_muscl_edge.cfg_dir = "rans/naca0012"
    turb_naca0012_sst_muscl_edge.cfg_file = "turb_NACA0012_sst_muscl_edge.cfg"
    turb_naca0012_sst_muscl_edge.test_iter = 10
    turb_naca0012_sst_muscl_edge.test_vals = [-5.948001, -9.458172, -2.841059, 1.073511, 0.015049, -3.383301, 0.000000]
    turb_naca0012_sst_muscl_edge.timeout = 3200
    test_list.append(turb_naca0012_sst_muscl_edge)

    # SA point limiting with epsilon relative to the turbulence variable.
    turb_naca0012_sa_limiter_eps = TestCase('turb_naca0012_sa_limiter_eps')
    turb_naca0012_sa_limiter_eps.cfg_dir = "rans/naca0012"
    turb_naca0012_sa_limiter_eps.cfg_file = "turb_NACA0012_sa_limiter_eps.cfg"
    turb_naca0012_sa_limiter_eps.test_iter = 10
    turb_naca0012_sa_limiter_eps.test_vals = [-7.852233, -10.813265, 1.080059, 0.017464]
    turb_naca0012_sa_limiter_eps.timeout = 3200
    test_list.append(turb_naca0012_sa_limiter_eps)

    # SST point limiting with epsilon relative to the turbulence variable.
    turb_naca0012_sst_limiter_eps = TestCase('turb_naca0012_sst_limiter_eps')
    turb_naca0012_sst_limiter_eps.cfg_dir = "rans/naca0012"
    turb_naca0012_sst_limiter_eps.cfg_file = "turb_NACA0012_sst_limiter_eps.cfg"
    turb_naca0012_sst_limiter_eps.test_iter = 10
    turb_naca0012_sst_limiter_eps.test_vals = [-5.949051, -9.355053, -3.507597, 1.070470, 0.015956]
    turb_naca0012_sst_limiter_eps.timeout = 3200
    test_list.append(turb_naca0012_sst_limiter_eps)

    # Keep applying the stored turbulence limiter after LIMITER_ITER.
    turb_naca0012_sst_muscl_frozen = TestCase('turb_naca0012_sst_muscl_frozen')
    turb_naca0012_sst_muscl_frozen.cfg_dir = "rans/naca0012"
    turb_naca0012_sst_muscl_frozen.cfg_file = "turb_NACA0012_sst_muscl_frozen.cfg"
    turb_naca0012_sst_muscl_frozen.test_iter = 10
    turb_naca0012_sst_muscl_frozen.test_vals = [-5.948998, -9.306657, -3.526087, 1.070631, 0.015966, -3.442636, 0.000000]
    test_list.append(turb_naca0012_sst_muscl_frozen)

    # NACA0012 (SST_SUST, FUN3D finest grid results: CL=1.0840, CD=0.01253)
    turb_naca0012_sst_sust           = TestCase('turb_naca0012_sst_sust')
    turb_naca0012_sst_sust.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_sust.cfg_file  = "turb_NACA0012_sst_sust.cfg"
    turb_naca0012_sst_sust.test_iter = 10
    turb_naca0012_sst_sust.test_vals = [-9.963808, -11.675704, -5.093478, 1.000889, 0.019126, -1.603990]
    turb_naca0012_sst_sust.timeout   = 3200
    test_list.append(turb_naca0012_sst_sust)

    # NACA0012 (standard SST-1994, SUSTAINING with SST_SUST_TKE_AMB and SST_SUST_OMEGA_AMB)
    turb_naca0012_sst_1994_sust_amb           = TestCase('turb_naca0012_sst_1994_sust_amb')
    turb_naca0012_sst_1994_sust_amb.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_1994_sust_amb.cfg_file  = "turb_NACA0012_sst_1994_sust_amb.cfg"
    turb_naca0012_sst_1994_sust_amb.test_iter = 10
    turb_naca0012_sst_1994_sust_amb.test_vals = [-7.627288, -9.766345, -2.145272, 1.006340, 0.019291, -1.512015]
    turb_naca0012_sst_1994_sust_amb.timeout   = 3200
    test_list.append(turb_naca0012_sst_1994_sust_amb)

    # Same, with the airfoil moving in still air (zero free-stream velocity)
    turb_naca0012_sst_1994_sust_amb_still           = TestCase('turb_naca0012_sst_1994_sust_amb_still')
    turb_naca0012_sst_1994_sust_amb_still.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_1994_sust_amb_still.cfg_file  = "turb_NACA0012_sst_1994_sust_amb_still.cfg"
    turb_naca0012_sst_1994_sust_amb_still.test_iter = 10
    turb_naca0012_sst_1994_sust_amb_still.test_vals = [-4.835445, -11.984477, 1.468774, 4.089807, 1.456687, -10.037732]
    turb_naca0012_sst_1994_sust_amb_still.timeout   = 3200
    test_list.append(turb_naca0012_sst_1994_sust_amb_still)

    # NACA0012 (SST, 2003m, Vorticity)
    turb_naca0012_sst_2003_Vm           = TestCase('turb_naca0012_sst_2003_Vm')
    turb_naca0012_sst_2003_Vm.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_2003_Vm.cfg_file  = "turb_NACA0012_sst_2003-Vm.cfg"
    turb_naca0012_sst_2003_Vm.test_iter = 10
    turb_naca0012_sst_2003_Vm.test_vals = [-10.076544, -3.586031, 1.059474, 0.019231, -3.088893]
    turb_naca0012_sst_2003_Vm.timeout   = 3200
    test_list.append(turb_naca0012_sst_2003_Vm)

    # NACA0012 (SST, 1994m Kato-Launder)
    turb_naca0012_sst_1994_KLm           = TestCase('turb_naca0012_sst_1994_KLm')
    turb_naca0012_sst_1994_KLm.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_1994_KLm.cfg_file  = "turb_NACA0012_sst_1994-KLm.cfg"
    turb_naca0012_sst_1994_KLm.test_iter = 10
    turb_naca0012_sst_1994_KLm.test_vals = [-10.196762, -3.596952, 1.061057, 0.019163, -3.186595]
    turb_naca0012_sst_1994_KLm.timeout   = 3200
    test_list.append(turb_naca0012_sst_1994_KLm)

    # NACA0012 (SST, fixed values for turbulence quantities)
    turb_naca0012_sst_fixedvalues           = TestCase('turb_naca0012_sst_fixedvalues')
    turb_naca0012_sst_fixedvalues.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_fixedvalues.cfg_file  = "turb_NACA0012_sst_fixedvalues.cfg"
    turb_naca0012_sst_fixedvalues.test_iter = 10
    turb_naca0012_sst_fixedvalues.test_vals = [-10.440029, 0.774146, 1.022363, 0.040546, -3.736439]
    turb_naca0012_sst_fixedvalues.timeout   = 3200
    test_list.append(turb_naca0012_sst_fixedvalues)

    # NACA0012 (SST, explicit Euler for flow and turbulence equations)
    turb_naca0012_sst_expliciteuler           = TestCase('turb_naca0012_sst_expliciteuler')
    turb_naca0012_sst_expliciteuler.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_expliciteuler.cfg_file  = "turb_NACA0012_sst_expliciteuler.cfg"
    turb_naca0012_sst_expliciteuler.test_iter = 10
    turb_naca0012_sst_expliciteuler.test_vals = [-3.408465, -3.157224, 3.743383, 1.124790, 0.501715, -16.000000]
    turb_naca0012_sst_expliciteuler.timeout   = 3200
    test_list.append(turb_naca0012_sst_expliciteuler)

    # PROPELLER
    propeller           = TestCase('propeller')
    propeller.cfg_dir   = "rans/propeller"
    propeller.cfg_file  = "propeller.cfg"
    propeller.test_iter = 10
    propeller.test_vals = [-3.389724, -8.410479, 0.000048, 0.056344]
    propeller.timeout   = 3200
    test_list.append(propeller)

    # S809 wind turbine airfoil, transitional SA+LM
    trans_s809           = TestCase('trans_s809')
    trans_s809.cfg_dir   = "rans/s809"
    trans_s809.cfg_file  = "trans_s809.cfg"
    trans_s809.test_iter = 10
    trans_s809.test_vals = [-3.007261, -0.710066, -0.498310, 2.462017]
    test_list.append(trans_s809)

    # Actuator disk BEM method for propeller
    actuatordisk_bem = TestCase('actuatordisk_bem')
    actuatordisk_bem.cfg_dir = "rans/actuatordisk_bem"
    actuatordisk_bem.cfg_file = "actuatordisk_bem.cfg"
    actuatordisk_bem.test_iter = 15
    actuatordisk_bem.test_vals = [-5.389310, -8.599885, 0.001362, -0.376530]
    actuatordisk_bem.timeout = 3200
    actuatordisk_bem.tol = 0.001
    test_list.append(actuatordisk_bem)

    #######################################
    ### Axisymmetric Compressible RANS  ###
    #######################################

    # Axisymmetric air nozzle (transonic) restart
    axi_rans_air_nozzle_restart           = TestCase('axi_rans_air_nozzle_restart')
    axi_rans_air_nozzle_restart.cfg_dir   = "axisymmetric_rans/air_nozzle"
    axi_rans_air_nozzle_restart.cfg_file  = "air_nozzle_restart.cfg"
    axi_rans_air_nozzle_restart.test_iter = 10
    axi_rans_air_nozzle_restart.test_vals = [-5.126496, 0.450311, -1.628542, 2.883478, 0.000000]
    axi_rans_air_nozzle_restart.tol       = 0.0001
    test_list.append(axi_rans_air_nozzle_restart)

    # Riemann DENSITY_VELOCITY inlet with SST: k of the node in the energy of the boundary state
    axi_rans_air_nozzle_density_velocity = TestCase('axi_rans_air_nozzle_density_velocity')
    axi_rans_air_nozzle_density_velocity.cfg_dir = "axisymmetric_rans/air_nozzle"
    axi_rans_air_nozzle_density_velocity.cfg_file = "air_nozzle_density_velocity.cfg"
    axi_rans_air_nozzle_density_velocity.test_iter = 10
    axi_rans_air_nozzle_density_velocity.test_vals = [702.550000, -1.879323, 4.022709, 0.513957, 4.415534]
    test_list.append(axi_rans_air_nozzle_density_velocity)

    #################################
    ## Compressible RANS Restart  ###
    #################################

    # NACA0012 SST Multigrid restart
    turb_naca0012_sst_restart_mg           = TestCase('turb_naca0012_sst_restart_mg')
    turb_naca0012_sst_restart_mg.cfg_dir   = "rans/naca0012"
    turb_naca0012_sst_restart_mg.cfg_file  = "turb_NACA0012_sst_multigrid_restart.cfg"
    turb_naca0012_sst_restart_mg.test_iter = 20
    turb_naca0012_sst_restart_mg.ntest_vals = 5
    turb_naca0012_sst_restart_mg.test_vals = [-3.692691, -5.056997, 0.830506, -0.008795, 0.078084]
    turb_naca0012_sst_restart_mg.timeout   = 3200
    turb_naca0012_sst_restart_mg.tol       = 0.000001
    test_list.append(turb_naca0012_sst_restart_mg)

    # VKI turbine cascade, SA restart
    turb_vki           = TestCase('turb_vki')
    turb_vki.cfg_dir   = "rans/vki_turbine"
    turb_vki.cfg_file  = "turb_vki.cfg"
    turb_vki.test_iter = 10
    turb_vki.test_vals = [-4.819007, -4.577637, -4.771246, -3.795405]
    test_list.append(turb_vki)

    # ONERA M6 steady optimization case, SA restart
    opt_steady_oneram6           = TestCase('opt_steady_oneram6')
    opt_steady_oneram6.cfg_dir   = "optimization_rans/steady_oneram6"
    opt_steady_oneram6.cfg_file  = "turb_ONERAM6.cfg"
    opt_steady_oneram6.test_iter = 10
    opt_steady_oneram6.test_vals = [-2.652592, -0.142505, -0.229377, 2.829826]
    test_list.append(opt_steady_oneram6)

    #############################
    ### Incompressible Euler  ###
    #############################

    # NACA0012 Hydrofoil
    inc_euler_naca0012           = TestCase('inc_euler_naca0012')
    inc_euler_naca0012.cfg_dir   = "incomp_euler/naca0012"
    inc_euler_naca0012.cfg_file  = "incomp_NACA0012.cfg"
    inc_euler_naca0012.test_iter = 20
    inc_euler_naca0012.test_vals = [-6.920909, -6.189139, 0.531865, 0.008472]
    test_list.append(inc_euler_naca0012)

    # NACA0012 Hydrofoil, LD2 (primitive gradient in INC_EULER)
    inc_euler_naca0012_ld2           = TestCase('inc_euler_naca0012_ld2')
    inc_euler_naca0012_ld2.cfg_dir   = "incomp_euler/naca0012"
    inc_euler_naca0012_ld2.cfg_file  = "incomp_NACA0012_LD2.cfg"
    inc_euler_naca0012_ld2.test_iter = 20
    inc_euler_naca0012_ld2.test_vals = [-3.880652, -3.450770, 0.542790, 0.042518]
    test_list.append(inc_euler_naca0012_ld2)

    # NACA0012 Hydrofoil
    inc_euler_naca0012_pb = TestCase('inc_euler_naca0012_pb')
    inc_euler_naca0012_pb.cfg_dir = "incomp_euler/naca0012"
    inc_euler_naca0012_pb.cfg_file = "incomp_pb_NACA0012.cfg"
    inc_euler_naca0012_pb.test_iter = 20
    inc_euler_naca0012_pb.test_vals = [-4.454834, -4.784269, 0.427449, 0.012084]
    test_list.append(inc_euler_naca0012_pb)

    # NACA0012 Hydrofoil, pressure-based with SIMPLEC
    inc_euler_naca0012_pb_simplec = TestCase('inc_euler_naca0012_pb_simplec')
    inc_euler_naca0012_pb_simplec.cfg_dir = "incomp_euler/naca0012"
    inc_euler_naca0012_pb_simplec.cfg_file = "incomp_pb_NACA0012_simplec.cfg"
    inc_euler_naca0012_pb_simplec.test_iter = 20
    inc_euler_naca0012_pb_simplec.test_vals = [-4.400610, -4.580884, 0.480955, 0.021030]
    test_list.append(inc_euler_naca0012_pb_simplec)

    # C-D nozzle with pressure inlet and mass flow outlet
    inc_nozzle           = TestCase('inc_nozzle')
    inc_nozzle.cfg_dir   = "incomp_euler/nozzle"
    inc_nozzle.cfg_file  = "inv_nozzle.cfg"
    inc_nozzle.test_iter = 20
    inc_nozzle.test_vals = [-6.357399, -5.618580, 0.004548, 0.126243]
    test_list.append(inc_nozzle)

    # Laminar wall mounted cylinder, Euler walls, cylinder wall diagonally split
    inc_cylinder_split = TestCase('inc_cylinder_split')
    inc_cylinder_split.cfg_dir = "incomp_navierstokes/cylinder_split"
    inc_cylinder_split.cfg_file = "cylinder_split.cfg"
    inc_cylinder_split.test_iter = 10
    inc_cylinder_split.test_vals = [-10.207060, -11.197502, -11.296847, 10.000000]
    test_list.append(inc_cylinder_split)

    #############################
    ### Incompressible N-S    ###
    #############################

    # Laminar cylinder
    inc_lam_cylinder          = TestCase('inc_lam_cylinder')
    inc_lam_cylinder.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_lam_cylinder.cfg_file  = "incomp_cylinder.cfg"
    inc_lam_cylinder.test_iter = 10
    inc_lam_cylinder.test_vals = [-4.816099, -5.029676, -0.000155, 3.113777]
    test_list.append(inc_lam_cylinder)

    # Laminar cylinder, pressure-based
    inc_lam_cylinder_pb = TestCase('inc_lam_cylinder_pb')
    inc_lam_cylinder_pb.cfg_dir = "incomp_navierstokes/cylinder"
    inc_lam_cylinder_pb.cfg_file = "incomp_pb_cylinder.cfg"
    inc_lam_cylinder_pb.test_iter = 10
    inc_lam_cylinder_pb.test_vals = [-3.486601, -3.776871, 0.012481, 6.205488]
    test_list.append(inc_lam_cylinder_pb)

    # Laminar heated cylinder with polynomial fluid model, pressure-based, coupled energy
    # equation and variable density. Convergence is genuine but slow (needs ~40k iterations
    # for rms[h] to reach a low residual); this only checks a short trajectory guard, matching
    # the pattern used for other hard-to-converge cases in this suite.
    inc_poly_cylinder_pb = TestCase('inc_poly_cylinder_pb')
    inc_poly_cylinder_pb.cfg_dir = "incomp_navierstokes/cylinder"
    inc_poly_cylinder_pb.cfg_file = "pb_poly_cylinder.cfg"
    inc_poly_cylinder_pb.test_iter = 20
    inc_poly_cylinder_pb.test_vals = [-9.820675, -3.000423, 0.002745, 1.778349, -172.280000]
    test_list.append(inc_poly_cylinder_pb)

    # Unsteady heated cylinder with a polynomial fluid model, pressure-based with SIMPLEC
    inc_poly_cylinder_pb_unsteady = TestCase('inc_poly_cylinder_pb_unsteady')
    inc_poly_cylinder_pb_unsteady.cfg_dir = "incomp_navierstokes/cylinder"
    inc_poly_cylinder_pb_unsteady.cfg_file = "pb_poly_cylinder_unsteady.cfg"
    inc_poly_cylinder_pb_unsteady.test_iter = 1
    inc_poly_cylinder_pb_unsteady.test_vals = [-6.211300, -0.188735, 50.390122, -3363.100000]
    inc_poly_cylinder_pb_unsteady.unsteady = True
    test_list.append(inc_poly_cylinder_pb_unsteady)

    # Laminar sphere, Re=1. Last column: Cd=24/Re
    inc_lam_sphere          = TestCase('inc_lam_sphere')
    inc_lam_sphere.cfg_dir   = "incomp_navierstokes/sphere"
    inc_lam_sphere.cfg_file  = "sphere.cfg"
    inc_lam_sphere.test_iter = 5
    inc_lam_sphere.test_vals = [-7.599894, -8.023032, -8.135446, -8.783366, 0.121003, 25.782689, -1.574791]
    test_list.append(inc_lam_sphere)

    # Laminar sphere, Re=1, pressure-based. Only 3D pressure-based case in the regression suite.
    inc_lam_sphere_pb = TestCase('inc_lam_sphere_pb')
    inc_lam_sphere_pb.cfg_dir = "incomp_navierstokes/sphere"
    inc_lam_sphere_pb.cfg_file = "pb_sphere.cfg"
    inc_lam_sphere_pb.test_iter = 9
    inc_lam_sphere_pb.test_vals = [-6.104968, -2.307896, -2.481829, -2.570422, 0.189097, 170.764256, -6.848045]
    test_list.append(inc_lam_sphere_pb)

    # Laminar sphere, Re=1, pressure-based, automatic relaxation factors. The only case
    # in the suite that exercises USE_AUTOMATIC_RELAXATION_FACTORS, and 3D since the alpha_p
    # bug this guards against is invisible in 2D (it sums the wrong set of Jacobian diagonals).
    inc_lam_sphere_pb_urf = TestCase('inc_lam_sphere_pb_urf')
    inc_lam_sphere_pb_urf.cfg_dir = "incomp_navierstokes/sphere"
    inc_lam_sphere_pb_urf.cfg_file = "pb_sphere_urf.cfg"
    inc_lam_sphere_pb_urf.test_iter = 9
    inc_lam_sphere_pb_urf.test_vals = [-4.745234, -2.241022, -2.374688, -1.689495, 0.216842, 206.109402, -6.281761]
    test_list.append(inc_lam_sphere_pb_urf)

    # Buoyancy-driven cavity
    inc_buoyancy          = TestCase('inc_buoyancy')
    inc_buoyancy.cfg_dir   = "incomp_navierstokes/buoyancy_cavity"
    inc_buoyancy.cfg_file  = "lam_buoyancy_cavity.cfg"
    inc_buoyancy.test_iter = 20
    inc_buoyancy.test_vals = [-3.857928, -3.067457, 1.332558, -17.660000]
    test_list.append(inc_buoyancy)

    # Natural convection in a heated square cavity, Boussinesq
    inc_lam_boussinesq_cavity           = TestCase('inc_lam_boussinesq_cavity')
    inc_lam_boussinesq_cavity.cfg_dir   = "incomp_navierstokes/boussinesq_cavity"
    inc_lam_boussinesq_cavity.cfg_file  = "lam_boussinesq_cavity.cfg"
    inc_lam_boussinesq_cavity.test_iter = 20
    inc_lam_boussinesq_cavity.test_vals = [-3.889242, -4.664787, -4.877220, -0.266032, -139.140000]
    test_list.append(inc_lam_boussinesq_cavity)

    # Laminar heated cylinder with polynomial fluid model
    inc_poly_cylinder          = TestCase('inc_poly_cylinder')
    inc_poly_cylinder.cfg_dir   = "incomp_navierstokes/cylinder"
    inc_poly_cylinder.cfg_file  = "poly_cylinder.cfg"
    inc_poly_cylinder.test_iter = 20
    inc_poly_cylinder.test_vals = [-2.486196, 0.003099, 1.742808, -176.350000]
    test_list.append(inc_poly_cylinder)

    # X-coarse laminar bend as a mixed element CGNS test
    inc_lam_bend            = TestCase('inc_lam_bend')
    inc_lam_bend.cfg_dir    = "incomp_navierstokes/bend"
    inc_lam_bend.cfg_file   = "lam_bend.cfg"
    inc_lam_bend.test_iter = 10
    inc_lam_bend.test_vals = [-3.585943, -3.096592, -0.022111, 1.064110]
    test_list.append(inc_lam_bend)

    # X-coarse laminar bend as a mixed element CGNS test, pressure-based
    inc_lam_bend_pb = TestCase('inc_lam_bend_pb')
    inc_lam_bend_pb.cfg_dir = "incomp_navierstokes/bend"
    inc_lam_bend_pb.cfg_file = "pb_lam_bend.cfg"
    inc_lam_bend_pb.test_iter = 10
    inc_lam_bend_pb.test_vals = [-4.137886, -3.477106, -0.014099, 0.306589]
    test_list.append(inc_lam_bend_pb)

    # X-coarse laminar bend, pressure-based, outlet backflow prevention from a reversed initial velocity (backflow at iteration 0 only)
    inc_lam_bend_pb_backflow = TestCase('inc_lam_bend_pb_backflow')
    inc_lam_bend_pb_backflow.cfg_dir = "incomp_navierstokes/bend"
    inc_lam_bend_pb_backflow.cfg_file = "pb_lam_bend_backflow.cfg"
    inc_lam_bend_pb_backflow.test_iter = 10
    inc_lam_bend_pb_backflow.test_vals = [-4.764021, -3.428984, -0.000491, 0.116720]
    test_list.append(inc_lam_bend_pb_backflow)

    # X-coarse laminar bend, pressure-based, variable density with a heated inlet
    inc_lam_bend_pb_heated = TestCase('inc_lam_bend_pb_heated')
    inc_lam_bend_pb_heated.cfg_dir = "incomp_navierstokes/bend"
    inc_lam_bend_pb_heated.cfg_file = "pb_lam_bend_heated.cfg"
    inc_lam_bend_pb_heated.test_iter = 10
    inc_lam_bend_pb_heated.test_vals = [-3.938675, -3.367579, 4.059184, 400.000000, 400.000000]
    test_list.append(inc_lam_bend_pb_heated)

    # 3D laminar channnel with 1 cell in flow direction, streamwise periodic
    sp_pipeSlice_3d_dp_hf_tp           = TestCase('sp_pipeSlice_3d_dp_hf_tp')
    sp_pipeSlice_3d_dp_hf_tp.cfg_dir   = "incomp_navierstokes/streamwise_periodic/pipeSlice_3d"
    sp_pipeSlice_3d_dp_hf_tp.cfg_file  = "sp_pipeSlice_3d_dp_hf_tp.cfg"
    sp_pipeSlice_3d_dp_hf_tp.test_iter = 10
    sp_pipeSlice_3d_dp_hf_tp.test_vals = [-13.241752, -13.260502, -10.953562, -0.000025]
    test_list.append(sp_pipeSlice_3d_dp_hf_tp)

    # Same with the energy equation, periodic temperature and an integrated wall heat
    sp_pipeSlice_3d_dp_ihf_tp = TestCase('sp_pipeSlice_3d_dp_ihf_tp')
    sp_pipeSlice_3d_dp_ihf_tp.cfg_dir = "incomp_navierstokes/streamwise_periodic/pipeSlice_3d"
    sp_pipeSlice_3d_dp_ihf_tp.cfg_file = "sp_pipeSlice_3d_dp_ihf_tp.cfg"
    sp_pipeSlice_3d_dp_ihf_tp.test_iter = 10
    sp_pipeSlice_3d_dp_ihf_tp.test_vals = [-12.253831, -5.369585, -0.000025, -0.015700]
    sp_pipeSlice_3d_dp_ihf_tp.test_vals_aarch64 = [-12.253845, -5.369585, -0.000025, -0.015700]
    test_list.append(sp_pipeSlice_3d_dp_ihf_tp)

    # 2D pin array with heat transfer BC on pin surfaces
    inc_heatTransfer_BC           = TestCase('inc_heatTransfer_BC')
    inc_heatTransfer_BC.cfg_dir   = "incomp_navierstokes/streamwise_periodic/chtPinArray_2d"
    inc_heatTransfer_BC.cfg_file  = "BC_HeatTransfer.cfg"
    inc_heatTransfer_BC.test_iter = 50
    inc_heatTransfer_BC.test_vals = [-8.904266, -7.745636, -8.064003, -1.079197, -1671.000000]
    test_list.append(inc_heatTransfer_BC)

    ############################
    ### Incompressible RANS  ###
    ############################

    # NACA0012
    inc_turb_naca0012           = TestCase('inc_turb_naca0012')
    inc_turb_naca0012.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012.cfg_file  = "naca0012.cfg"
    inc_turb_naca0012.test_iter = 20
    inc_turb_naca0012.test_vals = [-4.758064, -10.974498, -0.000005, -0.028653, 3, -5.740545, 2, -5.036110]
    test_list.append(inc_turb_naca0012)

    # Swirling jet on a one-cell wedge, rotational periodicity (Morse 1980)
    inc_turb_morse_swirl_jet           = TestCase('inc_turb_morse_swirl_jet')
    inc_turb_morse_swirl_jet.cfg_dir   = "incomp_rans/morse_swirl_jet"
    inc_turb_morse_swirl_jet.cfg_file  = "morse_sa.cfg"
    inc_turb_morse_swirl_jet.test_iter = 10
    inc_turb_morse_swirl_jet.test_vals = [-10.569500, -8.370534, -9.323232, 12.000000, -4.041427, 71.328000]
    test_list.append(inc_turb_morse_swirl_jet)

    # NACA0012, SST_SUST
    inc_turb_naca0012_sst_sust           = TestCase('inc_turb_naca0012_sst_sust')
    inc_turb_naca0012_sst_sust.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012_sst_sust.cfg_file  = "naca0012_SST_SUST.cfg"
    inc_turb_naca0012_sst_sust.test_iter = 20
    inc_turb_naca0012_sst_sust.test_vals = [-7.169837, 0.332730, -0.000001, 0.312131]
    test_list.append(inc_turb_naca0012_sst_sust)

    # NACA0012, standard SST-2003 with the free-stream values of the NASA TMR (TMR_FREESTREAM) at the far field
    inc_turb_naca0012_sst_tmr           = TestCase('inc_turb_naca0012_sst_tmr')
    inc_turb_naca0012_sst_tmr.cfg_dir   = "incomp_rans/naca0012"
    inc_turb_naca0012_sst_tmr.cfg_file  = "naca0012_SST_tmr.cfg"
    inc_turb_naca0012_sst_tmr.test_iter = 20
    inc_turb_naca0012_sst_tmr.test_vals = [-9.614408, 2.468492, 1.134854, 0.309836]
    test_list.append(inc_turb_naca0012_sst_tmr)

    # Flat plate, pressure-based
    inc_flatplate_pb = TestCase('inc_flatplate_pb')
    inc_flatplate_pb.cfg_dir = "incomp_rans/rough_flatplate"
    inc_flatplate_pb.cfg_file = "pb_rough_flatplate_incomp.cfg"
    inc_flatplate_pb.test_iter = 10
    inc_flatplate_pb.test_vals = [-4.361778, -10.676227, 0.000009, 0.104135]
    test_list.append(inc_flatplate_pb)

    # Rough flat plate, Incompressible SA
    inc_rough_flatplate_sa = TestCase('inc_rough_flatplate_sa')
    inc_rough_flatplate_sa.cfg_dir = "incomp_rans/rough_flatplate"
    inc_rough_flatplate_sa.cfg_file = "rough_flatplate_incomp.cfg"
    inc_rough_flatplate_sa.test_iter = 10
    inc_rough_flatplate_sa.test_vals = [-5.014706, -10.766531, 0.000041, 0.031877]
    test_list.append(inc_rough_flatplate_sa)

    # Ahmed body, Incompressible SA
    inc_turb_ahmed           = TestCase('inc_turb_ahmed')
    inc_turb_ahmed.cfg_dir   = "incomp_rans/AhmedBody"
    inc_turb_ahmed.cfg_file  = "turb_ahmed.cfg"
    inc_turb_ahmed.test_iter = 10
    inc_turb_ahmed.test_vals = [-5.270893, -4.969861, -4.976071]
    test_list.append(inc_turb_ahmed)

    ####################
    ### DG-FEM Euler ###
    ####################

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
    test_list.append(fem_ns_sphere_ader)

    # Unsteady cylinder
    fem_ns_unsteady_cylinder           = TestCase('fem_ns_unsteady_cylinder')
    fem_ns_unsteady_cylinder.cfg_dir   = "hom_navierstokes/UnsteadyCylinder/nPoly4"
    fem_ns_unsteady_cylinder.cfg_file  = "fem_unst_cylinder.cfg"
    fem_ns_unsteady_cylinder.test_iter = 11
    fem_ns_unsteady_cylinder.test_vals = [-3.558582, -3.014464, -0.038927, 1.383983]
    fem_ns_unsteady_cylinder.unsteady  = True
    test_list.append(fem_ns_unsteady_cylinder)

    # Unsteady cylinder ADER
    fem_ns_unsteady_cylinder_ader           = TestCase('fem_ns_unsteady_cylinder_ader')
    fem_ns_unsteady_cylinder_ader.cfg_dir   = "hom_navierstokes/UnsteadyCylinder/nPoly4"
    fem_ns_unsteady_cylinder_ader.cfg_file  = "fem_unst_cylinder_ADER.cfg"
    fem_ns_unsteady_cylinder_ader.test_iter = 11
    fem_ns_unsteady_cylinder_ader.test_vals = [-35.000000, -35.000000, -0.041003, 1.391339]
    fem_ns_unsteady_cylinder_ader.unsteady  = True
    test_list.append(fem_ns_unsteady_cylinder_ader)

    ###########################
    ### Turbulence modeling ###
    ###########################

    # SA Baseline (Identical to RANS SA RAE2822)
    turbmod_sa_bsl_rae2822           = TestCase('turbmod_sa_bsl_rae2822')
    turbmod_sa_bsl_rae2822.cfg_dir   = "turbulence_models/sa/rae2822"
    turbmod_sa_bsl_rae2822.cfg_file  = "turb_SA_BSL_RAE2822.cfg"
    turbmod_sa_bsl_rae2822.test_iter = 20
    turbmod_sa_bsl_rae2822.test_vals = [-3.068842, -0.415298, -0.840074, -5.141509, 0.788351, 0.018106]
    test_list.append(turbmod_sa_bsl_rae2822)

    # SA Negative
    turbmod_sa_neg_rae2822           = TestCase('turbmod_sa_neg_rae2822')
    turbmod_sa_neg_rae2822.cfg_dir   = "turbulence_models/sa/rae2822"
    turbmod_sa_neg_rae2822.cfg_file  = "turb_SA_NEG_RAE2822.cfg"
    turbmod_sa_neg_rae2822.test_iter = 10
    turbmod_sa_neg_rae2822.test_vals = [1.264466, 1.058354, -2.482018, 1.336090, 0.490534, 0.000000]
    turbmod_sa_neg_rae2822.test_vals_aarch64 = [1.265240, 1.058548, -2.479331, 1.338435, 0.493347, 0.000000]
    test_list.append(turbmod_sa_neg_rae2822)

    # SA Compressibility Correction
    turbmod_sa_comp_rae2822           = TestCase('turbmod_sa_comp_rae2822')
    turbmod_sa_comp_rae2822.cfg_dir   = "turbulence_models/sa/rae2822"
    turbmod_sa_comp_rae2822.cfg_file  = "turb_SA_COMP_RAE2822.cfg"
    turbmod_sa_comp_rae2822.test_iter = 20
    turbmod_sa_comp_rae2822.test_vals = [-3.070090, -0.414279, -0.840371, -5.163873, 0.788933, 0.018084]
    test_list.append(turbmod_sa_comp_rae2822)

    # SA Edwards
    turbmod_sa_edw_rae2822           = TestCase('turbmod_sa_edw_rae2822')
    turbmod_sa_edw_rae2822.cfg_dir   = "turbulence_models/sa/rae2822"
    turbmod_sa_edw_rae2822.cfg_file  = "turb_SA_EDW_RAE2822.cfg"
    turbmod_sa_edw_rae2822.test_iter = 20
    turbmod_sa_edw_rae2822.test_vals = [-3.075318, -0.411488, -0.840851, -5.208157, 0.791708, 0.017838]
    test_list.append(turbmod_sa_edw_rae2822)

    # SA Compressibility and Edwards
    turbmod_sa_comp_edw_rae2822           = TestCase('turbmod_sa_comp_edw_rae2822')
    turbmod_sa_comp_edw_rae2822.cfg_dir   = "turbulence_models/sa/rae2822"
    turbmod_sa_comp_edw_rae2822.cfg_file  = "turb_SA_COMP_EDW_RAE2822.cfg"
    turbmod_sa_comp_edw_rae2822.test_iter = 20
    turbmod_sa_comp_edw_rae2822.test_vals = [-3.077723, -0.343751, -0.816962, -5.286757, 0.808919, 0.019776]
    test_list.append(turbmod_sa_comp_edw_rae2822)

    # SA QCR
    turbmod_sa_qcr_rae2822           = TestCase('turbmod_sa_qcr_rae2822')
    turbmod_sa_qcr_rae2822.cfg_dir   = "turbulence_models/sa/rae2822"
    turbmod_sa_qcr_rae2822.cfg_file  = "turb_SA_QCR_RAE2822.cfg"
    turbmod_sa_qcr_rae2822.test_iter = 20
    turbmod_sa_qcr_rae2822.test_vals = [-3.028360, -0.416750, -0.799663, -5.079830, 0.761991, 0.017018]
    test_list.append(turbmod_sa_qcr_rae2822)

    ############################
    ###      Transition      ###
    ############################

    # Schubauer-Klebanoff Natural Transition Case
    schubauer_klebanoff_transition              = TestCase('Schubauer_Klebanoff')
    schubauer_klebanoff_transition.cfg_dir      = "transition/Schubauer_Klebanoff"
    schubauer_klebanoff_transition.cfg_file     = "transitional_BC_model_ConfigFile.cfg"
    schubauer_klebanoff_transition.test_iter    = 10
    schubauer_klebanoff_transition.test_vals    = [-8.215651, -14.269060, 0.000048, 0.007983]
    test_list.append(schubauer_klebanoff_transition)

    # LM flat plate, 2nd-order dual-time restart from two time-step restart files (n and n-1 time levels of LM)
    lm_flatplate_dualtime_restart           = TestCase('lm_flatplate_dualtime_restart')
    lm_flatplate_dualtime_restart.cfg_dir   = "transition/flatplate_LM_dualtime"
    lm_flatplate_dualtime_restart.cfg_file  = "lm_flatplate_restart.cfg"
    lm_flatplate_dualtime_restart.test_iter = 10
    lm_flatplate_dualtime_restart.test_vals = [-5.098610, -1.783239, 1.740708, -0.703709, 0.965388, 0.001977]
    lm_flatplate_dualtime_restart.unsteady  = True
    test_list.append(lm_flatplate_dualtime_restart)

    # E387 Airfoil BC Transition
    trans_e387           = TestCase('trans_e387')
    trans_e387.cfg_dir   = "transition/E387_Airfoil"
    trans_e387.cfg_file  = "transitional_BC_model_ConfigFile.cfg"
    trans_e387.test_iter = 10
    trans_e387.test_vals = [-5.269946, -5.031903, -4.971656]
    test_list.append(trans_e387)

    # T3A Flat Plate BC Transition
    trans_t3a           = TestCase('trans_t3a')
    trans_t3a.cfg_dir   = "transition/T3A_FlatPlate"
    trans_t3a.cfg_file  = "transitional_BC_model_ConfigFile.cfg"
    trans_t3a.test_iter = 10
    trans_t3a.test_vals = [-7.803110, -5.708177, -7.478341]
    test_list.append(trans_t3a)

    #####################################
    ### Cont. adj. compressible Euler ###
    #####################################

    # Inviscid NACA0012
    contadj_naca0012           = TestCase('contadj_naca0012')
    contadj_naca0012.cfg_dir   = "cont_adj_euler/naca0012"
    contadj_naca0012.cfg_file  = "inv_NACA0012.cfg"
    contadj_naca0012.test_iter = 5
    contadj_naca0012.test_vals = [-9.547544, -15.069350, -0.726250, 0.020280]
    contadj_naca0012.test_vals_aarch64 = [-9.547556, -15.069331, -0.726250, 0.020280]
    test_list.append(contadj_naca0012)

    # Inviscid ONERA M6
    contadj_oneram6           = TestCase('contadj_oneram6')
    contadj_oneram6.cfg_dir   = "cont_adj_euler/oneram6"
    contadj_oneram6.cfg_file  = "inv_ONERAM6.cfg"
    contadj_oneram6.test_iter = 10
    contadj_oneram6.test_vals = [-12.085026, -12.651321, -1.086100, 0.007556]
    test_list.append(contadj_oneram6)

    # Inviscid WEDGE: tests averaged outflow total pressure adjoint
    contadj_wedge             = TestCase('contadj_wedge')
    contadj_wedge.cfg_dir   = "cont_adj_euler/wedge"
    contadj_wedge.cfg_file  = "inv_wedge_ROE.cfg"
    contadj_wedge.test_iter = 10
    contadj_wedge.test_vals = [2.872065, -2.756214, 1010800.000000, 0.000000]
    test_list.append(contadj_wedge)

    # Inviscid fixed CL NACA0012
    contadj_fixed_CL_naca0012           = TestCase('contadj_fixedcl_naca0012')
    contadj_fixed_CL_naca0012.cfg_dir   = "fixed_cl/naca0012"
    contadj_fixed_CL_naca0012.cfg_file  = "inv_NACA0012_ContAdj.cfg"
    contadj_fixed_CL_naca0012.test_iter = 100
    contadj_fixed_CL_naca0012.test_vals = [1.408757, -4.010761, 0.005926, 0.004032]
    test_list.append(contadj_fixed_CL_naca0012)

    ###################################
    ### Cont. adj. compressible N-S ###
    ###################################

    # Adjoint laminar cylinder
    contadj_ns_cylinder           = TestCase('contadj_ns_cylinder')
    contadj_ns_cylinder.cfg_dir   = "cont_adj_navierstokes/cylinder"
    contadj_ns_cylinder.cfg_file  = "lam_cylinder.cfg"
    contadj_ns_cylinder.test_iter = 20
    contadj_ns_cylinder.test_vals = [-3.626865, -9.079504, 2.056700, -0.000000]
    contadj_ns_cylinder.test_vals_aarch64 = [-3.626887, -9.079543, 2.056700, -0.000000]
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
    contadj_rans_rae2822           = TestCase('contadj_rans_rae822')
    contadj_rans_rae2822.cfg_dir   = "cont_adj_rans/rae2822"
    contadj_rans_rae2822.cfg_file  = "turb_SA_RAE2822.cfg"
    contadj_rans_rae2822.test_iter = 20
    contadj_rans_rae2822.test_vals = [-5.399270, -10.904277, -0.212470, 0.005448]
    test_list.append(contadj_rans_rae2822)

    # Adjoint turbulent ONERA M6
    contadj_rans_oneram6           = TestCase('contadj_rans_oneram6')
    contadj_rans_oneram6.cfg_dir   = "cont_adj_rans/oneram6"
    contadj_rans_oneram6.cfg_file  = "turb_ONERAM6.cfg"
    contadj_rans_oneram6.test_iter = 10
    contadj_rans_oneram6.test_vals = [-1.690402, -2.788303, 2342.7, 0.004398]
    test_list.append(contadj_rans_oneram6)

    #############################
    ### Compressibele RANS UQ ###
    #############################

    # NACA0012 1c
    turb_naca0012_1c           = TestCase('turb_naca0012_1c')
    turb_naca0012_1c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_1c.cfg_file  = "turb_NACA0012_uq_1c.cfg"
    turb_naca0012_1c.test_iter = 10
    turb_naca0012_1c.test_vals = [-4.965424, 1.346117, 0.672687, 0.011931]
    turb_naca0012_1c.test_vals_aarch64 = [-4.963128, 1.346526, 0.674921, 0.012494]
    test_list.append(turb_naca0012_1c)

    # NACA0012 2c
    turb_naca0012_2c           = TestCase('turb_naca0012_2c')
    turb_naca0012_2c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_2c.cfg_file  = "turb_NACA0012_uq_2c.cfg"
    turb_naca0012_2c.test_iter = 10
    turb_naca0012_2c.test_vals = [-5.482676, 1.262851, 0.535634, -0.021752]
    turb_naca0012_2c.test_vals_aarch64 = [-5.482684, 1.262852, 0.535407, -0.021823]
    test_list.append(turb_naca0012_2c)

    # NACA0012 3c
    turb_naca0012_3c           = TestCase('turb_naca0012_3c')
    turb_naca0012_3c.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_3c.cfg_file  = "turb_NACA0012_uq_3c.cfg"
    turb_naca0012_3c.test_iter = 10
    turb_naca0012_3c.test_vals = [-5.583621, 1.229520, 0.465410, -0.035039]
    test_list.append(turb_naca0012_3c)

    # NACA0012 p1c1
    turb_naca0012_p1c1           = TestCase('turb_naca0012_p1c1')
    turb_naca0012_p1c1.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_p1c1.cfg_file  = "turb_NACA0012_uq_p1c1.cfg"
    turb_naca0012_p1c1.test_iter = 10
    turb_naca0012_p1c1.test_vals = [-5.164519, 1.279293, 0.810485, 0.048509]
    turb_naca0012_p1c1.test_vals_aarch64 = [-5.122100, 1.284478, 0.608744, -0.008593]
    test_list.append(turb_naca0012_p1c1)

    # NACA0012 p1c2
    turb_naca0012_p1c2           = TestCase('turb_naca0012_p1c2')
    turb_naca0012_p1c2.cfg_dir   = "rans_uq/naca0012"
    turb_naca0012_p1c2.cfg_file  = "turb_NACA0012_uq_p1c2.cfg"
    turb_naca0012_p1c2.test_iter = 10
    turb_naca0012_p1c2.test_vals = [-5.553255, 1.234324, 0.608768, -0.007437]
    turb_naca0012_p1c2.test_vals_aarch64 = [-5.553290, 1.234387, 0.609104, -0.007154]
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
    harmonic_balance_restart.test_vals = [-1.394572, 1.126219, 0.985798, 4.105452, 0.005689]
    test_list.append(harmonic_balance_restart)

    # Turbulent pitching NACA 64a010 airfoil
    hb_rans_preconditioning           = TestCase('hb_rans_preconditioning')
    hb_rans_preconditioning.cfg_dir   = "harmonic_balance/hb_rans_preconditioning"
    hb_rans_preconditioning.cfg_file  = "davis.cfg"
    hb_rans_preconditioning.test_iter = 25
    hb_rans_preconditioning.tol       = 0.00001
    hb_rans_preconditioning.test_vals = [-1.905712, 0.481923, 0.598419, 3.604667, -5.946193]
    test_list.append(hb_rans_preconditioning)

    ######################################
    ### Moving Wall                    ###
    ######################################

    # Rotating NACA 0012
    rot_naca0012           = TestCase('rot_naca0012')
    rot_naca0012.cfg_dir   = "rotating/naca0012"
    rot_naca0012.cfg_file  = "rot_NACA0012.cfg"
    rot_naca0012.test_iter = 25
    rot_naca0012.test_vals = [-0.028751, 0.058727, 2.000000, -1.147537]
    test_list.append(rot_naca0012)

    # Rotating NACA 0012 (optimization Euler setup)
    opt_rotating_naca0012           = TestCase('opt_rotating_naca0012')
    opt_rotating_naca0012.cfg_dir   = "optimization_euler/rotating_naca0012"
    opt_rotating_naca0012.cfg_file  = "rotating_NACA0012.cfg"
    opt_rotating_naca0012.test_iter = 10
    opt_rotating_naca0012.test_vals = [-1.302394, 1.254292, 1.077773, 4.206787]
    test_list.append(opt_rotating_naca0012)

    # Lid-driven cavity
    cavity           = TestCase('cavity')
    cavity.cfg_dir   = "moving_wall/cavity"
    cavity.cfg_file  = "lam_cavity.cfg"
    cavity.test_iter = 25
    cavity.test_vals = [-7.787750, -2.325135, 0.011131, 0.008863]
    test_list.append(cavity)

    # Spinning cylinder
    spinning_cylinder           = TestCase('spinning_cylinder')
    spinning_cylinder.cfg_dir   = "moving_wall/spinning_cylinder"
    spinning_cylinder.cfg_file  = "spinning_cylinder.cfg"
    spinning_cylinder.test_iter = 25
    spinning_cylinder.test_vals = [-7.470248, -2.006548, 2.223534, 1.840154]
    spinning_cylinder.test_vals_aarch64 = [-7.471082, -2.006884, 2.185048, 1.848830]
    test_list.append(spinning_cylinder)

    ######################################
    ### Unsteady                       ###
    ######################################

    # Full-MG startup with mesh deformation, before promotion to the fine grid
    fullmg_deform = TestCase('fullmg_deform')
    fullmg_deform.cfg_dir = "output_writers"
    fullmg_deform.cfg_file = "fullmg_deform.cfg"
    fullmg_deform.unsteady = True
    fullmg_deform.test_iter = 1
    # The coarse CFL identifies the active flow level even when partitioning changes the agglomerated grid.
    fullmg_deform.test_vals = [0.078125, 3.8907e-3, 3.9054e-3, 43, -6.192908]
    fullmg_deform.tol = [1e-5, 1e-7, 1e-7, 0, 1e-4]
    test_list.append(fullmg_deform)

    # Square cylinder
    square_cylinder           = TestCase('square_cylinder')
    square_cylinder.cfg_dir   = "unsteady/square_cylinder"
    square_cylinder.cfg_file  = "turb_square.cfg"
    square_cylinder.test_iter = 3
    square_cylinder.test_vals = [-1.175953, 0.062131, 1.399400, 2.220360, 1.399348, 2.218598, 0.000000]
    square_cylinder.unsteady  = True
    test_list.append(square_cylinder)

    # Square cylinder on a moving grid with zero speed, must give the same values as square_cylinder
    square_cylinder_zero_motion           = TestCase('square_cylinder_zero_motion')
    square_cylinder_zero_motion.cfg_dir   = "unsteady/square_cylinder"
    square_cylinder_zero_motion.cfg_file  = "turb_square_zero_motion.cfg"
    square_cylinder_zero_motion.test_iter = 3
    square_cylinder_zero_motion.test_vals = [-1.175953, 0.062131, 1.399400, 2.220360, 1.399348, 2.218598, 0.000000]
    square_cylinder_zero_motion.unsteady  = True
    test_list.append(square_cylinder_zero_motion)

    # Aeroacoustics postprocessing of a converged square-cylinder pressure history
    aeroacoustics_square_cylinder = TestCase('aeroacoustics_square_cylinder')
    aeroacoustics_square_cylinder.cfg_dir = "unsteady/square_cylinder"
    aeroacoustics_square_cylinder.cfg_file = "aeroacoustics.cfg"
    aeroacoustics_square_cylinder.test_iter = 0
    aeroacoustics_square_cylinder.test_vals = [103.1512634765, 1.9531250000]
    aeroacoustics_square_cylinder.command = TestCase.Command(
        exec = "python", param = "run_aeroacoustics.py"
    )
    aeroacoustics_square_cylinder.timeout = 60
    aeroacoustics_square_cylinder.tol = 1e-6
    test_list.append(aeroacoustics_square_cylinder)

    # Time series of PARAVIEW_HDF, continued on another number of ranks and compared with .vtu files, then restarted
    # twice with other fields, which renames the master file to flow_before_4.vtkhdf and flow_before_4_1.vtkhdf.
    # Columns: time steps, last iteration, last time, compared fields, differences,
    #          time steps and differences of flow_before_4, time steps of flow_before_4_1, of the new series, differences
    paraview_hdf = TestCase('paraview_hdf')
    paraview_hdf.cfg_dir = "unsteady/paraview_hdf"
    paraview_hdf.cfg_file = "paraview_hdf.cfg"
    paraview_hdf.test_iter = 0
    paraview_hdf.test_vals = [5, 8, 0.0008, 12, 0, 2, 0, 0, 3, 0]
    paraview_hdf.command = TestCase.Command(
        exec = "python", param = "run_paraview_hdf.py"
    )
    paraview_hdf.timeout = 300
    paraview_hdf.tol = 1e-8
    test_list.append(paraview_hdf)

    # Gust
    sine_gust           = TestCase('sine_gust')
    sine_gust.cfg_dir   = "gust"
    sine_gust.cfg_file  = "inv_gust_NACA0012.cfg"
    sine_gust.test_iter = 5
    sine_gust.test_vals = [-1.977498, 3.481833, -0.013388, -0.003910]
    sine_gust.unsteady  = True
    test_list.append(sine_gust)

    # Delayed Detached Eddy Simulation
    ddes_flatplate        = TestCase('ddes_flatplate')
    ddes_flatplate.cfg_dir   = "ddes/flatplate"
    ddes_flatplate.cfg_file  = "ddes_flatplate.cfg"
    ddes_flatplate.test_iter = 10
    ddes_flatplate.test_vals = [-2.714713, -5.938404, -0.214960, 0.023758, 0.000000]
    ddes_flatplate.unsteady  = True
    test_list.append(ddes_flatplate)

    # Hybrid RANS/LES models on the ONERA M6 wing, restarting from a RANS solution
    ddes_oneram6_vals = {"sst_ddes": [-2.221793, -0.757244, 2.506727, 0.261418, 0.022680],
                         "sst_iddes": [-2.226164, 3.063400, 2.594574, 0.261433, 0.022683],
                         "sst_siddes": [-2.226164, 3.063400, 2.594625, 0.261418, 0.022680],
                         "sst_eddes": [-2.221792, 0.258725, 2.506711, 0.261418, 0.022680],
                         "sa_eddes": [-3.510007, -3.683557, 0.266420, 0.023471]}
    for model, vals in ddes_oneram6_vals.items():
        ddes_oneram6 = TestCase('ddes_oneram6_' + model)
        ddes_oneram6.cfg_dir = "ddes/oneram6"
        ddes_oneram6.cfg_file = "ddes_oneram6_" + model + ".cfg"
        ddes_oneram6.test_iter = 5
        ddes_oneram6.test_vals = vals
        ddes_oneram6.unsteady = True
        test_list.append(ddes_oneram6)

    # Stochastic BackScatter (SBS) model
    sbs_backward_step = TestCase('sbs_backward_step')
    sbs_backward_step.cfg_dir = "backscatter/backward_step"
    sbs_backward_step.cfg_file = "backwardStep.cfg"
    sbs_backward_step.test_iter = 3
    sbs_backward_step.test_vals = [-6.352884, -3.465372, -5.507901, -3.906545, -9.506305, -6.365236, -6.331021, -6.331028]
    sbs_backward_step.unsteady = True
    sbs_backward_step.decompress = True
    sbs_backward_step.grid_file = "backward_step.su2"
    test_list.append(sbs_backward_step)

    # unsteady pitching NACA0015, SA
    unst_inc_turb_naca0015_sa           = TestCase('unst_inc_turb_naca0015_sa')
    unst_inc_turb_naca0015_sa.cfg_dir   = "unsteady/pitching_naca0015_rans_inc"
    unst_inc_turb_naca0015_sa.cfg_file  = "config_incomp_turb_sa.cfg"
    unst_inc_turb_naca0015_sa.test_iter = 1
    unst_inc_turb_naca0015_sa.test_vals = [-3.002783, -6.875096, 1.487783, 0.421690]
    unst_inc_turb_naca0015_sa.unsteady  = True
    test_list.append(unst_inc_turb_naca0015_sa)

    # Flat plate
    flatplate_unsteady           = TestCase('flatplate_unsteady')
    flatplate_unsteady.cfg_dir   = "navierstokes/flatplate"
    flatplate_unsteady.cfg_file  = "lam_flatplate_unst.cfg"
    flatplate_unsteady.test_iter = 3
    flatplate_unsteady.test_vals = [0.000008, -8.875128, -8.250204, -6.305788, -5.469452, -3.398230, 0.002075, -0.325535]
    flatplate_unsteady.unsteady  = True
    test_list.append(flatplate_unsteady)

    # Taylor-Green vortex, KEEP with Ducros sensor (3D, periodic, explicit RK4)
    tgv_keep           = TestCase('tgv_keep')
    tgv_keep.cfg_dir   = "navierstokes/taylor_green"
    tgv_keep.cfg_file  = "tgv_keep.cfg"
    tgv_keep.test_iter = 19
    tgv_keep.test_vals = [-4.333836, -2.434941, -2.434941, -2.317327, -1.732066]
    tgv_keep.unsteady  = True
    test_list.append(tgv_keep)

    # Taylor-Green vortex, LD2 (3D, periodic, explicit RK4)
    tgv_ld2           = TestCase('tgv_ld2')
    tgv_ld2.cfg_dir   = "navierstokes/taylor_green"
    tgv_ld2.cfg_file  = "tgv_ld2.cfg"
    tgv_ld2.test_iter = 19
    tgv_ld2.test_vals = [-4.548555, -2.430787, -2.429877, -2.281349, -2.333425]
    tgv_ld2.unsteady  = True
    test_list.append(tgv_ld2)

    # Supersonic wedge, KEEP with Ducros-switched Roe dissipation (shock-capturing path)
    wedge_keep           = TestCase('wedge_keep')
    wedge_keep.cfg_dir   = "euler/wedge"
    wedge_keep.cfg_file  = "inv_wedge_KEEP.cfg"
    wedge_keep.test_iter = 20
    wedge_keep.test_vals = [-1.149110, 4.559322, -0.206643, 0.036376]
    test_list.append(wedge_keep)
    # Restart of the running averages: reference run of 20 time steps, compared with restart_avg_restart
    restart_avg_full           = TestCase('restart_avg_full')
    restart_avg_full.cfg_dir   = "navierstokes/restart_averages"
    restart_avg_full.cfg_file  = "lam_channel_avg_full.cfg"
    restart_avg_full.test_iter = 19
    restart_avg_full.test_vals = [-7.741941, -8.748607, -7.320126, -7.139971]
    restart_avg_full.unsteady  = True
    test_list.append(restart_avg_full)

    # Restart of the running averages: first 10 time steps, writes the averages file
    restart_avg_first           = TestCase('restart_avg_first')
    restart_avg_first.cfg_dir   = "navierstokes/restart_averages"
    restart_avg_first.cfg_file  = "lam_channel_avg_first.cfg"
    restart_avg_first.test_iter = 9
    restart_avg_first.test_vals = [-7.659297, -8.439091, -7.240887, -7.057268]
    restart_avg_first.unsteady  = True
    test_list.append(restart_avg_first)

    # unsteady pitching NACA64A010, Euler (optimization setup)
    opt_pitching_naca64a010_euler           = TestCase('opt_pitching_naca64a010_euler')
    opt_pitching_naca64a010_euler.cfg_dir   = "optimization_euler/pitching_naca64a010"
    opt_pitching_naca64a010_euler.cfg_file  = "pitching_NACA64A010.cfg"
    opt_pitching_naca64a010_euler.test_iter = 2
    opt_pitching_naca64a010_euler.test_vals = [-1.710811, 0.581398, 0.721351, 3.702430]
    opt_pitching_naca64a010_euler.unsteady  = True
    test_list.append(opt_pitching_naca64a010_euler)

    # unsteady pitching NACA64A010, RANS SA (optimization setup)
    opt_pitching_naca64a010_rans            = TestCase('opt_pitching_naca64a010_rans')
    opt_pitching_naca64a010_rans.cfg_dir    = "optimization_rans/pitching_naca64a010"
    opt_pitching_naca64a010_rans.cfg_file   = "turb_NACA64A010.cfg"
    opt_pitching_naca64a010_rans.test_iter  = 1
    opt_pitching_naca64a010_rans.inner_iter = 10
    opt_pitching_naca64a010_rans.test_vals  = [-2.225711, 0.312584, 0.299176, 3.296698]
    opt_pitching_naca64a010_rans.unsteady   = True
    test_list.append(opt_pitching_naca64a010_rans)

    # unsteady pitching ONERA M6, Euler (optimization setup)
    opt_pitching_oneram6_euler            = TestCase('opt_pitching_oneram6_euler')
    opt_pitching_oneram6_euler.cfg_dir    = "optimization_euler/pitching_oneram6"
    opt_pitching_oneram6_euler.cfg_file   = "pitching_ONERAM6.cfg"
    opt_pitching_oneram6_euler.test_iter  = 1
    opt_pitching_oneram6_euler.inner_iter = 10
    opt_pitching_oneram6_euler.test_vals  = [-2.569927, 0.053626, -0.354287, 2.959364]
    opt_pitching_oneram6_euler.unsteady   = True
    test_list.append(opt_pitching_oneram6_euler)

    # unsteady pitching ONERA M6, RANS SA (optimization setup)
    opt_pitching_oneram6_rans            = TestCase('opt_pitching_oneram6_rans')
    opt_pitching_oneram6_rans.cfg_dir    = "optimization_rans/pitching_oneram6"
    opt_pitching_oneram6_rans.cfg_file   = "turb_ONERAM6.cfg"
    opt_pitching_oneram6_rans.test_iter  = 1
    opt_pitching_oneram6_rans.inner_iter = 10
    opt_pitching_oneram6_rans.test_vals  = [-2.491900, -0.016083, -0.337970, 3.049613]
    opt_pitching_oneram6_rans.unsteady   = True
    test_list.append(opt_pitching_oneram6_rans)

    ######################################
    ### NICFD                          ###
    ######################################

    # Rarefaction shock wave edge_VW
    edge_VW           = TestCase('edge_VW')
    edge_VW.cfg_dir   = "nicf/edge"
    edge_VW.cfg_file  = "edge_VW.cfg"
    edge_VW.test_iter = 20
    edge_VW.test_vals = [-4.477869, 1.723443, -0.000009, 0.000000]
    test_list.append(edge_VW)

    # Rarefaction shock wave edge_PPR
    edge_PPR           = TestCase('edge_PPR')
    edge_PPR.cfg_dir   = "nicf/edge"
    edge_PPR.cfg_file  = "edge_PPR.cfg"
    edge_PPR.test_iter = 20
    edge_PPR.test_vals = [-8.389774, -2.231606, -0.000034, 0.000000]
    test_list.append(edge_PPR)

    # Rarefaction Q1D nozzle, include CoolProp fluid model
    coolprop_fluidModel           = TestCase('coolprop_fluidModel')
    coolprop_fluidModel.cfg_dir   = "nicf/coolprop"
    coolprop_fluidModel.cfg_file  = "fluidModel.cfg"
    coolprop_fluidModel.test_iter = 5
    coolprop_fluidModel.test_vals = [-4.666868, -0.172864, 4.492817, 0.000000, 0.000000]
    coolprop_fluidModel.enabled_on_cpu_arch = ["x86_64"]
    test_list.append(coolprop_fluidModel)

    # Rarefaction Q1D nozzle, include CoolProp transport model
    coolprop_transportModel           = TestCase('coolprop_transportModel')
    coolprop_transportModel.cfg_dir   = "nicf/coolprop"
    coolprop_transportModel.cfg_file  = "transportModel.cfg"
    coolprop_transportModel.test_iter = 5
    coolprop_transportModel.test_vals = [-4.667851, -0.172865, 4.687645, 0.000000, 0.000000]
    coolprop_transportModel.enabled_on_cpu_arch = ["x86_64"]
    test_list.append(coolprop_transportModel)

    # Rarefaction Q1D nozzle, include data-driven fluid model
    datadriven_fluidModel           = TestCase('datadriven_fluidModel')
    datadriven_fluidModel.cfg_dir   = "nicf/datadriven"
    datadriven_fluidModel.cfg_file  = "datadriven_nozzle.cfg"
    datadriven_fluidModel.test_iter = 50
    datadriven_fluidModel.test_vals = [-5.772093, -2.793938, -3.757973, -0.619358, -1.476308, 1.691742]
    test_list.append(datadriven_fluidModel)

    ######################################
    ### Turbomachinery                 ###
    ######################################

    # Aachen Turbine restart
    Aachen_3D_restart = TestCase('aachen_turbine_restart')
    Aachen_3D_restart.cfg_dir = "turbomachinery/Aachen_turbine"
    Aachen_3D_restart.cfg_file = "aachen_3D_MP_restart.cfg"
    Aachen_3D_restart.test_iter = 5
    Aachen_3D_restart.tol = 0.00001
    Aachen_3D_restart.test_vals = [-7.701436, -8.211570, -6.015989, -6.472152, -5.131510, -4.610465, -5.550716, -4.627290, -3.805240, -5.255076, -4.759345, -3.608954, -2.229492, -1.897102, -0.565037]
    test_list.append(Aachen_3D_restart)

    # Jones APU Turbocharger restart
    Jones_tc_restart           = TestCase('jones_turbocharger_restart')
    Jones_tc_restart.cfg_dir   = "turbomachinery/APU_turbocharger"
    Jones_tc_restart.cfg_file  = "Jones_restart.cfg"
    Jones_tc_restart.test_iter = 5
    Jones_tc_restart.test_vals = [-0.151378, -0.171619, -8.195262, -2.499033, -7.362835, -1.883797, 73291.000000, 73291.000000, 0.020062, 82.380000]
    # The second BGS residual is near the numerical floor and varies between builds.
    Jones_tc_restart.tol = [1e-5, 5e-4] + [1e-5] * 8
    test_list.append(Jones_tc_restart)

    # 2D axial stage
    axial_stage2D           = TestCase('axial_stage2D')
    axial_stage2D.cfg_dir   = "turbomachinery/axial_stage_2D"
    axial_stage2D.cfg_file  = "Axial_stage2D.cfg"
    axial_stage2D.test_iter = 20
    axial_stage2D.test_vals = [1.166012, 1.598547, -2.928567, 2.573647, -2.527331, 3.016254, 106370.000000, 106370.000000, 5.726800, 64.384000]
    test_list.append(axial_stage2D)

    # 2D transonic stator restart
    transonic_stator_restart           = TestCase('transonic_stator_restart')
    transonic_stator_restart.cfg_dir   = "turbomachinery/transonic_stator_2D"
    transonic_stator_restart.cfg_file  = "transonic_stator_restart.cfg"
    transonic_stator_restart.test_iter = 20
    transonic_stator_restart.test_vals = [-4.361988, -2.478653, -2.080473, 1.732234, -1.467441, 3.229155, -471620.000000, 94.838000, -0.064875, 1184.300000, 592.290000, 592.010000, 2753800.000000, 1386900.000000, 1366900.000000]
    test_list.append(transonic_stator_restart)

    # Multiple turbomachinery interface restart
    multi_interface                    = TestCase('multi_interface')
    multi_interface.cfg_dir            = "turbomachinery/multi_interface"
    multi_interface.cfg_file           = "multi_interface_rst.cfg"
    multi_interface.test_iter          = 5
    multi_interface.test_vals = [-8.634558, -8.895554, -9.348754]
    test_list.append(multi_interface)

    ######################################
    ### Sliding Mesh                   ###
    ######################################

    # Uniform flow
    uniform_flow         = TestCase('uniform_flow')
    uniform_flow.cfg_dir   = "sliding_interface/uniform_flow"
    uniform_flow.cfg_file  = "uniform_NN.cfg"
    uniform_flow.test_iter = 5
    uniform_flow.test_vals = [5.000000, 0.000000, -0.193989, -10.624451]
    uniform_flow.unsteady  = True
    uniform_flow.multizone = True
    test_list.append(uniform_flow)

    # Channel_2D, native SU2 binary mesh format (.su2b)
    # channel_2D_WA.cfg loads channel_2D_su2bin.su2b directly, so SU2_DEF must
    # first convert channel_2D.su2 (3 zones) into that binary mesh.
    channel_2D_su2bin_convert = TestCase('channel_2D_su2bin_convert')
    channel_2D_su2bin_convert.cfg_dir = "sliding_interface/channel_2D"
    channel_2D_su2bin_convert.cfg_file = "mesh_su2_to_su2bin.cfg"
    channel_2D_su2bin_convert.command = TestCase.Command("mpirun -n 2", "SU2_DEF")
    test_list.append(channel_2D_su2bin_convert)

    channel_2D           = TestCase('channel_2D')
    channel_2D.cfg_dir   = "sliding_interface/channel_2D"
    channel_2D.cfg_file  = "channel_2D_WA.cfg"
    channel_2D.test_iter = 2
    channel_2D.test_vals = [2.000000, 0.000000, 0.399141, 0.350260, 0.405570]
    channel_2D.timeout   = 100
    channel_2D.unsteady  = True
    channel_2D.multizone = True
    test_list.append(channel_2D)

    # Channel_3D
    channel_3D           = TestCase('channel_3D')
    channel_3D.cfg_dir   = "sliding_interface/channel_3D"
    channel_3D.cfg_file  = "channel_3D_WA.cfg"
    channel_3D.test_iter = 2
    channel_3D.test_vals = [2.000000, 0.000000, 0.632779, 0.522735, 0.423274]
    channel_3D.test_vals_aarch64 = [2.000000, 0.000000, 0.632793, 0.522796, 0.423478]
    channel_3D.unsteady  = True
    channel_3D.multizone = True
    test_list.append(channel_3D)

    # Quadrilateral and triangular faces on a non-matching 3D sliding interface, rotating second zone
    quad_interface           = TestCase('quad_interface')
    quad_interface.cfg_dir   = "sliding_interface/quad_interface"
    quad_interface.cfg_file  = "quad_interface_WA.cfg"
    quad_interface.test_iter = 19
    quad_interface.test_vals = [19.000000, -2.143636, -1.141644]
    quad_interface.multizone = True
    test_list.append(quad_interface)

    # Pipe
    pipe           = TestCase('pipe')
    pipe.cfg_dir   = "sliding_interface/pipe"
    pipe.cfg_file  = "pipe_NN.cfg"
    pipe.test_iter = 2
    pipe.test_vals = [0.024970, 0.452312, 0.562852, 0.974613, 1.031075]
    pipe.unsteady  = True
    pipe.multizone = True
    test_list.append(pipe)

    # Rotating cylinders
    rotating_cylinders           = TestCase('rotating_cylinders')
    rotating_cylinders.cfg_dir   = "sliding_interface/rotating_cylinders"
    rotating_cylinders.cfg_file  = "rot_cylinders_WA.cfg"
    rotating_cylinders.test_iter = 3
    rotating_cylinders.test_vals = [3.000000, 0.000000, 0.686417, 1.152593, 1.145900]
    rotating_cylinders.unsteady  = True
    rotating_cylinders.multizone  = True
    test_list.append(rotating_cylinders)

    # Supersonic vortex shedding
    supersonic_vortex_shedding           = TestCase('supersonic_vortex_shedding')
    supersonic_vortex_shedding.cfg_dir   = "sliding_interface/supersonic_vortex_shedding"
    supersonic_vortex_shedding.cfg_file  = "sup_vor_shed_WA.cfg"
    supersonic_vortex_shedding.test_iter = 5
    supersonic_vortex_shedding.test_vals = [5.000000, 0.000000, 1.128138, 1.064262]
    supersonic_vortex_shedding.unsteady  = True
    supersonic_vortex_shedding.multizone  = True
    test_list.append(supersonic_vortex_shedding)

    # Bars_SST_2D
    bars_SST_2D           = TestCase('bars_SST_2D')
    bars_SST_2D.cfg_dir   = "sliding_interface/bars_SST_2D"
    bars_SST_2D.cfg_file  = "bars.cfg"
    bars_SST_2D.test_iter = 13
    bars_SST_2D.test_vals = [13.000000, -0.464365, -1.525530]
    bars_SST_2D.multizone = True
    test_list.append(bars_SST_2D)

    # Sliding mesh with incompressible flows (steady)
    slinc_steady           = TestCase('slinc_steady')
    slinc_steady.cfg_dir   = "sliding_interface/incompressible_steady"
    slinc_steady.cfg_file  = "config.cfg"
    slinc_steady.test_iter = 19
    slinc_steady.test_vals = [19.000000, -1.203020, -1.169538]
    slinc_steady.timeout   = 100
    slinc_steady.tol       = 0.00002
    slinc_steady.multizone = True
    test_list.append(slinc_steady)

    # Sliding mesh with incompressible flows (unsteady)
    # slinc_unsteady           = TestCase('slinc_unsteady')
    # slinc_unsteady.cfg_dir   = "sliding_interface/incompressible_unsteady"
    # slinc_unsteady.cfg_file  = "config.cfg"
    # slinc_unsteady.test_iter = 19
    # slinc_unsteady.test_vals = [-3.513701,1.931626,0.000000,0.000000] #last 4 columns
    # slinc_unsteady.command   = TestCase.Command(exec = "SU2_CFD")
    # slinc_unsteady.timeout   = 100
    # slinc_unsteady.unsteady  = True
    # test_list.append(slinc_unsteady)

    ##########################
    ### FEA - FSI          ###
    ##########################

    # Static beam, 3d
    statbeam3d           = TestCase('statbeam3d')
    statbeam3d.cfg_dir   = "fea_fsi/StatBeam_3d"
    statbeam3d.cfg_file  = "configBeam_3d.cfg"
    statbeam3d.test_iter = 0
    statbeam3d.test_vals = [-6.020105, -5.749794, -5.931330, 110190.000000]
    statbeam3d.test_vals_aarch64 = [-6.065548, -5.772263, -5.885933, 110190.000000]
    test_list.append(statbeam3d)

    # Static beam, 3d with coupled temperature
    thermal_beam_3d = TestCase('thermal_beam_3d')
    thermal_beam_3d.cfg_dir = "fea_fsi/ThermalBeam_3d"
    thermal_beam_3d.cfg_file = "configBeam_3d.cfg"
    thermal_beam_3d.test_iter = 4
    thermal_beam_3d.test_vals = [-8.101468, -7.745325, -7.818908, -13.978110, 216.000000, -4.008646, 39.000000, -4.072613, 136760.000000, 75.000000]
    thermal_beam_3d.test_vals_aarch64 = [-8.097646, -7.749945, -7.829316, -13.978110, 216.000000, -4.014528, 39.000000, -4.072614, 136760.000000, 75.000000]
    test_list.append(thermal_beam_3d)

    # Static beam, 3d with coupled temperature, nonlinear elasticity
    thermal_beam_nl_3d = TestCase('thermal_beam_nl_3d')
    thermal_beam_nl_3d.cfg_dir = "fea_fsi/ThermalBeam_3d"
    thermal_beam_nl_3d.cfg_file = "configBeamNonlinear_3d.cfg"
    thermal_beam_nl_3d.test_iter = 8
    thermal_beam_nl_3d.test_vals = [-7.564308, -2.992893, -12.242503, -14.068322, 57.000000, -4.017669, 24.000000, -4.204804, 138710.000000, 75.233000]
    test_list.append(thermal_beam_nl_3d)

    # Rotating cylinder, 3d
    rotating_cylinder_fea           = TestCase('rotating_cylinder_fea')
    rotating_cylinder_fea.cfg_dir   = "fea_fsi/rotating_cylinder"
    rotating_cylinder_fea.cfg_file  = "config.cfg"
    rotating_cylinder_fea.test_iter = 0
    # For a thin disk with the inner and outer radius of this geometry, from
    # "Formulas for Stress, Strain, and Structural Matrices", 2nd Edition, figure 19-4,
    # the maximum stress is 165.6MPa, we get a von Mises stress very close to that.
    rotating_cylinder_fea.test_vals = [-6.760497, -6.689266, -6.739355, 37.000000, -8.178510, 165020000.000000]
    test_list.append(rotating_cylinder_fea)

    # 2D beam in plain strain with thermal expansion. This tests fixes to the 2D Von Mises stress calculation.
    linear_plane_strain = TestCase('linear_plane_strain')
    linear_plane_strain.cfg_dir = "fea_fsi/VonMissesVerif"
    linear_plane_strain.cfg_file = "linear_plane_strain_2d.cfg"
    linear_plane_strain.test_iter = 0
    linear_plane_strain.test_vals = [-6.246772, -6.060575, 0.000000, 120140.000000, 148.000000, -8.140997]
    linear_plane_strain.test_vals_aarch64 = [-6.660349, -6.392878, 0.000000, 120140.000000, 144.000000, -8.494484]
    test_list.append(linear_plane_strain)

    # 2D beam in plain stress with thermal expansion. This tests fixes to the 2D von Mises stress calculation,
    # and to the plane stress formulation with thermal expansion for nonlinear materials.
    nonlinear_plane_stress = TestCase('nonlinear_plane_stress')
    nonlinear_plane_stress.cfg_dir = "fea_fsi/VonMissesVerif"
    nonlinear_plane_stress.cfg_file = "nonlinear_plane_stress_2d.cfg"
    nonlinear_plane_stress.test_iter = 16
    nonlinear_plane_stress.test_vals = [-6.235980, -2.229690, -11.701484, 162480.000000, 30.000000, -4.152654]
    nonlinear_plane_stress.test_vals_aarch64 = [-6.231445, -2.228782, -11.699082, 162480.000000, 30.000000, -4.161126]
    nonlinear_plane_stress.tol = [2e-4, 2e-4, 2e-4, 1e-5, 1e-5, 4e-4]
    test_list.append(nonlinear_plane_stress)

    # Dynamic beam, 2d
    dynbeam2d           = TestCase('dynbeam2d')
    dynbeam2d.cfg_dir   = "fea_fsi/DynBeam_2d"
    dynbeam2d.cfg_file  = "configBeam_2d.cfg"
    dynbeam2d.test_iter = 6
    dynbeam2d.test_vals = [-3.240012, 2.895060, -0.353140, 76220]
    dynbeam2d.unsteady  = True
    test_list.append(dynbeam2d)

    # FSI, 2d
    fsi2d           = TestCase('fsi2d')
    fsi2d.cfg_dir   = "fea_fsi/WallChannel_2d"
    fsi2d.cfg_file  = "configFSI.cfg"
    fsi2d.test_iter = 4
    fsi2d.test_vals = [4.000000, 0.000000, -3.725519, -4.278760]
    fsi2d.command   = TestCase.Command(exec = "parallel_computation_fsi.py", param = "-f")
    fsi2d.multizone= True
    fsi2d.unsteady = True
    test_list.append(fsi2d)

    # Airfoil with a rotating leading edge (mesh solver), moment independent of the partition
    rotating_leading_edge           = TestCase('rotating_leading_edge')
    rotating_leading_edge.cfg_dir   = "fea_fsi/Airfoil_RBF"
    rotating_leading_edge.cfg_file  = "rotating_leading_edge.cfg"
    rotating_leading_edge.test_iter = 2
    rotating_leading_edge.test_vals = [-2.274572, 0.168149, 0.037163, 0.061351]
    rotating_leading_edge.unsteady  = True
    test_list.append(rotating_leading_edge)

    # Same airfoil with a plunging, translating and rotating leading edge that moves its motion origin
    plunging_leading_edge           = TestCase('plunging_leading_edge')
    plunging_leading_edge.cfg_dir   = "fea_fsi/Airfoil_RBF"
    plunging_leading_edge.cfg_file  = "plunging_leading_edge.cfg"
    plunging_leading_edge.test_iter = 2
    plunging_leading_edge.test_vals = [-2.253265, 0.153231, 0.038056, 0.061668]
    plunging_leading_edge.unsteady  = True
    test_list.append(plunging_leading_edge)

    # FSI, Dynamic, 2D, new mesh solver
    dyn_fsi           = TestCase('dyn_fsi')
    dyn_fsi.cfg_dir   = "fea_fsi/dyn_fsi"
    dyn_fsi.cfg_file  = "config.cfg"
    dyn_fsi.test_iter = 4
    dyn_fsi.test_vals = [-4.328805, -4.153009, 0.000000, 75.000000]
    dyn_fsi.multizone = True
    dyn_fsi.unsteady  = True
    test_list.append(dyn_fsi)

    # ###############################
    # ### Radiative Heat Transfer ###
    # ###############################

    # Radiative heat transfer
    p1rad           = TestCase('p1rad')
    p1rad.cfg_dir   = "radiation/p1model"
    p1rad.cfg_file  = "configp1.cfg"
    p1rad.test_iter = 50
    p1rad.test_vals = [-8.265508, -7.846956, -2.357344, 0.395906, -3322.100000, -1992.300000, -3170.900000, 1256.100000, -77.570000]
    test_list.append(p1rad)


    # #############################
    # ### Solid Heat Conduction ###
    # #############################

    # 2D pins, periodically connected
    solid_periodic_pins           = TestCase('solid_periodic_pins')
    solid_periodic_pins.cfg_dir   = "solid_heat_conduction/periodic_pins"
    solid_periodic_pins.cfg_file  = "configSolid.cfg"
    solid_periodic_pins.test_iter = 750
    solid_periodic_pins.test_vals = [-15.878924, -14.569206, 300.900000, 425.320000, 5.000000, -1.672674]
    test_list.append(solid_periodic_pins)

    # ###############################
    # ### Conjugate heat transfer ###
    # ###############################

    # CHT incompressible
    cht_incompressible           = TestCase('cht_incompressible')
    cht_incompressible.cfg_dir   = "coupled_cht/incomp_2d"
    cht_incompressible.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_incompressible.test_iter = 10
    cht_incompressible.test_vals = [-1.398702, -0.590490, -0.590490, -0.590490]
    cht_incompressible.multizone = True
    test_list.append(cht_incompressible)

    # CHT incompressible with P1 radiation in the fluid zone
    cht_incompressible_rad           = TestCase('cht_incompressible_rad')
    cht_incompressible_rad.cfg_dir   = "coupled_cht/incomp_2d"
    cht_incompressible_rad.cfg_file  = "cht_2d_3cylinders_rad.cfg"
    cht_incompressible_rad.test_iter = 10
    cht_incompressible_rad.test_vals = [-1.251284, -0.036740, -2038.200000, -1972.000000, -536.600000, -536.390000, -536.640000]
    cht_incompressible_rad.multizone = True
    test_list.append(cht_incompressible_rad)

    # CHT compressible
    cht_compressible           = TestCase('cht_compressible')
    cht_compressible.cfg_dir   = "coupled_cht/comp_2d"
    cht_compressible.cfg_file  = "cht_2d_3cylinders.cfg"
    cht_compressible.test_iter = 10
    cht_compressible.test_vals = [-4.256061, -0.532744, -0.532744, -0.532744]
    cht_compressible.multizone = True
    test_list.append(cht_compressible)

    # CHT compressible, averaged-temperature Robin coupling
    cht_compressible_avg_robin           = TestCase('cht_compressible_avg_robin')
    cht_compressible_avg_robin.cfg_dir   = "coupled_cht/comp_2d"
    cht_compressible_avg_robin.cfg_file  = "cht_2d_3cylinders_avg_robin.cfg"
    cht_compressible_avg_robin.test_iter = 10
    cht_compressible_avg_robin.test_vals = [-4.260672, -0.460829, -0.460829, -0.460829]
    cht_compressible_avg_robin.multizone = True
    test_list.append(cht_compressible_avg_robin)

    # 2D CHT case streamwise periodicity. Also test Multizone PerSurface screen output.
    sp_pinArray_cht_2d_dp_hf           = TestCase('sp_pinArray_cht_2d_dp_hf')
    sp_pinArray_cht_2d_dp_hf.cfg_dir   = "incomp_navierstokes/streamwise_periodic/chtPinArray_2d"
    sp_pinArray_cht_2d_dp_hf.cfg_file  = "configMaster.cfg"
    sp_pinArray_cht_2d_dp_hf.test_iter = 100
    sp_pinArray_cht_2d_dp_hf.test_vals = [0.691407, 2.834803, -1.205148, -0.677171, 208.023676, 350.080000, -0.000000, -0.677170, 0.677170]
    sp_pinArray_cht_2d_dp_hf.multizone = True
    test_list.append(sp_pinArray_cht_2d_dp_hf)

    # simple small 3D pin case massflow periodic with heatflux BC
    sp_pinArray_3d_cht_mf_hf_tp           = TestCase('sp_pinArray_3d_cht_mf_hf_tp')
    sp_pinArray_3d_cht_mf_hf_tp.cfg_dir   = "incomp_navierstokes/streamwise_periodic/chtPinArray_3d"
    sp_pinArray_3d_cht_mf_hf_tp.cfg_file  = "configMaster.cfg"
    sp_pinArray_3d_cht_mf_hf_tp.test_iter = 30
    sp_pinArray_3d_cht_mf_hf_tp.test_vals = [-1.116268, 3.008626, -0.634287, -0.009805, 104.600487, 410.310000, 0.000000]
    sp_pinArray_3d_cht_mf_hf_tp.multizone = True
    test_list.append(sp_pinArray_3d_cht_mf_hf_tp)


    ##########################
    ###   Python wrapper   ###
    ##########################

    # NACA0012
    pywrapper_naca0012           = TestCase('pywrapper_naca0012')
    pywrapper_naca0012.cfg_dir   = "euler/naca0012"
    pywrapper_naca0012.cfg_file  = "inv_NACA0012_Roe.cfg"
    pywrapper_naca0012.test_iter = 80
    pywrapper_naca0012.test_vals = [-5.701280, -5.186480, 0.334856, 0.023342]
    pywrapper_naca0012.command   = TestCase.Command("mpirun -np 2", "SU2_CFD.py", "--parallel -f")
    test_list.append(pywrapper_naca0012)

    # NACA0012 (SST, FUN3D results for finest grid: CL=1.0840, CD=0.01253)
    pywrapper_turb_naca0012_sst           = TestCase('pywrapper_turb_naca0012_sst')
    pywrapper_turb_naca0012_sst.cfg_dir   = "rans/naca0012"
    pywrapper_turb_naca0012_sst.cfg_file  = "turb_NACA0012_sst.cfg"
    pywrapper_turb_naca0012_sst.test_iter = 10
    pywrapper_turb_naca0012_sst.test_vals = [-5.949151, -10.294577, -3.763019, 1.069291, 0.015902, -3.459014, 0.000000]
    pywrapper_turb_naca0012_sst.command   = TestCase.Command("mpirun -np 2", "SU2_CFD.py", "--parallel -f")
    pywrapper_turb_naca0012_sst.timeout   = 3200
    test_list.append(pywrapper_turb_naca0012_sst)

    # Square cylinder
    pywrapper_square_cylinder           = TestCase('pywrapper_square_cylinder')
    pywrapper_square_cylinder.cfg_dir   = "unsteady/square_cylinder"
    pywrapper_square_cylinder.cfg_file  = "turb_square.cfg"
    pywrapper_square_cylinder.test_iter = 10
    pywrapper_square_cylinder.test_vals = [-1.178744, -0.349499, 1.401128, 2.358038, 1.401474, 2.301063, 0.000000]
    pywrapper_square_cylinder.command   = TestCase.Command("mpirun -np 2", "SU2_CFD.py", "--parallel -f")
    pywrapper_square_cylinder.unsteady  = True
    test_list.append(pywrapper_square_cylinder)

    # Aeroelastic
    pywrapper_aeroelastic         = TestCase('pywrapper_aeroelastic')
    pywrapper_aeroelastic.cfg_dir   = "aeroelastic"
    pywrapper_aeroelastic.cfg_file  = "aeroelastic_NACA64A010.cfg"
    pywrapper_aeroelastic.test_iter = 2
    pywrapper_aeroelastic.test_vals = [-1.876625, 4.021087, 0.083271, 0.026787, -0.001638, -0.000130, -0.973891]
    pywrapper_aeroelastic.command   = TestCase.Command("mpirun -np 2", "SU2_CFD.py", "--parallel -f")
    pywrapper_aeroelastic.unsteady  = True
    test_list.append(pywrapper_aeroelastic)

    # Custom FEA load
    pywrapper_custom_fea_load = TestCase('pywrapper_custom_fea_load')
    pywrapper_custom_fea_load.cfg_dir = "py_wrapper/custom_load_fea"
    pywrapper_custom_fea_load.cfg_file = "config.cfg"
    pywrapper_custom_fea_load.test_iter = 13
    pywrapper_custom_fea_load.test_vals = [-7.262040, -4.945686, -14.163208, 27.000000, -6.285429, 362.230000]
    pywrapper_custom_fea_load.test_vals_aarch64 = [-7.262040, -4.945686, -14.163208, 27.000000, -6.282845, 362.230000]
    pywrapper_custom_fea_load.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_custom_fea_load)

    # FSI, 2d
    pywrapper_fsi2d           = TestCase('pywrapper_fsi2d')
    pywrapper_fsi2d.cfg_dir   = "fea_fsi/WallChannel_2d"
    pywrapper_fsi2d.cfg_file  = "configFSI.cfg"
    pywrapper_fsi2d.test_iter = 4
    pywrapper_fsi2d.test_vals = [4.000000, 0.000000, -3.725519, -4.278760]
    pywrapper_fsi2d.command   = TestCase.Command("mpirun -np 2", "SU2_CFD.py", "--nZone 2 --fsi True --parallel -f")
    pywrapper_fsi2d.unsteady  = True
    pywrapper_fsi2d.multizone = True
    test_list.append(pywrapper_fsi2d)

    # Unsteady FSI with custom load
    pywrapper_unsteadyFSI = TestCase('pywrapper_unsteadyFSI')
    pywrapper_unsteadyFSI.cfg_dir = "py_wrapper/dyn_fsi"
    pywrapper_unsteadyFSI.cfg_file = "config.cfg"
    pywrapper_unsteadyFSI.test_iter = 4
    pywrapper_unsteadyFSI.test_vals = [0.000000, 30.000000, 5.000000, 47.000000, -1.756676, -2.828284, -7.625018, -6.863923, 0.000156]
    pywrapper_unsteadyFSI.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    pywrapper_unsteadyFSI.unsteady = True
    pywrapper_unsteadyFSI.multizone = True
    test_list.append(pywrapper_unsteadyFSI)

    # Unsteady CHT
    pywrapper_unsteadyCHT = TestCase('pywrapper_unsteadyCHT')
    pywrapper_unsteadyCHT.cfg_dir = "py_wrapper/flatPlate_unsteady_CHT"
    pywrapper_unsteadyCHT.cfg_file = "unsteady_CHT_FlatPlate_Conf.cfg"
    pywrapper_unsteadyCHT.test_iter = 5
    pywrapper_unsteadyCHT.test_vals = [-1.614169, 2.260204, -0.008141, 0.202010]
    pywrapper_unsteadyCHT.command = TestCase.Command("mpirun -np 2", "python", "launch_unsteady_CHT_FlatPlate.py --parallel -f")
    pywrapper_unsteadyCHT.unsteady = True
    test_list.append(pywrapper_unsteadyCHT)

    # Stop file with 2nd order dual time stepping
    pywrapper_stopFile = TestCase('pywrapper_stopFile')
    pywrapper_stopFile.cfg_dir = "py_wrapper/flatPlate_unsteady_CHT"
    pywrapper_stopFile.cfg_file = "unsteady_CHT_FlatPlate_Conf.cfg"
    pywrapper_stopFile.test_iter = 0
    pywrapper_stopFile.test_vals = []
    pywrapper_stopFile.command = TestCase.Command("mpirun -np 2", "python", "launch_stop_file.py --parallel -f")
    pywrapper_stopFile.unsteady = True
    test_list.append(pywrapper_stopFile)

    # SIGTERM on one rank with 2nd order dual time stepping
    pywrapper_stopSignal = TestCase('pywrapper_stopSignal')
    pywrapper_stopSignal.cfg_dir = "py_wrapper/flatPlate_unsteady_CHT"
    pywrapper_stopSignal.cfg_file = "unsteady_CHT_FlatPlate_Conf.cfg"
    pywrapper_stopSignal.test_iter = 0
    pywrapper_stopSignal.test_vals = []
    pywrapper_stopSignal.command = TestCase.Command("mpirun -np 2", "python", "launch_stop_file.py --parallel --signal -f")
    pywrapper_stopSignal.unsteady = True
    test_list.append(pywrapper_stopSignal)

    # Rigid motion
    pywrapper_rigidMotion = TestCase('pywrapper_rigidMotion')
    pywrapper_rigidMotion.cfg_dir = "py_wrapper/flatPlate_rigidMotion"
    pywrapper_rigidMotion.cfg_file = "flatPlate_rigidMotion_Conf.cfg"
    pywrapper_rigidMotion.test_iter = 5
    pywrapper_rigidMotion.test_vals = [-1.614166, 2.255134, 0.350196, 0.089496]
    pywrapper_rigidMotion.command = TestCase.Command("mpirun -np 2", "python", "launch_flatPlate_rigidMotion.py --parallel -f")
    pywrapper_rigidMotion.unsteady = True
    test_list.append(pywrapper_rigidMotion)

    # Deforming Bump in Channel
    pywrapper_deformingBump = TestCase('pywrapper_deformingBump')
    pywrapper_deformingBump.cfg_dir = "py_wrapper/deforming_bump_in_channel"
    pywrapper_deformingBump.cfg_file = "config.cfg"
    pywrapper_deformingBump.test_iter = 1
    pywrapper_deformingBump.test_vals = [0.500000, 0.000000, -2.556310, -1.270836, -2.351316, 2.905858, 9.953163, -0.946408]
    pywrapper_deformingBump.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    pywrapper_deformingBump.unsteady = True
    test_list.append(pywrapper_deformingBump)

    # custom source: buoyancy term
    pywrapper_buoyancy = TestCase('pywrapper_buoyancy')
    pywrapper_buoyancy.cfg_dir = "py_wrapper/custom_source_buoyancy"
    pywrapper_buoyancy.cfg_file = "lam_buoyancy_cavity.cfg"
    pywrapper_buoyancy.test_iter = 0
    pywrapper_buoyancy.test_vals = [-13.227985, -13.678479, -13.050758, -7.777151]
    pywrapper_buoyancy.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_buoyancy)

    # custom source: turbulent flamespeed closure (Zimont model) for PSI testcase
    pywrapper_zimont = TestCase('pywrapper_zimont')
    pywrapper_zimont.cfg_dir = "py_wrapper/turbulent_premixed_psi"
    pywrapper_zimont.cfg_file = "psi.cfg"
    pywrapper_zimont.test_iter = 0
    pywrapper_zimont.test_vals = [-3.415653, -2.228395, -3.102636, -3.133225, 0.481276, -4.244764]
    pywrapper_zimont.command = TestCase.Command("mpirun -np 2", "python", "run.py")
    test_list.append(pywrapper_zimont)


    # Heat solver unsteady with source
    pywrapper_Unst_Heat_Source = TestCase('pywrapper_Unst_Heat_Source')
    pywrapper_Unst_Heat_Source.cfg_dir = "py_wrapper/custom_heat_source"
    pywrapper_Unst_Heat_Source.cfg_file = "run.py"
    pywrapper_Unst_Heat_Source.test_iter = 10
    pywrapper_Unst_Heat_Source.unsteady = True
    pywrapper_Unst_Heat_Source.test_vals = [-5.235402, 300.010000, 300.000000]
    pywrapper_Unst_Heat_Source.command = TestCase.Command("mpirun -n 2", "python", "run.py")
    test_list.append(pywrapper_Unst_Heat_Source)

    # Heat solver steady with a volumetric source in an ellipsoid, analytic solution
    pywrapper_Steady_Heat_Source = TestCase('pywrapper_Steady_Heat_Source')
    pywrapper_Steady_Heat_Source.cfg_dir = "py_wrapper/custom_heat_source_steady"
    pywrapper_Steady_Heat_Source.cfg_file = "run.py"
    pywrapper_Steady_Heat_Source.test_iter = 15
    # Only the total heat flux is compared, the residual history of this small case depends on the partitioning.
    pywrapper_Steady_Heat_Source.test_vals = [-64.000000]
    pywrapper_Steady_Heat_Source.command = TestCase.Command("mpirun -n 2", "python", "run.py")
    test_list.append(pywrapper_Steady_Heat_Source)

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
    mms_fvm_inc_euler.test_vals = [-9.128735, -9.441757, 0.000000, 0.000000]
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

    #####################
    ## Species solver ###
    #####################

    # 2 species (1 eq) primitive venturi mixing using mixing model
    species2_primitiveVenturi_mixingmodel           = TestCase('species2_primitiveVenturi_mixingmodel')
    species2_primitiveVenturi_mixingmodel.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_mixingmodel.cfg_file  = "species2_primitiveVenturi_mixingmodel.cfg"
    species2_primitiveVenturi_mixingmodel.test_iter = 50
    species2_primitiveVenturi_mixingmodel.test_vals = [-5.738759, -4.570665, -4.673707, -5.802996, -0.067394, -5.584123, 5.000000, -1.373828, 5.000000, -4.868040, 5.000000, -1.462431, 0.000383, 0.000367, 0.000016, 0.000000]
    test_list.append(species2_primitiveVenturi_mixingmodel)

    # 2 species (1 eq) primitive venturi mixing using mixing model and bounded scalar transport
    species2_primitiveVenturi_mixingmodel_boundedscalar           = TestCase('species2_primitiveVenturi_mixingmodel_boundedscalar')
    species2_primitiveVenturi_mixingmodel_boundedscalar.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_mixingmodel_boundedscalar.cfg_file  = "species2_primitiveVenturi_mixingmodel_boundedscalar.cfg"
    species2_primitiveVenturi_mixingmodel_boundedscalar.test_iter = 50
    species2_primitiveVenturi_mixingmodel_boundedscalar.test_vals = [-5.695448, -4.517413, -4.620767, -5.802266, -0.112912, -5.707311, 5.000000, -1.430668, 5.000000, -4.921375, 5.000000, -1.772724, 0.000320, 0.000320, 0.000000, 0.000000]
    test_list.append(species2_primitiveVenturi_mixingmodel_boundedscalar)

    # Species edge limiting with variable density and bounded scalar transport, past LIMITER_ITER.
    species2_primitiveVenturi_muscl_edge = TestCase('species2_primitiveVenturi_muscl_edge')
    species2_primitiveVenturi_muscl_edge.cfg_dir = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_muscl_edge.cfg_file = "species2_primitiveVenturi_muscl_edge.cfg"
    species2_primitiveVenturi_muscl_edge.test_iter = 50
    species2_primitiveVenturi_muscl_edge.test_vals = [-5.715336, -4.528100, -4.638628, -5.822775, -0.073768, -5.656029, 5.000000, -1.423625, 5.000000, -4.984902, 5.000000, -1.790064, 0.000386, 0.000386, 0.000000, 0.000000]
    test_list.append(species2_primitiveVenturi_muscl_edge)

    # 2 species (1 eq) primitive venturi mixing using mixing model including viscosity, thermal conductivity and inlet markers for SA turbulence model
    species2_primitiveVenturi_mixingmodel_viscosity           = TestCase('species2_primitiveVenturi_mixingmodel_viscosity')
    species2_primitiveVenturi_mixingmodel_viscosity.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_mixingmodel_viscosity.cfg_file  = "species2_primitiveVenturi_mixingmodel_viscosity.cfg"
    species2_primitiveVenturi_mixingmodel_viscosity.test_iter = 50
    species2_primitiveVenturi_mixingmodel_viscosity.test_vals = [-5.243310, -3.635941, -3.892111, -7.558656, -5.131491, 5.000000, -1.668102, 5.000000, -3.474705, 5.000000, -2.085931, 2.494619, 0.985334, 0.599879, 0.909406]
    test_list.append(species2_primitiveVenturi_mixingmodel_viscosity)

    # 2 species (1 eq) primitive venturi mixing using mixing model including heat capacity and mass diffusivity
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2           = TestCase('species2_primitiveVenturi_mixingmodel_heatcapacity_H2.cfg')
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2.cfg_file  = "species2_primitiveVenturi_mixingmodel_heatcapacity_H2.cfg"
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2.test_iter = 50
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2.test_vals = [-5.925194, -4.651186, -4.625167, -6.641608, 2.127490, -5.518758, 30.000000, -7.183183, 12.000000, -8.000421, 8.000000, -8.790040, 2.100437, 1.000000, 0.600000, 0.500437]
    test_list.append(species2_primitiveVenturi_mixingmodel_heatcapacity_H2)

    # 2 species (1 eq) primitive venturi mixing using mixing model including heat capacity and mass diffusivity NonDimensional case,
    # with per-species temperature polynomials for viscosity and conductivity
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND           = TestCase('species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND.cfg')
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND.cfg_file  = "species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND.cfg"
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND.test_iter = 50
    species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND.test_vals = [-5.781270, -5.216187, -5.188754, -7.906119, 1.567986, -5.408960, 10.000000, -2.763321, 3.000000, -5.284344, 5.000000, -5.611326, 2.100487, 1.000000, 0.600000, 0.500487]
    test_list.append(species2_primitiveVenturi_mixingmodel_heatcapacity_H2_ND)

    # 2 species (1 eq) primitive venturi mixing using mixing model solving enthalpy equation using preconditioning +  JST convective scheme
    species2_primitiveVenturi_JST = TestCase('species2_primitiveVenturi_JST.cfg')
    species2_primitiveVenturi_JST.cfg_dir = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_JST.cfg_file = "species2_primitiveVenturi_JST.cfg"
    species2_primitiveVenturi_JST.test_iter = 50
    species2_primitiveVenturi_JST.test_vals = [-5.997291, -7.010342, -7.261588, -1.102949, -8.348035, 10.000000, -4.475974, 9.000000, -5.215471, 0.049065, 0.014468, 0.020062, 0.014535, 50.000000]
    test_list.append(species2_primitiveVenturi_JST)

    # 2 species (1 eq) primitive venturi mixing using mixing model solving enthalpy equation using preconditioning + Lax-Friedrich convective scheme
    species2_primitiveVenturi_Lax_Friedrich = TestCase('species2_primitiveVenturi_Lax_Friedrich.cfg')
    species2_primitiveVenturi_Lax_Friedrich.cfg_dir = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_Lax_Friedrich.cfg_file = "species2_primitiveVenturi_Lax_Friedrich.cfg"
    species2_primitiveVenturi_Lax_Friedrich.test_iter = 50
    species2_primitiveVenturi_Lax_Friedrich.test_vals = [-6.072617, -6.920255, -6.941794, -1.148185, -8.239225, 10.000000, -3.380426, 8.000000, -5.251443, 0.048928, 0.014468, 0.019992, 0.014468, 12.500000]
    test_list.append(species2_primitiveVenturi_Lax_Friedrich)

    # 2 species (1 eq) primitive venturi mixing
    species2_primitiveVenturi           = TestCase('species2_primitiveVenturi')
    species2_primitiveVenturi.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi.cfg_file  = "species2_primitiveVenturi.cfg"
    species2_primitiveVenturi.test_iter = 50
    species2_primitiveVenturi.test_vals = [-5.470699, -4.435379, -4.486544, -5.327925, -0.866369, -5.623281, 5.000000, -0.557915, 5.000000, -2.599732, 5.000000, -0.536608, 0.000037, 0.000037, 0.000000, 0.000000]
    test_list.append(species2_primitiveVenturi)

    # 2 species (1 eq) primitive venturi mixing with bounded scalar transport
    species_primitiveVenturi_boundedscalar             = TestCase('species2_primitiveVenturi_bounded_scalar')
    species_primitiveVenturi_boundedscalar.cfg_dir     = "species_transport/venturi_primitive_3species"
    species_primitiveVenturi_boundedscalar.cfg_file    = "species2_primitiveVenturi_boundedscalar.cfg"
    species_primitiveVenturi_boundedscalar.test_iter   = 50
    species_primitiveVenturi_boundedscalar.test_vals = [-5.537693, -4.375350, -4.475070, -5.598473, -0.870550, -5.634473, 5.000000, -1.461564, 5.000000, -4.142774, 5.000000, -1.729589, 0.000437, 0.000437, 0.000000, 0.000000]
    test_list.append(species_primitiveVenturi_boundedscalar)

    # 2 species (1 eq) primitive venturi mixing, unsteady and pressure-based
    species2_primitiveVenturi_pb_unsteady = TestCase('species2_primitiveVenturi_pb_unsteady')
    species2_primitiveVenturi_pb_unsteady.cfg_dir = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_pb_unsteady.cfg_file = "pb_species2_primitiveVenturi_unsteady.cfg"
    species2_primitiveVenturi_pb_unsteady.test_iter = 1
    species2_primitiveVenturi_pb_unsteady.test_vals = [-4.109794, -3.353379, -3.837678, -4.013330]
    species2_primitiveVenturi_pb_unsteady.unsteady = True
    test_list.append(species2_primitiveVenturi_pb_unsteady)

    # 2 species (1 eq) primitive venturi mixing using mixing model including inlet markers for turbulent intensity and viscosity ratios
    species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS           = TestCase('species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS.cfg')
    species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS.cfg_dir   = "species_transport/venturi_primitive_3species"
    species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS.cfg_file  = "species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS.cfg"
    species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS.test_iter = 50
    species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS.test_vals = [-4.826194, -1.902360, -1.915879, -0.701974, 1.184582, -3.920551, 21.000000, -5.222614, 9.000000, -5.255811, 4.000000, -5.956416, 2.000000, 1.000000, 0.000000, 1.000000]
    test_list.append(species2_primitiveVenturi_mixingmodel_TURBULENT_MARKERS)

    # 3 species (2 eq) primitive venturi mixing with inlet files.
    # Note that the residuals are exactly the same as for the non-inlet case which should be the case for a fresh inlet file.
    species3_primitiveVenturi_inletFile           = TestCase('species3_primitiveVenturi_inletFile')
    species3_primitiveVenturi_inletFile.cfg_dir   = "species_transport/venturi_primitive_3species"
    species3_primitiveVenturi_inletFile.cfg_file  = "species3_primitiveVenturi_inletFile.cfg"
    species3_primitiveVenturi_inletFile.test_iter = 50
    species3_primitiveVenturi_inletFile.test_vals = [-5.541163, -4.505905, -4.557116, -5.398846, -0.938219, -5.817818, -5.944195, 5.000000, -0.555895, 5.000000, -2.598254, 5.000000, -0.597122]
    test_list.append(species3_primitiveVenturi_inletFile)

    # 3 species (2 eq) primitive venturi mixing with new flux and value boundary conditions
    species3_primitiveVenturi_fluxvalue = TestCase('species3_primitiveVenturi_fluxvalue')
    species3_primitiveVenturi_fluxvalue.cfg_dir = "species_transport/venturi_primitive_3species"
    species3_primitiveVenturi_fluxvalue.cfg_file = "species3_primitiveVenturi_flux_value.cfg"
    species3_primitiveVenturi_fluxvalue.test_iter = 50
    species3_primitiveVenturi_fluxvalue.test_vals = [-4.563242, -5.504658, -0.861266, -5.822957, -6.458367, 1.257912, 0.122219, 0.317705, 0.817988, 0.241494, 0.102507, 0.004981, 0.134006]
    test_list.append(species3_primitiveVenturi_fluxvalue)

    # rectangle passive transport validation
    species_passive_val           = TestCase('species_passive_val')
    species_passive_val.cfg_dir   = "species_transport/passive_transport_validation"
    species_passive_val.cfg_file  = "passive_transport.cfg"
    species_passive_val.test_iter = 50
    species_passive_val.test_vals = [-16.493002, -16.246291, -16.871574, -4.253999, 10.000000, -4.526973, 8.000000, -5.184872, 0.186370, 0.000000]
    test_list.append(species_passive_val)

    # rectangle active 2-species transport
    species_active_transport_temp_limits = TestCase('species_active_transport_temp_limits')
    species_active_transport_temp_limits.cfg_dir = "species_transport/passive_transport_validation"
    species_active_transport_temp_limits.cfg_file = "active_species_transport_temp_limits.cfg"
    species_active_transport_temp_limits.test_iter = 50
    species_active_transport_temp_limits.test_vals = [-1.596485, -2.436290, 2.510038, -3.085957, 9.000000, -5.545921, 3.000000, -5.915100, 1.478723, 0.996535, 0.001328, 0.480859]
    test_list.append(species_active_transport_temp_limits)

    # rectangle H2/air conduction, species conductivities with CONSTANT_PRANDTL
    # test_vals are rms[h] and the heat flux through the hot wall (TOTAL_HEATFLUX), which has converged by iteration 20
    species_h2_air_conduction = TestCase('species_h2_air_conduction')
    species_h2_air_conduction.cfg_dir = "species_transport/h2_air_conduction"
    species_h2_air_conduction.cfg_file = "h2_air_conduction.cfg"
    species_h2_air_conduction.test_iter = 20
    species_h2_air_conduction.test_vals = [-5.938189, -0.991990]
    test_list.append(species_h2_air_conduction)

    # turbulent H2/air channel, no eddy contribution to the conductivity with TURBULENT_CONDUCTIVITY_MODEL= NONE
    # test_vals are rms[h], rms[k] and the heat flux through the hot wall (TOTAL_HEATFLUX)
    species_h2_air_turbulent_channel = TestCase('species_h2_air_turbulent_channel')
    species_h2_air_turbulent_channel.cfg_dir = "species_transport/h2_air_turbulent_channel"
    species_h2_air_turbulent_channel.cfg_file = "h2_air_turbulent_channel.cfg"
    species_h2_air_turbulent_channel.test_iter = 50
    species_h2_air_turbulent_channel.test_vals = [-1.437081, -5.457035, -822.830000]
    test_list.append(species_h2_air_turbulent_channel)

    # species transport, 3 species with multizone (2 fluid regions)
    species3_multizone_restart           = TestCase('species3_multizone_restart')
    species3_multizone_restart.cfg_dir   = "species_transport/multizone"
    species3_multizone_restart.cfg_file  = "configMaster.cfg"
    species3_multizone_restart.test_iter = 5
    species3_multizone_restart.test_vals = [-3.613458, -2.756891]
    species3_multizone_restart.multizone = True
    test_list.append(species3_multizone_restart)

    #####################
    ## CGNS writer ###
    #####################

    # CGNS writer
    cgns_writer = TestCase('cgns_writer')
    cgns_writer.cfg_dir = "cgns_writer"
    cgns_writer.cfg_file = "config.cfg"
    cgns_writer.test_iter = 1
    cgns_writer.test_vals = [-2.974219, 0.639253, 5.371471, -6.721279]
    cgns_writer.new_output = True
    test_list.append(cgns_writer)

    # The CGNS output of a 2D mesh is read back as mesh, with the restart written by the same run.
    # The read-back test must run after the test that writes the files.
    cgns_output = TestCase('cgns_output')
    cgns_output.cfg_dir = "output_writers"
    cgns_output.cfg_file = "cgns_output.cfg"
    cgns_output.test_iter = 2
    cgns_output.test_vals = [-1.684071, 0.454658, 3.802834, -2.624573, 6.956844, 0.091480]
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
    cgns_output_bend.test_vals = [-2.413023, -2.210141, -2.545448, -3.057828, 2.475696]
    test_list.append(cgns_output_bend)

    cgns_mesh_readback_bend = TestCase('cgns_mesh_readback_bend')
    cgns_mesh_readback_bend.cfg_dir = "output_writers"
    cgns_mesh_readback_bend.cfg_file = "cgns_mesh_readback_bend.cfg"
    cgns_mesh_readback_bend.test_iter = 2
    cgns_mesh_readback_bend.test_vals = [-3.256728, -2.769844, -3.007840, -3.567315, 4.318459]
    test_list.append(cgns_mesh_readback_bend)

    # CGNS mesh whose boundaries are split in several sections, grouped into markers by the ZoneBC.
    cgns_reader_sections = TestCase('cgns_reader_sections')
    cgns_reader_sections.cfg_dir = "cgns_reader"
    cgns_reader_sections.cfg_file = "channel_sections.cfg"
    cgns_reader_sections.test_iter = 9
    cgns_reader_sections.test_vals = [-4.344863, -1.284117, -3.081432, 0.924734]
    test_list.append(cgns_reader_sections)

    # Same case with the default marker names, one marker per section. Same results as cgns_reader_sections.
    cgns_reader_section_names = TestCase('cgns_reader_section_names')
    cgns_reader_section_names.cfg_dir = "cgns_reader"
    cgns_reader_section_names.cfg_file = "channel_section_names.cfg"
    cgns_reader_section_names.test_iter = 9
    cgns_reader_section_names.test_vals = [-4.344863, -1.284117, -3.081432, 0.924734]
    test_list.append(cgns_reader_section_names)

    # Same case with boundary conditions given by lists, partly covered sections and conflicting names.
    # Same results as cgns_reader_sections.
    cgns_reader_lists = TestCase('cgns_reader_lists')
    cgns_reader_lists.cfg_dir = "cgns_reader"
    cgns_reader_lists.cfg_file = "channel_lists.cfg"
    cgns_reader_lists.test_iter = 9
    cgns_reader_lists.test_vals = [-4.344863, -1.284117, -3.081432, 0.924734]
    test_list.append(cgns_reader_lists)

    # CGNS mesh with grouped sections read by the FEM/DG reader, markers named after the boundary conditions.
    cgns_reader_dg = TestCase('cgns_reader_dg')
    cgns_reader_dg.cfg_dir = "cgns_reader"
    cgns_reader_dg.cfg_file = "channel_dg.cfg"
    cgns_reader_dg.test_iter = 9
    cgns_reader_dg.test_vals = [-0.883688, 1.686973, -2.252181, 4.536561]
    test_list.append(cgns_reader_dg)

    ######################################
    ### RUN CHT TEST WITH FILEDIFF     ###
    ######################################

    # 2D planar laminar premixed methane flame on isothermal burner with conjugate heat transfer in cooling fin (restart)
    cfd_flamelet_ch4_cht = TestCase('cfd_flamelet_ch4_cht')
    cfd_flamelet_ch4_cht.cfg_dir = "flamelet/03_laminar_premixed_ch4_flame_cht_cfd"
    cfd_flamelet_ch4_cht.cfg_file = "lam_prem_ch4_cht_cfd_master.cfg"
    cfd_flamelet_ch4_cht.test_iter = 5
    cfd_flamelet_ch4_cht.test_vals = [-7.223149, -6.338839, -8.334392, -10.410206, -3.171365, -10.884554, -12.615132, -6.614396]
    cfd_flamelet_ch4_cht.timeout = 1600
    cfd_flamelet_ch4_cht.multizone = True
    test_list.append(cfd_flamelet_ch4_cht)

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

    ######################################
    ### RUN SU2_SOL TESTS              ###
    ######################################

    # parallel STL output using
    stl_writer_test                = TestCase('stl_writer_test')
    stl_writer_test.cfg_dir        = "rans/oneram6"
    stl_writer_test.cfg_file       = "turb_ONERAM6.cfg"
    stl_writer_test.test_iter      = 1
    stl_writer_test.command        = TestCase.Command("mpirun -n 2", "SU2_SOL")
    stl_writer_test.timeout        = 1600
    stl_writer_test.reference_file = "surface_flow.stl.ref"
    stl_writer_test.test_file      = "surface_flow.stl"
    pass_list.append(stl_writer_test.run_filediff())
    test_list.append(stl_writer_test)

    # The ASCII writers write in parallel, compare their files with those of the previous writers.
    # ITER= 0 (test_iter = -1): the restart solution is written without iterating.
    ascii_restart_writer = TestCase('ascii_restart_writer')
    ascii_restart_writer.cfg_dir = "output_writers"
    ascii_restart_writer.cfg_file = "ascii_output.cfg"
    ascii_restart_writer.test_iter = -1
    ascii_restart_writer.command = TestCase.Command("mpirun -n 2", "SU2_CFD")
    ascii_restart_writer.timeout = 1600
    ascii_restart_writer.reference_file = "restart_flow.csv.ref"
    ascii_restart_writer.test_file = "restart_flow.csv"
    pass_list.append(ascii_restart_writer.run_filediff())
    test_list.append(ascii_restart_writer)

    for tag, test_file in [("ascii_paraview_writer", "flow.vtk"), ("ascii_tecplot_writer", "flow.dat"),
                           ("ascii_surface_paraview_writer", "surface_flow.vtk"),
                           ("ascii_surface_tecplot_writer", "surface_flow.dat")]:
        ascii_writer = TestCase(tag)
        ascii_writer.cfg_dir = "output_writers"
        ascii_writer.cfg_file = "ascii_output.cfg"
        ascii_writer.test_iter = -1
        ascii_writer.command = TestCase.Command("mpirun -n 2", "SU2_SOL")
        ascii_writer.timeout = 1600
        ascii_writer.reference_file = test_file + ".ref"
        ascii_writer.test_file = test_file
        pass_list.append(ascii_writer.run_filediff())
        test_list.append(ascii_writer)

    # Flow residual in the surface file with multigrid
    mg_volume_residual = TestCase('mg_volume_residual')
    mg_volume_residual.cfg_dir = "output_writers"
    mg_volume_residual.cfg_file = "mg_volume_residual.cfg"
    mg_volume_residual.test_iter = 9
    mg_volume_residual.command = TestCase.Command("mpirun -n 2", "SU2_CFD")
    mg_volume_residual.timeout = 1600
    mg_volume_residual.reference_file = "surface_residual.csv.ref"
    mg_volume_residual.test_file = "surface_residual.csv"
    mg_volume_residual.comp_threshold = 1e-8
    mg_volume_residual.tol_file_percent = 0.1
    pass_list.append(mg_volume_residual.run_filediff())
    test_list.append(mg_volume_residual)

    # SU2 mesh file written by SU2_DEF without deformation
    ascii_mesh_writer = TestCase('ascii_mesh_writer')
    ascii_mesh_writer.cfg_dir = "output_writers"
    ascii_mesh_writer.cfg_file = "ascii_output.cfg"
    ascii_mesh_writer.test_iter = -1
    ascii_mesh_writer.command = TestCase.Command("mpirun -n 2", "SU2_DEF")
    ascii_mesh_writer.timeout = 1600
    ascii_mesh_writer.reference_file = "mesh_out.su2.ref"
    ascii_mesh_writer.test_file = "mesh_out.su2"
    pass_list.append(ascii_mesh_writer.run_filediff())
    test_list.append(ascii_mesh_writer)

    # Paraview parallel writer: the .pvtu files, and byte by byte the volume pieces (one uses points of the other rank).
    pvtu_writer = TestCase("pvtu_writer")
    pvtu_writer.cfg_dir = "output_writers"
    pvtu_writer.cfg_file = "pvtu_output.cfg"
    pvtu_writer.test_iter = -1
    pvtu_writer.command = TestCase.Command("mpirun -n 2", "SU2_CFD")
    pvtu_writer.timeout = 1600
    pvtu_writer.reference_file = "flow.pvtu.ref"
    pvtu_writer.test_file = "flow.pvtu"
    pvtu_writer.extra_files = [("surface_flow.pvtu", "surface_flow.pvtu.ref", False),
                               ("flow/flow_0.vtu", "flow_0.vtu.ref", True),
                               ("flow/flow_1.vtu", "flow_1.vtu.ref", True)]
    pass_list.append(pvtu_writer.run_filediff())
    test_list.append(pvtu_writer)

    # Restart of the running averages: restart restart_avg_first with its averages,
    # the solution and the averages must match those of restart_avg_full.
    restart_avg_restart = TestCase('restart_avg_restart')
    restart_avg_restart.cfg_dir = "navierstokes/restart_averages"
    restart_avg_restart.cfg_file = "lam_channel_avg_restart.cfg"
    restart_avg_restart.test_iter = 19
    restart_avg_restart.unsteady = True
    restart_avg_restart.command = TestCase.Command("mpirun -n 2", "SU2_CFD")
    restart_avg_restart.timeout = 1600
    restart_avg_restart.reference_file = "flow_full_00019.csv"
    restart_avg_restart.test_file = "flow_restart_00019.csv"
    restart_avg_restart.tol_file_percent = 0.01
    restart_avg_restart.comp_threshold = 1e-10
    # The sanitizers shorten restart_avg_first, whose files this restart reads.
    restart_avg_restart.enabled_with_tsan = False
    restart_avg_restart.enabled_with_asan = False
    pass_list.append(restart_avg_restart.run_filediff())
    test_list.append(restart_avg_restart)

    ######################################
    ### RUN SU2_DEF TESTS              ###
    ######################################

    # Inviscid NACA0012 (triangles)
    naca0012_def            = TestCase('naca0012_def')
    naca0012_def.cfg_dir   = "deformation/naca0012"
    naca0012_def.cfg_file  = "def_NACA0012.cfg"
    naca0012_def.test_iter = 10
    naca0012_def.test_vals = [0.00352488] #residual
    naca0012_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    naca0012_def.timeout   = 1600
    naca0012_def.tol       = 1e-8

    pass_list.append(naca0012_def.run_def())
    test_list.append(naca0012_def)

    # Inviscid NACA0012 based on Camberline deformation (triangles)
    naca0012_def_file_camber            = TestCase('naca0012_def_camber')
    naca0012_def_file_camber.cfg_dir   = "deformation/naca0012"
    naca0012_def_file_camber.cfg_file  = "def_NACA0012_camber.cfg"
    naca0012_def_file_camber.test_iter = 10
    naca0012_def_file_camber.test_vals = [0.0201692]
    naca0012_def_file_camber.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    naca0012_def_file_camber.timeout   = 1600
    naca0012_def_file_camber.tol       = 1e-8

    pass_list.append(naca0012_def_file_camber.run_def())
    test_list.append(naca0012_def_file_camber)

    # Inviscid NACA0012 (triangles) RBF
    naca0012_rbf_def            = TestCase('naca0012_def')
    naca0012_rbf_def.cfg_dir   = "deformation/naca0012"
    naca0012_rbf_def.cfg_file  = "def_NACA0012_rbf.cfg"
    naca0012_rbf_def.test_iter = 12
    naca0012_rbf_def.test_vals = [0.000782551, 26] # error
    naca0012_rbf_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    naca0012_rbf_def.timeout   = 1600
    naca0012_rbf_def.tol       = 1e-8

    pass_list.append(naca0012_def.run_def())
    test_list.append(naca0012_def)

    # Inviscid NACA0012 based on SURFACE_FILE input (surface_bump.dat)
    naca0012_def_file            = TestCase('naca0012_def_file')
    naca0012_def_file.cfg_dir   = "deformation/naca0012"
    naca0012_def_file.cfg_file  = "surface_file_NACA0012.cfg"
    naca0012_def_file.test_iter = 10
    naca0012_def_file.test_vals = [0.00352488] #residual
    naca0012_def_file.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    naca0012_def_file.timeout   = 1600
    naca0012_def_file.tol       = 1e-8

    pass_list.append(naca0012_def_file.run_def())
    test_list.append(naca0012_def_file)

    # RAE2822 (mixed tris + quads)
    rae2822_def            = TestCase('rae2822_def')
    rae2822_def.cfg_dir   = "deformation/rae2822"
    rae2822_def.cfg_file  = "def_RAE2822.cfg"
    rae2822_def.test_iter = 10
    rae2822_def.test_vals = [8.24002e-09] #residual
    rae2822_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    rae2822_def.timeout   = 1600
    rae2822_def.tol       = 1e-13

    pass_list.append(rae2822_def.run_def())
    test_list.append(rae2822_def)

    # Turb NACA4412 (quads, wall distance)
    naca4412_def            = TestCase('naca4412_def')
    naca4412_def.cfg_dir   = "deformation/naca4412"
    naca4412_def.cfg_file  = "def_NACA4412.cfg"
    naca4412_def.test_iter = 10
    naca4412_def.test_vals = [2.210380e-12] #residual
    naca4412_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    naca4412_def.timeout   = 1600
    naca4412_def.tol       = 1e-12

    pass_list.append(naca4412_def.run_def())
    test_list.append(naca4412_def)

    # Brick of tets (inverse volume)
    brick_tets_def            = TestCase('brick_tets_def')
    brick_tets_def.cfg_dir   = "deformation/brick_tets"
    brick_tets_def.cfg_file  = "def_brick_tets.cfg"
    brick_tets_def.test_iter = 10
    brick_tets_def.test_vals = [0.000955394] #residual
    brick_tets_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    brick_tets_def.timeout   = 1600
    brick_tets_def.tol       = 1e-9

    pass_list.append(brick_tets_def.run_def())
    test_list.append(brick_tets_def)

    # Brick of isotropic hexas (inverse volume)
    brick_hex_def           = TestCase('brick_hex_def')
    brick_hex_def.cfg_dir   = "deformation/brick_hex"
    brick_hex_def.cfg_file  = "def_brick_hex.cfg"
    brick_hex_def.test_iter = 10
    brick_hex_def.test_vals = [0.000166575] #residual
    brick_hex_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    brick_hex_def.timeout   = 1600
    brick_hex_def.tol       = 1e-9

    pass_list.append(brick_hex_def.run_def())
    test_list.append(brick_hex_def)

    # Brick with a pyramid layer (inverse volume)
    brick_pyra_def           = TestCase('brick_pyra_def')
    brick_pyra_def.cfg_dir   = "deformation/brick_pyra"
    brick_pyra_def.cfg_file  = "def_brick_pyra.cfg"
    brick_pyra_def.test_iter = 10
    brick_pyra_def.test_vals = [0.00161454] #residual
    brick_pyra_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    brick_pyra_def.timeout   = 1600
    brick_pyra_def.tol       = 1e-8

    pass_list.append(brick_pyra_def.run_def())
    test_list.append(brick_pyra_def)

    # Brick of isotropic prisms (inverse volume)
    brick_prism_def           = TestCase('brick_prism_def')
    brick_prism_def.cfg_dir   = "deformation/brick_prism"
    brick_prism_def.cfg_file  = "def_brick_prism.cfg"
    brick_prism_def.test_iter = 10
    brick_prism_def.test_vals = [0.00254732] #residual
    brick_prism_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    brick_prism_def.timeout   = 1600
    brick_prism_def.tol       = 1e-8

    pass_list.append(brick_prism_def.run_def())
    test_list.append(brick_prism_def)

    # Brick of prisms with high aspect ratio cells near the wall (wall distance)
    brick_prism_rans_def           = TestCase('brick_prism_rans_def')
    brick_prism_rans_def.cfg_dir   = "deformation/brick_prism_rans"
    brick_prism_rans_def.cfg_file  = "def_brick_prism_rans.cfg"
    brick_prism_rans_def.test_iter = 10
    brick_prism_rans_def.test_vals = [2.99461e-07] #residual
    brick_prism_rans_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    brick_prism_rans_def.timeout   = 1600
    brick_prism_rans_def.tol       = 1e-12

    pass_list.append(brick_prism_rans_def.run_def())
    test_list.append(brick_prism_rans_def)

    # Brick of hexas with high aspect ratio cells near the wall (inverse volume)
    brick_hex_rans_def           = TestCase('brick_hex_rans_def')
    brick_hex_rans_def.cfg_dir   = "deformation/brick_hex_rans"
    brick_hex_rans_def.cfg_file  = "def_brick_hex_rans.cfg"
    brick_hex_rans_def.test_iter = 10
    brick_hex_rans_def.test_vals = [3.54213e-06] #residual
    brick_hex_rans_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    brick_hex_rans_def.timeout   = 1600
    brick_hex_rans_def.tol       = 1e-11

    pass_list.append(brick_hex_rans_def.run_def())
    test_list.append(brick_hex_rans_def)

    # Cylindrical FFD test
    cylinder_ffd_def           = TestCase('cylinder_ffd_def')
    cylinder_ffd_def.cfg_dir   = "deformation/cylindrical_ffd"
    cylinder_ffd_def.cfg_file  = "def_cylindrical.cfg"
    cylinder_ffd_def.test_iter = 10
    cylinder_ffd_def.test_vals = [0.000902348] #residual
    cylinder_ffd_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    cylinder_ffd_def.timeout   = 1600
    cylinder_ffd_def.tol       = 1e-9

    pass_list.append(cylinder_ffd_def.run_def())
    test_list.append(cylinder_ffd_def)

    # Spherical FFD test
    sphere_ffd_def           = TestCase('sphere_ffd_def')
    sphere_ffd_def.cfg_dir   = "deformation/spherical_ffd"
    sphere_ffd_def.cfg_file  = "def_spherical.cfg"
    sphere_ffd_def.test_iter = 10
    sphere_ffd_def.test_vals = [0.00360367] #residual
    sphere_ffd_def.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    sphere_ffd_def.timeout   = 1600
    sphere_ffd_def.tol       = 1e-8

    pass_list.append(sphere_ffd_def.run_def())
    test_list.append(sphere_ffd_def)

    # Spherical FFD test using BSplines
    sphere_ffd_def_bspline           = TestCase('sphere_ffd_def_bspline')
    sphere_ffd_def_bspline.cfg_dir   = "deformation/spherical_ffd"
    sphere_ffd_def_bspline.cfg_file  = "def_spherical_bspline.cfg"
    sphere_ffd_def_bspline.test_iter = 10
    sphere_ffd_def_bspline.test_vals = [0.00208393] #residual
    sphere_ffd_def_bspline.command   = TestCase.Command("mpirun -n 2", "SU2_DEF")
    sphere_ffd_def_bspline.timeout   = 1600
    sphere_ffd_def_bspline.tol       = 1e-8

    pass_list.append(sphere_ffd_def_bspline.run_def())
    test_list.append(sphere_ffd_def_bspline)

    # Inviscid NACA0012 (triangles)
    naca0012_cst = TestCase('naca0012_cst')
    naca0012_cst.cfg_dir = "deformation/cst"
    naca0012_cst.cfg_file = "naca0012.cfg"
    naca0012_cst.test_iter = 10
    naca0012_cst.test_vals = [0.000385514] #residual
    naca0012_cst.command = TestCase.Command("mpirun -n 2", "SU2_DEF")
    naca0012_cst.timeout = 1600
    naca0012_cst.tol = 1e-8

    pass_list.append(naca0012_cst.run_def())
    test_list.append(naca0012_cst)

    # 2D FD streamwise periodic cht, avg temp obj func
    fd_sp_pinArray_cht_2d_dp_hf = TestCase('fd_sp_pinArray_cht_2d_dp_hf')
    fd_sp_pinArray_cht_2d_dp_hf.cfg_dir = "incomp_navierstokes/streamwise_periodic/chtPinArray_2d"
    fd_sp_pinArray_cht_2d_dp_hf.cfg_file = "FD_configMaster.cfg"
    fd_sp_pinArray_cht_2d_dp_hf.test_iter = 100
    fd_sp_pinArray_cht_2d_dp_hf.command = TestCase.Command(exec = "finite_differences.py", param = "-z 2 -n 2 -f")
    fd_sp_pinArray_cht_2d_dp_hf.timeout = 1600
    fd_sp_pinArray_cht_2d_dp_hf.comp_threshold  = 1e-6
    fd_sp_pinArray_cht_2d_dp_hf.tol_file_percent = 0.2
    fd_sp_pinArray_cht_2d_dp_hf.reference_file = "of_grad_findiff.csv.ref"
    fd_sp_pinArray_cht_2d_dp_hf.test_file = "FINDIFF/of_grad_findiff.csv"
    fd_sp_pinArray_cht_2d_dp_hf.multizone = True

    pass_list.append(fd_sp_pinArray_cht_2d_dp_hf.run_filediff())
    test_list.append(fd_sp_pinArray_cht_2d_dp_hf)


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
