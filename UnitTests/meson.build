# Add any new test files here
# -------------------------------------------------------------------------
# Begin unit test listings
# -------------------------------------------------------------------------

# Direct-mode tests:
su2_cfd_tests = files(['Common/CConfig_tests.cpp',
                       'Common/geometry/primal_grid/CPrimalGrid_tests.cpp',
                       'Common/geometry/dual_grid/CDualGrid_tests.cpp',
                       'Common/geometry/CGeometry_test.cpp',
                       'Common/toolboxes/CQuasiNewtonInvLeastSquares_tests.cpp',
                       'Common/toolboxes/C1DInterpolation_tests.cpp',
                       'Common/interface_interpolation/CSlidingMesh_tests.cpp',
                       'Common/interface_interpolation/CIsoparametric_tests.cpp',
                       'Common/vectorization.cpp',
                       'Common/toolboxes/ndflattener_tests.cpp',
                       'Common/containers/CLookupTable_tests.cpp',
                       'Common/containers/container_decorators_tests.cpp',
                       'SU2_CFD/fluid/CFluidCantera_tests.cpp',
                       'Common/toolboxes/multilayer_perceptron/CLookUp_ANN_tests.cpp',
                       'SU2_CFD/numerics/CNumerics_tests.cpp',
                       'SU2_CFD/numerics/roe_contact_tests.cpp',
                       'SU2_CFD/numerics/hllc_jacobian_tests.cpp',
                       'SU2_CFD/numerics/roe_tke_tests.cpp',
                       'SU2_CFD/numerics/ausm_tke_tests.cpp',
                       'SU2_CFD/numerics/sst_standard_tests.cpp',
                       'SU2_CFD/numerics/nemo_lax_jacobian_tests.cpp',
                       'SU2_CFD/numerics/nemo_ausmplusm_tests.cpp',
                       'SU2_CFD/fluid/CFluidModel_tests.cpp',
                       'SU2_CFD/fluid/CSU2TCLib_tests.cpp',
                       'SU2_CFD/output/CNEMOCompOutput_tests.cpp',
                       'SU2_CFD/output/COutput_convergence_tests.cpp',
                       'SU2_CFD/output/CFlowOutput_volume_tests.cpp',
                       'SU2_CFD/output/CParaviewPVTUFileWriter_tests.cpp',
                       'SU2_CFD/output/CFileWriter_tests.cpp',
                       'SU2_CFD/output/CSurfaceFVMDataSorter_tests.cpp',
                       'SU2_CFD/gradients.cpp',
                       'SU2_CFD/solvers/moving_wall_jacobian_tests.cpp',
                       'SU2_CFD/adaptive_metric.cpp',
                       'SU2_CFD/solvers/grid_velocity_restart_tests.cpp',
                       'SU2_CFD/periodic_limiters.cpp',
                       'SU2_CFD/scalar_muscl.cpp',
                       'SU2_CFD/scalar_limiter_eps.cpp',
                       'SU2_CFD/solvers/CNEMOEulerSolver_tests.cpp',
                       'SU2_CFD/solvers/boussinesq_source_tests.cpp',
                       'SU2_CFD/solvers/characteristic_pressure_outlet_tests.cpp',
                       'SU2_CFD/solvers/incompressible_restart_tests.cpp',
                       'SU2_CFD/solvers/pressure_outlet_backflow_tests.cpp',
                       'SU2_CFD/solvers/pressure_outlet_boundary_tests.cpp',
                       'SU2_CFD/solvers/heat_transfer_wall_tests.cpp',
                       'SU2_CFD/solvers/sa_rough_wall_tests.cpp',
                       'SU2_CFD/solvers/turbo_pressure_outlet_tests.cpp',
                       'SU2_CFD/solvers/moving_wall_tests.cpp',
                       'SU2_CFD/solvers/dual_time_restart_tests.cpp',
                       'SU2_CFD/solvers/sst_energy_tests.cpp',
                       'SU2_CFD/solvers/restart_tests.cpp',
                       'SU2_CFD/solvers/spark_restart_tests.cpp',
                       'SU2_CFD/solvers/supersonic_outlet_tests.cpp',
                       'SU2_CFD/solvers/wall_function_tests.cpp',
                       'SU2_CFD/nemo_viscous_assembly.cpp',
                       'SU2_CFD/windowing.cpp',
                       'SU2_CFD/limiters.cpp',
                       'Common/toolboxes/random_toolbox_tests.cpp',
                       'Common/linear_algebra/quantization_tests.cpp',
                       'Common/linear_algebra/edge_residual_blocks_tests.cpp',
                       'Common/linear_algebra/diagonal_couplings_tests.cpp',
                       'Common/interface_interpolation/CSlidingMesh_intersection_tests.cpp'])

# Reverse-mode (algorithmic differentiation) tests:
su2_cfd_tests_ad = files(['Common/CConfig_tests.cpp',
                          'Common/simple_ad_test.cpp',
                          'SU2_CFD/solvers/pressure_outlet_ad_tests.cpp',
                          'SU2_CFD/solvers/restart_tests.cpp',
                          'SU2_CFD/output/CFlowOutput_volume_ad_tests.cpp',
                          'SU2_CFD/scalar_limiter_eps.cpp',
                          'SU2_CFD/solvers/under_relaxation_ad_tests.cpp',
                          'SU2_CFD/fluid/CFluidModel_tests_AD.cpp',
                          'Common/toolboxes/multilayer_perceptron/MLP_Jacobian_tests.cpp',
                          'Common/interface_interpolation/CSlidingMesh_tests.cpp',
                          'Common/interface_interpolation/CSlidingMesh_intersection_tests.cpp'])

# Forward-mode (direct differentiation) tests:
su2_cfd_tests_dd = files(['Common/simple_directdiff_test.cpp',
                          'SU2_CFD/solvers/pressure_outlet_ad_tests.cpp',
                          'SU2_CFD/scalar_limiter_eps.cpp',
                          'SU2_CFD/solvers/under_relaxation_ad_tests.cpp'])

# -------------------------------------------------------------------------
# End of unit test listings
# -------------------------------------------------------------------------


if get_option('enable-tests')
  if get_option('enable-normal')
    unit_test_files = su2_cfd_tests + files(['test_driver.cpp'])
    dependencies_default = [su2_cfd_dep, common_dep, su2_deps, catch2_dep]
    test_driver = executable(
        'test_driver',
        unit_test_files,
        install : true,
        install_rpath : '$ORIGIN/../lib',
        dependencies : dependencies_default,
        cpp_args: ['-fPIC', default_warning_flags, su2_cpp_args]
    )
    test('Catch2 test driver', test_driver)
    test('Multigrid configuration limits', python,
         args: files('Common/check_multigrid_limits.py') + [test_driver.full_path()])
    test('Streamwise periodic support', python,
         args: files('Common/check_periodic_support.py') + [test_driver.full_path(), '--streamwise'],
         timeout: 150)
    test('NEMO convergence field migration', python,
         args: files('SU2_CFD/output/check_nemo_convergence_migration.py') + [test_driver.full_path()],
         timeout: 300)
    test('CConfig option errors', python,
         args: files('Common/check_config_errors.py') + [test_driver.full_path()],
         timeout: 300)
    test('Restart errors', python,
         args: files('SU2_CFD/solvers/check_restart_errors.py') + [test_driver.full_path()],
         timeout: 300)
    test('Volume regions errors', python,
         args: files('SU2_CFD/output/check_volume_regions_errors.py') + [test_driver.full_path()],
         timeout: 300)
  endif

  if get_option('enable-autodiff')
    unit_test_files_ad = su2_cfd_tests_ad + files(['test_driver.cpp'])
    test_driver_AD = executable(
        'test_driver_AD',
        unit_test_files_ad,
        install : true,
        install_rpath : '$ORIGIN/../lib',
        dependencies : [su2_cfd_dep_ad, commonAD_dep, su2_deps, codi_dep, catch2_dep],
        cpp_args: ['-fPIC', default_warning_flags, su2_cpp_args, codi_rev_args]
    )
    test('Catch2 test driver (AD)', test_driver_AD)
    test('CConfig option errors (AD)', python,
         args: files('Common/check_config_errors.py') + [test_driver_AD.full_path()],
         timeout: 300)
    test('Restart errors (AD)', python,
         args: files('SU2_CFD/solvers/check_restart_errors.py') + ['--require-ad', test_driver_AD.full_path()],
         timeout: 300)
  endif

  if get_option('enable-directdiff')
    unit_test_files_dd = su2_cfd_tests_dd + files(['test_driver.cpp'])
    test_driver_DD = executable(
        'test_driver_DD',
        unit_test_files_dd,
        install : true,
        install_rpath : '$ORIGIN/../lib',
        dependencies : [su2_cfd_dep_dd, commonDD_dep, su2_deps, codi_dep, catch2_dep],
        cpp_args: ['-fPIC', default_warning_flags, su2_cpp_args, codi_for_args]
    )
    test('Catch2 test driver (DD)', test_driver_DD)
  endif
endif
