program test_config
  use iso_fortran_env, only: wp => real64
  use config_mod, only: flan_config_t, load_flan_config, load_flan_config_string, to_solver_config
  use inversion_solvers, only: solver_config_t
  implicit none

  character(len=*), parameter :: NL = new_line('a')
  type(flan_config_t) :: cfg
  type(solver_config_t) :: scfg
  character(len=:), allocatable :: err

  print *, "=== FLAN TOML Configuration Unit Tests ==="

  ! TEST 1: Empty TOML string produces all defaults
  call load_flan_config_string("", cfg, err)
  if (allocated(err)) error stop "TEST 1 FAILED: unexpected error: " // err
  call assert_eq_str(cfg%approach, "surface_stilt", "TEST 1 approach")
  call assert_eq_str(cfg%solver_method, "cholesky", "TEST 1 solver_method")
  call assert_eq_str(cfg%coord_units, "degrees", "TEST 1 coord_units")
  call assert_eq_str(cfg%receptor_list, "CNA,EBO,IND,LFL,LCO,PUD,PAL,POH", "TEST 1 receptor_list")
  call assert_eq_str(cfg%sector_list, "NE,NO,SO,SE", "TEST 1 sector_list")
  if (.not. cfg%add_bg .or. cfg%use_lognormal .or. cfg%time_resolution_hours /= 3) then
    error stop "TEST 1 FAILED: scalar defaults mismatch"
  end if
  print *, "  [TEST 1] Default initialization           = PASS"

  ! TEST 2: Load config/config.toml
  call load_flan_config("config/config.toml", cfg, err)
  if (allocated(err)) error stop "TEST 2 FAILED: " // err
  call assert_eq_str(cfg%receptor_filename, "receptors/receptor_1h.csv", "TEST 2 receptor_filename")
  call assert_eq_str(cfg%prior_gas, "co2", "TEST 2 prior_gas")
  call assert_eq_str(cfg%approach, "surface_stilt", "TEST 2 approach")
  call assert_eq_str(cfg%solver_method, "cholesky", "TEST 2 solver_method")
  call assert_close(cfg%obs_err_sd, 2000.0_wp, "TEST 2 obs_err_sd")
  call assert_close(cfg%model_err_sd, 4000.0_wp, "TEST 2 model_err_sd")
  call assert_close(cfg%pcg_tol, 1.0e-8_wp, "TEST 2 pcg_tol")
  scfg = to_solver_config(cfg, verbose=.false.)
  if (trim(scfg%method) /= "cholesky" .or. scfg%pcg_max_iter /= 500 .or. scfg%verbose) then
    error stop "TEST 2 FAILED: to_solver_config mismatch"
  end if
  print *, "  [TEST 2] Load config/config.toml          = PASS"

  ! TEST 3: Load config/config_sai.toml
  call load_flan_config("config/config_sai.toml", cfg, err)
  if (allocated(err)) error stop "TEST 3 FAILED: " // err
  call assert_eq_str(cfg%approach, "3d_strato", "TEST 3 approach")
  call assert_eq_str(cfg%prior_gas, "aerosol", "TEST 3 prior_gas")
  call assert_close(cfg%obs_err_sd, 1.0e-13_wp, "TEST 3 obs_err_sd")
  call assert_close(cfg%prior_err_sd, 1.0e6_wp, "TEST 3 prior_err_sd")
  print *, "  [TEST 3] Load config/config_sai.toml      = PASS"

  ! TEST 4: Load config/config_santiago_tabular.toml (native TOML arrays)
  call load_flan_config("config/config_santiago_tabular.toml", cfg, err)
  if (allocated(err)) error stop "TEST 4 FAILED: " // err
  call assert_eq_str(cfg%approach, "tabular_rts", "TEST 4 approach")
  call assert_eq_str(cfg%receptor_list, "CNA,EBO,IND,LFL,LCO,PUD,PAL,POH", "TEST 4 receptors")
  call assert_eq_str(cfg%sector_list, "NE,NO,SO,SE", "TEST 4 sectors")
  call assert_eq_str(cfg%state_mode, "scaling_ar1", "TEST 4 state_mode")
  call assert_close(cfg%obs_rel_err, 0.25_wp, "TEST 4 obs_rel_err")
  if (.not. cfg%auto_calibrate_chi2 .or. cfg%use_bias_state .or. cfg%time_resolution_hours /= 24) then
    error stop "TEST 4 FAILED: tabular booleans/int mismatch"
  end if
  print *, "  [TEST 4] Load config_santiago_tabular.toml = PASS"

  ! TEST 5: Load config/config_hercules.toml
  call load_flan_config("config/config_hercules.toml", cfg, err)
  if (allocated(err)) error stop "TEST 5 FAILED: " // err
  call assert_eq_str(cfg%prior_gas, "co2", "TEST 5 prior_gas")
  call assert_eq_str(cfg%netcdf_filename, "my_output_file.nc", "TEST 5 netcdf_filename")
  if (cfg%add_bg .or. .not. cfg%run_netcdf_test) error stop "TEST 5 FAILED: hercules flags"
  print *, "  [TEST 5] Load config/config_hercules.toml = PASS"

  ! TEST 6: Integer values promoted to real(wp) cleanly + custom arrays
  call load_flan_config_string( &
    "[model]" // NL // &
    "obs_err_sd = 2000" // NL // &
    "coord_units = 'meters'" // NL // &
    "[tabular]" // NL // &
    "receptors = ['R1', 'R2']" // NL // &
    "sectors = ['S1']" // NL // &
    "[inversion]" // NL // &
    "solver_method = 'pcg'" // NL // &
    "use_lognormal = true" // NL, cfg, err)
  if (allocated(err)) error stop "TEST 6 FAILED: " // err
  call assert_close(cfg%obs_err_sd, 2000.0_wp, "TEST 6 int->real obs_err_sd")
  call assert_eq_str(cfg%coord_units, "meters", "TEST 6 coord_units")
  call assert_eq_str(cfg%receptor_list, "R1,R2", "TEST 6 custom receptors")
  call assert_eq_str(cfg%sector_list, "S1", "TEST 6 custom sectors")
  call assert_eq_str(cfg%solver_method, "pcg", "TEST 6 solver_method")
  if (.not. cfg%use_lognormal) error stop "TEST 6 FAILED: use_lognormal"
  print *, "  [TEST 6] Int-to-real & custom overrides   = PASS"

  ! TEST 7: Missing file returns clean error
  call load_flan_config("config/does_not_exist.toml", cfg, err)
  if (.not. allocated(err)) error stop "TEST 7 FAILED: expected error for missing file"
  print *, "  [TEST 7] Missing file rejected            = PASS"

  ! TEST 8: Unknown top-level section rejected
  call load_flan_config_string("[unknown_section]" // NL // "x = 1" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 8 FAILED: expected error for unknown section"
  print *, "  [TEST 8] Unknown section rejected         = PASS"

  ! TEST 9: Typo key inside section rejected
  call load_flan_config_string("[model]" // NL // "obs_err_std = 2.0" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 9 FAILED: expected error for typo key"
  print *, "  [TEST 9] Unknown key (typo) rejected      = PASS"

  ! TEST 10: Wrong value type rejected
  call load_flan_config_string("[model]" // NL // "obs_err_sd = 'not_a_number'" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 10a FAILED: expected type error for real"
  call load_flan_config_string("[tabular]" // NL // "receptors = 'CNA,EBO'" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 10b FAILED: expected array error for receptors"
  call load_flan_config_string("[tabular]" // NL // "receptors = []" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 10c FAILED: expected non-empty array error"
  print *, "  [TEST 10] Type & empty-array checks       = PASS"

  ! TEST 11: Invalid enum values rejected
  call load_flan_config_string("[inversion]" // NL // "approach = 'bogus'" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 11a FAILED: invalid approach accepted"
  call load_flan_config_string("[inversion]" // NL // "solver_method = 'magic'" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 11b FAILED: invalid solver_method accepted"
  call load_flan_config_string("[model]" // NL // "coord_units = 'furlongs'" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 11c FAILED: invalid coord_units accepted"
  call load_flan_config_string("[tabular]" // NL // "state_mode = 'invalid'" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 11d FAILED: invalid state_mode accepted"
  print *, "  [TEST 11] Enum validation                 = PASS"

  ! TEST 12: Syntax error rejected
  call load_flan_config_string("[model" // NL // "add_bg = true" // NL, cfg, err)
  if (.not. allocated(err)) error stop "TEST 12 FAILED: invalid TOML syntax accepted"
  print *, "  [TEST 12] TOML syntax error rejected      = PASS"

  print *, "=== ALL TOML CONFIG TESTS PASSED ==="

contains

  subroutine assert_eq_str(actual, expected, label)
    character(len=*), intent(in) :: actual, expected, label
    if (trim(actual) /= trim(expected)) then
      print *, "ASSERTION FAILED (", label, "): got '", trim(actual), "', expected '", trim(expected), "'"
      error stop 1
    end if
  end subroutine assert_eq_str

  subroutine assert_close(actual, expected, label)
    real(wp), intent(in) :: actual, expected
    character(len=*), intent(in) :: label
    if (abs(actual - expected) > 1.0e-12_wp * max(1.0_wp, abs(expected))) then
      print *, "ASSERTION FAILED (", label, "): got ", actual, ", expected ", expected
      error stop 1
    end if
  end subroutine assert_close

end program test_config
