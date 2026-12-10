module config_mod
  use iso_fortran_env, only: wp => real64
  use tomlf, only: toml_table, toml_array, toml_key, toml_error, toml_stat, &
                   toml_load, toml_loads, get_value, len
  use inversion_solvers, only: solver_config_t
  implicit none
  private

  public :: flan_config_t
  public :: init_flan_config
  public :: load_flan_config
  public :: load_flan_config_string
  public :: to_solver_config

  type :: flan_config_t
    ! --- [input] ---
    character(len=:), allocatable :: receptor_filename
    character(len=:), allocatable :: prior_path
    character(len=:), allocatable :: prior_name
    character(len=:), allocatable :: prior_natural_path
    character(len=:), allocatable :: prior_natural_name
    character(len=:), allocatable :: prior_gas
    character(len=:), allocatable :: foot_lat
    character(len=:), allocatable :: foot_lon
    character(len=:), allocatable :: foot_name

    ! --- [output] ---
    character(len=:), allocatable :: hsp_output_file
    character(len=:), allocatable :: sf_filename
    character(len=:), allocatable :: sf_3d_filename
    character(len=:), allocatable :: post_flux_filename
    character(len=:), allocatable :: post_unc_3d_filename
    character(len=:), allocatable :: post_unc_2d_filename

    ! --- [model] ---
    logical  :: add_bg                   = .true.
    real(wp) :: obs_err_sd               = 1.0_wp
    real(wp) :: model_err_sd             = 1.0_wp
    real(wp) :: prior_err_sd             = 0.5_wp
    real(wp) :: spatial_correlation_len  = 50.0_wp  ! km
    real(wp) :: vertical_correlation_len = 1.0_wp   ! grid levels (for 4D 3d_strato)
    real(wp) :: temporal_correlation_len = 12.0_wp  ! hours
    integer  :: time_resolution_hours    = 3
    character(len=:), allocatable :: coord_units
    integer  :: surface_layer_index      = 1
    logical  :: use_prior_sf             = .false.
    character(len=:), allocatable :: prior_sf_path

    ! --- [inversion] ---
    character(len=:), allocatable :: approach
    character(len=:), allocatable :: solver_method
    real(wp) :: pcg_tol         = 1.0e-8_wp
    integer  :: pcg_max_iter    = 500
    integer  :: n_probes        = 64
    integer  :: low_rank_ks     = 0
    integer  :: low_rank_kt     = 0
    real(wp) :: low_rank_energy = 0.99_wp
    integer  :: seq_batch_size  = 50
    real(wp) :: seq_loc_radius  = 0.0_wp
    logical  :: use_lognormal   = .false.
    integer  :: gn_max_iter     = 10
    real(wp) :: gn_tol          = 1.0e-5_wp

    ! --- [tabular] ---
    character(len=:), allocatable :: tabular_csv
    character(len=:), allocatable :: fc_csv
    character(len=:), allocatable :: fc_col
    character(len=:), allocatable :: hq_params_csv
    character(len=:), allocatable :: obs_prefix
    character(len=:), allocatable :: receptor_list
    character(len=:), allocatable :: sector_list
    real(wp) :: prior_unit_scale    = 1.0e-6_wp
    logical  :: drop_feb29          = .true.
    character(len=:), allocatable :: state_mode
    real(wp) :: obs_rel_err         = 0.0_wp
    logical  :: auto_calibrate_chi2 = .false.
    logical  :: use_bias_state      = .false.
    real(wp) :: phi_bias            = 0.77_wp
    real(wp) :: bias_err_sd         = 1.0_wp
    character(len=:), allocatable :: output_dir
    character(len=:), allocatable :: run_tag

    ! --- [test] ---
    logical :: run_netcdf_test = .false.
    character(len=:), allocatable :: netcdf_filename
  end type flan_config_t

contains

  subroutine init_flan_config(cfg)
    type(flan_config_t), intent(out) :: cfg

    ! [input]
    cfg%receptor_filename  = "receptors.csv"
    cfg%prior_path         = "prior_anthro.nc"
    cfg%prior_name         = "anthro"
    cfg%prior_natural_path = ""
    cfg%prior_natural_name = ""
    cfg%prior_gas          = "gas"
    cfg%foot_lat           = "foot1lat"
    cfg%foot_lon           = "foot1lon"
    cfg%foot_name          = "foot1"

    ! [output]
    cfg%hsp_output_file      = "hsp/hsp_output.txt"
    cfg%sf_filename          = "nc/scaling_factors.nc"
    cfg%sf_3d_filename       = "nc/scaling_factors_3d.nc"
    cfg%post_flux_filename   = "nc/posterior_flux.nc"
    cfg%post_unc_3d_filename = "posterior_uncertainty.nc"
    cfg%post_unc_2d_filename = "nc/posterior_uncertainty_2d.nc"

    ! [model]
    cfg%add_bg                   = .true.
    cfg%obs_err_sd               = 1.0_wp
    cfg%model_err_sd             = 1.0_wp
    cfg%prior_err_sd             = 0.5_wp
    cfg%spatial_correlation_len  = 50.0_wp
    cfg%vertical_correlation_len = 1.0_wp
    cfg%temporal_correlation_len = 12.0_wp
    cfg%time_resolution_hours    = 3
    cfg%coord_units              = "degrees"
    cfg%surface_layer_index      = 1
    cfg%use_prior_sf             = .false.
    cfg%prior_sf_path            = "nc/scaling_factors_3d.nc"

    ! [inversion]
    cfg%approach        = "surface_stilt"
    cfg%solver_method   = "cholesky"
    cfg%pcg_tol         = 1.0e-8_wp
    cfg%pcg_max_iter    = 500
    cfg%n_probes        = 64
    cfg%low_rank_ks     = 0
    cfg%low_rank_kt     = 0
    cfg%low_rank_energy = 0.99_wp
    cfg%seq_batch_size  = 50
    cfg%seq_loc_radius  = 0.0_wp
    cfg%use_lognormal   = .false.
    cfg%gn_max_iter     = 10
    cfg%gn_tol          = 1.0e-5_wp

    ! [tabular]
    cfg%tabular_csv         = ""
    cfg%fc_csv              = ""
    cfg%fc_col              = "FC_POH"
    cfg%hq_params_csv       = ""
    cfg%obs_prefix          = "pm25_EE"
    cfg%receptor_list       = "CNA,EBO,IND,LFL,LCO,PUD,PAL,POH"
    cfg%sector_list         = "NE,NO,SO,SE"
    cfg%prior_unit_scale    = 1.0e-6_wp
    cfg%drop_feb29          = .true.
    cfg%state_mode          = "scaling_ar1"
    cfg%obs_rel_err         = 0.0_wp
    cfg%auto_calibrate_chi2 = .false.
    cfg%use_bias_state      = .false.
    cfg%phi_bias            = 0.77_wp
    cfg%bias_err_sd         = 1.0_wp
    cfg%output_dir          = "."
    cfg%run_tag             = "flan_run"

    ! [test]
    cfg%run_netcdf_test = .false.
    cfg%netcdf_filename = "matrix_data.nc"
  end subroutine init_flan_config

  function to_solver_config(cfg, verbose) result(scfg)
    type(flan_config_t), intent(in) :: cfg
    logical, intent(in), optional   :: verbose
    type(solver_config_t)           :: scfg

    scfg%method          = cfg%solver_method
    scfg%pcg_tol         = cfg%pcg_tol
    scfg%pcg_max_iter    = cfg%pcg_max_iter
    scfg%n_probes        = cfg%n_probes
    scfg%low_rank_ks     = cfg%low_rank_ks
    scfg%low_rank_kt     = cfg%low_rank_kt
    scfg%low_rank_energy = cfg%low_rank_energy
    scfg%seq_batch_size  = cfg%seq_batch_size
    scfg%seq_loc_radius  = cfg%seq_loc_radius
    scfg%temp_corr_len   = cfg%temporal_correlation_len
    scfg%time_res_hours  = cfg%time_resolution_hours
    scfg%use_lognormal   = cfg%use_lognormal
    scfg%gn_max_iter     = cfg%gn_max_iter
    scfg%gn_tol          = cfg%gn_tol
    if (present(verbose)) then
      scfg%verbose = verbose
    else
      scfg%verbose = .true.
    end if
  end function to_solver_config

  subroutine load_flan_config(filename, cfg, err_msg)
    character(len=*), intent(in)               :: filename
    type(flan_config_t), intent(out)           :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    type(toml_table), allocatable :: table
    type(toml_error), allocatable :: parse_err
    logical :: exists

    call init_flan_config(cfg)

    inquire(file=trim(filename), exist=exists)
    if (.not. exists) then
      err_msg = "Configuration file not found: " // trim(filename)
      return
    end if

    call toml_load(table, trim(filename), error=parse_err)
    if (allocated(parse_err)) then
      err_msg = "Failed to parse TOML file '" // trim(filename) // "': " // parse_err%message
      return
    end if
    if (.not. allocated(table)) then
      err_msg = "Failed to parse TOML file: " // trim(filename)
      return
    end if

    call parse_config_table(table, cfg, err_msg)
    call table%destroy()
  end subroutine load_flan_config

  subroutine load_flan_config_string(toml_str, cfg, err_msg)
    character(len=*), intent(in)               :: toml_str
    type(flan_config_t), intent(out)           :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    type(toml_table), allocatable :: table
    type(toml_error), allocatable :: parse_err

    call init_flan_config(cfg)

    call toml_loads(table, toml_str, error=parse_err)
    if (allocated(parse_err)) then
      err_msg = "Failed to parse TOML configuration: " // parse_err%message
      return
    end if
    if (.not. allocated(table)) then
      err_msg = "Failed to parse TOML configuration."
      return
    end if

    call parse_config_table(table, cfg, err_msg)
    call table%destroy()
  end subroutine load_flan_config_string

  subroutine parse_config_table(root, cfg, err_msg)
    type(toml_table), intent(inout)            :: root
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    type(toml_table), pointer :: child
    integer :: stat

    call check_allowed_keys(root, "", [ &
      character(len=16) :: "input", "output", "model", "inversion", "tabular", "test" &
    ], err_msg)
    if (allocated(err_msg)) return

    ! [input]
    call get_opt_table(root, "input", child, stat, err_msg)
    if (allocated(err_msg)) return
    if (associated(child)) then
      call parse_input_section(child, cfg, err_msg)
      if (allocated(err_msg)) return
    end if

    ! [output]
    call get_opt_table(root, "output", child, stat, err_msg)
    if (allocated(err_msg)) return
    if (associated(child)) then
      call parse_output_section(child, cfg, err_msg)
      if (allocated(err_msg)) return
    end if

    ! [model]
    call get_opt_table(root, "model", child, stat, err_msg)
    if (allocated(err_msg)) return
    if (associated(child)) then
      call parse_model_section(child, cfg, err_msg)
      if (allocated(err_msg)) return
    end if

    ! [inversion]
    call get_opt_table(root, "inversion", child, stat, err_msg)
    if (allocated(err_msg)) return
    if (associated(child)) then
      call parse_inversion_section(child, cfg, err_msg)
      if (allocated(err_msg)) return
    end if

    ! [tabular]
    call get_opt_table(root, "tabular", child, stat, err_msg)
    if (allocated(err_msg)) return
    if (associated(child)) then
      call parse_tabular_section(child, cfg, err_msg)
      if (allocated(err_msg)) return
    end if

    ! [test]
    call get_opt_table(root, "test", child, stat, err_msg)
    if (allocated(err_msg)) return
    if (associated(child)) then
      call parse_test_section(child, cfg, err_msg)
      if (allocated(err_msg)) return
    end if

    call validate_config(cfg, err_msg)
  end subroutine parse_config_table

  subroutine parse_input_section(tbl, cfg, err_msg)
    type(toml_table), intent(inout)            :: tbl
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    call check_allowed_keys(tbl, "input", [ character(len=24) :: &
      "receptor_filename", "prior_path", "prior_name", &
      "prior_natural_path", "prior_natural_name", "prior_gas", &
      "foot_lat", "foot_lon", "foot_name" ], err_msg)
    if (allocated(err_msg)) return

    call read_opt_string(tbl, "input", "receptor_filename",  cfg%receptor_filename,  err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "prior_path",         cfg%prior_path,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "prior_name",         cfg%prior_name,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "prior_natural_path", cfg%prior_natural_path, err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "prior_natural_name", cfg%prior_natural_name, err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "prior_gas",          cfg%prior_gas,          err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "foot_lat",           cfg%foot_lat,           err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "foot_lon",           cfg%foot_lon,           err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "input", "foot_name",          cfg%foot_name,          err_msg)
  end subroutine parse_input_section

  subroutine parse_output_section(tbl, cfg, err_msg)
    type(toml_table), intent(inout)            :: tbl
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    call check_allowed_keys(tbl, "output", [ character(len=24) :: &
      "hsp_output_file", "sf_filename", "sf_3d_filename", &
      "post_flux_filename", "post_unc_3d_filename", "post_unc_2d_filename" ], err_msg)
    if (allocated(err_msg)) return

    call read_opt_string(tbl, "output", "hsp_output_file",      cfg%hsp_output_file,      err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "output", "sf_filename",          cfg%sf_filename,          err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "output", "sf_3d_filename",       cfg%sf_3d_filename,       err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "output", "post_flux_filename",   cfg%post_flux_filename,   err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "output", "post_unc_3d_filename", cfg%post_unc_3d_filename, err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "output", "post_unc_2d_filename", cfg%post_unc_2d_filename, err_msg)
  end subroutine parse_output_section

  subroutine parse_model_section(tbl, cfg, err_msg)
    type(toml_table), intent(inout)            :: tbl
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    call check_allowed_keys(tbl, "model", [ character(len=28) :: &
      "add_bg", "obs_err_sd", "model_err_sd", "prior_err_sd", &
      "spatial_correlation_len", "vertical_correlation_len", &
      "temporal_correlation_len", "time_resolution_hours", &
      "coord_units", "surface_layer_index", "use_prior_sf", "prior_sf_path" ], err_msg)
    if (allocated(err_msg)) return

    call read_opt_bool(tbl,   "model", "add_bg",                   cfg%add_bg,                   err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "model", "obs_err_sd",               cfg%obs_err_sd,               err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "model", "model_err_sd",             cfg%model_err_sd,             err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "model", "prior_err_sd",             cfg%prior_err_sd,             err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "model", "spatial_correlation_len",  cfg%spatial_correlation_len,  err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "model", "vertical_correlation_len", cfg%vertical_correlation_len, err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "model", "temporal_correlation_len", cfg%temporal_correlation_len, err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "model", "time_resolution_hours",    cfg%time_resolution_hours,    err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "model", "coord_units",              cfg%coord_units,              err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "model", "surface_layer_index",      cfg%surface_layer_index,      err_msg)
    if (allocated(err_msg)) return
    call read_opt_bool(tbl,   "model", "use_prior_sf",             cfg%use_prior_sf,             err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "model", "prior_sf_path",            cfg%prior_sf_path,            err_msg)
  end subroutine parse_model_section

  subroutine parse_inversion_section(tbl, cfg, err_msg)
    type(toml_table), intent(inout)            :: tbl
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    call check_allowed_keys(tbl, "inversion", [ character(len=20) :: &
      "approach", "solver_method", "pcg_tol", "pcg_max_iter", "n_probes", &
      "low_rank_ks", "low_rank_kt", "low_rank_energy", &
      "seq_batch_size", "seq_loc_radius", "use_lognormal", &
      "gn_max_iter", "gn_tol" ], err_msg)
    if (allocated(err_msg)) return

    call read_opt_string(tbl, "inversion", "approach",        cfg%approach,        err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "inversion", "solver_method",   cfg%solver_method,   err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "inversion", "pcg_tol",         cfg%pcg_tol,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "inversion", "pcg_max_iter",    cfg%pcg_max_iter,    err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "inversion", "n_probes",        cfg%n_probes,        err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "inversion", "low_rank_ks",     cfg%low_rank_ks,     err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "inversion", "low_rank_kt",     cfg%low_rank_kt,     err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "inversion", "low_rank_energy", cfg%low_rank_energy, err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "inversion", "seq_batch_size",  cfg%seq_batch_size,  err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "inversion", "seq_loc_radius",  cfg%seq_loc_radius,  err_msg)
    if (allocated(err_msg)) return
    call read_opt_bool(tbl,   "inversion", "use_lognormal",   cfg%use_lognormal,   err_msg)
    if (allocated(err_msg)) return
    call read_opt_int(tbl,    "inversion", "gn_max_iter",     cfg%gn_max_iter,     err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "inversion", "gn_tol",          cfg%gn_tol,          err_msg)
  end subroutine parse_inversion_section

  subroutine parse_tabular_section(tbl, cfg, err_msg)
    type(toml_table), intent(inout)            :: tbl
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    call check_allowed_keys(tbl, "tabular", [ character(len=24) :: &
      "tabular_csv", "fc_csv", "fc_col", "hq_params_csv", "obs_prefix", &
      "receptors", "sectors", "prior_unit_scale", "drop_feb29", &
      "state_mode", "obs_rel_err", "auto_calibrate_chi2", "use_bias_state", &
      "phi_bias", "bias_err_sd", "output_dir", "run_tag" ], err_msg)
    if (allocated(err_msg)) return

    call read_opt_string(tbl, "tabular", "tabular_csv",         cfg%tabular_csv,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "fc_csv",              cfg%fc_csv,              err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "fc_col",              cfg%fc_col,              err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "hq_params_csv",       cfg%hq_params_csv,       err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "obs_prefix",          cfg%obs_prefix,          err_msg)
    if (allocated(err_msg)) return
    call read_opt_string_array_csv(tbl, "tabular", "receptors", cfg%receptor_list,       err_msg)
    if (allocated(err_msg)) return
    call read_opt_string_array_csv(tbl, "tabular", "sectors",   cfg%sector_list,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "tabular", "prior_unit_scale",    cfg%prior_unit_scale,    err_msg)
    if (allocated(err_msg)) return
    call read_opt_bool(tbl,   "tabular", "drop_feb29",          cfg%drop_feb29,          err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "state_mode",          cfg%state_mode,          err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "tabular", "obs_rel_err",         cfg%obs_rel_err,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_bool(tbl,   "tabular", "auto_calibrate_chi2", cfg%auto_calibrate_chi2, err_msg)
    if (allocated(err_msg)) return
    call read_opt_bool(tbl,   "tabular", "use_bias_state",      cfg%use_bias_state,      err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "tabular", "phi_bias",            cfg%phi_bias,            err_msg)
    if (allocated(err_msg)) return
    call read_opt_real(tbl,   "tabular", "bias_err_sd",         cfg%bias_err_sd,         err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "output_dir",          cfg%output_dir,          err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "tabular", "run_tag",             cfg%run_tag,             err_msg)
  end subroutine parse_tabular_section

  subroutine parse_test_section(tbl, cfg, err_msg)
    type(toml_table), intent(inout)            :: tbl
    type(flan_config_t), intent(inout)         :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    call check_allowed_keys(tbl, "test", [ character(len=20) :: &
      "run_netcdf_test", "netcdf_filename" ], err_msg)
    if (allocated(err_msg)) return

    call read_opt_bool(tbl,   "test", "run_netcdf_test", cfg%run_netcdf_test, err_msg)
    if (allocated(err_msg)) return
    call read_opt_string(tbl, "test", "netcdf_filename", cfg%netcdf_filename, err_msg)
  end subroutine parse_test_section

  subroutine validate_config(cfg, err_msg)
    type(flan_config_t), intent(in)            :: cfg
    character(len=:), allocatable, intent(out) :: err_msg

    select case (trim(cfg%approach))
    case ("surface_stilt", "surface_hysplit", "3d_strato", "tabular_rts")
      ! valid
    case default
      err_msg = "Invalid [inversion].approach: '" // trim(cfg%approach) // &
                "'. Use 'surface_stilt', 'surface_hysplit', '3d_strato', or 'tabular_rts'."
      return
    end select

    select case (trim(cfg%solver_method))
    case ("cholesky", "pcg", "low_rank", "seq_kalman")
      ! valid
    case default
      err_msg = "Invalid [inversion].solver_method: '" // trim(cfg%solver_method) // &
                "'. Use 'cholesky', 'pcg', 'low_rank', or 'seq_kalman'."
      return
    end select

    select case (trim(cfg%coord_units))
    case ("degrees", "meters")
      ! valid
    case default
      err_msg = "Invalid [model].coord_units: '" // trim(cfg%coord_units) // &
                "'. Use 'degrees' or 'meters'."
      return
    end select

    select case (trim(cfg%state_mode))
    case ("scaling_ar1", "flux_rw")
      ! valid
    case default
      err_msg = "Invalid [tabular].state_mode: '" // trim(cfg%state_mode) // &
                "'. Use 'scaling_ar1' or 'flux_rw'."
      return
    end select
  end subroutine validate_config

  ! ==================== Internal TOML Helpers ====================

  subroutine get_opt_table(root, name, ptr, stat, err_msg)
    type(toml_table), intent(inout)            :: root
    character(len=*), intent(in)               :: name
    type(toml_table), pointer, intent(out)     :: ptr
    integer, intent(out)                       :: stat
    character(len=:), allocatable, intent(out) :: err_msg

    nullify(ptr)
    call get_value(root, name, ptr, requested=.false., stat=stat)
    if (stat /= toml_stat%success) then
      err_msg = "Expected table section '[" // name // "]' in TOML configuration."
    end if
  end subroutine get_opt_table

  subroutine check_allowed_keys(tbl, section, allowed, err_msg)
    type(toml_table), intent(inout)            :: tbl
    character(len=*), intent(in)               :: section
    character(len=*), intent(in)               :: allowed(:)
    character(len=:), allocatable, intent(out) :: err_msg

    type(toml_key), allocatable :: keys(:)
    integer :: i, j
    logical :: found

    call tbl%get_keys(keys)
    if (.not. allocated(keys)) return

    do i = 1, size(keys)
      found = .false.
      do j = 1, size(allowed)
        if (keys(i)%key == trim(allowed(j))) then
          found = .true.
          exit
        end if
      end do
      if (.not. found) then
        if (len_trim(section) == 0) then
          err_msg = "Unknown top-level key or section in TOML config: '" // keys(i)%key // "'"
        else
          err_msg = "Unknown key in [" // section // "]: '" // keys(i)%key // "'"
        end if
        return
      end if
    end do
  end subroutine check_allowed_keys

  subroutine read_opt_string(tbl, section, key, val, err_msg)
    type(toml_table), intent(inout)               :: tbl
    character(len=*), intent(in)                  :: section, key
    character(len=:), allocatable, intent(inout)  :: val
    character(len=:), allocatable, intent(out)    :: err_msg

    character(len=:), allocatable :: tmp
    integer :: stat

    if (.not. tbl%has_key(key)) return
    call get_value(tbl, key, tmp, stat=stat)
    if (stat /= toml_stat%success) then
      err_msg = "Expected string value for [" // section // "]." // key
      return
    end if
    val = tmp
  end subroutine read_opt_string

  subroutine read_opt_real(tbl, section, key, val, err_msg)
    type(toml_table), intent(inout)            :: tbl
    character(len=*), intent(in)               :: section, key
    real(wp), intent(inout)                    :: val
    character(len=:), allocatable, intent(out) :: err_msg

    real(wp) :: tmp
    integer :: stat

    if (.not. tbl%has_key(key)) return
    call get_value(tbl, key, tmp, stat=stat)
    if (stat /= toml_stat%success) then
      err_msg = "Expected numeric value for [" // section // "]." // key
      return
    end if
    val = tmp
  end subroutine read_opt_real

  subroutine read_opt_int(tbl, section, key, val, err_msg)
    type(toml_table), intent(inout)            :: tbl
    character(len=*), intent(in)               :: section, key
    integer, intent(inout)                     :: val
    character(len=:), allocatable, intent(out) :: err_msg

    integer :: tmp, stat

    if (.not. tbl%has_key(key)) return
    call get_value(tbl, key, tmp, stat=stat)
    if (stat /= toml_stat%success) then
      err_msg = "Expected integer value for [" // section // "]." // key
      return
    end if
    val = tmp
  end subroutine read_opt_int

  subroutine read_opt_bool(tbl, section, key, val, err_msg)
    type(toml_table), intent(inout)            :: tbl
    character(len=*), intent(in)               :: section, key
    logical, intent(inout)                     :: val
    character(len=:), allocatable, intent(out) :: err_msg

    logical :: tmp
    integer :: stat

    if (.not. tbl%has_key(key)) return
    call get_value(tbl, key, tmp, stat=stat)
    if (stat /= toml_stat%success) then
      err_msg = "Expected boolean value for [" // section // "]." // key
      return
    end if
    val = tmp
  end subroutine read_opt_bool

  subroutine read_opt_string_array_csv(tbl, section, key, csv_out, err_msg)
    type(toml_table), intent(inout)              :: tbl
    character(len=*), intent(in)                 :: section, key
    character(len=:), allocatable, intent(inout) :: csv_out
    character(len=:), allocatable, intent(out)   :: err_msg

    type(toml_array), pointer :: arr
    character(len=:), allocatable :: elem, joined
    integer :: i, n, stat

    if (.not. tbl%has_key(key)) return

    nullify(arr)
    call get_value(tbl, key, arr, requested=.false., stat=stat)
    if (stat /= toml_stat%success .or. .not. associated(arr)) then
      err_msg = "Expected array of strings for [" // section // "]." // key
      return
    end if

    n = len(arr)
    if (n <= 0) then
      err_msg = "Array [" // section // "]." // key // " must not be empty."
      return
    end if

    joined = ""
    do i = 1, n
      call get_value(arr, i, elem, stat=stat)
      if (stat /= toml_stat%success) then
        err_msg = "Expected string elements in [" // section // "]." // key
        return
      end if
      if (len_trim(elem) == 0) then
        err_msg = "Empty string element in [" // section // "]." // key
        return
      end if
      if (i == 1) then
        joined = trim(adjustl(elem))
      else
        joined = joined // "," // trim(adjustl(elem))
      end if
    end do

    csv_out = joined
  end subroutine read_opt_string_array_csv

end module config_mod
