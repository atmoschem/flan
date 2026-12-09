program main
  use iso_fortran_env, only: wp => real64
  use netcdf
  use io_manager, only: write_1d_netcdf, write_2d_netcdf, &
       write_3d_netcdf, write_4d_netcdf, read_1d_netcdf, read_2d_netcdf, &
       read_3d_netcdf, read_4d_netcdf, inquire_ndims, &
       example_csv_reader, logical_to_string, write_1d_text
  use tabular_driver, only: run_tabular_rts_inversion
  use inversion_solvers, only: solver_config_t, solver_result_t, run_inversion_solver

  implicit none

  integer :: ios, i, j
  character(len=512) :: config_file = "namelists/config.nml"

  ! --- Namelist Variables (with defaults) ---
  logical :: run_netcdf_test   = .false.
  logical :: add_bg            = .true.
  character(len=256) :: netcdf_filename       = "matrix_data.nc"
  character(len=256) :: hsp_output_file       = "hsp/hsp_output.txt"
  real(wp) :: obs_err_sd                      = 1.0_wp
  real(wp) :: model_err_sd                    = 1.0_wp
  real(wp) :: prior_err_sd                    = 0.5_wp
  real(wp) :: spatial_correlation_len         = 50.0_wp ! km
  real(wp) :: vertical_correlation_len        = 1.0_wp  ! grid levels (for 4D 3d_strato)
  real(wp) :: temporal_correlation_len        = 12.0_wp ! hours
  integer  :: time_resolution_hours           = 3
  character(len=256) :: sf_filename           = "nc/scaling_factors.nc"
  character(len=256) :: sf_3d_filename        = "nc/scaling_factors_3d.nc"
  character(len=256) :: post_flux_filename    = "nc/posterior_flux.nc"
  character(len=256) :: post_unc_3d_filename  = "posterior_uncertainty.nc"
  character(len=256) :: post_unc_2d_filename  = "nc/posterior_uncertainty_2d.nc"
  character(len=256) :: receptor_filename     = "receptors.csv"
  character(len=256) :: foot_lat              = "foot1lat"
  character(len=256) :: foot_lon              = "foot1lon"
  character(len=256) :: foot_name             = "foot1"
  character(len=256) :: prior_path            = "prior_anthro.nc"
  character(len=256) :: prior_name            = "anthro"
  character(len=256) :: prior_natural_path    = ""
  character(len=256) :: prior_natural_name    = ""
  character(len=256) :: prior_gas             = "gas"
  character(len=32)  :: coord_units           = "degrees"
  logical            :: use_prior_sf          = .false.
  character(len=256) :: prior_sf_path         = "nc/scaling_factors_3d.nc"
  character(len=32)  :: approach              = "surface_stilt" ! 'surface_stilt' | 'surface_hysplit' | '3d_strato' | 'tabular_rts'
  integer            :: surface_layer_index   = 1

  ! --- Modular Solver Namelist Variables (&inversion_config) ---
  character(len=32)  :: solver_method         = "cholesky"      ! 'cholesky' | 'pcg' | 'low_rank' | 'seq_kalman'
  real(wp)           :: pcg_tol               = 1.0e-8_wp
  integer            :: pcg_max_iter          = 500
  integer            :: n_probes              = 64
  integer            :: low_rank_ks           = 0
  integer            :: low_rank_kt           = 0
  real(wp)           :: low_rank_energy       = 0.99_wp
  integer            :: seq_batch_size        = 50
  real(wp)           :: seq_loc_radius        = 0.0_wp
  logical            :: use_lognormal         = .false.
  integer            :: gn_max_iter           = 10
  real(wp)           :: gn_tol                = 1.0e-5_wp

  ! --- Tabular RTS Namelist Variables (approach = 'tabular_rts') ---
  character(len=512) :: tabular_csv           = ""
  character(len=512) :: fc_csv                = ""
  character(len=64)  :: fc_col                = "FC_POH"
  character(len=512) :: hq_params_csv         = ""
  character(len=64)  :: obs_prefix            = "pm25_EE"
  character(len=256) :: receptor_list         = "CNA,EBO,IND,LFL,LCO,PUD,PAL,POH"
  character(len=256) :: sector_list           = "NE,NO,SO,SE"
  real(wp)           :: prior_unit_scale      = 1.0e-6_wp
  logical            :: drop_feb29            = .true.
  character(len=32)  :: state_mode            = "scaling_ar1" ! 'scaling_ar1' (FLAN) | 'flux_rw' (Fixed-Init KFAS)
  real(wp)           :: obs_rel_err           = 0.0_wp
  logical            :: auto_calibrate_chi2   = .false.
  logical            :: use_bias_state        = .false.
  real(wp)           :: phi_bias              = 0.77_wp
  real(wp)           :: bias_err_sd           = 1.0_wp
  character(len=512) :: output_dir            = "."
  character(len=128) :: run_tag               = "flan_run"

  ! --- Gridded Inversion Arrays ---
  real(wp), dimension(:,:,:),   allocatable :: foot_in
  real(wp), dimension(:,:,:,:), allocatable :: foot_in_4d
  real(wp), dimension(:),       allocatable :: lats, lons
  real(wp), dimension(:,:,:),   allocatable :: prior_in
  real(wp), dimension(:,:),     allocatable :: B_s, B_t
  real(wp), dimension(:),       allocatable :: hsp, r_diag
  real(wp), dimension(:,:),     allocatable :: h_mat
  real(wp), dimension(:),       allocatable :: xa, x_post
  real(wp), dimension(:,:),     allocatable :: sf_map
  real(wp), dimension(:,:,:),   allocatable :: post_flux, sf_map_3d, post_sd_3d
  real(wp), dimension(:,:,:,:), allocatable :: state_4d, post_sd_4d
  real(wp), dimension(:),       allocatable :: post_var, post_sd
  type(solver_config_t)                     :: solver_cfg
  type(solver_result_t)                     :: solver_res

  integer :: n_grid, n_obs, n_time, n_time_blocks, n_state
  integer :: foot_ndims, n_alt, nx, ny, n_horiz
  integer :: ix1, iy1, iz1, ix2, iy2, iz2, h_idx1, h_idx2
  real(wp) :: d_km, dy, dx, dz, obs_sd_i

  character(len=256), dimension(:), allocatable :: receptor_path
  real(wp), dimension(:), allocatable :: receptor_gas, receptor_bg, receptor_err
  integer, dimension(:), allocatable :: receptor_year, receptor_month, receptor_day, &
                                        receptor_hour, receptor_minute, receptor_second

  namelist /input_config/ receptor_filename, prior_path, prior_name, prior_gas, &
       prior_natural_path, prior_natural_name, foot_lat, foot_lon, foot_name
  namelist /output_config/ hsp_output_file, sf_filename, sf_3d_filename, &
       post_flux_filename, post_unc_3d_filename, post_unc_2d_filename
  namelist /model_config/ add_bg, obs_err_sd, model_err_sd, prior_err_sd, &
       spatial_correlation_len, vertical_correlation_len, temporal_correlation_len, &
       time_resolution_hours, coord_units, use_prior_sf, prior_sf_path, surface_layer_index
  namelist /inversion_config/ approach, solver_method, pcg_tol, pcg_max_iter, &
       n_probes, low_rank_ks, low_rank_kt, low_rank_energy, &
       seq_batch_size, seq_loc_radius, use_lognormal, gn_max_iter, gn_tol
  namelist /tabular_config/ tabular_csv, fc_csv, fc_col, hq_params_csv, &
       obs_prefix, receptor_list, sector_list, prior_unit_scale, drop_feb29, &
       state_mode, obs_rel_err, auto_calibrate_chi2, use_bias_state, &
       phi_bias, bias_err_sd, output_dir, run_tag
  namelist /test_config/ run_netcdf_test, netcdf_filename

  ! Optional CLI argument for custom namelist path
  if (command_argument_count() >= 1) then
    call get_command_argument(1, config_file)
  end if

  print *, "---------------------------------------------------"
  print *, "Reading configuration from '" // trim(config_file) // "'..."

  open(unit=10, file=trim(config_file), status="old", action="read", iostat=ios)
  if (ios /= 0) then
    print *, "ERROR: Could not open namelist file: " // trim(config_file)
    stop 1
  end if

  read(unit=10, nml=input_config, iostat=ios)
  rewind(10)
  read(unit=10, nml=output_config, iostat=ios)
  rewind(10)
  read(unit=10, nml=model_config, iostat=ios)
  rewind(10)
  read(unit=10, nml=test_config, iostat=ios)
  rewind(10)
  read(unit=10, nml=inversion_config, iostat=ios)
  rewind(10)
  read(unit=10, nml=tabular_config, iostat=ios)
  close(10)

  print *, "inversion_config: approach: " // trim(approach)
  print *, "inversion_config: solver_method: " // trim(solver_method)
  print *, "inversion_config: use_lognormal: " // logical_to_string(use_lognormal)

  ! ==================== BRANCH 1: TABULAR RTS MODE ====================
  if (trim(approach) == 'tabular_rts') then
    call run_tabular_rts_inversion( &
        tabular_csv, fc_csv, fc_col, hq_params_csv, &
        obs_prefix, receptor_list, sector_list, &
        prior_unit_scale, drop_feb29, &
        state_mode, prior_err_sd, temporal_correlation_len, time_resolution_hours, &
        obs_err_sd, model_err_sd, obs_rel_err, auto_calibrate_chi2, &
        use_bias_state, phi_bias, bias_err_sd, &
        output_dir, run_tag)
    stop 0
  end if

  ! ==================== BRANCH 2: GRIDDED 3D/4D MODES ====================
  print *, "input_config: receptor: " // trim(receptor_filename)
  print *, "input_config: prior: " // trim(prior_path)
  print *, "model_config: add_bg: " // logical_to_string(add_bg)
  print *, "model_config: spatial_corr: ", spatial_correlation_len
  print *, "model_config: temp_corr: ", temporal_correlation_len
  print *, "model_config: time_res_hours: ", time_resolution_hours
  print *, "model_config: coord_units: ", trim(coord_units)
  print *, "model_config: surface_layer_index: ", surface_layer_index
  print *, "model_config: use_prior_sf: ", use_prior_sf
  if (use_prior_sf) print *, "model_config: prior_sf_path: ", trim(prior_sf_path)

  if (trim(coord_units) == 'meters') then
    print *, " !!! WARNING: 'meters' selected. Coords in NetCDF MUST be in METERS. Euclidean distance will be used. !!!"
  else if (trim(coord_units) == 'degrees') then
    print *, " >>> 'degrees' selected. Haversine distance will be used. <<<"
  else
    print *, " ERROR: Invalid coord_units. Use 'degrees' or 'meters'."
    stop 1
  end if
  print *, "---------------------------------------------------"

  ! 2 --- Receptors ---
  call example_csv_reader(receptor_filename, &
                          receptor_year, receptor_month, receptor_day, &
                          receptor_hour, receptor_minute, receptor_second, &
                          receptor_path, receptor_gas, receptor_bg, receptor_err)
  print *, "Total receptors loaded: ", size(receptor_path)
  print *, "---------------------------------------------------"

  ! 3 --- Priors ---
  print *, "Reading prior components..."
  call read_3d_netcdf(prior_path, prior_in, prior_name)
  print *, "Anthro Prior dimensions (lon, lat, time): ", shape(prior_in)
  print *, "Anthro Prior sum: ", sum(prior_in)

  if (trim(prior_natural_path) /= "" .and. trim(prior_natural_path) /= "none") then
    print *, "Reading natural prior component: ", trim(prior_natural_path)
    block
      real(wp), dimension(:,:,:), allocatable :: prior_natural
      call read_3d_netcdf(prior_natural_path, prior_natural, prior_natural_name)
      if (any(shape(prior_natural) /= shape(prior_in))) then
        print *, "ERROR: Natural prior dimensions mismatch!"
        stop 1
      end if
      prior_in = prior_in + prior_natural
      print *, "Natural Prior sum: ", sum(prior_natural)
    end block
  end if
  print *, "Total Combined Prior sum: ", sum(prior_in)
  print *, "---------------------------------------------------"

  ! 4 --- Footprints ---
  print *, "Reading footprints"
  n_obs = size(receptor_path)
  allocate(hsp(n_obs))
  hsp = 0.0_wp

  call inquire_ndims(trim(receptor_path(1)), foot_name, foot_ndims)
  print *, "Footprint dimensionality: ", foot_ndims

  n_alt = 1
  if (foot_ndims == 4) then
    call read_4d_netcdf(trim(receptor_path(1)), foot_in_4d, foot_name)
    nx = size(foot_in_4d, 1)
    ny = size(foot_in_4d, 2)
    n_alt = size(foot_in_4d, 3)
    n_time_blocks = size(foot_in_4d, 4)
    print *, "  4D mode: nx=", nx, ", ny=", ny, ", n_alt=", n_alt, ", n_time_blocks=", n_time_blocks
    deallocate(foot_in_4d)
  else if (foot_ndims == 3) then
    call read_3d_netcdf(trim(receptor_path(1)), foot_in, foot_name)
    nx = size(foot_in, 1)
    ny = size(foot_in, 2)
    n_time_blocks = size(foot_in, 3)
    print *, "  3D mode: nx=", nx, ", ny=", ny, ", n_time_blocks=", n_time_blocks
    deallocate(foot_in)
  else
    print *, "ERROR: Unknown footprint dimensionality: ", foot_ndims
    stop 1
  end if

  if (trim(approach) == '3d_strato') then
    n_horiz = nx * ny
    n_grid  = n_horiz * n_alt
    print *, "  3d_strato: n_grid = ", n_grid, " (", nx, "x", ny, "x", n_alt, ")"
  else
    nx = size(prior_in, 1)
    ny = size(prior_in, 2)
    n_horiz = nx * ny
    n_grid  = n_horiz
    n_alt   = 1
    n_time_blocks = size(prior_in, 3)
    if (foot_ndims == 4) then
      print *, "  4D surface mode: will extract z-layer ", surface_layer_index
    end if
  end if

  n_state = n_grid * n_time_blocks
  if (n_state > 30000) then
    print *, "WARNING: State vector is massive (", n_state, ")."
    print *, "Dense B matrix would require approx ", real(n_state, wp)**2 * 8.0_wp / 1.0e9_wp, " GB (avoided via Kronecker)."
  end if
  print *, "State vector size (N_grid): ", n_grid
  print *, "Time blocks: ", n_time_blocks
  print *, "Total State Vector Size: ", n_state

  ! Initialize prior state vector xa
  allocate(xa(n_state))
  if (use_prior_sf .and. trim(prior_sf_path) /= "" .and. trim(approach) /= '3d_strato') then
    print *, "   > Loading prior scaling factors (Restart Mode) from: ", trim(prior_sf_path)
    block
      real(wp), allocatable :: sf_old(:,:,:)
      integer :: t
      allocate(sf_old(nx, ny, n_time_blocks))
      call read_3d_netcdf(prior_sf_path, sf_old, "scaling_factors")
      do t = 1, n_time_blocks - 1
        sf_old(:,:,t) = sf_old(:,:,t+1)
      end do
      sf_old(:,:,n_time_blocks) = 1.0_wp
      xa = reshape(sf_old, [n_state])
      deallocate(sf_old)
    end block
  else
    if (trim(approach) == '3d_strato') then
      xa = 0.0_wp
    else
      xa = 1.0_wp
    end if
  end if

  allocate(h_mat(n_obs, n_state))
  h_mat = 0.0_wp

  print *, "--- Step 1: Processing Footprints (Constructing H) ---"
  do i = 1, n_obs
    print *, "Processing footprint ", i, " : ", trim(receptor_path(i))
    call inquire_ndims(trim(receptor_path(i)), foot_name, foot_ndims)

    if (foot_ndims == 4) then
      call read_4d_netcdf(trim(receptor_path(i)), foot_in_4d, foot_name)
      call read_1d_netcdf(trim(receptor_path(i)), lats, foot_lat)
      call read_1d_netcdf(trim(receptor_path(i)), lons, foot_lon)

      select case(trim(approach))
      case('3d_strato')
        if (size(foot_in_4d) /= n_state) then
          print *, "ERROR: 4D footprint size mismatch with state vector!"
          stop 1
        end if
        h_mat(i, :) = reshape(foot_in_4d, [n_state])
      case default
        if (allocated(foot_in)) deallocate(foot_in)
        allocate(foot_in(size(foot_in_4d,1), size(foot_in_4d,2), size(foot_in_4d,4)))
        foot_in(:,:,:) = foot_in_4d(:,:,surface_layer_index,:)
        if (any(shape(foot_in) /= shape(prior_in))) then
          print *, "ERROR: Dimension mismatch between Footprint and Prior!"
          stop 1
        end if
        h_mat(i, :) = reshape(foot_in * prior_in, [n_state])
      end select
      deallocate(foot_in_4d)

    else if (foot_ndims == 3) then
      call read_3d_netcdf(trim(receptor_path(i)), foot_in, foot_name)
      call read_1d_netcdf(trim(receptor_path(i)), lats, foot_lat)
      call read_1d_netcdf(trim(receptor_path(i)), lons, foot_lon)

      if (trim(approach) /= '3d_strato' .and. any(shape(foot_in) /= shape(prior_in))) then
        print *, "ERROR: Dimension mismatch between Footprint and Prior!"
        stop 1
      end if

      select case(trim(approach))
      case('3d_strato')
        h_mat(i, :) = reshape(foot_in, [n_state])
      case default
        h_mat(i, :) = reshape(foot_in * prior_in, [n_state])
      end select
    else
      print *, "ERROR: Unknown footprint dimensionality: ", foot_ndims
      stop 1
    end if

    hsp(i) = dot_product(h_mat(i, :), xa)
  end do

  print *, "H matrix dimensions (n_obs, n_state): ", shape(h_mat)
  print *, "--- Step 2: Calculating Modeled Enhancements (HSP) ---"
  print *, "Enhancements " // trim(prior_gas) // " (ppb)"
  do i = 1, n_obs
    write(*, '(I4, A, F15.5)') i, " : ", hsp(i)
  end do

  print *, "---------------------------------------------------"
  if (add_bg) then
    print *, 'Adding background'
    hsp = hsp + receptor_bg
  else
    print *, "Skipping background."
  end if

  print *, "Writing hsp to: " // trim(hsp_output_file)
  call write_1d_text(hsp_output_file, hsp)

  ! 5b Variance Matrix R (FIXED: properly falls back to obs_err_sd if CSV error <= 0)
  print *, "---------------------------------------------------"
  print *, "Creating R matrix (measurement and model error covariance)"
  allocate(r_diag(n_obs))
  do i = 1, n_obs
    if (receptor_err(i) > 0.0_wp .and. receptor_err(i) == receptor_err(i)) then
      obs_sd_i = receptor_err(i)
    else
      obs_sd_i = obs_err_sd
    end if
    r_diag(i) = obs_sd_i**2 + model_err_sd**2
  end do
  print *, "R diagonal length (n_obs): ", n_obs
  print *, "R diagonal (first 5 elements): ", r_diag(1:min(5, n_obs))

  ! 5c Kalman Inversion (Implicit Kronecker)
  print *, "---------------------------------------------------"
  print *, "Performing Kalman Inversion..."
  print *, "Constructing B matrix components (Implicit Kronecker)"

  allocate(B_s(n_grid, n_grid))
  allocate(B_t(n_time_blocks, n_time_blocks))

  print *, "   > Building Temporal Covariance (B_t)..."
  do i = 1, n_time_blocks
    do j = 1, n_time_blocks
      B_t(i, j) = exp(-1.0_wp * abs(i - j) * real(time_resolution_hours, wp) / temporal_correlation_len)
    end do
  end do

  ! FIXED: Proper 3D (ix, iy, iz) indexing for both 2D grids (n_alt=1) and 4D 3d_strato (n_alt>1)
  print *, "   > Building Spatial Covariance (B_s)..."
  do i = 1, n_grid
    iz1    = (i - 1) / n_horiz + 1
    h_idx1 = mod(i - 1, n_horiz)
    iy1    = h_idx1 / nx + 1
    ix1    = mod(h_idx1, nx) + 1

    do j = 1, n_grid
      iz2    = (j - 1) / n_horiz + 1
      h_idx2 = mod(j - 1, n_horiz)
      iy2    = h_idx2 / nx + 1
      ix2    = mod(h_idx2, nx) + 1

      if (trim(coord_units) == 'degrees') then
        block
          real(wp) :: lat1, lat2, dlat, dlon, a, c
          real(wp), parameter :: PI = 3.141592653589793_wp
          real(wp), parameter :: R_EARTH = 6371.0_wp
          lat1 = lats(iy1) * PI / 180.0_wp
          lat2 = lats(iy2) * PI / 180.0_wp
          dlat = (lats(iy2) - lats(iy1)) * PI / 180.0_wp
          dlon = (lons(ix2) - lons(ix1)) * PI / 180.0_wp
          a = sin(dlat / 2.0_wp)**2 + cos(lat1) * cos(lat2) * sin(dlon / 2.0_wp)**2
          c = 2.0_wp * atan2(sqrt(a), sqrt(max(1.0_wp - a, 0.0_wp)))
          d_km = R_EARTH * c
        end block
      else
        dy = lats(iy1) - lats(iy2)
        dx = lons(ix1) - lons(ix2)
        d_km = sqrt(dx**2 + dy**2) / 1000.0_wp
      end if

      dz = abs(real(iz1 - iz2, wp))
      if (n_alt > 1 .and. vertical_correlation_len > 0.0_wp) then
        B_s(i, j) = (prior_err_sd**2) * exp(-d_km / spatial_correlation_len) * &
                    exp(-dz / vertical_correlation_len)
      else if (n_alt > 1) then
        B_s(i, j) = merge((prior_err_sd**2) * exp(-d_km / spatial_correlation_len), 0.0_wp, iz1 == iz2)
      else
        B_s(i, j) = (prior_err_sd**2) * exp(-d_km / spatial_correlation_len)
      end if
    end do
  end do

  ! 5c Modular Inversion Solver
  solver_cfg%method          = solver_method
  solver_cfg%pcg_tol         = pcg_tol
  solver_cfg%pcg_max_iter    = pcg_max_iter
  solver_cfg%n_probes        = n_probes
  solver_cfg%low_rank_ks     = low_rank_ks
  solver_cfg%low_rank_kt     = low_rank_kt
  solver_cfg%low_rank_energy = low_rank_energy
  solver_cfg%seq_batch_size  = seq_batch_size
  solver_cfg%seq_loc_radius  = seq_loc_radius
  solver_cfg%temp_corr_len   = temporal_correlation_len
  solver_cfg%time_res_hours  = time_resolution_hours
  solver_cfg%use_lognormal   = use_lognormal
  solver_cfg%gn_max_iter     = gn_max_iter
  solver_cfg%gn_tol          = gn_tol
  solver_cfg%verbose         = .true.

  print *, "--- Step 3-5: Running Modular Inversion Solver (" // trim(solver_method) // ") ---"
  call run_inversion_solver(h_mat, B_s, B_t, r_diag, receptor_gas, receptor_bg, xa, add_bg, &
                            solver_cfg, solver_res)

  allocate(x_post(n_state), post_var(n_state), post_sd(n_state))
  x_post   = solver_res%x_post
  post_var = solver_res%post_var
  post_sd  = solver_res%post_sd

  print *, "Posterior state x_post size: ", size(x_post)
  print *, "Posterior state range: ", minval(x_post), " to ", maxval(x_post)
  print *, "Average posterior state: ", sum(x_post) / real(n_state, wp)

  ! 5d Save Posterior Outputs (FIXED: handles both 3D surface and 4D 3d_strato + configurable paths)
  print *, "---------------------------------------------------"
  print *, "Saving posterior outputs..."

  if (trim(approach) == '3d_strato' .and. n_alt > 1) then
    allocate(state_4d(nx, ny, n_alt, n_time_blocks))
    state_4d = reshape(x_post, shape(state_4d))
    print *, "Writing 4D posterior emission mass to: " // trim(post_flux_filename)
    call write_4d_netcdf(post_flux_filename, state_4d, prior_gas)

    allocate(sf_map(nx, ny))
    sf_map = sum(sum(state_4d, dim=4), dim=3)
    print *, "Writing 2D column-integrated emission mass to: " // trim(sf_filename)
    call write_2d_netcdf(sf_filename, sf_map, prior_gas)
  else
    allocate(sf_map_3d(nx, ny, n_time_blocks))
    sf_map_3d = reshape(x_post, shape(sf_map_3d))

    if (trim(approach) == '3d_strato') then
      print *, "Writing 3D posterior emission mass to: " // trim(post_flux_filename)
      call write_3d_netcdf(post_flux_filename, sf_map_3d, prior_gas)
      allocate(sf_map(nx, ny))
      sf_map = sum(sf_map_3d, dim=3)
      print *, "Writing 2D time-integrated emission mass to: " // trim(sf_filename)
      call write_2d_netcdf(sf_filename, sf_map, prior_gas)
    else
      print *, "Writing 3D scaling factors to: " // trim(sf_3d_filename)
      call write_3d_netcdf(sf_3d_filename, sf_map_3d, "scaling_factors")

      allocate(sf_map(nx, ny))
      sf_map = sum(sf_map_3d, dim=3) / real(n_time_blocks, wp)
      print *, "Writing 2D scaling factors to: " // trim(sf_filename)
      call write_2d_netcdf(sf_filename, sf_map, "scaling_factors")

      n_time = size(prior_in, 3)
      allocate(post_flux(nx, ny, n_time))
      print *, "--- Step 6: Calculating Posterior Fluxes ---"
      do i = 1, n_time
        post_flux(:, :, i) = prior_in(:, :, i) * sf_map_3d(:, :, i)
      end do
      print *, "Average posterior flux: ", sum(post_flux) / real(size(post_flux), wp)
      print *, "Writing posterior flux to: " // trim(post_flux_filename)
      call write_3d_netcdf(post_flux_filename, post_flux, prior_gas)
    end if
  end if

  ! 5e Posterior Uncertainty (computed by modular inversion solver)
  print *, "---------------------------------------------------"
  print *, "Saving Posterior Uncertainty..."
  print *, "Posterior SD range: ", minval(post_sd), maxval(post_sd)
  print *, "Prior SD was: ", prior_err_sd

  if (trim(approach) == '3d_strato' .and. n_alt > 1) then
    allocate(post_sd_4d(nx, ny, n_alt, n_time_blocks))
    post_sd_4d = reshape(post_sd, shape(post_sd_4d))
    print *, "Writing 4D posterior uncertainty to: " // trim(post_unc_3d_filename)
    call write_4d_netcdf(post_unc_3d_filename, post_sd_4d, "posterior_uncertainty")
    if (allocated(sf_map)) deallocate(sf_map)
    allocate(sf_map(nx, ny))
    sf_map = sum(sum(post_sd_4d, dim=4), dim=3) / real(n_alt * n_time_blocks, wp)
    print *, "Writing 2D average posterior uncertainty to: " // trim(post_unc_2d_filename)
    call write_2d_netcdf(post_unc_2d_filename, sf_map, "posterior_uncertainty")
  else
    allocate(post_sd_3d(nx, ny, n_time_blocks))
    post_sd_3d = reshape(post_sd, shape(post_sd_3d))
    print *, "Writing 3D posterior uncertainty to: " // trim(post_unc_3d_filename)
    call write_3d_netcdf(post_unc_3d_filename, post_sd_3d, "posterior_uncertainty")
    if (allocated(sf_map)) deallocate(sf_map)
    allocate(sf_map(nx, ny))
    sf_map = sum(post_sd_3d, dim=3) / real(n_time_blocks, wp)
    print *, "Writing 2D average posterior uncertainty to: " // trim(post_unc_2d_filename)
    call write_2d_netcdf(post_unc_2d_filename, sf_map, "posterior_uncertainty")
  end if

  ! --- Step 7: Chi-Square Diagnostic (computed by modular inversion solver) ---
  print *, "---------------------------------------------------"
  print *, "Chi-Square Diagnostic Results:"
  print *, "  Observations (n_obs):       ", n_obs
  print *, "  State Vector (n_state):      ", n_state
  print *, "  Observation Cost (J_obs):   ", solver_res%cost_obs
  print *, "  Prior Cost (J_prior):       ", solver_res%cost_prior
  print *, "  Total Cost (J_total):       ", solver_res%chi2_total
  print *, "  Reduced Chi-Square (avg):   ", solver_res%chi2_red
  print *, "    (Ideally close to 1.0)"

  if (solver_res%chi2_red > 2.0_wp) then
    print *, "  WARNING: Chi-Square high. Your errors (R or B) may be underestimated."
  else if (solver_res%chi2_red < 0.5_wp) then
    print *, "  WARNING: Chi-Square low. Your errors (R or B) may be overestimated."
  end if

end program main
