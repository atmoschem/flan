program main
  use iso_fortran_env, only: wp => real64
  use netcdf
  use io_manager, only: write_1d_netcdf, write_2d_netcdf, &
       write_3d_netcdf, write_4d_netcdf, read_1d_netcdf, read_2d_netcdf, &
       read_3d_netcdf, read_4d_netcdf, inquire_ndims, &
       example_csv_reader, logical_to_string, write_1d_text
  use tabular_driver, only: run_tabular_rts_inversion
  use inversion_solvers, only: solver_config_t, solver_result_t, run_inversion_solver
  use config_mod, only: flan_config_t, load_flan_config, to_solver_config

  implicit none

  integer :: i, j
  character(len=512) :: config_file = "config/config.toml"
  type(flan_config_t) :: cfg
  character(len=:), allocatable :: cfg_err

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

  ! Optional CLI argument for custom TOML config path
  if (command_argument_count() >= 1) then
    call get_command_argument(1, config_file)
  end if

  print *, "---------------------------------------------------"
  print *, "Reading configuration from '" // trim(config_file) // "'..."

  call load_flan_config(trim(config_file), cfg, cfg_err)
  if (allocated(cfg_err)) then
    print *, "ERROR: " // cfg_err
    stop 1
  end if

  print *, "inversion: approach: " // trim(cfg%approach)
  print *, "inversion: solver_method: " // trim(cfg%solver_method)
  print *, "inversion: use_lognormal: " // logical_to_string(cfg%use_lognormal)

  ! ==================== BRANCH 1: TABULAR RTS MODE ====================
  if (trim(cfg%approach) == 'tabular_rts') then
    call run_tabular_rts_inversion( &
        cfg%tabular_csv, cfg%fc_csv, cfg%fc_col, cfg%hq_params_csv, &
        cfg%obs_prefix, cfg%receptor_list, cfg%sector_list, &
        cfg%prior_unit_scale, cfg%drop_feb29, &
        cfg%state_mode, cfg%prior_err_sd, cfg%temporal_correlation_len, cfg%time_resolution_hours, &
        cfg%obs_err_sd, cfg%model_err_sd, cfg%obs_rel_err, cfg%auto_calibrate_chi2, &
        cfg%use_bias_state, cfg%phi_bias, cfg%bias_err_sd, &
        cfg%output_dir, cfg%run_tag)
    stop 0
  end if

  ! ==================== BRANCH 2: GRIDDED 3D/4D MODES ====================
  print *, "input: receptor: " // trim(cfg%receptor_filename)
  print *, "input: prior: " // trim(cfg%prior_path)
  print *, "model: add_bg: " // logical_to_string(cfg%add_bg)
  print *, "model: spatial_corr: ", cfg%spatial_correlation_len
  print *, "model: temp_corr: ", cfg%temporal_correlation_len
  print *, "model: time_res_hours: ", cfg%time_resolution_hours
  print *, "model: coord_units: ", trim(cfg%coord_units)
  print *, "model: surface_layer_index: ", cfg%surface_layer_index
  print *, "model: use_prior_sf: ", cfg%use_prior_sf
  if (cfg%use_prior_sf) print *, "model: prior_sf_path: ", trim(cfg%prior_sf_path)

  if (trim(cfg%coord_units) == 'meters') then
    print *, " !!! WARNING: 'meters' selected. Coords in NetCDF MUST be in METERS. Euclidean distance will be used. !!!"
  else if (trim(cfg%coord_units) == 'degrees') then
    print *, " >>> 'degrees' selected. Haversine distance will be used. <<<"
  else
    print *, " ERROR: Invalid coord_units. Use 'degrees' or 'meters'."
    stop 1
  end if
  print *, "---------------------------------------------------"

  ! 2 --- Receptors ---
  call example_csv_reader(cfg%receptor_filename, &
                          receptor_year, receptor_month, receptor_day, &
                          receptor_hour, receptor_minute, receptor_second, &
                          receptor_path, receptor_gas, receptor_bg, receptor_err)
  print *, "Total receptors loaded: ", size(receptor_path)
  print *, "---------------------------------------------------"

  ! 3 --- Priors ---
  print *, "Reading prior components..."
  call read_3d_netcdf(cfg%prior_path, prior_in, cfg%prior_name)
  print *, "Anthro Prior dimensions (lon, lat, time): ", shape(prior_in)
  print *, "Anthro Prior sum: ", sum(prior_in)

  if (trim(cfg%prior_natural_path) /= "" .and. trim(cfg%prior_natural_path) /= "none") then
    print *, "Reading natural prior component: ", trim(cfg%prior_natural_path)
    block
      real(wp), dimension(:,:,:), allocatable :: prior_natural
      call read_3d_netcdf(cfg%prior_natural_path, prior_natural, cfg%prior_natural_name)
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

  call inquire_ndims(trim(receptor_path(1)), cfg%foot_name, foot_ndims)
  print *, "Footprint dimensionality: ", foot_ndims

  n_alt = 1
  if (foot_ndims == 4) then
    call read_4d_netcdf(trim(receptor_path(1)), foot_in_4d, cfg%foot_name)
    nx = size(foot_in_4d, 1)
    ny = size(foot_in_4d, 2)
    n_alt = size(foot_in_4d, 3)
    n_time_blocks = size(foot_in_4d, 4)
    print *, "  4D mode: nx=", nx, ", ny=", ny, ", n_alt=", n_alt, ", n_time_blocks=", n_time_blocks
    deallocate(foot_in_4d)
  else if (foot_ndims == 3) then
    call read_3d_netcdf(trim(receptor_path(1)), foot_in, cfg%foot_name)
    nx = size(foot_in, 1)
    ny = size(foot_in, 2)
    n_time_blocks = size(foot_in, 3)
    print *, "  3D mode: nx=", nx, ", ny=", ny, ", n_time_blocks=", n_time_blocks
    deallocate(foot_in)
  else
    print *, "ERROR: Unknown footprint dimensionality: ", foot_ndims
    stop 1
  end if

  if (trim(cfg%approach) == '3d_strato') then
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
      print *, "  4D surface mode: will extract z-layer ", cfg%surface_layer_index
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
  if (cfg%use_prior_sf .and. trim(cfg%prior_sf_path) /= "" .and. trim(cfg%approach) /= '3d_strato') then
    print *, "   > Loading prior scaling factors (Restart Mode) from: ", trim(cfg%prior_sf_path)
    block
      real(wp), allocatable :: sf_old(:,:,:)
      integer :: t
      allocate(sf_old(nx, ny, n_time_blocks))
      call read_3d_netcdf(cfg%prior_sf_path, sf_old, "scaling_factors")
      do t = 1, n_time_blocks - 1
        sf_old(:,:,t) = sf_old(:,:,t+1)
      end do
      sf_old(:,:,n_time_blocks) = 1.0_wp
      xa = reshape(sf_old, [n_state])
      deallocate(sf_old)
    end block
  else
    if (trim(cfg%approach) == '3d_strato') then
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
    call inquire_ndims(trim(receptor_path(i)), cfg%foot_name, foot_ndims)

    if (foot_ndims == 4) then
      call read_4d_netcdf(trim(receptor_path(i)), foot_in_4d, cfg%foot_name)
      call read_1d_netcdf(trim(receptor_path(i)), lats, cfg%foot_lat)
      call read_1d_netcdf(trim(receptor_path(i)), lons, cfg%foot_lon)

      select case(trim(cfg%approach))
      case('3d_strato')
        if (size(foot_in_4d) /= n_state) then
          print *, "ERROR: 4D footprint size mismatch with state vector!"
          stop 1
        end if
        h_mat(i, :) = reshape(foot_in_4d, [n_state])
      case default
        if (allocated(foot_in)) deallocate(foot_in)
        allocate(foot_in(size(foot_in_4d,1), size(foot_in_4d,2), size(foot_in_4d,4)))
        foot_in(:,:,:) = foot_in_4d(:,:,cfg%surface_layer_index,:)
        if (any(shape(foot_in) /= shape(prior_in))) then
          print *, "ERROR: Dimension mismatch between Footprint and Prior!"
          stop 1
        end if
        h_mat(i, :) = reshape(foot_in * prior_in, [n_state])
      end select
      deallocate(foot_in_4d)

    else if (foot_ndims == 3) then
      call read_3d_netcdf(trim(receptor_path(i)), foot_in, cfg%foot_name)
      call read_1d_netcdf(trim(receptor_path(i)), lats, cfg%foot_lat)
      call read_1d_netcdf(trim(receptor_path(i)), lons, cfg%foot_lon)

      if (trim(cfg%approach) /= '3d_strato' .and. any(shape(foot_in) /= shape(prior_in))) then
        print *, "ERROR: Dimension mismatch between Footprint and Prior!"
        stop 1
      end if

      select case(trim(cfg%approach))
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
  print *, "Enhancements " // trim(cfg%prior_gas) // " (ppb)"
  do i = 1, n_obs
    write(*, '(I4, A, F15.5)') i, " : ", hsp(i)
  end do

  print *, "---------------------------------------------------"
  if (cfg%add_bg) then
    print *, 'Adding background'
    hsp = hsp + receptor_bg
  else
    print *, "Skipping background."
  end if

  print *, "Writing hsp to: " // trim(cfg%hsp_output_file)
  call write_1d_text(cfg%hsp_output_file, hsp)

  ! 5b Variance Matrix R (FIXED: properly falls back to obs_err_sd if CSV error <= 0)
  print *, "---------------------------------------------------"
  print *, "Creating R matrix (measurement and model error covariance)"
  allocate(r_diag(n_obs))
  do i = 1, n_obs
    if (receptor_err(i) > 0.0_wp .and. receptor_err(i) == receptor_err(i)) then
      obs_sd_i = receptor_err(i)
    else
      obs_sd_i = cfg%obs_err_sd
    end if
    r_diag(i) = obs_sd_i**2 + cfg%model_err_sd**2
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
      B_t(i, j) = exp(-1.0_wp * abs(i - j) * real(cfg%time_resolution_hours, wp) / cfg%temporal_correlation_len)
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

      if (trim(cfg%coord_units) == 'degrees') then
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
      if (n_alt > 1 .and. cfg%vertical_correlation_len > 0.0_wp) then
        B_s(i, j) = (cfg%prior_err_sd**2) * exp(-d_km / cfg%spatial_correlation_len) * &
                    exp(-dz / cfg%vertical_correlation_len)
      else if (n_alt > 1) then
        B_s(i, j) = merge((cfg%prior_err_sd**2) * exp(-d_km / cfg%spatial_correlation_len), 0.0_wp, iz1 == iz2)
      else
        B_s(i, j) = (cfg%prior_err_sd**2) * exp(-d_km / cfg%spatial_correlation_len)
      end if
    end do
  end do

  ! 5c Modular Inversion Solver
  solver_cfg = to_solver_config(cfg, verbose=.true.)

  print *, "--- Step 3-5: Running Modular Inversion Solver (" // trim(cfg%solver_method) // ") ---"
  call run_inversion_solver(h_mat, B_s, B_t, r_diag, receptor_gas, receptor_bg, xa, cfg%add_bg, &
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

  if (trim(cfg%approach) == '3d_strato' .and. n_alt > 1) then
    allocate(state_4d(nx, ny, n_alt, n_time_blocks))
    state_4d = reshape(x_post, shape(state_4d))
    print *, "Writing 4D posterior emission mass to: " // trim(cfg%post_flux_filename)
    call write_4d_netcdf(cfg%post_flux_filename, state_4d, cfg%prior_gas)

    allocate(sf_map(nx, ny))
    sf_map = sum(sum(state_4d, dim=4), dim=3)
    print *, "Writing 2D column-integrated emission mass to: " // trim(cfg%sf_filename)
    call write_2d_netcdf(cfg%sf_filename, sf_map, cfg%prior_gas)
  else
    allocate(sf_map_3d(nx, ny, n_time_blocks))
    sf_map_3d = reshape(x_post, shape(sf_map_3d))

    if (trim(cfg%approach) == '3d_strato') then
      print *, "Writing 3D posterior emission mass to: " // trim(cfg%post_flux_filename)
      call write_3d_netcdf(cfg%post_flux_filename, sf_map_3d, cfg%prior_gas)
      allocate(sf_map(nx, ny))
      sf_map = sum(sf_map_3d, dim=3)
      print *, "Writing 2D time-integrated emission mass to: " // trim(cfg%sf_filename)
      call write_2d_netcdf(cfg%sf_filename, sf_map, cfg%prior_gas)
    else
      print *, "Writing 3D scaling factors to: " // trim(cfg%sf_3d_filename)
      call write_3d_netcdf(cfg%sf_3d_filename, sf_map_3d, "scaling_factors")

      allocate(sf_map(nx, ny))
      sf_map = sum(sf_map_3d, dim=3) / real(n_time_blocks, wp)
      print *, "Writing 2D scaling factors to: " // trim(cfg%sf_filename)
      call write_2d_netcdf(cfg%sf_filename, sf_map, "scaling_factors")

      n_time = size(prior_in, 3)
      allocate(post_flux(nx, ny, n_time))
      print *, "--- Step 6: Calculating Posterior Fluxes ---"
      do i = 1, n_time
        post_flux(:, :, i) = prior_in(:, :, i) * sf_map_3d(:, :, i)
      end do
      print *, "Average posterior flux: ", sum(post_flux) / real(size(post_flux), wp)
      print *, "Writing posterior flux to: " // trim(cfg%post_flux_filename)
      call write_3d_netcdf(cfg%post_flux_filename, post_flux, cfg%prior_gas)
    end if
  end if

  ! 5e Posterior Uncertainty (computed by modular inversion solver)
  print *, "---------------------------------------------------"
  print *, "Saving Posterior Uncertainty..."
  print *, "Posterior SD range: ", minval(post_sd), maxval(post_sd)
  print *, "Prior SD was: ", cfg%prior_err_sd

  if (trim(cfg%approach) == '3d_strato' .and. n_alt > 1) then
    allocate(post_sd_4d(nx, ny, n_alt, n_time_blocks))
    post_sd_4d = reshape(post_sd, shape(post_sd_4d))
    print *, "Writing 4D posterior uncertainty to: " // trim(cfg%post_unc_3d_filename)
    call write_4d_netcdf(cfg%post_unc_3d_filename, post_sd_4d, "posterior_uncertainty")
    if (allocated(sf_map)) deallocate(sf_map)
    allocate(sf_map(nx, ny))
    sf_map = sum(sum(post_sd_4d, dim=4), dim=3) / real(n_alt * n_time_blocks, wp)
    print *, "Writing 2D average posterior uncertainty to: " // trim(cfg%post_unc_2d_filename)
    call write_2d_netcdf(cfg%post_unc_2d_filename, sf_map, "posterior_uncertainty")
  else
    allocate(post_sd_3d(nx, ny, n_time_blocks))
    post_sd_3d = reshape(post_sd, shape(post_sd_3d))
    print *, "Writing 3D posterior uncertainty to: " // trim(cfg%post_unc_3d_filename)
    call write_3d_netcdf(cfg%post_unc_3d_filename, post_sd_3d, "posterior_uncertainty")
    if (allocated(sf_map)) deallocate(sf_map)
    allocate(sf_map(nx, ny))
    sf_map = sum(post_sd_3d, dim=3) / real(n_time_blocks, wp)
    print *, "Writing 2D average posterior uncertainty to: " // trim(cfg%post_unc_2d_filename)
    call write_2d_netcdf(cfg%post_unc_2d_filename, sf_map, "posterior_uncertainty")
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
