program test_solvers
  use iso_fortran_env, only: wp => real64
  use lapack_wrappers, only: cholesky_factor, cholesky_solve_vec, cholesky_solve_mat
  use inversion_solvers, only: solver_config_t, solver_result_t, run_inversion_solver
  implicit none

  ! Denver 7-receptor geometry test case (compact grid so exact dense B = B_t (x) B_s is tractable)
  integer, parameter :: NX = 6, NY = 5, NGRID = NX * NY, NTIME = 12
  integer, parameter :: NSTATE = NGRID * NTIME, NOBS = 7

  real(wp), parameter :: PI = 3.141592653589793_wp
  real(wp), parameter :: R_EARTH = 6371.0_wp
  real(wp), parameter :: SPATIAL_CORR = 50.0_wp   ! km
  real(wp), parameter :: TEMP_CORR    = 12.0_wp   ! hours
  integer,  parameter :: TIME_RES     = 3         ! hours
  real(wp), parameter :: PRIOR_SD     = 0.5_wp
  real(wp), parameter :: MODEL_ERR_SD = 4000.0_wp

  real(wp) :: lons(NX), lats(NY)
  real(wp) :: B_s(NGRID, NGRID), B_t(NTIME, NTIME), B_full(NSTATE, NSTATE)
  real(wp) :: H_mat(NOBS, NSTATE), y_obs(NOBS), y_bg(NOBS), obs_err(NOBS), r_diag(NOBS)
  real(wp) :: xa(NSTATE), d_prior(NOBS)

  ! Exact analytical reference arrays
  real(wp) :: BHt_ref(NSTATE, NOBS), S_ref(NOBS, NOBS), L_ref(NOBS, NOBS)
  real(wp) :: Sinv_ref(NOBS, NOBS), I_obs(NOBS, NOBS), K_ref(NSTATE, NOBS)
  real(wp) :: x_ref(NSTATE), var_ref(NSTATE), chi2_ref, j_obs_ref

  type(solver_config_t) :: cfg
  type(solver_result_t) :: res_chol, res_pcg, res_lr_full, res_lr_trunc
  type(solver_result_t) :: res_seq_exact, res_seq_loc
  type(solver_result_t) :: res_lin_neg, res_ln_chol, res_ln_pcg

  integer :: i, j, ix1, iy1, ix2, iy2, t, g, k1, k2, info
  real(wp) :: lat1, lat2, dlat, dlon, a, c, d_km, dist_grid, fp_val, prior_flux
  real(wp) :: err_x, err_var, err_chi2, mean_var_ref, mean_var_pcg
  real(wp) :: y_low(NOBS), B_s_large(NGRID, NGRID)

  print *, "================================================================="
  print *, "  FLAN Modular Inversion Solver Unit Tests (7-Receptor Denver)"
  print *, "================================================================="

  ! 1. Denver domain grid (lon ~ -108..-104.5, lat ~ 37.2..40.2)
  do i = 1, NX
    lons(i) = -108.0_wp + real(i - 1, wp) * (3.5_wp / real(NX - 1, wp))
  end do
  do j = 1, NY
    lats(j) = 37.2_wp + real(j - 1, wp) * (3.0_wp / real(NY - 1, wp))
  end do

  ! 2. Build B_t and B_s (exact Haversine formula matching app/main.f90)
  do i = 1, NTIME
    do j = 1, NTIME
      B_t(i, j) = exp(-abs(real(i - j, wp)) * real(TIME_RES, wp) / TEMP_CORR)
    end do
  end do

  do i = 1, NGRID
    iy1 = (i - 1) / NX + 1
    ix1 = mod(i - 1, NX) + 1
    do j = 1, NGRID
      iy2 = (j - 1) / NX + 1
      ix2 = mod(j - 1, NX) + 1
      lat1 = lats(iy1) * PI / 180.0_wp
      lat2 = lats(iy2) * PI / 180.0_wp
      dlat = (lats(iy2) - lats(iy1)) * PI / 180.0_wp
      dlon = (lons(ix2) - lons(ix1)) * PI / 180.0_wp
      a = sin(dlat / 2.0_wp)**2 + cos(lat1) * cos(lat2) * sin(dlon / 2.0_wp)**2
      c = 2.0_wp * atan2(sqrt(a), sqrt(max(1.0_wp - a, 0.0_wp)))
      d_km = R_EARTH * c
      B_s(i, j) = (PRIOR_SD**2) * exp(-d_km / SPATIAL_CORR)
    end do
  end do

  ! 3. Exact 7-receptor Denver observations from receptors/receptor_1h.csv
  y_obs   = [435100.0_wp, 430633.3_wp, 426200.0_wp, 429300.0_wp, 432600.0_wp, 432400.0_wp, 428200.0_wp]
  y_bg    = 425000.0_wp
  obs_err = 2000.0_wp
  r_diag  = obs_err**2 + MODEL_ERR_SD**2
  xa      = 1.0_wp

  ! 4. Synthetic sparse STILT-like footprints * prior flux (matching Denver scale: ~0..4000 ppb)
  ! Receptors 2 and 7 have zero footprint, matching the actual Denver test case in README.md!
  H_mat = 0.0_wp
  do i = 1, NOBS
    if (i == 2 .or. i == 7) cycle
    do t = max(1, NTIME - 5), NTIME
      do g = 1, NGRID
        iy1 = (g - 1) / NX + 1
        ix1 = mod(g - 1, NX) + 1
        dist_grid = sqrt(real((ix1 - (mod(i * 2, NX) + 1))**2 + (iy1 - (mod(i, NY) + 1))**2, wp))
        if (dist_grid <= 2.5_wp) then
          fp_val = 0.045_wp * exp(-0.7_wp * dist_grid) * exp(-0.35_wp * real(NTIME - t, wp))
          prior_flux = 3500.0_wp + 900.0_wp * sin(real(ix1 + 2 * iy1 + t, wp))
          H_mat(i, (t - 1) * NGRID + g) = fp_val * prior_flux
        end if
      end do
    end do
  end do

  ! 5. Compute exact analytical reference solution using full dense B = B_t (x) B_s
  do t = 1, NTIME
    do j = 1, NTIME
      do g = 1, NGRID
        do i = 1, NGRID
          k1 = (t - 1) * NGRID + g
          k2 = (j - 1) * NGRID + i
          B_full(k1, k2) = B_t(t, j) * B_s(g, i)
        end do
      end do
    end do
  end do

  BHt_ref = matmul(B_full, transpose(H_mat))
  S_ref   = matmul(H_mat, BHt_ref)
  do i = 1, NOBS
    S_ref(i, i) = S_ref(i, i) + r_diag(i)
  end do

  I_obs = 0.0_wp
  do i = 1, NOBS
    I_obs(i, i) = 1.0_wp
  end do
  call cholesky_factor(S_ref, L_ref, info)
  if (info /= 0) error stop "Reference Cholesky failed"
  call cholesky_solve_mat(L_ref, I_obs, Sinv_ref, info)

  K_ref   = matmul(BHt_ref, Sinv_ref)
  d_prior = y_obs - (matmul(H_mat, xa) + y_bg)
  x_ref   = xa + matmul(K_ref, d_prior)
  do i = 1, NSTATE
    var_ref(i) = B_full(i, i) - dot_product(K_ref(i, :), BHt_ref(i, :))
  end do
  chi2_ref  = dot_product(d_prior, matmul(Sinv_ref, d_prior))
  j_obs_ref = sum(((y_obs - (matmul(H_mat, x_ref) + y_bg))**2) / r_diag)

  print '(A, F12.6, A, F12.6)', "  Reference x_post range: ", minval(x_ref), " to ", maxval(x_ref)
  print '(A, F12.6, A, F10.6)', "  Reference chi2_total:   ", chi2_ref, "  (reduced = ", chi2_ref / real(NOBS, wp)

  ! ------------------------------------------------------------------
  ! TEST 1: Cholesky Direct Solver
  ! ------------------------------------------------------------------
  cfg = solver_config_t()
  cfg%method  = "cholesky"
  cfg%verbose = .false.
  call run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, .true., cfg, res_chol)

  err_x    = maxval(abs(res_chol%x_post - x_ref))
  err_var  = maxval(abs(res_chol%post_var - var_ref))
  err_chi2 = abs(res_chol%chi2_total - chi2_ref)
  print '(A, ES11.3, A, ES11.3, A, ES11.3)', &
        "  [TEST 1: cholesky]    max|dx|=", err_x, ", max|dvar|=", err_var, ", |dchi2|=", err_chi2
  if (err_x > 1.0e-11_wp .or. err_var > 1.0e-11_wp .or. err_chi2 > 1.0e-10_wp) then
    error stop "TEST 1 (cholesky) FAILED"
  end if

  ! ------------------------------------------------------------------
  ! TEST 2: Matrix-Free PCG + Hutchinson Probes
  ! ------------------------------------------------------------------
  cfg = solver_config_t()
  cfg%method       = "pcg"
  cfg%pcg_tol      = 1.0e-12_wp
  cfg%pcg_max_iter = 100
  cfg%n_probes     = 256
  cfg%verbose      = .false.
  call run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, .true., cfg, res_pcg)

  err_x    = maxval(abs(res_pcg%x_post - x_ref))
  err_chi2 = abs(res_pcg%chi2_total - chi2_ref)
  mean_var_ref = sum(var_ref) / real(NSTATE, wp)
  mean_var_pcg = sum(res_pcg%post_var) / real(NSTATE, wp)
  print '(A, ES11.3, A, ES11.3, A, I3, A, ES11.3)', &
        "  [TEST 2: pcg]         max|dx|=", err_x, ", |dchi2|=", err_chi2, &
        ", iters=", res_pcg%n_iter, ", |mean_dvar|=", abs(mean_var_pcg - mean_var_ref)
  if (.not. res_pcg%converged .or. err_x > 1.0e-9_wp .or. err_chi2 > 1.0e-9_wp) then
    error stop "TEST 2 (pcg state/chi2) FAILED"
  end if
  if (minval(res_pcg%post_sd) < 0.0_wp .or. maxval(res_pcg%post_sd) > PRIOR_SD + 1.0e-12_wp) then
    error stop "TEST 2 (pcg variance bounds) FAILED"
  end if
  if (abs(mean_var_pcg - mean_var_ref) > 0.02_wp * mean_var_ref) then
    error stop "TEST 2 (pcg Hutchinson variance accuracy) FAILED"
  end if

  ! ------------------------------------------------------------------
  ! TEST 3a: Low-Rank Woodbury Solver (Full Rank = Exact Verification)
  ! ------------------------------------------------------------------
  cfg = solver_config_t()
  cfg%method          = "low_rank"
  cfg%low_rank_ks     = 0
  cfg%low_rank_kt     = 0
  cfg%low_rank_energy = 1.0_wp
  cfg%verbose         = .false.
  call run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, .true., cfg, res_lr_full)

  err_x    = maxval(abs(res_lr_full%x_post - x_ref))
  err_var  = maxval(abs(res_lr_full%post_var - var_ref))
  err_chi2 = abs(res_lr_full%chi2_total - chi2_ref)
  print '(A, ES11.3, A, ES11.3, A, ES11.3, A, I4)', &
        "  [TEST 3a: lr_full]    max|dx|=", err_x, ", max|dvar|=", err_var, &
        ", |dchi2|=", err_chi2, ", rank=", res_lr_full%eff_rank
  if (err_x > 1.0e-11_wp .or. err_var > 1.0e-11_wp .or. err_chi2 > 1.0e-10_wp) then
    error stop "TEST 3a (low_rank full) FAILED"
  end if

  ! ------------------------------------------------------------------
  ! TEST 3b: Low-Rank Woodbury Solver (Truncated 90% Energy)
  !   Note: at 0.99 no mode is dropped for this prior (the smallest B_t
  !   mode carries 1.05% of the energy, so ks=30, kt=12 => rank = NSTATE).
  !   The truncation path is therefore exercised at 0.90.
  ! ------------------------------------------------------------------
  cfg = solver_config_t()
  cfg%method          = "low_rank"
  cfg%low_rank_ks     = 0
  cfg%low_rank_kt     = 0
  cfg%low_rank_energy = 0.90_wp
  cfg%verbose         = .false.
  call run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, .true., cfg, res_lr_trunc)

  err_x    = maxval(abs(res_lr_trunc%x_post - x_ref))
  err_chi2 = abs(res_lr_trunc%chi2_total - chi2_ref)
  print '(A, ES11.3, A, ES11.3, A, I4, A, I4)', &
        "  [TEST 3b: lr_90%]     max|dx|=", err_x, ", |dchi2|=", err_chi2, &
        ", rank=", res_lr_trunc%eff_rank, "/", NSTATE
  if (res_lr_trunc%eff_rank >= NSTATE .or. err_x > 5.0e-3_wp .or. err_chi2 > 5.0e-3_wp) then
    error stop "TEST 3b (low_rank truncated) FAILED"
  end if

  ! ------------------------------------------------------------------
  ! TEST 4a: Sequential Kalman Smoother (Unlocalized = Exact Verification)
  ! ------------------------------------------------------------------
  cfg = solver_config_t()
  cfg%method         = "seq_kalman"
  cfg%seq_batch_size = 2
  cfg%seq_loc_radius = -1.0_wp
  cfg%temp_corr_len  = TEMP_CORR
  cfg%time_res_hours = TIME_RES
  cfg%verbose        = .false.
  call run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, .true., cfg, res_seq_exact)

  err_x    = maxval(abs(res_seq_exact%x_post - x_ref))
  err_var  = maxval(abs(res_seq_exact%post_var - var_ref))
  err_chi2 = abs(res_seq_exact%chi2_total - chi2_ref)
  print '(A, ES11.3, A, ES11.3, A, ES11.3)', &
        "  [TEST 4a: seq_exact]  max|dx|=", err_x, ", max|dvar|=", err_var, ", |dchi2|=", err_chi2
  if (err_x > 1.0e-11_wp .or. err_var > 1.0e-11_wp .or. err_chi2 > 1.0e-10_wp) then
    error stop "TEST 4a (seq_kalman unlocalized) FAILED"
  end if

  ! ------------------------------------------------------------------
  ! TEST 4b: Sequential Localized Kalman Smoother (Gaspari-Cohn)
  ! ------------------------------------------------------------------
  cfg = solver_config_t()
  cfg%method         = "seq_kalman"
  cfg%seq_batch_size = 2
  cfg%seq_loc_radius = 36.0_wp   ! 3 * temp_corr
  cfg%temp_corr_len  = TEMP_CORR
  cfg%time_res_hours = TIME_RES
  cfg%verbose        = .false.
  call run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, .true., cfg, res_seq_loc)

  err_x = maxval(abs(res_seq_loc%x_post - x_ref))
  print '(A, ES11.3, A, F10.6)', &
        "  [TEST 4b: seq_loc]    max|dx|=", err_x, ", chi2=", res_seq_loc%chi2_total
  if (minval(res_seq_loc%post_sd) < 0.0_wp .or. maxval(res_seq_loc%post_sd) > PRIOR_SD + 1.0e-12_wp) then
    error stop "TEST 4b (seq_kalman localized bounds) FAILED"
  end if
  if (err_x > 0.05_wp) then
    error stop "TEST 4b (seq_kalman localized accuracy) FAILED"
  end if

  ! ------------------------------------------------------------------
  ! TEST 5: Log-Normal Non-Negative Flux Transform (Stress Test)
  ! ------------------------------------------------------------------
  ! Large prior uncertainty (4x variance) + observations below background -> linear goes negative!
  B_s_large = B_s * 16.0_wp   ! prior_sd = 2.0
  y_low     = y_bg - 3500.0_wp

  cfg = solver_config_t()
  cfg%method        = "cholesky"
  cfg%use_lognormal = .false.
  cfg%verbose       = .false.
  call run_inversion_solver(H_mat, B_s_large, B_t, r_diag * 0.05_wp, y_low, y_bg, xa, .true., cfg, res_lin_neg)

  cfg%use_lognormal = .true.
  cfg%gn_max_iter   = 25
  cfg%gn_tol        = 1.0e-8_wp
  call run_inversion_solver(H_mat, B_s_large, B_t, r_diag * 0.05_wp, y_low, y_bg, xa, .true., cfg, res_ln_chol)

  cfg%method  = "pcg"
  cfg%pcg_tol = 1.0e-12_wp
  cfg%n_probes = 32
  call run_inversion_solver(H_mat, B_s_large, B_t, r_diag * 0.05_wp, y_low, y_bg, xa, .true., cfg, res_ln_pcg)

  err_x = maxval(abs(res_ln_chol%x_post - res_ln_pcg%x_post))
  print '(A, F9.4, A, F9.4, A, ES11.3, A, I2)', &
        "  [TEST 5: lognormal]   min(x_lin)=", minval(res_lin_neg%x_post), &
        ", min(x_ln)=", minval(res_ln_chol%x_post), &
        ", |ln_chol-ln_pcg|=", err_x, ", gn_iters=", res_ln_chol%n_iter

  if (minval(res_lin_neg%x_post) >= 0.0_wp) then
    error stop "TEST 5 setup failed: linear solver did not produce negative fluxes"
  end if
  if (.not. res_ln_chol%converged .or. minval(res_ln_chol%x_post) <= 0.0_wp) then
    error stop "TEST 5 (lognormal positivity/convergence) FAILED"
  end if
  if (err_x > 1.0e-7_wp) then
    error stop "TEST 5 (lognormal cholesky vs pcg) FAILED"
  end if

  print *, "================================================================="
  print *, "  ALL MODULAR SOLVER UNIT TESTS PASSED!"
  print *, "================================================================="

end program test_solvers
