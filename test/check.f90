program check
  use iso_fortran_env, only: wp => real64
  use linear_algebra, only: invert_matrix
  use rts_smoother, only: run_rts_smoother, compute_group_uncertainty
  implicit none

  integer, parameter :: NT = 25, NREC = 4, NSEC = 3
  integer, parameter :: NSTATE = NT * NSEC
  real(wp) :: Y(NT, NREC), Z(NREC, NSEC, NT), c_obs(NT, NREC), R_var(NT, NREC)
  logical  :: Y_valid(NT, NREC)
  real(wp) :: T_mat(NSEC, NSEC), Q_mat(NSEC, NSEC), a1(NSEC), P1(NSEC, NSEC)
  real(wp), allocatable :: a_sm(:,:), P_sm(:,:,:), J_gain(:,:,:), std_innov(:,:), daily_chi2(:)
  integer,  allocatable :: daily_dof(:)
  real(wp) :: loglik, chi2_rts, grp_sd_rts
  integer  :: dof_rts

  ! Dense Kronecker comparison matrices
  real(wp) :: B_s(NSEC, NSEC), B_t(NT, NT), B_full(NSTATE, NSTATE)
  real(wp), allocatable :: H_mat(:,:), y_vec(:), xa(:), r_diag(:), d_prior(:)
  real(wp), allocatable :: BHt(:,:), S_mat(:,:), K_mat(:,:), x_post_dense(:), P_post_dense(:,:)
  real(wp) :: weights(NSEC, NT), w_flat(NSTATE)
  real(wp) :: sig_p, Lt, rho, r_sd
  real(wp) :: max_err_x, max_err_var, grp_sd_dense, chi2_dense, j_obs, j_prior, j_direct
  real(wp) :: B_inv(NSTATE, NSTATE), dx(NSTATE)
  integer :: t, r, s, n_obs, idx, i, j, k1, k2
  integer :: nx, ny, nz, n_horiz, n_grid, ix, iy, iz, h_idx

  print *, "=== FLAN Unit Test Suite (v0.8.0) ==="

  ! Deterministic synthetic data with missing values (including a full missing-day streak!)
  sig_p = 1.2_wp
  Lt    = 4.5_wp
  rho   = exp(-1.0_wp / Lt)
  r_sd  = 0.8_wp

  Y_valid = .true.
  do t = 1, NT
    do r = 1, NREC
      do s = 1, NSEC
        Z(r, s, t) = 0.4_wp + 0.3_wp * sin(real(t * 3 + r * 7 + s * 11, wp)) + &
                     merge(2.5_wp, 0.0_wp, mod(r - 1, NSEC) + 1 == s)
      end do
      c_obs(t, r) = sum(Z(r, :, t))
      Y(t, r) = c_obs(t, r) * (1.2_wp + 0.4_wp * cos(real(t, wp) / 4.0_wp)) + &
                0.5_wp * sin(real(t * 5 + r * 13, wp))
      R_var(t, r) = (r_sd + 0.1_wp * real(r, wp))**2
      ! Sprinkle missing observations + a 3-day total blackout at t=11..13
      if (t >= 11 .and. t <= 13) Y_valid(t, r) = .false.
      if (mod(t + r, 7) == 0)    Y_valid(t, r) = .false.
    end do
    do s = 1, NSEC
      weights(s, t) = 0.2_wp + 0.1_wp * real(s, wp) + 0.01_wp * real(t, wp)
    end do
  end do

  ! Build B_s (with cross-sector correlation too!) and B_t
  do i = 1, NSEC
    do j = 1, NSEC
      B_s(i, j) = (sig_p**2) * exp(-0.5_wp * abs(real(i - j, wp)))
    end do
  end do
  do i = 1, NT
    do j = 1, NT
      B_t(i, j) = exp(-abs(real(i - j, wp)) / Lt)
    end do
  end do

  ! Run RTS smoother for delta_x = x - 1
  T_mat = 0.0_wp
  do s = 1, NSEC
    T_mat(s, s) = rho
  end do
  Q_mat = (1.0_wp - rho**2) * B_s
  a1 = 0.0_wp
  P1 = B_s

  call run_rts_smoother(Y, Y_valid, Z, c_obs, T_mat, Q_mat, R_var, a1, P1, &
                        a_sm, P_sm, J_gain, std_innov, daily_chi2, daily_dof, &
                        loglik, chi2_rts, dof_rts)

  ! Run exact dense FLAN Kronecker inversion for the exact same problem
  n_obs = count(Y_valid)
  allocate(H_mat(n_obs, NSTATE), y_vec(n_obs), r_diag(n_obs), xa(NSTATE), d_prior(n_obs))
  H_mat = 0.0_wp
  xa = 1.0_wp
  idx = 0
  do t = 1, NT
    do r = 1, NREC
      if (Y_valid(t, r)) then
        idx = idx + 1
        y_vec(idx) = Y(t, r)
        r_diag(idx) = R_var(t, r)
        H_mat(idx, (t - 1) * NSEC + 1 : t * NSEC) = Z(r, :, t)
      end if
    end do
  end do

  ! Full B = B_t (x) B_s
  do t = 1, NT
    do i = 1, NT
      do s = 1, NSEC
        do j = 1, NSEC
          k1 = (t - 1) * NSEC + s
          k2 = (i - 1) * NSEC + j
          B_full(k1, k2) = B_t(t, i) * B_s(s, j)
        end do
      end do
    end do
  end do

  allocate(BHt(NSTATE, n_obs), S_mat(n_obs, n_obs), K_mat(NSTATE, n_obs))
  allocate(x_post_dense(NSTATE), P_post_dense(NSTATE, NSTATE))

  BHt = matmul(B_full, transpose(H_mat))
  S_mat = matmul(H_mat, BHt)
  do i = 1, n_obs
    S_mat(i, i) = S_mat(i, i) + r_diag(i)
  end do
  call invert_matrix(S_mat)
  K_mat = matmul(BHt, S_mat)
  d_prior = y_vec - matmul(H_mat, xa)
  x_post_dense = xa + matmul(K_mat, d_prior)
  P_post_dense = B_full - matmul(K_mat, transpose(BHt))

  ! TEST 1: Compare posterior state vector & diagonal variances
  max_err_x = 0.0_wp
  max_err_var = 0.0_wp
  do t = 1, NT
    do s = 1, NSEC
      k1 = (t - 1) * NSEC + s
      max_err_x   = max(max_err_x,   abs(x_post_dense(k1) - (1.0_wp + a_sm(s, t))))
      max_err_var = max(max_err_var, abs(P_post_dense(k1, k1) - P_sm(s, s, t)))
      w_flat(k1)  = weights(s, t)
    end do
  end do
  print '(A, ES12.4)', "  [TEST 1a] max |x_FLAN - x_RTS|       = ", max_err_x
  print '(A, ES12.4)', "  [TEST 1b] max |var_FLAN - var_RTS|   = ", max_err_var
  if (max_err_x > 1.0e-11_wp .or. max_err_var > 1.0e-11_wp) error stop "TEST 1 FAILED"

  ! TEST 2: Exact temporally correlated group uncertainty
  call compute_group_uncertainty(P_sm, J_gain, weights, 1, NT, grp_sd_rts)
  grp_sd_dense = sqrt(dot_product(w_flat, matmul(P_post_dense, w_flat)))
  print '(A, ES12.4)', "  [TEST 2]  |group_SD_FLAN - RTS|      = ", abs(grp_sd_dense - grp_sd_rts)
  if (abs(grp_sd_dense - grp_sd_rts) > 1.0e-11_wp) error stop "TEST 2 FAILED"

  ! TEST 3: Exact Chi-Square identity J_total = d^T S^-1 d = J_obs + J_prior = chi2_RTS
  chi2_dense = dot_product(d_prior, matmul(S_mat, d_prior))
  j_obs = sum(((y_vec - matmul(H_mat, x_post_dense))**2) / r_diag)
  B_inv = B_full
  call invert_matrix(B_inv)
  dx = x_post_dense - xa
  j_prior = dot_product(dx, matmul(B_inv, dx))
  j_direct = j_obs + j_prior
  print '(A, ES12.4)', "  [TEST 3a] |d^T S^-1 d - (J_o+J_p)|   = ", abs(chi2_dense - j_direct)
  print '(A, ES12.4)', "  [TEST 3b] |d^T S^-1 d - chi2_RTS|    = ", abs(chi2_dense - chi2_rts)
  if (abs(chi2_dense - j_direct) > 1.0e-10_wp .or. abs(chi2_dense - chi2_rts) > 1.0e-10_wp .or. dof_rts /= n_obs) then
    error stop "TEST 3 FAILED"
  end if

  ! TEST 4: 4D 3d_strato (ix, iy, iz) flattening index bounds check
  nx = 5; ny = 4; nz = 3
  n_horiz = nx * ny
  n_grid  = n_horiz * nz
  do i = 1, n_grid
    iz    = (i - 1) / n_horiz + 1
    h_idx = mod(i - 1, n_horiz)
    iy    = h_idx / nx + 1
    ix    = mod(h_idx, nx) + 1
    if (ix < 1 .or. ix > nx .or. iy < 1 .or. iy > ny .or. iz < 1 .or. iz > nz) then
      error stop "TEST 4 FAILED: Out-of-bounds 3d_strato index"
    end if
  end do
  print *, "  [TEST 4]  4D 3d_strato index mapping = PASS"
  print *, "=== ALL FLAN TESTS PASSED ==="

end program check
