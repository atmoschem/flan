module inversion_solvers
  use iso_fortran_env, only: wp => real64, int64
  use lapack_wrappers, only: cholesky_factor, cholesky_solve_vec, &
                             cholesky_tri_solve_mat, sym_eig_top_k
  use kronecker_ops,   only: sparse_h_t, build_sparse_h, destroy_sparse_h, &
                             sparse_h_matvec, sparse_ht_matvec, &
                             apply_kron_B_vec, apply_kron_B_mat, apply_S_vec, &
                             compute_B_diag, compute_S_diag_jacobi
  implicit none
  private

  public :: solver_config_t
  public :: solver_result_t
  public :: run_inversion_solver
  public :: gaspari_cohn

  type :: solver_config_t
    character(len=32) :: method          = "cholesky"
    real(wp)          :: pcg_tol         = 1.0e-8_wp
    integer           :: pcg_max_iter    = 500
    integer           :: n_probes        = 64
    integer           :: low_rank_ks     = 0
    integer           :: low_rank_kt     = 0
    real(wp)          :: low_rank_energy = 0.99_wp
    integer           :: seq_batch_size  = 50
    real(wp)          :: seq_loc_radius  = 0.0_wp
    real(wp)          :: temp_corr_len   = 12.0_wp
    integer           :: time_res_hours  = 3
    logical           :: use_lognormal   = .false.
    integer           :: gn_max_iter     = 10
    real(wp)          :: gn_tol          = 1.0e-5_wp
    logical           :: verbose         = .true.
  end type solver_config_t

  type :: solver_result_t
    real(wp), allocatable :: x_post(:)
    real(wp), allocatable :: post_var(:)
    real(wp), allocatable :: post_sd(:)
    real(wp) :: cost_obs   = 0.0_wp
    real(wp) :: cost_prior = 0.0_wp
    real(wp) :: chi2_total = 0.0_wp
    real(wp) :: chi2_red   = 0.0_wp
    integer  :: n_iter     = 0
    integer  :: eff_rank   = 0
    logical  :: converged  = .true.
  end type solver_result_t

  ! Local batch storage for sequential localized Kalman smoother
  type :: seq_factor_t
    integer :: t1 = 1
    integer :: t2 = 0
    integer :: m  = 0
    real(wp), allocatable :: Z(:,:)  ! (n_grid * (t2 - t1 + 1), m)
  end type seq_factor_t

contains

  !> Top-level inversion solver dispatcher.
  !> Supports solver_method: 'cholesky', 'pcg', 'low_rank', 'seq_kalman'
  !> with optional Gauss-Newton log-normal wrapper (use_lognormal = .true.).
  subroutine run_inversion_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res

    if (cfg%use_lognormal) then
      call solve_lognormal_gn(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res)
    else
      call dispatch_linear_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, &
                                  cfg, res, skip_variance=.false.)
    end if
  end subroutine run_inversion_solver

  !> Internal dispatcher for linear Bayesian solvers.
  subroutine dispatch_linear_solver(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, &
                                    cfg, res, skip_variance)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res
    logical,               intent(in)  :: skip_variance

    select case (trim(adjustl(cfg%method)))
    case ("cholesky", "direct")
      call solve_cholesky(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res, skip_variance)
    case ("pcg")
      call solve_pcg(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res, skip_variance)
    case ("low_rank")
      call solve_low_rank(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res, skip_variance)
    case ("seq_kalman")
      call solve_seq_kalman(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res, skip_variance)
    case default
      print *, "ERROR: Unknown solver_method: '", trim(cfg%method), "'"
      print *, "  Valid options: 'cholesky', 'pcg', 'low_rank', 'seq_kalman'"
      stop 1
    end select
  end subroutine dispatch_linear_solver

  ! ============================================================================
  ! 1. CHOLESKY-BASED DIRECT SOLVER (dpotrf + dpotrs + dtrsm, no explicit inv)
  ! ============================================================================
  subroutine solve_cholesky(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, &
                            cfg, res, skip_variance)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res
    logical,               intent(in)  :: skip_variance

    integer :: n_obs, n_state, i, j, info
    real(wp), allocatable :: Ht(:,:), BHt(:,:), S_mat(:,:), L_S(:,:)
    real(wp), allocatable :: d_prior(:), w(:), b_diag(:), Z(:,:), HB(:,:), res_y(:)

    n_obs   = size(H_mat, 1)
    n_state = size(H_mat, 2)

    if (cfg%verbose) then
      print *, "--- Solver: Cholesky Direct (LAPACK dpotrf/dpotrs/dtrsm) ---"
    end if

    allocate(Ht(n_state, n_obs), BHt(n_state, n_obs))
    !$omp parallel do default(shared) private(i, j) schedule(static)
    do i = 1, n_obs
      do j = 1, n_state
        Ht(j, i) = H_mat(i, j)
      end do
    end do
    !$omp end parallel do

    call apply_kron_B_mat(B_s, B_t, Ht, BHt)
    deallocate(Ht)

    ! Form S = H * (B * H^T) + R
    allocate(S_mat(n_obs, n_obs), L_S(n_obs, n_obs))
    S_mat = matmul(H_mat, BHt)
    do i = 1, n_obs
      S_mat(i, i) = S_mat(i, i) + r_diag(i)
    end do

    call cholesky_factor(S_mat, L_S, info)
    deallocate(S_mat)
    if (info /= 0) then
      print *, "ERROR: Cholesky factorization of S failed with info =", info
      stop 1
    end if

    ! Prior innovation d = y - (H * xa + bg)
    allocate(d_prior(n_obs), w(n_obs))
    d_prior = y_obs - matmul(H_mat, xa)
    if (add_bg) d_prior = d_prior - y_bg

    ! Solve S * w = d_prior
    call cholesky_solve_vec(L_S, d_prior, w, info)
    if (info /= 0) then
      print *, "ERROR: Cholesky solve failed with info =", info
      stop 1
    end if

    ! Posterior state: x_post = xa + (B * H^T) * w
    allocate(res%x_post(n_state), res%post_var(n_state), res%post_sd(n_state))
    res%x_post = xa + matmul(BHt, w)

    ! Exact Chi-Square diagnostics
    allocate(res_y(n_obs))
    res_y = y_obs - matmul(H_mat, res%x_post)
    if (add_bg) res_y = res_y - y_bg

    res%cost_obs   = sum((res_y**2) / r_diag)
    res%chi2_total = dot_product(d_prior, w)
    res%cost_prior = max(res%chi2_total - res%cost_obs, 0.0_wp)
    res%chi2_red   = res%chi2_total / real(max(n_obs, 1), wp)
    res%n_iter     = 1
    res%converged  = .true.

    ! Posterior uncertainty diagonal: diag(B) - diag(BH^T S^{-1} HB)
    ! With S = L L^T, solve L Z = (BH^T)^T => diag(BH^T S^{-1} HB)_j = sum_k Z(k, j)^2
    if (.not. skip_variance) then
      allocate(b_diag(n_state), HB(n_obs, n_state), Z(n_obs, n_state))
      call compute_B_diag(B_s, B_t, b_diag)

      !$omp parallel do default(shared) private(i, j) schedule(static)
      do j = 1, n_state
        do i = 1, n_obs
          HB(i, j) = BHt(j, i)
        end do
      end do
      !$omp end parallel do

      call cholesky_tri_solve_mat(L_S, HB, Z)
      deallocate(HB)

      !$omp parallel do default(shared) private(j) schedule(static)
      do j = 1, n_state
        res%post_var(j) = max(b_diag(j) - sum(Z(:, j)**2), 0.0_wp)
        res%post_sd(j)  = sqrt(res%post_var(j))
      end do
      !$omp end parallel do

      deallocate(b_diag, Z)
    else
      res%post_var = 0.0_wp
      res%post_sd  = 0.0_wp
    end if

    deallocate(BHt, L_S, d_prior, w, res_y)
  end subroutine solve_cholesky

  ! ============================================================================
  ! 2. MATRIX-FREE PRECONDITIONED CONJUGATE GRADIENT (PCG) + HUTCHINSON PROBES
  ! ============================================================================
  subroutine solve_pcg(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, &
                       cfg, res, skip_variance)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res
    logical,               intent(in)  :: skip_variance

    type(sparse_h_t) :: H_sp
    integer :: n_obs, n_state, p, i, n_probes, p_iter
    logical :: p_conv
    real(wp), allocatable :: b_diag(:), s_diag(:), m_inv(:)
    real(wp), allocatable :: d_prior(:), hxa(:), w(:), u(:), dx(:), hx_post(:), res_y(:)
    real(wp), allocatable :: var_red(:), z_probe(:), Bz(:), rhs_p(:), w_p(:), Htw_p(:), Az(:)

    n_obs   = size(H_mat, 1)
    n_state = size(H_mat, 2)

    if (cfg%verbose) then
      print *, "--- Solver: Matrix-Free PCG (Jacobi Preconditioner + Hutchinson Probes) ---"
    end if

    call build_sparse_h(H_mat, H_sp)

    allocate(b_diag(n_state), s_diag(n_obs), m_inv(n_obs))
    call compute_B_diag(B_s, B_t, b_diag)
    call compute_S_diag_jacobi(H_sp, b_diag, r_diag, s_diag)
    m_inv = 1.0_wp / s_diag

    ! Prior innovation d = y - (H * xa + bg)
    allocate(hxa(n_obs), d_prior(n_obs), w(n_obs))
    call sparse_h_matvec(H_sp, xa, hxa)
    d_prior = y_obs - hxa
    if (add_bg) d_prior = d_prior - y_bg
    deallocate(hxa)

    ! Solve S * w = d_prior matrix-free via PCG
    call pcg_solve_S(H_sp, B_s, B_t, r_diag, m_inv, d_prior, w, &
                     cfg%pcg_tol, cfg%pcg_max_iter, res%n_iter, res%converged)

    if (cfg%verbose) then
      print '(A, I6, A, L1)', "   > PCG iterations: ", res%n_iter, ", converged: ", res%converged
    end if

    ! Posterior state: x_post = xa + (B_t (x) B_s) * (H^T * w)
    allocate(u(n_state), dx(n_state))
    allocate(res%x_post(n_state), res%post_var(n_state), res%post_sd(n_state))
    call sparse_ht_matvec(H_sp, w, u)
    call apply_kron_B_vec(B_s, B_t, u, dx)
    res%x_post = xa + dx
    deallocate(u, dx)

    ! Exact matrix-free Chi-Square diagnostics
    allocate(hx_post(n_obs), res_y(n_obs))
    call sparse_h_matvec(H_sp, res%x_post, hx_post)
    res_y = y_obs - hx_post
    if (add_bg) res_y = res_y - y_bg

    res%cost_obs   = sum((res_y**2) / r_diag)
    res%chi2_total = dot_product(d_prior, w)
    res%cost_prior = max(res%chi2_total - res%cost_obs, 0.0_wp)
    res%chi2_red   = res%chi2_total / real(max(n_obs, 1), wp)
    deallocate(hx_post, res_y, d_prior, w)

    ! Posterior variance diagonal via Hutchinson / Rademacher probing (OpenMP parallel)
    if (.not. skip_variance) then
      n_probes = max(cfg%n_probes, 1)
      if (cfg%verbose) then
        print '(A, I6, A)', "   > Estimating posterior variance diagonal with ", n_probes, " Hutchinson probes..."
      end if

      allocate(var_red(n_state))
      var_red = 0.0_wp

      !$omp parallel default(shared) &
      !$omp private(p, i, p_iter, p_conv, z_probe, Bz, rhs_p, w_p, Htw_p, Az) &
      !$omp reduction(+:var_red)
      allocate(z_probe(n_state), Bz(n_state), rhs_p(n_obs), w_p(n_obs), Htw_p(n_state), Az(n_state))
      !$omp do schedule(dynamic)
      do p = 1, n_probes
        call generate_rademacher_vec(p, n_state, z_probe)
        call apply_kron_B_vec(B_s, B_t, z_probe, Bz)
        call sparse_h_matvec(H_sp, Bz, rhs_p)
        call pcg_solve_S(H_sp, B_s, B_t, r_diag, m_inv, rhs_p, w_p, &
                         cfg%pcg_tol, cfg%pcg_max_iter, p_iter, p_conv)
        call sparse_ht_matvec(H_sp, w_p, Htw_p)
        call apply_kron_B_vec(B_s, B_t, Htw_p, Az)
        do i = 1, n_state
          var_red(i) = var_red(i) + z_probe(i) * Az(i)
        end do
      end do
      !$omp end do
      deallocate(z_probe, Bz, rhs_p, w_p, Htw_p, Az)
      !$omp end parallel

      var_red = var_red / real(n_probes, wp)

      !$omp parallel do default(shared) private(i) schedule(static)
      do i = 1, n_state
        res%post_var(i) = max(b_diag(i) - max(var_red(i), 0.0_wp), 0.0_wp)
        res%post_sd(i)  = sqrt(res%post_var(i))
      end do
      !$omp end parallel do

      deallocate(var_red)
    else
      res%post_var = 0.0_wp
      res%post_sd  = 0.0_wp
    end if

    deallocate(b_diag, s_diag, m_inv)
    call destroy_sparse_h(H_sp)
  end subroutine solve_pcg

  !> Core matrix-free Preconditioned Conjugate Gradient for S * w = rhs.
  subroutine pcg_solve_S(H_sp, B_s, B_t, r_diag, m_inv, rhs, w, tol, max_iter, n_iter, converged)
    type(sparse_h_t), intent(in)  :: H_sp
    real(wp),         intent(in)  :: B_s(:,:)
    real(wp),         intent(in)  :: B_t(:,:)
    real(wp),         intent(in)  :: r_diag(:)
    real(wp),         intent(in)  :: m_inv(:)
    real(wp),         intent(in)  :: rhs(:)
    real(wp),         intent(out) :: w(:)
    real(wp),         intent(in)  :: tol
    integer,          intent(in)  :: max_iter
    integer,          intent(out) :: n_iter
    logical,          intent(out) :: converged

    integer :: n_obs, k
    real(wp), allocatable :: r(:), z(:), p(:), q(:)
    real(wp) :: rhs_norm, r_norm, rho, rho_new, pq, alpha, beta

    n_obs = size(rhs)
    w = 0.0_wp
    rhs_norm = norm2(rhs)
    if (rhs_norm <= 1.0e-30_wp) then
      n_iter = 0
      converged = .true.
      return
    end if

    allocate(r(n_obs), z(n_obs), p(n_obs), q(n_obs))
    r = rhs
    z = m_inv * r
    p = z
    rho = dot_product(r, z)
    converged = .false.
    n_iter = 0

    do k = 1, max_iter
      n_iter = k
      call apply_S_vec(H_sp, B_s, B_t, r_diag, p, q)
      pq = dot_product(p, q)
      if (pq <= 1.0e-30_wp) then
        converged = .true.
        exit
      end if

      alpha = rho / pq
      w = w + alpha * p
      r = r - alpha * q

      r_norm = norm2(r)
      if (r_norm <= tol * rhs_norm) then
        converged = .true.
        exit
      end if

      z = m_inv * r
      rho_new = dot_product(r, z)
      if (abs(rho) <= 1.0e-30_wp) exit
      beta = rho_new / rho
      p = z + beta * p
      rho = rho_new
    end do

    deallocate(r, z, p, q)
  end subroutine pcg_solve_S

  !> Deterministic, thread-safe Rademacher (+1/-1) vector generator using Xorshift64.
  !> Uses only bitwise shifts and XOR so it never triggers signed integer overflow.
  subroutine generate_rademacher_vec(seed_idx, n, vec)
    integer,  intent(in)  :: seed_idx
    integer,  intent(in)  :: n
    real(wp), intent(out) :: vec(:)

    integer(int64) :: state
    integer :: i

    ! Non-zero Xorshift64 state seeded uniquely by probe index
    state = ieor(int(seed_idx, int64) * 1000003_int64 + 88172645463325252_int64, &
                 1442695040888963407_int64)
    if (state == 0_int64) state = 88172645463325252_int64

    ! Warm up 4 steps to mix seed bits
    do i = 1, 4
      state = ieor(state, ishft(state, 13))
      state = ieor(state, ishft(state, -7))
      state = ieor(state, ishft(state, 17))
    end do

    do i = 1, n
      state = ieor(state, ishft(state, 13))
      state = ieor(state, ishft(state, -7))
      state = ieor(state, ishft(state, 17))
      if (btest(state, 0)) then
        vec(i) = 1.0_wp
      else
        vec(i) = -1.0_wp
      end if
    end do
  end subroutine generate_rademacher_vec

  ! ============================================================================
  ! 3. LOW-RANK PRIOR APPROXIMATION (dsyevd + KRONECKER WOODBURY IN O(r^3))
  ! ============================================================================
  subroutine solve_low_rank(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, &
                            cfg, res, skip_variance)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res
    logical,               intent(in)  :: skip_variance

    integer :: n_obs, n_state, n_grid, n_time, ks, kt, r, info
    integer :: i, a, b, m, q, ig, t, idx
    real(wp), allocatable :: U_s(:,:), lam_s(:), U_t(:,:), lam_t(:), lam_kron(:)
    real(wp), allocatable :: G(:,:), G_scaled(:,:), A_r(:,:), L_r(:,:)
    real(wp), allocatable :: d_prior(:), c_vec(:), alpha(:), res_y(:)
    real(wp), allocatable :: H_i(:,:), tmp_gt(:,:), proj(:,:), alpha_mat(:,:), dx_mat(:,:)
    real(wp), allocatable :: I_r(:,:), M_inv(:,:), M_q(:,:), W_q(:,:), var_lr(:), b_diag(:)
    real(wp), allocatable :: us_var(:), ut_var(:)

    n_obs   = size(H_mat, 1)
    n_state = size(H_mat, 2)
    n_grid  = size(B_s, 1)
    n_time  = size(B_t, 1)

    if (cfg%verbose) then
      print *, "--- Solver: Low-Rank Truncated Kronecker Eigendecomposition (dsyevd + Woodbury) ---"
    end if

    ! Independent symmetric eigendecompositions of B_s and B_t
    call sym_eig_top_k(B_s, cfg%low_rank_ks, cfg%low_rank_energy, U_s, lam_s, ks, info)
    if (info /= 0) then
      print *, "ERROR: dsyevd on B_s failed with info =", info
      stop 1
    end if

    call sym_eig_top_k(B_t, cfg%low_rank_kt, cfg%low_rank_energy, U_t, lam_t, kt, info)
    if (info /= 0) then
      print *, "ERROR: dsyevd on B_t failed with info =", info
      stop 1
    end if

    r = ks * kt
    res%eff_rank = r
    if (cfg%verbose) then
      print '(A, I5, A, I5, A, I6, A, I7)', "   > Selected rank: ks=", ks, ", kt=", kt, &
            " => r = ", r, " (vs n_state = ", n_state
    end if

    allocate(res%x_post(n_state), res%post_var(n_state), res%post_sd(n_state))

    if (r == 0) then
      res%x_post = xa
      call compute_B_diag(B_s, B_t, res%post_var)
      res%post_sd = sqrt(max(res%post_var, 0.0_wp))
      allocate(res_y(n_obs))
      res_y = y_obs - matmul(H_mat, xa)
      if (add_bg) res_y = res_y - y_bg
      res%cost_obs   = sum((res_y**2) / r_diag)
      res%cost_prior = 0.0_wp
      res%chi2_total = res%cost_obs
      res%chi2_red   = res%chi2_total / real(max(n_obs, 1), wp)
      res%n_iter     = 1
      res%converged  = .true.
      deallocate(U_s, lam_s, U_t, lam_t, res_y)
      return
    end if

    ! Kronecker eigenvalues: lam_kron((a-1)*ks + b) = lam_t(a) * lam_s(b)
    allocate(lam_kron(r))
    do a = 1, kt
      do b = 1, ks
        lam_kron((a - 1) * ks + b) = lam_t(a) * lam_s(b)
      end do
    end do

    ! Compute G = H * (U_t (x) U_s) of shape (n_obs, r) without forming U
    ! Row i of G is vec(U_s^T * H_i * U_t)
    allocate(G(n_obs, r))
    !$omp parallel default(shared) private(i, H_i, tmp_gt, proj)
    allocate(H_i(n_grid, n_time), tmp_gt(n_grid, kt), proj(ks, kt))
    !$omp do schedule(static)
    do i = 1, n_obs
      H_i    = reshape(H_mat(i, :), [n_grid, n_time])
      tmp_gt = matmul(H_i, U_t)
      proj   = matmul(transpose(U_s), tmp_gt)
      G(i, :) = reshape(proj, [r])
    end do
    !$omp end do
    deallocate(H_i, tmp_gt, proj)
    !$omp end parallel

    ! Form Woodbury subspace matrix A_r = Lambda^{-1} + G^T * R^{-1} * G (r x r)
    allocate(G_scaled(n_obs, r), A_r(r, r), L_r(r, r))
    !$omp parallel do default(shared) private(i) schedule(static)
    do i = 1, n_obs
      G_scaled(i, :) = G(i, :) / r_diag(i)
    end do
    !$omp end parallel do

    A_r = matmul(transpose(G), G_scaled)
    do m = 1, r
      A_r(m, m) = A_r(m, m) + 1.0_wp / lam_kron(m)
    end do

    call cholesky_factor(A_r, L_r, info)
    deallocate(A_r)
    if (info /= 0) then
      print *, "ERROR: Cholesky factorization of Woodbury matrix A_r failed with info =", info
      stop 1
    end if

    ! Prior innovation d = y - (H * xa + bg)
    allocate(d_prior(n_obs), c_vec(r), alpha(r))
    d_prior = y_obs - matmul(H_mat, xa)
    if (add_bg) d_prior = d_prior - y_bg

    ! c = G^T * R^{-1} * d_prior, solve A_r * alpha = c
    c_vec = matmul(transpose(G_scaled), d_prior)
    call cholesky_solve_vec(L_r, c_vec, alpha, info)
    if (info /= 0) then
      print *, "ERROR: Cholesky solve of A_r failed with info =", info
      stop 1
    end if

    ! Posterior state: x_post = xa + (U_t (x) U_s) * alpha = xa + vec(U_s * mat(alpha) * U_t^T)
    allocate(alpha_mat(ks, kt), dx_mat(n_grid, n_time))
    alpha_mat = reshape(alpha, [ks, kt])
    dx_mat = matmul(matmul(U_s, alpha_mat), transpose(U_t))
    res%x_post = xa + reshape(dx_mat, [n_state])
    deallocate(alpha_mat, dx_mat)

    ! Exact low-rank Chi-Square diagnostics via Woodbury:
    ! d^T (G Lambda G^T + R)^{-1} d = d^T R^{-1} d - c^T A_r^{-1} c = d^T R^{-1} d - c^T alpha
    allocate(res_y(n_obs))
    res_y = y_obs - matmul(H_mat, res%x_post)
    if (add_bg) res_y = res_y - y_bg

    res%cost_obs   = sum((res_y**2) / r_diag)
    res%chi2_total = sum((d_prior**2) / r_diag) - dot_product(c_vec, alpha)
    res%cost_prior = max(res%chi2_total - res%cost_obs, 0.0_wp)
    res%chi2_red   = res%chi2_total / real(max(n_obs, 1), wp)
    res%n_iter     = 1
    res%converged  = .true.

    ! Exact low-rank posterior covariance diagonal:
    ! diag(U A_r^{-1} U^T) + unresolved prior diagonal (B_diag - B_lr_diag)
    if (.not. skip_variance) then
      allocate(I_r(r, r), M_inv(r, r), var_lr(n_state), b_diag(n_state))
      I_r = 0.0_wp
      do m = 1, r
        I_r(m, m) = 1.0_wp
      end do
      ! M_inv = L_r^{-1}, so A_r^{-1} = M_inv^T * M_inv
      call cholesky_tri_solve_mat(L_r, I_r, M_inv)
      deallocate(I_r)

      var_lr = 0.0_wp
      !$omp parallel default(shared) private(q, M_q, W_q) reduction(+:var_lr)
      allocate(M_q(ks, kt), W_q(n_grid, n_time))
      !$omp do schedule(static)
      do q = 1, r
        M_q = reshape(M_inv(q, :), [ks, kt])
        W_q = matmul(matmul(U_s, M_q), transpose(U_t))
        var_lr = var_lr + reshape(W_q**2, [n_state])
      end do
      !$omp end do
      deallocate(M_q, W_q)
      !$omp end parallel

      ! Compute exact prior diagonal and low-rank prior diagonal to restore unresolved tail variance
      call compute_B_diag(B_s, B_t, b_diag)
      allocate(us_var(n_grid), ut_var(n_time))
      do ig = 1, n_grid
        us_var(ig) = sum(lam_s * (U_s(ig, :)**2))
      end do
      do t = 1, n_time
        ut_var(t) = sum(lam_t * (U_t(t, :)**2))
      end do

      !$omp parallel do default(shared) private(t, ig, idx) schedule(static)
      do t = 1, n_time
        idx = (t - 1) * n_grid
        do ig = 1, n_grid
          res%post_var(idx + ig) = max(var_lr(idx + ig) + &
                                       max(b_diag(idx + ig) - us_var(ig) * ut_var(t), 0.0_wp), 0.0_wp)
          res%post_sd(idx + ig)  = sqrt(res%post_var(idx + ig))
        end do
      end do
      !$omp end parallel do

      deallocate(M_inv, var_lr, b_diag, us_var, ut_var)
    else
      res%post_var = 0.0_wp
      res%post_sd  = 0.0_wp
    end if

    deallocate(U_s, lam_s, U_t, lam_t, lam_kron, G, G_scaled, L_r, d_prior, c_vec, alpha, res_y)
  end subroutine solve_low_rank

  ! ============================================================================
  ! 4. SEQUENTIAL / LOCALIZED KALMAN SMOOTHER (Mini-Batch + Gaspari-Cohn)
  ! ============================================================================
  subroutine solve_seq_kalman(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, &
                              cfg, res, skip_variance)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res
    logical,               intent(in)  :: skip_variance

    integer :: n_obs, n_state, n_grid, n_time
    integer :: batch_sz, n_batches, b, j, obs1, obs2, mb
    integer :: t1, t2, nt_loc, ns_loc, s1, s2, info
    integer :: ov_t1, ov_t2, ov_nt, ov_ns, off_b, off_j, k, i, t, loc_blocks
    logical :: use_loc
    real(wp) :: loc_rad, dt_hr, c_half
    real(wp), allocatable :: B_t_loc(:,:), res_y(:)
    integer,  allocatable :: b_t1(:), b_t2(:), max_future_t1(:)
    type(seq_factor_t), allocatable :: Z_hist(:)

    real(wp), allocatable :: H_loc(:,:), Ht_loc(:,:), PHt_loc(:,:), S_b(:,:), L_b(:,:)
    real(wp), allocatable :: d_b(:), w_b(:), C_jb(:,:), PHt_T(:,:), Z_b_T(:,:)

    n_obs   = size(H_mat, 1)
    n_state = size(H_mat, 2)
    n_grid  = size(B_s, 1)
    n_time  = size(B_t, 1)

    batch_sz  = max(1, cfg%seq_batch_size)
    n_batches = (n_obs + batch_sz - 1) / batch_sz

    ! Determine localization radius (hours):
    !   < 0 : unlocalized (exact sequential Kalman)
    !   = 0 : auto = 3 * temp_corr_len
    !   > 0 : explicit localization radius in hours
    if (cfg%seq_loc_radius < 0.0_wp) then
      use_loc = .false.
      loc_rad = 0.0_wp
      loc_blocks = n_time
    else
      use_loc = .true.
      if (cfg%seq_loc_radius > 0.0_wp) then
        loc_rad = cfg%seq_loc_radius
      else
        loc_rad = max(3.0_wp * cfg%temp_corr_len, real(max(cfg%time_res_hours, 1), wp))
      end if
      loc_blocks = ceiling(loc_rad / real(max(cfg%time_res_hours, 1), wp))
    end if

    if (cfg%verbose) then
      print '(A, I5, A, I5)', "--- Solver: Sequential Localized Kalman Smoother (batches=", &
            n_batches, ", batch_size=", batch_sz
      if (use_loc) then
        print '(A, F8.2, A, I5, A)', "   > Gaspari-Cohn temporal localization radius: ", &
              loc_rad, " h (", loc_blocks, " time blocks)"
      else
        print *, "   > Unlocalized exact sequential mode"
      end if
    end if

    ! Build localized temporal covariance B_t_loc = B_t (o) rho_GC
    allocate(B_t_loc(n_time, n_time))
    if (use_loc) then
      c_half = 0.5_wp * loc_rad
      do j = 1, n_time
        do i = 1, n_time
          dt_hr = abs(real(i - j, wp)) * real(max(cfg%time_res_hours, 1), wp)
          B_t_loc(i, j) = B_t(i, j) * gaspari_cohn(dt_hr / max(c_half, 1.0e-12_wp))
        end do
      end do
    else
      B_t_loc = B_t
    end if

    ! Pre-scan active time windows [b_t1(b), b_t2(b)] for each batch
    allocate(b_t1(n_batches), b_t2(n_batches), max_future_t1(n_batches))
    do b = 1, n_batches
      obs1 = (b - 1) * batch_sz + 1
      obs2 = min(b * batch_sz, n_obs)
      if (.not. use_loc) then
        b_t1(b) = 1
        b_t2(b) = n_time
      else
        t1 = n_time + 1
        t2 = 0
        do t = 1, n_time
          s1 = (t - 1) * n_grid + 1
          s2 = t * n_grid
          if (any(abs(H_mat(obs1:obs2, s1:s2)) > 0.0_wp)) then
            t1 = min(t1, t)
            t2 = max(t2, t)
          end if
        end do
        if (t2 == 0) then
          b_t1(b) = 1
          b_t2(b) = 0
        else
          b_t1(b) = max(1, t1 - loc_blocks)
          b_t2(b) = min(n_time, t2 + loc_blocks)
        end if
      end if
    end do

    ! Compute minimum future t1 so expired Z_hist factors can be deallocated for O(1) memory in T
    max_future_t1(n_batches) = n_time + 1
    do b = n_batches - 1, 1, -1
      if (b_t2(b + 1) >= b_t1(b + 1)) then
        max_future_t1(b) = min(max_future_t1(b + 1), b_t1(b + 1))
      else
        max_future_t1(b) = max_future_t1(b + 1)
      end if
    end do

    allocate(res%x_post(n_state), res%post_var(n_state), res%post_sd(n_state))
    res%x_post = xa
    if (.not. skip_variance) then
      call compute_B_diag(B_s, B_t, res%post_var)
    else
      res%post_var = 0.0_wp
    end if
    res%chi2_total = 0.0_wp

    allocate(Z_hist(n_batches))

    ! Sequential assimilation loop over mini-batches
    do b = 1, n_batches
      obs1 = (b - 1) * batch_sz + 1
      obs2 = min(b * batch_sz, n_obs)
      mb   = obs2 - obs1 + 1
      t1   = b_t1(b)
      t2   = b_t2(b)

      ! Handle empty-footprint batch
      if (t2 < t1) then
        allocate(d_b(mb))
        d_b = y_obs(obs1:obs2)
        if (add_bg) d_b = d_b - y_bg(obs1:obs2)
        res%chi2_total = res%chi2_total + sum((d_b**2) / r_diag(obs1:obs2))
        deallocate(d_b)
        cycle
      end if

      nt_loc = t2 - t1 + 1
      ns_loc = nt_loc * n_grid
      s1     = (t1 - 1) * n_grid + 1
      s2     = t2 * n_grid

      allocate(H_loc(mb, ns_loc), Ht_loc(ns_loc, mb), PHt_loc(ns_loc, mb))
      H_loc  = H_mat(obs1:obs2, s1:s2)
      Ht_loc = transpose(H_loc)

      ! Innovation d_b = y_b - (H_b * x_curr + bg_b)
      allocate(d_b(mb), w_b(mb))
      d_b = y_obs(obs1:obs2) - matmul(H_loc, res%x_post(s1:s2))
      if (add_bg) d_b = d_b - y_bg(obs1:obs2)

      ! Step 1: Local Kronecker B_loc * H_b^T on active window [t1, t2]
      call apply_kron_B_mat(B_s, B_t_loc(t1:t2, t1:t2), Ht_loc, PHt_loc)

      ! Step 2: Subtract low-rank covariance updates from overlapping previous batches j < b
      do j = 1, b - 1
        if (.not. allocated(Z_hist(j)%Z)) cycle
        ov_t1 = max(t1, Z_hist(j)%t1)
        ov_t2 = min(t2, Z_hist(j)%t2)
        if (ov_t2 < ov_t1) cycle

        ov_nt = ov_t2 - ov_t1 + 1
        ov_ns = ov_nt * n_grid
        off_b = (ov_t1 - t1) * n_grid
        off_j = (ov_t1 - Z_hist(j)%t1) * n_grid

        ! C_jb = Z_j(ov)^T * H_b(ov)^T  (m_j x mb)
        allocate(C_jb(Z_hist(j)%m, mb))
        C_jb = matmul(transpose(Z_hist(j)%Z(off_j + 1 : off_j + ov_ns, :)), &
                      Ht_loc(off_b + 1 : off_b + ov_ns, :))

        ! PHt_loc(ov) -= Z_j(ov) * C_jb
        PHt_loc(off_b + 1 : off_b + ov_ns, :) = PHt_loc(off_b + 1 : off_b + ov_ns, :) - &
            matmul(Z_hist(j)%Z(off_j + 1 : off_j + ov_ns, :), C_jb)
        deallocate(C_jb)
      end do

      ! Step 3: Local innovation covariance S_b = H_b * (P * H_b^T) + R_b
      allocate(S_b(mb, mb), L_b(mb, mb))
      S_b = matmul(H_loc, PHt_loc)
      do i = 1, mb
        S_b(i, i) = S_b(i, i) + r_diag(obs1 + i - 1)
      end do

      call cholesky_factor(S_b, L_b, info)
      deallocate(S_b)
      if (info /= 0) then
        print *, "ERROR: Cholesky failed in seq_kalman batch ", b, " with info =", info
        stop 1
      end if

      ! Step 4: Solve S_b * w_b = d_b and update state + sequential chi2
      call cholesky_solve_vec(L_b, d_b, w_b, info)
      res%chi2_total = res%chi2_total + dot_product(d_b, w_b)
      res%x_post(s1:s2) = res%x_post(s1:s2) + matmul(PHt_loc, w_b)

      ! Step 5: Compute local Cholesky update factor Z_b = PHt_loc * L_b^{-T}
      ! Solve L_b * Z_b^T = PHt_loc^T
      allocate(PHt_T(mb, ns_loc), Z_b_T(mb, ns_loc))
      PHt_T = transpose(PHt_loc)
      call cholesky_tri_solve_mat(L_b, PHt_T, Z_b_T)
      deallocate(PHt_T)

      if (.not. skip_variance) then
        !$omp parallel do default(shared) private(k) schedule(static)
        do k = 1, ns_loc
          res%post_var(s1 + k - 1) = res%post_var(s1 + k - 1) - sum(Z_b_T(:, k)**2)
        end do
        !$omp end parallel do
      end if

      ! Store Z_b only if future batches can overlap [t1, t2]
      if (b < n_batches .and. t2 >= max_future_t1(b)) then
        Z_hist(b)%t1 = t1
        Z_hist(b)%t2 = t2
        Z_hist(b)%m  = mb
        allocate(Z_hist(b)%Z(ns_loc, mb))
        Z_hist(b)%Z = transpose(Z_b_T)
      end if

      ! Free expired previous factors outside all future windows
      do j = 1, b - 1
        if (allocated(Z_hist(j)%Z)) then
          if (Z_hist(j)%t2 < max_future_t1(b)) then
            deallocate(Z_hist(j)%Z)
          end if
        end if
      end do

      deallocate(H_loc, Ht_loc, PHt_loc, L_b, d_b, w_b, Z_b_T)
    end do

    ! Cleanup remaining history
    do b = 1, n_batches
      if (allocated(Z_hist(b)%Z)) deallocate(Z_hist(b)%Z)
    end do
    deallocate(Z_hist, B_t_loc, b_t1, b_t2, max_future_t1)

    if (.not. skip_variance) then
      where (res%post_var < 0.0_wp) res%post_var = 0.0_wp
      res%post_sd = sqrt(res%post_var)
    else
      res%post_sd = 0.0_wp
    end if

    ! Final Chi-Square breakdown
    allocate(res_y(n_obs))
    res_y = y_obs - matmul(H_mat, res%x_post)
    if (add_bg) res_y = res_y - y_bg
    res%cost_obs   = sum((res_y**2) / r_diag)
    res%cost_prior = max(res%chi2_total - res%cost_obs, 0.0_wp)
    res%chi2_red   = res%chi2_total / real(max(n_obs, 1), wp)
    res%n_iter     = n_batches
    res%converged  = .true.
    deallocate(res_y)
  end subroutine solve_seq_kalman

  !> 5th-order Gaspari-Cohn compactly supported localization correlation function.
  !> Support is z in [0, 2], where z = distance / (radius / 2).
  pure real(wp) function gaspari_cohn(z) result(val)
    real(wp), intent(in) :: z
    real(wp) :: az

    az = abs(z)
    if (az <= 1.0_wp) then
      val = 1.0_wp - 0.25_wp * az**5 + 0.5_wp * az**4 + (5.0_wp / 8.0_wp) * az**3 - (5.0_wp / 3.0_wp) * az**2
    else if (az < 2.0_wp) then
      val = (1.0_wp / 12.0_wp) * az**5 - 0.5_wp * az**4 + (5.0_wp / 8.0_wp) * az**3 + &
            (5.0_wp / 3.0_wp) * az**2 - 5.0_wp * az + 4.0_wp - (2.0_wp / 3.0_wp) / az
    else
      val = 0.0_wp
    end if
    val = max(val, 0.0_wp)
  end function gaspari_cohn

  ! ============================================================================
  ! 5. LOG-NORMAL / NON-NEGATIVE FLUX TRANSFORM (GAUSS-NEWTON MAP WRAPPER)
  ! ============================================================================
  ! Parameterizes x = xa * exp(u) with prior u ~ N(0, B), preventing negative fluxes.
  ! Wraps any linear solver ('cholesky', 'pcg', 'low_rank', 'seq_kalman').
  subroutine solve_lognormal_gn(H_mat, B_s, B_t, r_diag, y_obs, y_bg, xa, add_bg, cfg, res)
    real(wp),              intent(in)  :: H_mat(:,:)
    real(wp),              intent(in)  :: B_s(:,:)
    real(wp),              intent(in)  :: B_t(:,:)
    real(wp),              intent(in)  :: r_diag(:)
    real(wp),              intent(in)  :: y_obs(:)
    real(wp),              intent(in)  :: y_bg(:)
    real(wp),              intent(in)  :: xa(:)
    logical,               intent(in)  :: add_bg
    type(solver_config_t), intent(in)  :: cfg
    type(solver_result_t), intent(out) :: res

    integer :: n_obs, n_state, iter, i, j
    real(wp), allocatable :: u(:), u_a(:), u_new(:), x_curr(:), J_k(:,:)
    real(wp), allocatable :: y_eff(:), zero_bg(:), f_curr(:), res_y(:)
    real(wp) :: step_norm, rel_step, max_du, damp
    type(solver_config_t) :: inner_cfg
    type(solver_result_t) :: inner_res
    logical :: converged

    n_obs   = size(H_mat, 1)
    n_state = size(H_mat, 2)

    if (any(xa <= 0.0_wp)) then
      print *, "ERROR: use_lognormal = .true. requires strictly positive prior xa > 0."
      stop 1
    end if

    if (cfg%verbose) then
      print *, "=== Log-Normal Non-Negative Transform (Gauss-Newton MAP Wrapper) ==="
      print '(A, A, A, I3, A, ES10.2)', "   > Inner solver: ", trim(cfg%method), &
            ", gn_max_iter=", cfg%gn_max_iter, ", gn_tol=", cfg%gn_tol
    end if

    inner_cfg = cfg
    inner_cfg%use_lognormal = .false.
    inner_cfg%verbose = .false.

    allocate(u(n_state), u_a(n_state), u_new(n_state), x_curr(n_state))
    allocate(J_k(n_obs, n_state), y_eff(n_obs), zero_bg(n_obs), f_curr(n_obs))

    u = 0.0_wp
    u_a = 0.0_wp
    zero_bg = 0.0_wp
    x_curr = xa
    converged = .false.

    do iter = 1, max(1, cfg%gn_max_iter)
      ! Form Jacobian J_k = H * diag(x_curr)
      !$omp parallel do default(shared) private(i, j) schedule(static)
      do j = 1, n_state
        do i = 1, n_obs
          J_k(i, j) = H_mat(i, j) * x_curr(j)
        end do
      end do
      !$omp end parallel do

      ! Forward model f(u) = H * x_curr (+ y_bg)
      f_curr = matmul(H_mat, x_curr)
      if (add_bg) f_curr = f_curr + y_bg

      ! Effective linearized observation: y_eff = y_obs - f(u) + J_k * u
      y_eff = y_obs - f_curr + matmul(J_k, u)

      ! Linear Gauss-Newton step via selected inner solver (skip variance on intermediate steps)
      call dispatch_linear_solver(J_k, B_s, B_t, r_diag, y_eff, zero_bg, u_a, .false., &
                                  inner_cfg, inner_res, skip_variance=.true.)

      ! Damp overly large log-space jumps to maintain stability
      max_du = maxval(abs(inner_res%x_post - u))
      if (max_du > 2.0_wp) then
        damp = 2.0_wp / max_du
      else
        damp = 1.0_wp
      end if
      u_new = u + damp * (inner_res%x_post - u)
      ! Guard against exp overflow/underflow
      u_new = min(max(u_new, -15.0_wp), 15.0_wp)

      step_norm = norm2(u_new - u)
      rel_step  = step_norm / max(norm2(u_new), 1.0_wp)
      u = u_new
      x_curr = xa * exp(u)

      if (cfg%verbose) then
        print '(A, I3, A, ES11.3, A, F10.4, A, F10.4)', "   > GN iter ", iter, &
              ": rel_step = ", rel_step, ", x range = [", minval(x_curr), ", ", maxval(x_curr)
      end if

      if (rel_step < cfg%gn_tol) then
        converged = .true.
        exit
      end if
    end do

    ! Final evaluation at converged u* to compute posterior variance and MAP diagnostics
    !$omp parallel do default(shared) private(i, j) schedule(static)
    do j = 1, n_state
      do i = 1, n_obs
        J_k(i, j) = H_mat(i, j) * x_curr(j)
      end do
    end do
    !$omp end parallel do

    f_curr = matmul(H_mat, x_curr)
    if (add_bg) f_curr = f_curr + y_bg
    y_eff = y_obs - f_curr + matmul(J_k, u)

    call dispatch_linear_solver(J_k, B_s, B_t, r_diag, y_eff, zero_bg, u_a, .false., &
                                inner_cfg, inner_res, skip_variance=.false.)

    allocate(res%x_post(n_state), res%post_var(n_state), res%post_sd(n_state))
    res%x_post   = x_curr
    ! Delta-method posterior uncertainty in physical space: sigma_x = x_post * sigma_u
    res%post_sd  = res%x_post * inner_res%post_sd
    res%post_var = res%post_sd**2

    ! Nonlinear observation cost + log-space prior cost
    allocate(res_y(n_obs))
    res_y = y_obs - matmul(H_mat, res%x_post)
    if (add_bg) res_y = res_y - y_bg
    res%cost_obs   = sum((res_y**2) / r_diag)
    res%cost_prior = inner_res%cost_prior
    res%chi2_total = res%cost_obs + res%cost_prior
    res%chi2_red   = res%chi2_total / real(max(n_obs, 1), wp)
    res%n_iter     = min(iter, max(1, cfg%gn_max_iter))
    res%eff_rank   = inner_res%eff_rank
    res%converged  = converged

    deallocate(u, u_a, u_new, x_curr, J_k, y_eff, zero_bg, f_curr, res_y)
  end subroutine solve_lognormal_gn

end module inversion_solvers
