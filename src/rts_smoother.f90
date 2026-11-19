module rts_smoother
  use iso_fortran_env, only: wp => real64
  use stdlib_linalg, only: solve
  implicit none
  private

  public :: run_rts_smoother
  public :: compute_group_uncertainty
  public :: chol_spd_solve_and_logdet

  real(wp), parameter :: PI = 3.14159265358979323846_wp

contains

  !> Cholesky factorization L*L^T = A for symmetric positive definite A,
  !> returning log(det(A)), x = A^{-1} b, and optionally Xmat = A^{-1} Bmat.
  !> Sets info = 0 on success, >0 if not SPD (caller can fallback to LU solve).
  subroutine chol_spd_solve_and_logdet(A, b, x, logdet, info, Bmat, Xmat)
    real(wp), intent(in)  :: A(:,:)
    real(wp), intent(in)  :: b(:)
    real(wp), intent(out) :: x(:)
    real(wp), intent(out) :: logdet
    integer,  intent(out) :: info
    real(wp), intent(in),  optional :: Bmat(:,:)
    real(wp), intent(out), optional :: Xmat(:,:)

    integer :: n, i, j, k, ncol
    real(wp), allocatable :: L(:,:), y(:), Ymat(:,:)
    real(wp) :: s

    n = size(A, 1)
    allocate(L(n, n))
    L = 0.0_wp
    info = 0

    do i = 1, n
      do j = 1, i
        s = A(i, j)
        do k = 1, j - 1
          s = s - L(i, k) * L(j, k)
        end do
        if (i == j) then
          if (s <= 0.0_wp) then
            info = i
            return
          end if
          L(i, j) = sqrt(s)
        else
          L(i, j) = s / L(j, j)
        end if
      end do
    end do

    logdet = 0.0_wp
    do i = 1, n
      logdet = logdet + 2.0_wp * log(L(i, i))
    end do

    ! Forward substitution: L * y = b
    allocate(y(n))
    do i = 1, n
      s = b(i)
      do k = 1, i - 1
        s = s - L(i, k) * y(k)
      end do
      y(i) = s / L(i, i)
    end do

    ! Back substitution: L^T * x = y
    do i = n, 1, -1
      s = y(i)
      do k = i + 1, n
        s = s - L(k, i) * x(k)
      end do
      x(i) = s / L(i, i)
    end do

    if (present(Bmat) .and. present(Xmat)) then
      ncol = size(Bmat, 2)
      allocate(Ymat(n, ncol))
      do j = 1, ncol
        do i = 1, n
          s = Bmat(i, j)
          do k = 1, i - 1
            s = s - L(i, k) * Ymat(k, j)
          end do
          Ymat(i, j) = s / L(i, i)
        end do
        do i = n, 1, -1
          s = Ymat(i, j)
          do k = i + 1, n
            s = s - L(k, i) * Xmat(k, j)
          end do
          Xmat(i, j) = s / L(i, i)
        end do
      end do
    end if
  end subroutine chol_spd_solve_and_logdet


  !> Exact Linear-Gaussian Kalman Filter + Rauch-Tung-Striebel (RTS) Smoother.
  !>
  !> Model:
  !>   y_t       = c_obs(t,:) + Z(:,:,t) * alpha_t + eps_t,  eps_t ~ N(0, diag(R_var(t,:)))
  !>   alpha_{t+1} = T_mat * alpha_t + eta_t,                 eta_t ~ N(0, Q_mat)
  !>   alpha_1   ~ N(a1, P1)   (strictly finite covariance — avoids diffuse breakdown!)
  !>
  !> Uses Joseph-stabilized covariance updates for guaranteed PSD stability and
  !> stores lag smoother gains J_gain(:,:,t) = P_{t|t} T^T P_{t+1|t}^{-1} for
  !> exact O(L m^2) temporally correlated uncertainty aggregation.
  subroutine run_rts_smoother(Y, Y_valid, Z, c_obs, T_mat, Q_mat, R_var, a1, P1, &
                              a_sm, P_sm, J_gain, std_innov, daily_chi2, daily_dof, &
                              loglik, chi2_total, dof_total)
    real(wp), intent(in)  :: Y(:,:)          ! (n_time, n_rec)
    logical,  intent(in)  :: Y_valid(:,:)    ! (n_time, n_rec)
    real(wp), intent(in)  :: Z(:,:,:)        ! (n_rec, m, n_time)
    real(wp), intent(in)  :: c_obs(:,:)      ! (n_time, n_rec)
    real(wp), intent(in)  :: T_mat(:,:)      ! (m, m)
    real(wp), intent(in)  :: Q_mat(:,:)      ! (m, m)
    real(wp), intent(in)  :: R_var(:,:)      ! (n_time, n_rec)
    real(wp), intent(in)  :: a1(:)           ! (m)
    real(wp), intent(in)  :: P1(:,:)         ! (m, m)

    real(wp), allocatable, intent(out) :: a_sm(:,:)        ! (m, n_time)
    real(wp), allocatable, intent(out) :: P_sm(:,:,:)      ! (m, m, n_time)
    real(wp), allocatable, intent(out) :: J_gain(:,:,:)    ! (m, m, n_time-1)
    real(wp), allocatable, intent(out) :: std_innov(:,:)   ! (n_time, n_rec)
    real(wp), allocatable, intent(out) :: daily_chi2(:)    ! (n_time)
    integer,  allocatable, intent(out) :: daily_dof(:)     ! (n_time)
    real(wp), intent(out) :: loglik, chi2_total
    integer,  intent(out) :: dof_total

    integer :: nt, nrec, m, t, r, k, n_ok, info
    integer, allocatable :: ok_idx(:)
    real(wp), allocatable :: a_pred(:,:), P_pred(:,:,:)
    real(wp), allocatable :: a_filt(:,:), P_filt(:,:,:)
    real(wp), allocatable :: a_cur(:), P_cur(:,:), a_f(:), P_f(:,:)
    real(wp), allocatable :: Z_ok(:,:), v_ok(:), F_ok(:,:), Finv_v(:)
    real(wp), allocatable :: ZP(:,:), Finv_ZP(:,:), K_t(:,:), I_KZ(:,:), KRKt(:,:)
    real(wp), allocatable :: eye_m(:,:), TPf(:,:), Pp_reg(:,:), Jt_T(:,:)
    real(wp) :: logdet, qf, max_diag, jitter

    nt   = size(Y, 1)
    nrec = size(Y, 2)
    m    = size(a1)

    allocate(a_pred(m, nt), P_pred(m, m, nt))
    allocate(a_filt(m, nt), P_filt(m, m, nt))
    allocate(a_sm(m, nt),   P_sm(m, m, nt))
    allocate(J_gain(m, m, max(nt - 1, 1)))
    allocate(std_innov(nt, nrec))
    allocate(daily_chi2(nt), daily_dof(nt))

    allocate(a_cur(m), P_cur(m, m), a_f(m), P_f(m, m))
    allocate(eye_m(m, m), I_KZ(m, m), KRKt(m, m), TPf(m, m), Pp_reg(m, m), Jt_T(m, m))
    allocate(ok_idx(nrec))

    eye_m = 0.0_wp
    do k = 1, m
      eye_m(k, k) = 1.0_wp
    end do

    std_innov  = -9999.0_wp  ! sentinel for missing observation
    daily_chi2 = 0.0_wp
    daily_dof  = 0
    loglik     = 0.0_wp
    chi2_total = 0.0_wp
    dof_total  = 0

    a_cur = a1
    P_cur = 0.5_wp * (P1 + transpose(P1))

    ! ==================== FORWARD KALMAN FILTER ====================
    do t = 1, nt
      a_pred(:, t)   = a_cur
      P_pred(:,:, t) = P_cur

      n_ok = 0
      do r = 1, nrec
        if (Y_valid(t, r)) then
          n_ok = n_ok + 1
          ok_idx(n_ok) = r
        end if
      end do

      if (n_ok > 0) then
        allocate(Z_ok(n_ok, m), v_ok(n_ok), F_ok(n_ok, n_ok), Finv_v(n_ok))
        allocate(ZP(n_ok, m), Finv_ZP(n_ok, m), K_t(m, n_ok))

        do k = 1, n_ok
          r = ok_idx(k)
          Z_ok(k, :) = Z(r, :, t)
          v_ok(k) = (Y(t, r) - c_obs(t, r)) - dot_product(Z_ok(k, :), a_cur)
        end do

        ZP = matmul(Z_ok, P_cur)
        F_ok = matmul(ZP, transpose(Z_ok))
        do k = 1, n_ok
          r = ok_idx(k)
          F_ok(k, k) = F_ok(k, k) + max(R_var(t, r), 1.0e-12_wp)
        end do
        F_ok = 0.5_wp * (F_ok + transpose(F_ok))

        call chol_spd_solve_and_logdet(F_ok, v_ok, Finv_v, logdet, info, Bmat=ZP, Xmat=Finv_ZP)
        if (info /= 0) then
          ! Add minimal numerical jitter if nearly singular
          max_diag = maxval([(F_ok(k, k), k = 1, n_ok)])
          jitter = max(1.0e-12_wp, 1.0e-10_wp * max_diag)
          do k = 1, n_ok
            F_ok(k, k) = F_ok(k, k) + jitter
          end do
          call chol_spd_solve_and_logdet(F_ok, v_ok, Finv_v, logdet, info, Bmat=ZP, Xmat=Finv_ZP)
          if (info /= 0) then
            Finv_v  = solve(F_ok, v_ok)
            Finv_ZP = solve(F_ok, ZP)
            logdet  = 0.0_wp
          end if
        end if

        qf = dot_product(v_ok, Finv_v)
        loglik = loglik - 0.5_wp * (real(n_ok, wp) * log(2.0_wp * PI) + logdet + qf)
        daily_chi2(t) = qf
        daily_dof(t)  = n_ok
        chi2_total = chi2_total + qf
        dof_total  = dof_total + n_ok

        do k = 1, n_ok
          r = ok_idx(k)
          if (F_ok(k, k) > 0.0_wp) then
            std_innov(t, r) = v_ok(k) / sqrt(F_ok(k, k))
          end if
        end do

        ! Kalman gain K_t = P_cur * Z_ok^T * F_ok^{-1} = (F_ok^{-1} * Z_ok * P_cur)^T
        K_t = transpose(Finv_ZP)
        a_f = a_cur + matmul(K_t, v_ok)

        ! Joseph stabilized covariance update: P_f = (I - K Z) P (I - K Z)^T + K R K^T
        I_KZ = eye_m - matmul(K_t, Z_ok)
        KRKt = 0.0_wp
        do k = 1, n_ok
          r = ok_idx(k)
          KRKt = KRKt + max(R_var(t, r), 1.0e-12_wp) * &
                 matmul(reshape(K_t(:, k), [m, 1]), reshape(K_t(:, k), [1, m]))
        end do
        P_f = matmul(matmul(I_KZ, P_cur), transpose(I_KZ)) + KRKt
        P_f = 0.5_wp * (P_f + transpose(P_f))

        deallocate(Z_ok, v_ok, F_ok, Finv_v, ZP, Finv_ZP, K_t)
      else
        a_f = a_cur
        P_f = P_cur
      end if

      a_filt(:, t)   = a_f
      P_filt(:,:, t) = P_f

      ! Time update (prediction for t+1)
      a_cur = matmul(T_mat, a_f)
      P_cur = matmul(matmul(T_mat, P_f), transpose(T_mat)) + Q_mat
      P_cur = 0.5_wp * (P_cur + transpose(P_cur))
    end do

    ! ==================== BACKWARD RTS SMOOTHER ====================
    a_sm(:, nt)   = a_filt(:, nt)
    P_sm(:,:, nt) = P_filt(:,:, nt)

    do t = nt - 1, 1, -1
      ! Solve P_pred(:,:,t+1) * J_t^T = T_mat * P_filt(:,:,t)
      TPf    = matmul(T_mat, P_filt(:,:, t))
      Pp_reg = 0.5_wp * (P_pred(:,:, t + 1) + transpose(P_pred(:,:, t + 1)))

      call chol_spd_solve_and_logdet(Pp_reg, a_filt(:, t), a_cur, logdet, info, Bmat=TPf, Xmat=Jt_T)
      if (info /= 0) then
        max_diag = maxval([(Pp_reg(k, k), k = 1, m)])
        jitter = max(1.0e-14_wp, 1.0e-12_wp * max_diag)
        do k = 1, m
          Pp_reg(k, k) = Pp_reg(k, k) + jitter
        end do
        call chol_spd_solve_and_logdet(Pp_reg, a_filt(:, t), a_cur, logdet, info, Bmat=TPf, Xmat=Jt_T)
        if (info /= 0) then
          Jt_T = solve(Pp_reg, TPf)
        end if
      end if

      J_gain(:,:, t) = transpose(Jt_T)
      a_sm(:, t) = a_filt(:, t) + matmul(J_gain(:,:, t), a_sm(:, t + 1) - a_pred(:, t + 1))
      P_sm(:,:, t) = P_filt(:,:, t) + &
                     matmul(matmul(J_gain(:,:, t), P_sm(:,:, t + 1) - P_pred(:,:, t + 1)), &
                            transpose(J_gain(:,:, t)))
      P_sm(:,:, t) = 0.5_wp * (P_sm(:,:, t) + transpose(P_sm(:,:, t)))
    end do
  end subroutine run_rts_smoother


  !> Exact analytical standard deviation of a linear temporal sum:
  !>   S_group = sum_{t=t_start}^{t_end} dot_product(weights(:, t), alpha_t)
  !>
  !> Accounts for ALL cross-time posterior covariances Cov(alpha_s, alpha_t)
  !> exactly in O((t_end - t_start + 1) * m^2) operations using RTS lag gains.
  subroutine compute_group_uncertainty(P_sm, J_gain, weights, t_start, t_end, group_sd)
    real(wp), intent(in)  :: P_sm(:,:,:)     ! (m, m, n_time)
    real(wp), intent(in)  :: J_gain(:,:,:)   ! (m, m, n_time-1)
    real(wp), intent(in)  :: weights(:,:)    ! (m, n_time)
    integer,  intent(in)  :: t_start, t_end
    real(wp), intent(out) :: group_sd

    integer :: m, t
    real(wp), allocatable :: g(:), Pw(:)
    real(wp) :: var_total

    m = size(P_sm, 1)
    allocate(g(m), Pw(m))
    g = 0.0_wp
    var_total = 0.0_wp

    do t = t_start, t_end
      Pw = matmul(P_sm(:,:, t), weights(:, t))
      var_total = var_total + dot_product(weights(:, t), Pw) + 2.0_wp * dot_product(g, Pw)
      if (t < t_end) then
        g = matmul(transpose(J_gain(:,:, t)), g + weights(:, t))
      end if
    end do

    group_sd = sqrt(max(var_total, 0.0_wp))
  end subroutine compute_group_uncertainty

end module rts_smoother
