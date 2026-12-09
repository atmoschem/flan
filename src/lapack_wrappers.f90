module lapack_wrappers
  use iso_fortran_env, only: wp => real64
  implicit none
  private

  public :: cholesky_factor
  public :: cholesky_solve_vec
  public :: cholesky_solve_mat
  public :: cholesky_tri_solve_mat
  public :: sym_eig_top_k

  interface
    subroutine dpotrf(uplo, n, a, lda, info)
      import :: wp
      character(len=1), intent(in) :: uplo
      integer, intent(in) :: n, lda
      real(wp), intent(inout) :: a(lda, *)
      integer, intent(out) :: info
    end subroutine dpotrf

    subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
      import :: wp
      character(len=1), intent(in) :: uplo
      integer, intent(in) :: n, nrhs, lda, ldb
      real(wp), intent(in) :: a(lda, *)
      real(wp), intent(inout) :: b(ldb, *)
      integer, intent(out) :: info
    end subroutine dpotrs

    subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
      import :: wp
      character(len=1), intent(in) :: side, uplo, transa, diag
      integer, intent(in) :: m, n, lda, ldb
      real(wp), intent(in) :: alpha
      real(wp), intent(in) :: a(lda, *)
      real(wp), intent(inout) :: b(ldb, *)
    end subroutine dtrsm

    subroutine dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
      import :: wp
      character(len=1), intent(in) :: jobz, uplo
      integer, intent(in) :: n, lda, lwork, liwork
      real(wp), intent(inout) :: a(lda, *)
      real(wp), intent(out) :: w(*)
      real(wp), intent(out) :: work(*)
      integer, intent(out) :: iwork(*)
      integer, intent(out) :: info
    end subroutine dsyevd
  end interface

contains

  !> Compute lower-triangular Cholesky factor L of symmetric positive definite A = L * L^T.
  !> Symmetrizes input and adds tiny diagonal jitter only if needed as a fallback.
  subroutine cholesky_factor(A, L, info)
    real(wp), intent(in)  :: A(:,:)
    real(wp), intent(out) :: L(:,:)
    integer,  intent(out) :: info

    integer :: n, i, j, attempt
    real(wp) :: jitter, scale_diag

    n = size(A, 1)
    if (size(A, 2) /= n .or. size(L, 1) /= n .or. size(L, 2) /= n) then
      info = -1
      return
    end if

    if (n == 0) then
      info = 0
      return
    end if

    ! Symmetrize into L
    do j = 1, n
      do i = j, n
        L(i, j) = 0.5_wp * (A(i, j) + A(j, i))
      end do
      do i = 1, j - 1
        L(i, j) = 0.0_wp
      end do
    end do

    call dpotrf('L', n, L, n, info)
    if (info == 0) return

    ! Fallback: tiny relative diagonal jitter if nearly singular due to roundoff
    scale_diag = 0.0_wp
    do i = 1, n
      scale_diag = max(scale_diag, abs(A(i, i)))
    end do
    if (scale_diag <= 0.0_wp) scale_diag = 1.0_wp

    jitter = 1.0e-12_wp * scale_diag
    do attempt = 1, 5
      do j = 1, n
        do i = j, n
          L(i, j) = 0.5_wp * (A(i, j) + A(j, i))
        end do
        do i = 1, j - 1
          L(i, j) = 0.0_wp
        end do
        L(j, j) = L(j, j) + jitter
      end do
      call dpotrf('L', n, L, n, info)
      if (info == 0) return
      jitter = jitter * 100.0_wp
    end do
  end subroutine cholesky_factor

  !> Solve (L * L^T) * x = b given lower Cholesky factor L.
  subroutine cholesky_solve_vec(L, b, x, info)
    real(wp), intent(in)  :: L(:,:)
    real(wp), intent(in)  :: b(:)
    real(wp), intent(out) :: x(:)
    integer,  intent(out) :: info

    integer :: n
    real(wp), allocatable :: rhs(:,:)

    n = size(L, 1)
    if (n == 0) then
      info = 0
      return
    end if

    allocate(rhs(n, 1))
    rhs(:, 1) = b(:)
    call dpotrs('L', n, 1, L, n, rhs, n, info)
    x(:) = rhs(:, 1)
    deallocate(rhs)
  end subroutine cholesky_solve_vec

  !> Solve (L * L^T) * X = B given lower Cholesky factor L.
  subroutine cholesky_solve_mat(L, B, X, info)
    real(wp), intent(in)  :: L(:,:)
    real(wp), intent(in)  :: B(:,:)
    real(wp), intent(out) :: X(:,:)
    integer,  intent(out) :: info

    integer :: n, nrhs

    n = size(L, 1)
    nrhs = size(B, 2)
    if (n == 0 .or. nrhs == 0) then
      info = 0
      return
    end if

    X = B
    call dpotrs('L', n, nrhs, L, n, X, n, info)
  end subroutine cholesky_solve_mat

  !> Solve L * X = B (lower-triangular forward solve) using BLAS dtrsm.
  !> Useful for computing Z = L^{-1} (H B) so diag(B H^T S^{-1} H B) = col-sum(Z^2).
  subroutine cholesky_tri_solve_mat(L, B, X)
    real(wp), intent(in)  :: L(:,:)
    real(wp), intent(in)  :: B(:,:)
    real(wp), intent(out) :: X(:,:)

    integer :: m, n

    m = size(B, 1)
    n = size(B, 2)
    if (m == 0 .or. n == 0) return

    X = B
    call dtrsm('L', 'L', 'N', 'N', m, n, 1.0_wp, L, m, X, m)
  end subroutine cholesky_tri_solve_mat

  !> Compute top k eigenpairs of symmetric matrix A using LAPACK dsyevd.
  !> If k_req > 0, selects min(k_req, n_pos) largest positive eigenpairs.
  !> If k_req <= 0, selects smallest k such that cumulative energy >= energy_thresh.
  !> Output eigenvalues lam(1:k_out) are sorted in DESCENDING order, with matching U(:, 1:k_out).
  subroutine sym_eig_top_k(A, k_req, energy_thresh, U_top, lam_top, k_out, info)
    real(wp), intent(in)  :: A(:,:)
    integer,  intent(in)  :: k_req
    real(wp), intent(in)  :: energy_thresh
    real(wp), allocatable, intent(out) :: U_top(:,:)
    real(wp), allocatable, intent(out) :: lam_top(:)
    integer,  intent(out) :: k_out
    integer,  intent(out) :: info

    integer :: n, i, j, lwork, liwork, n_pos
    real(wp), allocatable :: V(:,:), w(:), work(:)
    integer,  allocatable :: iwork(:)
    real(wp) :: work_query(1), total_energy, cum_energy, eig_tol
    integer  :: iwork_query(1)

    n = size(A, 1)
    if (n == 0) then
      k_out = 0
      info = 0
      allocate(U_top(0, 0), lam_top(0))
      return
    end if

    allocate(V(n, n), w(n))
    ! Symmetrize into V
    do j = 1, n
      do i = 1, n
        V(i, j) = 0.5_wp * (A(i, j) + A(j, i))
      end do
    end do

    ! Workspace query
    lwork = -1
    liwork = -1
    call dsyevd('V', 'U', n, V, n, w, work_query, lwork, iwork_query, liwork, info)
    if (info /= 0) then
      deallocate(V, w)
      return
    end if

    lwork = max(1, nint(work_query(1)))
    liwork = max(1, iwork_query(1))
    allocate(work(lwork), iwork(liwork))

    call dsyevd('V', 'U', n, V, n, w, work, lwork, iwork, liwork, info)
    deallocate(work, iwork)
    if (info /= 0) then
      deallocate(V, w)
      return
    end if

    ! w is ascending; count positive eigenvalues above numerical floor
    eig_tol = max(w(n), 0.0_wp) * 1.0e-14_wp
    n_pos = 0
    total_energy = 0.0_wp
    do i = n, 1, -1
      if (w(i) > eig_tol) then
        n_pos = n_pos + 1
        total_energy = total_energy + w(i)
      else
        exit
      end if
    end do

    if (n_pos == 0) then
      k_out = 0
      allocate(U_top(n, 0), lam_top(0))
      deallocate(V, w)
      return
    end if

    if (k_req > 0) then
      k_out = min(k_req, n_pos)
    else
      if (energy_thresh >= 1.0_wp) then
        k_out = n_pos
      else
        cum_energy = 0.0_wp
        k_out = 0
        do i = n, n - n_pos + 1, -1
          k_out = k_out + 1
          cum_energy = cum_energy + w(i)
          if (cum_energy >= energy_thresh * total_energy) exit
        end do
      end if
    end if

    allocate(U_top(n, k_out), lam_top(k_out))
    do j = 1, k_out
      lam_top(j) = w(n - j + 1)
      U_top(:, j) = V(:, n - j + 1)
    end do

    deallocate(V, w)
  end subroutine sym_eig_top_k

end module lapack_wrappers
