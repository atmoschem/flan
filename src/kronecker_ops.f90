module kronecker_ops
  use iso_fortran_env, only: wp => real64
  implicit none
  private

  public :: sparse_h_t
  public :: build_sparse_h
  public :: destroy_sparse_h
  public :: sparse_h_matvec
  public :: sparse_ht_matvec
  public :: apply_kron_B_vec
  public :: apply_kron_B_mat
  public :: apply_S_vec
  public :: compute_B_diag
  public :: compute_S_diag_jacobi

  !> Compressed Sparse Row (CSR) + Compressed Sparse Column (CSC) representation of H (n_obs x n_state).
  !> Storing both CSR and CSC allows lock-free OpenMP parallelization of both H*x and H^T*v.
  type :: sparse_h_t
    integer :: nrows = 0
    integer :: ncols = 0
    integer :: nnz   = 0
    ! CSR arrays for y = H * x
    integer,  allocatable :: row_ptr(:)
    integer,  allocatable :: col_idx(:)
    real(wp), allocatable :: csr_val(:)
    ! CSC arrays for x = H^T * v
    integer,  allocatable :: col_ptr(:)
    integer,  allocatable :: row_idx(:)
    real(wp), allocatable :: csc_val(:)
  end type sparse_h_t

contains

  !> Build sparse CSR+CSC representation from dense H(n_obs, n_state).
  subroutine build_sparse_h(H_dense, H_sp, tol)
    real(wp), intent(in) :: H_dense(:,:)
    type(sparse_h_t), intent(out) :: H_sp
    real(wp), intent(in), optional :: tol

    real(wp) :: thresh
    integer :: nrows, ncols, i, j, k, nnz, pos
    integer, allocatable :: row_cnt(:), col_cnt(:), col_pos(:)

    thresh = 0.0_wp
    if (present(tol)) thresh = tol

    nrows = size(H_dense, 1)
    ncols = size(H_dense, 2)
    H_sp%nrows = nrows
    H_sp%ncols = ncols

    allocate(row_cnt(nrows), col_cnt(ncols))
    row_cnt = 0
    col_cnt = 0

    ! Pass 1: count nonzeros per row (OpenMP parallel over rows)
    !$omp parallel do default(shared) private(i, j) schedule(static)
    do i = 1, nrows
      do j = 1, ncols
        if (abs(H_dense(i, j)) > thresh) then
          row_cnt(i) = row_cnt(i) + 1
        end if
      end do
    end do
    !$omp end parallel do

    nnz = sum(row_cnt)
    H_sp%nnz = nnz

    allocate(H_sp%row_ptr(nrows + 1))
    allocate(H_sp%col_idx(max(nnz, 1)))
    allocate(H_sp%csr_val(max(nnz, 1)))
    allocate(H_sp%col_ptr(ncols + 1))
    allocate(H_sp%row_idx(max(nnz, 1)))
    allocate(H_sp%csc_val(max(nnz, 1)))

    H_sp%row_ptr(1) = 1
    do i = 1, nrows
      H_sp%row_ptr(i + 1) = H_sp%row_ptr(i) + row_cnt(i)
    end do

    ! Pass 2: fill CSR (OpenMP parallel over rows)
    !$omp parallel do default(shared) private(i, j, pos) schedule(static)
    do i = 1, nrows
      pos = H_sp%row_ptr(i)
      do j = 1, ncols
        if (abs(H_dense(i, j)) > thresh) then
          H_sp%col_idx(pos) = j
          H_sp%csr_val(pos) = H_dense(i, j)
          pos = pos + 1
        end if
      end do
    end do
    !$omp end parallel do

    ! Pass 3: count nonzeros per column from CSR and build CSC
    do k = 1, nnz
      j = H_sp%col_idx(k)
      col_cnt(j) = col_cnt(j) + 1
    end do

    H_sp%col_ptr(1) = 1
    do j = 1, ncols
      H_sp%col_ptr(j + 1) = H_sp%col_ptr(j) + col_cnt(j)
    end do

    allocate(col_pos(ncols))
    col_pos(1:ncols) = H_sp%col_ptr(1:ncols)

    do i = 1, nrows
      do k = H_sp%row_ptr(i), H_sp%row_ptr(i + 1) - 1
        j = H_sp%col_idx(k)
        pos = col_pos(j)
        H_sp%row_idx(pos) = i
        H_sp%csc_val(pos) = H_sp%csr_val(k)
        col_pos(j) = pos + 1
      end do
    end do

    deallocate(row_cnt, col_cnt, col_pos)
  end subroutine build_sparse_h

  !> Free memory allocated inside sparse_h_t.
  subroutine destroy_sparse_h(H_sp)
    type(sparse_h_t), intent(inout) :: H_sp

    if (allocated(H_sp%row_ptr)) deallocate(H_sp%row_ptr)
    if (allocated(H_sp%col_idx)) deallocate(H_sp%col_idx)
    if (allocated(H_sp%csr_val)) deallocate(H_sp%csr_val)
    if (allocated(H_sp%col_ptr)) deallocate(H_sp%col_ptr)
    if (allocated(H_sp%row_idx)) deallocate(H_sp%row_idx)
    if (allocated(H_sp%csc_val)) deallocate(H_sp%csc_val)
    H_sp%nrows = 0
    H_sp%ncols = 0
    H_sp%nnz   = 0
  end subroutine destroy_sparse_h

  !> Sparse matrix-vector product y = H * x (OpenMP parallel over rows).
  subroutine sparse_h_matvec(H_sp, x, y)
    type(sparse_h_t), intent(in)  :: H_sp
    real(wp),         intent(in)  :: x(:)
    real(wp),         intent(out) :: y(:)

    integer :: i, k
    real(wp) :: acc

    !$omp parallel do default(shared) private(i, k, acc) schedule(guided)
    do i = 1, H_sp%nrows
      acc = 0.0_wp
      do k = H_sp%row_ptr(i), H_sp%row_ptr(i + 1) - 1
        acc = acc + H_sp%csr_val(k) * x(H_sp%col_idx(k))
      end do
      y(i) = acc
    end do
    !$omp end parallel do
  end subroutine sparse_h_matvec

  !> Sparse transpose matrix-vector product x = H^T * v (OpenMP parallel over columns).
  subroutine sparse_ht_matvec(H_sp, v, x)
    type(sparse_h_t), intent(in)  :: H_sp
    real(wp),         intent(in)  :: v(:)
    real(wp),         intent(out) :: x(:)

    integer :: j, k
    real(wp) :: acc

    !$omp parallel do default(shared) private(j, k, acc) schedule(guided)
    do j = 1, H_sp%ncols
      acc = 0.0_wp
      do k = H_sp%col_ptr(j), H_sp%col_ptr(j + 1) - 1
        acc = acc + H_sp%csc_val(k) * v(H_sp%row_idx(k))
      end do
      x(j) = acc
    end do
    !$omp end parallel do
  end subroutine sparse_ht_matvec

  !> Implicit Kronecker multiplication: v_out = (B_t (x) B_s) * v_in
  !> Uses vec(B_s * V * B_t^T) = (B_t (x) B_s) * vec(V) with symmetric B_t.
  !> OpenMP parallelized across time blocks and grid points.
  subroutine apply_kron_B_vec(B_s, B_t, v_in, v_out)
    real(wp), intent(in)  :: B_s(:,:)
    real(wp), intent(in)  :: B_t(:,:)
    real(wp), intent(in)  :: v_in(:)
    real(wp), intent(out) :: v_out(:)

    integer :: n_grid, n_time, t, g, k, idx
    real(wp), allocatable :: V_tmp(:,:)
    real(wp) :: acc

    n_grid = size(B_s, 1)
    n_time = size(B_t, 1)

    allocate(V_tmp(n_grid, n_time))

    ! Step 1: V_tmp(:, t) = B_s * V_in(:, t) (parallel over time blocks)
    !$omp parallel do default(shared) private(t) schedule(static)
    do t = 1, n_time
      V_tmp(:, t) = matmul(B_s, v_in((t - 1) * n_grid + 1 : t * n_grid))
    end do
    !$omp end parallel do

    ! Step 2: V_out(:, t) = sum_k V_tmp(:, k) * B_t(k, t) (parallel over time blocks)
    !$omp parallel do default(shared) private(t, g, k, acc, idx) schedule(static)
    do t = 1, n_time
      idx = (t - 1) * n_grid
      do g = 1, n_grid
        acc = 0.0_wp
        do k = 1, n_time
          acc = acc + V_tmp(g, k) * B_t(k, t)
        end do
        v_out(idx + g) = acc
      end do
    end do
    !$omp end parallel do

    deallocate(V_tmp)
  end subroutine apply_kron_B_vec

  !> Implicit Kronecker multiplication on a multi-column matrix: X_out = (B_t (x) B_s) * X_in
  !> Parallelized across columns with OpenMP.
  subroutine apply_kron_B_mat(B_s, B_t, X_in, X_out)
    real(wp), intent(in)  :: B_s(:,:)
    real(wp), intent(in)  :: B_t(:,:)
    real(wp), intent(in)  :: X_in(:,:)
    real(wp), intent(out) :: X_out(:,:)

    integer :: n_grid, n_time, n_state, ncols, c
    real(wp), allocatable :: V_in(:,:), V_tmp(:,:), V_out(:,:)

    n_grid  = size(B_s, 1)
    n_time  = size(B_t, 1)
    n_state = n_grid * n_time
    ncols   = size(X_in, 2)

    if (ncols == 0) return

    !$omp parallel default(shared) private(c, V_in, V_tmp, V_out)
    allocate(V_in(n_grid, n_time), V_tmp(n_grid, n_time), V_out(n_grid, n_time))
    !$omp do schedule(static)
    do c = 1, ncols
      V_in  = reshape(X_in(:, c), [n_grid, n_time])
      V_tmp = matmul(V_in, B_t)
      V_out = matmul(B_s, V_tmp)
      X_out(:, c) = reshape(V_out, [n_state])
    end do
    !$omp end do
    deallocate(V_in, V_tmp, V_out)
    !$omp end parallel
  end subroutine apply_kron_B_mat

  !> Matrix-free innovation operator: Sv = H * (B_t (x) B_s) * H^T * v + R * v
  subroutine apply_S_vec(H_sp, B_s, B_t, r_diag, v, Sv)
    type(sparse_h_t), intent(in)  :: H_sp
    real(wp),         intent(in)  :: B_s(:,:)
    real(wp),         intent(in)  :: B_t(:,:)
    real(wp),         intent(in)  :: r_diag(:)
    real(wp),         intent(in)  :: v(:)
    real(wp),         intent(out) :: Sv(:)

    integer :: n_state, n_obs, i
    real(wp), allocatable :: u(:), Bu(:)

    n_obs   = H_sp%nrows
    n_state = H_sp%ncols
    allocate(u(n_state), Bu(n_state))

    call sparse_ht_matvec(H_sp, v, u)
    call apply_kron_B_vec(B_s, B_t, u, Bu)
    call sparse_h_matvec(H_sp, Bu, Sv)

    !$omp parallel do default(shared) private(i) schedule(static)
    do i = 1, n_obs
      Sv(i) = Sv(i) + r_diag(i) * v(i)
    end do
    !$omp end parallel do

    deallocate(u, Bu)
  end subroutine apply_S_vec

  !> Compute exact diagonal of prior covariance B = B_t (x) B_s.
  subroutine compute_B_diag(B_s, B_t, b_diag)
    real(wp), intent(in)  :: B_s(:,:)
    real(wp), intent(in)  :: B_t(:,:)
    real(wp), intent(out) :: b_diag(:)

    integer :: n_grid, n_time, g, t, idx

    n_grid = size(B_s, 1)
    n_time = size(B_t, 1)

    !$omp parallel do default(shared) private(t, g, idx) schedule(static)
    do t = 1, n_time
      idx = (t - 1) * n_grid
      do g = 1, n_grid
        b_diag(idx + g) = B_s(g, g) * B_t(t, t)
      end do
    end do
    !$omp end parallel do
  end subroutine compute_B_diag

  !> Compute fast O(nnz(H)) Jacobi diagonal preconditioner for S = H*B*H^T + R:
  !>   s_diag(i) = R(i,i) + sum_{j in nnz(H_i)} H(i,j)^2 * B(j,j)
  subroutine compute_S_diag_jacobi(H_sp, b_diag, r_diag, s_diag)
    type(sparse_h_t), intent(in)  :: H_sp
    real(wp),         intent(in)  :: b_diag(:)
    real(wp),         intent(in)  :: r_diag(:)
    real(wp),         intent(out) :: s_diag(:)

    integer :: i, k
    real(wp) :: acc

    !$omp parallel do default(shared) private(i, k, acc) schedule(guided)
    do i = 1, H_sp%nrows
      acc = r_diag(i)
      do k = H_sp%row_ptr(i), H_sp%row_ptr(i + 1) - 1
        acc = acc + (H_sp%csr_val(k)**2) * b_diag(H_sp%col_idx(k))
      end do
      s_diag(i) = max(acc, 1.0e-30_wp)
    end do
    !$omp end parallel do
  end subroutine compute_S_diag_jacobi

end module kronecker_ops
