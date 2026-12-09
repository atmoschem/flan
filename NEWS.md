NEWS

===========

### flan 0.9.0 (Release date: 2026-12-09)

- Added modular inversion solver architecture (`src/inversion_solvers.f90`,
  `src/kronecker_ops.f90`, `src/lapack_wrappers.f90`) selectable via
  `solver_method` in `&inversion_config`:
  - `cholesky`: LAPACK `dpotrf`/`dpotrs`/`dtrsm` direct solver replacing explicit
    matrix inversion of `S`.
  - `pcg`: Matrix-free Preconditioned Conjugate Gradient with sparse CSR/CSC `H`,
    Jacobi preconditioner, and OpenMP-parallel Hutchinson uncertainty probing
    (`n_probes`).
  - `low_rank`: Truncated Kronecker eigendecomposition (`dsyevd`) with $O(r^3)$
    Woodbury subspace solve and exact low-rank posterior variance diagonals.
  - `seq_kalman`: Sequential mini-batch Kalman smoother with 5th-order
    Gaspari-Cohn temporal covariance localization.
- Added optional Gauss-Newton log-normal non-negative flux transform
  (`use_lognormal = .true.`) wrapping all linear solvers.
- Parallelized Kronecker products, sparse `H`/`H^T` matrix-vector products, and
  Hutchinson/low-rank variance loops with OpenMP.
- Added unit test suite (`test/test_solvers.f90`) verifying all solvers against
  the exact analytical posterior state, variance, and chi-square on the
  7-receptor Denver test case.

### flan 0.8.0 (Release date: 2026-11-18)

- Added `approach = 'tabular_rts'` with exact $O(T m^3)$ Rauch-Tung-Striebel
  Kalman smoother (`src/rts_smoother.f90`, `src/tabular_io.f90`, `src/tabular_driver.f90`)
  supporting prior-anchored FLAN AR(1) scaling factors, Fixed-Init KFAS mode,
  heteroscedastic observation errors, optional regularized stationary AR(1)
  receptor biases, wind-speed correction CSVs, and exact $O(L m^2)$ temporally
  correlated monthly/annual analytical uncertainty.
- Fixed 4D `3d_strato` out-of-bounds `B_s` indexing and 4D NetCDF output handling.
- Fixed Chi-Square diagnostic to use exact $J_{\text{total}} = d^T S^{-1} d$
  (eliminating stack-allocated `B_s_inv`/`B_t_inv` and $O(n^3)$ inversions).
- Fixed `obs_err_sd` fallback when CSV measurement error is <= 0.
- Made 3D/2D output filenames configurable in `&output_config` and added CLI
  namelist argument support.
- Added automated unit test suite (`test/check.f90`) verifying dense Kronecker
  vs. RTS equivalence to $< 10^{-12}$.

### flan 0.6.0 (Release date: 2026-07-13)

Approach selector: explicit `approach` in `&inversion_config` namelist.
Supports `surface_stilt`, `surface_hysplit`, `3d_strato` for different
source geometries. `3d_strato` uses raw transfer coefficient matrix without
prior multiplication; state vector = emission mass [kg].

### flan 0.3.0 (Release date: 2025-12-20)

Add kalman functionalities.

### flan 0.2.0 (Release date: 2025-11-301)

Add convolutional footprint.

### flan 0.1.0 (Release date: 2025-10-30)

First release, everything compiles.