module tabular_driver
  use iso_fortran_env, only: wp => real64
  use rts_smoother, only: run_rts_smoother, compute_group_uncertainty
  use tabular_io, only: read_tabular_inversion_csv, read_fc_csv, read_hq_params_csv, &
                        split_csv_list, write_tabular_outputs
  implicit none
  private

  public :: run_tabular_rts_inversion

contains

  subroutine run_tabular_rts_inversion( &
      tabular_csv, fc_csv, fc_col, hq_params_csv, &
      obs_prefix, receptor_list, sector_list, &
      prior_unit_scale, drop_feb29, &
      state_mode, prior_err_sd, temporal_correlation_len, time_resolution_hours, &
      obs_err_sd, model_err_sd, obs_rel_err, auto_calibrate_chi2, &
      use_bias_state, phi_bias, bias_err_sd, &
      output_dir, run_tag)

    character(len=*), intent(in) :: tabular_csv, fc_csv, fc_col, hq_params_csv
    character(len=*), intent(in) :: obs_prefix, receptor_list, sector_list
    real(wp),         intent(in) :: prior_unit_scale
    logical,          intent(in) :: drop_feb29
    character(len=*), intent(in) :: state_mode
    real(wp),         intent(in) :: prior_err_sd, temporal_correlation_len
    integer,          intent(in) :: time_resolution_hours
    real(wp),         intent(in) :: obs_err_sd, model_err_sd, obs_rel_err
    logical,          intent(in) :: auto_calibrate_chi2
    logical,          intent(in) :: use_bias_state
    real(wp),         intent(in) :: phi_bias, bias_err_sd
    character(len=*), intent(in) :: output_dir, run_tag

    character(len=64), allocatable :: rec_names(:), sec_names(:)
    character(len=10), allocatable :: dates(:)
    integer,           allocatable :: years(:), months(:), days(:)
    real(wp),          allocatable :: E_prior(:,:), Y_obs(:,:), M_conc(:,:,:), FC(:)
    logical,           allocatable :: Y_valid(:,:)
    real(wp),          allocatable :: K_eff(:,:,:), Z(:,:,:), c_obs(:,:), R_var(:,:)
    real(wp),          allocatable :: T_mat(:,:), Q_mat(:,:), a1(:), P1(:,:)
    real(wp),          allocatable :: a_sm(:,:), P_sm(:,:,:), J_gain(:,:,:)
    real(wp),          allocatable :: std_innov(:,:), daily_chi2(:)
    integer,           allocatable :: daily_dof(:)
    real(wp),          allocatable :: S_post(:,:), SF_post(:,:), S_sd(:,:), B_post(:,:)
    real(wp),          allocatable :: tot_daily(:), tot_sd_daily(:), weights_tot(:,:)
    real(wp),          allocatable :: H_custom(:), Q_sec_custom(:), Q_bias_custom(:)
    real(wp),          allocatable :: E_mean_sec(:)

    integer :: nt, nrec, nsec, m, t, r, s, n_fc_miss, dof_total
    real(wp) :: loglik, chi2_total, rho, dt_hours, scale_chi
    real(wp) :: sig_p_eff, sig_obs_eff, sig_mod_eff, rel_eff, sig_b_eff
    real(wp) :: r_base, init_sd_s, mean_ann_post, mean_ann_prior
    real(wp) :: w_vec_var

    call split_csv_list(receptor_list, rec_names)
    call split_csv_list(sector_list,   sec_names)
    nrec = size(rec_names)
    nsec = size(sec_names)

    print *, "==================================================="
    print *, "FLAN TABULAR RTS INVERSION: " // trim(run_tag)
    print *, "  Input CSV:   " // trim(tabular_csv)
    print *, "  State mode:  " // trim(state_mode)
    print *, "  Receptors (", nrec, "): " // trim(receptor_list)
    print *, "  Sectors   (", nsec, "): " // trim(sector_list)

    call read_tabular_inversion_csv(tabular_csv, obs_prefix, rec_names, sec_names, &
                                    prior_unit_scale, drop_feb29, &
                                    dates, years, months, days, &
                                    E_prior, Y_obs, Y_valid, M_conc)
    nt = size(dates)
    print *, "  Loaded days: ", nt, " (", dates(1), " to ", dates(nt), ")"
    print *, "  Valid obs:   ", count(Y_valid)

    call read_fc_csv(fc_csv, fc_col, dates, FC, n_fc_miss)
    if (len_trim(fc_csv) > 0 .and. trim(fc_csv) /= "none") then
      print *, "  Applied FC correction (", trim(fc_col), "): mean=", sum(FC)/nt, &
               ", missing->1.0 count=", n_fc_miss
    end if

    ! Compute K_eff(t, r, s) = (M(t, r, s) / E(t, s)) * FC(t)
    allocate(K_eff(nt, nrec, nsec))
    do t = 1, nt
      do s = 1, nsec
        do r = 1, nrec
          K_eff(t, r, s) = (M_conc(t, r, s) / E_prior(t, s)) * FC(t)
        end do
      end do
    end do

    m = nsec + merge(nrec, 0, use_bias_state)
    allocate(Z(nrec, m, nt), c_obs(nt, nrec), R_var(nt, nrec))
    allocate(T_mat(m, m), Q_mat(m, m), a1(m), P1(m, m))
    Z = 0.0_wp; c_obs = 0.0_wp; T_mat = 0.0_wp; Q_mat = 0.0_wp; a1 = 0.0_wp; P1 = 0.0_wp

    sig_p_eff   = prior_err_sd
    sig_obs_eff = obs_err_sd
    sig_mod_eff = model_err_sd
    rel_eff     = obs_rel_err
    sig_b_eff   = bias_err_sd

    if (trim(state_mode) == 'flux_rw') then
      ! ---------- Fixed-Init KFAS-Compatible Random Walk Flux Smoother ----------
      if (len_trim(hq_params_csv) > 0 .and. trim(hq_params_csv) /= "none") then
        call read_hq_params_csv(hq_params_csv, rec_names, sec_names, &
                                H_custom, Q_sec_custom, Q_bias_custom)
      else
        allocate(H_custom(nrec), Q_sec_custom(nsec), Q_bias_custom(nrec))
        H_custom      = obs_err_sd**2 + model_err_sd**2
        Q_sec_custom  = prior_err_sd**2
        Q_bias_custom = (1.0_wp - phi_bias**2) * bias_err_sd**2
      end if

      do t = 1, nt
        do r = 1, nrec
          do s = 1, nsec
            Z(r, s, t) = K_eff(t, r, s)
          end do
          if (use_bias_state) Z(r, nsec + r, t) = 1.0_wp
          r_base = max(H_custom(r), obs_err_sd**2 + model_err_sd**2)
          if (Y_valid(t, r) .and. obs_rel_err > 0.0_wp) then
            r_base = r_base + (obs_rel_err * max(Y_obs(t, r), 0.0_wp))**2
          end if
          R_var(t, r) = max(r_base, 1.0e-12_wp)
        end do
      end do

      allocate(E_mean_sec(nsec))
      do s = 1, nsec
        E_mean_sec(s) = sum(E_prior(:, s)) / real(nt, wp)
        T_mat(s, s) = 1.0_wp
        Q_mat(s, s) = max(Q_sec_custom(s), 1.0e-12_wp)
        a1(s)       = E_prior(1, s)
        ! Broad finite prior on initial flux (NO diffuse P1inf breakdown!)
        init_sd_s   = max(10.0_wp * E_mean_sec(s), 10.0_wp * sqrt(Q_mat(s, s)))
        P1(s, s)    = init_sd_s**2
      end do
      if (use_bias_state) then
        do r = 1, nrec
          T_mat(nsec + r, nsec + r) = phi_bias
          Q_mat(nsec + r, nsec + r) = max(Q_bias_custom(r), 1.0e-12_wp)
          a1(nsec + r)              = 0.0_wp
          P1(nsec + r, nsec + r)    = max(Q_bias_custom(r) / max(1.0_wp - phi_bias**2, 1.0e-6_wp), 1.0e-6_wp)
        end do
      end if

      call run_rts_smoother(Y_obs, Y_valid, Z, c_obs, T_mat, Q_mat, R_var, a1, P1, &
                            a_sm, P_sm, J_gain, std_innov, daily_chi2, daily_dof, &
                            loglik, chi2_total, dof_total)

    else
      ! ---------- FLAN Prior-Anchored Scaling-Factor AR(1) Inversion ----------
      ! Exact O(T m^3) equivalent of FLAN's Kronecker B = B_t (x) B_s with
      ! B_t(i,j) = exp(-|i-j| * dt / L_t) = rho^|i-j|!
      dt_hours = real(time_resolution_hours, wp)
      rho = exp(-dt_hours / temporal_correlation_len)
      print *, "  FLAN AR(1) rho = ", rho, " (dt=", dt_hours, "h, L_t=", temporal_correlation_len, "h)"

      do t = 1, nt
        do r = 1, nrec
          do s = 1, nsec
            Z(r, s, t) = M_conc(t, r, s) * FC(t)   ! = K_eff * E_prior (sensitivity to scaling factors)
          end do
          c_obs(t, r) = sum(Z(r, 1:nsec, t))       ! Prior modeled concentration H * 1
          if (use_bias_state) Z(r, nsec + r, t) = 1.0_wp
        end do
      end do

      call build_flan_mats_and_solve(sig_p_eff, sig_obs_eff, sig_mod_eff, rel_eff, sig_b_eff)

      if (auto_calibrate_chi2 .and. dof_total > 0) then
        scale_chi = sqrt(chi2_total / real(dof_total, wp))
        print *, "  Auto-calibrating error scale for reduced chi2 = 1.0 (factor = ", scale_chi, ")"
        sig_p_eff   = sig_p_eff   * scale_chi
        sig_obs_eff = sig_obs_eff * scale_chi
        sig_mod_eff = sig_mod_eff * scale_chi
        rel_eff     = rel_eff     * scale_chi
        sig_b_eff   = sig_b_eff   * scale_chi
        call build_flan_mats_and_solve(sig_p_eff, sig_obs_eff, sig_mod_eff, rel_eff, sig_b_eff)
      end if
    end if

    ! Extract posterior fluxes, scaling factors, daily SDs, and aggregation weights
    allocate(S_post(nt, nsec), SF_post(nt, nsec), S_sd(nt, nsec), B_post(nt, nrec))
    allocate(tot_daily(nt), tot_sd_daily(nt), weights_tot(m, nt))
    B_post = 0.0_wp
    weights_tot = 0.0_wp

    do t = 1, nt
      if (trim(state_mode) == 'flux_rw') then
        do s = 1, nsec
          S_post(t, s)     = a_sm(s, t)
          SF_post(t, s)    = a_sm(s, t) / E_prior(t, s)
          S_sd(t, s)       = sqrt(max(P_sm(s, s, t), 0.0_wp))
          weights_tot(s, t) = 1.0_wp
        end do
      else
        do s = 1, nsec
          SF_post(t, s)    = 1.0_wp + a_sm(s, t)
          S_post(t, s)     = SF_post(t, s) * E_prior(t, s)
          S_sd(t, s)       = sqrt(max(P_sm(s, s, t), 0.0_wp)) * E_prior(t, s)
          weights_tot(s, t) = E_prior(t, s)
        end do
      end if
      if (use_bias_state) then
        do r = 1, nrec
          B_post(t, r) = a_sm(nsec + r, t)
        end do
      end if
      tot_daily(t) = sum(S_post(t, :))
      w_vec_var = dot_product(weights_tot(:, t), matmul(P_sm(:,:, t), weights_tot(:, t)))
      tot_sd_daily(t) = sqrt(max(w_vec_var, 0.0_wp))
    end do

    call write_tabular_outputs(output_dir, run_tag, dates, years, months, &
                               rec_names, sec_names, E_prior, Y_obs, Y_valid, K_eff, &
                               S_post, SF_post, S_sd, B_post, tot_daily, tot_sd_daily, &
                               P_sm, J_gain, weights_tot, std_innov, daily_chi2, daily_dof, &
                               loglik, chi2_total, dof_total, &
                               sig_p_eff, sig_obs_eff, sig_mod_eff, use_bias_state)

    mean_ann_prior = sum(E_prior) / real(max(years(nt) - years(1) + 1, 1), wp)
    mean_ann_post  = sum(tot_daily) / real(max(years(nt) - years(1) + 1, 1), wp)
    print *, "  Summary:"
    print *, "    Mean annual prior:    ", mean_ann_prior
    print *, "    Mean annual posterior:", mean_ann_post
    print *, "    Reduced Chi-Square:   ", chi2_total / real(max(dof_total, 1), wp)
    print *, "    Log-Likelihood:       ", loglik
    print *, "    Neg sector-days (%):  ", 100.0_wp * real(count(S_post < 0.0_wp), wp) / real(nt * nsec, wp)
    print *, "    Outputs written to:   " // trim(output_dir)
    print *, "==================================================="

  contains

    subroutine build_flan_mats_and_solve(sp, so, sm, sr, sb)
      real(wp), intent(in) :: sp, so, sm, sr, sb
      integer :: ii, jj
      real(wp) :: r_v

      T_mat = 0.0_wp; Q_mat = 0.0_wp; a1 = 0.0_wp; P1 = 0.0_wp
      do ii = 1, nsec
        T_mat(ii, ii) = rho
        Q_mat(ii, ii) = (1.0_wp - rho**2) * (sp**2)
        a1(ii)        = 0.0_wp
        P1(ii, ii)    = sp**2
      end do
      if (use_bias_state) then
        do ii = 1, nrec
          T_mat(nsec + ii, nsec + ii) = phi_bias
          Q_mat(nsec + ii, nsec + ii) = (1.0_wp - phi_bias**2) * (sb**2)
          a1(nsec + ii)               = 0.0_wp
          P1(nsec + ii, nsec + ii)    = sb**2
        end do
      end if

      do ii = 1, nt
        do jj = 1, nrec
          r_v = so**2 + sm**2
          if (Y_valid(ii, jj) .and. sr > 0.0_wp) then
            r_v = r_v + (sr * max(Y_obs(ii, jj), 0.0_wp))**2
          end if
          R_var(ii, jj) = max(r_v, 1.0e-12_wp)
        end do
      end do

      if (allocated(a_sm)) deallocate(a_sm, P_sm, J_gain, std_innov, daily_chi2, daily_dof)
      call run_rts_smoother(Y_obs, Y_valid, Z, c_obs, T_mat, Q_mat, R_var, a1, P1, &
                            a_sm, P_sm, J_gain, std_innov, daily_chi2, daily_dof, &
                            loglik, chi2_total, dof_total)
    end subroutine build_flan_mats_and_solve

  end subroutine run_tabular_rts_inversion

end module tabular_driver
