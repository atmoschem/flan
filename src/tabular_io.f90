module tabular_io
  use iso_fortran_env, only: wp => real64
  implicit none
  private

  public :: read_tabular_inversion_csv
  public :: read_fc_csv
  public :: read_hq_params_csv
  public :: split_csv_list
  public :: write_tabular_outputs

contains

  !> Split a comma-separated string list (e.g. 'CNA,EBO,IND') into allocatable strings.
  subroutine split_csv_list(list_str, items)
    character(len=*), intent(in) :: list_str
    character(len=64), allocatable, intent(out) :: items(:)

    integer :: n, i, p1, p2, len_s
    character(len=:), allocatable :: s

    s = trim(adjustl(list_str))
    len_s = len(s)
    if (len_s == 0) then
      allocate(items(0))
      return
    end if

    n = 1
    do i = 1, len_s
      if (s(i:i) == ',') n = n + 1
    end do
    allocate(items(n))

    p1 = 1
    do i = 1, n
      p2 = index(s(p1:len_s), ',')
      if (p2 == 0) then
        items(i) = trim(adjustl(s(p1:len_s)))
      else
        items(i) = trim(adjustl(s(p1:p1 + p2 - 2)))
        p1 = p1 + p2
      end if
    end do
  end subroutine split_csv_list


  !> Strip quotes, carriage returns, and UTF-8 BOM from a CSV field token.
  function clean_token(tok) result(res)
    character(len=*), intent(in) :: tok
    character(len=:), allocatable :: res
    character(len=len(tok)) :: tmp
    integer :: i, l

    tmp = tok
    ! Strip trailing CR/LF
    l = len_trim(tmp)
    do while (l > 0)
      if (iachar(tmp(l:l)) == 13 .or. iachar(tmp(l:l)) == 10) then
        tmp(l:l) = ' '
        l = l - 1
      else
        exit
      end if
    end do

    tmp = adjustl(tmp)
    l = len_trim(tmp)
    ! Strip UTF-8 BOM if present
    if (l >= 3) then
      if (iachar(tmp(1:1)) == 239 .and. iachar(tmp(2:2)) == 187 .and. iachar(tmp(3:3)) == 191) then
        tmp = tmp(4:l)
        tmp = adjustl(tmp)
        l = len_trim(tmp)
      end if
    end if
    ! Strip enclosing double quotes
    if (l >= 2) then
      if (tmp(1:1) == '"' .and. tmp(l:l) == '"') then
        tmp = tmp(2:l-1)
      end if
    end if
    res = trim(adjustl(tmp))
    ! Suppress unused warning
    i = 0
  end function clean_token


  !> Split a CSV line by delimiter `delim`, respecting quoted fields.
  subroutine split_csv_line(line, delim, fields, nfields)
    character(len=*), intent(in)  :: line
    character(len=1), intent(in)  :: delim
    character(len=64), intent(out) :: fields(:)
    integer, intent(out) :: nfields

    integer :: i, l, start_pos
    logical :: in_quotes

    l = len_trim(line)
    do while (l > 0)
      if (iachar(line(l:l)) == 13 .or. iachar(line(l:l)) == 10) then
        l = l - 1
      else
        exit
      end if
    end do

    nfields = 0
    in_quotes = .false.
    start_pos = 1

    do i = 1, l
      if (line(i:i) == '"') then
        in_quotes = .not. in_quotes
      else if (line(i:i) == delim .and. .not. in_quotes) then
        nfields = nfields + 1
        if (nfields <= size(fields)) then
          fields(nfields) = clean_token(line(start_pos:i-1))
        end if
        start_pos = i + 1
      end if
    end do
    nfields = nfields + 1
    if (nfields <= size(fields)) then
      if (start_pos <= l) then
        fields(nfields) = clean_token(line(start_pos:l))
      else
        fields(nfields) = ""
      end if
    end if
  end subroutine split_csv_line


  !> Parse a numeric token (supporting decimal comma and NA/NaN/empty).
  subroutine parse_real_opt(tok, dec_comma, val, is_valid)
    character(len=*), intent(in)  :: tok
    logical,          intent(in)  :: dec_comma
    real(wp),         intent(out) :: val
    logical,          intent(out) :: is_valid

    character(len=64) :: s
    integer :: i, ios

    s = clean_token(tok)
    if (len_trim(s) == 0 .or. trim(s) == "NA" .or. trim(s) == "na" .or. &
        trim(s) == "NaN" .or. trim(s) == "nan") then
      val = 0.0_wp
      is_valid = .false.
      return
    end if

    if (dec_comma) then
      do i = 1, len_trim(s)
        if (s(i:i) == ',') s(i:i) = '.'
      end do
    end if

    read(s, *, iostat=ios) val
    if (ios /= 0 .or. val /= val) then
      val = 0.0_wp
      is_valid = .false.
    else
      is_valid = .true.
    end if
  end subroutine parse_real_opt


  !> Parse date string (YYYY-MM-DD, DD-MM-YYYY, or DD/MM/YYYY) into ISO string and y/m/d.
  subroutine parse_date_str(tok, iso_date, yr, mo, dy, ok)
    character(len=*), intent(in)  :: tok
    character(len=10), intent(out) :: iso_date
    integer, intent(out) :: yr, mo, dy
    logical, intent(out) :: ok

    character(len=64) :: s
    integer :: ios1, ios2, ios3

    s = clean_token(tok)
    ok = .false.
    iso_date = "0000-00-00"
    yr = 0; mo = 0; dy = 0

    if (len_trim(s) < 10) return

    if ((s(5:5) == '-' .or. s(5:5) == '/') .and. (s(8:8) == '-' .or. s(8:8) == '/')) then
      ! YYYY-MM-DD
      read(s(1:4), *, iostat=ios1) yr
      read(s(6:7), *, iostat=ios2) mo
      read(s(9:10), *, iostat=ios3) dy
    else if ((s(3:3) == '-' .or. s(3:3) == '/') .and. (s(6:6) == '-' .or. s(6:6) == '/')) then
      ! DD-MM-YYYY
      read(s(1:2), *, iostat=ios1) dy
      read(s(4:5), *, iostat=ios2) mo
      read(s(7:10), *, iostat=ios3) yr
    else
      return
    end if

    if (ios1 == 0 .and. ios2 == 0 .and. ios3 == 0) then
      write(iso_date, '(I4.4,"-",I2.2,"-",I2.2)') yr, mo, dy
      ok = .true.
    end if
  end subroutine parse_date_str


  !> Find column index by exact case-sensitive name (0 if not found).
  integer function find_col(headers, ncols, colname)
    character(len=64), intent(in) :: headers(:)
    integer, intent(in) :: ncols
    character(len=*), intent(in) :: colname
    integer :: i
    find_col = 0
    do i = 1, ncols
      if (trim(headers(i)) == trim(colname)) then
        find_col = i
        return
      end if
    end do
  end function find_col


  !> Detect delimiter (';' vs ',') from header line.
  subroutine detect_delim(header_line, delim, dec_comma)
    character(len=*), intent(in)  :: header_line
    character(len=1), intent(out) :: delim
    logical,          intent(out) :: dec_comma
    integer :: i, n_sc, n_cm

    n_sc = 0; n_cm = 0
    do i = 1, len_trim(header_line)
      if (header_line(i:i) == ';') n_sc = n_sc + 1
      if (header_line(i:i) == ',') n_cm = n_cm + 1
    end do
    if (n_sc > n_cm) then
      delim = ';'
      dec_comma = .true.
    else
      delim = ','
      dec_comma = .false.
    end if
  end subroutine detect_delim


  !> Read tabular daily/sub-daily inversion CSV file.
  subroutine read_tabular_inversion_csv(filename, obs_prefix, rec_names, sec_names, &
                                        prior_unit_scale, drop_feb29, &
                                        dates, years, months, days, &
                                        E_prior, Y_obs, Y_valid, M_conc)
    character(len=*),  intent(in) :: filename
    character(len=*),  intent(in) :: obs_prefix
    character(len=64), intent(in) :: rec_names(:)
    character(len=64), intent(in) :: sec_names(:)
    real(wp),          intent(in) :: prior_unit_scale
    logical,           intent(in) :: drop_feb29

    character(len=10), allocatable, intent(out) :: dates(:)
    integer,           allocatable, intent(out) :: years(:), months(:), days(:)
    real(wp),          allocatable, intent(out) :: E_prior(:,:)    ! (nt, nsec)
    real(wp),          allocatable, intent(out) :: Y_obs(:,:)      ! (nt, nrec)
    logical,           allocatable, intent(out) :: Y_valid(:,:)    ! (nt, nrec)
    real(wp),          allocatable, intent(out) :: M_conc(:,:,:)   ! (nt, nrec, nsec)

    integer, parameter :: MAX_COLS = 256
    integer :: u, ios, ncols, nfields, nt, nrec, nsec, r, s, idx
    integer :: col_date
    integer, allocatable :: col_emi(:), col_y(:), col_m(:,:)
    character(len=8192) :: line
    character(len=64)   :: headers(MAX_COLS), fields(MAX_COLS)
    character(len=1)    :: delim
    logical :: dec_comma, ok, is_v
    character(len=10) :: iso_d
    integer :: yr, mo, dy
    real(wp) :: val

    nrec = size(rec_names)
    nsec = size(sec_names)

    open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, "ERROR: Could not open tabular CSV: ", trim(filename)
      stop 1
    end if

    read(u, '(A)', iostat=ios) line
    if (ios /= 0) then
      print *, "ERROR: Empty tabular CSV: ", trim(filename)
      stop 1
    end if

    call detect_delim(line, delim, dec_comma)
    call split_csv_line(line, delim, headers, ncols)

    col_date = find_col(headers, ncols, "date")
    if (col_date == 0) then
      print *, "ERROR: Missing 'date' column in ", trim(filename)
      stop 1
    end if

    allocate(col_emi(nsec), col_y(nrec), col_m(nrec, nsec))
    do s = 1, nsec
      col_emi(s) = find_col(headers, ncols, "Emi_" // trim(sec_names(s)))
      if (col_emi(s) == 0) then
        print *, "ERROR: Missing emission column Emi_" // trim(sec_names(s))
        stop 1
      end if
    end do
    do r = 1, nrec
      col_y(r) = find_col(headers, ncols, trim(obs_prefix) // "_" // trim(rec_names(r)))
      if (col_y(r) == 0) then
        print *, "ERROR: Missing observation column " // trim(obs_prefix) // "_" // trim(rec_names(r))
        stop 1
      end if
      do s = 1, nsec
        col_m(r, s) = find_col(headers, ncols, trim(rec_names(r)) // "_" // trim(sec_names(s)))
        if (col_m(r, s) == 0) then
          print *, "ERROR: Missing sensitivity column " // trim(rec_names(r)) // "_" // trim(sec_names(s))
          stop 1
        end if
      end do
    end do

    ! Pass 1: count valid rows
    nt = 0
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      call split_csv_line(line, delim, fields, nfields)
      if (nfields < col_date) cycle
      call parse_date_str(fields(col_date), iso_d, yr, mo, dy, ok)
      if (.not. ok) cycle
      if (drop_feb29 .and. mo == 2 .and. dy == 29) cycle
      nt = nt + 1
    end do

    allocate(dates(nt), years(nt), months(nt), days(nt))
    allocate(E_prior(nt, nsec), Y_obs(nt, nrec), Y_valid(nt, nrec), M_conc(nt, nrec, nsec))

    ! Pass 2: read data
    rewind(u)
    read(u, '(A)', iostat=ios) line  ! skip header
    idx = 0
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      call split_csv_line(line, delim, fields, nfields)
      if (nfields < col_date) cycle
      call parse_date_str(fields(col_date), iso_d, yr, mo, dy, ok)
      if (.not. ok) cycle
      if (drop_feb29 .and. mo == 2 .and. dy == 29) cycle
      idx = idx + 1
      dates(idx)  = iso_d
      years(idx)  = yr
      months(idx) = mo
      days(idx)   = dy

      do s = 1, nsec
        call parse_real_opt(fields(col_emi(s)), dec_comma, val, is_v)
        if (.not. is_v .or. val <= 0.0_wp) then
          print *, "ERROR: Non-positive/missing prior emission at ", iso_d, " sector ", trim(sec_names(s))
          stop 1
        end if
        E_prior(idx, s) = val * prior_unit_scale
      end do

      do r = 1, nrec
        call parse_real_opt(fields(col_y(r)), dec_comma, val, is_v)
        Y_obs(idx, r)   = val
        Y_valid(idx, r) = is_v
        do s = 1, nsec
          call parse_real_opt(fields(col_m(r, s)), dec_comma, val, is_v)
          if (.not. is_v) then
            print *, "ERROR: Missing sensitivity M at ", iso_d, " rec ", trim(rec_names(r)), " sec ", trim(sec_names(s))
            stop 1
          end if
          M_conc(idx, r, s) = val
        end do
      end do
    end do

    close(u)
  end subroutine read_tabular_inversion_csv


  !> Read optional wind/meteorology correction factor CSV matched by ISO date.
  subroutine read_fc_csv(filename, fc_col_name, target_dates, FC, n_missing)
    character(len=*),  intent(in)  :: filename
    character(len=*),  intent(in)  :: fc_col_name
    character(len=10), intent(in)  :: target_dates(:)
    real(wp), allocatable, intent(out) :: FC(:)
    integer,           intent(out) :: n_missing

    integer, parameter :: MAX_COLS = 64
    integer :: u, ios, ncols, nfields, col_date, col_fc, n_fc, i, j, nt
    character(len=2048) :: line
    character(len=64)   :: headers(MAX_COLS), fields(MAX_COLS)
    character(len=1)    :: delim
    logical :: dec_comma, ok, is_v
    character(len=10), allocatable :: fc_dates(:)
    real(wp), allocatable :: fc_vals(:)
    logical,  allocatable :: fc_ok(:)
    integer :: yr, mo, dy
    character(len=10) :: iso_d
    real(wp) :: val

    nt = size(target_dates)
    allocate(FC(nt))
    FC = 1.0_wp
    n_missing = 0

    if (len_trim(filename) == 0 .or. trim(filename) == "none") return

    open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, "ERROR: Could not open FC CSV: ", trim(filename)
      stop 1
    end if

    read(u, '(A)', iostat=ios) line
    call detect_delim(line, delim, dec_comma)
    call split_csv_line(line, delim, headers, ncols)

    col_date = find_col(headers, ncols, "date")
    col_fc   = find_col(headers, ncols, trim(fc_col_name))
    if (col_date == 0 .or. col_fc == 0) then
      print *, "ERROR: FC CSV must contain 'date' and '", trim(fc_col_name), "'"
      stop 1
    end if

    n_fc = 0
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      n_fc = n_fc + 1
    end do
    allocate(fc_dates(n_fc), fc_vals(n_fc), fc_ok(n_fc))

    rewind(u)
    read(u, '(A)', iostat=ios) line
    i = 0
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      call split_csv_line(line, delim, fields, nfields)
      call parse_date_str(fields(col_date), iso_d, yr, mo, dy, ok)
      if (.not. ok) cycle
      call parse_real_opt(fields(col_fc), dec_comma, val, is_v)
      i = i + 1
      fc_dates(i) = iso_d
      fc_vals(i)  = val
      fc_ok(i)    = is_v .and. (val > 0.0_wp)
    end do
    n_fc = i
    close(u)

    ! Match by date (linear scan with pointer hint since both are sorted)
    j = 1
    do i = 1, nt
      ok = .false.
      do while (j <= n_fc .and. fc_dates(j) < target_dates(i))
        j = j + 1
      end do
      if (j <= n_fc) then
        if (fc_dates(j) == target_dates(i) .and. fc_ok(j)) then
          FC(i) = fc_vals(j)
          ok = .true.
        end if
      end if
      if (.not. ok) then
        ! Fallback full search in case FC dates were unsorted
        do j = 1, n_fc
          if (fc_dates(j) == target_dates(i) .and. fc_ok(j)) then
            FC(i) = fc_vals(j)
            ok = .true.
            exit
          end if
        end do
        j = 1
      end if
      if (.not. ok) then
        FC(i) = 1.0_wp
        n_missing = n_missing + 1
      end if
    end do
  end subroutine read_fc_csv


  !> Read KFAS-format parametros_H_Q CSV (columns: parametro, varianza) for exact Fixed-Init RTS mode.
  subroutine read_hq_params_csv(filename, rec_names, sec_names, H_diag, Q_sec, Q_bias)
    character(len=*),  intent(in)  :: filename
    character(len=64), intent(in)  :: rec_names(:)
    character(len=64), intent(in)  :: sec_names(:)
    real(wp), allocatable, intent(out) :: H_diag(:), Q_sec(:), Q_bias(:)

    integer, parameter :: MAX_COLS = 16
    integer :: u, ios, nfields, nrec, nsec, r, s
    character(len=512) :: line
    character(len=64)  :: fields(MAX_COLS), pname
    character(len=1)   :: delim
    logical :: dec_comma, is_v
    real(wp) :: val

    nrec = size(rec_names)
    nsec = size(sec_names)
    allocate(H_diag(nrec), Q_sec(nsec), Q_bias(nrec))
    H_diag = -1.0_wp; Q_sec = -1.0_wp; Q_bias = -1.0_wp

    open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, "ERROR: Could not open H/Q params CSV: ", trim(filename)
      stop 1
    end if
    read(u, '(A)', iostat=ios) line
    call detect_delim(line, delim, dec_comma)

    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      call split_csv_line(line, delim, fields, nfields)
      if (nfields < 2) cycle
      pname = trim(fields(1))
      call parse_real_opt(fields(2), dec_comma, val, is_v)
      if (.not. is_v) cycle

      do r = 1, nrec
        if (trim(pname) == "H_" // trim(rec_names(r))) H_diag(r) = val
        if (trim(pname) == "Q_bias_" // trim(rec_names(r))) Q_bias(r) = val
      end do
      do s = 1, nsec
        if (trim(pname) == "Q_S_" // trim(sec_names(s))) Q_sec(s) = val
      end do
    end do
    close(u)
  end subroutine read_hq_params_csv


  !> Write full set of structured CSV outputs for a tabular_rts inversion run.
  subroutine write_tabular_outputs(output_dir, run_tag, dates, years, months, &
                                   rec_names, sec_names, E_prior, Y_obs, Y_valid, K_eff, &
                                   S_post, SF_post, S_sd, B_post, tot_daily, tot_sd_daily, &
                                   P_sm, J_gain, weights_tot, std_innov, daily_chi2, daily_dof, &
                                   loglik, chi2_total, dof_total, &
                                   prior_err_sd_used, obs_err_sd_used, model_err_sd_used, &
                                   use_bias_state)
    use rts_smoother, only: compute_group_uncertainty
    character(len=*),  intent(in) :: output_dir, run_tag
    character(len=10), intent(in) :: dates(:)
    integer,           intent(in) :: years(:), months(:)
    character(len=64), intent(in) :: rec_names(:), sec_names(:)
    real(wp),          intent(in) :: E_prior(:,:)       ! (nt, nsec)
    real(wp),          intent(in) :: Y_obs(:,:)         ! (nt, nrec)
    logical,           intent(in) :: Y_valid(:,:)       ! (nt, nrec)
    real(wp),          intent(in) :: K_eff(:,:,:)       ! (nt, nrec, nsec)
    real(wp),          intent(in) :: S_post(:,:)        ! (nt, nsec)
    real(wp),          intent(in) :: SF_post(:,:)       ! (nt, nsec)
    real(wp),          intent(in) :: S_sd(:,:)          ! (nt, nsec)
    real(wp),          intent(in) :: B_post(:,:)        ! (nt, nrec)
    real(wp),          intent(in) :: tot_daily(:), tot_sd_daily(:)
    real(wp),          intent(in) :: P_sm(:,:,:), J_gain(:,:,:), weights_tot(:,:)
    real(wp),          intent(in) :: std_innov(:,:), daily_chi2(:)
    integer,           intent(in) :: daily_dof(:)
    real(wp),          intent(in) :: loglik, chi2_total
    integer,           intent(in) :: dof_total
    real(wp),          intent(in) :: prior_err_sd_used, obs_err_sd_used, model_err_sd_used
    logical,           intent(in) :: use_bias_state

    integer :: nt, nrec, nsec, t, r, s, u, t1, t2, neg_cnt
    integer :: n_ok, n_pairs
    real(wp) :: grp_sd, prior_sum, post_sum
    real(wp) :: y_mean, p_mean, e_mean, b_mean, ab_mean, mae_tot, rmse_tot
    real(wp) :: r_emi, r_tot, s_yy, s_ee, s_tt, s_ye, s_yt, c_emi, c_tot
    real(wp) :: z_mean, z_sd, z_m2, z_m4, kurt, acf1, s1, s2, m1, m2, c12, v1, v2
    character(len=512) :: fpath
    character(len=7)   :: ym_cur, ym_next

    nt   = size(dates)
    nrec = size(rec_names)
    nsec = size(sec_names)

    ! 1. Daily posterior CSV
    fpath = trim(output_dir) // "/daily_posterior_" // trim(run_tag) // ".csv"
    open(newunit=u, file=trim(fpath), status='replace', action='write')
    write(u, '(A)', advance='no') "date,prior_total,post_total,post_sd,li95,ls95"
    do s = 1, nsec
      write(u, '(A)', advance='no') ",S_" // trim(sec_names(s)) // &
                                    ",SF_" // trim(sec_names(s)) // &
                                    ",SD_" // trim(sec_names(s))
    end do
    do r = 1, nrec
      write(u, '(A)', advance='no') ",bias_" // trim(rec_names(r))
    end do
    write(u, *)

    do t = 1, nt
      write(u, '(A,5(",",ES15.7E3))', advance='no') dates(t), &
        sum(E_prior(t, :)), tot_daily(t), tot_sd_daily(t), &
        tot_daily(t) - 1.96_wp * tot_sd_daily(t), &
        tot_daily(t) + 1.96_wp * tot_sd_daily(t)
      do s = 1, nsec
        write(u, '(3(",",ES15.7E3))', advance='no') S_post(t, s), SF_post(t, s), S_sd(t, s)
      end do
      do r = 1, nrec
        if (use_bias_state) then
          write(u, '(",",ES15.7E3)', advance='no') B_post(t, r)
        else
          write(u, '(A)', advance='no') ",0.0"
        end if
      end do
      write(u, *)
    end do
    close(u)

    ! 2. Monthly posterior CSV (with EXACT lag-covariance SD!)
    fpath = trim(output_dir) // "/monthly_posterior_" // trim(run_tag) // ".csv"
    open(newunit=u, file=trim(fpath), status='replace', action='write')
    write(u, '(A)') "period,n_days,prior_sum,post_sum,post_sd,li95,ls95"
    t1 = 1
    do while (t1 <= nt)
      write(ym_cur, '(I4.4,"-",I2.2)') years(t1), months(t1)
      t2 = t1
      do while (t2 < nt)
        write(ym_next, '(I4.4,"-",I2.2)') years(t2 + 1), months(t2 + 1)
        if (ym_next /= ym_cur) exit
        t2 = t2 + 1
      end do
      prior_sum = sum(E_prior(t1:t2, :))
      post_sum  = sum(tot_daily(t1:t2))
      call compute_group_uncertainty(P_sm, J_gain, weights_tot, t1, t2, grp_sd)
      write(u, '(A,",",I0,5(",",ES15.7E3))') ym_cur, (t2 - t1 + 1), prior_sum, post_sum, &
        grp_sd, post_sum - 1.96_wp * grp_sd, post_sum + 1.96_wp * grp_sd
      t1 = t2 + 1
    end do
    close(u)

    ! 3. Annual posterior CSV (with EXACT lag-covariance SD!)
    fpath = trim(output_dir) // "/annual_posterior_" // trim(run_tag) // ".csv"
    open(newunit=u, file=trim(fpath), status='replace', action='write')
    write(u, '(A)') "year,n_days,prior_sum,post_sum,post_sd,li95,ls95"
    t1 = 1
    do while (t1 <= nt)
      t2 = t1
      do while (t2 < nt)
        if (years(t2 + 1) /= years(t1)) exit
        t2 = t2 + 1
      end do
      prior_sum = sum(E_prior(t1:t2, :))
      post_sum  = sum(tot_daily(t1:t2))
      call compute_group_uncertainty(P_sm, J_gain, weights_tot, t1, t2, grp_sd)
      write(u, '(I4,",",I0,5(",",ES15.7E3))') years(t1), (t2 - t1 + 1), prior_sum, post_sum, &
        grp_sd, post_sum - 1.96_wp * grp_sd, post_sum + 1.96_wp * grp_sd
      t1 = t2 + 1
    end do
    close(u)

    ! 4. Per-receptor metrics & innovation diagnostics CSV
    fpath = trim(output_dir) // "/receptor_metrics_" // trim(run_tag) // ".csv"
    open(newunit=u, file=trim(fpath), status='replace', action='write')
    write(u, '(A)') "receptor,n_obs,obs_mean,prior_mean,emi_mean,bias_mean,abs_bias_pct," // &
                    "r_emi,r_tot,mae_tot,rmse_tot,innov_mean,innov_sd,innov_acf1,innov_excess_kurt"
    do r = 1, nrec
      n_ok = 0
      y_mean = 0.0_wp; p_mean = 0.0_wp; e_mean = 0.0_wp; b_mean = 0.0_wp; ab_mean = 0.0_wp
      mae_tot = 0.0_wp; rmse_tot = 0.0_wp
      z_mean = 0.0_wp
      do t = 1, nt
        if (Y_valid(t, r)) then
          n_ok = n_ok + 1
          c_emi = dot_product(K_eff(t, r, :), S_post(t, :))
          c_tot = c_emi + merge(B_post(t, r), 0.0_wp, use_bias_state)
          y_mean  = y_mean  + Y_obs(t, r)
          p_mean  = p_mean  + dot_product(K_eff(t, r, :), E_prior(t, :))
          e_mean  = e_mean  + c_emi
          b_mean  = b_mean  + merge(B_post(t, r), 0.0_wp, use_bias_state)
          ab_mean = ab_mean + abs(merge(B_post(t, r), 0.0_wp, use_bias_state))
          mae_tot  = mae_tot  + abs(Y_obs(t, r) - c_tot)
          rmse_tot = rmse_tot + (Y_obs(t, r) - c_tot)**2
          z_mean  = z_mean  + std_innov(t, r)
        end if
      end do
      if (n_ok > 1) then
        y_mean = y_mean / n_ok; p_mean = p_mean / n_ok
        e_mean = e_mean / n_ok; b_mean = b_mean / n_ok
        ab_mean = ab_mean / n_ok
        mae_tot = mae_tot / n_ok; rmse_tot = sqrt(rmse_tot / n_ok)
        z_mean = z_mean / n_ok
      end if

      s_yy = 0.0_wp; s_ee = 0.0_wp; s_tt = 0.0_wp; s_ye = 0.0_wp; s_yt = 0.0_wp
      z_m2 = 0.0_wp; z_m4 = 0.0_wp
      do t = 1, nt
        if (Y_valid(t, r)) then
          c_emi = dot_product(K_eff(t, r, :), S_post(t, :))
          c_tot = c_emi + merge(B_post(t, r), 0.0_wp, use_bias_state)
          s_yy = s_yy + (Y_obs(t, r) - y_mean)**2
          s_ee = s_ee + (c_emi - e_mean)**2
          s_tt = s_tt + (c_tot - (e_mean + b_mean))**2
          s_ye = s_ye + (Y_obs(t, r) - y_mean) * (c_emi - e_mean)
          s_yt = s_yt + (Y_obs(t, r) - y_mean) * (c_tot - (e_mean + b_mean))
          z_m2 = z_m2 + (std_innov(t, r) - z_mean)**2
          z_m4 = z_m4 + (std_innov(t, r) - z_mean)**4
        end if
      end do
      r_emi = merge(s_ye / sqrt(s_yy * s_ee), 0.0_wp, s_yy > 0.0_wp .and. s_ee > 0.0_wp)
      r_tot = merge(s_yt / sqrt(s_yy * s_tt), 0.0_wp, s_yy > 0.0_wp .and. s_tt > 0.0_wp)
      z_sd  = merge(sqrt(z_m2 / n_ok), 0.0_wp, n_ok > 1)
      kurt  = merge((z_m4 / n_ok) / (z_sd**4) - 3.0_wp, 0.0_wp, z_sd > 0.0_wp)

      ! Lag-1 innovation autocorrelation on consecutive valid days
      n_pairs = 0; s1 = 0.0_wp; s2 = 0.0_wp
      do t = 1, nt - 1
        if (Y_valid(t, r) .and. Y_valid(t + 1, r)) then
          n_pairs = n_pairs + 1
          s1 = s1 + std_innov(t, r)
          s2 = s2 + std_innov(t + 1, r)
        end if
      end do
      acf1 = 0.0_wp
      if (n_pairs > 2) then
        m1 = s1 / n_pairs; m2 = s2 / n_pairs
        c12 = 0.0_wp; v1 = 0.0_wp; v2 = 0.0_wp
        do t = 1, nt - 1
          if (Y_valid(t, r) .and. Y_valid(t + 1, r)) then
            c12 = c12 + (std_innov(t, r) - m1) * (std_innov(t + 1, r) - m2)
            v1  = v1  + (std_innov(t, r) - m1)**2
            v2  = v2  + (std_innov(t + 1, r) - m2)**2
          end if
        end do
        if (v1 > 0.0_wp .and. v2 > 0.0_wp) acf1 = c12 / sqrt(v1 * v2)
      end if

      write(u, '(A,",",I0,13(",",ES15.7E3))') trim(rec_names(r)), n_ok, y_mean, p_mean, e_mean, &
        b_mean, merge(100.0_wp * ab_mean / y_mean, 0.0_wp, y_mean > 0.0_wp), &
        r_emi, r_tot, mae_tot, rmse_tot, z_mean, z_sd, acf1, kurt
    end do
    close(u)

    ! 5. Global diagnostics CSV
    neg_cnt = count(S_post < 0.0_wp)
    fpath = trim(output_dir) // "/diagnostics_" // trim(run_tag) // ".csv"
    open(newunit=u, file=trim(fpath), status='replace', action='write')
    write(u, '(A)') "run_tag,n_days,n_obs,loglik,chi2_total,dof,reduced_chi2," // &
                    "neg_sector_days,neg_pct,prior_err_sd,obs_err_sd,model_err_sd"
    write(u, '(A,",",I0,",",I0,2(",",ES15.7E3),",",I0,",",ES15.7E3,",",I0,4(",",ES15.7E3))') &
      trim(run_tag), nt, dof_total, loglik, chi2_total, dof_total, &
      chi2_total / real(max(dof_total, 1), wp), &
      neg_cnt, 100.0_wp * real(neg_cnt, wp) / real(nt * nsec, wp), &
      prior_err_sd_used, obs_err_sd_used, model_err_sd_used
    close(u)

    ! 6. Standardized residuals CSV
    fpath = trim(output_dir) // "/standardized_residuals_" // trim(run_tag) // ".csv"
    open(newunit=u, file=trim(fpath), status='replace', action='write')
    write(u, '(A)', advance='no') "date"
    do r = 1, nrec
      write(u, '(A)', advance='no') "," // trim(rec_names(r))
    end do
    write(u, '(A)') ",daily_chi2,daily_dof"
    do t = 1, nt
      write(u, '(A)', advance='no') dates(t)
      do r = 1, nrec
        if (Y_valid(t, r)) then
          write(u, '(",",ES15.7E3)', advance='no') std_innov(t, r)
        else
          write(u, '(A)', advance='no') ",NA"
        end if
      end do
      write(u, '(",",ES15.7E3,",",I0)') daily_chi2(t), daily_dof(t)
    end do
    close(u)
  end subroutine write_tabular_outputs

end module tabular_io
