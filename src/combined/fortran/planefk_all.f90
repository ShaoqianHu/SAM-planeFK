! Standalone Fortran port of the combined planeFK solver used in all/.
! The file keeps the same high-level workflow as the Python implementation:
!   1. Read parameters and layered Earth model.
!   2. Insert the source depth into the layer stack.
!   3. Build dynamic and static response kernels in the wavenumber domain.
!   4. Integrate over wavenumber, apply asymptotic corrections, and taper.
!   5. Inverse transform to the time domain and write SAC-like outputs.
module kinds_m
  use iso_fortran_env, only: real32, real64, int32
  implicit none
  ! Central kind definitions used by every module in this file.
  integer, parameter :: sp = real32, dp = real64, i4 = int32
  real(dp), parameter :: float_tol = 1.0d-12
contains
  ! Abort execution with a short diagnostic.
  subroutine die(message)
    character(len=*), intent(in) :: message
    write(*,'(A)') trim(message)
    error stop 1
  end subroutine die
end module kinds_m

module util_m
  use kinds_m
  implicit none
contains
  ! Parse the first floating-point token in a text line.
  ! Parameter files mix values and comments, so this helper ignores the
  ! trailing descriptive text after the numeric value.
  logical function parse_first_real(line, value)
    character(len=*), intent(in) :: line
    real(dp), intent(out) :: value
    integer :: i, start_pos, end_pos, ios, line_len
    character(len=256) :: token

    parse_first_real = .false.
    value = 0.0_dp
    token = ''
    line_len = len_trim(line)
    if (line_len <= 0) return

    start_pos = 0
    do i = 1, line_len
      if (index(' +-.'//achar(9)//'0123456789', line(i:i)) > 0 .and. line(i:i) /= achar(9)) then
        start_pos = i
        exit
      end if
    end do
    if (start_pos == 0) return

    if (index('+-0123456789.', line(start_pos:start_pos)) == 0) return
    end_pos = start_pos
    do i = start_pos + 1, line_len
      if (line(i:i) == ' ' .or. line(i:i) == achar(9)) exit
      end_pos = i
    end do
    token = adjustl(line(start_pos:end_pos))
    read(token, *, iostat=ios) value
    if (ios == 0) parse_first_real = .true.
  end function parse_first_real

  ! Return a lowercase copy of a string.
  pure function lower_string(text) result(out)
    character(len=*), intent(in) :: text
    character(len=len(text)) :: out
    integer :: i, code
    out = text
    do i = 1, len(text)
      code = iachar(out(i:i))
      if (code >= iachar('A') .and. code <= iachar('Z')) out(i:i) = achar(code + 32)
    end do
  end function lower_string

  ! Helper used when parsing command line options with repeated values.
  pure logical function starts_with_dashdash(text)
    character(len=*), intent(in) :: text
    starts_with_dashdash = len_trim(text) >= 2 .and. text(1:2) == '--'
  end function starts_with_dashdash

  ! Format depths exactly as the Python code does, e.g. 0.000 instead of .000.
  pure function format_depth(depth) result(out)
    real(dp), intent(in) :: depth
    character(len=32) :: out
    write(out,'(F0.3)') depth
    if (out(1:1) == '.') then
      out = '0' // trim(out)
    else if (out(1:2) == '-.') then
      out = '-0' // trim(out(2:))
    end if
  end function format_depth

  ! Create an output directory tree if it does not already exist.
  subroutine ensure_dir(path)
    character(len=*), intent(in) :: path
    character(len=2048) :: command
    if (len_trim(path) == 0) return
    command = 'mkdir -p "' // trim(path) // '"'
    call execute_command_line(trim(command))
  end subroutine ensure_dir

  ! Return the parent directory of a path, or the empty string if none exists.
  pure function dirname(path) result(out)
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: out
    integer :: slash_pos
    slash_pos = scan(trim(path), '/', back=.true.)
    if (slash_pos <= 0) then
      out = ''
    else
      out = path(1:slash_pos-1)
    end if
  end function dirname

  ! Join two path fragments without assuming either side is already trimmed.
  pure function join_path(a, b) result(out)
    character(len=*), intent(in) :: a, b
    character(len=:), allocatable :: out
    if (len_trim(a) == 0) then
      out = trim(b)
    else
      out = trim(a) // '/' // trim(b)
    end if
  end function join_path
end module util_m

module sac_m
  use kinds_m
  use util_m
  implicit none
contains
  ! Write a very small SAC-compatible binary file.
  ! The solver only needs a subset of SAC headers, so this routine mirrors
  ! the lightweight format already used by the Python port.
  subroutine write_time_sac_like(path, time, data, t1, t2, delta, begin_value, end_value)
    character(len=*), intent(in) :: path
    real(sp), intent(in) :: time(0:), data(0:)
    real(dp), intent(in), optional :: t1, t2, delta, begin_value, end_value
    real(sp) :: floats(70)
    integer(i4) :: ints(40)
    character(len=192) :: strings
    integer :: unit_no, i, npts
    character(len=:), allocatable :: directory

    ! The stored waveform and explicit independent variable must have matching
    ! lengths because both arrays are appended to the file.
    npts = size(data)
    if (size(time) /= npts) call die('write_time_sac_like: time/data size mismatch')

    ! SAC uses -12345 as the sentinel for "undefined" header fields.
    floats = real(-12345.0_sp, sp)
    ints = int(-12345_i4, i4)
    strings = ''
    do i = 1, 24
      strings((i-1)*8+1:(i-1)*8+8) = adjustl('-12345')
      strings((i-1)*8+7:(i-1)*8+8) = '  '
    end do

    ! Create the parent folder on demand so callers can simply pass the final
    ! target path.
    if (index(path, '/') > 0) then
      directory = path(1:scan(path, '/', back=.true.)-1)
      call ensure_dir(directory)
    end if

    if (present(delta)) then
      floats(1) = real(delta, sp)
    else if (npts > 1) then
      floats(1) = time(1) - time(0)
    else
      floats(1) = 0.0_sp
    end if
    if (present(begin_value)) then
      floats(6) = real(begin_value, sp)
    else
      floats(6) = time(0)
    end if
    if (present(end_value)) then
      floats(7) = real(end_value, sp)
    else
      floats(7) = time(npts-1)
    end if
    if (present(t1)) floats(12) = real(t1, sp)
    if (present(t2)) floats(13) = real(t2, sp)

    ! Header fields needed by the existing readers:
    !   iftype=6  -> evenly spaced time series with explicit independent array
    !   npts      -> number of samples
    !   leven=1   -> evenly spaced
    !   lovrok=1  -> OK to overwrite
    ints(7) = 6_i4
    ints(10) = int(npts, i4)
    ints(16) = 1_i4
    ints(36) = 1_i4

    open(newunit=unit_no, file=trim(path), access='stream', form='unformatted', status='replace', convert='little_endian')
    write(unit_no) floats
    write(unit_no) ints
    write(unit_no) strings
    write(unit_no) data
    write(unit_no) time
    close(unit_no)
  end subroutine write_time_sac_like
end module sac_m

module solver_m
  use kinds_m
  use util_m
  use sac_m
  implicit none

  ! Parsed values from parameters.par.
  type :: parameters_t
    real(dp) :: sigma, dt, taper, tb, smth, f1, f2, pmin, pmax, dk, kc, zsrc, src_region
    real(dp) :: k0_surface = 2.0_dp
    real(dp) :: c0_surface = 2.0_dp
    real(dp) :: c1_sf = 3.0_dp
    real(dp) :: c1_ex = 3.0_dp
    real(dp) :: c1_dc = 20.0_dp
    real(dp) :: sf_dk_refine_factor = 0.25_dp
    real(dp) :: sf_lowk_periods = 8.0_dp
    integer :: nfft, md_type, stype
  end type
  ! Simple record of direct and minimum travel-time picks at one receiver.
  type :: travel_info_t
    real(dp) :: t0, td, p0, pd
  end type

  type :: spec_dump_config_t
    logical :: enabled = .false.
    integer :: frequency_index = 501
    real(dp) :: kmax = 200.0_dp
    real(dp) :: dk = -1.0_dp
    character(len=:), allocatable :: output_file
  end type

contains
  ! Load the scalar control parameters used by the original MATLAB/Python
  ! implementation. The first 16 values keep the legacy meaning; optional
  ! trailing values tune the manuscript-style kmax rule and the single-force
  ! low-k refinement. The source depth is overwritten by the requested sweep
  ! depth.
  subroutine load_parameters(path, depth, params)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: depth
    type(parameters_t), intent(out) :: params
    real(dp) :: values(23), number
    integer :: unit_no, ios, count
    character(len=512) :: line

    ! The parameter file may contain comments; only the leading numeric token
    ! on each line is relevant here.
    values = 0.0_dp
    count = 0
    open(newunit=unit_no, file=trim(path), status='old', action='read')
    do
      read(unit_no,'(A)',iostat=ios) line
      if (ios /= 0) exit
      if (parse_first_real(line, number)) then
        count = count + 1
        if (count <= size(values)) values(count) = number
      end if
    end do
    close(unit_no)
    if (count < 16) call die('Expected at least 16 parameter values in '//trim(path))
    values(13) = depth

    params%sigma = values(1)
    params%nfft = nint(values(2))
    params%dt = values(3)
    params%taper = values(4)
    params%tb = values(5)
    params%smth = values(6)
    params%f1 = values(7)
    params%f2 = values(8)
    params%pmin = values(9)
    params%pmax = values(10)
    params%dk = values(11)
    params%kc = values(12)
    params%zsrc = values(13)
    params%src_region = values(14)
    params%md_type = nint(values(15))
    params%stype = nint(values(16))
    if (count >= 17) params%k0_surface = values(17)
    if (count >= 18) params%c0_surface = values(18)
    if (count >= 19) params%c1_sf = values(19)
    if (count >= 20) params%c1_ex = values(20)
    if (count >= 21) params%c1_dc = values(21)
    if (count >= 22) params%sf_dk_refine_factor = values(22)
    if (count >= 23) params%sf_lowk_periods = values(23)
  end subroutine load_parameters

  ! Read a layered model file.
  ! md_type=1 uses explicit vp/rho/qs/qp columns.
  ! md_type=2 reconstructs vp/rho/qp from vs and vp/vs ratio as in the legacy code.
  subroutine read_model(path, md_type, thick, vs, vp, rho, qs, qp)
    character(len=*), intent(in) :: path
    integer, intent(in) :: md_type
    real(dp), allocatable, intent(out) :: thick(:), vs(:), vp(:), rho(:), qs(:), qp(:)
    integer :: unit_no, ios, nlay, i
    real(dp) :: a, b, c, d, e, f

    nlay = 0
    open(newunit=unit_no, file=trim(path), status='old', action='read')
    do
      read(unit_no, *, iostat=ios) a, b, c, d, e, f
      if (ios /= 0) exit
      nlay = nlay + 1
    end do
    close(unit_no)
    if (nlay <= 0) call die('Model file is empty: '//trim(path))

    allocate(thick(nlay), vs(nlay), vp(nlay), rho(nlay), qs(nlay), qp(nlay))
    open(newunit=unit_no, file=trim(path), status='old', action='read')
    do i = 1, nlay
      read(unit_no, *) a, b, c, d, e, f
      thick(i) = a
      vs(i) = b
      if (md_type == 2) then
        vp(i) = b * c
        rho(i) = 0.32_dp * vp(i) + 0.77_dp
        qs(i) = d
        qp(i) = 2.0_dp * d
      else
        vp(i) = c
        rho(i) = d
        qs(i) = e
        qp(i) = f
      end if
    end do
    close(unit_no)
  end subroutine read_model

  ! Insert the source depth into the model by splitting the containing layer.
  ! The response kernels assume the source lies exactly on a layer boundary,
  ! so a new interface is created when the requested source depth is inside a layer.
  subroutine insert_source_layer(thick, vp0, vs0, rho0, qp0, qs0, zsrc, thicki, vpi, vsi, rhoi, qpi, qsi, src)
    real(dp), intent(in) :: thick(:), vp0(:), vs0(:), rho0(:), qp0(:), qs0(:), zsrc
    real(dp), allocatable, intent(out) :: thicki(:), vpi(:), vsi(:), rhoi(:), qpi(:), qsi(:)
    integer, intent(out) :: src
    integer :: nlay0, i, src0
    real(dp), allocatable :: h0(:)
    logical :: found_interface

    nlay0 = size(vs0)
    allocate(h0(nlay0))
    h0 = 0.0_dp
    do i = 2, nlay0
      h0(i) = sum(thick(1:i-1))
    end do
    ! h0 stores interface depths measured from the surface.
    found_interface = any(abs(h0 - zsrc) < float_tol)

    if (.not. found_interface) then
      src0 = 1
      do i = 1, nlay0
        if (h0(i) < zsrc) src0 = i
      end do
      allocate(thicki(nlay0+1), vpi(nlay0+1), vsi(nlay0+1), rhoi(nlay0+1), qpi(nlay0+1), qsi(nlay0+1))
      if (src0 > 1) then
        thicki(1:src0-1) = thick(1:src0-1)
      end if
      thicki(src0) = zsrc - h0(src0)
      thicki(src0+1) = h0(src0+1) - zsrc
      if (src0 + 2 <= nlay0 + 1) thicki(src0+2:nlay0+1) = thick(src0+1:nlay0)

      vpi(1:src0) = vp0(1:src0)
      vpi(src0+1:nlay0+1) = vp0(src0:nlay0)
      vsi(1:src0) = vs0(1:src0)
      vsi(src0+1:nlay0+1) = vs0(src0:nlay0)
      rhoi(1:src0) = rho0(1:src0)
      rhoi(src0+1:nlay0+1) = rho0(src0:nlay0)
      qpi(1:src0) = qp0(1:src0)
      qpi(src0+1:nlay0+1) = qp0(src0:nlay0)
      qsi(1:src0) = qs0(1:src0)
      qsi(src0+1:nlay0+1) = qs0(src0:nlay0)
      src = src0 + 1
    else if (abs(zsrc) < float_tol) then
      allocate(thicki(nlay0), vpi(nlay0), vsi(nlay0), rhoi(nlay0), qpi(nlay0), qsi(nlay0))
      thicki = thick
      vpi = vp0
      vsi = vs0
      rhoi = rho0
      qpi = qp0
      qsi = qs0
      src = 1
    else
      call die('Source cannot be located at interface')
    end if
    ! The last layer is treated as a half-space.
    thicki(size(thicki)) = 0.0_dp
    deallocate(h0)
  end subroutine insert_source_layer

  ! Construct the source coupling tensor for the three supported source types:
  !   sf = single force
  !   ex = explosion
  !   dc = double couple
  subroutine source_tensor(vp, vs, rho, source_type, s)
    real(dp), intent(in) :: vp, vs, rho
    character(len=*), intent(in) :: source_type
    complex(dp), intent(out) :: s(3, 6)
    real(dp) :: xi, mu
    character(len=2) :: src

    src = lower_string(adjustl(source_type(1:min(2,len_trim(source_type)))))
    s = (0.0_dp, 0.0_dp)
    if (src == 'sf') then
      s(1, 3) = (-1.0_dp, 0.0_dp)
      s(2, 4) = (-1.0_dp, 0.0_dp)
      s(2, 6) = (1.0_dp, 0.0_dp)
      return
    end if
    xi = vs * vs / (vp * vp)
    mu = rho * vs * vs
    if (src == 'ex') then
      s(1, 2) = cmplx(xi / mu, 0.0_dp, dp)
      s(1, 4) = cmplx(2.0_dp * xi, 0.0_dp, dp)
      return
    end if
    s(1, 2) = cmplx(2.0_dp * xi / mu, 0.0_dp, dp)
    s(1, 4) = cmplx(4.0_dp * xi - 3.0_dp, 0.0_dp, dp)
    s(2, 1) = cmplx(1.0_dp / mu, 0.0_dp, dp)
    s(2, 5) = cmplx(-1.0_dp / mu, 0.0_dp, dp)
    s(3, 4) = (1.0_dp, 0.0_dp)
    s(3, 6) = (-1.0_dp, 0.0_dp)
  end subroutine source_tensor

  ! Bessel terms used in the cylindrical wavenumber integral.
  subroutine compute_bessel(z, aj0, aj1, aj2)
    real(dp), intent(in) :: z
    real(dp), intent(out) :: aj0, aj1, aj2
    aj0 = bessel_j0(z)
    aj1 = bessel_j1(z)
    aj2 = bessel_jn(2, z)
  end subroutine compute_bessel

  ! Stable sinh/cosh-like evaluation used in the propagator matrices.
  ! The exponential factor is split out explicitly to reduce overflow.
  subroutine sh_ch(a, kd, c, x, y, ex)
    complex(dp), intent(in) :: a
    real(dp), intent(in) :: kd
    complex(dp), intent(out) :: c, x, y
    real(dp), intent(out) :: ex
    complex(dp) :: tmp, y0
    real(dp) :: imag_part

    tmp = a * cmplx(kd, 0.0_dp, dp)
    ex = exp(-real(tmp, dp))
    imag_part = aimag(tmp)
    y0 = 0.5_dp * cmplx(cos(imag_part), sin(imag_part), dp)
    x = ex * ex * conjg(y0)
    c = y0 + x
    x = y0 - x
    y = x / a
    x = x * a
  end subroutine sh_ch

  ! 5x5 layer propagator for the dynamic part of the solution above the source.
  subroutine a_matrix(alpha, beta, mui, d, k, w, out)
    complex(dp), intent(in) :: alpha, beta, w
    real(dp), intent(in) :: mui, d, k
    complex(dp), intent(out) :: out(5,5)
    complex(dp) :: nua, nub, ca, xa, ya, cb, xb, yb
    real(dp) :: exa, exb
    complex(dp) :: r, r1
    real(dp) :: mu2

    nua = sqrt((1.0_dp, 0.0_dp) - w*w/(alpha*alpha*cmplx(k*k,0.0_dp,dp)))
    nub = sqrt((1.0_dp, 0.0_dp) - w*w/(beta*beta*cmplx(k*k,0.0_dp,dp)))
    r = 2.0_dp * k * k * beta * beta / (w * w)
    r1 = (1.0_dp, 0.0_dp) - (1.0_dp, 0.0_dp) / r
    mu2 = 2.0_dp * mui
    call sh_ch(nua, k*d, ca, xa, ya, exa)
    call sh_ch(nub, k*d, cb, xb, yb, exb)
    ca = ca * exb; xa = xa * exb; ya = ya * exb
    cb = cb * exa; xb = xb * exa; yb = yb * exa
    out = (0.0_dp, 0.0_dp)
    out(1,1) = r * (ca - r1 * cb)
    out(1,2) = r * (r1 * ya - xb)
    out(1,3) = (cb - ca) * r / mu2
    out(1,4) = (xb - ya) * r / mu2
    out(2,1) = r * (r1 * yb - xa)
    out(2,2) = r * (cb - r1 * ca)
    out(2,3) = (xa - yb) * r / mu2
    out(2,4) = -out(1,3)
    out(3,1) = mu2 * r * r1 * (ca - cb)
    out(3,2) = mu2 * r * (r1 * r1 * ya - xb)
    out(3,3) = out(2,2)
    out(3,4) = -out(1,2)
    out(4,1) = mu2 * r * (r1 * r1 * yb - xa)
    out(4,2) = -out(3,1)
    out(4,3) = -out(2,1)
    out(4,4) = out(1,1)
    out(5,5) = cmplx(exb, 0.0_dp, dp)
  end subroutine a_matrix

  ! 7x7 compound propagator used while marching through the full stack.
  subroutine compound_matrix(alpha, beta, mui, d, k, w, out)
    complex(dp), intent(in) :: alpha, beta, w
    real(dp), intent(in) :: mui, d, k
    complex(dp), intent(out) :: out(7,7)
    complex(dp) :: nua, nub, ca, xa, ya, cb, xb, yb
    real(dp) :: exa, exb
    complex(dp) :: r, r1, ca_cb, ca_yb, ca_xb, xa_cb, xa_xb, ya_cb, ya_yb, exv
    complex(dp) :: r2, r3
    real(dp) :: mu2

    nua = sqrt((1.0_dp, 0.0_dp) - w*w/(alpha*alpha*cmplx(k*k,0.0_dp,dp)))
    nub = sqrt((1.0_dp, 0.0_dp) - w*w/(beta*beta*cmplx(k*k,0.0_dp,dp)))
    r = 2.0_dp * k * k * beta * beta / (w * w)
    r1 = (1.0_dp, 0.0_dp) - (1.0_dp, 0.0_dp) / r
    mu2 = 2.0_dp * mui
    call sh_ch(nua, k*d, ca, xa, ya, exa)
    call sh_ch(nub, k*d, cb, xb, yb, exb)
    ca_cb = ca * cb
    ca_yb = ca * yb
    ca_xb = ca * xb
    xa_cb = xa * cb
    xa_xb = xa * xb
    ya_cb = ya * cb
    ya_yb = ya * yb
    exv = cmplx(exa*exb, 0.0_dp, dp)
    r2 = r*r
    r3 = r1*r1
    out = (0.0_dp, 0.0_dp)
    out(1,1) = ((1.0_dp + r3) * ca_cb - xa_xb - r3 * ya_yb - 2.0_dp * r1 * exv) * r2
    out(1,2) = (xa_cb - ca_yb) * r / mu2
    out(1,3) = ((1.0_dp + r1) * (ca_cb - exv) - xa_xb - r1 * ya_yb) * r2 / mu2
    out(1,4) = (ya_cb - ca_xb) * r / mu2
    out(1,5) = (2.0_dp * (ca_cb - exv) - xa_xb - ya_yb) * r2 / (mu2 * mu2)
    out(2,1) = (r3 * ya_cb - ca_xb) * r * mu2
    out(2,2) = ca_cb
    out(2,3) = (r1 * ya_cb - ca_xb) * r
    out(2,4) = -ya * xb
    out(2,5) = out(1,4)
    out(3,1) = 2.0_dp * mu2 * r2 * (r1 * r3 * ya_yb - (ca_cb - exv) * (r3 + r1) + xa_xb)
    out(3,2) = 2.0_dp * r * (r1 * ca_yb - xa_cb)
    out(3,3) = 2.0_dp * (ca_cb - out(1,1)) + exv
    out(3,4) = -2.0_dp * out(2,3)
    out(3,5) = -2.0_dp * out(1,3)
    out(4,1) = mu2 * r * (xa_cb - r3 * ca_yb)
    out(4,2) = -xa * yb
    out(4,3) = -out(3,2) / 2.0_dp
    out(4,4) = out(2,2)
    out(4,5) = out(1,2)
    out(5,1) = mu2 * mu2 * r2 * (2.0_dp * (ca_cb - exv) * r3 - xa_xb - r3 * r3 * ya_yb)
    out(5,2) = out(4,1)
    out(5,3) = -out(3,1) / 2.0_dp
    out(5,4) = out(2,1)
    out(5,5) = out(1,1)
    out(6,6) = cb
    out(6,7) = -2.0_dp * yb / mu2
    out(7,6) = -mu2 * xb / 2.0_dp
    out(7,7) = cb
  end subroutine compound_matrix

  ! Surface traction vector at the top free surface.
  subroutine e_vector(alpha, beta, mui, k, w, out)
    complex(dp), intent(in) :: alpha, beta, w
    real(dp), intent(in) :: mui, k
    complex(dp), intent(out) :: out(7)
    complex(dp) :: kka, kkb, r, r1, ra, rb
    real(dp) :: mu2
    kka = (w / alpha) ** 2 / cmplx(k*k, 0.0_dp, dp)
    kkb = (w / beta) ** 2 / cmplx(k*k, 0.0_dp, dp)
    r = 2.0_dp / kkb
    r1 = (1.0_dp, 0.0_dp) - (1.0_dp, 0.0_dp) / r
    mu2 = 2.0_dp * mui
    ra = sqrt((1.0_dp, 0.0_dp) - kka)
    rb = sqrt((1.0_dp, 0.0_dp) - kkb)
    out = (0.0_dp, 0.0_dp)
    out(1) = ra * rb - 1.0_dp
    out(2) = mu2 * rb * (1.0_dp - r1)
    out(3) = mu2 * (r1 - ra * rb)
    out(4) = mu2 * ra * (r1 - 1.0_dp)
    out(5) = mu2 * mu2 * (ra * rb - r1 * r1)
    out(6) = -1.0_dp
    out(7) = mu2 * rb / 2.0_dp
  end subroutine e_vector

  ! Initial downward state vector when the bottom layer is a half-space.
  subroutine initial_g(alpha, beta, mui, k, w, out)
    complex(dp), intent(in) :: alpha, beta, w
    real(dp), intent(in) :: mui, k
    complex(dp), intent(out) :: out(7)
    complex(dp) :: kka, kkb, ra, rb, r, r1, delta
    real(dp) :: mu2
    kka = (w / alpha) ** 2 / cmplx(k*k, 0.0_dp, dp)
    kkb = (w / beta) ** 2 / cmplx(k*k, 0.0_dp, dp)
    ra = sqrt((1.0_dp, 0.0_dp) - kka)
    rb = sqrt((1.0_dp, 0.0_dp) - kkb)
    r = 2.0_dp / kkb
    r1 = (1.0_dp, 0.0_dp) - (1.0_dp, 0.0_dp) / r
    mu2 = 2.0_dp * mui
    delta = r * (1.0_dp - ra * rb) - 1.0_dp
    out = (0.0_dp, 0.0_dp)
    out(1) = mu2 * (delta - r1)
    out(2) = ra
    out(3) = delta
    out(4) = -rb
    out(5) = (1.0_dp + delta) / mu2
    out(6) = -1.0_dp
    out(7) = 2.0_dp / (rb * mu2)
  end subroutine initial_g

  ! Couple the source tensor into the current propagator state.
  subroutine initial_z(s, g, z)
    complex(dp), intent(in) :: s(3,6), g(7)
    complex(dp), intent(out) :: z(3,5)
    integer :: i
    do i = 1, 3
      z(i,1) = -s(i,2) * g(1) - s(i,3) * g(2) + s(i,4) * g(3)
      z(i,2) = s(i,1) * g(1) - s(i,3) * g(3) - s(i,4) * g(4)
      z(i,3) = s(i,1) * g(2) + s(i,2) * g(3) - s(i,4) * g(5)
      z(i,4) = -s(i,1) * g(3) + s(i,2) * g(4) + s(i,3) * g(5)
      z(i,5) = s(i,5) * g(6) + s(i,6) * g(7)
    end do
  end subroutine initial_z

  ! Full dynamic kernel for one angular frequency and one horizontal wavenumber.
  ! The code walks upward from the bottom half-space, captures the source
  ! coupling at the inserted source interface, then propagates the response
  ! to the surface and divides by the Rayleigh/Love denominators.
  subroutine kernel(thick, alpha, beta, mui, nlay, k, w, s, src, scale_by_k, u)
    integer, intent(in) :: nlay, src
    real(dp), intent(in) :: thick(nlay), mui(nlay), k
    complex(dp), intent(in) :: alpha(nlay), beta(nlay), w, s(3,6)
    logical, intent(in) :: scale_by_k
    complex(dp), intent(out) :: u(3,3)
    complex(dp) :: b(7,7), e(7), g(7), z(3,5), a(5,5), cmat(7,7), gtmp(7), dum
    logical :: z_init
    integer :: i, j
    real(dp) :: scale

    b = (0.0_dp, 0.0_dp)
    do i = 1, 7
      b(i,i) = (1.0_dp, 0.0_dp)
    end do
    e = (0.0_dp, 0.0_dp)
    e(1) = (1.0_dp, 0.0_dp)
    e(6) = (1.0_dp, 0.0_dp)
    g = (0.0_dp, 0.0_dp)
    g(5) = (1.0_dp, 0.0_dp)
    g(7) = (1.0_dp, 0.0_dp)
    z = (0.0_dp, 0.0_dp)
    z_init = .false.

    ! March from the bottom layer to the surface.
    do j = nlay, 1, -1
      if (j == nlay .and. thick(j) < 1.0d-4) then
        call initial_g(alpha(j), beta(j), mui(j), k, w, g)
      else if (j == 1 .and. thick(1) < 1.0d-4) then
        call e_vector(alpha(j), beta(j), mui(j), k, w, e)
        exit
      else
        call compound_matrix(alpha(j), beta(j), mui(j), thick(j), k, w, cmat)
        g = matmul(g, cmat)
      end if
      if (j == src) then
        call initial_z(s, g, z)
        z_init = .true.
      end if
      if (j < src) then
        call a_matrix(alpha(j), beta(j), mui(j), thick(j), k, w, a)
        z = matmul(z, a)
      end if
    end do
    if (.not. z_init) call die('Source coupling matrix was not initialized')

    ! The compact Thomson-Haskell state uses a doubled third component.
    e(3) = 2.0_dp * e(3)
    gtmp = g
    do i = 1, 4
      gtmp(i) = (0.0_dp, 0.0_dp)
      do j = 1, 5
        gtmp(i) = gtmp(i) + b(i,j) * e(j)
      end do
    end do
    gtmp(3) = gtmp(3) / 2.0_dp
    gtmp(6) = b(6,6) * e(6) + b(6,7) * e(7)
    do i = 1, 3
      dum = z(i,2) * gtmp(1) + z(i,3) * gtmp(2) - z(i,4) * gtmp(3)
      z(i,2) = -z(i,1) * gtmp(1) + z(i,3) * gtmp(3) + z(i,4) * gtmp(4)
      z(i,1) = dum
      z(i,5) = z(i,5) * gtmp(6)
    end do
    ! sf uses the raw kernel; ex/dc include an extra k scaling in the original code.
    scale = merge(k, 1.0_dp, scale_by_k)
    do i = 1, 3
      u(i,1) = scale * z(i,2) / (g(1)*e(1) + g(2)*e(2) + g(3)*e(3) + g(4)*e(4) + g(5)*e(5))
      u(i,2) = scale * z(i,1) / (g(1)*e(1) + g(2)*e(2) + g(3)*e(3) + g(4)*e(4) + g(5)*e(5))
      u(i,3) = scale * z(i,5) / (g(6)*e(6) + g(7)*e(7))
    end do
  end subroutine kernel

  ! Static half-space starting state for the k->0 asymptotic correction.
  subroutine st_initial_g(alpha, beta, mui, out)
    complex(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: mui
    complex(dp), intent(out) :: out(7)
    complex(dp) :: y, y1
    real(dp) :: mu2
    y = beta * beta / (alpha * alpha)
    y1 = 1.0_dp - y
    mu2 = 2.0_dp * mui
    out = (0.0_dp, 0.0_dp)
    out(1) = -mu2 * y1
    out(2) = (1.0_dp, 0.0_dp)
    out(3) = y
    out(4) = (-1.0_dp, 0.0_dp)
    out(5) = (1.0_dp + y) / mu2
    out(6) = (-1.0_dp, 0.0_dp)
    out(7) = 2.0_dp / mu2
  end subroutine st_initial_g

  ! Static compound matrix used in the asymptotic correction.
  subroutine st_compound_matrix_as0(alpha, beta, mui, out)
    complex(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: mui
    complex(dp), intent(out) :: out(7,7)
    complex(dp) :: y, y1
    real(dp) :: mu2
    y = beta * beta / (alpha * alpha)
    y1 = 1.0_dp - y
    mu2 = 2.0_dp * mui
    out = (0.0_dp, 0.0_dp)
    out(1,1) = y1 * (1.0_dp + y) * 0.25_dp
    out(1,2) = (-(1.0_dp + y) / 4.0_dp) / mu2
    out(1,3) = (-(y * (1.0_dp + y) * 0.25_dp)) / mu2
    out(1,4) = ((1.0_dp + y) / 4.0_dp) / mu2
    out(1,5) = (-(1.0_dp + y) * (1.0_dp + y) * 0.25_dp) / (mu2 * mu2)
    out(2,1) = (-y1 / 4.0_dp) * mu2
    out(2,2) = 0.25_dp
    out(2,3) = y / 4.0_dp
    out(2,4) = -0.25_dp
    out(2,5) = out(1,4)
    out(3,1) = -2.0_dp * mu2 * (y * y1 * 0.25_dp)
    out(3,2) = 2.0_dp * (y / 4.0_dp)
    out(3,3) = 2.0_dp * (y * y * 0.25_dp)
    out(3,4) = -2.0_dp * out(2,3)
    out(3,5) = -2.0_dp * out(1,3)
    out(4,1) = mu2 * (y1 / 4.0_dp)
    out(4,2) = out(2,4)
    out(4,3) = -out(3,2) / 2.0_dp
    out(4,4) = out(2,2)
    out(4,5) = out(1,2)
    out(5,1) = mu2 * mu2 * (-(y1 * y1 * 0.25_dp))
    out(5,2) = out(4,1)
    out(5,3) = -out(3,1) / 2.0_dp
    out(5,4) = out(2,1)
    out(5,5) = out(1,1)
    out(6,6) = 0.5_dp
    out(6,7) = -1.0_dp / mu2
    out(7,6) = -mu2 / 4.0_dp
    out(7,7) = 0.5_dp
  end subroutine st_compound_matrix_as0

  ! Zeroth-order static correction for a surface source.
  subroutine st_a_matrix0_surface(alpha, beta, mui, d, out)
    complex(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: mui, d
    complex(dp), intent(out) :: out(5,5)
    complex(dp) :: y, y1, y2, x, c, s
    real(dp) :: mu2, exb, exa
    y = beta * beta / (alpha * alpha)
    y1 = 1.0_dp - y
    mu2 = 2.0_dp * mui
    exb = exp(-d)
    exa = exb * exb
    c = cmplx(exb * (1.0_dp + exa) / 2.0_dp, 0.0_dp, dp)
    s = cmplx(exb * (1.0_dp - exa) / 2.0_dp, 0.0_dp, dp)
    y2 = 1.0_dp + y
    x = d * y1
    out = (0.0_dp, 0.0_dp)
    out(1,1) = c + s * x
    out(1,2) = c * x + s * y
    out(1,3) = -s * x / mu2
    out(1,4) = -(s * y2 + c * x) / mu2
    out(2,1) = s * y - c * x
    out(2,2) = c - s * x
    out(2,3) = (c * x - s * y2) / mu2
    out(2,4) = -out(1,3)
    out(3,1) = mu2 * s * x
    out(3,2) = mu2 * (c * x - s * y1)
    out(3,3) = out(2,2)
    out(3,4) = -out(1,2)
    out(4,1) = -mu2 * (c * x + s * y1)
    out(4,2) = -out(3,1)
    out(4,3) = -out(2,1)
    out(4,4) = out(1,1)
    out(5,5) = cmplx(exb, 0.0_dp, dp)
  end subroutine st_a_matrix0_surface

  ! Zeroth-order static correction for a buried source.
  subroutine st_a_matrix0_buried(alpha, beta, mui, d, out)
    complex(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: mui, d
    complex(dp), intent(out) :: out(5,5)
    complex(dp) :: y, y1, x
    real(dp) :: mu2
    y = beta * beta / (alpha * alpha)
    y1 = 1.0_dp - y
    mu2 = 2.0_dp * mui
    x = d * y1
    out = (0.0_dp, 0.0_dp)
    out(1,1) = 0.5_dp * x
    out(1,2) = 0.5_dp * x
    out(1,3) = -0.5_dp * x / mu2
    out(1,4) = -0.5_dp * x / mu2
    out(2,1) = -0.5_dp * x
    out(2,2) = -0.5_dp * x
    out(2,3) = 0.5_dp * x / mu2
    out(2,4) = -out(1,3)
    out(3,1) = mu2 * 0.5_dp * x
    out(3,2) = mu2 * 0.5_dp * x
    out(3,3) = out(2,2)
    out(3,4) = -out(1,2)
    out(4,1) = -mu2 * 0.5_dp * x
    out(4,2) = -out(3,1)
    out(4,3) = -out(2,1)
    out(4,4) = out(1,1)
  end subroutine st_a_matrix0_buried

  ! First-order buried-source static correction.
  subroutine st_a_matrix1(alpha, beta, mui, out)
    complex(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: mui
    complex(dp), intent(out) :: out(5,5)
    complex(dp) :: y, y1, y2
    real(dp) :: mu2
    y = beta * beta / (alpha * alpha)
    y1 = 1.0_dp - y
    mu2 = 2.0_dp * mui
    y2 = 1.0_dp + y
    out = (0.0_dp, 0.0_dp)
    out(1,1) = 0.5_dp
    out(1,2) = 0.5_dp * y
    out(1,4) = -(0.5_dp * y2) / mu2
    out(2,1) = 0.5_dp * y
    out(2,2) = 0.5_dp
    out(2,3) = -(0.5_dp * y2) / mu2
    out(3,2) = -mu2 * 0.5_dp * y1
    out(3,3) = out(2,2)
    out(3,4) = -out(1,2)
    out(4,1) = -mu2 * 0.5_dp * y1
    out(4,3) = -out(2,1)
    out(4,4) = out(1,1)
    out(5,5) = (1.0_dp, 0.0_dp)
  end subroutine st_a_matrix1

  ! Static analogue of kernel(), used to remove the low-k singular behaviour
  ! before numerically integrating the dynamic kernel.
  subroutine st_kernel(thick, alpha, beta, mui, nlay, s, src, use_buried, use_first_order, u)
    integer, intent(in) :: nlay, src
    real(dp), intent(in) :: thick(nlay), mui(nlay)
    complex(dp), intent(in) :: alpha(nlay), beta(nlay), s(3,6)
    logical, intent(in) :: use_buried, use_first_order
    complex(dp), intent(out) :: u(3,3)
    complex(dp) :: b(7,7), e(7), g(7), z(3,5), gtmp(7), a(5,5), cmat(7,7), dum
    logical :: z_init
    integer :: i, j

    b = (0.0_dp, 0.0_dp)
    do i = 1, 7
      b(i,i) = (1.0_dp, 0.0_dp)
    end do
    e = (0.0_dp, 0.0_dp)
    e(1) = (1.0_dp, 0.0_dp)
    e(6) = (1.0_dp, 0.0_dp)
    g = (0.0_dp, 0.0_dp)
    g(5) = (1.0_dp, 0.0_dp)
    g(7) = (1.0_dp, 0.0_dp)
    z = (0.0_dp, 0.0_dp)
    z_init = .false.

    ! Upward propagation is identical in structure to the dynamic case, but
    ! with the simplified static matrices chosen by source depth.
    do j = nlay, 1, -1
      if (j == nlay .and. thick(j) < 1.0d-4) then
        call st_initial_g(alpha(j), beta(j), mui(j), g)
      else
        call st_compound_matrix_as0(alpha(j), beta(j), mui(j), cmat)
        g = matmul(g, cmat)
      end if
      if (j == src) then
        call initial_z(s, g, z)
        z_init = .true.
      end if
      if (j < src) then
        if (use_first_order) then
          call st_a_matrix1(alpha(j), beta(j), mui(j), a)
        else if (use_buried) then
          call st_a_matrix0_buried(alpha(j), beta(j), mui(j), thick(j), a)
        else
          call st_a_matrix0_surface(alpha(j), beta(j), mui(j), thick(j), a)
        end if
        z = matmul(z, a)
      end if
    end do
    if (.not. z_init) call die('Static source coupling matrix was not initialized')

    e(3) = 2.0_dp * e(3)
    gtmp = g
    do i = 1, 4
      gtmp(i) = (0.0_dp, 0.0_dp)
      do j = 1, 5
        gtmp(i) = gtmp(i) + b(i,j) * e(j)
      end do
    end do
    gtmp(3) = gtmp(3) / 2.0_dp
    gtmp(6) = b(6,6) * e(6) + b(6,7) * e(7)
    do i = 1, 3
      dum = z(i,2) * gtmp(1) + z(i,3) * gtmp(2) - z(i,4) * gtmp(3)
      z(i,2) = -z(i,1) * gtmp(1) + z(i,3) * gtmp(3) + z(i,4) * gtmp(4)
      z(i,1) = dum
      z(i,5) = z(i,5) * gtmp(6)
    end do
    do i = 1, 3
      u(i,1) = z(i,2) / (g(1)*e(1) + g(2)*e(2) + g(3)*e(3) + g(4)*e(4) + g(5)*e(5))
      u(i,2) = z(i,1) / (g(1)*e(1) + g(2)*e(2) + g(3)*e(3) + g(4)*e(4) + g(5)*e(5))
      u(i,3) = z(i,5) / (g(6)*e(6) + g(7)*e(7))
    end do
  end subroutine st_kernel

  ! In-place radix-2 FFT used by the historical code path.
  subroutine fft_zhu(a, n, dt)
    complex(dp), intent(inout) :: a(0:)
    integer, intent(in) :: n
    real(dp), intent(in) :: dt
    real(dp) :: pi_value
    complex(dp) :: u, w, t
    integer :: m, j, i, k, step

    ! The sign convention follows the original Zhu routines:
    ! dt > 0  -> forward transform
    ! dt < 0  -> inverse transform plus normalization
    if (dt < 0.0_dp) then
      pi_value = acos(-1.0_dp)
    else
      pi_value = -acos(-1.0_dp)
    end if
    m = n / 2
    j = 0
    do i = 1, n - 2
      k = m
      do while (k <= j)
        j = j - k
        k = k / 2
      end do
      j = j + k
      if (i < j) then
        t = a(i)
        a(i) = a(j)
        a(j) = t
      end if
    end do

    ! Danielson-Lanczos butterfly stages.
    m = 1
    step = 2
    do while (m < n)
      u = (1.0_dp, 0.0_dp)
      w = cmplx(cos(pi_value / real(m, dp)), sin(pi_value / real(m, dp)), dp)
      do j = 0, m - 1
        do i = j, n - 1, step
          k = i + m
          t = a(k) * u
          a(k) = a(i) - t
          a(i) = a(i) + t
        end do
        u = u * w
      end do
      m = step
      step = step * 2
    end do

    if (dt < 0.0_dp) then
      a(0:n-1) = (-1.0_dp / (real(n, dp) * dt)) * a(0:n-1)
    else
      a(0:n-1) = dt * a(0:n-1)
    end if
  end subroutine fft_zhu

  ! Real-to-complex helper used by the original planeFK time-domain conversion.
  subroutine fftr_zhu(data_in, n, dt, out)
    complex(dp), intent(in) :: data_in(0:)
    integer, intent(in) :: n
    real(dp), intent(in) :: dt
    complex(dp), intent(out) :: out(0:)
    integer :: n2, i, j
    real(dp) :: delw, wv
    complex(dp) :: isg, t, g, h
    complex(dp), allocatable :: work(:)

    allocate(work(0:size(data_in)-1))
    work = data_in
    out = (0.0_dp, 0.0_dp)
    n2 = n / 2
    delw = acos(-1.0_dp) / real(n, dp)
    isg = (0.0_dp, 1.0_dp)
    ! For the forward direction, first run the complex FFT and then fold the
    ! Hermitian terms into the packed real-spectrum layout.
    if (dt > 0.0_dp) then
      delw = -delw
      isg = (0.0_dp, -1.0_dp)
      out = work
      call fft_zhu(out, n, dt)
    end if
    work(0) = cmplx(real(work(0), dp) + aimag(work(0)), real(work(0), dp) - aimag(work(0)), dp)
    wv = delw
    do i = 1, n2 - 1
      j = n - i
      t = conjg(work(j))
      g = work(i) + t
      h = work(i) - t
      h = cmplx(cos(wv), sin(wv), dp) * h
      work(i) = 0.5_dp * (g + isg * h)
      work(j) = 0.5_dp * (conjg(g) + isg * conjg(h))
      wv = wv + delw
    end do
    work(n2) = conjg(work(n2))
    ! For the inverse direction, unpack first and then call the complex FFT.
    if (dt < 0.0_dp) then
      work(0) = 0.5_dp * work(0)
      out = work
      call fft_zhu(out, n, dt)
    end if
    deallocate(work)
  end subroutine fftr_zhu

  ! Evaluate the complex travel-time functional tau(p).
  function taup(ray_len, topp, bttm, vps, p, x) result(output)
    real(dp), intent(in) :: ray_len(:,:), vps(:,:), x
    integer, intent(in) :: topp, bttm
    complex(dp), intent(in) :: p
    complex(dp) :: output, pp
    integer :: i
    output = p * x
    pp = p * p
    do i = topp, bttm
      output = output + sqrt(vps(1,i) - pp) * ray_len(1,i) + sqrt(vps(2,i) - pp) * ray_len(2,i)
    end do
  end function taup

  ! Derivative of tau(p) with respect to ray parameter p.
  function dtdp(ray_len, topp, bttm, vps, p, x) result(output)
    real(dp), intent(in) :: ray_len(:,:), vps(:,:), x
    integer, intent(in) :: topp, bttm
    complex(dp), intent(in) :: p
    complex(dp) :: output, pp
    integer :: j
    pp = p * p
    output = (0.0_dp, 0.0_dp)
    do j = topp, bttm
      output = output - ray_len(1,j) / sqrt(vps(1,j) - pp)
    end do
    output = x + p * output
  end function dtdp

  ! Find the stationary ray parameter by bisection in the same way as the
  ! legacy implementations.
  function findp0(ray_len, topp, bttm, vps, x, p0_in) result(p0)
    real(dp), intent(in) :: ray_len(:,:), vps(:,:), x
    integer, intent(in) :: topp, bttm
    complex(dp), intent(in) :: p0_in
    complex(dp) :: p0, p1, p2, dtdp0
    p0 = p0_in
    p1 = cmplx(0.0_dp, aimag(p0_in), dp)
    do while (abs(p1 - p0) > float_tol)
      p2 = p0
      p0 = 0.5_dp * (p1 + p2)
      dtdp0 = dtdp(ray_len, topp, bttm, vps, p0, x)
      if (abs(dtdp0) < 1.0d-7 .or. abs(p0 - p1) <= float_tol .or. abs(p0 - p2) <= float_tol) return
      if (real(dtdp0, dp) > 0.0_dp) then
        p1 = p0
        p0 = p2
      end if
    end do
  end function findp0

  ! Compute direct and minimum travel times for a single receiver offset.
  ! This reproduces the small helper used by the MATLAB/Python versions to
  ! populate the junk.p / junk.s travel-time tables and trace headers.
  subroutine trav(thk0, vs0, x, sdep_in, info)
    real(dp), intent(in) :: thk0(:), vs0(:), x, sdep_in
    type(travel_info_t), intent(out) :: info
    integer :: nlay0, i, src_lay, num_lay, topp, bttm, k
    real(dp), allocatable :: h0(:), thk(:), vs(:), ray_len(:,:), vps(:,:)
    real(dp) :: aa, sdep
    complex(dp) :: pd, td, t0, p0, p, pc, t
    logical :: found_interface

    nlay0 = size(vs0)
    allocate(h0(nlay0))
    h0 = 0.0_dp
    do i = 2, nlay0
      h0(i) = sum(thk0(1:i-1))
    end do
    sdep = sdep_in
    found_interface = any(abs(h0 - sdep) < float_tol)
    ! As in the full solver, insert the source depth so the ray tracing uses a
    ! source located on an interface.
    if (.not. found_interface) then
      src_lay = 1
      do i = 1, nlay0
        if (h0(i) < sdep) src_lay = i
      end do
      num_lay = nlay0 + 1
      allocate(thk(num_lay), vs(num_lay))
      if (src_lay > 1) thk(1:src_lay-1) = thk0(1:src_lay-1)
      thk(src_lay) = sdep - h0(src_lay)
      thk(src_lay+1) = h0(src_lay+1) - sdep
      if (src_lay + 2 <= num_lay) thk(src_lay+2:num_lay) = thk0(src_lay+1:nlay0)
      vs(1:src_lay) = vs0(1:src_lay)
      vs(src_lay+1:num_lay) = vs0(src_lay:nlay0)
    else
      src_lay = 1
      sdep = 1.0d-10
      num_lay = nlay0 + 1
      allocate(thk(num_lay), vs(num_lay))
      thk(1) = sdep - h0(1)
      thk(2) = h0(2) - sdep
      if (num_lay > 2) thk(3:num_lay) = thk0(2:nlay0)
      vs(1) = vs0(1)
      vs(2:num_lay) = vs0(1:nlay0)
    end if

    allocate(ray_len(2, num_lay), vps(2, num_lay))
    ray_len = 0.0_dp
    vps(1,:) = 1.0_dp / (vs * vs)
    vps(2,:) = vs

    ! First compute the direct arrival through the source-side stack, then test
    ! successively deeper reflected paths and keep the smallest travel time.
    topp = 1
    bttm = src_lay
    aa = 1.0d20
    do k = topp, bttm
      ray_len(1,k) = thk(k)
      aa = min(aa, vps(1,k))
    end do
    pd = findp0(ray_len, topp, bttm, vps, x, cmplx(sqrt(aa), 1.0d-20, dp))
    td = taup(ray_len, topp, bttm, vps, pd, x)
    t0 = td
    p0 = pd
    do bttm = src_lay + 1, num_lay - 1
      ray_len(1,bttm) = 2.0_dp * thk(bttm)
      aa = min(aa, vps(1,bttm))
      p = findp0(ray_len, topp, bttm, vps, x, cmplx(sqrt(aa), 1.0d-20, dp))
      aa = min(aa, vps(1,bttm+1))
      pc = cmplx(sqrt(aa), 1.0d-20, dp)
      if (real(p,dp) > real(pc,dp)) p = pc
      t = taup(ray_len, topp, bttm, vps, p, x)
      if (real(t,dp) < real(t0,dp)) then
        t0 = t
        p0 = p
      end if
    end do
    info%t0 = real(t0, dp)
    info%td = real(td, dp)
    info%p0 = real(p0, dp)
    info%pd = real(pd, dp)
    deallocate(h0, thk, vs, ray_len, vps)
  end subroutine trav
  ! Emit a simple text travel-time table matching the reference layout.
  subroutine write_travel_table(path, xrec, table)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: xrec(:)
    type(travel_info_t), intent(in) :: table(:)
    integer :: unit_no, i
    open(newunit=unit_no, file=trim(path), status='replace', action='write')
    do i = 1, size(xrec)
      write(unit_no,'(F8.2,F8.2,F8.2,F8.4,F8.4)') xrec(i), table(i)%t0, table(i)%td, table(i)%p0, table(i)%pd
    end do
    close(unit_no)
  end subroutine write_travel_table

  subroutine write_spec_row(unit_no, source_type, k, u, approx)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: source_type
    complex(dp), intent(in) :: u(3,3), approx(3,3)
    real(dp), intent(in) :: k
    if (trim(source_type) == 'sf') then
      write(unit_no,'(7(1X,ES24.16E3))') k, real(u(1,1),dp), real(u(1,2),dp), &
        real(u(2,1),dp), real(u(2,2),dp), real(u(2,3),dp), real(approx(1,1),dp)
    else if (trim(source_type) == 'ex') then
      write(unit_no,'(4(1X,ES24.16E3))') k, real(u(1,1),dp), real(u(1,2),dp), real(approx(1,1),dp)
    else
      write(unit_no,'(10(1X,ES24.16E3))') k, real(u(1,1),dp), real(u(1,2),dp), &
        real(u(2,1),dp), real(u(2,2),dp), real(u(2,3),dp), real(u(3,1),dp), &
        real(u(3,2),dp), real(u(3,3),dp), real(approx(1,1),dp)
    end if
  end subroutine write_spec_row

  subroutine write_moving_summary_row(unit_no, omega, sigma, dsum_slice, g11_parts_slice)
    integer, intent(in) :: unit_no
    real(dp), intent(in) :: omega, sigma
    complex(dp), intent(in) :: dsum_slice(:), g11_parts_slice(:)
    write(unit_no,'(18(1X,ES24.16E3))') omega, sigma, &
      real(dsum_slice(1),dp), aimag(dsum_slice(1)), &
      real(dsum_slice(2),dp), aimag(dsum_slice(2)), &
      real(dsum_slice(4),dp), aimag(dsum_slice(4)), &
      real(dsum_slice(5),dp), aimag(dsum_slice(5)), &
      real(dsum_slice(6),dp), aimag(dsum_slice(6)), &
      real(g11_parts_slice(1),dp), aimag(g11_parts_slice(1)), &
      real(g11_parts_slice(2),dp), aimag(g11_parts_slice(2)), &
      real(g11_parts_slice(3),dp), aimag(g11_parts_slice(3))
  end subroutine write_moving_summary_row


  ! Number of waveform components written for each source family.
  integer function component_count(source_type)
    character(len=*), intent(in) :: source_type
    character(len=2) :: src
    src = lower_string(adjustl(source_type(1:min(2,len_trim(source_type)))))
    select case (src)
    case ('sf')
      component_count = 6
    case ('ex')
      component_count = 3
    case ('dc')
      component_count = 9
    case default
      call die('source_type must be sf, ex, or dc')
    end select
  end function component_count

  pure real(dp) function base_dk_step(source_depth, xmax, vmin, vmax, twin) result(step)
    real(dp), intent(in) :: source_depth, xmax, vmin, vmax, twin
    real(dp) :: xmax_eff, source_depth_eff, vmin_eff, vmax_eff, twin_eff, vave

    xmax_eff = max(xmax, 1.0e-6_dp)
    source_depth_eff = max(source_depth, 1.0e-12_dp)
    vmin_eff = max(vmin, 1.0e-6_dp)
    vmax_eff = max(vmax, vmin_eff)
    twin_eff = max(twin, 1.0e-6_dp)
    vave = 0.5_dp * (vmax_eff + vmin_eff)
    step = acos(-1.0_dp) / (vmax_eff * twin_eff + xmax_eff + vmax_eff / vave * sqrt(xmax_eff * xmax_eff + source_depth_eff * source_depth_eff) + 100.0_dp)
  end function base_dk_step

  pure real(dp) function selected_kmax(source_type, depth, omega, freq_index, vmin) result(kmax)
    character(len=*), intent(in) :: source_type
    real(dp), intent(in) :: depth, omega, vmin
    integer, intent(in) :: freq_index
    real(dp) :: pmin, kcap, base

    if (len_trim(source_type) < 0 .or. freq_index < 0) then
      kmax = 0.0_dp
      return
    end if
    pmin = abs(omega / max(vmin, 1.0e-12_dp))
    kcap = pmin + 10.0_dp
    base = max(pmin + 1.0_dp, min(sqrt((6.0_dp / max(depth, 1.0e-12_dp)) ** 2 + pmin ** 2), kcap))
    kmax = 1.1_dp * base
  end function selected_kmax

  pure real(dp) function sf_split_k(params, xmax) result(ksplit)
    type(parameters_t), intent(in) :: params
    real(dp), intent(in) :: xmax
    real(dp) :: xmax_eff
    xmax_eff = max(xmax, 1.0e-6_dp)
    ksplit = params%sf_lowk_periods * acos(-1.0_dp) / xmax_eff
  end function sf_split_k

  pure logical function homogeneous_halfspace_model(vp, vs, rho) result(is_homogeneous)
    real(dp), intent(in) :: vp(:), vs(:), rho(:)

    is_homogeneous = maxval(abs(vp - vp(1))) <= 1.0e-10_dp .and. &
      maxval(abs(vs - vs(1))) <= 1.0e-10_dp .and. &
      maxval(abs(rho - rho(1))) <= 1.0e-10_dp
  end function homogeneous_halfspace_model

  subroutine transformed_source_columns_component(alpha_hat, beta_hat, vp, vs, source_dir, recv_comp, col_p, col_sv, col_sh)
    complex(dp), intent(in) :: alpha_hat, beta_hat
    real(dp), intent(in) :: vp, vs
    integer, intent(in) :: source_dir, recv_comp
    complex(dp), intent(out) :: col_p, col_sv, col_sh
    complex(dp) :: eta, zeta, gamma, ab2

    eta = sqrt(1.0_dp / (vp * vp) + alpha_hat * alpha_hat + beta_hat * beta_hat)
    zeta = sqrt(1.0_dp / (vs * vs) + alpha_hat * alpha_hat + beta_hat * beta_hat)
    gamma = 1.0_dp / (vs * vs) + 2.0_dp * (alpha_hat * alpha_hat + beta_hat * beta_hat)
    ab2 = alpha_hat * alpha_hat + beta_hat * beta_hat

    if (abs(ab2) <= float_tol) then
      col_p = (0.0_dp, 0.0_dp)
      col_sv = (0.0_dp, 0.0_dp)
      col_sh = (0.0_dp, 0.0_dp)
      return
    end if

    select case (source_dir)
    case (1)
      select case (recv_comp)
      case (1)
        col_p = 2.0_dp * alpha_hat * alpha_hat * zeta
        col_sv = -(alpha_hat * alpha_hat * zeta * gamma / ab2)
        col_sh = -(beta_hat * beta_hat / (ab2 * zeta))
      case (2)
        col_p = 2.0_dp * alpha_hat * beta_hat * zeta
        col_sv = -(alpha_hat * beta_hat * zeta * gamma / ab2)
        col_sh = alpha_hat * beta_hat / (ab2 * zeta)
      case (3)
        col_p = -cmplx(0.0_dp, 2.0_dp, dp) * alpha_hat * eta * zeta
        col_sv = cmplx(0.0_dp, 1.0_dp, dp) * alpha_hat * gamma
        col_sh = (0.0_dp, 0.0_dp)
      case default
        call die('recv_comp must be 1, 2, or 3 in transformed_source_columns_component()')
      end select
    case (2)
      select case (recv_comp)
      case (1)
        col_p = 2.0_dp * alpha_hat * beta_hat * zeta
        col_sv = -(alpha_hat * beta_hat * zeta * gamma / ab2)
        col_sh = alpha_hat * beta_hat / (ab2 * zeta)
      case (2)
        col_p = 2.0_dp * beta_hat * beta_hat * zeta
        col_sv = -(beta_hat * beta_hat * zeta * gamma / ab2)
        col_sh = -(alpha_hat * alpha_hat / (ab2 * zeta))
      case (3)
        col_p = -cmplx(0.0_dp, 2.0_dp, dp) * beta_hat * eta * zeta
        col_sv = cmplx(0.0_dp, 1.0_dp, dp) * beta_hat * gamma
        col_sh = (0.0_dp, 0.0_dp)
      case default
        call die('recv_comp must be 1, 2, or 3 in transformed_source_columns_component()')
      end select
    case (3)
      select case (recv_comp)
      case (1)
        col_p = -cmplx(0.0_dp, 1.0_dp, dp) * alpha_hat * (alpha_hat * alpha_hat + beta_hat * beta_hat + zeta * zeta)
        col_sv = cmplx(0.0_dp, 2.0_dp, dp) * alpha_hat * eta * zeta
        col_sh = (0.0_dp, 0.0_dp)
      case (2)
        col_p = -cmplx(0.0_dp, 1.0_dp, dp) * beta_hat * (alpha_hat * alpha_hat + beta_hat * beta_hat + zeta * zeta)
        col_sv = cmplx(0.0_dp, 2.0_dp, dp) * beta_hat * eta * zeta
        col_sh = (0.0_dp, 0.0_dp)
      case (3)
        col_p = -eta * (alpha_hat * alpha_hat + beta_hat * beta_hat + zeta * zeta)
        col_sv = 2.0_dp * eta * (alpha_hat * alpha_hat + beta_hat * beta_hat)
        col_sh = (0.0_dp, 0.0_dp)
      case default
        call die('recv_comp must be 1, 2, or 3 in transformed_source_columns_component()')
      end select
    case default
      call die('source_dir must be 1, 2, or 3 in transformed_source_columns_component()')
    end select
  end subroutine transformed_source_columns_component

  subroutine homogeneous_stationary_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth, value_p, value_sv, value_sh)
    complex(dp), intent(in) :: s_laplace
    real(dp), intent(in) :: kx, ky, vp, vs, mu, recv_depth
    integer, intent(in) :: source_dir, recv_comp
    complex(dp), intent(out) :: value_p, value_sv, value_sh
    complex(dp) :: alpha_hat, beta_hat, eta, zeta, gamma, rayleigh
    complex(dp) :: col_p, col_sv, col_sh, phase_p, phase_s, scale

    alpha_hat = kx / s_laplace
    beta_hat = -ky / s_laplace
    eta = sqrt(1.0_dp / (vp * vp) + alpha_hat * alpha_hat + beta_hat * beta_hat)
    zeta = sqrt(1.0_dp / (vs * vs) + alpha_hat * alpha_hat + beta_hat * beta_hat)
    gamma = 1.0_dp / (vs * vs) + 2.0_dp * (alpha_hat * alpha_hat + beta_hat * beta_hat)
    rayleigh = gamma * gamma - 4.0_dp * eta * zeta * (alpha_hat * alpha_hat + beta_hat * beta_hat)

    call transformed_source_columns_component(alpha_hat, beta_hat, vp, vs, source_dir, recv_comp, col_p, col_sv, col_sh)
    if (abs(rayleigh) <= float_tol) then
      value_p = (0.0_dp, 0.0_dp)
      value_sv = (0.0_dp, 0.0_dp)
      value_sh = (0.0_dp, 0.0_dp)
      return
    end if

    phase_p = exp(-s_laplace * eta * recv_depth)
    phase_s = exp(-s_laplace * zeta * recv_depth)
    scale = 1.0_dp / ((4.0_dp * acos(-1.0_dp) * acos(-1.0_dp) * mu) * (s_laplace * s_laplace))
    value_p = (col_p / rayleigh) * phase_p * scale
    value_sv = (col_sv / rayleigh) * phase_s * scale
    value_sh = col_sh * phase_s * scale
  end subroutine homogeneous_stationary_unreduced_kernel_parts

  complex(dp) function homogeneous_stationary_unreduced_kernel(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth) result(value)
    complex(dp), intent(in) :: s_laplace
    real(dp), intent(in) :: kx, ky, vp, vs, mu, recv_depth
    integer, intent(in) :: source_dir, recv_comp
    complex(dp) :: value_p, value_sv, value_sh

    call homogeneous_stationary_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth, value_p, value_sv, value_sh)
    value = value_p + value_sv + value_sh
  end function homogeneous_stationary_unreduced_kernel

  subroutine homogeneous_moving_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth, c_source, value_p, value_sv, value_sh)
    complex(dp), intent(in) :: s_laplace
    real(dp), intent(in) :: kx, ky, vp, vs, mu, recv_depth, c_source
    integer, intent(in) :: source_dir, recv_comp
    complex(dp), intent(out) :: value_p, value_sv, value_sh
    complex(dp) :: stationary_p, stationary_sv, stationary_sh, moving_factor

    call homogeneous_stationary_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth, stationary_p, stationary_sv, stationary_sh)
    moving_factor = -(s_laplace * c_source) / (s_laplace + cmplx(0.0_dp, 1.0_dp, dp) * c_source * kx)
    value_p = conjg(moving_factor * stationary_p)
    value_sv = conjg(moving_factor * stationary_sv)
    value_sh = conjg(moving_factor * stationary_sh)
  end subroutine homogeneous_moving_unreduced_kernel_parts

  complex(dp) function homogeneous_moving_unreduced_kernel(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth, c_source) result(value)
    complex(dp), intent(in) :: s_laplace
    real(dp), intent(in) :: kx, ky, vp, vs, mu, recv_depth, c_source
    integer, intent(in) :: source_dir, recv_comp
    complex(dp) :: value_p, value_sv, value_sh

    call homogeneous_moving_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, mu, source_dir, recv_comp, recv_depth, c_source, value_p, value_sv, value_sh)
    value = value_p + value_sv + value_sh
  end function homogeneous_moving_unreduced_kernel

  subroutine accumulate_moving_homogeneous_prototype(dsum_slice, g11_parts_slice, params, omega, sigma, receiver_offset, vp, vs, rho)
    complex(dp), intent(inout) :: dsum_slice(:)
    complex(dp), intent(inout) :: g11_parts_slice(:)
    type(parameters_t), intent(in) :: params
    real(dp), intent(in) :: omega, sigma, receiver_offset, vp, vs, rho
    real(dp) :: c_source, ky_max, dky, ky, weight, kx
    complex(dp) :: s_laplace, phase_x, g33, g13, g31, g11, g21, g22, radial_scale
    complex(dp) :: g11_p, g11_sv, g11_sh, g21_p, g21_sv, g21_sh

    c_source = vs
    if (c_source <= float_tol) call die('Moving homogeneous prototype requires positive source speed')

    s_laplace = cmplx(sigma, -omega, dp)
    kx = omega / c_source
    ky_max = max(20.0_dp * base_dk_step(max(params%zsrc, 1.0e-6_dp), receiver_offset, vs, vp, real(params%nfft - 1, dp) * params%dt), &
      2.0_dp * abs(kx) + 4.0_dp)
    dky = max(params%sf_dk_refine_factor, 1.0e-6_dp) * base_dk_step(max(params%zsrc, 1.0e-6_dp), receiver_offset, vs, vp, real(params%nfft - 1, dp) * params%dt)
    weight = dky / ((2.0_dp * acos(-1.0_dp)) ** 2 * abs(c_source))
    phase_x = exp(cmplx(0.0_dp, 1.0_dp, dp) * kx * receiver_offset)

    ky = -ky_max + 0.5_dp * dky
    do while (ky <= ky_max + float_tol)
      g33 = homogeneous_moving_unreduced_kernel(s_laplace, kx, ky, vp, vs, rho * vs * vs, 3, 3, params%zsrc, c_source)
      g13 = homogeneous_moving_unreduced_kernel(s_laplace, kx, ky, vp, vs, rho * vs * vs, 3, 1, params%zsrc, c_source)
      g31 = homogeneous_moving_unreduced_kernel(s_laplace, kx, ky, vp, vs, rho * vs * vs, 1, 3, params%zsrc, c_source)
      call homogeneous_moving_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, rho * vs * vs, 1, 1, params%zsrc, c_source, g11_p, g11_sv, g11_sh)
      call homogeneous_moving_unreduced_kernel_parts(s_laplace, kx, ky, vp, vs, rho * vs * vs, 1, 2, params%zsrc, c_source, g21_p, g21_sv, g21_sh)
      radial_scale = cmplx(kx, 0.0_dp, dp) / sqrt(cmplx(kx * kx + ky * ky, 0.0_dp, dp))
      g11 = radial_scale * (g11_p + g11_sv + g11_sh) - cmplx(ky, 0.0_dp, dp) * (g21_p + g21_sv + g21_sh) / sqrt(cmplx(kx * kx + ky * ky, 0.0_dp, dp))
      g11_p = radial_scale * g11_p - cmplx(ky, 0.0_dp, dp) * g21_p / sqrt(cmplx(kx * kx + ky * ky, 0.0_dp, dp))
      g11_sv = radial_scale * g11_sv - cmplx(ky, 0.0_dp, dp) * g21_sv / sqrt(cmplx(kx * kx + ky * ky, 0.0_dp, dp))
      g11_sh = radial_scale * g11_sh - cmplx(ky, 0.0_dp, dp) * g21_sh / sqrt(cmplx(kx * kx + ky * ky, 0.0_dp, dp))
      g22 = homogeneous_moving_unreduced_kernel(s_laplace, kx, ky, vp, vs, rho * vs * vs, 2, 2, params%zsrc, c_source)

      dsum_slice(1) = dsum_slice(1) + weight * g33 * phase_x
      dsum_slice(2) = dsum_slice(2) - weight * g13 * phase_x
      dsum_slice(4) = dsum_slice(4) - weight * g31 * phase_x
      dsum_slice(5) = dsum_slice(5) + weight * g11 * phase_x
      g11_parts_slice(1) = g11_parts_slice(1) + weight * g11_p * phase_x
      g11_parts_slice(2) = g11_parts_slice(2) + weight * g11_sv * phase_x
      g11_parts_slice(3) = g11_parts_slice(3) + weight * g11_sh * phase_x
      dsum_slice(6) = dsum_slice(6) - weight * g22 * phase_x
      ky = ky + dky
    end do
  end subroutine accumulate_moving_homogeneous_prototype

  subroutine fixeds_scaled_component_parts(s_laplace, alpha_hat, beta_hat, receiver_offset, recv_depth, vp, vs, mu, c_source, source_dir, recv_comp, value_p, value_sv, value_sh)
    complex(dp), intent(in) :: s_laplace, alpha_hat, beta_hat
    real(dp), intent(in) :: receiver_offset, recv_depth, vp, vs, mu, c_source
    integer, intent(in) :: source_dir, recv_comp
    complex(dp), intent(out) :: value_p, value_sv, value_sh
    complex(dp) :: eta, zeta, gamma, rayleigh, move_denom
    complex(dp) :: col_p, col_sv, col_sh, phase_p, phase_s, scale, x_phase

    eta = sqrt(1.0_dp / (vp * vp) + alpha_hat * alpha_hat + beta_hat * beta_hat)
    zeta = sqrt(1.0_dp / (vs * vs) + alpha_hat * alpha_hat + beta_hat * beta_hat)
    gamma = 1.0_dp / (vs * vs) + 2.0_dp * (alpha_hat * alpha_hat + beta_hat * beta_hat)
    rayleigh = gamma * gamma - 4.0_dp * eta * zeta * (alpha_hat * alpha_hat + beta_hat * beta_hat)
    move_denom = cmplx(0.0_dp, 1.0_dp, dp) * alpha_hat - 1.0_dp / c_source

    call transformed_source_columns_component(alpha_hat, beta_hat, vp, vs, source_dir, recv_comp, col_p, col_sv, col_sh)
    if (abs(rayleigh) <= float_tol .or. abs(move_denom) <= float_tol) then
      value_p = (0.0_dp, 0.0_dp)
      value_sv = (0.0_dp, 0.0_dp)
      value_sh = (0.0_dp, 0.0_dp)
      return
    end if

    x_phase = cmplx(0.0_dp, 1.0_dp, dp) * alpha_hat * receiver_offset
    phase_p = exp(-s_laplace * (eta * recv_depth + x_phase))
    phase_s = exp(-s_laplace * (zeta * recv_depth + x_phase))
    scale = 1.0_dp / (4.0_dp * acos(-1.0_dp) * acos(-1.0_dp) * mu)
    value_p = (col_p / (rayleigh * move_denom)) * phase_p * scale
    value_sv = (col_sv / (rayleigh * move_denom)) * phase_s * scale
    value_sh = (col_sh / move_denom) * phase_s * scale
  end subroutine fixeds_scaled_component_parts

  subroutine accumulate_fixeds_moving_diagnostic(dsum_slice, g11_parts_slice, sigma, omega, receiver_offset, recv_depth, alpha_max, beta_max, d_alpha_in, d_beta_in, vp, vs, rho)
    complex(dp), intent(inout) :: dsum_slice(:)
    complex(dp), intent(inout) :: g11_parts_slice(:)
    real(dp), intent(in) :: sigma, omega, receiver_offset, recv_depth
    real(dp), intent(in) :: alpha_max, beta_max, d_alpha_in, d_beta_in, vp, vs, rho
    integer :: ia, ib, nalpha, nbeta
    real(dp) :: alpha, beta, d_alpha, d_beta, wa, wb, c_source, mu
    complex(dp) :: s_laplace, g33_p, g33_sv, g33_sh, g13_p, g13_sv, g13_sh
    complex(dp) :: g31_p, g31_sv, g31_sh, g22_p, g22_sv, g22_sh
    complex(dp) :: g11_p1, g11_sv1, g11_sh1, g11_p2, g11_sv2, g11_sh2
    complex(dp) :: radial_scale, tangential_scale

    c_source = vs
    mu = rho * vs * vs
    if (c_source <= float_tol) call die('Fixed-s moving diagnostic requires positive source speed')
    if (alpha_max <= float_tol .or. beta_max <= float_tol) call die('Fixed-s moving diagnostic requires positive alpha/beta bounds')

    nalpha = max(int((2.0_dp * alpha_max) / max(d_alpha_in, 1.0e-6_dp) + 0.5_dp) + 1, 3)
    nbeta = max(int((2.0_dp * beta_max) / max(d_beta_in, 1.0e-6_dp) + 0.5_dp) + 1, 3)
    d_alpha = 2.0_dp * alpha_max / real(nalpha - 1, dp)
    d_beta = 2.0_dp * beta_max / real(nbeta - 1, dp)
    s_laplace = cmplx(sigma, -omega, dp)

    do ib = 1, nbeta
      beta = -beta_max + real(ib - 1, dp) * d_beta
      wb = merge(0.5_dp, 1.0_dp, ib == 1 .or. ib == nbeta)
      do ia = 1, nalpha
        alpha = -alpha_max + real(ia - 1, dp) * d_alpha
        wa = merge(0.5_dp, 1.0_dp, ia == 1 .or. ia == nalpha)

        call fixeds_scaled_component_parts(s_laplace, cmplx(alpha, 0.0_dp, dp), cmplx(beta, 0.0_dp, dp), receiver_offset, recv_depth, vp, vs, mu, c_source, 3, 3, g33_p, g33_sv, g33_sh)
        call fixeds_scaled_component_parts(s_laplace, cmplx(alpha, 0.0_dp, dp), cmplx(beta, 0.0_dp, dp), receiver_offset, recv_depth, vp, vs, mu, c_source, 3, 1, g13_p, g13_sv, g13_sh)
        call fixeds_scaled_component_parts(s_laplace, cmplx(alpha, 0.0_dp, dp), cmplx(beta, 0.0_dp, dp), receiver_offset, recv_depth, vp, vs, mu, c_source, 1, 3, g31_p, g31_sv, g31_sh)
        call fixeds_scaled_component_parts(s_laplace, cmplx(alpha, 0.0_dp, dp), cmplx(beta, 0.0_dp, dp), receiver_offset, recv_depth, vp, vs, mu, c_source, 2, 2, g22_p, g22_sv, g22_sh)
        call fixeds_scaled_component_parts(s_laplace, cmplx(alpha, 0.0_dp, dp), cmplx(beta, 0.0_dp, dp), receiver_offset, recv_depth, vp, vs, mu, c_source, 1, 1, g11_p1, g11_sv1, g11_sh1)
        call fixeds_scaled_component_parts(s_laplace, cmplx(alpha, 0.0_dp, dp), cmplx(beta, 0.0_dp, dp), receiver_offset, recv_depth, vp, vs, mu, c_source, 1, 2, g11_p2, g11_sv2, g11_sh2)

        radial_scale = (0.0_dp, 0.0_dp)
        tangential_scale = (0.0_dp, 0.0_dp)
        if (alpha * alpha + beta * beta > float_tol) then
          radial_scale = cmplx(alpha / sqrt(alpha * alpha + beta * beta), 0.0_dp, dp)
          tangential_scale = cmplx(beta / sqrt(alpha * alpha + beta * beta), 0.0_dp, dp)
        end if

        dsum_slice(1) = dsum_slice(1) + wa * wb * d_alpha * d_beta * (g33_p + g33_sv + g33_sh)
        dsum_slice(2) = dsum_slice(2) - wa * wb * d_alpha * d_beta * (g13_p + g13_sv + g13_sh)
        dsum_slice(4) = dsum_slice(4) - wa * wb * d_alpha * d_beta * (g31_p + g31_sv + g31_sh)
        dsum_slice(6) = dsum_slice(6) - wa * wb * d_alpha * d_beta * (g22_p + g22_sv + g22_sh)

        g11_parts_slice(1) = g11_parts_slice(1) + wa * wb * d_alpha * d_beta * (radial_scale * g11_p1 + tangential_scale * g11_p2)
        g11_parts_slice(2) = g11_parts_slice(2) + wa * wb * d_alpha * d_beta * (radial_scale * g11_sv1 + tangential_scale * g11_sv2)
        g11_parts_slice(3) = g11_parts_slice(3) + wa * wb * d_alpha * d_beta * (radial_scale * g11_sh1 + tangential_scale * g11_sh2)
      end do
    end do

    dsum_slice(5) = g11_parts_slice(1) + g11_parts_slice(2) + g11_parts_slice(3)
  end subroutine accumulate_fixeds_moving_diagnostic

  ! Solve one source/depth case end-to-end and write the resulting waveforms.
  ! The implementation mirrors all/solver.py closely so comparisons stay
  ! meaningful across languages.
  subroutine solve_depth(source_type, depth, parameters_file, model_file, output_root, receiver_offset, moving_homogeneous_prototype, moving_homogeneous_fixeds_diagnostic, spec_dump)
    character(len=*), intent(in) :: source_type, parameters_file, model_file, output_root
    real(dp), intent(in) :: depth
    real(dp), intent(in) :: receiver_offset
    logical, intent(in) :: moving_homogeneous_prototype
    logical, intent(in) :: moving_homogeneous_fixeds_diagnostic
    type(spec_dump_config_t), intent(in), optional :: spec_dump
    type(parameters_t) :: params
    real(dp), allocatable :: thick(:), vs(:), vp(:), rho(:), qs(:), qp(:)
    real(dp), allocatable :: thicki(:), vpi(:), vsi(:), rhoi(:), qpi(:), qsi(:)
    real(dp), allocatable :: xrec(:), t0(:), tp(:), mui(:)
    type(travel_info_t), allocatable :: p_travel(:), s_travel(:)
    complex(dp), allocatable :: alpha_static(:), beta_static(:), dsum(:,:,:), dsum_g11_parts(:,:)
    complex(dp) :: s(3,6), u0(3,3), u1(3,3)
    complex(dp), allocatable :: data(:), t0data(:)
    real(sp), allocatable :: tdata(:), tout_sp(:)
    integer :: src, nfft2, nfft_out, nfft3, wc1, wc2, j, il, n_components, nlay
    integer :: spec_unit
    real(dp) :: dw, sigma, wc, taper, pmin, pmax, dk_base, dk_fine, inv_twopi
    real(dp) :: dt_out, zfac, dfac
    character(len=:), allocatable :: output_dir
    logical :: dump_spec

    dump_spec = .false.
    if (present(spec_dump)) then
      dump_spec = spec_dump%enabled
    end if
    call load_parameters(parameters_file, depth, params)
    call read_model(model_file, params%md_type, thick, vs, vp, rho, qs, qp)
    call insert_source_layer(thick, vp, vs, rho, qp, qs, params%zsrc, thicki, vpi, vsi, rhoi, qpi, qsi, src)

    if (dump_spec) then
      if (.not. allocated(spec_dump%output_file)) call die('--dump-spec requires an output path')
      call ensure_dir(dirname(spec_dump%output_file))
      open(newunit=spec_unit, file=trim(spec_dump%output_file), status='replace', action='write')
    end if

    if (moving_homogeneous_fixeds_diagnostic) then
      if (.not. dump_spec) call die('Fixed-s moving diagnostic requires --dump-spec')
      if (trim(source_type) /= 'sf') call die('Fixed-s moving diagnostic currently supports only source_type=sf')
      if (.not. homogeneous_halfspace_model(vpi, vsi, rhoi)) call die('Fixed-s moving diagnostic currently supports only a homogeneous half-space')
      if (abs(params%zsrc) > float_tol .or. abs(depth) > float_tol) call die('Fixed-s moving diagnostic currently supports only zsrc=0 and depth=0')
      n_components = component_count(source_type)
      allocate(dsum(1, n_components, 1), dsum_g11_parts(3, 1))
      dsum = (0.0_dp, 0.0_dp)
      dsum_g11_parts = (0.0_dp, 0.0_dp)
      dw = 2.0_dp * acos(-1.0_dp) / (real(params%nfft, dp) * params%dt)
      sigma = params%sigma * dw / (2.0_dp * acos(-1.0_dp))
      call accumulate_fixeds_moving_diagnostic( &
        dsum(1,1:n_components,1), dsum_g11_parts(1:3,1), sigma, real(spec_dump%frequency_index - 1, dp) * dw, &
        receiver_offset, params%zsrc, spec_dump%kmax, spec_dump%kmax, &
        merge(spec_dump%dk, 0.05_dp, spec_dump%dk > 0.0_dp), merge(spec_dump%dk, 0.05_dp, spec_dump%dk > 0.0_dp), &
        vpi(1), vsi(1), rhoi(1))
      call write_moving_summary_row(spec_unit, real(spec_dump%frequency_index - 1, dp) * dw, sigma, dsum(1,1:n_components,1), dsum_g11_parts(1:3,1))
      close(spec_unit)
      return
    end if

    ! The standalone setup uses one receiver offset, with the historical
    ! default kept at 100 km unless overridden by the CLI wrapper.
    allocate(xrec(1), p_travel(1), s_travel(1))
    xrec(1) = receiver_offset
    call trav(thick, vp, xrec(1), params%zsrc, p_travel(1))
    call trav(thick, vs, xrec(1), params%zsrc, s_travel(1))
    allocate(t0(1), tp(1))
    t0(1) = p_travel(1)%t0 - params%tb * params%dt
    tp(1) = p_travel(1)%t0

    ! Keep output naming identical to the Python and historical directories.
    output_dir = join_path(output_root, 'planeFK_' // trim(format_depth(depth)))
    call ensure_dir(output_dir)
    call write_travel_table(join_path(output_dir, 'junk.p'), xrec, p_travel)
    call write_travel_table(join_path(output_dir, 'junk.s'), xrec, s_travel)

    ! Frequency-grid, taper, and slowness-window setup.
    nfft2 = params%nfft / 2
    dw = 2.0_dp * acos(-1.0_dp) / (real(params%nfft, dp) * params%dt)
    sigma = params%sigma * dw / (2.0_dp * acos(-1.0_dp))
    wc1 = floor(params%f1 * params%nfft * params%dt) + 1
    wc2 = floor(params%f2 * params%nfft * params%dt) + 1
    wc = max(1.0_dp, real(nfft2, dp) * (1.0_dp - params%taper))
    taper = acos(-1.0_dp) / (real(nfft2, dp) - wc + 1.0_dp)
    wc2 = min(wc2, int(wc))
    wc1 = min(wc1, wc2)
    pmin = params%pmin / vsi(src)
    pmax = params%pmax / vsi(src)
    allocate(mui(size(vsi)), alpha_static(size(vpi)), beta_static(size(vsi)))
    mui = rhoi * vsi * vsi
    alpha_static = cmplx(vpi, 0.0_dp, dp)
    beta_static = cmplx(vsi, 0.0_dp, dp)
    ! Sampling is controlled by the source-receiver geometry and the run time window,
    ! while the close-depth asymptotics are handled analytically by the SAM subtraction.
    ! For single-force sources, refine the first few Bessel periods because the
    ! corrected low-k kernel can still oscillate rapidly near the origin.
    dk_base = base_dk_step(depth, maxval(xrec), minval(vsi), maxval(vpi), real(params%nfft - 1, dp) * params%dt)
    if (trim(source_type) == 'sf') then
      dk_fine = max(params%sf_dk_refine_factor, 1.0e-6_dp) * dk_base
    else
      dk_fine = dk_base
    end if
    inv_twopi = 1.0_dp / (2.0_dp * acos(-1.0_dp))
    ! Precompute the source tensor and the asymptotic correction terms that
    ! remove the singular contribution from the numerical wavenumber integral.
    call source_tensor(vpi(src), vsi(src), rhoi(src), source_type, s)
    n_components = component_count(source_type)
    allocate(dsum(1, n_components, nfft2))
    dsum = (0.0_dp, 0.0_dp)
    if (moving_homogeneous_prototype) then
      allocate(dsum_g11_parts(3, nfft2))
      dsum_g11_parts = (0.0_dp, 0.0_dp)
    end if
    call st_kernel(thicki, alpha_static, beta_static, mui, size(vsi), s, src, depth > float_tol, .false., u0)
    if (depth > float_tol) then
      call st_kernel(thicki, alpha_static, beta_static, mui, size(vsi), s, src, .false., .true., u1)
    end if

    nlay = size(vsi)
    ! Loop over positive angular frequencies and accumulate the wavenumber
    ! integral for each waveform component.
!$omp parallel do default(shared) private(j) schedule(dynamic,1)
    do j = wc1, nfft2
      block
        integer :: i, iseg
        real(dp) :: omega, k_start, kmax, k_split, sample_k, sample_weight, z, r, filter_value, spec_dk
        real(dp) :: i00, i10, in11, i01, i11, i20, i21, i02, i12, i22
        real(dp) :: aj0, aj1, aj2, spec_k
        real(dp) :: segment_start(2), segment_end(2), segment_dk(2)
        complex(dp) :: w, nf, nf_cor
        complex(dp) :: alpha_local(size(vpi)), beta_local(size(vsi))
        real(dp) :: mui_local(size(vsi))
        complex(dp) :: u(3,3), approx(3,3)
        logical :: use_stationary_reduction

        omega = real(j - 1, dp) * dw
        w = cmplx(omega, -sigma, dp)
        use_stationary_reduction = .not. moving_homogeneous_prototype
        do i = 1, nlay
          alpha_local(i) = vpi(i) * (1.0_dp + (log(w / (2.0_dp * acos(-1.0_dp))) / acos(-1.0_dp) + cmplx(0.0_dp, 0.5_dp, dp)) / qpi(i))
          beta_local(i) = vsi(i) * (1.0_dp + (log(w / (2.0_dp * acos(-1.0_dp))) / acos(-1.0_dp) + cmplx(0.0_dp, 0.5_dp, dp)) / qsi(i))
          mui_local(i) = rhoi(i) * vsi(i) * vsi(i)
        end do
        k_start = omega * pmin
        kmax = selected_kmax(trim(source_type), depth, omega, j, minval(vsi))
        if (kmax > k_start) then
          if (trim(source_type) == 'sf') then
            k_split = min(sf_split_k(params, xrec(1)), kmax)
            segment_start(1) = k_start
            segment_end(1) = k_split
            segment_dk(1) = dk_fine
            segment_start(2) = k_split
            segment_end(2) = kmax
            segment_dk(2) = dk_base
          else
            segment_start(1) = k_start
            segment_end(1) = kmax
            segment_dk(1) = dk_base
            segment_start(2) = kmax
            segment_end(2) = k_start
            segment_dk(2) = dk_base
          end if

          do iseg = 1, 2
            if (segment_end(iseg) <= segment_start(iseg) + float_tol) cycle
            sample_k = segment_start(iseg) + 0.5_dp * segment_dk(iseg)
            do while (sample_k <= segment_end(iseg) + float_tol)
              if (use_stationary_reduction) then
                call kernel(thicki, alpha_local, beta_local, mui_local, nlay, sample_k, w, s, src, trim(source_type) /= 'sf', u)
                call compute_bessel(sample_k * xrec(1), aj0, aj1, aj2)
                if (trim(source_type) == 'sf') then
                  if (depth <= float_tol) then
                    approx = u0
                  else
                    approx = exp(-sample_k * params%zsrc) * (u0 * sample_k + u1)
                  end if
                else
                  if (depth <= float_tol) then
                    approx = u0 * sample_k
                  else
                    approx = exp(-sample_k * params%zsrc) * (u0 * sample_k * sample_k + u1 * sample_k)
                  end if
                end if
                sample_weight = segment_dk(iseg) * inv_twopi
                dsum(1,1,j) = dsum(1,1,j) + sample_weight * (u(1,1) - approx(1,1)) * aj0
                dsum(1,2,j) = dsum(1,2,j) - sample_weight * (u(1,2) - approx(1,2)) * aj1
                dsum(1,3,j) = dsum(1,3,j) - sample_weight * (u(1,3) - approx(1,3)) * aj1
                if (trim(source_type) /= 'ex') then
                  z = sample_k * xrec(1)
                  nf = (u(2,2) + u(2,3) - approx(2,2) - approx(2,3)) * aj1 / z
                  dsum(1,4,j) = dsum(1,4,j) + sample_weight * (u(2,1) - approx(2,1)) * aj1
                  dsum(1,5,j) = dsum(1,5,j) + sample_weight * ((u(2,2) - approx(2,2)) * aj0 - nf)
                  dsum(1,6,j) = dsum(1,6,j) + sample_weight * ((u(2,3) - approx(2,3)) * aj0 - nf)
                  if (trim(source_type) == 'dc') then
                    nf = 2.0_dp * (u(3,2) + u(3,3) - approx(3,2) - approx(3,3)) * aj2 / z
                    dsum(1,7,j) = dsum(1,7,j) + sample_weight * (u(3,1) - approx(3,1)) * aj2
                    dsum(1,8,j) = dsum(1,8,j) + sample_weight * ((u(3,2) - approx(3,2)) * aj1 - nf)
                    dsum(1,9,j) = dsum(1,9,j) + sample_weight * ((u(3,3) - approx(3,3)) * aj1 - nf)
                  end if
                end if
              else
                if (trim(source_type) /= 'sf') then
                  call die('Moving homogeneous prototype currently supports only source_type=sf')
                end if
                if (.not. homogeneous_halfspace_model(vpi, vsi, rhoi)) then
                  call die('Moving homogeneous prototype currently supports only a homogeneous half-space')
                end if
                if (abs(params%zsrc) > float_tol) then
                  call die('Moving homogeneous prototype currently supports only a surface source (zsrc=0)')
                end if
                if (abs(depth) > float_tol) then
                  call die('Moving homogeneous prototype currently supports only depth=0')
                end if
                call accumulate_moving_homogeneous_prototype(dsum(1,1:n_components,j), dsum_g11_parts(1:3,j), params, omega, sigma, xrec(1), vpi(1), vsi(1), rhoi(1))
                exit
              end if
              sample_k = sample_k + segment_dk(iseg)
            end do
          end do
        end if

        if (dump_spec .and. present(spec_dump)) then
          if (j == spec_dump%frequency_index) then
            if (moving_homogeneous_prototype) then
              call write_moving_summary_row(spec_unit, omega, sigma, dsum(1,1:n_components,j), dsum_g11_parts(1:3,j))
            else
              spec_dk = merge(spec_dump%dk, dk_fine, spec_dump%dk > 0.0_dp)
              spec_k = k_start + 0.5_dp * spec_dk
              do while (spec_k <= spec_dump%kmax + float_tol)
                call kernel(thicki, alpha_local, beta_local, mui_local, nlay, spec_k, w, s, src, trim(source_type) /= 'sf', u)
                if (trim(source_type) == 'sf') then
                  if (depth <= float_tol) then
                    approx = u0
                  else
                    approx = exp(-spec_k * params%zsrc) * (u0 * spec_k + u1)
                  end if
                else
                  if (depth <= float_tol) then
                    approx = u0 * spec_k
                  else
                    approx = exp(-spec_k * params%zsrc) * (u0 * spec_k * spec_k + u1 * spec_k)
                  end if
                end if
                call write_spec_row(spec_unit, source_type, spec_k, u, approx)
                spec_k = spec_k + spec_dk
              end do
            end if
          end if
        end if

        if (.not. moving_homogeneous_prototype) then
        if (depth <= float_tol) then
          if (trim(source_type) == 'sf') then
            dsum(1,1,j) = dsum(1,1,j) + u0(1,1) / xrec(1) * inv_twopi
            dsum(1,2,j) = dsum(1,2,j) - u0(1,2) / xrec(1) * inv_twopi
            dsum(1,3,j) = dsum(1,3,j) - u0(1,3) / xrec(1) * inv_twopi
            nf_cor = (u0(2,2) + u0(2,3)) / xrec(1) * inv_twopi
            dsum(1,4,j) = dsum(1,4,j) + u0(2,1) / xrec(1) * inv_twopi
            dsum(1,5,j) = dsum(1,5,j) + u0(2,2) / xrec(1) * inv_twopi - nf_cor
            dsum(1,6,j) = dsum(1,6,j) + u0(2,3) / xrec(1) * inv_twopi - nf_cor
          else
            dsum(1,2,j) = dsum(1,2,j) - u0(1,2) / (xrec(1) * xrec(1)) * inv_twopi
            dsum(1,3,j) = dsum(1,3,j) - u0(1,3) / (xrec(1) * xrec(1)) * inv_twopi
            if (trim(source_type) == 'dc') then
              nf_cor = (u0(2,2) + u0(2,3)) / (xrec(1) * xrec(1)) * inv_twopi
              dsum(1,4,j) = dsum(1,4,j) + u0(2,1) / (xrec(1) * xrec(1)) * inv_twopi
              dsum(1,5,j) = dsum(1,5,j) - nf_cor
              dsum(1,6,j) = dsum(1,6,j) - nf_cor
              nf_cor = 2.0_dp * (u0(3,2) + u0(3,3)) / (xrec(1) * xrec(1)) * inv_twopi
              dsum(1,7,j) = dsum(1,7,j) + 2.0_dp * u0(3,1) / (xrec(1) * xrec(1)) * inv_twopi
              dsum(1,8,j) = dsum(1,8,j) + u0(3,2) / (xrec(1) * xrec(1)) * inv_twopi - nf_cor
              dsum(1,9,j) = dsum(1,9,j) + u0(3,3) / (xrec(1) * xrec(1)) * inv_twopi - nf_cor
            end if
          end if
        else
          r = sqrt(xrec(1) * xrec(1) + params%zsrc * params%zsrc)
          if (trim(source_type) == 'sf') then
            i00 = 1.0_dp / r
            i10 = params%zsrc / (r ** 3)
            in11 = xrec(1) / (r + params%zsrc)
            i01 = xrec(1) / r / (r + params%zsrc)
            i11 = xrec(1) / (r ** 3)
            dsum(1,1,j) = dsum(1,1,j) + (u0(1,1) * i10 + u1(1,1) * i00) * inv_twopi
            dsum(1,2,j) = dsum(1,2,j) - (u0(1,2) * i11 + u1(1,2) * i01) * inv_twopi
            dsum(1,3,j) = dsum(1,3,j) - (u0(1,3) * i11 + u1(1,3) * i01) * inv_twopi
            nf_cor = (u0(2,2) / xrec(1) * i01 + u1(2,2) / xrec(1) * in11 + &
              u0(2,3) / xrec(1) * i01 + u1(2,3) / xrec(1) * in11) * inv_twopi
            dsum(1,4,j) = dsum(1,4,j) + (u0(2,1) * i11 + u1(2,1) * i01) * inv_twopi
            dsum(1,5,j) = dsum(1,5,j) + (u0(2,2) * i10 + u1(2,2) * i00) * inv_twopi - nf_cor
            dsum(1,6,j) = dsum(1,6,j) + (u0(2,3) * i10 + u1(2,3) * i00) * inv_twopi - nf_cor
          else
            i10 = params%zsrc / (r ** 3)
            i20 = (3.0_dp * params%zsrc * params%zsrc / (r * r) - 1.0_dp) / (r ** 3)
            i21 = 3.0_dp * xrec(1) * params%zsrc / (r ** 5)
            i11 = xrec(1) / (r ** 3)
            dsum(1,1,j) = dsum(1,1,j) + (u0(1,1) * i20 + u1(1,1) * i10) * inv_twopi
            dsum(1,2,j) = dsum(1,2,j) - (u0(1,2) * i21 + u1(1,2) * i11) * inv_twopi
            dsum(1,3,j) = dsum(1,3,j) - (u0(1,3) * i21 + u1(1,3) * i11) * inv_twopi
            if (trim(source_type) == 'dc') then
              i01 = xrec(1) / r / (r + params%zsrc)
              i02 = 2.0_dp / (r + params%zsrc) - 1.0_dp / r
              i12 = 2.0_dp / r / (r + params%zsrc) - params%zsrc / (r ** 3)
              i22 = 3.0_dp * xrec(1) * xrec(1) / (r ** 5)
              nf_cor = (u0(2,2) * i11 + u1(2,2) * i01 + u0(2,3) * i11 + u1(2,3) * i01) / xrec(1) * inv_twopi
              dsum(1,4,j) = dsum(1,4,j) + (u0(2,1) * i21 + u1(2,1) * i11) * inv_twopi
              dsum(1,5,j) = dsum(1,5,j) + (u0(2,2) * i20 + u1(2,2) * i10) * inv_twopi - nf_cor
              dsum(1,6,j) = dsum(1,6,j) + (u0(2,3) * i20 + u1(2,3) * i10) * inv_twopi - nf_cor
              nf_cor = 2.0_dp * (u0(3,2) * i12 + u1(3,2) * i02 + &
                u0(3,3) * i12 + u1(3,3) * i02) / xrec(1) * inv_twopi
              dsum(1,7,j) = dsum(1,7,j) + (u0(3,1) * i22 + u1(3,1) * i12) * inv_twopi
              dsum(1,8,j) = dsum(1,8,j) + (u0(3,2) * i21 + u1(3,2) * i11) * inv_twopi - nf_cor
              dsum(1,9,j) = dsum(1,9,j) + (u0(3,3) * i21 + u1(3,3) * i11) * inv_twopi - nf_cor
            end if
          end if
        end if
        end if

        filter_value = 1.0_dp
        if (real(j,dp) > wc) filter_value = filter_value * 0.5_dp * (1.0_dp + cos((real(j,dp) - wc) * taper))
        if (j < wc2) filter_value = filter_value * 0.5_dp * (1.0_dp + cos((real(wc2-j,dp)) * acos(-1.0_dp) / real(wc2-wc1,dp)))
        dsum(1,1:n_components,j) = dsum(1,1:n_components,j) * filter_value * cmplx(cos(omega * t0(1)), sin(omega * t0(1)), dp)
      end block
    end do
!$omp end parallel do
    dt_out = params%dt / params%smth
    nfft_out = int(params%smth * params%nfft)
    nfft3 = nfft_out / 2
    dfac = exp(sigma * dt_out)
    allocate(data(0:nfft_out-1), t0data(0:nfft_out-1), tdata(0:nfft_out-1), tout_sp(0:nfft_out-1))
    do j = 0, nfft_out - 1
      tout_sp(j) = real(j, sp) * real(dt_out, sp) + real(t0(1), sp)
    end do
    do il = 1, n_components
      data = (0.0_dp, 0.0_dp)
      do j = 1, nfft2
        data(j-1) = dsum(1,il,j)
      end do
      call fftr_zhu(data, nfft3, -dt_out, t0data)
      zfac = exp(sigma * t0(1))
      do j = 0, nfft3 - 1
        tdata(2*j) = real(real(t0data(j), dp) * zfac, sp)
        zfac = zfac * dfac
        tdata(2*j+1) = real(aimag(t0data(j)) * zfac, sp)
        zfac = zfac * dfac
      end do
      call write_time_sac_like( &
        join_path(output_dir, 'rt.hk.100.' // trim(adjustl(itoa(il-1)))), &
        tout_sp, tdata, tp(1), s_travel(1)%t0, dt_out, t0(1), &
        t0(1) + real(nfft_out - 1, dp) * dt_out &
      )
    end do

    if (moving_homogeneous_prototype .and. allocated(dsum_g11_parts)) then
      do il = 1, 3
        data = (0.0_dp, 0.0_dp)
        do j = 1, nfft2
          data(j-1) = dsum_g11_parts(il,j)
        end do
        call fftr_zhu(data, nfft3, -dt_out, t0data)
        zfac = exp(sigma * t0(1))
        do j = 0, nfft3 - 1
          tdata(2*j) = real(real(t0data(j), dp) * zfac, sp)
          zfac = zfac * dfac
          tdata(2*j+1) = real(aimag(t0data(j)) * zfac, sp)
          zfac = zfac * dfac
        end do
        select case (il)
        case (1)
          call write_time_sac_like(join_path(output_dir, 'diag.g11.p'), tout_sp, tdata, tp(1), s_travel(1)%t0, dt_out, t0(1), t0(1) + real(nfft_out - 1, dp) * dt_out)
        case (2)
          call write_time_sac_like(join_path(output_dir, 'diag.g11.sv'), tout_sp, tdata, tp(1), s_travel(1)%t0, dt_out, t0(1), t0(1) + real(nfft_out - 1, dp) * dt_out)
        case (3)
          call write_time_sac_like(join_path(output_dir, 'diag.g11.sh'), tout_sp, tdata, tp(1), s_travel(1)%t0, dt_out, t0(1), t0(1) + real(nfft_out - 1, dp) * dt_out)
        end select
      end do
    end if

    if (dump_spec .and. spec_unit > 0) close(spec_unit)

    if (allocated(dsum_g11_parts)) deallocate(dsum_g11_parts)
    deallocate( &
      thick, vs, vp, rho, qs, qp, thicki, vpi, vsi, rhoi, qpi, qsi, &
      xrec, p_travel, s_travel, t0, tp, mui, alpha_static, beta_static, &
      dsum, data, t0data, tdata, tout_sp &
    )
  end subroutine solve_depth

  pure function itoa(value) result(text)
    integer, intent(in) :: value
    character(len=32) :: text
    write(text,'(I0)') value
  end function itoa

end module solver_m

! Small command-line wrapper around solve_depth().
! Defaults are chosen so the executable can be launched from the repository root
! without extra arguments beyond --source.
program planefk_all
  use kinds_m
  use util_m
  use solver_m
  implicit none
  integer :: argc, i, depth_count, j
  character(len=512) :: arg, source_type, parameters_file, model_file, output_root, next_arg, spec_output
  real(dp), allocatable :: depths(:), temp_depths(:)
  logical :: dump_spec, moving_homogeneous_prototype, moving_homogeneous_fixeds_diagnostic
  integer :: spec_frequency_index
  real(dp) :: spec_kmax, spec_dk, receiver_offset
  type(spec_dump_config_t) :: spec_dump

  ! Default sweep matches the Python standalone driver.
  source_type = 'sf'
  parameters_file = ''
  model_file = ''
  output_root = ''
  spec_output = ''
  dump_spec = .false.
  moving_homogeneous_prototype = .false.
  moving_homogeneous_fixeds_diagnostic = .false.
  spec_frequency_index = 501
  spec_kmax = 200.0_dp
  spec_dk = -1.0_dp
  receiver_offset = 100.0_dp
  allocate(depths(11))
  depths = [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp, 3.0_dp, 3.5_dp, 4.0_dp, 4.5_dp, 5.0_dp]
  depth_count = 11

  ! Parse a small hand-written CLI: one source family, optional explicit depth
  ! list, and optional overrides for parameter/model/output paths.
  argc = command_argument_count()
  i = 1
  do while (i <= argc)
    call get_command_argument(i, arg)
    select case (trim(arg))
    case ('--source')
      i = i + 1
      if (i > argc) call die('--source requires a value')
      call get_command_argument(i, source_type)
    case ('--parameters-file')
      i = i + 1
      if (i > argc) call die('--parameters-file requires a value')
      call get_command_argument(i, parameters_file)
    case ('--model-file')
      i = i + 1
      if (i > argc) call die('--model-file requires a value')
      call get_command_argument(i, model_file)
    case ('--output-root')
      i = i + 1
      if (i > argc) call die('--output-root requires a value')
      call get_command_argument(i, output_root)
    case ('--receiver-offset')
      i = i + 1
      if (i > argc) call die('--receiver-offset requires a value')
      call get_command_argument(i, next_arg)
      read(next_arg, *) receiver_offset
    case ('--dump-spec')
      dump_spec = .true.
    case ('--moving-homogeneous-prototype')
      moving_homogeneous_prototype = .true.
    case ('--moving-homogeneous-fixeds-diagnostic')
      moving_homogeneous_fixeds_diagnostic = .true.
    case ('--spec-output')
      i = i + 1
      if (i > argc) call die('--spec-output requires a value')
      call get_command_argument(i, spec_output)
    case ('--spec-frequency-index')
      i = i + 1
      if (i > argc) call die('--spec-frequency-index requires a value')
      call get_command_argument(i, next_arg)
      read(next_arg, *) spec_frequency_index
    case ('--spec-kmax')
      i = i + 1
      if (i > argc) call die('--spec-kmax requires a value')
      call get_command_argument(i, next_arg)
      read(next_arg, *) spec_kmax
    case ('--spec-dk')
      i = i + 1
      if (i > argc) call die('--spec-dk requires a value')
      call get_command_argument(i, next_arg)
      read(next_arg, *) spec_dk
    case ('--depths')
      depth_count = 0
      deallocate(depths)
      allocate(depths(0))
      do
        if (i + 1 > argc) exit
        call get_command_argument(i + 1, next_arg)
        if (starts_with_dashdash(trim(next_arg))) exit
        i = i + 1
        depth_count = depth_count + 1
        allocate(temp_depths(depth_count))
        if (depth_count > 1) temp_depths(1:depth_count-1) = depths
        read(next_arg, *) temp_depths(depth_count)
        call move_alloc(temp_depths, depths)
      end do
      if (depth_count == 0) call die('--depths requires at least one value')
    case ('-h', '--help')
      call print_help()
      stop 0
    case default
      call die('Unknown option: '//trim(arg))
    end select
    i = i + 1
  end do

  ! Normalize and fill in source-specific defaults.
  source_type = trim(lower_string(source_type))
  if (source_type /= 'sf' .and. source_type /= 'ex' .and. source_type /= 'dc') then
    call die('--source must be one of sf, ex, dc')
  end if
  if (moving_homogeneous_prototype .and. moving_homogeneous_fixeds_diagnostic) then
    call die('Choose only one of --moving-homogeneous-prototype or --moving-homogeneous-fixeds-diagnostic')
  end if
  if (len_trim(parameters_file) == 0) parameters_file = trim(source_type)//'/planeFK_'//trim(source_type)//'0/parameters.par'
  if (len_trim(model_file) == 0) model_file = trim(source_type)//'/planeFK_'//trim(source_type)//'0/hk'
  if (len_trim(output_root) == 0) output_root = 'all_fortran/results/'//trim(source_type)

  if (dump_spec) then
    spec_dump%enabled = .true.
    spec_dump%frequency_index = spec_frequency_index
    spec_dump%kmax = spec_kmax
    spec_dump%dk = spec_dk
    if (len_trim(spec_output) == 0) then
      if (depth_count /= 1) call die('--dump-spec without --spec-output requires exactly one depth')
      spec_dump%output_file = join_path(join_path(output_root, 'planeFK_' // trim(format_depth(depths(1)))), 'spec/0501.txt')
    else
      spec_dump%output_file = trim(spec_output)
    end if
  end if

    do j = 1, depth_count
      if (dump_spec .and. len_trim(spec_output) == 0) then
        spec_dump%output_file = join_path(join_path(output_root, 'planeFK_' // trim(format_depth(depths(j)))), 'spec/0501.txt')
      end if
      if (dump_spec) then
        call solve_depth(trim(source_type), depths(j), trim(parameters_file), trim(model_file), trim(output_root), receiver_offset, moving_homogeneous_prototype, moving_homogeneous_fixeds_diagnostic, spec_dump)
      else
        call solve_depth(trim(source_type), depths(j), trim(parameters_file), trim(model_file), trim(output_root), receiver_offset, moving_homogeneous_prototype, moving_homogeneous_fixeds_diagnostic)
      end if
      write(*,'(A,1X,A,A,1X,A)') &
        trim(source_type), trim(format_depth(depths(j))), 'km ->', &
        trim(join_path(output_root, 'planeFK_' // trim(format_depth(depths(j)))))
    end do
contains
  subroutine print_help()
    ! Keep the usage string compact because the executable is primarily driven
    ! by repository scripts rather than manual command-line use.
    write(*,'(A)') 'Usage: planefk_all --source {sf|ex|dc} [--depths 0 0.5 5.0] ' // &
      '[--moving-homogeneous-prototype] [--moving-homogeneous-fixeds-diagnostic] [--parameters-file PATH] ' // &
      '[--model-file PATH] [--output-root DIR] [--receiver-offset KM] ' // &
      '[--dump-spec] [--spec-frequency-index N] [--spec-kmax K] ' // &
      '[--spec-dk DK] [--spec-output PATH]'
  end subroutine print_help
end program planefk_all
