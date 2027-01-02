!> Nonlinear flux-tube run of GK2 (docs/gyrokinetics.md) on a one-segment
!! GS2/GX eik.out geometry (theta = -pi .. pi, nperiod = 1), configured by
!! the namelist &gk2 in the file given as the only argument. Writes
!! OUT.q.dat (t, adaptive dt, Q_i in gyro-Bohm units, W_g, W_phi) and
!! OUT.phi2.dat (t, <|phi|^2> per k_y, then per k_x) every dt_out, with
!! phi_out the stream OUT.phi.bin (nz, nkx, nky, then t and phi(z, k_x, k_y)
!! from t = 0 on), and the
!! time average of Q_i over t >= t_avg with its standard error from the
!! integrated autocorrelation time.
!! precision = 'single' or 'double' of the steps, by default single on the card and double on the processor.
!! v2_hermite = .true. takes v^2 in the curvature drift as GX does, for comparisons with it at few parallel velocities.
!! device = 'gpu' takes the steps on the card (MILCA_ENABLE_CUDA). It
!! also writes OUT.balance.dat: t, W, dW/dt from the right-hand side and its parts drive, filter, viscosity,
!! ends and collisions, and OUT.qky.dat: t and the heat flux per k_y.
!! ends_step > 0 fixes the rate damp_ends/ends_step of the damping at the ends of the chains, else the rate goes with the step as in GX,
!! and takes the steps from the measured spectral radius of the linear terms, about twice as long.
!! line = a file in place of eik: a periodic tube of length line_length, k_x = i/x0 (gk_nl_line). Its first lines
!! start with #, then follow tprim, fprim and a reference of Q_i, which replace those of the namelist, and the fields.
!! checkpoint = n > 0 writes the state to OUT.restart after every n outputs. A run that finds this file goes on from it,
!! with the same numbers as a run without the interruption. t_max and t_avg may differ, other settings are refused.
!! usage: gk_tube_turb INPUT.nml
program gk_tube_turb
    use, intrinsic :: iso_fortran_env, only: dp => real64, output_unit
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_line, gk_nl_step, gk_nl_measure_rate, &
        gk_nl_dt, gk_nl_fields, gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra, gk_nl_random_state
    use milca_gk_tube_gpu, only: gk_gpu_t, gk_gpu_init, gk_gpu_put, gk_gpu_get, gk_gpu_advance, gk_gpu_diagnose, gk_gpu_free, gk_gpu_sums_t
    use milca_gk_tube_single, only: gk_nl_single_t, gk_nl_single_init, gk_nl_single_rk4, gk_nl_single_dt
    use milca_series_statistics, only: series_autocorrelation
    implicit none
    character(512) :: eik = '', line = '', out = 'gk2', path
    character(8) :: device = 'cpu', precision = ''
    integer :: nx = 192, ny = 64, nv = 8, nmu = 4, jtwist = 0, p_perp = 2, p_v = 4, p_mu = 6, seed = 1, &
        rkc_stages = 0, checkpoint = 0
    real(dp) :: y0 = 28.2_dp, fprim = 0.8_dp, tprim = 2.49_dp, tau_ie = 1, d_perp = 0.05_dp, nu_v = 1, &
        nu_mu = 0, nu = 0, damp_ends = 0, cfl = 0.9_dp, dt_max = 0.05_dp, t_max = 400, dt_out = 0.5_dp, t_avg = 200, &
        init_amp = 1e-3_dp, x0 = 10, line_length = 1, ends_step = 0
    logical :: v2_hermite = .false., nonlinear = .true., phi_out = .false., par_fourier = .false., nu_v_kpar = .false.
    namelist /gk2/ eik, out, nx, ny, nv, nmu, jtwist, y0, fprim, tprim, tau_ie, d_perp, p_perp, nu_v, p_v, &
        nu_mu, nu, p_mu, cfl, dt_max, t_max, dt_out, t_avg, init_amp, seed, nonlinear, phi_out, &
        par_fourier, damp_ends, nu_v_kpar, rkc_stages, device, precision, line, line_length, x0, ends_step, checkpoint, &
        v2_hermite
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    type(gk_nl_single_t) :: f
    type(gk_gpu_t) :: card
    type(gk_gpu_sums_t) :: sums
    logical :: gpu, single, resumed = .false.
    real(dp), allocatable :: qt(:), tt(:), p2y(:), p2x(:)
    real(dp) :: dt, dt_cfl, t_next, qi, wg, wphi, mean, err, tau, ess, row(3)
    integer :: u, uq, up, uf, ub, uk, st, nstep = 0, nout = 0, steps, first
    integer(8) :: c0, c1, rate, start
    call system_clock(start, rate)
    call get_command_argument(1, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, nml=gk2)
    close (u)
    if (line /= '') then
        call read_line()
    else
        call gk_eik_read(trim(eik), e, st)
        if (st /= 0) error stop 'gk_eik_read'
        call gk_nl_segment(e, 1, size(e%theta) - 1, g)
    end if
    s%nx = nx; s%ny = ny; s%nv = nv; s%nmu = nmu; s%jtwist = jtwist; s%y0 = y0
    s%fprim = fprim; s%tprim = tprim; s%tau_ie = tau_ie; s%nonlinear = nonlinear
    s%d_perp = d_perp; s%p_perp = p_perp; s%nu_v = nu_v; s%p_v = p_v; s%nu_mu = nu_mu; s%p_mu = p_mu; s%nu = nu
    s%cfl = cfl; s%dt_max = dt_max
    s%par_fourier = par_fourier; s%damp_ends = damp_ends; s%nu_v_kpar = nu_v_kpar; s%v2_hermite = v2_hermite
    s%rkc_stages = rkc_stages; s%ends_step = ends_step
    call gk_nl_init(s, g, st)
    if (st /= 0) error stop 'gk_nl_init'
    if (ends_step > 0) call gk_nl_measure_rate(s, st)
    call gk_nl_random_state(s, init_amp, seed)
    gpu = device == 'gpu'
    if (precision == '') precision = merge('single', 'double', gpu)
    if (precision /= 'single' .and. precision /= 'double') error stop "gk_tube_turb: precision is 'single' or 'double'"
    single = precision == 'single' .and. .not. gpu
    t_next = dt_out
    if (checkpoint > 0) then
        inquire (file=trim(out)//'.restart', exist=resumed)
        if (resumed) call read_checkpoint()
    end if
    if (gpu) then
        call gk_gpu_init(card, s, precision == 'single', .false., st)
        if (st /= 0) then
            print '(a, i0)', 'gk_tube_turb: no run on the card, status ', st
            error stop 1
        end if
        call gk_gpu_put(card, 0, s%q, st)
        if (st /= 0) error stop 'gk_gpu_put'
        call open_rows(ub, '.balance.dat')
        if (.not. resumed) write (ub, '(a)') '# t W dW/dt drive filter viscosity ends collisions'
        call open_rows(uk, '.qky.dat')
        if (.not. resumed) write (uk, '(a)') '# t Q_i(k_y)'
    end if
    allocate (p2y(s%nky), p2x(s%nkx), qt(0), tt(0))
    if (single) then
        call gk_nl_single_init(f, s, st)
        if (st /= 0) error stop 'gk_tube_turb: split collisions have no steps in single precision'
    end if
    call open_rows(uq, '.q.dat')
    call open_rows(up, '.phi2.dat')
    if (.not. resumed) then
        write (uq, '(a)') '# gk_tube_turb input:'
        write (uq, nml=gk2)
        write (uq, '(a, i4, a, i4, a, i3, a, f10.5, a, f10.5, a, f10.3)') '# nkx', s%nkx, ' nky', s%nky, ' jtwist', s%jtwist, &
            ' x0', s%x0, ' kxfac', s%kxfac, ' rate', s%rate_lin
        write (uq, '(a)') '# t dt_cfl Q_i W_g W_phi'
    end if
    if (phi_out .and. resumed) then
        open (newunit=uf, file=trim(out)//'.phi.bin', status='old', access='stream', action='readwrite')
        read (uf, pos=13 + nout*(8 + 16_8*s%nz*s%nkx*s%nky)) mean
        if (abs(mean - s%t) > 1e-9_dp) error stop 'gk_tube_turb: OUT.phi.bin does not belong to OUT.restart'
        read (uf) s%phi
    else if (phi_out) then
        open (newunit=uf, file=trim(out)//'.phi.bin', status='replace', access='stream', action='write')
        write (uf) s%nz, s%nkx, s%nky
        call gk_nl_fields(s, s%q)
        write (uf) s%t, s%phi
    end if
    call system_clock(c0, rate); first = nstep
    do while (s%t < t_max - 1e-9_dp)
        if (gpu) then
            call gk_gpu_advance(card, s%t, t_next, steps, dt_cfl, st)
            if (st /= 0) error stop 'gk_gpu_advance'
            nstep = nstep + steps
        else if (single) then
            dt_cfl = gk_nl_single_dt(f)
            dt = min(dt_cfl, t_next - s%t)
            call gk_nl_single_rk4(f, real(dt, kind(f%t)), real(dt_cfl, kind(f%t)))
            s%t = s%t + dt
            nstep = nstep + 1
        else
            dt_cfl = gk_nl_dt(s)
            dt = min(dt_cfl, t_next - s%t)
            call gk_nl_step(s, dt, dt_cfl)
            nstep = nstep + 1
        end if
        if (s%t >= t_next - 1e-9_dp) then
            t_next = t_next + dt_out
            if (gpu) then
                call gk_gpu_diagnose(card, s, sums, st)
                if (st /= 0) error stop 'gk_gpu_diagnose'
                qi = sums%q; wg = sums%w_g; wphi = sums%w_phi; p2y = sums%phi2_ky; p2x = sums%phi2_kx; s%phi = sums%phi
                write (ub, '(f12.4, 7es16.8)') s%t, wg + wphi, sums%total, sums%drive, sums%filter, sums%viscosity, sums%ends, sums%collisions
                write (uk, '(f12.4, *(es12.4))') s%t, sums%q_ky
            else
                if (single) s%q = f%q
                qi = gk_nl_heat_flux(s)
                call gk_nl_energy(s, s%q, wg, wphi)
                call gk_nl_spectra(s, p2y, p2x)
            end if
            if (qi /= qi) error stop 'gk_tube_turb: NaN'
            write (uq, '(f12.4, 4es16.8)') s%t, dt_cfl, qi, wg, wphi
            write (up, '(f12.4, *(es12.4))') s%t, p2y, p2x
            flush (uq); flush (up)
            if (phi_out) write (uf) s%t, s%phi
            if (s%t >= t_avg) then
                qt = [qt, qi]; tt = [tt, s%t]
            end if
            nout = nout + 1
            if (checkpoint > 0) then
                if (mod(nout, checkpoint) == 0) call write_checkpoint()
            end if
            if (mod(nout, 20) == 0) then
                call system_clock(c1)
                write (output_unit, '(a, f10.3, a, es12.4, a, i8, a, f9.4)') 't', s%t, '  Q_i', qi, '  steps', nstep, &
                    '  s/step', real(c1 - c0, dp)/rate/(nstep - first)
                flush (output_unit)
            end if
        end if
    end do
    close (uq); close (up)
    if (phi_out) close (uf)
    call system_clock(c1)
    write (output_unit, '(a, i8, a, f10.1, a, f8.1, a)') 'steps', nstep, '  wall', real(c1 - c0, dp)/rate, ' s, setup', &
        real(c0 - start, dp)/rate, ' s'
    if (gpu) then
        write (output_unit, '(a, f8.1)') 'MB on the card', card%bytes/1e6_dp
        call gk_gpu_free(card)
    end if
    if (size(qt) > 4) then
        call series_autocorrelation(qt, mean, err, tau, ess)
        write (output_unit, '(a, f8.2, a, f8.2, a, f8.4, a, f8.4, a, f8.2, a, f6.1)') 'Q_i average over t', tt(1), &
            ' ..', tt(size(tt)), ':', mean, ' +-', err, '  tau_int', tau*dt_out, '  samples/2tau', ess
    end if
contains
    !> The settings that a continued run has to share, all but the length of the run and its averages.
    function settings() result(x)
        real(dp), allocatable :: x(:)
        x = [real(dp) :: nx, ny, nv, nmu, s%jtwist, p_perp, p_v, p_mu, seed, rkc_stages, y0, fprim, tprim, tau_ie, d_perp, nu_v, nu_mu, nu, &
            damp_ends, cfl, dt_max, dt_out, init_amp, s%x0, ends_step, merge(1, 0, [nonlinear, phi_out, par_fourier, nu_v_kpar, gpu, &
            precision == 'single', v2_hermite]), s%rate_lin, s%gradpar, s%kxfac, s%bmag, s%kperp2]
    end function settings

    !> First under another name, so that an interruption while it is written leaves the former one.
    subroutine write_checkpoint()
        integer :: w, status
        if (gpu) then
            call gk_gpu_get(card, 0, s%q, status)
            if (status /= 0) error stop 'gk_gpu_get'
            flush (ub); flush (uk)
        end if
        if (phi_out) flush (uf)
        open (newunit=w, file=trim(out)//'.restart.new', status='replace', access='stream', action='write')
        write (w) size(settings()), settings(), s%t, t_next, nstep, nout, s%q
        close (w)
        call execute_command_line("mv -f '"//trim(out)//".restart.new' '"//trim(out)//".restart'", exitstat=status)
        if (status /= 0) error stop 'gk_tube_turb: OUT.restart not written'
    end subroutine write_checkpoint

    subroutine read_checkpoint()
        real(dp), allocatable :: old(:)
        integer :: r, n, status
        open (newunit=r, file=trim(out)//'.restart', status='old', access='stream', action='read')
        read (r) n
        if (n /= size(settings())) error stop 'gk_tube_turb: OUT.restart has other settings'
        allocate (old(n))
        read (r) old
        if (any(abs(old - settings()) > 1e-12_dp*abs(old))) error stop 'gk_tube_turb: OUT.restart has other settings'
        read (r, iostat=status) s%t, t_next, nstep, nout, s%q
        if (status /= 0) error stop 'gk_tube_turb: OUT.restart is incomplete'
        close (r)
        print '(a, f12.4)', 'continued from t', s%t
    end subroutine read_checkpoint

    !> A new file, or that of the interrupted run up to its checkpoint: what follows the head and nout rows is cut off.
    !> The Q_i of these rows enters the average.
    subroutine open_rows(unit, ending)
        integer, intent(out) :: unit
        character(*), intent(in) :: ending
        character(200) :: text
        integer :: n
        if (.not. resumed) then
            open (newunit=unit, file=trim(out)//ending, status='replace', action='write')
            return
        end if
        open (newunit=unit, file=trim(out)//ending, status='old', action='readwrite')
        text = merge('# t ', '    ', ending == '.phi2.dat')
        do while (text(1:4) /= '# t ')
            read (unit, '(a)') text
        end do
        do n = 1, nout
            read (unit, '(a)') text
            if (ending /= '.q.dat') cycle
            read (text, *) row
            if (row(1) >= t_avg) then
                qt = [qt, row(3)]; tt = [tt, row(1)]
            end if
        end do
        endfile (unit)
        close (unit)
        open (newunit=unit, file=trim(out)//ending, status='old', position='append', action='write')
    end subroutine open_rows

    subroutine read_line()
        character(1024) :: row
        real(dp), allocatable :: f(:, :)
        real(dp) :: one(8), reference
        integer :: status
        open (newunit=u, file=trim(line), status='old', action='read')
        do
            read (u, '(a)') row
            if (row(1:1) /= '#') exit
        end do
        read (row, *) tprim, fprim, reference
        allocate (f(8, 0))
        do
            read (u, *, iostat=status) one
            if (status /= 0) exit
            f = reshape([f, one], [8, size(f, 2) + 1])
        end do
        close (u)
        call gk_nl_line(f, line_length/size(f, 2), g)
        s%periodic = .true.; s%x0 = x0
    end subroutine read_line
end program gk_tube_turb
