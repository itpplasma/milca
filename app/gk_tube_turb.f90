!> Nonlinear flux-tube run of GK2 (docs/gyrokinetics.md) on a one-segment
!! GS2/GX eik.out geometry (theta = -pi .. pi, nperiod = 1), configured by
!! the namelist &gk2 in the file given as the only argument. Writes
!! OUT.q.dat (t, adaptive dt, Q_i in gyro-Bohm units, W_g, W_phi) and
!! OUT.phi2.dat (t, <|phi|^2> per k_y, then per k_x) every dt_out, with
!! phi_out the stream OUT.phi.bin (nz, nkx, nky, then t and phi(z, k_x, k_y)
!! from t = 0 on), and the
!! time average of Q_i over t >= t_avg with its standard error from the
!! integrated autocorrelation time.
!! usage: gk_tube_turb INPUT.nml
program gk_tube_turb
    use, intrinsic :: iso_fortran_env, only: dp => real64, output_unit
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_step, &
        gk_nl_dt, gk_nl_fields, gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra, gk_nl_random_state
    use milca_series_statistics, only: series_autocorrelation
    implicit none
    character(512) :: eik = '', out = 'gk2', path
    integer :: nx = 192, ny = 64, nv = 8, nmu = 4, jtwist = 0, p_perp = 2, p_v = 4, p_mu = 6, seed = 1, &
        rkc_stages = 0
    real(dp) :: y0 = 28.2_dp, fprim = 0.8_dp, tprim = 2.49_dp, tau_ie = 1, d_perp = 0.05_dp, nu_v = 1, &
        nu_mu = 0, nu = 0, damp_ends = 0, cfl = 0.9_dp, dt_max = 0.05_dp, t_max = 400, dt_out = 0.5_dp, t_avg = 200, &
        init_amp = 1e-3_dp
    logical :: nonlinear = .true., phi_out = .false., par_fourier = .false., nu_v_kpar = .false.
    namelist /gk2/ eik, out, nx, ny, nv, nmu, jtwist, y0, fprim, tprim, tau_ie, d_perp, p_perp, nu_v, p_v, &
        nu_mu, nu, p_mu, cfl, dt_max, t_max, dt_out, t_avg, init_amp, seed, nonlinear, phi_out, &
        par_fourier, damp_ends, nu_v_kpar, rkc_stages
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    real(dp), allocatable :: qt(:), tt(:), p2y(:), p2x(:)
    real(dp) :: dt, dt_cfl, t_next, qi, wg, wphi, mean, err, tau, ess
    integer :: u, uq, up, uf, st, nstep, nout
    integer(8) :: c0, c1, rate
    call get_command_argument(1, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, nml=gk2)
    close (u)
    call gk_eik_read(trim(eik), e, st)
    if (st /= 0) error stop 'gk_eik_read'
    call gk_nl_segment(e, 1, size(e%theta) - 1, g)
    s%nx = nx; s%ny = ny; s%nv = nv; s%nmu = nmu; s%jtwist = jtwist; s%y0 = y0
    s%fprim = fprim; s%tprim = tprim; s%tau_ie = tau_ie; s%nonlinear = nonlinear
    s%d_perp = d_perp; s%p_perp = p_perp; s%nu_v = nu_v; s%p_v = p_v; s%nu_mu = nu_mu; s%p_mu = p_mu; s%nu = nu
    s%cfl = cfl; s%dt_max = dt_max
    s%par_fourier = par_fourier; s%damp_ends = damp_ends; s%nu_v_kpar = nu_v_kpar
    s%rkc_stages = rkc_stages
    call gk_nl_init(s, g, st)
    if (st /= 0) error stop 'gk_nl_init'
    call gk_nl_random_state(s, init_amp, seed)
    allocate (p2y(s%nky), p2x(s%nkx), qt(0), tt(0))
    open (newunit=uq, file=trim(out)//'.q.dat', status='replace', action='write')
    open (newunit=up, file=trim(out)//'.phi2.dat', status='replace', action='write')
    write (uq, '(a)') '# gk_tube_turb input:'
    write (uq, nml=gk2)
    write (uq, '(a, i4, a, i4, a, i3, a, f10.5, a, f10.5)') '# nkx', s%nkx, ' nky', s%nky, ' jtwist', s%jtwist, &
        ' x0', s%x0, ' kxfac', s%kxfac
    write (uq, '(a)') '# t dt_cfl Q_i W_g W_phi'
    if (phi_out) then
        open (newunit=uf, file=trim(out)//'.phi.bin', status='replace', access='stream', action='write')
        write (uf) s%nz, s%nkx, s%nky
        call gk_nl_fields(s, s%q)
        write (uf) s%t, s%phi
    end if
    t_next = dt_out; nstep = 0; nout = 0
    call system_clock(c0, rate)
    do while (s%t < t_max - 1e-9_dp)
        dt_cfl = gk_nl_dt(s)
        dt = min(dt_cfl, t_next - s%t)
        call gk_nl_step(s, dt)
        nstep = nstep + 1
        if (s%t >= t_next - 1e-9_dp) then
            t_next = t_next + dt_out
            qi = gk_nl_heat_flux(s)
            call gk_nl_energy(s, s%q, wg, wphi)
            call gk_nl_spectra(s, p2y, p2x)
            if (qi /= qi) error stop 'gk_tube_turb: NaN'
            write (uq, '(f12.4, 4es16.8)') s%t, dt_cfl, qi, wg, wphi
            write (up, '(f12.4, *(es12.4))') s%t, p2y, p2x
            flush (uq); flush (up)
            if (phi_out) write (uf) s%t, s%phi
            if (s%t >= t_avg) then
                qt = [qt, qi]; tt = [tt, s%t]
            end if
            nout = nout + 1
            if (mod(nout, 20) == 0) then
                call system_clock(c1)
                write (output_unit, '(a, f10.3, a, es12.4, a, i8, a, f9.4)') 't', s%t, '  Q_i', qi, '  steps', nstep, &
                    '  s/step', real(c1 - c0, dp)/rate/nstep
                flush (output_unit)
            end if
        end if
    end do
    close (uq); close (up)
    if (phi_out) close (uf)
    call system_clock(c1)
    write (output_unit, '(a, i8, a, f10.1, a)') 'steps', nstep, '  wall', real(c1 - c0, dp)/rate, ' s'
    if (size(qt) > 4) then
        call series_autocorrelation(qt, mean, err, tau, ess)
        write (output_unit, '(a, f8.2, a, f8.2, a, f8.4, a, f8.4, a, f8.2, a, f6.1)') 'Q_i average over t', tt(1), &
            ' ..', tt(size(tt)), ':', mean, ' +-', err, '  tau_int', tau*dt_out, '  samples/2tau', ess
    end if
end program gk_tube_turb
