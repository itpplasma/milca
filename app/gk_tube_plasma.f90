!> Nonlinear flux tube with kinetic ions and electrons and fluctuations of phi and A
!! (docs/gyrokinetics.md, "Kinetic electrons"), on the geometry of an eik.out file, set by the namelist
!! &plasma in the file given as the only argument. The arrays hold one value per species, over the reference.
!! Writes OUT.q.dat: t, dt, then heat and particle flux of every species, and OUT.balance.dat: t, W, dW/dt from the
!! right-hand side and its parts drive, filter, viscosity, ends and collisions, OUT.qky.dat: t, then the heat flux
!! per k_y of every species, OUT.phi2.dat: t, <|phi|^2> per k_y, then per k_x, and with phi_out the stream OUT.phi.bin:
!! nz, nkx, nky, then t and phi(z, k_x, k_y). Prints the averages over t >= t_avg with the standard error from the
!! integrated autocorrelation time. The CPU writes OUT.q.dat and OUT.phi.bin alone.
!! ends_step > 0: fixed damping at the ends and longer steps, as in gk_tube_turb.
!! device = 'gpu' takes the steps on the card (MILCA_ENABLE_CUDA), in precision = 'single' or 'double'.
!! usage: gk_tube_plasma INPUT.nml
program gk_tube_plasma
    use, intrinsic :: iso_fortran_env, only: dp => real64, output_unit
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_segment, gk_nl_random_state, gk_nl_heat_flux
    use milca_gk_tube_species, only: gk_plasma_t, gk_state_t, gk_plasma_init, gk_plasma_dt, gk_plasma_step, gk_plasma_energy, &
        gk_plasma_fields, gk_plasma_measure_rate
    use milca_gk_tube_gpu, only: gk_gpu_group_t, gk_gpu_join, gk_gpu_part, gk_gpu_put, gk_gpu_group_advance, &
        gk_gpu_group_diagnose, gk_gpu_sums_t
    use milca_series_statistics, only: series_autocorrelation
    implicit none
    integer, parameter :: most = 4
    character(512) :: eik = '', out = 'plasma', path
    character(8) :: device = 'gpu', precision = 'single'
    integer :: species = 2, nx = 192, ny = 64, nv = 16, nmu = 8, jtwist = 0, seed = 1, p_v = 4
    real(dp), dimension(most) :: charge = 1, mass = 1, density = 1, temperature = 1, fprim = 0, tprim = 0, nu = 0
    real(dp) :: y0 = 28.2_dp, beta = 0, d_perp = 0.05_dp, nu_v = 1, damp_ends = 0.1_dp, cfl = 0.9_dp, t_max = 600, dt_out = 0.5_dp, &
        t_avg = 300, init_amp = 1e-3_dp, dt_max = 0.05_dp, ends_step = 0
    logical :: phi_out = .false., nonlinear = .true.
    namelist /plasma/ eik, out, device, precision, species, nx, ny, nv, nmu, jtwist, seed, p_v, charge, mass, density, temperature, &
        fprim, tprim, nu, y0, beta, d_perp, nu_v, damp_ends, cfl, t_max, dt_out, t_avg, init_amp, dt_max, phi_out, &
        nonlinear, ends_step
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_plasma_t) :: p
    type(gk_state_t), allocatable :: x(:), h(:)
    type(gk_gpu_group_t) :: card
    type(gk_gpu_sums_t), allocatable :: sums(:)
    real(dp), allocatable :: heat(:), particles(:), series(:, :)
    real(dp) :: t, t_next, dt, step, energy, mean, err, tau, ess, rate
    logical :: gpu
    integer :: u, uq, ub, uk, up, uf, n, st, steps, total, samples
    integer(8) :: c0, c1, ticks
    call get_command_argument(1, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, nml=plasma)
    close (u)
    if (species < 1 .or. species > most) error stop 'species'
    call gk_eik_read(trim(eik), e, st)
    if (st /= 0) error stop 'gk_eik_read'
    call gk_nl_segment(e, 1, size(e%theta) - 1, g)
    allocate (p%s(species), x(species), h(species), heat(species), particles(species), series(2*species, 0))
    p%beta = beta
    p%s%charge = charge(:species); p%s%mass = mass(:species); p%s%density = density(:species)
    p%s%temperature = temperature(:species); p%s%fprim = fprim(:species); p%s%tprim = tprim(:species); p%s%nu = nu(:species)
    p%s%nx = nx; p%s%ny = ny; p%s%nv = nv; p%s%nmu = nmu; p%s%jtwist = jtwist; p%s%y0 = y0
    p%s%d_perp = d_perp; p%s%nu_v = nu_v; p%s%p_v = p_v; p%s%nu_v_kpar = .true.; p%s%par_fourier = .true.
    p%s%damp_ends = damp_ends; p%s%cfl = cfl; p%s%dt_max = dt_max; p%s%nonlinear = nonlinear; p%s%ends_step = ends_step
    call gk_plasma_init(p, g, st)
    if (st /= 0) error stop 'gk_plasma_init'
    if (ends_step > 0) call gk_plasma_measure_rate(p, st)
    do n = 1, species
        call gk_nl_random_state(p%s(n), init_amp, seed)
        x(n)%q = p%s(n)%q
    end do
    gpu = device == 'gpu'
    if (gpu) then
        call gk_gpu_join(card, p, precision == 'single', .false., st)
        if (st /= 0) then
            print '(a, i0)', 'gk_tube_plasma: no run on the card, status ', st
            error stop 1
        end if
        do n = 1, species
            call gk_gpu_put(card%g(n), 0, x(n)%q, st)
            if (st /= 0) error stop 'gk_gpu_put'
        end do
        open (newunit=ub, file=trim(out)//'.balance.dat', status='replace', action='write')
        write (ub, '(a)') '# t W dW/dt drive filter viscosity ends collisions'
        open (newunit=uk, file=trim(out)//'.qky.dat', status='replace', action='write')
        write (uk, '(a)') '# t, heat flux per k_y, species after species'
        open (newunit=up, file=trim(out)//'.phi2.dat', status='replace', action='write')
        write (up, '(a, i0, a, i0, a)') '# t, <|phi|^2> for ', p%s(1)%nky, ' k_y, for ', p%s(1)%nkx, ' k_x in the order of the transform'
    end if
    if (phi_out) then
        open (newunit=uf, file=trim(out)//'.phi.bin', status='replace', access='stream', action='write')
        write (uf) p%s(1)%nz, p%s(1)%nkx, p%s(1)%nky
        call gk_plasma_fields(p, x)
        write (uf) 0.0_dp, p%s(1)%phi
    end if
    open (newunit=uq, file=trim(out)//'.q.dat', status='replace', action='write')
    write (uq, '(a)') '# gk_tube_plasma input:'
    write (uq, nml=plasma)
    write (uq, '(a)') '# t dt, heat flux per species, particle flux per species, W'
    t = 0; total = 0; samples = 0
    call system_clock(c0, ticks)
    do while (t < t_max - 1e-9_dp)
        t_next = (samples + 1)*dt_out
        if (gpu) then
            call gk_gpu_group_advance(card, t, t_next, steps, dt, st)
            if (st == 0) call gk_gpu_group_diagnose(card, p, dt, sums, st)
            if (st /= 0) error stop 'card'
            total = total + steps
            heat = sums%q; particles = sums%gamma; energy = sum(sums%w)
            write (ub, '(f12.4, 7es16.8)') t, energy, sum(sums%total), sum(sums%drive), sum(sums%filter), sum(sums%viscosity), &
                sum(sums%ends), sum(sums%collisions)
            write (uk, '(f12.4, *(es12.4))') t, (sums(n)%q_ky, n=1, species)
            write (up, '(f12.4, *(es12.4))') t, sums(1)%phi2_ky, sums(1)%phi2_kx
            p%s(1)%phi = sums(1)%phi
        else
            do while (t < t_next - 1e-9_dp)
                dt = gk_plasma_dt(p, x)
                step = min(dt, t_next - t)
                call gk_plasma_step(p, x, step, dt)
                t = t + step; total = total + 1
            end do
            call gk_plasma_energy(p, x, h, energy, heat)
            do n = 1, species
                heat(n) = gk_nl_heat_flux(p%s(n), particles(n))
            end do
        end if
        samples = samples + 1
        if (energy /= energy) error stop 'gk_tube_plasma: NaN'
        if (phi_out) write (uf) t, p%s(1)%phi
        write (uq, '(f12.4, *(es16.8))') t, dt, heat, particles, energy
        if (t >= t_avg) series = reshape([series, heat, particles], [2*species, size(series, 2) + 1])
        if (mod(samples, 20) /= 0) cycle
        flush (uq)
        call system_clock(c1)
        rate = real(c1 - c0, dp)/ticks/total
        write (output_unit, '(a, f9.2, a, *(es12.4))', advance='no') 't', t, '  Q', heat
        write (output_unit, '(a, es11.3, a, i9, a, f9.5)') '  dt', dt, '  steps', total, '  s/step', rate
        flush (output_unit)
    end do
    call system_clock(c1)
    write (output_unit, '(a, i9, a, f10.1, a)') 'steps', total, '  wall', real(c1 - c0, dp)/ticks, ' s'
    if (gpu) then
        write (output_unit, '(a, f8.1)') 'MB on the card', sum(card%g%bytes)/1e6_dp
        call gk_gpu_part(card)
    end if
    if (size(series, 2) < 5) stop
    do n = 1, 2*species
        call series_autocorrelation(series(n, :), mean, err, tau, ess)
        write (output_unit, '(a, i2, a, 2(a, f10.4), a, f8.3)') merge('heat flux    ', 'particle flux', n <= species), &
            merge(n, n - species, n <= species), ' over t >= t_avg', '', mean, ' +-', err, '  correlation time', tau*dt_out
    end do
end program gk_tube_plasma
