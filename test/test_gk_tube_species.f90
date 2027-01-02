!> Flux tube with kinetic ions and electrons and with fluctuations of phi and A (milca_gk_tube_species):
!! the derivatives of the nonlinear right-hand side, tangent against central differences and adjoint
!! against the pairing, the free energy that the bracket, streaming and drifts may not change, the screening of a
!! potential that alternates from point to point against a finer line, and the
!! complex frequency of the Cyclone case against the roots of the integral equation on the line
!! (milca_gk_line), without magnetic fluctuations, with them, and as a kinetic ballooning mode. Electrons
!! have 1/25 of the ion mass in both, which an explicit step can follow. The same with fast helium 3, 3 % of
!! the density and 9 times as hot, that replaces thermal ions.
!! usage: test_gk_tube_species CBC32_EIK [NV NMU LINKS T_END]
program test_gk_tube_species
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_extend
    use milca_gk_line, only: gk_line_t, gk_species_t, gk_line_setup, gk_line_root
    use milca_gk_tube_gradient, only: gk_nl_real_lines, GK_PARAMETERS, GK_FPRIM, GK_TPRIM
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_segment
    use milca_gk_tube_species, only: gk_plasma_t, gk_state_t, gk_plasma_init, gk_plasma_rhs, gk_plasma_step, &
        gk_plasma_fields, gk_plasma_product, gk_plasma_energy, gk_plasma_jvp, gk_plasma_vjp
    implicit none
    real(dp), parameter :: electron_mass = 0.04_dp
    !> Ions, electrons, fast helium 3
    real(dp), parameter :: charge(3) = [1, -1, 2], mass(3) = [1.0_dp, electron_mass, 1.5_dp], &
        temperature(3) = [1, 1, 9], fprim(3) = 0.8_dp, tprim(3) = [2.49_dp, 2.49_dp, 4.0_dp], share = 0.03_dp
    type(gk_eik_t) :: e, x
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    complex(dp) :: w
    real(dp) :: t_end = 20
    integer :: st, nv = 16, nmu = 8, links = 7
    logical :: bad = .false.
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, 33, 32, g)
    if (command_argument_count() > 1) then
        call get_command_argument(2, path); read (path, *) nv
        call get_command_argument(3, path); read (path, *) nmu
        call get_command_argument(4, path); read (path, *) links
        call get_command_argument(5, path); read (path, *) t_end
    end if
    call derivatives()
    if (bad) error stop 'FAIL: derivatives or free energy'
    call alternating()
    if (bad) error stop 'FAIL: density that alternates from point to point'
    x = gk_eik_extend(e, links/2, 1)
    w = (0.2_dp, 0.2_dp)
    call frequency(0.3_dp, 0.0_dp, 2, w)
    call frequency(0.3_dp, 0.002_dp, 2, w)
    w = (0.7_dp, 0.3_dp)
    call frequency(0.3_dp, 0.015_dp, 2, w)
    ! The response of fast ions reaches further along the line: with 7 turns the end costs 1.2 %
    links = links + 2
    x = gk_eik_extend(e, links/2, 1)
    w = (0.5_dp, 0.3_dp)
    call frequency(0.3_dp, 0.002_dp, 3, w)
    if (bad) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    subroutine plasma(p, beta, species, nvel, nperp, nx, ny, y0, slopes, nonlinear)
        type(gk_plasma_t), intent(out) :: p
        real(dp), intent(in) :: beta, y0, slopes
        integer, intent(in) :: species, nvel, nperp, nx, ny
        logical, intent(in) :: nonlinear
        allocate (p%s(species))
        p%beta = beta
        p%s%nx = nx; p%s%ny = ny; p%s%nv = nvel; p%s%nmu = nperp; p%s%y0 = y0
        p%s%fprim = fprim(:species)*slopes; p%s%tprim = tprim(:species)*slopes
        p%s%nonlinear = nonlinear; p%s%par_fourier = .true.
        p%s%charge = charge(:species); p%s%mass = mass(:species); p%s%temperature = temperature(:species)
        p%s%density = density(species)
        call gk_plasma_init(p, g, st)
        if (st /= 0) error stop 'init'
    end subroutine plasma

    function density(species) result(n)
        integer, intent(in) :: species
        real(dp) :: n(species)
        n = 1
        if (species == 3) n = [1 - 2*share, 1.0_dp, share]
    end function density

    subroutine derivatives()
        type(gk_plasma_t) :: p
        type(gk_state_t), dimension(2) :: a, da, l, up, low, dr, al, h
        real(dp) :: dpar(GK_PARAMETERS, 2), bar(GK_PARAMETERS, 2), eps, left, right, error, size_r, energy, heat(2), drift
        integer :: n
        call plasma(p, 0.01_dp, 2, 8, 4, 10, 10, 10.0_dp, 1.0_dp, .true.)
        call noise(p, a, 1); call noise(p, da, 2); call noise(p, l, 3)
        dpar = 0; dpar(GK_FPRIM, :) = [0.3_dp, -0.1_dp]; dpar(GK_TPRIM, :) = [-0.2_dp, 0.4_dp]
        eps = 1e-5_dp
        do n = 1, 2
            up(n)%q = a(n)%q + eps*da(n)%q; low(n)%q = a(n)%q - eps*da(n)%q
        end do
        p%s%fprim = 0.8_dp + eps*dpar(GK_FPRIM, :); p%s%tprim = 2.49_dp + eps*dpar(GK_TPRIM, :)
        call gk_plasma_rhs(p, up, al)
        p%s%fprim = 0.8_dp - eps*dpar(GK_FPRIM, :); p%s%tprim = 2.49_dp - eps*dpar(GK_TPRIM, :)
        call gk_plasma_rhs(p, low, h)
        p%s%fprim = 0.8_dp; p%s%tprim = 2.49_dp
        call gk_plasma_jvp(p, a, da, dpar, dr)
        error = 0; size_r = 0
        do n = 1, 2
            error = max(error, maxval(abs((al(n)%q - h(n)%q)/(2*eps) - dr(n)%q)))
            size_r = max(size_r, maxval(abs(dr(n)%q)))
        end do
        left = gk_plasma_product(p, l, dr)
        call gk_plasma_vjp(p, a, l, al, bar)
        right = gk_plasma_product(p, al, da) + sum(bar*dpar)
        print '(2(a, es9.2))', 'tangent against differences', error/size_r, '   pairing', abs(left - right)/abs(left)
        if (error > 1e-8_dp*size_r .or. abs(left - right) > 1e-11_dp*abs(left)) bad = .true.
        ! without gradients and damping dW/dt = (h, rhs) = 0
        p%s%fprim = 0; p%s%tprim = 0; p%s%damp_ends = 0; p%s%nu_v = 0; p%s%nu_mu = 0; p%s%d_perp = 0
        call gk_plasma_energy(p, a, h, energy, heat)
        call gk_plasma_rhs(p, a, dr)
        drift = gk_plasma_product(p, h, dr)
        size_r = sqrt(gk_plasma_product(p, h, h)*gk_plasma_product(p, dr, dr))
        print '(a, es9.2)', 'free energy made by streaming, drifts and bracket', abs(drift)/size_r
        if (abs(drift) > 1e-12_dp*size_r) bad = .true.
    end subroutine derivatives

    !> Ion density cos(8 theta) on k_y = 0, which electrons screen along the line. On 16 points it is the mode that
    !> alternates from point to point, on 32 points it is resolved. The time average leaves the electrostatic limit of
    !> the Alfven wave out, which the start excites.
    subroutine alternating()
        real(dp) :: size_phi(2, 2)
        size_phi(:, 1) = screened(1); size_phi(:, 2) = screened(2)
        print '(2(a, 2es10.2))', 'phi of cos(8 theta) at the start and its time average after the electron transit, 32 points', size_phi(:, 1), &
            '   16 points', size_phi(:, 2)
        if (any(size_phi(2, :) > 0.05_dp*size_phi(1, :))) bad = .true.
    end subroutine alternating

    function screened(every) result(r)
        integer, intent(in) :: every
        real(dp) :: r(2), dt, t
        type(gk_nl_geometry_t) :: full
        type(gk_plasma_t) :: p
        type(gk_state_t) :: a(2)
        complex(dp), allocatable :: mean(:)
        integer :: n, i, k, samples
        full = g
        g%z = full%z(::every); g%bmag = full%bmag(::every); g%dbdz = full%dbdz(::every); g%grho = full%grho(::every)
        g%gds2 = full%gds2(::every); g%gds21 = full%gds21(::every); g%gds22 = full%gds22(::every)
        g%cvdrift = full%cvdrift(::every); g%gbdrift = full%gbdrift(::every)
        g%cvdrift0 = full%cvdrift0(::every); g%gbdrift0 = full%gbdrift0(::every)
        call plasma(p, 0.0_dp, 2, 16, 4, 4, 4, 10.0_dp, 0.0_dp, .false.)
        g = full
        do n = 1, 2
            allocate (a(n)%q(p%s(n)%nv, p%s(n)%nmu, p%s(n)%nz, p%s(n)%nkx, p%s(n)%nky))
            a(n)%q = 0
        end do
        do i = 2, p%s(1)%nkx
            do k = 1, p%s(1)%nz
                a(1)%q(:, :, k, i, 1) = p%s(1)%sf(:, :, k)*cos(8*full%z(1 + (k - 1)*every))
            end do
        end do
        call gk_plasma_fields(p, a)
        r(1) = norm2(abs(component(p)))
        dt = 1.0_dp/maxval(p%s%rate_lin); t = 0; samples = 0
        allocate (mean(p%s(1)%nkx)); mean = 0
        do while (t < 3.0_dp)
            call gk_plasma_step(p, a, dt)
            t = t + dt
            if (t < 0.5_dp) cycle
            call gk_plasma_fields(p, a)
            samples = samples + 1
            mean = mean + component(p)
        end do
        r(2) = norm2(abs(mean))/samples
    end function screened

    !> Part cos(8 theta) of phi per k_x. Its mean along the line is not screened
    function component(p) result(c)
        type(gk_plasma_t), intent(in) :: p
        complex(dp) :: c(p%s(1)%nkx)
        real(dp) :: wave(p%s(1)%nz)
        integer :: k
        wave = [(cos(8*(-1 + 2.0_dp*(k - 1)/p%s(1)%nz)*acos(-1.0_dp)), k=1, p%s(1)%nz)]
        c = matmul(wave, p%s(1)%phi(:, :, 1))/sum(wave**2)
    end function component

    !> Smooth state of every mode that belongs to real fields
    subroutine noise(p, a, seed)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(out) :: a(2)
        integer, intent(in) :: seed
        integer :: n, i, j, k, b
        do n = 1, 2
            associate (s => p%s(n))
                allocate (a(n)%q(s%nv, s%nmu, s%nz, s%nkx, s%nky))
                do j = 1, s%nky
                    do i = 1, s%nkx
                        do k = 1, s%nz
                            do b = 1, s%nmu
                                a(n)%q(:, b, k, i, j) = s%sf(:, b, k)*(1 + 0.3_dp*s%v*sin(1.0_dp*seed + n + k))* &
                                    exp(cmplx(0, sin(7.0_dp*seed + 3*i + 11*j + 2*n) + 0.2_dp*b*seed, dp))
                            end do
                        end do
                    end do
                end do
                a(n)%q(:, :, :, 1, 1) = 0
                call gk_nl_real_lines(s, a(n)%q)
            end associate
        end do
    end subroutine noise

    subroutine frequency(k, beta, species, start)
        real(dp), intent(in) :: k, beta
        integer, intent(in) :: species
        complex(dp), intent(inout) :: start
        complex(dp) :: coarse, fine, tube
        coarse = root(k, beta, species, 24, 12, 16, start)
        fine = root(k, beta, species, 36, 18, 20, coarse)
        tube = chain(k, beta, species)
        print '(i2, a, f4.1, a, f6.3, 2(a, 2f9.5), 2(a, f8.5))', species, ' species  k_y', k, '  beta', beta, '  line', fine, '  tube', tube, &
            '  difference', abs(tube - fine)/abs(fine), '  band of the line', abs(fine - coarse)/abs(fine)
        if (.not. abs(tube - fine) <= 0.01_dp*abs(fine)) bad = .true. ! also without a root
        start = fine
    end subroutine frequency

    complex(dp) function root(k, beta, species, trapped, passing, energies, start) result(w)
        real(dp), intent(in) :: k, beta
        integer, intent(in) :: species, trapped, passing, energies
        complex(dp), intent(in) :: start
        type(gk_line_t) :: t
        type(gk_species_t) :: s(species)
        complex(dp), allocatable :: phi(:)
        t%dl = (x%theta(2) - x%theta(1))/x%gradpar(1); t%beta = beta
        t%bmag = x%bmag; t%wave2 = x%gds2/x%bmag**2; t%curvature = x%cvdrift/2; t%gradb = x%gbdrift/2
        if (beta > 0) t%fields = 2
        call gk_line_setup(t, trapped, passing, energies)
        s%fprim = fprim(:species); s%tprim = tprim(:species); s%charge = charge(:species)
        s%mass = mass(:species); s%temperature = temperature(:species); s%density = density(species)
        s%fast = temperature(:species) > 1
        allocate (phi(size(x%theta)*t%fields))
        phi = 0; w = start
        call gk_line_root(t, s, k, 1e-8_dp, w, phi, st)
        if (st /= 0) print '(a, i3, 2f9.5)', 'no root, status', st, w
    end function root

    complex(dp) function chain(k, beta, species) result(w)
        real(dp), intent(in) :: k, beta
        integer, intent(in) :: species
        type(gk_plasma_t) :: p
        type(gk_state_t) :: a(species)
        complex(dp) :: now, before, sum_log
        real(dp) :: dt
        integer :: i, j, n, steps, first
        call plasma(p, beta, species, nv, nmu, 3*5*(links/2) + 1, 4, 1/k, 1.0_dp, .false.)
        do n = 1, species
            associate (s => p%s(n))
                allocate (a(n)%q(s%nv, s%nmu, s%nz, s%nkx, s%nky))
                a(n)%q = 0
                i = 1
                do while (s%left(i, 2) /= 0)
                    i = s%left(i, 2)
                end do
                do while (i /= 0)
                    do j = 1, s%nz
                        a(n)%q(:, :, j, i, 2) = s%charge*s%sf(:, :, j)*exp(-((s%kx(i)/k)**2*0.1_dp))
                    end do
                    i = s%right(i, 2)
                end do
            end associate
        end do
        dt = 1.5_dp/maxval(p%s%rate_lin); steps = ceiling(t_end/dt); first = 2*steps/3
        sum_log = 0; before = 0
        do n = 1, steps
            call gk_plasma_step(p, a, dt)
            if (n < first) cycle
            call gk_plasma_fields(p, a)
            now = p%s(1)%phi(p%s(1)%nz/2 + 1, 1, 2)
            if (n > first) sum_log = sum_log + log(now/before)
            before = now
        end do
        w = (0, 1)*sum_log/((steps - first)*dt)
    end function chain
end program test_gk_tube_species
