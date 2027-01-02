program test_profile_evolution
    !! Profiles in time against exact solutions, balances and derivatives (docs/profile-evolution.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_fluxes, inputs, terms, profile_mixture, profile_beam_t, profile_beams
    use milca_profile_evolution, only: profile_step_t, profile_step, profile_step_adjoint, &
        profile_begin, profile_blend, profile_content
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp
    real(dp), parameter :: r0 = 6.2_dp, a = 2, kappa = 1.7_dp, b0 = 5.3_dp, &
        shape = (1 + 1/kappa**2)/2/a**2 !! <|grad rho|^2>
    character(32) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('decay'); call decay()
    case ('pulse'); call pulse()
    case ('manufactured'); call manufactured()
    case ('balance'); call balance()
    case ('steady'); call steady()
    case ('derivatives'); call derivatives(.false.); call derivatives(.true.)
    case default; error stop 'unknown case'
    end select
contains
    pure type(profile_model_t) function quiet() result(m)
        !! No term
        m%stiffness_i = 0; m%stiffness_e = 0; m%residual_i = 0; m%residual_e = 0
        m%axisymmetric = 0; m%exchange = 0; m%bremsstrahlung = 0
    end function quiet

    subroutine empty(g, density, edge, input)
        type(profile_geometry_t), intent(in) :: g
        real(dp), intent(in) :: density, edge
        type(profile_input_t), intent(out) :: input
        allocate (input%heat_e(0:g%n), input%heat_i(0:g%n), input%loss(0:g%n), input%particles(0:g%n), &
            source=0.0_dp)
        allocate (input%density(0:g%n), source=density)
        input%edge_te = edge; input%edge_ti = edge
    end subroutine empty

    subroutine check_order(error, what)
        !! Each pair of cells and steps is twice the one before
        real(dp), intent(in) :: error(:)
        character(*), intent(in) :: what
        real(dp) :: ratio
        ratio = error(size(error) - 1)/error(size(error))
        print '(2a, *(es10.2))', what, ': relative errors ', error
        print '(a, f7.3)', '    last ratio ', ratio
        if (abs(ratio - 4) > 0.3_dp) error stop 'not of second order'
    end subroutine check_order

    subroutine decay()
        !! Lowest mode T - T_edge ~ J_0(j rho) exp(-t/tau), 1/tau = (2/3) chi <|grad rho|^2> j^2, and
        !! the density with D <|grad rho|^2> j^2 at no temperature gradient and no heat flux in sum
        real(dp), parameter :: j = 2.404825557695773_dp, chi(2) = [0.8_dp, 1.3_dp], d = 0.5_dp
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: time, error(3, 4), exact(3)
        integer :: level, n, k, i
        do level = 1, 4
            n = 10*2**level
            call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], n, 1.0_dp, g)
            call empty(g, 5.0e19_dp, 200.0_dp, input)
            model = quiet(); model%chi_e = chi(1); model%chi_i = chi(2)
            call profile_begin(g, input, 200 + 3000*bessel_j0(j*g%rho), 200 + 1000*bessel_j0(j*g%rho), &
                state)
            time = 1.5_dp/(chi(1)*shape*j**2)
            do k = 1, n/2
                call profile_step(g, model, input, input, time/(n/2), state)
                if (state%status /= 0) error stop 'no step'
            end do
            exact(:2) = [3000.0_dp, 1000.0_dp]*exp(-2*chi*shape*j**2*time/3)
            error(:2, level) = abs((exp(state%u(1:2, 0)) - 200)/exact(:2) - 1)
            ! Density alone
            input%solve_density = .true.; model = quiet(); model%diffusivity = d
            input%density = 1.0e19_dp*(1 + 3*bessel_j0(j*g%rho))
            call profile_begin(g, input, spread(200.0_dp, 1, n + 1), spread(200.0_dp, 1, n + 1), state)
            time = 1/(d*shape*j**2)
            do i = 1, n/2
                call profile_step(g, model, input, input, time/(n/2), state)
                if (state%status /= 0) error stop 'no step'
            end do
            exact(3) = 3*exp(-1.0_dp)
            error(3, level) = abs((exp(state%u(3, 0))/1.0e19_dp - 1)/exact(3) - 1)
        end do
        call check_order(error(1, :), 'electrons'); call check_order(error(2, :), 'ions')
        call check_order(error(3, :), 'density')
        if (maxval(error(:, 4)) > 1.0e-3_dp) error stop 'decay'
    end subroutine decay

    subroutine pulse()
        !! Uniform heating modulated in time: with k^2 = 3/2 i omega/(chi <|grad rho|^2>)
        !! T ~ [1 - I_0(k rho)/I_0(k)]/(3/2 i omega n). Amplitude and phase in the last period
        integer, parameter :: periods = 2
        real(dp), parameter :: chi = 1, n0 = 5.0e19_dp, p0 = 1.0e5_dp, swing = 0.3_dp, omega = 4.0_dp
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input, from, to
        type(profile_state_t) :: state
        complex(dp) :: k, full, exact(0:1), found(0:1)
        real(dp) :: error(2, 3), dt, t
        real(dp), allocatable :: warm(:, :)
        integer :: level, n, m, step
        k = sqrt(1.5_dp*(0, 1)*omega/(chi*shape))
        full = swing*p0/(1.5_dp*(0, 1)*omega*n0*qe)
        exact = full*(1 - [bessel_i0((0.0_dp, 0.0_dp)), &
            bessel_i0(k/2)]/bessel_i0(k))
        do level = 1, 3
            n = 20*2**level; m = 20*2**level; dt = 2*pi/(omega*m)
            call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], n, 1.0_dp, g)
            call empty(g, n0, 1000.0_dp, input)
            model = quiet(); model%chi_e = chi; model%chi_i = chi
            input%heat_e = p0; input%heat_i = p0
            call profile_solve(g, model, input, 3.0e3_dp, state)
            if (state%status /= 0) error stop 'start'
            ! Without transient, but for the error of the steps and the cells
            if (allocated(warm)) deallocate (warm)
            allocate (warm(3, 0:n), source=exp(state%u))
            call profile_begin(g, input, [(warm(1, step) + aimag(full*(1 &
                - bessel_i0(k*g%rho(step))/bessel_i0(k))), step=0, n)], warm(2, :), state)
            from = input; to = input; found = 0
            do step = 1, periods*m
                t = step*dt
                from%heat_e = p0*(1 + swing*sin(omega*(t - dt))); to%heat_e = p0*(1 + swing*sin(omega*t))
                call profile_step(g, model, from, to, dt, state)
                if (state%status /= 0) error stop 'no step'
                if (step > (periods - 1)*m) found = found + 2*(0, 1)*exp(-(0, 1)*omega*t) &
                    *exp(state%u(1, [0, n/2]))/m
            end do
            error(:, level) = abs(found/exact - 1)
        end do
        print '(a, 2f8.4, a, 2f8.4)', 'amplitude [keV] ', abs(exact)/1000, ', phase ', &
            atan2(aimag(exact), real(exact))
        call check_order(error(1, :), 'axis'); call check_order(error(2, :), 'half radius')
        if (maxval(error(:, 3)) > 2.0e-3_dp) error stop 'pulse'
    end subroutine pulse

    pure elemental complex(dp) function bessel_i0(z) result(f)
        complex(dp), intent(in) :: z
        complex(dp) :: term
        integer :: k
        term = 1; f = 1
        do k = 1, 200
            term = term*(z/(2*k))**2
            f = f + term
        end do
    end function bessel_i0

    pure function wanted(rho, t) result(s)
        !! T_e, T_i [eV], n [m^-3]
        real(dp), intent(in) :: rho, t
        real(dp) :: s(3)
        s = [300 + 4000*(1 - rho**2)**2*(1 + 0.4_dp*sin(3*t)) + 100*t, &
            500 + 3000*(1 - rho**2)*(1 - 0.3_dp*sin(2*t)), &
            5.0e19_dp*(1 - 0.6_dp*rho**2)*(1 + 0.3_dp*t**2)]
    end function wanted

    pure function wanted_flux(rho, t) result(f)
        !! rho times the fluxes of T_e, T_i, n
        real(dp), intent(in) :: rho, t
        real(dp), parameter :: h = 1.0e-3_dp
        real(dp) :: f(3), s(3), ds(3)
        s = wanted(rho, t)
        ds = slope(wanted(rho - 2*h, t), wanted(rho - h, t), wanted(rho + h, t), wanted(rho + 2*h, t), h)
        f(3) = -0.5_dp*ds(3)
        f(1) = -0.8_dp*s(3)*ds(1) + 2.5_dp*s(1)*f(3)
        f(2) = -1.3_dp*s(3)*ds(2) + 2.5_dp*s(2)*f(3)
        f = rho*f
    end function wanted_flux

    pure elemental real(dp) function slope(fa, fb, fc, fd, h)
        !! Exact for polynomials up to degree 4
        real(dp), intent(in) :: fa, fb, fc, fd, h
        slope = (fa - 8*fb + 8*fc - fd)/(12*h)
    end function slope

    pure function needed(rho, t) result(source)
        !! Source of the wanted state: change of 3/2 n T and n plus the divergence of the fluxes
        real(dp), intent(in) :: rho, t
        real(dp), parameter :: h = 1.0e-3_dp
        real(dp) :: source(3), x
        x = max(rho, 1.0e-2_dp) ! An even function of rho, whose flux is divided by rho
        source = slope(stored(x, t - 2*h), stored(x, t - h), stored(x, t + h), stored(x, t + 2*h), h) &
            + shape/x*slope(wanted_flux(x - 2*h, t), wanted_flux(x - h, t), wanted_flux(x + h, t), &
            wanted_flux(x + 2*h, t), h)
        source(1:2) = qe*source(1:2)
    end function needed

    pure function stored(rho, t) result(w)
        real(dp), intent(in) :: rho, t
        real(dp) :: w(3), s(3)
        s = wanted(rho, t)
        w = s(3)*[1.5_dp*s(1), 1.5_dp*s(2), 1.0_dp]
    end function stored

    subroutine manufactured()
        !! All three equations with the heat that particles carry and moving edge values
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: from, to
        type(profile_state_t) :: state
        real(dp), parameter :: time = 1
        real(dp) :: error(3, 4), exact(3)
        integer :: level, n, k, i, steps
        do level = 1, 4
            n = 10*2**level; steps = 5*2**level
            call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], n, 1.0_dp, g)
            model = quiet(); model%chi_e = 0.8_dp; model%chi_i = 1.3_dp; model%diffusivity = 0.5_dp
            call at_time(g, 0.0_dp, to)
            call profile_begin(g, to, [(get(1, g%rho(i), 0.0_dp), i=0, n)], &
                [(get(2, g%rho(i), 0.0_dp), i=0, n)], state)
            do k = 1, steps
                from = to
                call at_time(g, k*time/steps, to)
                call profile_step(g, model, from, to, time/steps, state)
                if (state%status /= 0) error stop 'no step'
            end do
            error(:, level) = 0
            do i = 0, n - 1
                exact = wanted(g%rho(i), time)
                error(:, level) = max(error(:, level), abs(exp(state%u(:, i))/exact - 1))
            end do
        end do
        call check_order(error(1, :), 'electrons'); call check_order(error(2, :), 'ions')
        call check_order(error(3, :), 'density')
        if (maxval(error(:, 4)) > 1.0e-3_dp) error stop 'manufactured'
    end subroutine manufactured

    subroutine at_time(g, t, input)
        type(profile_geometry_t), intent(in) :: g
        real(dp), intent(in) :: t
        type(profile_input_t), intent(out) :: input
        real(dp) :: s(3)
        integer :: j
        call empty(g, 1.0e19_dp, 300.0_dp, input)
        input%solve_density = .true.
        do j = 0, g%n
            s = needed(g%rho(j), t)
            input%heat_e(j) = s(1); input%heat_i(j) = s(2); input%particles(j) = s(3)
            input%density(j) = get(3, g%rho(j), t)
        end do
        input%edge_te = get(1, 1.0_dp, t); input%edge_ti = get(2, 1.0_dp, t)
    end subroutine at_time

    pure real(dp) function get(i, rho, t)
        integer, intent(in) :: i
        real(dp), intent(in) :: rho, t
        real(dp) :: s(3)
        s = wanted(rho, t); get = s(i)
    end function get

    subroutine reference(mixed, g, model, input)
        !! All terms at once in a burning plasma, mixed: with all isotopes and two beams
        logical, intent(in) :: mixed
        type(profile_geometry_t), intent(out) :: g
        type(profile_model_t), intent(out) :: model
        type(profile_input_t), intent(out) :: input
        type(profile_beam_t) :: beam(2)
        real(dp) :: local(0:20)
        call geometry_ellipse(r0, a, kappa, b0, [1.0_dp, -0.7_dp], 20, 0.9_dp, g)
        model%zeff = 1.6_dp; model%fuel = 1; model%cooling = 1.0e-36_dp; model%ohmic = .true.
        model%ripple = 1.0e-4_dp; model%harmonic = 0.5_dp; model%pinch = 0.5_dp
        model%chi_e = 0.1_dp; model%chi_i = 0.05_dp; model%diffusivity = 0.2_dp
        call empty(g, 9.0e19_dp, 3.0e3_dp, input)
        input%heat_e = 1.5e5_dp*exp(-(g%rho/0.35_dp)**2); input%heat_i = 0.6_dp*input%heat_e
        input%loss = 4.0e3_dp*g%rho**4
        input%particles = 1.0e19_dp*g%rho**2; input%solve_density = .true.
        input%edge_ti = 2.7e3_dp
        if (.not. mixed) return
        local = exp(-(g%rho/0.4_dp)**2); local = local/sum(local*g%volume)
        beam(1)%isotope = 2; beam(1)%energy = 300
        beam(2)%isotope = 3; beam(2)%energy = 120
        allocate (beam(1)%births(0:20), source=15.0e6_dp*local/(300*1.0e3_dp*qe))
        allocate (beam(2)%births(0:20), source=5.0e6_dp*local/(120*1.0e3_dp*qe))
        call profile_beams(input, beam)
        model%amount = [0.1_dp, 0.4_dp, 0.35_dp, 0.15_dp]; model%helium = 0.03_dp; model%zeff = 2
        call profile_mixture(model)
    end subroutine reference

    pure type(profile_input_t) function raised(input) result(more)
        type(profile_input_t), intent(in) :: input
        integer :: i
        more = input
        more%heat_e = 2*more%heat_e; more%particles = 1.5_dp*more%particles
        more%edge_te = 1.1_dp*more%edge_te; more%density = 1.05_dp*more%density
        if (.not. allocated(more%beam)) return
        do i = 1, size(more%beam)
            more%beam(i)%births = 0.5_dp*more%beam(i)%births
        end do
    end function raised

    subroutine balance()
        !! What a cell block gains is what its sources bring less what leaves through the last face
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: from, to, now
        type(profile_state_t) :: state, at
        type(profile_step_t) :: step
        real(dp), parameter :: dt = 0.2_dp, part = 1 - sqrt(0.5_dp)
        real(dp) :: flux(3, terms, 20), source(2, 0:20), dark, gain(3), come(3), error, weight, &
            by_hand(3), per_electron
        integer :: i, k
        call reference(.false., g, model, from)
        call profile_solve(g, model, from, 1.5e4_dp, state)
        if (state%status /= 0) error stop 'start'
        to = raised(from); error = 0
        do k = 1, 3
            call profile_step(g, model, from, to, dt, state, step)
            if (state%status /= 0) error stop 'no step'
            gain = sum(profile_content(g, model, to, step%u(:, :, 2)) &
                - profile_content(g, model, to, step%u(:, :, 0)), 2)
            ! 3/2 n T and n by hand, ions of hydrogen and one impurity of charge z: n_z = (Z_eff - 1)/(z (z - 1)) n_e
            associate (z => model%impurity_charge, v => g%volume(:19), u => step%u)
                per_electron = (z - model%zeff)/(z - 1) + (model%zeff - 1)/(z*(z - 1))
                by_hand = qe*[1.5_dp*sum(v*(exp(u(1, :19, 2) + u(3, :19, 2)) - exp(u(1, :19, 0) + u(3, :19, 0)))), &
                    1.5_dp*per_electron*sum(v*(exp(u(2, :19, 2) + u(3, :19, 2)) - exp(u(2, :19, 0) + u(3, :19, 0)))), &
                    sum(v*(exp(u(3, :19, 2)) - exp(u(3, :19, 0))))]
            end associate
            come = 0
            do i = 1, 2
                now = profile_blend(from, to, merge(part, 1.0_dp, i == 1))
                weight = dt*merge(1 - part, part, i == 1)
                call stage_state(step%u(:, :, i), at)
                call profile_fluxes(g, model, now, at, flux, source, dark)
                come(1:2) = come(1:2) + weight*(sum(source(:, :19), 2) - sum(flux(1:2, :, 20), 2))
                come(3) = come(3) + weight*qe*(sum(g%volume(:19)*now%particles(:19)) - sum(flux(3, :, 20)))
            end do
            error = max(error, maxval(abs(gain/come - 1)), maxval(abs(gain/by_hand - 1)))
            from = to
        end do
        print '(a, 3es12.3, a, es9.1)', 'gain [J, J, C] ', gain, ', relative defect ', error
        if (error > 1.0e-9_dp) error stop 'balance'
    end subroutine balance

    subroutine stage_state(u, at)
        !! Nodes from zero
        real(dp), intent(in) :: u(3, 0:20)
        type(profile_state_t), intent(inout) :: at
        if (allocated(at%u)) deallocate (at%u)
        allocate (at%u(3, 0:20), source=u)
    end subroutine stage_state

    subroutine steady()
        !! After a change of all sources the evolution ends at the steady state of profile_solve
        !! with its derivatives
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: from, to
        type(profile_state_t) :: state, wanted_state
        real(dp) :: error(2), dt
        integer :: k
        call reference(.false., g, model, from)
        call profile_solve(g, model, from, 1.5e4_dp, state)
        if (state%status /= 0) error stop 'start'
        to = raised(from)
        call profile_step(g, model, from, to, 0.1_dp, state)
        dt = 0.1_dp
        do k = 1, 40
            call profile_step(g, model, to, to, dt, state)
            if (state%status /= 0) error stop 'no step'
            dt = 1.4_dp*dt
        end do
        call profile_solve(g, model, to, 1.5e4_dp, wanted_state)
        if (wanted_state%status /= 0) error stop 'steady state'
        error = [maxval(abs(state%u - wanted_state%u)), maxval(abs(state%change - wanted_state%change))]
        print '(a, 2es9.1)', 'state and derivatives against the steady ones ', error
        if (error(1) > 1.0e-8_dp .or. error(2) > 1.0e-6_dp) error stop 'steady'
    end subroutine steady

    subroutine derivatives(mixed)
        !! Tangent of two steps against central differences, adjoint against tangent, adjoint in
        !! the sources of a node against differences
        logical, intent(in) :: mixed
        type(profile_geometry_t) :: g, other
        type(profile_model_t) :: model, m
        type(profile_input_t) :: input, d
        type(profile_state_t) :: state, moved, first
        type(profile_step_t) :: path(2)
        real(dp), parameter :: h = 1.0e-4_dp
        real(dp) :: u(3, 0:20, 2), seed(3, 0:19), start(3, 0:20), back(inputs), into(3, 0:19, 0:2), &
            unused(3, 0:19), forward(inputs), worst, apart, f, scale, want
        integer :: i, j, k
        call reference(mixed, g, model, input)
        call profile_solve(g, model, input, 1.5e4_dp, state)
        if (state%status /= 0) error stop 'start'
        start = state%u; first = state
        call run(g, model, input, state, path)
        seed = reshape([(sin(1.0_dp*i), i=1, 60)], [3, 20])
        do i = 1, inputs
            forward(i) = sum(seed*state%change(:, :19, i))
        end do
        worst = 0; unused = seed; back = 0; into = 0
        d = raised(input)
        call profile_step_adjoint(g, model, d, d, path(2), unused, back, into(:, :, 1), into(:, :, 2))
        call profile_step_adjoint(g, model, input, d, path(1), unused, back, into(:, :, 0), into(:, :, 1))
        apart = maxval(abs(back + [(sum(unused*first%change(:, :19, i)), i=1, inputs)] - forward))/maxval(abs(forward))
        do i = 1, inputs
            do k = 1, 2
                f = 1 + h*(2*k - 3)
                m = model; d = input; other = g
                select case (i)
                case (1); d%heat_e = f*d%heat_e
                case (2); d%heat_i = f*d%heat_i
                case (3); d%density = f*d%density; d%particles = f*d%particles
                case (4); d%edge_te = f*d%edge_te
                case (5); d%edge_ti = f*d%edge_ti
                case (6); m%limit_i = f*m%limit_i
                case (7); m%stiffness_i = f*m%stiffness_i
                case (8); m%limit_e = f*m%limit_e
                case (9); m%stiffness_e = f*m%stiffness_e
                case (10); m%residual_i = f*m%residual_i; m%residual_e = f*m%residual_e
                case (11); m%axisymmetric = f*m%axisymmetric
                case (12); m%ripple = f*m%ripple; m%harmonic = m%harmonic*sqrt(f)
                case (13); m%chi_e = f*m%chi_e; m%chi_i = f*m%chi_i; m%diffusivity = f*m%diffusivity
                case (14); m%exchange = f*m%exchange
                case (15); m%bremsstrahlung = f; m%cooling = f*m%cooling; d%loss = f*d%loss
                case (16); m%alpha_confined = f
                case (17); call geometry_ellipse(r0, a, kappa, b0*f, [1.0_dp, -0.7_dp], 20, 0.9_dp, other)
                case (18:21); m%amount(i - 17) = f*m%amount(i - 17); call profile_mixture(m)
                case (22); m%helium = f*m%helium
                case (23, 24)
                    if (.not. mixed) cycle
                    do j = 1, size(d%beam)
                        if (i == 23) d%beam(j)%births = f*d%beam(j)%births
                        if (i == 24) d%beam(j)%births = d%beam(j)%births/f
                        if (i == 24) d%beam(j)%energy = f*d%beam(j)%energy
                    end do
                end select
                call profile_solve(other, m, d, 0.0_dp, moved, start=start)
                if (moved%status /= 0) error stop 'start'
                deallocate (moved%change)
                call run(other, m, d, moved)
                u(:, :, k) = moved%u
            end do
            if (i >= 23 .and. .not. mixed) cycle
            scale = max(1.0e-2_dp, maxval(abs(state%change(:, :, i))))
            worst = max(worst, maxval(abs((u(:, :, 2) - u(:, :, 1))/(2*h) - state%change(:, :, i)))/scale)
        end do
        print '(a, l2, 2(a, es9.1))', 'mixture ', mixed, ': tangent against differences ', worst, &
            ', adjoint against tangent ', apart
        if (worst > 1.0e-5_dp .or. apart > 1.0e-10_dp) error stop 'derivatives'
        ! Heat of the ions and particles at node 7 at the time between both steps
        do j = 2, 3
            do k = 1, 2
                f = h*(2*k - 3)*merge(1.0e5_dp, 1.0e19_dp, j == 2)
                call profile_solve(g, model, input, 0.0_dp, moved, start=start)
                deallocate (moved%change)
                d = raised(input)
                if (j == 2) d%heat_i(7) = d%heat_i(7) + f
                if (j == 3) d%particles(7) = d%particles(7) + f
                call profile_step(g, model, input, d, 0.3_dp, moved)
                call profile_step(g, model, d, raised(input), 0.5_dp, moved)
                u(:, :, k) = moved%u
            end do
            want = sum(seed*(u(:, :19, 2) - u(:, :19, 1)))/(2*f)
            print '(a, es12.4, a, es9.1)', 'source of a node ', want, ', adjoint off by ', &
                into(j, 7, 1)/want - 1
            if (abs(into(j, 7, 1)/want - 1) > 1.0e-5_dp) error stop 'derivative in a source'
        end do
    end subroutine derivatives

    subroutine run(g, model, input, state, path)
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(inout) :: state
        type(profile_step_t), intent(out), optional :: path(2)
        type(profile_step_t) :: one
        call profile_step(g, model, input, raised(input), 0.3_dp, state, one)
        if (state%status /= 0) error stop 'no step'
        if (present(path)) path(1) = one
        call profile_step(g, model, raised(input), raised(input), 0.5_dp, state, one)
        if (state%status /= 0) error stop 'no step'
        if (present(path)) path(2) = one
    end subroutine run
end program test_profile_evolution
