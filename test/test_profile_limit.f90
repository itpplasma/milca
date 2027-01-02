program test_profile_limit
    !! Largest density with a steady state against solutions of an initial value problem, known
    !! derivatives, limits solved anew and the evolution in time (docs/density-limit.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_cooling_rate, only: cooling_t, cooling_power_law, cooling_species, &
        cooling_rate_smooth, COOLING_CORONAL
    use milca_profile_evolution, only: profile_step
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_limit, only: profile_limit_t, profile_limit, profile_dense, LIMIT_FOUND, &
        LIMIT_NONE
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, inputs
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp
    real(dp), parameter :: r0 = 5.5_dp, a = 0.5_dp, kappa = 1.3_dp, b0 = 2.5_dp, &
        shape = (1 + 1/kappa**2)/2/a**2 !! <|grad rho|^2>
    integer, parameter :: HEAT_E = 1, EDGE_E = 4, PRESCRIBED = 13, RADIATION = 15, points = 4000
    !> Plasma of heated: diffusivity [m^2/s], edge [eV], heating [W/m^3], carbon over electrons
    real(dp), parameter :: chi = 1, edge = 30, heat = 2.0e5_dp, f = 0.02_dp
    type(cooling_t) :: carbon
    character(32) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('cylinder'); call cylinder()
    case ('heated'); call heated()
    case ('layer'); call layer()
    case ('none'); call none()
    case ('derivatives')
        call derivatives(0.0_dp)
        ! Ions that leave before coronal equilibrium, whose radiation depends on the density
        call derivatives(5.0e-3_dp)
    case ('passage'); call passage()
    case default; error stop 'unknown case'
    end select
contains
    pure type(profile_model_t) function quiet() result(m)
        !! No term
        m%stiffness_i = 0; m%stiffness_e = 0; m%residual_i = 0; m%residual_e = 0
        m%axisymmetric = 0; m%exchange = 0; m%bremsstrahlung = 0
    end function quiet

    subroutine plasma(n, density, heat, edge, atom, fraction, g, input)
        !! Uniform density and heating [W/m^3] of the electrons
        integer, intent(in) :: n
        real(dp), intent(in) :: density, heat, edge, fraction
        type(cooling_t), intent(in) :: atom
        type(profile_geometry_t), intent(out) :: g
        type(profile_input_t), intent(out) :: input
        call geometry_ellipse(r0, a, kappa, b0, [0.9_dp], n, 1.0_dp, g)
        allocate (input%heat_e(0:n), source=heat)
        allocate (input%heat_i(0:n), input%loss(0:n), input%particles(0:n), source=0.0_dp)
        allocate (input%density(0:n), source=density)
        input%edge_te = edge; input%edge_ti = edge
        allocate (input%impurity)
        input%impurity%atom = atom; input%impurity%mass = 12
        allocate (input%impurity%fraction(0:n), source=fraction)
        allocate (input%impurity%charge(0:n), source=6.0_dp)
    end subroutine plasma

    subroutine report(limit, want)
        type(profile_limit_t), intent(in) :: limit
        integer, intent(in) :: want
        if (limit%status == want) return
        print '(a, i0, a, i0)', 'status ', limit%status, ' after steps ', limit%steps
        error stop 'limit'
    end subroutine report

    real(dp) function emden(p) result(top)
        !! Largest c with a solution of y'' + y'/x = c y^-p, y(1) = 1. All solutions are
        !! y(x) = w(b x)/w(b) with w'' + w'/s = w^-p, w(0) = 1, so that c = b^2 w(b)^-(p+1)
        real(dp), intent(in) :: p
        real(dp), parameter :: h = 1.0e-4_dp
        real(dp) :: w(2), k(2, 4), s, value(3)
        integer :: i
        ! w = 1 + s^2/4 next to the axis
        s = h; w = [1 + h**2/4, h/2]; value = 0
        do i = 1, 100000
            k(:, 1) = emden_slope(s, w, p)
            k(:, 2) = emden_slope(s + h/2, w + h/2*k(:, 1), p)
            k(:, 3) = emden_slope(s + h/2, w + h/2*k(:, 2), p)
            k(:, 4) = emden_slope(s + h, w + h*k(:, 3), p)
            w = w + h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4)); s = s + h
            value = [value(2:), s**2*w(1)**(-p - 1)]
            if (value(3) < value(2)) exit
        end do
        top = value(2)
    end function emden

    pure function emden_slope(s, w, p) result(d)
        real(dp), intent(in) :: s, w(2), p
        real(dp) :: d(2)
        d = [w(2), w(1)**(-p) - w(2)/s]
    end function emden_slope

    subroutine cylinder()
        !! No heating, radiation ~ T^-p: chi n <|grad rho|^2> (rho T')'/rho = n^2 f l0 T^-p
        real(dp), parameter :: p = 2, chi = 1.5_dp, edge = 100, density = 1.0e19_dp, f = 0.01_dp, &
            l0 = 1.0e-29_dp
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_limit_t) :: limit
        real(dp) :: top, exact, error(3), want(inputs)
        integer :: k
        top = emden(p)
        ! Largest voltage of a round membrane between electrodes, Pelesko and Bernstein (2002)
        print '(a, f10.6)', 'largest c for p = 2, published 0.789: ', top
        if (.not. abs(top - 0.789_dp) < 6.0e-4_dp) error stop 'published value'
        exact = top*chi*qe*shape*edge**(p + 1)/(f*l0)
        model = quiet(); model%chi_e = chi; model%chi_i = chi
        do k = 1, 3
            call plasma(20*2**k, density, 0.0_dp, edge, cooling_power_law(l0, -p), f, g, input)
            call profile_limit(g, model, input, edge, limit, 1.0e6_dp)
            call report(limit, LIMIT_FOUND)
            error(k) = limit%factor*density/exact - 1
        end do
        print '(a, 3es11.3, a, f6.3)', 'limit over the exact one - 1: ', error, ', ratio ', error(2)/error(3)
        want = 0; want(RADIATION) = -1; want(PRESCRIBED) = 1; want(EDGE_E) = p + 1
        print '(a, 2es10.2)', 'error of the derivatives, impurity: ', maxval(abs(limit%change - want)), &
            abs(limit%impurity + 1)
        if (.not. (abs(error(2)/error(3) - 4) < 0.1_dp .and. abs(error(3)) < 1.0e-3_dp)) &
            error stop 'order'
        if (.not. (maxval(abs(limit%change - want)) < 1.0e-6_dp .and. abs(limit%impurity + 1) &
            < 1.0e-5_dp)) error stop 'derivatives'
    end subroutine cylinder

    subroutine heated()
        !! Uniform heating and carbon. The reference integrates from the axis outwards. The density has
        !! a maximum over T_e(0) for the hot plasma and a larger one for a plasma near the edge
        !! temperature, which the hot one becomes in a jump
        real(dp), parameter :: density = 2.0e19_dp
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_limit_t) :: limit
        real(dp) :: hot, cool, error(2, 3)
        integer :: k, status
        call cooling_species('C', carbon, status)
        hot = largest(100.0_dp, 3.0e3_dp); cool = largest(35.0_dp, 60.0_dp)
        print '(a, 2es13.5)', 'integration from the axis: ', hot, cool
        model = quiet(); model%chi_e = chi; model%chi_i = chi
        do k = 1, 3
            call plasma(50*2**k, density, heat, edge, carbon, f, g, input)
            call profile_limit(g, model, input, 2.0e3_dp, limit)
            call report(limit, LIMIT_FOUND)
            error(:, k) = [limit%first*density/hot, limit%factor*density/cool] - 1
            print '(i5, 2es13.5, f9.2, i5, 2es11.2)', g%n, limit%first*density, limit%factor*density, &
                exp(limit%state%u(1, 0)), limit%steps, error(:, k)
        end do
        ! Half of the steps of the reference change it by less than 1e-7
        if (.not. (all(abs(error(1, :)) < [1.0e-5_dp, 1.0e-6_dp, 1.0e-6_dp]) .and. &
            all(abs(error(2, :)) < [3.0e-5_dp, 1.0e-5_dp, 3.0e-6_dp]))) error stop 'heated'
    end subroutine heated

    real(dp) function largest(coldest, hottest)
        !! Largest density over the temperature on the axis between both, by the golden section
        real(dp), intent(in) :: coldest, hottest
        real(dp), parameter :: golden = (sqrt(5.0_dp) - 1)/2
        real(dp) :: x(4), y(4)
        integer :: k
        x = log(coldest) + [0.0_dp, 1 - golden, golden, 1.0_dp]*log(hottest/coldest)
        y = [density_of(exp(x(1))), density_of(exp(x(2))), density_of(exp(x(3))), density_of(exp(x(4)))]
        do k = 1, 32
            if (y(2) > y(3)) then
                x = [x(1), x(3) - golden*(x(3) - x(1)), x(2), x(3)]
                y = [y(1), density_of(exp(x(2))), y(2), y(3)]
            else
                x = [x(2), x(3), x(2) + golden*(x(4) - x(2)), x(4)]
                y = [y(2), y(3), density_of(exp(x(3))), y(4)]
            end if
        end do
        largest = maxval(y)
    end function largest

    real(dp) function density_of(centre)
        !! Density with which the temperature falls from centre to that of the edge at rho = 1
        real(dp), intent(in) :: centre
        real(dp) :: low, high
        integer :: i
        low = 1.0e17_dp; high = 1.0e22_dp
        do i = 1, 45
            density_of = sqrt(low*high)
            if (outer(centre, density_of) > edge) then
                high = density_of
            else
                low = density_of
            end if
        end do
    end function density_of

    real(dp) function outer(centre, n)
        !! T at rho = 1, or 0 if it falls below that of the edge before
        real(dp), intent(in) :: centre, n
        real(dp) :: t(2), k(2, 4), rho, h
        integer :: i
        h = 1.0_dp/points
        t = [centre, 0.0_dp]; rho = 0
        do i = 1, points
            k(:, 1) = slope(rho, t, n)
            k(:, 2) = slope(rho + h/2, t + h/2*k(:, 1), n)
            k(:, 3) = slope(rho + h/2, t + h/2*k(:, 2), n)
            k(:, 4) = slope(rho + h, t + h*k(:, 3), n)
            t = t + h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4)); rho = rho + h
            outer = t(1)
            if (outer > 2*centre) return
            if (outer < edge) then
                outer = 0
                return
            end if
        end do
    end function outer

    function slope(rho, t, n) result(d)
        !! T' and rho T' = -rho q with (rho T')' = -rho S
        real(dp), intent(in) :: rho, t(2), n
        real(dp) :: d(2), rate, unused
        call cooling_rate_smooth(carbon, max(t(1), 1.0_dp), COOLING_CORONAL, rate, unused)
        d(1) = merge(t(2)/max(rho, 1.0e-30_dp), 0.0_dp, rho > 0)
        d(2) = -rho*(heat - n**2*f*rate)/(n*chi*qe*shape)
    end function slope

    subroutine layer()
        !! Radiation ~ T^-3 in a thin layer at the edge. It carries all heat away if
        !! q^2 = 2 chi n^3 f e int L dT from T_edge on, q = heat a/2 in a circle, up to T_edge/T(0).
        !! This is the limit of uniform heating. With narrow heating no heat crosses the edge from
        !! there on, and the limit follows closely
        real(dp), parameter :: l0 = 1.0e-27_dp, warm = 20, density = 1.0e19_dp, width = 0.3_dp
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_limit_t) :: limit
        real(dp) :: exact, error(2, 3), small(2, 3), q, power, form(0:800)
        integer :: k
        model = quiet(); model%chi_e = chi; model%chi_i = chi
        do k = 1, 3
            power = 1.0e4_dp*4.0_dp**(k - 1)
            call plasma(800, density, power, warm, cooling_power_law(l0, -3.0_dp), f, g, input)
            q = power/(2*sqrt(shape))
            exact = (q**2/(2*chi*f*qe*l0*warm**(-2)/2))**(1/3.0_dp)
            call profile_limit(g, model, input, 2.0e3_dp, limit, 1.0e6_dp)
            call report(limit, LIMIT_FOUND)
            error(1, k) = limit%factor*density/exact - 1
            small(1, k) = warm/exp(limit%state%u(1, 0))
            form = exp(-(g%rho/width)**2); form = form/sum(form*g%volume)*power*sum(g%volume)
            input%heat_e(:) = form
            call profile_limit(g, model, input, 2.0e3_dp, limit, 1.0e6_dp)
            call report(limit, LIMIT_FOUND)
            error(2, k) = limit%dark*density/exact - 1
            small(2, k) = warm/exp(limit%state%u(1, 0))
            print '(a, es10.2, 2f10.5, f8.4, f10.5)', 'heating, limit over the layer - 1, T_edge/T(0), '// &
                'narrow: limit over the layer, all radiated - 1: ', power, error(1, k), small(1, k), &
                limit%factor*density/exact, error(2, k)
        end do
        if (.not. (all(abs(error) < spread(small(1, :), 1, 2)) .and. all(abs(error(:, 2:)) < 0.8_dp*abs(error(:, :2))))) &
            error stop 'layer'
    end subroutine layer

    subroutine none()
        !! Heat and no radiation: a steady state at every density
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_limit_t) :: limit
        call plasma(20, 1.0e19_dp, 1.0e5_dp, 50.0_dp, cooling_power_law(1.0e-60_dp, 0.0_dp), 0.01_dp, &
            g, input)
        model = quiet(); model%chi_e = 1; model%chi_i = 1
        call profile_limit(g, model, input, 2.0e3_dp, limit, 50.0_dp)
        call report(limit, LIMIT_NONE)
        if (limit%factor < 50) error stop 'search ended early'
    end subroutine none

    subroutine reference(n, g, model, input)
        !! All terms of a stellarator of middle size with carbon
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: g
        type(profile_model_t), intent(out) :: model
        type(profile_input_t), intent(out) :: input
        type(cooling_t) :: atom
        integer :: status
        call cooling_species('C', atom, status)
        call plasma(n, 4.0e19_dp, 0.0_dp, 60.0_dp, atom, 0.02_dp, g, input)
        input%heat_e = 4.0e5_dp*exp(-(g%rho/0.4_dp)**2); input%heat_i = 0.3_dp*input%heat_e
        input%density(:) = 4.0e19_dp*(1 - 0.6_dp*g%rho**4)
        model%ripple = 1.0e-3_dp; model%harmonic = 0.5_dp; model%chi_e = 0.5_dp; model%chi_i = 0.3_dp
        model%mass = 1; model%width = 0.5_dp
    end subroutine reference

    subroutine derivatives(residence)
        !! Derivatives of the limit against limits at changed inputs
        real(dp), intent(in) :: residence !! of carbon [s]
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model, m
        type(profile_input_t) :: input, d
        type(profile_limit_t) :: limit, moved
        real(dp), parameter :: h = 1.0e-3_dp
        integer, parameter :: which(*) = [1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 17, 0]
        real(dp) :: top(2), f, error, worst
        integer :: i, j, k
        call reference(60, g, model, input)
        input%impurity%residence = residence
        call profile_limit(g, model, input, 2.0e3_dp, limit)
        call report(limit, LIMIT_FOUND)
        print '(a, f9.5, a, es10.3)', 'factor ', limit%factor, ', passage [s] ', limit%passage
        worst = 0
        do j = 1, size(which)
            i = which(j)
            do k = 1, 2
                f = 1 + h*(2*k - 3)
                m = model; d = input
                select case (i)
                case (0); d%impurity%fraction(:) = f*d%impurity%fraction
                case (1); d%heat_e(:) = f*d%heat_e
                case (2); d%heat_i(:) = f*d%heat_i
                case (4); d%edge_te = f*d%edge_te
                case (5); d%edge_ti = f*d%edge_ti
                case (6); m%limit_i = f*m%limit_i
                case (7); m%stiffness_i = f*m%stiffness_i
                case (8); m%limit_e = f*m%limit_e
                case (9); m%stiffness_e = f*m%stiffness_e
                case (10); m%residual_i = f*m%residual_i; m%residual_e = f*m%residual_e
                case (11); m%axisymmetric = f*m%axisymmetric
                case (12); m%ripple = f*m%ripple; m%harmonic = m%harmonic*sqrt(f)
                case (13); m%chi_e = f*m%chi_e; m%chi_i = f*m%chi_i
                case (14); m%exchange = f*m%exchange
                case (15); m%bremsstrahlung = f
                    d%impurity%atom%fit(1, :) = d%impurity%atom%fit(1, :) + log10(f)
                case (17); call geometry_ellipse(r0, a, kappa, b0*f, [0.9_dp], 60, 1.0_dp, g)
                end select
                call profile_limit(g, m, d, 2.0e3_dp, moved)
                call report(moved, LIMIT_FOUND)
                top(k) = moved%factor
            end do
            if (i == 17) call geometry_ellipse(r0, a, kappa, b0, [0.9_dp], 60, 1.0_dp, g)
            if (i == 0) then
                f = limit%impurity
            else
                f = limit%change(i)
            end if
            error = abs(log(top(2)/top(1))/log((1 + h)/(1 - h)) - f)
            worst = max(worst, error)
            print '(i3, f10.5, es10.1)', i, f, error
        end do
        if (.not. worst < 1.0e-5_dp) error stop 'derivatives'
    end subroutine derivatives

    subroutine passage()
        !! From the state at the limit, a density above it by the part d is left after
        !! passage/(2 sqrt(d)) and a time that does not depend on d. Below the limit the plasma
        !! settles in the steady state
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input, now
        type(profile_limit_t) :: limit
        type(profile_state_t) :: state, steady
        real(dp), parameter :: above(3) = [1.0e-3_dp, 2.5e-4_dp, 6.25e-5_dp]
        real(dp) :: time(3), dt, before, after, ratio(2)
        integer :: k, j
        call reference(60, g, model, input)
        call profile_limit(g, model, input, 2.0e3_dp, limit)
        call report(limit, LIMIT_FOUND)
        do k = 1, 3
            now = profile_dense(input, limit%factor*(1 + above(k)))
            state%u = limit%state%u
            dt = limit%passage/(2*sqrt(above(k)))/400
            time(k) = 0; after = 0
            do j = 1, 4000
                before = after
                call profile_step(g, model, now, now, dt, state)
                if (state%status /= 0) error stop 'time step'
                after = maxval(limit%state%u(1, :) - state%u(1, :))
                if (after > 0.1_dp) exit
                time(k) = time(k) + dt
            end do
            if (j > 4000) error stop 'no collapse above the limit'
            time(k) = time(k) + dt*(0.1_dp - before)/(after - before)
        end do
        ratio = (time(2:) - time(:2))/(limit%passage/2*(1/sqrt(above(2:)) - 1/sqrt(above(:2))))
        print '(a, 3f9.4, a, 2f9.5)', 'time to the collapse [s]: ', time, ', differences over theory: ', ratio
        ! The next term of the theory is smaller by the root of the distance
        if (.not. (abs(ratio(2) - 1) < 0.02_dp .and. abs(ratio(2) - 1) < 0.6_dp*abs(ratio(1) - 1))) &
            error stop 'time of the collapse'
        now = profile_dense(input, limit%factor*1.01_dp)
        state%u = limit%state%u
        ! The cold front crosses the cells much faster
        dt = 1.0e-3_dp; before = 0
        do j = 1, 20000
            call profile_step(g, model, now, now, dt, state)
            if (state%status == 0) then
                before = before + dt; dt = min(1.2_dp*dt, 1.0e-2_dp)
            else
                dt = dt/4; state%status = 0
            end if
            if (before > 5) exit
        end do
        print '(a, 2f10.3)', 'T_e(0) at the limit and after 5 s 1 % above it [eV]: ', &
            exp(limit%state%u(1, 0)), exp(state%u(1, 0))
        if (.not. (before > 5 .and. state%u(1, 0) < limit%state%u(1, 0) - log(10.0_dp))) &
            error stop 'collapse'
        now = profile_dense(input, limit%factor*(1 - above(1)))
        state%u = limit%state%u
        do j = 1, 200
            call profile_step(g, model, now, now, limit%passage, state)
            if (state%status /= 0) error stop 'time step below the limit'
        end do
        call profile_solve(g, model, now, 2.0e3_dp, steady)
        if (steady%status /= 0) error stop 'steady state below the limit'
        print '(a, es9.1, f8.4)', 'below the limit: difference from the steady state, its distance: ', &
            maxval(abs(state%u - steady%u)), steady%u(1, 0) - limit%state%u(1, 0)
        if (.not. maxval(abs(state%u - steady%u)) < 1.0e-6_dp) error stop 'steady state'
    end subroutine passage
end program test_profile_limit
