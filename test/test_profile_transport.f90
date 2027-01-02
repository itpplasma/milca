program test_profile_transport
    !! Analytical limits, balances and derivatives of the steady profiles
    !! (docs/profile-transport.md). All cases in ellipses, where V' and <|grad rho|^2> are known.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse, geometry_chart
    use ideal_flux_charts, only: cylinder_t, rippled_t
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_adjoint, profile_observables, profile_fluxes, inputs, observables, &
        terms, profile_turbulence_t, profile_impurity_t, profile_mixture, &
        profile_beam_t, profile_beams, composition
    use milca_edge_cooling_rate, only: cooling_power_law
    use milca_fusion_reactivity_leaves, only: bosch_hale_reactivity
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837e-31_dp, &
        amu = 1.66053907e-27_dp, eps0 = 8.8541878e-12_dp
    real(dp), parameter :: r0 = 6.2_dp, a = 2, kappa = 1.7_dp, b0 = 5.3_dp
    character(32) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('parabola'); call parabola()
    case ('threshold'); call threshold()
    case ('neoclassical'); call neoclassical()
    case ('ripple'); call ripple()
    case ('exchange'); call exchange()
    case ('sources'); call sources()
    case ('balance'); call balance()
    case ('derivatives'); call derivatives(.false.); call derivatives(.true.)
    case ('order'); call order()
    case ('geometry'); call geometry()
    case ('kinetic'); call kinetic()
    case ('local'); call local()
    case ('impurity'); call impurity()
    case default; error stop 'unknown case'
    end select
contains
    pure type(profile_model_t) function quiet() result(m)
        !! No term
        m%stiffness_i = 0; m%stiffness_e = 0; m%residual_i = 0; m%residual_e = 0
        m%axisymmetric = 0; m%exchange = 0; m%bremsstrahlung = 0
    end function quiet

    subroutine uniform(g, heat_e, heat_i, density, edge, input)
        type(profile_geometry_t), intent(in) :: g
        real(dp), intent(in) :: heat_e, heat_i, density, edge
        type(profile_input_t), intent(out) :: input
        allocate (input%heat_e(0:g%n), source=heat_e)
        allocate (input%heat_i(0:g%n), source=heat_i)
        allocate (input%loss(0:g%n), input%particles(0:g%n), source=0.0_dp)
        allocate (input%density(0:g%n), source=density)
        input%edge_te = edge; input%edge_ti = edge
    end subroutine uniform

    subroutine reference(n, g, model, input)
        !! All terms at once in a burning plasma
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: g
        type(profile_model_t), intent(out) :: model
        type(profile_input_t), intent(out) :: input
        call geometry_ellipse(r0, a, kappa, b0, [1.0_dp, -0.7_dp], n, 0.9_dp, g)
        model%zeff = 1.6_dp; model%fuel = 1; model%cooling = 1.0e-36_dp; model%ohmic = .true.
        model%ripple = 1.0e-4_dp; model%harmonic = 0.5_dp; model%pinch = 0.5_dp
        model%chi_e = 0.1_dp; model%chi_i = 0.05_dp; model%diffusivity = 0.2_dp
        call uniform(g, 0.0_dp, 0.0_dp, 9.0e19_dp, 3.0e3_dp, input)
        input%heat_e = 1.5e5_dp*exp(-(g%rho/0.35_dp)**2); input%heat_i = 0.6_dp*input%heat_e
        input%loss = 4.0e3_dp*g%rho**4
        input%particles = 1.0e19_dp*g%rho**2; input%solve_density = .true.
        input%edge_ti = 2.7e3_dp
    end subroutine reference

    subroutine solve(g, model, input, state, centre)
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(out) :: state
        real(dp), intent(in) :: centre
        call profile_solve(g, model, input, centre, state)
        if (state%status /= 0) error stop 'no steady state'
    end subroutine solve

    subroutine parabola()
        !! T = T_edge + P minor^2 (1 - rho^2)/(4 n chi c), c = (1 + 1/kappa^2)/2
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: exact(0:20), c, error
        model = quiet(); model%chi_e = 0.8_dp; model%chi_i = 1.3_dp
        call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], 20, 1.0_dp, g)
        call uniform(g, 1.0e5_dp, 2.0e5_dp, 5.0e19_dp, 200.0_dp, input)
        call solve(g, model, input, state, 5.0e3_dp)
        c = (1 + 1/kappa**2)/2
        exact = 200 + 1.0e5_dp*a**2/(4*5.0e19_dp*0.8_dp*c*qe)*(1 - g%rho**2)
        error = maxval(abs(exp(state%u(1, :))/exact - 1))
        exact = 200 + 2.0e5_dp*a**2/(4*5.0e19_dp*1.3_dp*c*qe)*(1 - g%rho**2)
        error = max(error, maxval(abs(exp(state%u(2, :))/exact - 1)))
        print '(a, es9.1, a, i0)', 'parabola: relative error ', error, ', steps ', state%steps
        if (error > 1.0e-10_dp) error stop 'parabola'
    end subroutine parabola

    pure type(profile_impurity_t) function trace(n, fraction, charge, mass, l0, m) result(heavy)
        !! Uniform density over n_e, cooling factor l0 (T_e/eV)^m
        integer, intent(in) :: n
        real(dp), intent(in) :: fraction, charge, mass, l0, m
        heavy%atom = cooling_power_law(l0, m)
        heavy%mass = mass
        allocate (heavy%fraction(0:n), source=fraction)
        allocate (heavy%charge(0:n), source=charge)
        allocate (heavy%pick(0:n), source=1.0e4_dp)
    end function trace

    subroutine impurity()
        !! Carbon once by model%zeff and model%cooling, once as impurity of the nodes, and the
        !! radiated power of a cooling factor that depends on T_e
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state, other
        real(dp), parameter :: fraction = 0.02_dp, l0 = 3.0e-34_dp
        real(dp) :: flux(3, terms, 20), source(2, 0:20), radiated, bare, error(4), want, main, ions, pair, &
            zeff
        real(dp), parameter :: mc2 = 510998.95_dp
        integer :: k
        call reference(20, g, model, input)
        ! The cooling factor of an impurity of the nodes contains its bremsstrahlung
        model%bremsstrahlung = 0
        model%zeff = 1 + 30*fraction; model%cooling = fraction*l0
        call solve(g, model, input, state, 1.5e4_dp)
        model%zeff = 1; model%cooling = 0
        input%impurity = trace(20, fraction, 6.0_dp, 12.0_dp, l0, 0.0_dp)
        call solve(g, model, input, other, 1.5e4_dp)
        error(1) = maxval(abs(other%u - state%u))
        input%impurity = trace(20, 1.0e-4_dp, 45.0_dp, 183.84_dp, 1.0e-29_dp, -0.7_dp)
        call solve(g, model, input, state, 1.5e4_dp)
        ! Shifted by one node, the state is refused
        deallocate (input%impurity%pick)
        allocate (input%impurity%pick(21), source=1.0e4_dp)
        call profile_solve(g, model, input, 1.5e4_dp, other)
        if (other%status == 0) error stop 'impurity of shifted nodes'
        input%impurity = trace(20, 1.0e-4_dp, 45.0_dp, 183.84_dp, 1.0e-29_dp, -0.7_dp)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        want = sum([(g%volume(k)*1.0e-33_dp*exp(2*state%u(3, k) - 0.7_dp*state%u(1, k)), k=0, 20)])
        input%impurity%atom = cooling_power_law(1.0e-60_dp, 0.0_dp)
        call profile_fluxes(g, model, input, state, flux, source, bare)
        error(2) = abs((radiated - bare)/want - 1)
        error(3) = want/radiated
        ! What the impurity itself does not radiate is the bremsstrahlung at the other ions
        model%bremsstrahlung = 1; model%zeff = 1
        call composition(model, main, ions, pair, zeff, input, [0])
        call solve(g, model, input, state, 1.5e4_dp)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        model%bremsstrahlung = 0
        call profile_fluxes(g, model, input, state, flux, source, bare)
        want = 0
        do k = 0, 20
            associate (t => exp(state%u(1, k)), n => exp(state%u(3, k)))
                ! Svensson (1982) as in (P3) of docs/profile-transport.md
                want = want + g%volume(k)*5.35e-37_dp*n**2*sqrt(t/1000)*(main*(1 + 1.78_dp &
                    *(t/mc2)**1.34_dp) + 2.12_dp*t/mc2*(1 + 1.1_dp*t/mc2 + (t/mc2)**2 &
                    - 1.25_dp*(t/mc2)**2.5_dp))
            end associate
        end do
        error(4) = abs((radiated - bare)/want - 1)
        print '(a, 4es10.2)', 'equal impurities, radiated power, its share, bremsstrahlung: ', error
        if (error(1) > 1.0e-9_dp .or. error(2) > 1.0e-9_dp .or. error(4) > 1.0e-3_dp) &
            error stop 'impurity'
    end subroutine impurity

    subroutine threshold()
        !! Stiff limit: T_e = T_edge exp(limit a (1 - rho)/R) and T_i with (1 + T_i/T_e) in the
        !! threshold, where 1/T_i' integrates to a logistic law at uniform T_e. The distance to the
        !! limit falls with the inverse stiffness.
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: distance(2), y(0:40), c, previous(3, 0:40)
        integer :: k, branch
        real(dp) :: error(2, 2)
        call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], 40, 1.0_dp, g)
        call uniform(g, 1.0e5_dp, 1.0e5_dp, 5.0e19_dp, 3.0e3_dp, input)
        do branch = 1, 2
            do k = 1, 2
                model = quiet(); model%width = 1.0e-6_dp
                if (branch == 1) then
                    model%stiffness_e = 1.0e4_dp*10**k; model%chi_i = 1
                    call solve(g, model, input, state, 1.0e4_dp)
                    distance(k) = maxval(abs(state%u(1, :) - log(3.0e3_dp) &
                        - model%limit_e*a/r0*(1 - g%rho)))
                else
                    ! Uniform T_e: y' = -c y (1 + y), y = T_i/T_e, gives y/(1 + y) = exp(-c rho) k
                    input%heat_e = 0
                    model%stiffness_i = 1.0e4_dp*10**k; model%chi_e = 1.0e6_dp
                    model%electron_share = 0; model%limit_shear = 0
                    ! From the edge temperature, then from the weaker stiffness
                    if (k == 1) then
                        ! A start above the edge temperature can run away along the rising threshold
                        call profile_solve(g, model, input, 4.5e3_dp, state)
                        if (state%status == 0 .and. maxval(state%u(2, :)) > log(1.0e5_dp)) &
                            error stop 'ions run away and pass for a steady state'
                        call solve(g, model, input, state, 3.0e3_dp)
                    else
                        call profile_solve(g, model, input, 0.0_dp, state, previous)
                        if (state%status /= 0) error stop 'no steady state of the ions'
                    end if
                    ! An erratic path takes hundreds of steps, as many as rounding decides
                    if (state%steps > 100) error stop 'erratic path to the steady state'
                    previous = state%u
                    c = model%limit_i*a/r0
                    y = 0.5_dp*exp(c*(1 - g%rho)); y = y/(1 - y)
                    distance(k) = maxval(abs(exp(state%u(2, :) - state%u(1, :))/y - 1))
                end if
            end do
            error(:, branch) = distance
        end do
        print '(a, 2es10.2)', 'electrons at the threshold, stiffness 1e5 and 1e6: ', error(:, 1)
        print '(a, 2es10.2)', 'ions at the threshold:                              ', error(:, 2)
        if (error(2, 1) > 1.0e-4_dp .or. any(error(:, 2) > 1.0e-3_dp)) error stop 'threshold'
        if (abs(error(1, 1)/error(2, 1) - 10) > 0.5_dp) error stop 'approach to the threshold'
    end subroutine threshold

    subroutine local()
        !! Turbulence linear in the gradients: every flux against its definition with the gradients of
        !! the solution, and the profile at large stiffness, where the gradients are the given ones
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        type(profile_turbulence_t) :: law
        real(dp), parameter :: slope(3, 3) = reshape([0.3_dp, 0.9_dp, 0.8_dp, 0.5_dp, 4.0_dp, &
            0.2_dp, 2.0_dp, 0.7_dp, 0.1_dp], [3, 3]) !! by gradients of n, T_i, T_e
        real(dp) :: flux(3, terms, 40), source(2, 0:40), radiated, x(3), y(3), t(3), expected(3), &
            error(4), power
        integer :: k
        call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], 40, 1.0_dp, g)
        call uniform(g, 1.0e5_dp, 0.7e5_dp, 5.0e19_dp, 3.0e3_dp, input)
        input%particles = 1.0e19_dp; input%solve_density = .true.
        allocate (law%unit(40), law%at(3, 40), law%value(3, 40), law%slope(3, 3, 40))
        do k = 1, 40
            law%unit(k) = 4*pi**2*r0*kappa*(k - 0.5_dp)/40/(a*b0**2)
            law%at(:, k) = [0.6_dp, 2.0_dp, 3.0_dp]*(k - 0.5_dp)/40
            law%value(:, k) = [1.0_dp, 2.0_dp, 0.1_dp]*(k - 0.5_dp)/40
            law%slope(:, :, k) = slope
        end do
        model = quiet()
        input%turbulence = law
        call solve(g, model, input, state, 6.0e3_dp)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        error = 0
        do k = 1, 40
            x = (state%u([3, 2, 1], k - 1) - state%u([3, 2, 1], k))*40
            t = (exp(state%u(:, k - 1)) + exp(state%u(:, k)))/2
            y = law%value(:, k) + matmul(slope, x - law%at(:, k))
            ! n T_e c_s (rho_s/a)^2 V', in W and 1/s
            power = law%unit(k)*t(3)*t(1)*sqrt(model%mass*amu/qe)*sqrt(t(1))
            expected = [qe*t(1)*power*y(1), qe*t(1)*power*y(2), power*y(3)]
            error(:3) = max(error(:3), abs(flux(:, 1, k)/expected - 1))
        end do
        do k = 1, 40
            law%slope(:, :, k) = 1.0e7_dp*slope
        end do
        input%turbulence = law
        input%solve_density = .false.
        do k = 0, 40
            input%density(k) = 5.0e19_dp*exp(0.3_dp*(1 - g%rho(k)**2))
        end do
        call solve(g, model, input, state, 6.0e3_dp)
        error(4) = maxval(abs(state%u(:2, 0) - log(3.0e3_dp) - [1.5_dp, 1.0_dp]))
        print '(a, 4es10.2)', 'fluxes of T_e, T_i, n and stiff profile: ', error
        if (maxval(error(:3)) > 1.0e-8_dp .or. error(4) > 1.0e-4_dp) error stop 'local law'
    end subroutine local

    subroutine ripple()
        !! Electrons and ions under uniform heating lose all of it by the ripple, here in the 1/nu regime. With eps_eff^(3/2)
        !! in proportion to S = 1 + c rho^2, lambda(T, n) S dT/drho ~ rho, so that T is a function of the integral of
        !! rho/S up to the edge alone. T(rho) is then that of S = 1 at rho', edge^2 - rho'^2 = ln(S(edge)/S(rho))/c
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: uniformly, shaped
        real(dp), parameter :: c = 8, edge = 0.9_dp
        real(dp) :: same, x, error(2), effect(2)
        integer :: i, j, k, m, n
        model = quiet(); model%ripple = 1.0e-2_dp; model%harmonic = 1.0e3_dp
        do m = 1, 2
            n = 200*m
            call geometry_ellipse(r0, a, kappa, b0, [1.0_dp], n, edge, g)
            call uniform(g, 2.0e5_dp, 1.0e7_dp, 5.0e19_dp, 5.0e3_dp, input)
            call solve(g, model, input, uniformly, 1.0e4_dp)
            input%ripple = [(1 + c*((j - 0.5_dp)*edge/n)**2, j=1, n)]
            call solve(g, model, input, shaped, 1.0e4_dp)
            error(m) = 0
            do j = n/10, n
                same = sqrt(edge**2 - log((1 + c*edge**2)/(1 + c*g%rho(j)**2))/c)*n/edge
                k = min(int(same), n - 1)
                ! T^(9/2) is almost linear in rho^2
                x = (same**2 - k**2)/(2*k + 1)
                do i = 1, 2
                    error(m) = max(error(m), abs(shaped%u(i, j) - log((1 - x)*exp(4.5_dp*uniformly%u(i, k)) &
                        + x*exp(4.5_dp*uniformly%u(i, k + 1)))/4.5_dp))
                end do
            end do
            effect = uniformly%u(:2, 0) - shaped%u(:2, 0)
        end do
        print '(a, 2es9.1, a, 2f6.3)', 'ripple growing outwards, error of ln T on 200 and 400 cells ', error, &
            ', change of ln T_e(0), ln T_i(0) ', effect
        if (any(effect < 0.1_dp)) error stop 'the ripple has no effect'
        if (error(2) > 1.0e-4_dp) error stop 'ripple'
    end subroutine ripple

    subroutine neoclassical()
        !! No turbulence. Banana limit chi = 0.66 q^2 rho_i^2 nu_i/eps^1.5 (1 + 2.85 sqrt(eps) ...)
        !! and collisional limit 1.60 q^2 rho_i^2 nu_i, rho_i^2 = 2 m T/(e B)^2
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp), parameter :: thin = 0.02_dp
        real(dp) :: flux(3, terms, 40), source(2, 0:40), radiated, chi(2), t, n, nu, step, eps, x
        integer :: regime
        model = quiet(); model%axisymmetric = 1; model%chi_e = 1
        do regime = 1, 2
            call geometry_ellipse(r0, thin*r0, 1.0_dp, b0, [0.5_dp], 40, 1.0_dp, g)
            n = merge(1.0e16_dp, 1.0e22_dp, regime == 1)
            t = merge(1.0e4_dp, 30.0_dp, regime == 1)
            call uniform(g, 0.0_dp, merge(1.0e-1_dp, 1.0e4_dp, regime == 1), n, t, input)
            call solve(g, model, input, state, t)
            call profile_fluxes(g, model, input, state, flux, source, radiated)
            t = exp((state%u(2, 39) + state%u(2, 40))/2)
            nu = n*(30 - log(n)/2 + 1.5_dp*log(t))*qe**4/(12*pi**1.5_dp*eps0**2 &
                *sqrt(2.5_dp*amu)*(qe*t)**1.5_dp)
            step = 4*2*2.5_dp*amu*qe*t/(qe*b0)**2
            eps = thin*39.5_dp/40
            x = sqrt(eps)
            chi(regime) = flux(2, 4, 40)/(qe*n*(exp(state%u(2, 39)) - exp(state%u(2, 40))) &
                *g%area(40)*40)
            if (regime == 1) chi(1) = chi(1)/(step*nu/eps**1.5_dp &
                *(0.66_dp + 1.88_dp*x - 1.54_dp*eps))
            if (regime == 2) chi(2) = chi(2)/(1.6_dp*step*nu)
        end do
        print '(a, 2f9.4)', 'ion conductivity over the banana and the collisional limit: ', chi
        if (abs(chi(1) - 1) > 0.02_dp .or. abs(chi(2) - 1) > 0.05_dp) error stop 'neoclassical'
        if (abs(sum(source(2, :39))/flux(2, 4, 40) - 1) > 1.0e-9_dp) error stop 'heat flux'
    end subroutine neoclassical

    subroutine exchange()
        !! Equal temperatures at strong exchange, and the classical rate at a weak one
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: flux(3, terms, 20), source(2, 0:20), radiated, gap(2), rate, tau, te, ti, n
        integer :: k
        model = quiet(); model%chi_e = 1; model%chi_i = 1
        call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], 20, 1.0_dp, g)
        n = 5.0e19_dp
        call uniform(g, 1.0e5_dp, 0.0_dp, n, 1.0e3_dp, input)
        do k = 1, 2
            model%exchange = 1.0e4_dp*10**k
            call solve(g, model, input, state, 5.0e3_dp)
            gap(k) = maxval(abs(state%u(1, :19) - state%u(2, :19)))
        end do
        print '(a, 2es10.2)', 'ln(T_e/T_i) at 1e5 and 1e6 times the exchange: ', gap
        if (gap(2) > 1.0e-3_dp .or. abs(gap(1)/gap(2) - 10) > 0.3_dp) error stop 'strong exchange'
        model%exchange = 1
        call solve(g, model, input, state, 5.0e3_dp)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        te = exp(state%u(1, 3)); ti = exp(state%u(2, 3))
        ! Braginskii: 3 m_e n (T_e - T_i)/(m_i tau_e), tau_e = 3.44e5 T^1.5/(n lnL) s, cm^-3, eV
        tau = 3.44e5_dp*te**1.5_dp/(n*1.0e-6_dp*(31.3_dp - log(n)/2 + log(te)))
        rate = 3*me*n*qe*(te - ti)/(2.5_dp*amu*tau)
        print '(a, f9.5)', 'exchange over that of the NRL formulary: ', &
            source(2, 3)/g%volume(3)/rate
        if (abs(source(2, 3)/g%volume(3)/rate - 1) > 0.01_dp) error stop 'exchange'
    end subroutine exchange

    subroutine sources()
        !! Flat profiles at very large diffusivity: the powers are the volume times those of the
        !! 0-D balance, P_fusion with the reactivity of Bosch and Hale. The alpha power splits as
        !! the numerical integral over the slowing down.
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp), parameter :: t = 1.2e4_dp, n = 1.0e20_dp
        ! At ions and between electrons from the cross sections of test_model_pairs [W m^3]
        real(dp), parameter :: bremsstrahlung_12 = 1.87786e-36_dp + 9.33e-38_dp
        real(dp) :: value(observables), change(observables, inputs), reactivity, volume, alpha
        real(dp) :: flux(3, terms, 20), source(2, 0:20), radiated, share, y, top, speed, logs
        real(dp), parameter :: helium = 4.0015_dp, hbar = 1.054571817e-34_dp
        integer :: k
        model = quiet(); model%chi_e = 1.0e8_dp; model%chi_i = 1.0e8_dp
        model%fuel = 1; model%bremsstrahlung = 1; model%cooling = 1.0e-35_dp
        call geometry_ellipse(r0, a, kappa, b0, [0.5_dp], 20, 1.0_dp, g)
        call uniform(g, 0.0_dp, 0.0_dp, n, t, input)
        call solve(g, model, input, state, t)
        call profile_observables(g, model, input, state, value, change)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        ! Bosch and Hale 1992, table VII, cm^3/s
        call bosch_hale_reactivity(t/1000, 1.17302e-9_dp, 1.51361e-2_dp, 7.51886e-2_dp, &
            4.60643e-3_dp, 1.35e-2_dp, -1.0675e-4_dp, 1.366e-5_dp, 34.3827_dp, 1124656.0_dp, &
            reactivity)
        reactivity = reactivity*1.0e-6_dp
        volume = 2*pi**2*r0*a**2*kappa
        alpha = n**2/4*reactivity*3.52e6_dp*qe*volume
        ! Critical energy on deuterium and tritium, Coulomb logarithm of the ions with the wave
        ! length hbar/(2 m v) of the alpha particle and an ion of 2.5 u
        speed = sqrt(2*3.52e6_dp*qe/(helium*amu))
        logs = log(2*helium*2.5_dp/(helium + 2.5_dp)*amu*speed/hbar*sqrt(eps0*t/(n*qe))) &
            /(31.3_dp - log(sqrt(n)/t))
        top = 3.52e6_dp/(t*helium*amu/me*(0.75_dp*sqrt(pi)*me/amu*logs &
            *(1/2.0141_dp + 1/3.0160_dp)/2)**(2.0_dp/3))
        share = 0
        do k = 1, 4000
            y = top*(k - 0.5_dp)/4000
            share = share + 1/(1 + y**1.5_dp)/4000
        end do
        print '(a, 5f10.6)', 'volume, alpha power, stored energy, radiation, ion share: ', &
            sum(g%volume)/volume, value(6)/alpha, value(4)/(3*n*t*qe*volume), &
            radiated/(volume*n**2*(bremsstrahlung_12 + 1.0e-35_dp)), &
            sum(source(2, :))/value(6)/share
        if (abs(sum(g%volume)/volume - 1) > 1.0e-12_dp) error stop 'volume'
        if (abs(value(6)/alpha - 1) > 1.0e-5_dp) error stop 'alpha power'
        ! 17.59 MeV per reaction, 3.52 of them in the alpha particle
        if (abs(value(5)/value(6)*3.52_dp/17.59_dp - 1) > 1.0e-12_dp) error stop 'fusion power'
        if (abs(value(4)/(3*n*t*qe*volume) - 1) > 1.0e-5_dp) error stop 'stored energy'
        ! The law is 0.2 % off, and a sixth of the power here
        if (abs(radiated/(volume*n**2*(bremsstrahlung_12 + 1.0e-35_dp)) - 1) > 4.0e-4_dp) &
            error stop 'radiation'
        if (abs(sum(source(2, :))/value(6)/share - 1) > 1.0e-5_dp) error stop 'ion share'
    end subroutine sources

    subroutine balance()
        !! Sources inside the last face equal the fluxes through it to rounding, with every term
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: flux(3, terms, 40), source(2, 0:40), radiated, error(3), value(observables), &
            change(observables, inputs), loss
        integer :: i
        call reference(40, g, model, input)
        call solve(g, model, input, state, 1.5e4_dp)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        call profile_observables(g, model, input, state, value, change)
        do i = 1, 2
            error(i) = sum(source(i, :39)) - sum(flux(i, :, 40))
        end do
        error(3) = sum(g%volume(:39)*input%particles(:39)) - sum(flux(3, :5, 40))
        error(:2) = error(:2)/value(6)
        error(3) = error(3)/sum(g%volume*input%particles)
        loss = sum(flux(:2, :, 40)) + sum(source(:, 40)) + radiated
        print '(a, 4es9.1, a, i0)', 'balance of electrons, ions, particles, power: ', error, &
            loss/value(6) - 1, ', steps ', state%steps
        print '(7(1x, a, f9.3))', 'T_e', value(1)/1000, 'T_i', value(2)/1000, 'n', &
            value(3)/1.0e19_dp, 'P_fus/MW', value(5)/1.0e6_dp, 'P/MW', value(6)/1.0e6_dp, &
            'tau', value(7)
        if (maxval(abs(error)) > 1.0e-9_dp) error stop 'balance'
        if (abs(loss/value(6) - 1) > 1.0e-9_dp) error stop 'total power'
        print '(a, 6f8.3)', 'terms in the middle, electrons: ', flux(1, :, 20)/value(6), &
            'ions:                           ', flux(2, :, 20)/value(6)
        if (minval(abs(flux(1, [1, 2, 3, 5, 6], 20)))/value(6) < 1.0e-3_dp &
            .or. minval(abs(flux(2, [1, 3, 4, 5, 6], 20)))/value(6) < 1.0e-3_dp) &
            error stop 'a term is missing'
    end subroutine balance

    subroutine derivatives(mixed)
        !! Tangent of all observables against central differences, adjoint against tangent. mixed:
        !! with all isotopes of the fuel, helium ash, every reaction, beams of D and T and a ripple growing outwards
        logical, intent(in) :: mixed
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model, m
        type(profile_input_t) :: input, d
        type(profile_state_t) :: state
        real(dp), parameter :: h = 1.0e-4_dp
        real(dp) :: value(observables), change(observables, inputs), v(observables, 2), error, &
            other(observables, inputs), seed(3, 0:19), back(inputs), heat(2, 0:19), worst, forth, f
        real(dp) :: before(3, 0:20)
        integer :: i, k, j
        call reference(20, g, model, input)
        if (mixed) call mix(g, model, input)
        if (mixed) input%ripple = [(1 + 8*((i - 0.5_dp)*g%edge/20)**2, i=1, 20)]
        input%impurity = trace(20, 1.0e-4_dp, 45.0_dp, 183.84_dp, 1.0e-32_dp, -0.7_dp)
        call solve(g, model, input, state, 1.5e4_dp)
        call profile_observables(g, model, input, state, value, change)
        before = state%u; worst = 0
        do i = 1, inputs
            do k = 1, 2
                f = 1 + h*(2*k - 3)
                m = model; d = input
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
                case (12); m%ripple = f*m%ripple
                    m%harmonic = m%harmonic*sqrt(f)
                case (13); m%chi_e = f*m%chi_e; m%chi_i = f*m%chi_i
                    m%diffusivity = f*m%diffusivity
                case (14); m%exchange = f*m%exchange
                case (15); m%bremsstrahlung = f; m%cooling = f*m%cooling; d%loss = f*d%loss
                    d%impurity%atom%fit(1, :) = d%impurity%atom%fit(1, :) + log10(f)
                case (16); m%alpha_confined = f
                case (17); call geometry_ellipse(r0, a, kappa, b0*f, [1.0_dp, -0.7_dp], 20, &
                    0.9_dp, g)
                case (18:21); m%amount(i - 17) = f*m%amount(i - 17); call profile_mixture(m)
                case (22); m%helium = f*m%helium
                case (23, 24)
                    if (.not. mixed) cycle
                    ! The births of a given power fall with the energy
                    do j = 1, size(d%beam)
                        if (i == 23) d%beam(j)%births = f*d%beam(j)%births
                        if (i == 24) d%beam(j)%births = d%beam(j)%births/f
                        if (i == 24) d%beam(j)%energy = f*d%beam(j)%energy
                    end do
                end select
                call profile_solve(g, m, d, 0.0_dp, state, start=before)
                if (state%status /= 0) error stop 'no steady state'
                call profile_observables(g, m, d, state, v(:, k), other)
                v(5, k) = v(5, k)*m%alpha_confined
            end do
            if (i > 22 .and. .not. mixed) cycle
            if (i == 17) call geometry_ellipse(r0, a, kappa, b0, [1.0_dp, -0.7_dp], 20, 0.9_dp, g)
            error = maxval(abs(log(v(:, 2)/v(:, 1))/log((1 + h)/(1 - h)) - change(:, i)))
            worst = max(worst, error)
            print '(i3, 7f9.4, es10.1)', i, change(:, i), error
        end do
        if (worst > 1.0e-5_dp) error stop 'tangent'
        call reference(20, g, model, input)
        if (mixed) call mix(g, model, input)
        input%impurity = trace(20, 1.0e-4_dp, 45.0_dp, 183.84_dp, 1.0e-32_dp, -0.7_dp)
        call solve(g, model, input, state, 1.5e4_dp)
        seed = 0; seed(1, 0) = 1; seed(2, 7) = -2; seed(3, 11) = 0.5_dp
        call profile_adjoint(g, model, input, state, seed, back, heat)
        error = 0
        do i = 1, inputs
            forth = sum(seed*state%change(:, :19, i))
            error = max(error, abs(forth - back(i)))
        end do
        ! Heating of the nodes: a uniform relative change of the electron heating is input 1
        forth = abs(sum(heat(1, :)*input%heat_e(:19)) - back(1))
        print '(a, 2es10.1)', 'adjoint against tangent, inputs and heating of the nodes: ', error, &
            forth
        if (max(error, forth) > 1.0e-9_dp) error stop 'adjoint'
        ! Only the ratios of the amounts count
        error = maxval(abs(sum(change(:, 18:21), 2)))
        print '(a, es10.1)', 'all amounts of the fuel together: ', error
        if (error > 1.0e-12_dp) error stop 'scale of the amounts'
    end subroutine derivatives

    subroutine mix(g, model, input)
        !! Two beams of 15 and 5 MW, whose ions are up to a fifth of their isotope
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(inout) :: model
        type(profile_input_t), intent(inout) :: input
        type(profile_beam_t) :: beam(2)
        real(dp) :: shape(0:20)
        shape = exp(-(g%rho/0.4_dp)**2); shape = shape/sum(shape*g%volume)
        beam(1)%isotope = 2; beam(1)%energy = 300
        beam(2)%isotope = 3; beam(2)%energy = 120
        allocate (beam(1)%births(0:20), source=15.0e6_dp*shape/(300*1.0e3_dp*qe))
        allocate (beam(2)%births(0:20), source=5.0e6_dp*shape/(120*1.0e3_dp*qe))
        call profile_beams(input, beam)
        model%amount = [0.1_dp, 0.4_dp, 0.35_dp, 0.15_dp]; model%helium = 0.03_dp; model%zeff = 2
        call profile_mixture(model)
    end subroutine mix

    subroutine order()
        !! Second order in the distance of the nodes
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: value(observables, 4), change(observables, inputs), ratio(2)
        integer :: k
        do k = 1, 4
            call reference(20*2**k, g, model, input)
            ! The corner of the threshold and eps^(-3/2) at the axis would hide the order
            model%width = 1; model%axisymmetric = 0; model%ripple = 0
            call solve(g, model, input, state, 1.5e4_dp)
            call profile_observables(g, model, input, state, value(:, k), change)
        end do
        ratio = (value(1:2, 2) - value(1:2, 1))/(value(1:2, 3) - value(1:2, 2))
        print '(a, 4f10.6)', 'central T_e over the finest: ', value(1, :)/value(1, 4)
        print '(a, 2f8.3)', 'ratio of successive changes: ', ratio
        if (any(abs(ratio - 4) > 0.6_dp)) error stop 'order'
    end subroutine order

    subroutine geometry()
        !! Averages from a chart: a cylinder against concentric circles, and turning ellipses with
        !! the half axes 1.15 rho and 0.85 rho in two field periods, V = 6 pi^2 1.15 0.85 rho^2
        type(cylinder_t) :: tokamak
        type(rippled_t) :: stellarator
        type(profile_geometry_t) :: chart, circles
        real(dp), parameter :: edge = 0.9_dp, small = 0.7_dp, safety = 1.2_dp, mu0 = 4.0e-7_dp*pi
        real(dp) :: error(6), volume, slope, q(80), j(80)
        integer :: status
        tokamak%a = small; tokamak%r0 = 3; tokamak%profile = 8; tokamak%safety = [safety, 0.8_dp]
        call geometry_chart(tokamak, 1, 2.0_dp, 3.0_dp, 80, edge, chart, status)
        if (status /= 0) error stop 'chart of the cylinder'
        call geometry_ellipse(3.0_dp, small, 1.0_dp, 2.0_dp, [1.0_dp], 80, edge, circles)
        associate (x => (small*(chart%rho(1:) - edge/160)/0.8_dp)**2)
            q = safety*(1 + x)
        end associate
        associate (x => (small*chart%rho(1:)/0.8_dp)**2)
            j = 2*2/(mu0*3*safety*(1 + x)**2)
        end associate
        error = [maxval(abs(chart%volume/circles%volume - 1)), &
            maxval(abs(chart%area/circles%area - 1)), &
            maxval(abs(chart%radius/circles%radius - 1)), &
            maxval(abs(chart%slope/circles%slope - 1)), maxval(abs(chart%q/q - 1)), &
            maxval(abs(abs(chart%current(1:))/j - 1))]
        print '(a, 6es9.1)', 'cylinder, volume, area, r, slope, q, current: ', error
        if (maxval(error) > 1.0e-2_dp) error stop 'cylinder'
        call geometry_chart(stellarator, 2, 1.0_dp, 3.0_dp, 80, edge, chart, status)
        if (status /= 0) error stop 'chart of the turning ellipses'
        volume = 6*pi**2*1.15_dp*0.85_dp*edge**2
        slope = 2*volume/edge**2*(edge/160)
        error(1) = sum(chart%volume)/volume - 1
        error(2) = chart%area(1)/slope/((1/1.15_dp**2 + 1/0.85_dp**2)/2) - 1
        print '(a, 2es9.1)', 'turning ellipses, volume, <|grad rho|^2>: ', error(:2)
        if (abs(error(1)) > 1.0e-3_dp .or. abs(error(2)) > 1.0e-3_dp) error stop 'turning ellipses'
    end subroutine geometry

    subroutine kinetic()
        !! Factors of a drift-kinetic solver act on the collisional fluxes as factors in the laws
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state, other
        call reference(20, g, model, input)
        allocate (input%kinetic(2, 20), source=1.7_dp)
        call solve(g, model, input, state, 1.5e4_dp)
        deallocate (input%kinetic)
        model%axisymmetric = 1.7_dp; model%ripple = 1.7_dp*model%ripple
        model%harmonic = sqrt(1.7_dp)*model%harmonic
        call solve(g, model, input, other, 1.5e4_dp)
        print '(a, es9.1)', 'factors of the kinetic fluxes against the laws: ', &
            maxval(abs(state%u - other%u))
        if (maxval(abs(state%u - other%u)) > 1.0e-10_dp) error stop 'kinetic factors'
        if (maxval(abs(state%change - other%change)) > 1.0e-7_dp) error stop 'its derivatives'
    end subroutine kinetic
end program test_profile_transport
