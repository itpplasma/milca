module ic_tail_cases
    ! Ions heated at their gyrofrequency: limit of Stix, energy, conserved quantities of the orbits,
    ! absorption of a Maxwellian against the susceptibility (docs/ion-cyclotron-tail.md, equation
    ! numbers from there).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ic_dielectric
    use milca_ic_tail
    implicit none
    private
    public :: isotropic, absorption, steady, anisotropic, moment, weights, converged, slopes
    type(ic_species_t), parameter :: electron = ic_species_t(-1.0_dp, IC_ME), &
        deuteron = ic_species_t(1.0_dp, 2.013553_dp*IC_U), proton = ic_species_t(1.0_dp, &
        1.007276_dp*IC_U)
    real(dp), parameter :: pi = acos(-1.0_dp), n0 = 5.0e19_dp, minority = 2.5e18_dp
contains
    subroutine require(ok, text)
        logical, intent(in) :: ok
        character(*), intent(in) :: text
        if (ok) return
        print '(2a)', 'FAIL ', text
        error stop 1
    end subroutine require

    function plasma(te, ti) result(b)
        real(dp), intent(in) :: te, ti
        type(tail_background_t) :: b(2)
        b = [tail_background(electron, n0, te, n0, te, proton), &
            tail_background(deuteron, n0, ti, n0, te, proton)]
    end function plasma

    type(tail_wave_t) function wave_at(field, harmonic, parallel, perpendicular, plus, minus) result(w)
        !! The harmonic of the protons resonates at the field
        real(dp), intent(in) :: field, parallel, perpendicular, plus, minus
        integer, intent(in) :: harmonic
        w%omega = harmonic*IC_E*field/proton%mass; w%harmonic = harmonic; w%parallel = parallel
        w%plus = [plus]; w%minus = [minus]; w%perpendicular = [perpendicular]
    end function wave_at

    type(tail_surface_t) function circle(epsilon, n) result(s)
        !! B = B0/(1 + epsilon cos theta) with equal pieces of a line of the length 2 pi q R
        real(dp), intent(in) :: epsilon
        integer, intent(in) :: n
        real(dp) :: field(n, 1), weight(n, 1), slope(n, 1), t
        integer :: i
        do i = 1, n
            t = 2*pi*(i - 0.5_dp)/n
            field(i, 1) = 3/(1 + epsilon*cos(t)); weight(i, 1) = 1/field(i, 1)
            slope(i, 1) = 3*epsilon*sin(t)/(1 + epsilon*cos(t))**2/(1.5_dp*3.0_dp)
        end do
        s = tail_surface(field, weight, slope)
    end function circle

    subroutine isotropic()
        !! Fast scattering and a diffusion independent of the speed: the slope of ln f is known (6)
        type(tail_result_t) :: r
        type(tail_grid_t) :: grid
        real(dp), parameter :: energy(4) = [5.0e3_dp, 2.0e4_dp, 1.0e5_dp, 4.0e5_dp]
        real(dp) :: v, h, slope, exact, worst
        integer :: k
        grid%isotropic = 1.0e5_dp; grid%speeds = 60; grid%pitches = 6
        call tail_solve(proton, minority, plasma(5.0e3_dp, 4.0e3_dp), tail_uniform(3.0_dp), &
            [wave_at(3.0_dp, 1, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp)], grid, r, 1.0e6_dp)
        call require(r%status == 0, 'solution')
        print '(a, es10.2)', 'defect', r%defect
        call require(abs(r%defect) < 1.0e-9_dp, 'energy')
        worst = 0
        do k = 1, size(energy)
            v = sqrt(2*energy(k)*IC_E/proton%mass); h = 1.0e-3_dp
            slope = -log(tail_value(r, v*(1 + h), 0.5_dp)/tail_value(r, v*(1 - h), 0.5_dp)) &
                /log((1 + h)/(1 - h))
            exact = stix(plasma(5.0e3_dp, 4.0e3_dp), 1.0e6_dp, v)
            print '(a, es9.2, 3f12.7)', 'energy, slope, exact', energy(k), slope, exact
            worst = max(worst, abs(slope/exact - 1))
        end do
        call require(worst < 1.0e-4_dp, 'slope of the isotropic distribution')
    end subroutine isotropic

    real(dp) function stix(b, power, v) result(slope)
        !! -d ln f/d ln v from the integral of the isotropic equation: drag against diffusion by
        !! collisions and by the wave, which gives power/(3 m n). The energy loss of a test particle on
        !! a Maxwellian is an integral over its slower part, by Simpson's rule
        type(tail_background_t), intent(in) :: b(:)
        real(dp), intent(in) :: power, v
        integer, parameter :: n = 20000
        real(dp) :: slower, u, h, drag, spread, kappa, thermal
        integer :: s, i
        drag = 0; spread = 0
        do s = 1, size(b)
            thermal = b(s)%temperature*IC_E/b(s)%species%mass
            h = min(v, 12*sqrt(thermal))/n
            slower = 0
            do i = 0, n
                u = i*h
                slower = slower + merge(1, merge(2, 4, mod(i, 2) == 0), i == 0 .or. i == n)*h/3 &
                    *4*pi*u**2*exp(-u**2/(2*thermal))/(2*pi*thermal)**1.5_dp
            end do
            ! Drag on the slower particles like on a charge at rest in the centre, and the diffusion
            ! that holds a Maxwellian against it
            kappa = b(s)%density*b(s)%logarithm*(b(s)%species%charge*IC_E**2/(IC_EPS0*proton%mass))**2 &
                /(4*pi)
            kappa = kappa*slower*proton%mass/b(s)%species%mass/v**2
            drag = drag + kappa
            spread = spread + kappa*b(s)%temperature*IC_E/(proton%mass*v)
        end do
        slope = v*drag/(spread + power/(3*proton%mass*minority))
    end function stix

    subroutine absorption()
        !! A weak wave on a Maxwellian: the heating of the distribution is omega eps0/2 E.chi.E
        !! averaged over the surface
        type(tail_result_t) :: r
        type(tail_grid_t) :: grid
        type(tail_wave_t) :: w
        type(tail_surface_t) :: s
        real(dp) :: field, power, t, npar, nperp, total
        complex(dp) :: chi(3, 3), e(3)
        integer :: harmonic, i
        integer, parameter :: n = 4000
        s = circle(0.25_dp, 800)
        s%slope = 0 ! no limit on the time next to a turning point, as in the susceptibility
        do harmonic = 1, 3
            w = wave_at(3.1_dp, harmonic, 8.0_dp, 60.0_dp, 1.0_dp, 0.6_dp)
            npar = 8*IC_C/w%omega; nperp = 60*IC_C/w%omega
            grid%largest = 60.0e3_dp; grid%speeds = 24; grid%pitches = 6
            call tail_solve(proton, minority, plasma(4.0e3_dp, 4.0e3_dp), s, [w], grid, r, 1.0e-3_dp)
            power = 0; total = 0
            e = [cmplx(1.6_dp, 0.0_dp, dp), cmplx(0.0_dp, -0.4_dp, dp), (0.0_dp, 0.0_dp)]/sqrt(2.0_dp)
            do i = 1, n
                t = 2*pi*i/n; field = 3/(1 + 0.25_dp*cos(t))
                chi = ic_susceptibility(ic_state(proton, w%omega, field, minority, 4.0e3_dp, &
                    4.0e3_dp), 4, npar, nperp)
                power = power + w%omega*IC_EPS0/2*ic_absorbed(chi, e)/field
                total = total + 1/field
            end do
            power = power/total
            print '(a, i2, 2es14.6, f9.5)', 'harmonic, heating, dielectric, ratio', harmonic, &
                r%absorbed/r%factor, power, r%absorbed/r%factor/power
            call require(abs(r%absorbed/r%factor - power) < 1.0e-3_dp*power, 'absorbed power')
        end do
    end subroutine absorption

    subroutine steady()
        !! Slow electrons alone take P = 2 (W - 3 n T/2)/t_s from ions of any distribution, with the
        !! slowing-down time t_s: the energy does not depend on the anisotropy by the waves
        type(tail_result_t) :: r
        type(tail_grid_t) :: grid
        type(tail_background_t) :: b(1)
        real(dp) :: time, power, energy, moment(2), v, x, step(2), w(3), part, second
        integer :: k, i, j
        integer, parameter :: n(2) = [800, 400]
        real(dp), parameter :: te = 2.0e4_dp, fast = 2*te*IC_E/IC_ME ! v_e^2
        b = [tail_background(electron, n0, te, n0, te, proton)]
        time = 3*(2*pi)**1.5_dp*IC_EPS0**2*proton%mass*(te*IC_E)**1.5_dp &
            /(sqrt(IC_ME)*IC_E**4*n0*b(1)%logarithm)
        do k = 1, 2
            power = 3.0e3_dp*10.0_dp**k
            call tail_solve(proton, minority, b, circle(0.2_dp, 400), [wave_at(3.0_dp, 1, 6.0_dp, &
                50.0_dp, 1.0_dp, 0.5_dp)], grid, r, power)
            energy = 1.5_dp*minority*te*IC_E + power*time/2
            print '(a, 2es12.4, 3es11.2)', 'energy, exact, p_par/p_perp, defect, f at the end', r%energy, &
                energy, r%parallel/r%perpendicular, r%defect, r%largest
            call require(r%status == 0 .and. abs(r%defect) < 1.0e-8_dp, 'balance of power')
            ! The electrons are not infinitely fast. Their friction and diffusion fall with the
            ! speed as 1 - 3 v^2/(5 v_e^2), which adds the moments <v^2> and <v^4> to the balance
            moment = 0; step = [r%v(size(r%v)), 1.0_dp]/n
            do j = 1, n(2)
                x = (j - 0.5_dp)*step(2); w = tail_weights(circle(0.2_dp, 400), x)
                do i = 1, n(1)
                    v = (i - 0.5_dp)*step(1); part = tail_value(r, v, x)*4*pi*v**2*w(1)*product(step)
                    moment = moment + part*[v**2, v**4]/minority
                end do
            end do
            second = (0.6_dp*proton%mass/2*moment(2) - 1.5_dp*te*IC_E*moment(1))/fast*minority/r%energy
            print '(a, 3f10.6)', 'deviation, terms of second order', r%energy/energy - 1, second
            ! Next order: 3 <v^6>/(14 <v^2> v_e^4), at most 9/7 (<v^2>/v_e^2)^2 across the field
            call require(abs(r%energy*(1 - second)/energy - 1) < 1.3_dp*(moment(1)/fast)**2 + 3.0e-4_dp, &
                'energy of the ions')
        end do
    end subroutine steady

    subroutine anisotropic()
        !! A uniform field, kicks across it and electrons as the only partner: the motion along the
        !! field keeps the temperature of the electrons, that across it takes all of the power.
        !! Diffusion in the speed and in the pitch have to fit together for that
        type(tail_result_t) :: r
        type(tail_grid_t) :: grid
        type(tail_background_t) :: b(1)
        real(dp), parameter :: te = 2.0e4_dp, power = 3.0e4_dp
        real(dp) :: time, across, small
        b = [tail_background(electron, n0, te, n0, te, proton)]
        time = 3*(2*pi)**1.5_dp*IC_EPS0**2*proton%mass*(te*IC_E)**1.5_dp &
            /(sqrt(IC_ME)*IC_E**4*n0*b(1)%logarithm)
        call tail_solve(proton, minority, b, tail_uniform(3.0_dp), [wave_at(3.0_dp, 1, 0.0_dp, &
            0.0_dp, 1.0_dp, 0.0_dp)], grid, r, power)
        across = minority*te*IC_E + power*time/2
        print '(a, 2f10.5, es10.2)', 'pressures along and across over the exact ones', &
            r%parallel/(minority*te*IC_E), r%perpendicular/across, r%defect
        ! Terms of the order of v^2/v_e^2, as above
        small = 3*r%energy/minority/(te*IC_E)*IC_ME/proton%mass
        call require(abs(r%parallel/(minority*te*IC_E) - 1) < small, 'pressure along the field')
        call require(abs(r%perpendicular/across - 1) < small, 'pressure across the field')
    end subroutine anisotropic

    subroutine moment()
        !! Balance of the magnetic moment m v_perp^2/(2 B) in a field that varies along the line. A
        !! kick of the energy dE at the resonant field B_r adds dE/B_r to it. Slow electrons brake the
        !! motion across the field and heat it to T_e at every place, so that
        !! <E_perp/B> - T_e <n/B> = P t_s/(2 B_r). The direction of the kicks and the scattering of
        !! passing and trapped ions both enter
        type(tail_result_t) :: r
        type(tail_grid_t) :: grid
        type(tail_background_t) :: b(1)
        type(tail_surface_t) :: s
        real(dp), parameter :: te = 2.0e4_dp, resonance(2) = [2.9_dp, 3.3_dp]
        integer, parameter :: n(2) = [800, 400]
        real(dp) :: time, power, v, x, step(2), w(3), part, across, dilute, kick, small
        integer :: i, j, k
        b = [tail_background(electron, n0, te, n0, te, proton)]
        time = 3*(2*pi)**1.5_dp*IC_EPS0**2*proton%mass*(te*IC_E)**1.5_dp &
            /(sqrt(IC_ME)*IC_E**4*n0*b(1)%logarithm)
        s = circle(0.2_dp, 400); power = 1.0e4_dp
        do k = 1, 2
            call tail_solve(proton, minority, b, s, [wave_at(resonance(k), 1, 6.0_dp, 50.0_dp, 1.0_dp, &
                0.5_dp)], grid, r, power)
            across = 0; dilute = 0; step = [r%v(size(r%v)), 1.0_dp]/n
            do j = 1, n(2)
                x = (j - 0.5_dp)*step(2); w = tail_weights(s, x)
                do i = 1, n(1)
                    v = (i - 0.5_dp)*step(1); part = tail_value(r, v, x)*4*pi*v**2*product(step)
                    across = across + part*w(1)*proton%mass/2*v**2*(1 - x**2)
                    ! x <1/xi> from b (1 - x^2) = 1 - xi^2
                    dilute = dilute + part*((1 - x**2)*w(1) + x**2*w(2))
                end do
            end do
            kick = (across - te*IC_E*dilute)/s%lowest; small = r%energy/minority/(te*IC_E)*IC_ME/proton%mass
            print '(a, f5.1, 2f10.5, es10.2)', 'resonance [T], moment over the exact one, n/B, order', &
                resonance(k), kick*2*resonance(k)/(power*time), dilute/minority, small
            call require(r%status == 0 .and. abs(kick*2*resonance(k)/(power*time) - 1) < 3*small &
                + 1.0e-3_dp, 'magnetic moment')
        end do
    end subroutine moment

    subroutine weights()
        !! Averages over the orbit of a passing and a trapped ion by the trapezoidal rule in an angle
        !! in which they are smooth
        real(dp), parameter :: pitch(2) = [0.9_dp, 0.4_dp], epsilon = 0.25_dp
        integer, parameter :: n = 2000
        real(dp) :: x, h, last, t, step, b, xi, share, exact(3), got(3)
        integer :: i, k
        do k = 1, 2
            x = pitch(k); h = 1 - x**2
            ! Angle at which the ion turns: h B = B_min
            last = (h*(1 + epsilon) - 1)/epsilon
            exact = 0
            do i = 1, n
                t = 2*pi*(i - 0.5_dp)/n; step = 2*pi/n
                if (abs(last) < 1) then
                    step = acos(last)*abs(cos(t))*pi/n; t = acos(last)*sin(t)
                end if
                b = (1 + epsilon)/(1 + epsilon*cos(t)); xi = sqrt(1 - h*b)
                ! Share of the volume: dl/B, whose mean over the angle is that of 1 + epsilon cos t
                share = step*(1 + epsilon*cos(t))/(2*pi)
                exact = exact + share*[x*b/xi, xi/x, x*b*xi]
            end do
            got = tail_weights(circle(epsilon, 800), x)
            print '(a, f5.2, 6f11.6)', 'pitch, weights, exact', x, got, exact
            call require(all(abs(got/exact - 1) < 1.0e-4_dp), 'averages over the orbit')
        end do
    end subroutine weights

    subroutine converged()
        !! Fine and coarse mesh, fundamental and second harmonic on ions and electrons
        type(tail_result_t) :: r(2)
        type(tail_grid_t) :: grid
        integer :: k, h
        do h = 1, 2
            do k = 1, 2
                grid%speeds = 16*k; grid%pitches = 6*k; grid%largest = 1.5e6_dp*(1 + k)
                call tail_solve(proton, minority, plasma(5.0e3_dp, 4.0e3_dp), circle(0.2_dp, 300*k), &
                    [wave_at(2.9_dp, h, 6.0_dp, 50.0_dp, 1.0_dp, 0.5_dp)], grid, r(k), 5.0e5_dp)
                print '(a, 2i2, es12.4, 3f9.5, 2es10.2)', 'harmonic, mesh, factor, to electrons, p_par/p_perp,'// &
                    ' T [MeV]', h, k, r(k)%factor, r(k)%collisional(1)/r(k)%absorbed, &
                    r(k)%parallel/r(k)%perpendicular, r(k)%energy/(1.5_dp*minority*IC_E*1.0e6_dp), &
                    r(k)%defect, r(k)%largest
                call require(r(k)%status == 0 .and. abs(r(k)%defect) < 1.0e-8_dp, 'balance')
                ! A tail of the second harmonic cut where f is 3e-4 of f(0) has 3 % less energy
                call require(r(k)%largest < 1.0e-6_dp, 'end of the mesh')
            end do
            ! The coarse mesh, whose error is at least this difference, has twice the steps and ends
            ! at two thirds of the energy
            call require(abs(r(1)%energy/r(2)%energy - 1) < 2.0e-3_dp .and. abs(r(1)%collisional(1) &
                /r(2)%collisional(1) - 1) < 2.0e-3_dp, 'converged energy and powers')
        end do
    end subroutine converged

    subroutine slopes()
        !! Derivatives of energy, pressures, factor and powers against differences of two solutions on one
        !! mesh, for given amplitudes and for a given power. Slow electrons alone: derivatives of (7)
        type(tail_result_t) :: r, up, down
        type(tail_slopes_t) :: o
        type(tail_grid_t) :: grid
        type(tail_background_t) :: b(2), one(1)
        real(dp), parameter :: step = 1.0e-4_dp, power = 5.0e5_dp, te = 2.0e4_dp
        real(dp) :: exact(6), d(6), x(8), worst, time, heat
        integer :: i, mode
        grid%speeds = 14; grid%pitches = 5; grid%largest = 1.5e6_dp
        b = plasma(5.0e3_dp, 4.0e3_dp)
        do mode = 1, 2
            x = [minority, merge(1.0_dp, power, mode == 1), b%density, b%temperature, b%logarithm]
            call solve(x, r, o)
            call require(r%status == 0, 'solution')
            worst = 0
            do i = 1, 8
                x(i) = x(i)*(1 + step); call solve(x, up)
                x(i) = x(i)*(1 - step)/(1 + step); call solve(x, down)
                x(i) = x(i)/(1 - step)
                d = (values(up) - values(down))/(2*step)
                select case (i)
                case (1); exact = o%density
                case (2); exact = o%drive
                case (3:4); exact = o%background(:, i - 2)
                case (5:6); exact = o%temperature(:, i - 4)
                case (7:8); exact = o%logarithm(:, i - 6)
                end select
                exact = exact*x(i)
                print '(a, 2i2, 6f11.7)', 'mode, input, d ln', mode, i, exact/values(r)
                worst = max(worst, maxval(abs(exact - d)/values(r)))
            end do
            print '(a, es9.2)', 'largest error over the value', worst
            call require(worst < 1.0e-5_dp, 'derivatives against differences')
        end do
        one = [tail_background(electron, n0, te, n0, te, proton)]
        time = 3*(2*pi)**1.5_dp*IC_EPS0**2*proton%mass*(te*IC_E)**1.5_dp/(sqrt(IC_ME)*IC_E**4*n0*one(1)%logarithm)
        heat = 3.0e4_dp
        call tail_solve(proton, minority, one, tail_uniform(3.0_dp), [wave_at(3.0_dp, 1, 0.0_dp, 0.0_dp, 1.0_dp, &
            0.0_dp)], tail_grid_t(), r, heat, o)
        d(:4) = [o%drive(1)/(time/2), o%temperature(1, 1)/(1.5_dp*minority*IC_E + 0.75_dp*heat*time/te), &
            o%logarithm(1, 1)/(-heat*time/2/one(1)%logarithm), o%background(1, 1)/(-heat*time/2/n0)]
        print '(a, 4f9.5)', 'derivatives of (7) in power, temperature, logarithm, density of the electrons', d(:4)
        ! Terms of the order of v^2/v_e^2, as in the other limits
        call require(all(abs(d(:4) - 1) < 9*r%energy/minority/(te*IC_E)*IC_ME/proton%mass), 'derivatives of (7)')
    contains
        function values(q) result(v)
            type(tail_result_t), intent(in) :: q
            real(dp) :: v(6)
            v = [q%energy, q%parallel, q%perpendicular, q%factor, q%collisional]
        end function values

        subroutine solve(x, q, slope)
            !! mode 1: amplitudes that grow with the root of the factor x(2)
            real(dp), intent(in) :: x(:)
            type(tail_result_t), intent(out) :: q
            type(tail_slopes_t), intent(out), optional :: slope
            type(tail_background_t) :: c(2)
            real(dp) :: size_
            c = b
            c%density = x(3:4); c%temperature = x(5:6); c%logarithm = x(7:8)
            size_ = merge(2.0e3_dp*sqrt(x(2)), 1.0_dp, mode == 1)
            if (mode == 1) then
                call tail_solve(proton, x(1), c, circle(0.2_dp, 200), [wave_at(2.9_dp, 1, 6.0_dp, 50.0_dp, size_, &
                    size_/2)], grid, q, slopes=slope)
                q%factor = x(2)
            else
                call tail_solve(proton, x(1), c, circle(0.2_dp, 200), [wave_at(2.9_dp, 1, 6.0_dp, 50.0_dp, size_, &
                    size_/2)], grid, q, x(2), slope)
            end if
        end subroutine solve
    end subroutine slopes
end module ic_tail_cases

program test_ic_tail
    use ic_tail_cases
    implicit none
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('isotropic')
        call isotropic()
    case ('absorption')
        call absorption()
    case ('steady')
        call steady()
    case ('anisotropic')
        call anisotropic()
    case ('moment')
        call moment()
    case ('weights')
        call weights()
    case ('converged')
        call converged()
    case ('slopes')
        call slopes()
    case default
        error stop 'unknown case'
    end select
    print '(2a)', 'PASS ', trim(name)
end program test_ic_tail
