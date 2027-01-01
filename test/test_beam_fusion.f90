program test_beam_fusion
    !! Fusion of fast ions in a thermal plasma (docs/beam-fusion.md): the averages over the target
    !! and over the slowing down against sums over velocities in space, the path of one ion and
    !! random pairs of ions. All use the cross sections that fuel_mixture compares with the tables
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_beam_fusion
    use milca_fusion_channels
    use milca_fusion_reactivity_leaves, only: channel_rates
    implicit none
    real(dp), parameter :: kev = 1.602176634e-16_dp, unit = 1.66053906660e-27_dp, pi = acos(-1.0_dp)
    type(fast_rule_t) :: rule
    type(fortnum_status_t) :: seeded
    logical :: failed = .false.
    rule = fast_rule()
    call target_average()
    call thermal_limit()
    call path()
    call random_target()
    call random_pairs()
    call slowing()
    call both_isotopes()
    call changes()
    if (failed) error stop 1
contains
    subroutine check(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, tolerance
        logical :: ok
        ok = abs(value - expected) <= tolerance
        print '(a, 2es22.14, es10.2, l2)', name, value, expected, value/expected - 1, ok
        failed = failed .or. .not. ok
    end subroutine check

    elemental real(dp) function speed(energy, isotope)
        ! [m/s]
        real(dp), intent(in) :: energy
        integer, intent(in) :: isotope
        speed = sqrt(2*energy*kev/(isotope_mass(isotope)*unit))
    end function speed

    elemental real(dp) function rate_at(channel, v)
        ! sigma v at the relative speed [m/s], pairs of the heavier and lighter ion of the channel
        integer, intent(in) :: channel
        real(dp), intent(in) :: v
        real(dp) :: mu, e
        mu = isotope_mass(channel_first(channel))*isotope_mass(channel_second(channel)) &
            /(isotope_mass(channel_first(channel)) + isotope_mass(channel_second(channel)))
        e = mu*unit*v**2/(2*kev)
        rate_at = 0
        if (e > 0.05_dp) rate_at = channel_cross_section(channel, e)*v
    end function rate_at

    real(dp) function direct(channel, fast, energy, t)
        ! Sum over speed and angle of the target ions. Midpoint rule, in the speed of a
        ! Maxwellian exact beyond any power, in the angle with the error h^2
        integer, intent(in) :: channel, fast
        real(dp), intent(in) :: energy, t
        integer, parameter :: nu = 300, nc = 400
        real(dp) :: v, u, w, width, c(nc)
        integer :: i, j
        v = speed(energy, fast); width = speed(t, fast_target(channel, fast))
        c = [((2*j - 1.0_dp)/nc - 1, j=1, nc)]
        direct = 0
        do i = 1, nu
            u = (i - 0.5_dp)*7/nu
            w = 4/sqrt(pi)*u**2*exp(-u**2)*7/nu
            direct = direct + w*sum(rate_at(channel, sqrt(v**2 + (u*width)**2 - 2*v*u*width*c)))/nc
        end do
    end function direct

    subroutine target_average()
        ! The bounds are the errors of 20 nodes against 400, rounded up. D-T converges slowest,
        ! because of its resonance at 65 keV and the joint of its two fits at 530 keV
        real(dp), parameter :: t(3) = [1.0_dp, 5.0_dp, 20.0_dp], energy(3) = [40.0_dp, 120.0_dp, &
            1000.0_dp], bound(3, 2) = reshape([1.0e-5_dp, 1.0e-4_dp, 2.0e-3_dp, 1.0e-5_dp, &
            1.0e-5_dp, 5.0e-5_dp], [3, 2])
        real(dp) :: g, dv, dt, expected
        integer :: i, j, k, fast
        character(40) :: name
        do k = 1, channels
            do fast = DEUTERIUM, HELIUM3
                if (fast_target(k, fast) == 0) cycle
                do j = 1, size(t)
                    do i = 1, size(energy)
                        call target_reactivity(rule, k, fast, sqrt(2*energy(i)/isotope_mass(fast)), &
                            t(j), g, dv, dt)
                        expected = direct(k, fast, energy(i), t(j))
                        write (name, '(4a, 2(1x, i0))') trim(channel_name(k)), ', fast ', &
                            trim(isotope_name(fast)), ',', nint(energy(i)), nint(t(j))
                        call check(name, g, expected, bound(j, merge(1, 2, k == CHANNEL_DT))*expected)
                    end do
                end do
            end do
        end do
        call target_reactivity(rule, CHANNEL_DHE3, TRITIUM, 10.0_dp, 5.0_dp, g, dv, dt)
        call check('no target', g, 0.0_dp, 0.0_dp)
    end subroutine target_average

    subroutine thermal_limit()
        ! Fast ions with the Maxwellian of the target react as often as thermal ones,
        ! sqrt(8/(pi mu)) T^-1.5 int sigma E exp(-E/T) dE
        integer, parameter :: n = 400, m = 4000
        real(dp), parameter :: t = 10
        real(dp) :: u, sum_, g, dv, dt, e, h, expected, mu
        integer :: k, i
        do k = 1, channels
            sum_ = 0
            do i = 1, n
                u = (i - 0.5_dp)*7/n
                call target_reactivity(rule, k, channel_first(k), u*sqrt(2*t/isotope_mass( &
                    channel_first(k))), t, g, dv, dt)
                sum_ = sum_ + 4/sqrt(pi)*u**2*exp(-u**2)*7/n*g
            end do
            mu = unit*isotope_mass(channel_first(k))*isotope_mass(channel_second(k)) &
                /(isotope_mass(channel_first(k)) + isotope_mass(channel_second(k)))
            h = log(1000/0.1_dp)/m; expected = 0
            do i = 1, m
                e = 0.1_dp*exp((i - 0.5_dp)*h)
                expected = expected + h*e**2*channel_cross_section(k, e)*exp(-e/t)
            end do
            expected = expected*sqrt(8/(pi*mu))*sqrt(kev)*t**(-1.5_dp)
            ! Both rules converge faster than any power
            call check('Maxwellian beam, '//channel_name(k), sum_, expected, 1.0e-8_dp*expected)
        end do
    end subroutine thermal_limit

    subroutine path()
        ! One ion slows down on electrons and ions. Runge-Kutta steps in time, reactions along the
        ! way, until the ion joins the plasma
        real(dp), parameter :: tau = 0.3_dp, critical = 150, energy = 120, t = 4, dt = 2.0e-4_dp
        logical, parameter :: all_(channels) = .true.
        type(fast_yield_t) :: y
        real(dp) :: e, k(4), low, time, done(channels), before(channels), now(channels), part
        integer :: c
        call fast_yield(rule, DEUTERIUM, all_, energy, t, critical, y)
        e = energy; time = 0; done = 0; low = 1.5_dp*t
        do c = 1, channels
            before(c) = direct(c, DEUTERIUM, e, t)
        end do
        do
            k(1) = fall(e, tau, critical); k(2) = fall(e + dt*tau*k(1)/2, tau, critical)
            k(3) = fall(e + dt*tau*k(2)/2, tau, critical); k(4) = fall(e + dt*tau*k(3), tau, critical)
            part = dt*tau*(k(1) + 2*k(2) + 2*k(3) + k(4))/6
            if (e + part < low) then
                ! Last piece, linear in time
                time = time + dt*tau*(low - e)/part
                exit
            end if
            e = e + part; time = time + dt*tau
            if (mod(nint(time/(dt*tau)), 20) /= 0) cycle
            do c = 1, channels
                now(c) = direct(c, DEUTERIUM, e, t)
            end do
            done = done + 20*dt*tau*(before + now)/2
            before = now
        end do
        ! Trapezoidal rule with 4e-3 tau
        do c = 1, channels
            call check('reactions along the path, '//channel_name(c), tau*y%rate(c), done(c), &
                1.0e-3_dp*done(c))
        end do
        call check('time to slow down', tau*y%rest, time, 1.0e-5_dp*time)
        call check('the same from energies', tau*slowing_density(energy, low, critical), time, &
            1.0e-5_dp*time)
    end subroutine path

    pure real(dp) function fall(e, tau, critical)
        ! dE/dt on electrons and ions
        real(dp), intent(in) :: e, tau, critical
        fall = -2*e/tau*(1 + (critical/e)**1.5_dp)
    end function fall

    subroutine random_target()
        ! Fast ions with the density of slowing ions in speed, targets with three normal
        ! components. Four standard errors
        integer, parameter :: n = 400000
        integer, parameter :: channel(4) = [CHANNEL_DT, CHANNEL_DT, CHANNEL_DDN, CHANNEL_DHE3], &
            fast(4) = [DEUTERIUM, TRITIUM, DEUTERIUM, DEUTERIUM]
        real(dp), parameter :: energy = 100, t = 12, critical = 180
        type(rng_t) :: g
        type(fast_yield_t) :: y
        real(dp) :: r, r2, width, v(3), x, s
        integer :: i, j, k
        call rng_seed(g, 20_int64, seeded)
        do k = 1, size(channel)
            r = 0; r2 = 0
            width = speed(t, fast_target(channel(k), fast(k)))/sqrt(2.0_dp)
            do i = 1, n
                do j = 1, 3
                    call rng_normal(g, x)
                    v(j) = width*x
                end do
                v(3) = v(3) - random_speed(g, fast(k), energy, t, critical)
                s = rate_at(channel(k), norm2(v))
                r = r + s/n; r2 = r2 + s**2/n
            end do
            call fast_yield(rule, fast(k), spread(.true., 1, channels), energy, t, critical, y)
            call check('random pairs with the plasma, '//channel_name(channel(k)), &
                y%rate(channel(k))/y%rest, r, 4*sqrt((r2 - r**2)/n))
        end do
    end subroutine random_target

    real(dp) function random_speed(g, fast, energy, t, critical) result(v)
        type(rng_t), intent(inout) :: g
        integer, intent(in) :: fast
        real(dp), intent(in) :: energy, t, critical
        real(dp) :: x, c
        call rng_uniform(g, x)
        c = speed(critical, fast)**3
        v = ((speed(1.5_dp*t, fast)**3 + c)**(1 - x)*(speed(energy, fast)**3 + c)**x &
            - c)**(1.0_dp/3)
    end function random_speed

    subroutine random_pairs()
        ! Both ions fast, directions isotropic
        integer, parameter :: n = 400000
        real(dp), parameter :: energy(2) = [100.0_dp, 80.0_dp], t = 8, critical(2) = [150.0_dp, &
            230.0_dp]
        type(rng_t) :: g
        integer, parameter :: channel(2) = [CHANNEL_DT, CHANNEL_DDP], second(2) = [TRITIUM, DEUTERIUM]
        real(dp) :: a, b, c, s, r, r2
        integer :: i, k
        call rng_seed(g, 21_int64, seeded)
        do k = 1, 2
            r = 0; r2 = 0
            do i = 1, n
                a = random_speed(g, DEUTERIUM, energy(1), t, critical(1))
                b = random_speed(g, second(k), energy(2), t, critical(2))
                call rng_uniform(g, c)
                s = rate_at(channel(k), sqrt(a**2 + b**2 - 2*a*b*(2*c - 1)))
                r = r + s/n; r2 = r2 + s**2/n
            end do
            call check('random pairs of fast ions, '//channel_name(channel(k)), &
                fast_pair_reactivity(channel(k), [DEUTERIUM, second(k)], energy, t, critical), r, &
                4*sqrt((r2 - r**2)/n))
        end do
    end subroutine random_pairs

    subroutine slowing()
        ! Deuterons in 1e20 m^-3 and 10 keV with ln Lambda_e = 17: m/m_e times the electron
        ! collision time 3.44e5 T^1.5/(n ln Lambda) s of the NRL formulary in eV and cm^-3, whose
        ! last digit is 1.5e-3 wide on either side
        type(fast_plasma_t) :: p
        type(fast_slowing_t) :: s
        real(dp) :: expected
        expected = 2.0141_dp*1822.888_dp*3.44e5_dp*1.0e6_dp/(1.0e14_dp*17)
        call check('slowing down on electrons', slowing_time(2.0141_dp, 1.0_dp, 10.0_dp, 1.0e20_dp, &
            17.0_dp), expected, 1.5e-3_dp*expected)
        ! Energy of equal friction on electrons and ions, 14.8 T_e A (sum n Z^2/(n_e A))^(2/3) of
        ! Stix, Plasma Phys. 14, 367 (1972), last digit 3.4e-3. Carbon and tritium at 12 keV
        p%te = 12; p%ti = 15; p%n = 6.0e19_dp; p%charge = 1; p%mass = 3.0160_dp
        p%share(TRITIUM) = 1; p%pair = 0.8_dp/3.0160_dp + 0.2_dp*6/12
        s = fast_slowing(2.0141_dp, 1.0_dp, 105.0_dp, 0.0_dp, p, fast_plasma_t())
        expected = 14.8_dp*12*2.0141_dp*(p%pair*s%ions/s%electrons)**(2.0_dp/3)
        call check('critical energy', s%critical, expected, 3.4e-3_dp*expected)
    end subroutine slowing

    subroutine both_isotopes()
        ! Deuterons and tritons fast at once in a mixture of all isotopes: pairs of thermal ions,
        ! of which the fast ones are missing, and of fast with thermal ones
        real(dp), parameter :: f = 0.9_dp, energy(2) = [100.0_dp, 110.0_dp], births(2) = &
            [3.0e19_dp, 2.0e19_dp]
        integer, parameter :: isotope(2) = [DEUTERIUM, TRITIUM]
        type(fast_plasma_t) :: p
        type(fast_rates_t) :: o, unused
        type(fast_slowing_t) :: s
        type(fast_yield_t) :: y(2)
        type(fuel_mixture_t) :: mix
        real(dp) :: n(isotopes), fast(isotopes), mean(channels, 2), sv(channels), expected
        integer :: i, k
        mix = fuel_mixture([0.1_dp, 0.5_dp, 0.3_dp, 0.1_dp])
        p = fast_plasma_t(8.0_dp, 11.0_dp, 5.0e19_dp, mix%share, mix%charge, mix%mass, f*mix%slowing)
        y = fast_yields(rule, isotope, energy, p)
        call fast_rates(isotope, energy, births, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], y, p, &
            fast_plasma_t(), o, unused)
        fast = 0
        do i = 1, 2
            s = fast_slowing(isotope_mass(isotope(i)), 1.0_dp, energy(i), 0.0_dp, p, fast_plasma_t())
            fast(isotope(i)) = births(i)*s%time*slowing_density(energy(i), 1.5_dp*p%ti, s%critical)
            mean(:, i) = y(i)%rate/y(i)%rest
        end do
        n = f*p%n*mix%share - fast
        call channel_rates(p%ti, sv(1), sv(2), sv(3), sv(4))
        call check('fast part of deuterium', o%density(DEUTERIUM), fast(DEUTERIUM), &
            1.0e-12_dp*fast(DEUTERIUM))
        do k = 1, channels
            select case (k)
            case (CHANNEL_DT)
                expected = n(DEUTERIUM)*n(TRITIUM)*sv(k) + fast(DEUTERIUM)*n(TRITIUM)*mean(k, 1) &
                    + fast(TRITIUM)*n(DEUTERIUM)*mean(k, 2)
            case (CHANNEL_DHE3)
                expected = (n(DEUTERIUM)*sv(k) + fast(DEUTERIUM)*mean(k, 1))*n(HELIUM3)
            case default
                expected = (n(DEUTERIUM)/2*sv(k) + fast(DEUTERIUM)*mean(k, 1))*n(DEUTERIUM)
            end select
            call check('both fast, '//channel_name(k), (f*p%n)**2*mix%pairs(k)*sv(k) &
                + f*o%linear(k) + o%square(k), expected, 1.0e-12_dp*expected)
        end do
    end subroutine both_isotopes

    subroutine changes()
        ! Central differences
        real(dp), parameter :: at(3) = [100.0_dp, 10.0_dp, 180.0_dp], h = 1.0e-4_dp
        type(fast_yield_t) :: y, up, down
        real(dp) :: x(3)
        integer :: i, k
        character(8), parameter :: name(3) = [character(8) :: 'E_0', 'T', 'E_c']
        call fast_yield(rule, DEUTERIUM, spread(.true., 1, channels), at(1), at(2), at(3), y)
        do i = 1, 3
            x = at; x(i) = at(i)*(1 + h)
            call fast_yield(rule, DEUTERIUM, spread(.true., 1, channels), x(1), x(2), x(3), up)
            x(i) = at(i)*(1 - h)
            call fast_yield(rule, DEUTERIUM, spread(.true., 1, channels), x(1), x(2), x(3), down)
            do k = 1, channels
                call check('d '//channel_name(k)//' d '//name(i), at(i)*y%drate(k, i)/y%rate(k), &
                    (up%rate(k) - down%rate(k))/(2*h*y%rate(k)), 1.0e-6_dp)
            end do
            call check('d rest d '//name(i), at(i)*y%drest(i)/y%rest, (up%rest - down%rest) &
                /(2*h*y%rest), 1.0e-6_dp)
        end do
    end subroutine changes
end program test_beam_fusion
