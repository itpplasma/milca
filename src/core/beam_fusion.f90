module milca_beam_fusion
    !! Fusion of fast ions with a thermal plasma while they slow down (docs/beam-fusion.md, equation
    !! numbers from there). Energies and temperatures in keV, masses in u.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre, gauss_hermite
    use milca_beam_fusion_leaves, only: beam_slowing_time, beam_slowing_time_jvp, beam_critical, &
        beam_critical_jvp, beam_node, beam_rest, beam_target_rate, beam_reactions, &
        beam_reactions_jvp, beam_pair_node
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast
    use milca_fusion_channels, only: channels, channel_first, channel_second, channel_once, &
        isotopes, isotope_mass, channel_product
    use milca_fusion_reactivity_leaves, only: channel_rates, channel_rates_jvp
    implicit none
    private
    public :: fast_yield_t, fast_rule_t, fast_rule, fast_yield, fast_target, target_reactivity, &
        fast_pair_reactivity, slowing_density, slowing_time
    public :: fast_plasma_t, fast_slowing_t, fast_slowing, fast_rates_t, fast_yields, fast_rates

    !> Nodes over the relative speed and over the speed of the fast ion
    integer, parameter :: gauss = 20, steps = 16
    real(dp), parameter :: dalton = 1.66053906660e-27_dp, kev = 1.602176634e-16_dp, &
        millibarn = 1.0e-31_dp, pi = acos(-1.0_dp)
    !> Speed [m/s] of 1 u with the energy m v^2 = 1 keV
    real(dp), parameter :: unit_speed = sqrt(kev/dalton)
    real(dp), parameter :: join_mean = 1.5_dp !! energy over T at which an ion joins the plasma
    real(dp), parameter :: eps0 = 8.8541878128e-12_dp, electron = 9.1093837015e-31_dp, &
        elementary = kev/1.0e3_dp
    !> Slowing-down time [s] of mass [u] (temperature [keV])^(3/2)/(density [m^-3] logarithm)
    real(dp), parameter :: unit_time = 3*(2*pi)**1.5_dp*(eps0/elementary**2)**2*dalton*kev &
        *sqrt(kev/electron)

    !> Nodes and weights, once for all calls
    type :: fast_rule_t
        real(dp) :: eta(gauss) = 0, hermite(gauss) = 0, x(steps) = 0, legendre(steps) = 0
    end type fast_rule_t

    type :: fast_yield_t
        !> int v^2 <sigma v_r>/(v^3 + vc^3) dv [m^3/s] by channel, (2), and the same without the
        !! rate, (3). Times the slowing-down time and the density of the target ions the first is
        !! the number of reactions of one fast ion
        real(dp) :: rate(channels) = 0, rest = 0
        !> Derivatives in the energy at birth, temperature of the ions, critical energy
        real(dp) :: drate(channels, 3) = 0, drest(3) = 0
    end type fast_yield_t

    type :: fast_plasma_t
        !! Plasma around the fast ions, or its change along a direction
        real(dp) :: te = 0, ti = 0, n = 0 !! [keV], n of the electrons [m^-3]
        real(dp) :: share(isotopes) = 0 !! of the fuel ions
        real(dp) :: charge = 0, mass = 0 !! means over the fuel ions, [u]
        real(dp) :: pair = 0 !! sum of n_i Z_i^2/(n_e mass_i) over all ions [1/u]
    end type fast_plasma_t

    type :: fast_slowing_t
        !! d..: along the change
        real(dp) :: time = 0, dtime = 0 !! on electrons [s]
        real(dp) :: critical = 0, dcritical = 0 !! energy [keV]
        real(dp) :: stop = 0 !! critical energy over T_e with equal logarithms
        real(dp) :: electrons = 0, delectrons = 0, ions = 0, dions = 0 !! Coulomb logarithms
    end type fast_slowing_t

    type :: fast_rates_t
        !! Reactions of each channel [m^-3 s^-1] with f fuel ions per electron, fast ones included:
        !! f^2 of a thermal plasma + f linear + square. of_fast: part (linear, square) in which one
        !! ion is fast, density: fast ions [m^-3] of each isotope
        real(dp) :: linear(channels) = 0, square(channels) = 0, of_fast(channels, 2) = 0, &
            density(isotopes) = 0
    end type fast_rates_t
contains
    pure type(fast_rule_t) function fast_rule() result(rule)
        call gauss_hermite(gauss, rule%eta, rule%hermite)
        call gauss_legendre(steps, rule%x, rule%legendre)
    end function fast_rule

    pure integer function fast_target(channel, fast) result(target)
        !! Isotope that reacts with the fast one, 0 if the channel needs other nuclei
        integer, intent(in) :: channel, fast
        target = 0
        if (fast == channel_first(channel)) then
            target = channel_second(channel)
        else if (fast == channel_second(channel)) then
            target = channel_first(channel)
        end if
    end function fast_target

    pure subroutine target_reactivity(rule, channel, fast, v, t, rate, dv, dt)
        !! <sigma v_r> [m^3/s] of an ion of the speed v = sqrt(2 E/m) [(keV/u)^(1/2)] in ions of the
        !! temperature t, (1). The odd continuation of sigma v_r^2 to negative speeds joins both
        !! exponentials of the average over the angle to one Gaussian
        type(fast_rule_t), intent(in) :: rule
        integer, intent(in) :: channel, fast
        real(dp), intent(in) :: v, t
        real(dp), intent(out) :: rate, dv, dt
        real(dp) :: vr(gauss), p(gauss), slope(gauss)
        real(dp) :: mu, m
        integer :: target
        rate = 0; dv = 0; dt = 0
        target = fast_target(channel, fast)
        if (target == 0) return
        m = isotope_mass(target)
        mu = isotope_mass(fast)*m/(isotope_mass(fast) + m)
        vr = v + sqrt(2*t/m)*rule%eta
        call channel_product(channel, max(mu*vr**2/2, 1.0e-3_dp), p, slope)
        p = sign(rule%hermite, vr)*p; slope = rule%hermite*abs(vr)*slope
        call beam_target_rate(v, t, m, mu, unit_speed*millibarn, sum(p), sum(slope), sum(slope*rule%eta), &
            rate, dv, dt)
    end subroutine target_reactivity

    pure subroutine fast_yield(rule, fast, active, energy, t, critical, y)
        !! active: channels whose target is there
        type(fast_rule_t), intent(in) :: rule
        integer, intent(in) :: fast
        logical, intent(in) :: active(channels)
        real(dp), intent(in) :: energy, t, critical
        type(fast_yield_t), intent(out) :: y
        real(dp) :: v, g, dg(2), f, along(3), weight(3), low
        integer :: i, k
        low = join_mean*t
        if (energy <= low) return
        do i = 1, steps
            ! Change of this node and of its weight with the energy, temperature, critical energy
            along(3) = 0
            call beam_node(rule%x(i), rule%legendre(i), energy, low, critical, isotope_mass(fast), &
                v, f, along(1), along(2), weight(1), weight(2), weight(3))
            along(2) = join_mean*along(2); weight(2) = join_mean*weight(2)
            do k = 1, channels
                if (.not. active(k)) cycle
                call target_reactivity(rule, k, fast, v, t, g, dg(1), dg(2))
                y%rate(k) = y%rate(k) + f*g
                y%drate(k, :) = y%drate(k, :) + weight*g + f*(dg(1)*along &
                    + [0.0_dp, dg(2), 0.0_dp])
            end do
        end do
        call beam_rest(energy, low, critical, y%rest, y%drest(1), y%drest(2), y%drest(3))
        y%drest(2) = join_mean*y%drest(2)
    end subroutine fast_yield

    elemental real(dp) function slowing_time(mass, charge, te, n, logarithm) result(tau)
        !! On electrons of the temperature te and density n [m^-3] [s], (6) of
        !! docs/neutral-beams.md. Mass in u, a product of powers of all arguments
        real(dp), intent(in) :: mass, charge, te, n, logarithm
        call beam_slowing_time(mass, charge, te, n, logarithm, unit_time, tau)
    end function slowing_time

    pure type(fast_slowing_t) function fast_slowing(mass, charge, energy, denergy, plasma, change) &
            result(o)
        !! (1) for an ion of the energy [keV]
        real(dp), intent(in) :: mass, charge, energy, denergy
        type(fast_plasma_t), intent(in) :: plasma, change
        real(dp) :: unused
        associate (p => plasma, d => change)
            call coulomb_electron(p%n, 1.0e3_dp*p%te, o%electrons, d%n, 1.0e3_dp*d%te, o%delectrons)
            call coulomb_fast(p%n, 1.0e3_dp*p%te, 1.0e3_dp*energy, mass, charge*p%charge, p%mass, &
                o%ions, d%n, 1.0e3_dp*d%te, 1.0e3_dp*denergy, o%dions, d%mass, charge*d%charge)
            call beam_critical(mass, p%te, p%pair, o%electrons, o%ions, electron/dalton, o%critical, o%stop)
            call beam_critical_jvp(mass, p%te, p%pair, o%electrons, o%ions, electron/dalton, 0.0_dp, d%te, &
                d%pair, o%delectrons, o%dions, 0.0_dp, o%dcritical, unused)
            call beam_slowing_time(mass, charge, p%te, p%n, o%electrons, unit_time, o%time)
            call beam_slowing_time_jvp(mass, charge, p%te, p%n, o%electrons, unit_time, 0.0_dp, 0.0_dp, &
                d%te, d%n, o%delectrons, 0.0_dp, o%dtime)
        end associate
    end function fast_slowing

    pure function fast_yields(rule, isotope, energy, plasma) result(y)
        !! Costly part of fast_rates for beams of the isotopes and energies [keV]
        type(fast_rule_t), intent(in) :: rule
        integer, intent(in) :: isotope(:)
        real(dp), intent(in) :: energy(:)
        type(fast_plasma_t), intent(in) :: plasma
        type(fast_yield_t) :: y(size(isotope))
        type(fast_slowing_t) :: s
        logical :: active(channels)
        integer :: i, k
        do i = 1, size(isotope)
            s = fast_slowing(isotope_mass(isotope(i)), 1.0_dp, energy(i), 0.0_dp, plasma, &
                fast_plasma_t())
            do k = 1, channels
                active(k) = fast_target(k, isotope(i)) > 0
                if (active(k)) active(k) = plasma%share(fast_target(k, isotope(i))) > 0
            end do
            call fast_yield(rule, isotope(i), active, energy(i), plasma%ti, s%critical, y(i))
        end do
    end function fast_yields

    pure subroutine fast_rates(isotope, energy, births, denergy, dbirths, y, plasma, change, o, d)
        !! (4), (5) for hydrogen ions born at births [m^-3 s^-1], which are part of the density of
        !! their isotope. y: fast_yields of the same state. Their change along change, denergy and
        !! dbirths: d
        integer, intent(in) :: isotope(:)
        real(dp), intent(in) :: energy(:), births(:), denergy(:), dbirths(:)
        type(fast_yield_t), intent(in) :: y(:)
        type(fast_plasma_t), intent(in) :: plasma, change
        type(fast_rates_t), intent(out) :: o, d
        type(fast_slowing_t) :: s
        real(dp), dimension(channels, isotopes) :: per, dper
        real(dp) :: sv(channels), dsv(channels), born, dborn, along(3), once, second
        integer :: i, k, a, b
        per = 0; dper = 0
        do i = 1, size(isotope)
            if (.not. births(i) > 0) cycle
            s = fast_slowing(isotope_mass(isotope(i)), 1.0_dp, energy(i), denergy(i), plasma, change)
            along = [denergy(i), change%ti, s%dcritical]
            born = births(i)*s%time; dborn = dbirths(i)*s%time + births(i)*s%dtime
            associate (at => isotope(i))
                o%density(at) = o%density(at) + born*y(i)%rest
                d%density(at) = d%density(at) + dborn*y(i)%rest + born*dot_product(y(i)%drest, along)
                per(:, at) = per(:, at) + born*y(i)%rate
                dper(:, at) = dper(:, at) + dborn*y(i)%rate + born*matmul(y(i)%drate, along)
            end associate
        end do
        call channel_rates(plasma%ti, sv(1), sv(2), sv(3), sv(4))
        call channel_rates_jvp(plasma%ti, change%ti, dsv(1), dsv(2), dsv(3), dsv(4))
        associate (n => plasma%n*plasma%share, dn => change%n*plasma%share + plasma%n*change%share, &
                fast => o%density, dfast => d%density)
            do k = 1, channels
                a = channel_first(k); b = channel_second(k); once = channel_once(k)
                ! Like ions: each fast one counts once
                second = merge(1.0_dp, 0.0_dp, a /= b)
                call beam_reactions(per(k, a), second*per(k, b), n(a), n(b), fast(a), fast(b), once, sv(k), &
                    o%of_fast(k, 1), o%of_fast(k, 2), o%linear(k), o%square(k))
                call beam_reactions_jvp(per(k, a), second*per(k, b), n(a), n(b), fast(a), fast(b), once, sv(k), &
                    dper(k, a), second*dper(k, b), dn(a), dn(b), dfast(a), dfast(b), 0.0_dp, dsv(k), &
                    d%of_fast(k, 1), d%of_fast(k, 2), d%linear(k), d%square(k))
            end do
        end associate
    end subroutine fast_rates

    pure real(dp) function slowing_density(energy, low, critical) result(rest)
        !! (3) between the energies low and energy
        real(dp), intent(in) :: energy, low, critical
        real(dp) :: unused(3)
        call beam_rest(energy, low, critical, rest, unused(1), unused(2), unused(3))
    end function slowing_density

    pure real(dp) function fast_pair_reactivity(channel, fast, energy, t, critical) result(rate)
        !! <sigma v_r> [m^3/s] between two populations of slowing ions, isotropic in velocity, (6).
        !! fast, energy, critical: isotope, energy at birth and critical energy of both
        integer, intent(in) :: channel, fast(2)
        real(dp), intent(in) :: energy(2), t, critical(2)
        integer, parameter :: n = 24
        real(dp) :: x(n), w(n), v(n, 2), f(n, 2), mu, e(n), weight(n), p(n), unused(n, 5), m(2)
        integer :: i, j
        rate = 0
        if (fast_target(channel, fast(1)) /= fast(2)) return
        if (any(energy <= join_mean*t)) return
        call gauss_legendre(n, x, w)
        m = isotope_mass(fast); mu = product(m)/sum(m)
        do i = 1, 2
            call beam_node(x, w, energy(i), join_mean*t, critical(i), m(i), v(:, i), f(:, i), &
                unused(:, 1), unused(:, 2), unused(:, 3), unused(:, 4), unused(:, 5))
            f(:, i) = f(:, i)/sum(f(:, i))
        end do
        do i = 1, n
            do j = 1, n
                call beam_pair_node(v(i, 1), v(j, 2), abs(v(i, 1) - v(j, 2)), x, w, mu, e, weight)
                call channel_product(channel, max(e, 1.0e-3_dp), p, unused(:, 1))
                rate = rate + f(i, 1)*f(j, 2)*sum(weight*p)
            end do
        end do
        rate = rate*unit_speed*millibarn
    end function fast_pair_reactivity
end module milca_beam_fusion
