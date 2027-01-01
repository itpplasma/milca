module milca_beam_fusion
    !! Fusion of fast ions with a thermal plasma while they slow down (docs/beam-fusion.md, equation
    !! numbers from there). Energies and temperatures in keV, masses in u.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre, gauss_hermite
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
        real(dp) :: mu, width, vr(gauss), p(gauss), slope(gauss)
        integer :: target
        rate = 0; dv = 0; dt = 0
        target = fast_target(channel, fast)
        if (target == 0) return
        mu = isotope_mass(fast)*isotope_mass(target)/(isotope_mass(fast) + isotope_mass(target))
        width = sqrt(2*t/isotope_mass(target))
        vr = v + width*rule%eta
        where (abs(vr) < tiny(1.0_dp)) vr = tiny(1.0_dp)
        ! sigma v_r^2 = 2 (E sigma)/mu
        call channel_product(channel, max(mu*vr**2/2, 1.0e-3_dp), p, slope)
        p = sign(1.0_dp, vr)*p; slope = mu*abs(vr)*slope
        associate (c => 2*unit_speed*millibarn/(mu*sqrt(pi)*v), w => rule%hermite, x => rule%eta)
            rate = c*sum(w*p)
            dv = c*sum(w*slope) - rate/v
            dt = c*sum(w*slope*x)*width/(2*t)
        end associate
    end subroutine target_reactivity

    pure subroutine fast_yield(rule, fast, active, energy, t, critical, y)
        !! active: channels whose target is there
        type(fast_rule_t), intent(in) :: rule
        integer, intent(in) :: fast
        logical, intent(in) :: active(channels)
        real(dp), intent(in) :: energy, t, critical
        type(fast_yield_t), intent(out) :: y
        real(dp) :: top, low, cube, v, g, dg(2), f, df, span, dcube, dtop, dlow, along(3), weight(3)
        integer :: i, k
        if (energy <= join_mean*t) return
        associate (m => isotope_mass(fast))
            top = sqrt(2*energy/m); low = sqrt(2*join_mean*t/m)
            cube = (2*critical/m)**1.5_dp
            dtop = top/(2*energy); dlow = low/(2*t); dcube = 1.5_dp*cube/critical
        end associate
        span = top - low
        do i = 1, steps
            v = low + span*(1 + rule%x(i))/2
            ! Change of this node and of its weight with the energy, temperature, critical energy
            along = [dtop*(1 + rule%x(i))/2, dlow*(1 - rule%x(i))/2, 0.0_dp]
            f = rule%legendre(i)/2*span*v**2/(v**3 + cube)
            df = f*(2/v - 3*v**2/(v**3 + cube))
            weight = df*along + [f/span*dtop, -f/span*dlow, -f/(v**3 + cube)*dcube]
            do k = 1, channels
                if (.not. active(k)) cycle
                call target_reactivity(rule, k, fast, v, t, g, dg(1), dg(2))
                y%rate(k) = y%rate(k) + f*g
                y%drate(k, :) = y%drate(k, :) + weight*g + f*(dg(1)*along &
                    + [0.0_dp, dg(2), 0.0_dp])
            end do
        end do
        y%rest = log((top**3 + cube)/(low**3 + cube))/3
        y%drest(1) = top**2*dtop/(top**3 + cube)
        y%drest(2) = -low**2*dlow/(low**3 + cube)
        y%drest(3) = (1/(top**3 + cube) - 1/(low**3 + cube))*dcube/3
    end subroutine fast_yield

    elemental real(dp) function slowing_time(mass, charge, te, n, logarithm) result(tau)
        !! On electrons of the temperature te and density n [m^-3] [s], (6) of
        !! docs/neutral-beams.md. Mass in u, a product of powers of all arguments
        real(dp), intent(in) :: mass, charge, te, n, logarithm
        real(dp), parameter :: eps0 = 8.8541878128e-12_dp, electron = 9.1093837015e-31_dp, &
            elementary = kev/1.0e3_dp
        real(dp), parameter :: unit = 3*(2*pi)**1.5_dp*(eps0/elementary**2)**2*dalton*kev &
            *sqrt(kev/electron)
        tau = unit*mass*te*sqrt(te)/(charge**2*n*logarithm)
    end function slowing_time

    pure type(fast_slowing_t) function fast_slowing(mass, charge, energy, denergy, plasma, change) &
            result(o)
        !! (1) for an ion of the energy [keV]
        real(dp), intent(in) :: mass, charge, energy, denergy
        type(fast_plasma_t), intent(in) :: plasma, change
        real(dp), parameter :: electron = 9.1093837015e-31_dp/dalton
        associate (p => plasma, d => change)
            call coulomb_electron(p%n, 1.0e3_dp*p%te, o%electrons, d%n, 1.0e3_dp*d%te, o%delectrons)
            call coulomb_fast(p%n, 1.0e3_dp*p%te, 1.0e3_dp*energy, mass, charge*p%charge, p%mass, &
                o%ions, d%n, 1.0e3_dp*d%te, 1.0e3_dp*denergy, o%dions, d%mass, charge*d%charge)
            o%stop = mass/electron*(0.75_dp*sqrt(pi)*electron*p%pair)**(2.0_dp/3)
            o%critical = p%te*o%stop*(o%ions/o%electrons)**(2.0_dp/3)
            o%dcritical = o%critical*(d%te/p%te + 2*(d%pair/p%pair + o%dions/o%ions &
                - o%delectrons/o%electrons)/3)
            o%time = slowing_time(mass, charge, p%te, p%n, o%electrons)
            o%dtime = o%time*(1.5_dp*d%te/p%te - d%n/p%n - o%delectrons/o%electrons)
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
        real(dp) :: sv(channels), dsv(channels), born, dborn, along(3), once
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
                o%of_fast(k, :) = [per(k, a)*n(b), -per(k, a)*fast(b)]
                d%of_fast(k, :) = [dper(k, a)*n(b) + per(k, a)*dn(b), &
                    -dper(k, a)*fast(b) - per(k, a)*dfast(b)]
                if (a /= b) then
                    o%of_fast(k, :) = o%of_fast(k, :) + [per(k, b)*n(a), -per(k, b)*fast(a)]
                    d%of_fast(k, :) = d%of_fast(k, :) + [dper(k, b)*n(a) + per(k, b)*dn(a), &
                        -dper(k, b)*fast(a) - per(k, b)*dfast(a)]
                end if
                ! Thermal pairs that are missing, because one or both of the ions are fast
                o%linear(k) = o%of_fast(k, 1) - once*sv(k)*(n(a)*fast(b) + n(b)*fast(a))
                o%square(k) = o%of_fast(k, 2) + once*sv(k)*fast(a)*fast(b)
                d%linear(k) = d%of_fast(k, 1) - once*(dsv(k)*(n(a)*fast(b) + n(b)*fast(a)) &
                    + sv(k)*(dn(a)*fast(b) + n(a)*dfast(b) + dn(b)*fast(a) + n(b)*dfast(a)))
                d%square(k) = d%of_fast(k, 2) + once*(dsv(k)*fast(a)*fast(b) &
                    + sv(k)*(dfast(a)*fast(b) + fast(a)*dfast(b)))
            end do
        end associate
    end subroutine fast_rates

    pure real(dp) function slowing_density(energy, low, critical) result(rest)
        !! (3) between the energies low and energy
        real(dp), intent(in) :: energy, low, critical
        rest = log((energy**1.5_dp + critical**1.5_dp)/(low**1.5_dp + critical**1.5_dp))/3
    end function slowing_density

    pure real(dp) function fast_pair_reactivity(channel, fast, energy, t, critical) result(rate)
        !! <sigma v_r> [m^3/s] between two populations of slowing ions, isotropic in velocity, (6).
        !! fast, energy, critical: isotope, energy at birth and critical energy of both
        integer, intent(in) :: channel, fast(2)
        real(dp), intent(in) :: energy(2), t, critical(2)
        integer, parameter :: n = 24
        real(dp) :: x(n), w(n), v(n, 2), f(n, 2), mu, a, b, vr(n), p(n), unused(n), m(2)
        integer :: i, j
        rate = 0
        if (fast_target(channel, fast(1)) /= fast(2)) return
        if (any(energy <= join_mean*t)) return
        call gauss_legendre(n, x, w)
        m = isotope_mass(fast); mu = product(m)/sum(m)
        do i = 1, 2
            a = sqrt(2*join_mean*t/m(i)); b = sqrt(2*energy(i)/m(i))
            v(:, i) = a + (b - a)*(1 + x)/2
            f(:, i) = w*v(:, i)**2/(v(:, i)**3 + (2*critical(i)/m(i))**1.5_dp)
            f(:, i) = f(:, i)/sum(f(:, i))
        end do
        do i = 1, n
            do j = 1, n
                a = abs(v(i, 1) - v(j, 2)); b = v(i, 1) + v(j, 2)
                vr = a + (b - a)*(1 + x)/2
                call channel_product(channel, max(mu*vr**2/2, 1.0e-3_dp), p, unused)
                rate = rate + f(i, 1)*f(j, 2)*sum(w*p)*(b - a)/2/(mu*v(i, 1)*v(j, 2))
            end do
        end do
        rate = rate*unit_speed*millibarn
    end function fast_pair_reactivity
end module milca_beam_fusion
