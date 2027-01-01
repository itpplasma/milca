program test_divertor_detachment
    ! Heat balance along an open field line: two-point model of the edge background, closed
    ! forms for power-law cooling and for cross-field loss alone, field expansion, share of
    ! the power that arrives, derivatives against differences and both directions of the solve.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: elementary_charge_si
    use milca_edge_background, only: b1_t, b1_tube_t, b1_setup, b1_tube, B1_OK
    use milca_edge_cooling_rate
    use milca_divertor_detachment
    implicit none
    real(dp), parameter :: ev = elementary_charge_si
    integer :: status
    call two_point()
    call limits()
    call power_law(0.0_dp)
    call power_law(1.3_dp)
    call power_law(-0.5_dp)
    call exact_length()
    call cross_field()
    call expansion()
    call across_island()
    call cooling_fits()
    call balance()
    call derivatives()
    call both_ways()
    print '(a)', 'divertor detachment: ok'
contains
    function tube() result(d)
        type(detachment_t) :: d
        integer :: st
        d%flux = 5e8_dp; d%density = 3.3e19_dp; d%length = 20; d%length_divertor = 5
        d%conductivity = 2390
        d%species = [cooling_t :: cooling_t(), cooling_t()]
        call cooling_species('N ', d%species(1), st)
        call require(st == COOLING_OK, 'nitrogen')
        call cooling_species('Ar', d%species(2), st)
        call require(st == COOLING_OK, 'argon')
        d%share = [1.0_dp, 0.05_dp]
        d%fixed = [0.0_dp, 0.0_dp]
    end function tube

    !> Without layer, loss and impurity: the two-point model of milca_edge_background.
    subroutine two_point()
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        type(b1_t) :: b
        type(b1_tube_t) :: t
        real(dp), parameter :: density(4) = [3e18_dp, 1e19_dp, 3e19_dp, 8e19_dp]
        integer :: i
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        do i = 1, size(density)
            d%density = density(i)
            b%n_sep = density(i); b%q_sep = d%flux; b%m_i = d%mass
            call b1_setup(b, status)
            call require(status == B1_OK, 'background')
            call b1_tube(b, 0.0_dp, d%length, t, status)
            d%sheath = b%gamma
            d%conductivity = b%kappa0*ev**3.5_dp
            call detachment_target(d, 0.0_dp, r, status, coldest=0.1_dp)
            call require(status == DETACHMENT_OK, 'state without impurity')
            call close(r%upstream_temperature, t%t_u/ev, 1e-9_dp, 'two-point upstream T')
            call close(r%target_temperature, t%t_t/ev, 1e-8_dp, 'two-point target T')
            call close(r%target_density, t%n_t, 1e-8_dp, 'two-point target density')
            call close(r%target_flux, d%flux, 1e-10_dp, 'all heat arrives')
        end do
    end subroutine two_point

    !> Conduction limited: T_u = (7 q L/2 kappa)^(2/7), T_t = (m/2e)(2 q/(gamma e n T_u))^2.
    !> Sheath limited: T_t = T_u = ((m/2e)(2 q/(gamma e n))^2)^(1/3).
    subroutine limits()
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        real(dp) :: tu, tt, square
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        d%length = 200; d%density = 6e19_dp
        call detachment_target(d, 0.0_dp, r, status, coldest=1e-3_dp)
        call require(status == DETACHMENT_OK, 'conduction limit solved')
        square = d%mass/(2*ev)*(2*d%flux/(d%sheath*ev*d%density))**2
        tu = (3.5_dp*d%flux*d%length/d%conductivity)**(2.0_dp/7)
        tt = square/tu**2
        call close(r%upstream_temperature, tu, 1e-3_dp, 'conduction limit upstream')
        call close(r%target_temperature, tt, 2e-3_dp, 'conduction limit target')
        d%length = 0.02_dp; d%length_divertor = 0.01_dp; d%density = 1e19_dp
        square = d%mass/(2*ev)*(2*d%flux/(d%sheath*ev*d%density))**2
        call detachment_target(d, 0.0_dp, r, status)
        call require(status == DETACHMENT_OK, 'sheath limit solved')
        call close(r%target_temperature, square**(1.0_dp/3), 1e-3_dp, 'sheath limit')
    end subroutine limits

    !> L = l0 T^m: q_u^2 - q_t^2 = 2 kappa p^2 c l0 (T_u^(m+3/2) - T_t^(m+3/2))/(m + 3/2).
    subroutine power_law(m)
        real(dp), intent(in) :: m
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        real(dp), parameter :: l0 = 1e-33_dp
        real(dp) :: c, p
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        d%species = [cooling_power_law(l0, m)]
        d%share = [1.0_dp]; d%fixed = [0.0_dp]
        call detachment_threshold(d, 5.0_dp, r, status)
        call require(status == DETACHMENT_OK, 'power law solved')
        p = d%density*r%upstream_temperature
        c = (d%flux**2 - r%target_flux**2)*(m + 1.5_dp)/(2*d%conductivity*p**2*l0 &
            *(r%upstream_temperature**(m + 1.5_dp) - 5.0_dp**(m + 1.5_dp)))
        call close(r%concentration, c, 1e-10_dp, 'power-law cooling')
        ! Full detachment: the flux at the target drops out for a cold target.
        call detachment_threshold(d, 0.01_dp, r, status)
        call require(status == DETACHMENT_OK, 'cold target solved')
        c = d%flux**2*(m + 1.5_dp)/(2*d%conductivity*l0*d%density**2 &
            *r%upstream_temperature**(m + 3.5_dp))
        call close(r%concentration, c, 1.0e-2_dp, 'all power radiated')
    end subroutine power_law

    !> L = l0 T^2 makes q^2 linear in T^(7/2): L_line = 2 kappa (q_u - q_t)/(a l0), with
    !> a = 2 kappa p^2 c.
    subroutine exact_length()
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        real(dp), parameter :: l0 = 1e-35_dp
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        d%species = [cooling_power_law(l0, 2.0_dp)]
        d%share = [1.0_dp]; d%fixed = [0.0_dp]
        call detachment_threshold(d, 5.0_dp, r, status)
        call require(status == DETACHMENT_OK, 'square law solved')
        call close(d%length, (d%flux - r%target_flux)/((d%density*r%upstream_temperature)**2 &
            *r%concentration*l0), 1e-10_dp, 'length for L ~ T^2')
    end subroutine exact_length

    !> Loss alone is constant along the line: q_u - q_t = e s p L. T_u from the integral of
    !> dT^(7/2) = 7 q dx/(2 kappa) with q linear in x.
    subroutine cross_field()
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        real(dp) :: drop
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        d%flux = 5e7_dp; d%length = 180; d%length_divertor = 40; d%density = 4e19_dp
        d%loss = 0.75_dp/0.05_dp**2
        call detachment_target(d, 0.0_dp, r, status, coldest=0.1_dp)
        call require(status == DETACHMENT_OK, 'cross-field loss solved')
        drop = ev*d%loss*d%density*r%upstream_temperature*d%length
        call close(d%flux - r%target_flux, drop, 1e-9_dp, 'loss across the field')
        call require(drop > 0.1_dp*d%flux, 'loss matters')
        call close(r%upstream_temperature**3.5_dp - r%target_temperature**3.5_dp, &
            3.5_dp/d%conductivity*d%length*(d%flux + r%target_flux)/2, 1e-9_dp, &
            'conduction of the remaining heat')
    end subroutine cross_field

    !> Conduction across the island adds e D p ln(T_u/T_t) to (2 kappa/7) (T_u^(7/2) -
    !> T_t^(7/2)) in the conducted heat q L, with D = (chi_e + chi_i)/pitch^2.
    subroutine across_island()
        type(detachment_t) :: d
        type(detachment_result_t) :: r, without
        real(dp) :: across
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        d%flux = 2e7_dp; d%length = 90; d%length_divertor = 20; d%density = 4e19_dp
        call detachment_target(d, 0.0_dp, without, status, coldest=0.1_dp)
        d%cross = 3/2.5e-3_dp**2
        call detachment_target(d, 0.0_dp, r, status, coldest=0.1_dp)
        call require(status == DETACHMENT_OK, 'conduction across the island solved')
        across = ev*d%cross*d%density*r%upstream_temperature &
            *log(r%upstream_temperature/r%target_temperature)
        call close(d%conductivity*2/7*(r%upstream_temperature**3.5_dp &
            - r%target_temperature**3.5_dp) + across, d%flux*d%length, 1e-9_dp, 'both channels')
        call require(across > 0.05_dp*d%flux*d%length .and. r%target_temperature &
            > without%target_temperature, 'the second channel warms the target')
    end subroutine across_island

    !> Conduction through a tube that widens by the factor b at the divertor entrance.
    subroutine expansion()
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        d = tube()
        d%layer = DETACHMENT_NO_LAYER
        d%expansion = 3
        call detachment_target(d, 0.0_dp, r, status, coldest=0.01_dp)
        call require(status == DETACHMENT_OK, 'expansion solved')
        call close(r%target_flux, d%flux/3, 1e-10_dp, 'power through the wider tube')
        call close(r%upstream_temperature**3.5_dp - r%target_temperature**3.5_dp, &
            3.5_dp*d%flux/d%conductivity*(15 + 5/3.0_dp), 1e-9_dp, 'conduction in both parts')
    end subroutine expansion

    !> Both sides of every edge of the fits agree within the jumps of the published fits, and
    !> hot ions are bare nuclei.
    subroutine cooling_fits()
        character(2), parameter :: name(5) = [character(2) :: 'C', 'N', 'O', 'Ne', 'Ar']
        type(cooling_t) :: s
        real(dp), parameter :: nucleus(5) = [6.0_dp, 7.0_dp, 8.0_dp, 10.0_dp, 18.0_dp]
        !> Puetterich et al., Nucl. Fusion 50, 025012 (2010), Table 2: T [eV], L [W m^3], charge
        real(dp), parameter :: tungsten(3, 6) = reshape([ &
            100.0_dp, 1.67e-31_dp, 13.47_dp, 500.0_dp, 2.91e-31_dp, 22.81_dp, &
            2000.0_dp, 4.38e-31_dp, 33.93_dp, 5000.0_dp, 1.87e-31_dp, 46.72_dp, &
            1.0e4_dp, 1.33e-31_dp, 54.58_dp, 4.0e4_dp, 4.95e-32_dp, 66.83_dp], [3, 6])
        real(dp) :: left, right, a, b, z
        integer :: i, k, n
        do i = 1, size(name)
            call cooling_species(name(i), s, status)
            do k = 2, 6
                call cooling_rate(s, s%edge(k), 0.99_dp*s%edge(k), 1e17_dp, left, a, b)
                call cooling_rate(s, s%edge(k), 1.01_dp*s%edge(k), 1e17_dp, right, a, b)
                call close(left, right, 0.25_dp, 'edge of the fit '//name(i))
                ! Without a jump the integral of the derivative is the difference of the rates.
                b = 0
                do n = 1, 1000
                    call cooling_rate_smooth(s, s%edge(k)*(0.94_dp + (n - 0.5_dp)*0.12e-3_dp), &
                        1e17_dp, z, a)
                    b = b + a*s%edge(k)*0.12e-3_dp
                end do
                call cooling_rate(s, 0.94_dp*s%edge(k), 0.94_dp*s%edge(k), 1e17_dp, left, a, z)
                call cooling_rate(s, 1.06_dp*s%edge(k), 1.06_dp*s%edge(k), 1e17_dp, right, a, z)
                call close(left + b, right, 1e-4_dp, 'rate without jumps '//name(i))
            end do
            call cooling_charge(s, 1e4_dp, 1e19_dp, z, a)
            call close(z, nucleus(i), 0.05_dp, 'fully stripped '//name(i))
        end do
        call cooling_species('W', s, status)
        do i = 1, size(tungsten, 2)
            call cooling_rate(s, tungsten(1, i), tungsten(1, i), 1e19_dp, left, a, b)
            call close(left, tungsten(2, i), 0.05_dp, 'cooling factor of tungsten')
            call cooling_charge(s, tungsten(1, i), 1e19_dp, z, a)
            call close(z, tungsten(3, i), 0.01_dp, 'mean charge of tungsten')
        end do
        call cooling_species('Xx', s, status)
        call require(status == COOLING_UNKNOWN, 'unknown species refused')
    end subroutine cooling_fits

    subroutine balance()
        type(detachment_t) :: d
        type(detachment_result_t) :: r
        d = tube()
        d%expansion = 3; d%loss = 200; d%fixed = [0.0_dp, 5e-4_dp]
        call detachment_threshold(d, 4.0_dp, r, status)
        call require(status == DETACHMENT_OK, 'full model solved')
        call close(r%radiated + r%lost + r%layer + r%transmitted, 1.0_dp, 1e-9_dp, 'power balance')
        call require(min(r%radiated, r%lost, r%layer, r%transmitted) > 1e-3_dp, 'all sinks act')
        ! End of the layer by calc_electron_temp_from_cc_fit of github.com/cfs-energy/
        ! extended-lengyel, commit 86af1257, at 10 eV.
        call detachment_threshold(d, 10.0_dp, r, status)
        call close(r%layer_temperature, 10.700548163889378_dp, 1e-6_dp, 'layer temperature')
        call detachment_threshold(d, 4.0_dp, r, status)
        ! Heat through the sheath and pressure of the target.
        call close(r%target_flux, d%sheath*r%target_density*4*ev*sqrt(2*4*ev/d%mass), 1e-12_dp, &
            'sheath')
        call close(r%target_density*4, d%density*r%upstream_temperature/2*d%layer(1, 2) &
            *(1 - exp(-4/d%layer(2, 2)))**d%layer(3, 2), 1e-12_dp, 'pressure at the target')
    end subroutine balance

    subroutine derivatives()
        type(detachment_t) :: d, e
        type(detachment_result_t) :: r, up, down
        real(dp) :: given(2), h, p, q(DETACHMENT_NOUT), scale(DETACHMENT_NOUT)
        integer :: i, k, mode
        d = tube()
        d%expansion = 3; d%loss = 200; d%fixed = [0.0_dp, 5e-4_dp]; d%cross = 2e6_dp
        given = [6.0_dp, 0.0_dp]
        call detachment_threshold(d, given(1), r, status)
        given(2) = 0.6_dp*r%concentration
        do mode = 1, 2
            call solve(d, given(mode), mode, r)
            scale = outputs(r)
            do i = 1, DETACHMENT_NIN
                do k = 1, 2
                    e = d
                    p = given(mode)
                    h = merge(1, -1, k == 1)*1e-5_dp
                    select case (i)
                    case (IN_FLUX); e%flux = d%flux*(1 + h)
                    case (IN_DENSITY); e%density = d%density*(1 + h)
                    case (IN_LENGTH); e%length = d%length*(1 + h)
                    case (IN_LENGTH_DIVERTOR); e%length_divertor = d%length_divertor*(1 + h)
                    case (IN_EXPANSION); e%expansion = d%expansion*(1 + h)
                    case (IN_SHEATH); e%sheath = d%sheath*(1 + h)
                    case (IN_MASS); e%mass = d%mass*(1 + h)
                    case (IN_CONDUCTIVITY); e%conductivity = d%conductivity*(1 + h)
                    case (IN_LOSS); e%loss = d%loss*(1 + h)
                    case (IN_COOLING); e%cooling = d%cooling*(1 + h)
                    case (IN_NE_TAU); e%ne_tau = d%ne_tau*(1 + h)
                    case (IN_CROSS); e%cross = d%cross*(1 + h)
                    case (IN_GIVEN); p = p*(1 + h)
                    end select
                    if (k == 1) call solve(e, p, mode, up)
                    if (k == 2) call solve(e, p, mode, down)
                end do
                q = (outputs(up) - outputs(down))/(2e-5_dp*value(d, i, given(mode)))
                call require(all(abs(q - r%derivative(:, i)) <= 1e-6_dp*abs(scale) &
                    /value(d, i, given(mode))), 'derivative')
            end do
        end do
    end subroutine derivatives

    subroutine solve(d, given, mode, r)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: given
        integer, intent(in) :: mode
        type(detachment_result_t), intent(out) :: r
        if (mode == 1) call detachment_threshold(d, given, r, status)
        if (mode == 2) call detachment_target(d, given, r, status)
        call require(status == DETACHMENT_OK, 'solved')
    end subroutine solve

    pure real(dp) function value(d, i, given)
        type(detachment_t), intent(in) :: d
        integer, intent(in) :: i
        real(dp), intent(in) :: given
        real(dp) :: p(DETACHMENT_NIN)
        p = [d%flux, d%density, d%length, d%length_divertor, d%expansion, d%sheath, d%mass, &
            d%conductivity, d%loss, d%cooling, d%ne_tau, d%cross, given]
        value = p(i)
    end function value

    pure function outputs(r) result(o)
        type(detachment_result_t), intent(in) :: r
        real(dp) :: o(DETACHMENT_NOUT)
        o = [r%target_temperature, r%upstream_temperature, r%divertor_temperature, &
            r%concentration, r%target_flux, r%target_density, r%radiated, r%lost]
    end function outputs

    subroutine both_ways()
        type(detachment_t) :: d
        type(detachment_result_t) :: r, t
        real(dp) :: error(DETACHMENT_NOUT), relative(DETACHMENT_NIN)
        d = tube()
        d%expansion = 3
        call detachment_threshold(d, 33.0_dp, r, status)
        call detachment_target(d, r%concentration, t, status)
        call close(t%target_temperature, 33.0_dp, 1e-8_dp, 'threshold and target agree')
        ! Cooling that falls with temperature gives three states, the hottest is returned.
        call detachment_threshold(d, 8.0_dp, r, status)
        call detachment_target(d, r%concentration, t, status)
        call require(t%roots == 3 .and. t%target_temperature > 20, 'hottest of three states')
        call close(t%concentration, r%concentration, 1e-12_dp, 'given concentration')
        ! Enough impurity leaves no state above the coldest temperature.
        call detachment_threshold(d, 1.0_dp, r, status)
        call detachment_target(d, 20*abs(r%concentration), t, status)
        call require(status == DETACHMENT_COLDER, 'detached')
        relative = 0
        relative(IN_FLUX) = 0.1_dp
        error = detachment_error(d, r, 1.0_dp, relative)
        call close(error(OUT_CONCENTRATION), 0.1_dp*d%flux &
            *abs(r%derivative(OUT_CONCENTRATION, IN_FLUX)), 1e-12_dp, 'error of one input')
        d%length_divertor = 30
        call detachment_threshold(d, 8.0_dp, r, status)
        call require(status == DETACHMENT_INVALID, 'divertor longer than the line refused')
    end subroutine both_ways

    subroutine close(a, b, tol, what)
        real(dp), intent(in) :: a, b, tol
        character(*), intent(in) :: what
        if (abs(a - b) <= tol*abs(b)) return
        print '(2a,3es24.15)', 'mismatch: ', what, a, b, a/b - 1
        error stop 1
    end subroutine close

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(2a)', 'failed: ', what
        error stop 1
    end subroutine require
end program test_divertor_detachment
