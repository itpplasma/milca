module milca_runaway_rates
    !! Local laws of a cold plasma after a thermal quench (docs/disruption-runaways.md): electric
    !! field, generation of runaway electrons and temperature of hydrogen with neon or argon.
    !! Densities in 1e20 m^-3, SI otherwise.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use milca_coulomb_logarithm, only: coulomb_electron
    use milca_plasma_closure_leaves, only: spitzer_conductivity, spitzer_conductivity_jvp
    use milca_edge_cooling_rate, only: cooling_t, cooling_species, cooling_rate, cooling_charge
    use milca_current_quench_leaves
    implicit none
    private
    public :: quench_plasma_t, quench_plasma_build, local_rates, runaway_threshold, &
        critical_momentum, runaway_folds, quench_composition, thermal_conduction, &
        dreicer_fraction

    !> Arguments of local_rates: current density and runaway current density [A/m^2], ln(T_e/eV),
    !> densities of hydrogen, impurity and tritium, photon flux [m^-2 s^-1], magnetic field [T],
    !> factors on radiation, conductivity, avalanche, Dreicer rate and critical field, and the loss
    !> of runaway electrons to the wall per time [1/s]
    integer, parameter, public :: AT_CURRENT = 1, AT_RUNAWAY = 2, AT_TEMPERATURE = 3, &
        AT_HYDROGEN = 4, AT_IMPURITY = 5, AT_TRITIUM = 6, AT_PHOTONS = 7, AT_FIELD = 8, &
        AT_RADIATION = 9, AT_CONDUCTIVITY = 10, AT_AVALANCHE = 11, AT_DREICER = 12, &
        AT_CRITICAL = 13, AT_LOSS = 14, ARGUMENTS = 14
    !> Results: electric field [V/m], d(runaway current density)/dt, d ln T/dt, growth rate [1/s]
    integer, parameter, public :: RATE_FIELD = 1, RATE_RUNAWAY = 2, RATE_TEMPERATURE = 3, &
        RATE_GROWTH = 4, RATES = 4

    integer, parameter :: nodes = 16
    !> Excess of the avalanche near the critical field, fitted to the kinetic equation
    real(dp), parameter :: threshold_excess = 0.42_dp
    !> Width in ln T of the blend of two ranges of a fit
    real(dp), parameter :: blend = 0.2_dp*log(10.0_dp)
    real(dp), parameter :: density_unit = 1.0e20_dp, rest = 510998.95_dp   ! m c^2 [eV]
    real(dp), parameter, public :: current_unit = 4.80320471e9_dp   ! e c 1e20 [A m]
    real(dp), parameter :: tritium_rate = log(2.0_dp)/3.888e8_dp
    real(dp), parameter :: compton_area = 2.4946e-29_dp     ! pi r_0^2 [m^2]

    type :: quench_plasma_t
        real(dp) :: zn = 0                      !! nuclear charge of the impurity
        type(cooling_t) :: species
        real(dp) :: ne_tau = 0                  !! density times residence time [m^-3 s]
        !> ln of the screening length and of m c^2 over the mean excitation energy against charge
        real(dp) :: screen(3) = 0, excite(3) = 0
        logical :: partial_screening = .true.   !! false: Rosenbluth and Putvinski 1997
        logical :: hold_temperature = .false.
        real(dp) :: node(nodes) = 0, weight(nodes) = 0
        !> ln of the kinetic Dreicer rate over that of dreicer_rate at the nodes of ln(E/E_D), ln T
        !> and ln(impurity/hydrogen), for the density of its construction. Without it the rate of
        !> complete screening holds. E_D = E_c m c^2/T with the thermal Coulomb logarithm
        real(dp), allocatable :: dreicer(:, :, :), dreicer_field(:), dreicer_temperature(:), &
            dreicer_ratio(:)
    end type quench_plasma_t

contains

    subroutine quench_plasma_build(impurity, ne_tau, plasma, status)
        !! impurity: 'Ne' or 'Ar'. ne_tau [m^-3 s]: density times residence time, 1e19 and more is
        !! the equilibrium of ionisation and recombination
        character(*), intent(in) :: impurity
        real(dp), intent(in) :: ne_tau
        type(quench_plasma_t), intent(out) :: plasma
        integer, intent(out) :: status
        status = 1
        if (.not. ne_tau >= 1.0e16_dp) return
        plasma%ne_tau = ne_tau
        ! Screening: quadratic fits of table 1 of Hesslow et al., J. Plasma Phys. 84, 905840605
        ! (2018),
        ! within 4 % and of table A1 of Plasma Phys. Control. Fusion 60, 074010 (2018), within 5 %
        select case (impurity)
        case ('Ne')
            plasma%zn = 10
            plasma%screen = [4.6905_dp, -0.06541_dp, -0.01047_dp]
            plasma%excite = [8.1583_dp, -0.09167_dp, -0.01786_dp]
        case ('Ar')
            plasma%zn = 18
            plasma%screen = [4.5785_dp, -0.07419_dp, -0.001517_dp]
            plasma%excite = [7.9042_dp, -0.12679_dp, -0.004167_dp]
        case default
            return
        end select
        call cooling_species(impurity, plasma%species, status)
        if (status /= 0) return
        call gauss_legendre(nodes, plasma%node, plasma%weight)
        plasma%node = (1 + plasma%node)/2; plasma%weight = plasma%weight/2
    end subroutine quench_plasma_build

    pure subroutine fits(plasma, w, charge, z, z_w)
        !! ln of the mean charge or of the radiated power [W m^3] and its derivative in w = ln T.
        !! A C1 blend replaces the jumps between the ranges of the fits, below 1 eV the power law of
        !! 1 eV continues.
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: w
        logical, intent(in) :: charge
        real(dp), intent(out) :: z, z_w
        real(dp) :: border(7), a, b, da, db
        integer :: k
        border = log(merge(plasma%species%charge_edge, plasma%species%edge, charge))
        do k = 2, 6
            if (abs(w - border(k)) >= blend/2) cycle
            call one(w, border(k) - blend, a, da)
            call one(w, border(k) + blend, b, db)
            call blend_fits(w, border(k), blend, a, b, z)
            call blend_fits_jvp(w, border(k), blend, a, b, 1.0_dp, 0.0_dp, 0.0_dp, da, db, z_w)
            return
        end do
        call one(max(w, 0.0_dp), w, z, z_w)
        z = z + z_w*min(w, 0.0_dp)
    contains
        pure subroutine one(at, range, y, y_w)
            real(dp), intent(in) :: at, range
            real(dp), intent(out) :: y, y_w
            real(dp) :: t, slope, unused
            ! Inside the range of the table by more than the rounding of exp(0)
            t = max(exp(at), 1 + 1.0e-12_dp)
            if (charge) then
                call cooling_charge(plasma%species, t, plasma%ne_tau, y, unused, exp(range), slope)
            else
                call cooling_rate(plasma%species, t, exp(range), plasma%ne_tau, y, slope, unused)
            end if
            y_w = slope*t/y; y = log(y)
        end subroutine one
    end subroutine fits

    pure subroutine quench_composition(plasma, u, z, z_w, ne, zeff, lam0, lamc)
        !! Charge of the impurity and its slope in ln T, electron density, effective charge, Coulomb
        !! logarithms of thermal and of relativistic electrons
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp), intent(out) :: z, z_w, ne, zeff, lam0, lamc
        call fits(plasma, u(AT_TEMPERATURE), .true., z, z_w)
        z = exp(z); z_w = z*z_w
        call plasma_charge(u(AT_HYDROGEN), u(AT_IMPURITY), z, ne, zeff)
        call coulomb_electron(ne*density_unit, exp(u(AT_TEMPERATURE)), lam0)
        ! Hesslow et al., Plasma Phys. Control. Fusion 60, 074010 (2018), (2)
        lamc = lam0 + (log(rest) - u(AT_TEMPERATURE))/2
    end subroutine quench_composition

    pure subroutine local_rates(plasma, u, rate, jacobian)
        !! rate(RATES) and its derivatives in all arguments u(ARGUMENTS)
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp), intent(out) :: rate(RATES)
        real(dp), intent(out), optional :: jacobian(RATES, ARGUMENTS)
        real(dp) :: du(ARGUMENTS), z, z_w, cool, cool_w, ne, zeff, lam0, lamc, sigma, efield, ec, &
            ratio
        real(dp) :: t, bound, lnn, lnn_q, q, growth, dreicer, share, compton, heat, x, ds, dd, &
            part, one
        real(dp) :: dz, dne, dzeff, dlam0, dlamc, dsigma, defield, dec, dratio, dbound, dlnn, dq
        real(dp) :: dgrowth, ddreicer, dshare, dcompton, dheat, share_q, compton_q, eeff, deeff, &
            held, near, factor, slope(3), dpart
        integer :: k
        associate (w => u(AT_TEMPERATURE), nd => u(AT_HYDROGEN), nz => u(AT_IMPURITY), &
                zn => plasma%zn, a => plasma%screen, b => plasma%excite)
            call quench_composition(plasma, u, z, z_w, ne, zeff, lam0, lamc)
            call fits(plasma, w, .false., cool, cool_w)
            t = exp(w)
            call spitzer_conductivity(t, zeff, lam0, sigma)
            efield = (u(AT_CURRENT) - u(AT_RUNAWAY))/(u(AT_CONDUCTIVITY)*sigma)
            call field_unit(ne, lamc, ec)
            ratio = 1; bound = 0
            if (plasma%partial_screening) then
                bound = nz*(zn - z)
                call critical_ratio(lamc, ne, zeff, nz, z, zn, a(1), a(2), a(3), b(1), b(2), b(3), &
                    u(AT_FIELD), ratio)
            end if
            eeff = u(AT_CRITICAL)*ratio*ec
            ! Below the critical field the momentum at the critical field serves for the decay
            held = merge(0.0_dp, 1.0_dp, efield < eeff)
            x = merge(eeff, efield, efield < eeff)/ec
            call momentum(plasma, lamc, ne, zeff, nz, z, x, q, lnn, lnn_q)
            near = 0
            if (plasma%partial_screening .and. efield > eeff) near = threshold_excess
            call avalanche_rate(efield, eeff, lamc, ne, bound, lnn, near, growth)
            call sources(plasma, q, share, share_q, compton, compton_q)
            dreicer = 0
            call field_unit(ne, lam0, part)
            if (efield > 1.01_dp*part) then
                call dreicer_rate(efield, ne, zeff, w, lam0, dreicer)
                if (allocated(plasma%dreicer)) then
                    call kinetic_factor(plasma, [log(efield/(part*rest)) + w, w, &
                        log(max(nz, tiny(nz))/nd)], factor, slope)
                    dreicer = dreicer*exp(factor)
                end if
            end if
            call temperature_rate(u(AT_CURRENT) - u(AT_RUNAWAY), efield, ne, nd, nz, w, cool, &
                u(AT_RADIATION), heat)
            one = merge(0.0_dp, 1.0_dp, plasma%hold_temperature)
            rate(RATE_FIELD) = efield
            rate(RATE_GROWTH) = u(AT_AVALANCHE)*growth
            rate(RATE_RUNAWAY) = (rate(RATE_GROWTH) - u(AT_LOSS))*u(AT_RUNAWAY) &
                + u(AT_DREICER)*dreicer &
                + current_unit*(tritium_rate*u(AT_TRITIUM)*share &
                + compton_area*u(AT_PHOTONS)*(nd + zn*nz)*compton)
            rate(RATE_TEMPERATURE) = one*heat
            if (.not. present(jacobian)) return
            do k = 1, ARGUMENTS
                du = 0; du(k) = 1
                associate (dw => du(AT_TEMPERATURE), dnd => du(AT_HYDROGEN), dnz => du(AT_IMPURITY))
                    dz = z_w*dw
                    call plasma_charge_jvp(nd, nz, z, dnd, dnz, dz, dne, dzeff)
                    call coulomb_electron(ne*density_unit, t, lam0, dne*density_unit, t*dw, dlam0)
                    dlamc = dlam0 - dw/2
                    call spitzer_conductivity_jvp(t, zeff, lam0, t*dw, dzeff, dlam0, dsigma)
                    defield = (du(AT_CURRENT) - du(AT_RUNAWAY))/(u(AT_CONDUCTIVITY)*sigma) &
                        - efield*(du(AT_CONDUCTIVITY)/u(AT_CONDUCTIVITY) + dsigma/sigma)
                    call field_unit_jvp(ne, lamc, dne, dlamc, dec)
                    dratio = 0; dbound = 0; dlnn = dzeff/(1 + zeff)
                    if (plasma%partial_screening) then
                        dbound = dnz*(zn - z) - nz*dz
                        call critical_ratio_jvp(lamc, ne, zeff, nz, z, zn, a(1), a(2), a(3), b(1), &
                            b(2), b(3), u(AT_FIELD), dlamc, dne, dzeff, dnz, dz, 0.0_dp, 0.0_dp, &
                            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, du(AT_FIELD), dratio)
                        call collision_logs_jvp(lamc, ne, zeff, nz, z, zn, a(1), a(2), a(3), b(1), &
                            b(2), b(3), q, dlamc, dne, dzeff, dnz, dz, 0.0_dp, 0.0_dp, 0.0_dp, &
                            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, ds, dd)
                        dlnn = ds + dd
                    end if
                    deeff = eeff*(du(AT_CRITICAL)/u(AT_CRITICAL) + dratio/ratio + dec/ec)
                    ! Implicit derivative of 4 q + 2 ln x = lnn(q)
                    dq = (dlnn - 2*((held*defield + (1 - held)*deeff)/(x*ec) - dec/ec))/(4 - lnn_q)
                    dlnn = dlnn + lnn_q*dq
                    call avalanche_rate_jvp(efield, eeff, lamc, ne, bound, lnn, near, defield, &
                        deeff, dlamc, dne, dbound, dlnn, 0.0_dp, dgrowth)
                    dshare = share_q*dq; dcompton = compton_q*dq
                    ddreicer = 0
                    if (efield > 1.01_dp*part) then
                        call dreicer_rate_jvp(efield, ne, zeff, w, lam0, defield, dne, dzeff, dw, &
                            dlam0, ddreicer)
                        if (allocated(plasma%dreicer)) then
                            call field_unit_jvp(ne, lam0, dne, dlam0, dpart)
                            ddreicer = exp(factor)*ddreicer + dreicer*dot_product(slope, &
                                [defield/efield - dpart/part + dw, dw, dnz/max(nz, tiny(nz)) &
                                - dnd/nd])
                        end if
                    end if
                    call temperature_rate_jvp(u(AT_CURRENT) - u(AT_RUNAWAY), efield, ne, nd, nz, &
                        w, cool, u(AT_RADIATION), du(AT_CURRENT) - du(AT_RUNAWAY), defield, dne, &
                        dnd, dnz, dw, cool_w*dw, du(AT_RADIATION), dheat)
                    jacobian(RATE_FIELD, k) = defield
                    jacobian(RATE_GROWTH, k) = du(AT_AVALANCHE)*growth + u(AT_AVALANCHE)*dgrowth
                    jacobian(RATE_RUNAWAY, k) = jacobian(RATE_GROWTH, k)*u(AT_RUNAWAY) &
                        + (rate(RATE_GROWTH) - u(AT_LOSS))*du(AT_RUNAWAY) &
                        - du(AT_LOSS)*u(AT_RUNAWAY) + du(AT_DREICER)*dreicer &
                        + u(AT_DREICER)*ddreicer &
                        + current_unit*(tritium_rate*(du(AT_TRITIUM)*share + u(AT_TRITIUM)*dshare) &
                        + compton_area*(du(AT_PHOTONS)*(nd + zn*nz)*compton &
                        + u(AT_PHOTONS)*((dnd + zn*dnz)*compton + (nd + zn*nz)*dcompton)))
                    jacobian(RATE_TEMPERATURE, k) = one*dheat
                end associate
            end do
        end associate
    end subroutine local_rates

    pure subroutine kinetic_factor(plasma, at, value, slope)
        !! Polynomial in the three arguments, constant outside of its range
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: at(3)
        real(dp), intent(out) :: value, slope(3)
        real(dp) :: a(size(plasma%dreicer_field), 2), b(size(plasma%dreicer_temperature), 2), &
            c(size(plasma%dreicer_ratio), 2)
        integer :: i, j
        call basis(plasma%dreicer_field, at(1), a)
        call basis(plasma%dreicer_temperature, at(2), b)
        call basis(plasma%dreicer_ratio, at(3), c)
        value = 0; slope = 0
        do j = 1, size(c, 1)
            do i = 1, size(b, 1)
                associate (line => plasma%dreicer(:, i, j))
                    value = value + dot_product(a(:, 1), line)*b(i, 1)*c(j, 1)
                    slope = slope + [dot_product(a(:, 2), line)*b(i, 1)*c(j, 1), &
                        dot_product(a(:, 1), line)*b(i, 2)*c(j, 1), &
                        dot_product(a(:, 1), line)*b(i, 1)*c(j, 2)]
                end associate
            end do
        end do
    contains
        pure subroutine basis(x, at, phi)
            !! Lagrange polynomials and derivatives of the increasing nodes x, held at the ends,
            !! of the four nearest of more than seven: the charge has kinks in the temperature
            real(dp), intent(in) :: x(:), at
            real(dp), intent(out) :: phi(:, :)
            real(dp) :: t
            integer :: n, m, a
            n = size(x)
            t = min(max(at, x(1)), x(n))
            a = 1; m = n
            if (n > 7) then
                m = 4; a = min(max(count(x <= t) - 1, 1), n - 3)
            end if
            phi = 0
            call lagrange_weights(m, t, x(a:a + m - 1), phi(a:a + m - 1, 1))
            if (n > 1 .and. at > x(1) .and. at < x(n)) &
                call lagrange_deriv_weights(m, t, x(a:a + m - 1), phi(a:a + m - 1, 2))
        end subroutine basis
    end subroutine kinetic_factor

    pure subroutine thermal_conduction(plasma, u, length, stochastic, across, k, du_k, dpar_k)
        !! k: heat conduction [W/(m eV)] of field lines that wander with stochastic = delta B/B over
        !! the length [m] and of the diffusivity across [m^2/s], heat capacity per volume and ln T
        !! [J/m^3], with derivatives in ln T, hydrogen, impurity and in stochastic, across
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS), length, stochastic, across
        real(dp), intent(out) :: k(2), du_k(2, 3), dpar_k(2, 2)
        real(dp) :: z, z_w, ne, zeff, lam0, lamc, sigma, t, d(5), dz, dne, dzeff, dlam0, &
            dsigma, dk(2)
        integer :: i
        call quench_composition(plasma, u, z, z_w, ne, zeff, lam0, lamc)
        associate (w => u(AT_TEMPERATURE), nd => u(AT_HYDROGEN), nz => u(AT_IMPURITY))
            t = exp(w)
            call spitzer_conductivity(t, zeff, lam0, sigma)
            call heat_conduction(w, sigma, ne, nd, nz, length, stochastic, across, k(1), k(2))
            do i = 1, 5
                d = 0; d(i) = 1
                dz = z_w*d(1)
                call plasma_charge_jvp(nd, nz, z, d(2), d(3), dz, dne, dzeff)
                call coulomb_electron(ne*density_unit, t, lam0, dne*density_unit, t*d(1), dlam0)
                call spitzer_conductivity_jvp(t, zeff, lam0, t*d(1), dzeff, dlam0, dsigma)
                call heat_conduction_jvp(w, sigma, ne, nd, nz, length, stochastic, across, d(1), &
                    dsigma, dne, d(2), d(3), 0.0_dp, d(4), d(5), dk(1), dk(2))
                if (i <= 3) du_k(:, i) = dk
                if (i > 3) dpar_k(:, i - 3) = dk
            end do
        end associate
    end subroutine thermal_conduction

    pure subroutine momentum(plasma, lamc, ne, zeff, nz, z, x, q, lnn, lnn_q)
        !! q = ln p of the critical momentum p^4 = nu_s nu_D/x^2, x = E/E_c, lnn = ln(nu_s nu_D)
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: lamc, ne, zeff, nz, z, x
        real(dp), intent(out) :: q, lnn, lnn_q
        real(dp) :: ls, ld, s, d, step
        integer :: i
        lnn = log(1 + zeff); lnn_q = 0
        q = (lnn - 2*log(x))/4
        if (.not. plasma%partial_screening) return
        associate (a => plasma%screen, b => plasma%excite)
            do i = 1, 30
                call collision_logs(lamc, ne, zeff, nz, z, plasma%zn, a(1), a(2), a(3), b(1), &
                    b(2), b(3), q, ls, ld)
                call collision_logs_jvp(lamc, ne, zeff, nz, z, plasma%zn, a(1), a(2), a(3), b(1), &
                    b(2), b(3), q, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                    0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, s, d)
                lnn = ls + ld; lnn_q = s + d
                step = (lnn - 4*q - 2*log(x))/(4 - lnn_q)
                q = q + step
                if (abs(step) < 1.0e-13_dp) exit
            end do
        end associate
    end subroutine momentum

    pure subroutine sources(plasma, q, share, share_q, compton, compton_q)
        !! Tritium decays and Compton scatterings above the critical momentum, relative
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: q
        real(dp), intent(out) :: share, share_q, compton, compton_q
        real(dp) :: value, slope
        integer :: i
        share = 0; share_q = 0; compton = 0; compton_q = 0
        ! The decay electrons have at most 18.6 keV
        if (exp(2*q) < (1 + 18600/rest)**2 - 1) then
            call tritium_share(q, share)
            call tritium_share_jvp(q, 1.0_dp, share_q)
        end if
        do i = 1, nodes
            call compton_node(plasma%node(i), q, value)
            call compton_node_jvp(plasma%node(i), q, 0.0_dp, 1.0_dp, slope)
            compton = compton + plasma%weight(i)*value
            compton_q = compton_q + plasma%weight(i)*slope
        end do
    end subroutine sources

    pure subroutine runaway_threshold(plasma, u, free, effective)
        !! E_c of the free electrons and effective critical field [V/m]
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp), intent(out) :: free, effective
        real(dp) :: z, slope, ne, zeff, lam0, lamc, ratio
        call quench_composition(plasma, u, z, slope, ne, zeff, lam0, lamc)
        call field_unit(ne, lamc, free)
        ratio = 1
        associate (a => plasma%screen, b => plasma%excite)
            if (plasma%partial_screening) call critical_ratio(lamc, ne, zeff, u(AT_IMPURITY), z, &
                plasma%zn, a(1), a(2), a(3), b(1), b(2), b(3), u(AT_FIELD), ratio)
        end associate
        effective = u(AT_CRITICAL)*ratio*free
    end subroutine runaway_threshold

    pure real(dp) function critical_momentum(plasma, u) result(p)
        !! p/(m c) above which the electric field of u accelerates
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp) :: z, slope, ne, zeff, lam0, lamc, sigma, ec, lnn
        call quench_composition(plasma, u, z, slope, ne, zeff, lam0, lamc)
        call spitzer_conductivity(exp(u(AT_TEMPERATURE)), zeff, lam0, sigma)
        call field_unit(ne, lamc, ec)
        call momentum(plasma, lamc, ne, zeff, u(AT_IMPURITY), z, (u(AT_CURRENT) - u(AT_RUNAWAY)) &
            /(u(AT_CONDUCTIVITY)*sigma*ec), p, lnn, slope)
        p = exp(p)
    end function critical_momentum

    pure real(dp) function dreicer_fraction(plasma, u) result(fraction)
        !! Electric field over that of Dreicer, E_c m c^2/T with the thermal Coulomb logarithm
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp) :: z, slope, ne, zeff, lam0, lamc, unit, rate(RATES)
        call quench_composition(plasma, u, z, slope, ne, zeff, lam0, lamc)
        call field_unit(ne, lam0, unit)
        call local_rates(plasma, u, rate)
        fraction = rate(RATE_FIELD)*exp(u(AT_TEMPERATURE))/(unit*rest)
    end function dreicer_fraction

    pure real(dp) function runaway_folds(plasma, u, flux) result(folds)
        !! ln of the avalanche gain without bound electrons for a consumed flux over 2 pi R [V s/m],
        !! critical field neglected: Rosenbluth and Putvinski, Nucl. Fusion 37, 1355 (1997)
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS), flux
        real(dp) :: z, slope, ne, zeff, lam0, lamc
        call quench_composition(plasma, u, z, slope, ne, zeff, lam0, lamc)
        call avalanche_rate(flux, 0.0_dp, lamc, ne, 0.0_dp, log(1 + zeff), 0.0_dp, &
            folds)
    end function runaway_folds
end module milca_runaway_rates
