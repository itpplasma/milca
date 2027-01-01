program test_fast_pressure
    ! Pressure of fast ions in the steady plasma (docs/steady-plasma.md).
    ! alphas: the pressure against the integral of m v^2/3 over the distribution
    !   S tau/(4 pi (v^3 + v_c^3)) of slowing-down alpha particles, tau and v_c from the formulary.
    ! split: on the surfaces of a solved stellarator the averages of both pressures of the
    !   equilibrium are the given ones.
    ! current: a tokamak and a stellarator with T_perp = 3 T_par, prescribed <j . B> and terms in tau of
    !   8 %. j is the curl of B by differences of the solved map. In the tokamak the deviation falls
    !   from 1e-3 with 10 elements to 4e-4 with 20. The stellarator has 10 and no symmetry of |B|, for
    !   which (5) is an estimate.
    ! shift: displacement of the axis of a circular tokamak by a species with T_perp/T_par = 0.5 or 2
    !   and by the isotropic pressure (p_par + p_perp)/2. Their difference vanishes with a/R_0, while the
    !   mean pressure (p_par + 2 p_perp)/3 misses the displacement by a tenth in every torus.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_surface_t, bootstrap_surfaces, bootstrap_enclosed
    use milca_hot_pressure, only: hot_pressure_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_complete_lambda
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_transport, only: profile_input_t, profile_model_t, node_power, inputs
    use milca_spline_fourier_flux, only: sf_flux
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_solve, sf_map_report_t, &
        sf_map_point
    use milca_steady_plasma, only: steady_fast_t, alpha_pressure, pressure_split, surface_averages
    use milca_toroidal_profile, only: toroidal_profile_t, hermite_profile_evaluate
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    character(16) :: mode
    call get_command_argument(1, mode)
    select case (mode)
    case ('alphas')
        call alphas()
    case ('split')
        call split()
    case ('current')
        call current(0.0_dp, 20, 1.0e-3_dp)
        call current(0.1_dp, 10, 5.0e-3_dp)
    case ('shift')
        call shift()
    case default
        error stop 'usage: test_fast_pressure alphas|split|current|shift'
    end select
contains
    subroutine alphas()
        real(dp), parameter :: e = 1.602176634e-19_dp, u = 1.66053906892e-27_dp, &
            state(3, 3) = reshape([5.0e3_dp, 5.0e3_dp, 5.0e19_dp, 1.5e4_dp, 1.3e4_dp, 1.0e20_dp, &
            3.0e4_dp, 2.8e4_dp, 1.0e20_dp], [3, 3])
        type(profile_geometry_t) :: geometry
        type(profile_input_t) :: input
        type(profile_model_t) :: model
        real(dp) :: found, expected, te, ti, n, rate, tau, v0, critical, debye, vr, mass, lni, lne, v, &
            integral
        integer :: k, i
        integer, parameter :: nodes = 4000
        call geometry_ellipse(6.0_dp, 2.0_dp, 1.0_dp, 5.0_dp, [0.5_dp], 8, 1.0_dp, geometry)
        allocate (input%loss(0:8), input%heat_e(0:8), input%heat_i(0:8), source=0.0_dp)
        model%fuel = 1; model%mass = 2.5_dp
        v0 = sqrt(2*3.52e6_dp*e/(4.0015_dp*u))
        do k = 1, 3
            te = state(1, k); ti = state(2, k); n = state(3, k)
            found = alpha_pressure(model, geometry, input, 2, state(:, k))
            ! Spitzer's time of an alpha particle on electrons, 6.27e8 A T^1.5/(Z^2 n L) in cm^-3 and eV
            lne = 31.3_dp - log(sqrt(n)/te)
            tau = 6.27e8_dp*4.0015_dp*te**1.5_dp/(4*n*1.0e-6_dp*lne)
            ! Logarithm with the quantum distance hbar/(2 m v)
            mass = 4.0015_dp*2.5_dp/6.5015_dp*u; vr = v0
            debye = 7.434e3_dp*sqrt(te/n)
            lni = log(debye*2*mass*vr/1.054571817e-34_dp)
            critical = (0.75_dp*sqrt(pi)*9.1093837e-31_dp/u*(1/2.0141_dp + 1/3.0160_dp)/2*lni/lne) &
                **(1.0_dp/3)*sqrt(2*te*e/9.1093837e-31_dp)
            rate = n**2/4*bosch_hale(ti/1.0e3_dp)
            integral = 0
            do i = 1, nodes
                v = v0*(i - 0.5_dp)/nodes
                integral = integral + v**4/(v**3 + critical**3)*v0/nodes
            end do
            expected = rate*tau*4.0015_dp*u/3*integral
            print '(a,3es11.3,a,2es14.6)', 'alphas: T_e, T_i, n', state(:, k), ', pressure', found, &
                expected
            ! 6.27 is rounded by up to 8e-4
            if (abs(found/expected - 1) > 1.0e-3_dp) error stop 'pressure of the alpha particles'
        end do
        call mixture(geometry, input)
    end subroutine alphas

    subroutine mixture(geometry, input)
        ! Equal parts of D and He-3: every charged product slows down from its own energy
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(in) :: input
        real(dp), parameter :: e = 1.602176634e-19_dp, u = 1.66053906892e-27_dp, &
            me = 9.1093837e-31_dp, hbar = 1.054571817e-34_dp, state(3) = [6.0e4_dp, 6.0e4_dp, 1.0e20_dp]
        ! Energy [MeV], mass [u] and charge of He4 and p of D-He3, He3 of D-D n, T and p of D-D p
        real(dp), parameter :: energy(5) = [3.712_dp, 14.641_dp, 0.82_dp, 1.011_dp, 3.022_dp], &
            mass(5) = [4.0015_dp, 1.00728_dp, 3.0149_dp, 3.0155_dp, 1.00728_dp], &
            charge(5) = [2.0_dp, 1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]
        integer, parameter :: channel(5) = [4, 4, 2, 3, 3], nodes = 4000
        type(profile_model_t) :: model
        real(dp) :: rate(4), unused(2), none(2), fusion, dark, rest(2), found, expected, lne, lni, tau, &
            v0, reduced, critical, integral, v, part(5)
        integer :: i, k
        model%amount = [0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp]
        found = alpha_pressure(model, geometry, input, 2, state)
        call node_power(geometry, model, input, 2, state, [0.0_dp, 0.0_dp, 0.0_dp], &
            spread(0.0_dp, 1, inputs), unused, none, fusion, rest(1), dark, rest(2), rate)
        associate (te => state(1), n => state(3))
            lne = 31.3_dp - log(sqrt(n)/te)
            do k = 1, 5
                tau = 6.27e8_dp*mass(k)*te**1.5_dp/(charge(k)**2*n*1.0e-6_dp*lne)
                v0 = sqrt(2*energy(k)*1.0e6_dp*e/(mass(k)*u))
                ! Mean charge 1.5 and mass of the fuel
                reduced = mass(k)*2.51505_dp/(mass(k) + 2.51505_dp)*u
                lni = log(7.434e3_dp*sqrt(te/n)/max(hbar/(2*reduced*v0), &
                    1.5_dp*charge(k)*e**2*8.9875517923e9_dp/(reduced*v0**2)))
                ! Sum of n_i Z_i^2/(n_e A_i) with two fuel ions for three electrons
                critical = (0.75_dp*sqrt(pi)*me/u*(1/2.0141_dp + 4/3.0160_dp)/3*lni/lne) &
                    **(1.0_dp/3)*sqrt(2*te*e/me)
                integral = 0
                do i = 1, nodes
                    v = v0*(i - 0.5_dp)/nodes
                    integral = integral + v**4/(v**3 + critical**3)*v0/nodes
                end do
                part(k) = rate(channel(k))*tau*mass(k)*u/3*integral
            end do
        end associate
        expected = sum(part)
        print '(a,2es14.6,a,5f7.3)', 'products of D and He-3: pressure', found, expected, ', shares', &
            part/expected
        if (abs(found/expected - 1) > 1.0e-3_dp) error stop 'pressure of the charged products'
    end subroutine mixture

    real(dp) function bosch_hale(t) result(rate)
        ! D-T reactivity [m^3/s] of Nucl. Fusion 32, 611 (1992), table VII, t in keV
        real(dp), intent(in) :: t
        real(dp), parameter :: c(7) = [1.17302e-9_dp, 1.51361e-2_dp, 7.51886e-2_dp, 4.60643e-3_dp, &
            1.35e-2_dp, -1.0675e-4_dp, 1.366e-5_dp]
        real(dp) :: theta, xi
        theta = t/(1 - t*(c(2) + t*(c(4) + t*c(6)))/(1 + t*(c(3) + t*(c(5) + t*c(7)))))
        xi = (34.3827_dp**2/(4*theta))**(1.0_dp/3)
        rate = c(1)*theta*sqrt(xi/(1124656.0_dp*t**3))*exp(-3*xi)*1.0e-6_dp
    end function bosch_hale

    subroutine solve(map, ellipse, elements, species, target)
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: ellipse
        integer, intent(in) :: elements
        type(hot_pressure_t), intent(in) :: species
        real(dp), intent(in), optional :: target(:) !! enclosed current [A] at the radial points
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t), save :: report
        real(dp), save :: scale
        real(dp) :: boundary(4, -1:1, 0:1), axis(0:3, 2)
        integer :: status
        if (.not. allocated(map%y)) then
            scale = -1
            call sf_map_init(map, 2, 8, merge(3, 1, ellipse > 0), elements, 4, 0, 0, 0, status, &
                harmonic=.true.)
            if (status /= 0) error stop 'init'
            profile%iota = [0.447_dp, 0.012_dp]; profile%pressure = [0.01_dp, -0.01_dp]
            boundary = 0
            boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
            boundary(1, 1, 1) = ellipse; boundary(4, 1, 1) = -ellipse
            call sf_map_set_boundary(map, boundary, 1, status)
            if (status /= 0) error stop 'boundary'
            call sf_map_set_profiles(map, profile, 3.0_dp, species)
            call sf_map_centroid_axis(map, axis(:map%ntor, 1), axis(:map%ntor, 2))
            call sf_map_initial(map, axis(:map%ntor, 1), axis(:map%ntor, 2), status)
            if (status /= 0) error stop 'start'
        end if
        if (present(target)) map%current_target = target
        if (scale < 0) then
            call sf_map_solve(map, 1.0e-11_dp, 100, report, status)
        else
            call sf_map_solve(map, 1.0e-11_dp, 100, report, status, gradient_scale=scale)
        end if
        if (status /= 0) print '(a,2i4,2es10.2)', 'solve', status, report%iterations, report%gradient, scale
        if (status /= 0) error stop 'equilibrium'
        if (scale < 0) scale = report%initial_gradient
    end subroutine solve

    subroutine split()
        type(sf_map_t) :: map
        type(vmec_flux_t) :: eq
        type(steady_fast_t) :: fast
        type(hot_pressure_t) :: start
        type(hot_pressure_t), allocatable :: hot
        integer, parameter :: n = 41
        real(dp) :: s(n), parallel(n), perpendicular(n), rest(n), dv(n), unit(2, n), missed, found(2), &
            drift(2), force(2), x(3), b(3), jac, h, he, hee, e, total
        integer :: k, i, j, status
        start%profile = [0.02_dp, -0.02_dp]; start%anisotropy = 3; start%critical_field = 0.95_dp
        call solve(map, 0.1_dp, 8, start)
        call sf_flux(map, 101, 1.0_dp, eq, anisotropic=.true.)
        call vmec_flux_complete_lambda(eq, drift, force)
        s = [((k/(n - 1.0_dp))**2, k=0, n - 1)]
        ! Perpendicular injection: more pressure across the field inside, less outside
        perpendicular = 0.03_dp*(1 - s)**2*exp(-s); parallel = 0.01_dp*(1 - s)*(1 + s)
        fast%anisotropy = 4; fast%critical_field = 0.5_dp
        call surface_averages(eq, map%nfp, fast, s, dv, unit)
        call pressure_split(s, parallel, perpendicular, unit, fast, hot, rest, missed)
        print '(a,es10.2)', 'split: part of the difference outside of the species', missed
        if (missed > 1.0e-4_dp) error stop 'fit of the anisotropic part'
        do k = 11, 31, 10
            found = 0; total = 0
            do j = 1, 40
                do i = 1, 40
                    call sf_map_point(map, sqrt(s(k)), 2*pi*i/40, pi*j/40, x, b, jac, status)
                    e = sum(b**2)/2
                    call hot%parallel(hot%at(s(k)), e, 1.0_dp, h, he, hee)
                    found = found + abs(jac)*[h, h - 2*e*he]; total = total + abs(jac)
                end do
            end do
            found = found/total + rest(k)
            print '(a,f7.4,4es13.5)', 'split: s, both pressures found and given', s(k), found, &
                parallel(k), perpendicular(k)
            if (maxval(abs(found - [parallel(k), perpendicular(k)])) > 1.0e-4_dp*(parallel(k) + perpendicular(k))) &
                error stop 'averages of the pressures'
        end do
    end subroutine split

    subroutine current(ellipse, elements, tolerance)
        real(dp), intent(in) :: ellipse, tolerance
        integer, intent(in) :: elements
        type(sf_map_t) :: map
        type(hot_pressure_t) :: species
        type(bootstrap_surface_t), allocatable :: surfaces(:)
        real(dp), allocatable :: knots(:), values(:), slopes(:), before(:), target(:), one(:), two(:)
        real(dp) :: found, unused, change, worst, plain, given, rho
        integer :: step, k
        species%profile = [0.02_dp, -0.02_dp]; species%anisotropy = 3; species%critical_field = 0.8_dp
        call solve(map, ellipse, elements, species)
        allocate (before(map%nrad), target(map%nrad))
        before = 0
        do step = 1, 30
            call bootstrap_surfaces(map, surfaces, k)
            call bootstrap_enclosed(map, surfaces, parallel_current(surfaces%s), knots, values, slopes)
            do k = 1, map%nrad
                call hermite_profile_evaluate(knots, values, slopes, map%rho(k)**2, target(k), unused)
            end do
            change = maxval(abs(target - before))/maxval(abs(target))
            before = target
            if (change < 1.0e-8_dp) exit
            call solve(map, ellipse, elements, species, target)
        end do
        if (change > 1.0e-8_dp) error stop 'the current did not settle'
        ! Currents that are given in two parts contain that of the anisotropy once
        call bootstrap_enclosed(map, surfaces, 0.7_dp*parallel_current(surfaces%s), knots, one, slopes)
        call bootstrap_enclosed(map, surfaces, 0.3_dp*parallel_current(surfaces%s), knots, two, slopes, &
            part=.true.)
        if (maxval(abs(one + two - values)) > 1.0e-12_dp*maxval(abs(values))) error stop 'two parts of the current'
        worst = 0; plain = 0
        do k = 1, 13
            rho = 0.02_dp + 0.05_dp*k
            found = curl_average(map, rho)
            given = parallel_current(rho**2)
            worst = max(worst, abs(abs(found)/given - 1))
            if (mod(k, 4) == 1) print '(a,f5.2,2es14.6)', 'current: rho, <j . B> found and given', rho, &
                found, given
        end do
        plain = maxval(abs(surfaces%weighted/surfaces%divided - 1))
        print '(a,3es10.2)', 'current: largest deviation, size of the terms in tau', worst, plain
        if (worst > tolerance) error stop 'parallel current'
        if (plain < 10*tolerance) error stop 'the case does not see tau'
    end subroutine current

    subroutine shift()
        integer, parameter :: torus(3) = [5, 10, 20]
        real(dp), parameter :: ratio(2) = [0.5_dp, 2.0_dp]
        real(dp) :: none, full, half, mean, error(3), other(3), p
        integer :: i, j
        do j = 1, 2
            do i = 1, 3
                ! Poloidal beta of order one at every aspect ratio
                p = 0.5_dp*(0.6_dp/torus(i))**2
                none = axis(torus(i), 0.0_dp, 0.0_dp, 1.0_dp)
                ! h = 2 p/(1 + t), p_perp = t h at B = B_c
                full = axis(torus(i), 0.0_dp, 2*p/(1 + ratio(j)), ratio(j)) - none
                half = axis(torus(i), p, 0.0_dp, 1.0_dp) - none
                mean = axis(torus(i), 2*p*(1 + 2*ratio(j))/(3*(1 + ratio(j))), 0.0_dp, 1.0_dp) - none
                error(i) = half/full - 1; other(i) = mean/full - 1
                print '(a,f5.1,i4,es12.4,2es11.2)', 'shift: T_perp/T_par, R_0/a, displacement,' &
                    //' errors of both isotropic pressures', ratio(j), torus(i), full, error(i), other(i)
            end do
            ! Extrapolated in a/R_0, whose square is left
            if (abs(2*error(3) - error(2)) > 4.0e-3_dp .or. abs(error(2)/error(1)) > 0.55_dp .or. &
                abs(error(3)/error(2)) > 0.55_dp) error stop 'isotropic limit of the displacement'
            if (abs(other(3)) < 0.05_dp) error stop 'the case does not see the anisotropy'
        end do
    end subroutine shift

    real(dp) function axis(major, pressure, hot, ratio) result(r)
        ! R [m] of the magnetic axis, minor radius 1 m, 1 T on the axis
        integer, intent(in) :: major
        real(dp), intent(in) :: pressure, hot, ratio
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        type(hot_pressure_t) :: species
        type(sf_map_report_t) :: report
        real(dp) :: boundary(4, -1:1, 0:1), start(0:1, 2), x(3), b(3), jac
        integer :: status
        call sf_map_init(map, 1, 6, 1, 6, 5, 0, 0, 0, status, harmonic=.true.)
        profile%iota = [0.6_dp, -0.2_dp]; profile%pressure = pressure*[1, -1]
        boundary = 0
        boundary(1, 0, 0) = major; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 1, status)
        if (hot > 0) then
            species%profile = hot*[1, -1]; species%anisotropy = ratio; species%critical_field = 1
            call sf_map_set_profiles(map, profile, pi, species)
        else
            call sf_map_set_profiles(map, profile, pi)
        end if
        call sf_map_centroid_axis(map, start(:, 1), start(:, 2))
        call sf_map_initial(map, start(:, 1), start(:, 2), status)
        call sf_map_solve(map, 1.0e-10_dp, 100, report, status)
        if (status /= 0) error stop 'equilibrium'
        call sf_map_point(map, 0.0_dp, 0.0_dp, 0.0_dp, x, b, jac, status)
        r = x(1)
    end function axis

    elemental real(dp) function parallel_current(s) result(jb)
        real(dp), intent(in) :: s
        jb = 3.0e5_dp*(1 - s)*(1 + 0.5_dp*s)
    end function parallel_current

    real(dp) function curl_average(map, rho) result(average)
        ! <B . curl B>/mu0 [T A/m^2]
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho
        real(dp), parameter :: h = 2.0e-3_dp, weight(-2:2) = [1, -8, 0, 8, -1]/12.0_dp
        real(dp) :: u(3), at(3), covariant(3), slope(3, 3), jac, total
        integer :: i, j, axis, step, nt, nz
        nt = 64; nz = 32
        if (map%ntor < 2) nz = 1
        average = 0; total = 0
        do j = 1, nz
            do i = 1, nt
                u = [rho, 2*pi*i/nt, pi*j/nz]
                slope = 0
                do axis = 1, 3
                    do step = -2, 2
                        at = u; at(axis) = at(axis) + step*h
                        call components(map, at, covariant, jac)
                        slope(:, axis) = slope(:, axis) + weight(step)*covariant/h
                    end do
                end do
                call components(map, u, covariant, jac)
                average = average + covariant(1)*(slope(3, 2) - slope(2, 3)) &
                    + covariant(2)*(slope(1, 3) - slope(3, 1)) + covariant(3)*(slope(2, 1) - slope(1, 2))
                total = total + jac
            end do
        end do
        average = average/total/mu0
    end function curl_average

    subroutine components(map, u, covariant, jac)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: u(3)
        real(dp), intent(out) :: covariant(3), jac
        real(dp) :: x(3), b(3), v(10)
        integer :: status
        call sf_map_point(map, u(1), u(2), u(3), x, b, jac, status, v)
        if (status /= 0) error stop 'point'
        covariant = [b(1)*v(2) + b(3)*v(6), b(1)*v(3) + b(3)*v(7), b(1)*v(4) + b(2)*v(1) + b(3)*v(8)]
    end subroutine components
end program test_fast_pressure
