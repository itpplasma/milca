module milca_steady_plasma
    !! Density, temperatures and current of a plasma whose transport and equilibrium agree
    !! (docs/steady-plasma.md): the parts that nested_equilibrium computes on its last map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, neoclassical_conductivity, power_series
    use milca_beam_fusion, only: fast_plasma_t, fast_slowing_t, fast_slowing
    use milca_fusion_channels, only: channels, charged_product
    use milca_fast_ions, only: fast_ion_profiles_t
    use milca_flux_chart, only: flux_point_t, flux_field, flux_jacobian
    use milca_hot_pressure, only: hot_pressure_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_complete_lambda
    use milca_neutral_beam_leaves, only: beam_partition
    use milca_profile_case, only: profile_case_t, profile_case_build, profile_case_solve
    use milca_profile_geometry, only: profile_geometry_t, interpolate
    use milca_profile_transport, only: profile_input_t, profile_model_t, profile_state_t, &
        profile_observables, composition, composition_t, inputs, node_power, observables
    use milca_spline_fourier_flux, only: sf_flux
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_surfaces, only: sf_surface_count
    implicit none
    private
    public :: steady_profiles, steady_plasma_of, ohmic_parallel, monotone_slopes, steady_fast_t, &
        steady_pressure_t, steady_fast_source, alpha_pressure, pressure_split, surface_averages
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp
    real(dp), parameter :: mu0 = 4.0e-7_dp*pi
    integer, parameter :: passes = 50 !! of the density with fast ions of a given density

    type :: steady_fast_t
        !! What the equilibrium takes from fast ions. Profiles of ions from beams or waves on rho, and
        !! whether the alpha particles of the transport model join them. Ratio T_perp/T_par and field
        !! B_c [T] of the distribution (24c) of docs/spline-fourier-map.md that carries
        !! p_perp - p_par. With anisotropy = 1 the isotropic pressure (p_par + p_perp)/2 acts, which
        !! gives the same currents to first order in the variation of B on a surface.
        logical :: alphas = .true.
        real(dp) :: anisotropy = 1, critical_field = 0
        real(dp), allocatable :: rho(:), parallel(:), perpendicular(:) !! [Pa]
        !> Ions whose power and particles go into the transport, with the pressure in rho above and
        !! their charge there [e/m^3]
        type(fast_ion_profiles_t), allocatable :: source
        real(dp), allocatable :: charges(:)
    end type steady_fast_t

    type :: steady_pressure_t
        !! Pressure [Pa] on the knots of the plasma: values with slopes in s is isotropic and holds
        !! the thermal one, hot the rest. parallel, perpendicular: all fast ions
        real(dp), allocatable :: values(:), slopes(:), parallel(:), perpendicular(:)
        type(hot_pressure_t), allocatable :: hot !! profile in Pa
        real(dp) :: fast_energy = 0, alpha_energy = 0 !! [J]
        !> Largest part of p_perp - p_par outside of hot over the maximum of |p_perp - p_par|
        real(dp) :: missed = 0
    end type steady_pressure_t
contains
    subroutine steady_profiles(case, map, helicity, voltage, fast, plasma, pressure, value, &
            message)
        !! Steady state of the transport model on the surfaces of map. plasma: profiles up to the
        !! edge of the plasma, pressure on their knots, value: those of profile_observables.
        !! Between case%edge and the edge of the plasma the temperatures fall linearly in rho to
        !! boundary_te and boundary_ti. voltage: loop voltage along the torus [V], which heats
        !! the electrons between two surfaces with V dI.
        type(profile_case_t), intent(in) :: case
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: helicity
        real(dp), intent(in) :: voltage
        type(steady_fast_t), intent(in) :: fast
        type(bootstrap_plasma_t), intent(out) :: plasma
        type(steady_pressure_t), intent(out) :: pressure
        real(dp), intent(out) :: value(observables)
        character(:), allocatable, intent(out) :: message
        type(vmec_flux_t) :: eq
        type(profile_geometry_t) :: geometry
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: drift(2), force(2), change(observables, inputs)
        real(dp), allocatable :: fraction(:)
        integer :: pass
        ! Their pressure would be missing in the equilibrium
        message = 'the steady plasma calculates its fast ions and takes no table of them'
        if (case%fast_ions /= '') return
        call sf_flux(map, sf_surface_count(map), 1.0_dp, eq, anisotropic=.true.)
        call vmec_flux_complete_lambda(eq, drift, force)
        call profile_case_build(case, case%cells, geometry, input, message, eq, map%nfp, 1.0_dp)
        if (message /= '') return
        if (abs(voltage) > 0) call add_ohmic(eq, map%nfp, voltage, geometry, input, message)
        if (message /= '') return
        if (allocated(fast%source)) call add_source(fast%source, fast%rho, fast%charges, geometry, input)
        if (.not. input%solve_density) call check_thermal(case%model, input, message)
        if (message /= '') return
        do pass = 1, passes
            call profile_case_solve(case, geometry, input, state, message, eq, map%nfp, 1.0_dp)
            if (message /= '') return
            if (.not. (allocated(input%fast) .and. input%solve_density)) exit
            ! The solver holds the share of the fast ions in the density, the table their density
            fraction = input%fast%fraction
            input%fast%fraction = fraction*input%density/exp(state%u(3, :))
            input%density = exp(state%u(3, :))
            if (maxval(abs(input%fast%fraction - fraction)) < 1.0e-8_dp) exit
        end do
        if (pass > passes) message = 'density and fast ions find no common state'
        if (message == '') call check_thermal(case%model, input, message)
        if (message /= '') return
        call profile_observables(geometry, case%model, input, state, value, change)
        if (allocated(fast%source)) then
            plasma = steady_plasma_of(case, geometry, input, state%u, helicity, fast)
        else
            plasma = steady_plasma_of(case, geometry, input, state%u, helicity)
        end if
        associate (v => plasma%values, d => plasma%slopes, ions => plasma%ion_share)
            pressure%values = elementary*v(:, 1)*(v(:, 2) + ions*v(:, 3))
            pressure%slopes = elementary*(d(:, 1)*(v(:, 2) + ions*v(:, 3)) &
                + v(:, 1)*(d(:, 2) + ions*d(:, 3) + plasma%ion_slopes*v(:, 3)))
        end associate
        call add_fast(case%model, geometry, input, state, fast, eq, map%nfp, plasma%knots, pressure)
    end subroutine steady_profiles

    pure function steady_plasma_of(case, geometry, input, u, helicity, fast) result(plasma)
        !! Profiles for the bootstrap current from the logarithms u of T_e, T_i and n_e at the nodes,
        !! continued from case%edge to the edge of the plasma. fast: ions in input%fast, whose
        !! charge outside of the nodes thermal ions leave as well
        type(profile_case_t), intent(in) :: case
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: u(3, 0:geometry%n)
        integer, intent(in) :: helicity
        type(steady_fast_t), intent(in), optional :: fast
        type(bootstrap_plasma_t) :: plasma
        type(composition_t) :: fuel
        real(dp) :: main, pair, unused, x, inner, outer, charges
        integer :: n, m, k
        n = geometry%n; m = 0
        if (case%edge < 1) m = max(2, nint((1 - case%edge)*n/case%edge))
        allocate (plasma%knots(n + m + 1), plasma%values(n + m + 1, 3), &
            plasma%slopes(n + m + 1, 3))
        plasma%helicity = helicity
        ! Ash, the mixture of isotopes and tungsten count, as in the transport
        call composition(case%model, main, plasma%ions, pair, plasma%z, input, [(k, k=0, n)])
        allocate (plasma%ion_share(n + m + 1))
        do k = 0, n
            call composition(case%model, main, plasma%ion_share(k + 1), pair, input=input, nodes=[k], change=fuel)
        end do
        plasma%knots(:n + 1) = geometry%rho**2
        plasma%values(:n + 1, :) = exp(transpose(u([3, 1, 2], :)))
        call power_series(case%density, case%edge**2, inner, unused)
        do k = 1, m
            x = k/real(m, dp)
            associate (s => plasma%knots(n + 1 + k), at => plasma%values(n + 1 + k, :), &
                    last => plasma%values(n + 1, :))
                s = (case%edge + x*(1 - case%edge))**2
                call power_series(case%density, s, outer, unused)
                at(1) = last(1)
                if (inner > 0) at(1) = last(1)*outer/inner
                at(2:3) = (1 - x)*last(2:3) + x*[case%boundary_te, case%boundary_ti]
                plasma%ion_share(n + 1 + k) = plasma%ion_share(n + 1)
                if (.not. present(fast)) cycle
                charges = interpolate(fast%rho, fast%charges, sqrt(s))
                plasma%ion_share(n + 1 + k) = plasma%ion_share(n + 1) &
                    + (input%fast%charge*input%fast%fraction(n) - charges/at(1))/fuel%charge
            end associate
        end do
        do k = 1, 3
            plasma%slopes(:, k) = monotone_slopes(plasma%knots, plasma%values(:, k))
        end do
        plasma%ion_slopes = monotone_slopes(plasma%knots, plasma%ion_share)
    end function steady_plasma_of

    pure type(steady_fast_t) function steady_fast_source(source, alphas, anisotropy, field) &
            result(o)
        !! The ions of source: pressure at the middle of the shells, on a line to the edge
        type(fast_ion_profiles_t), intent(in) :: source
        logical, intent(in) :: alphas
        real(dp), intent(in) :: anisotropy, field
        integer :: n
        n = size(source%volume)
        o%alphas = alphas; o%anisotropy = anisotropy; o%critical_field = field
        o%rho = [(source%rho(0:n - 1) + source%rho(1:n))/2, source%rho(n)]
        o%parallel = [source%parallel, edge_value(source%parallel)]
        o%perpendicular = [source%perpendicular, edge_value(source%perpendicular)]
        o%charges = [source%charges, edge_value(source%charges)]
        o%source = source
    contains
        pure real(dp) function edge_value(p)
            real(dp), intent(in) :: p(:)
            edge_value = p(n)
            if (n > 1) edge_value = max(0.0_dp, 1.5_dp*p(n) - 0.5_dp*p(n - 1))
        end function edge_value
    end function steady_fast_source

    subroutine add_source(source, rho, charges, geometry, input)
        !! Power, particles and reactions of each shell on the nodes of the transport, their sum
        !! inside of its edge exact, and the fast ions themselves, whose charge thermal ions leave.
        !! That is linear in rho, because steps would be gradients of the thermal ions
        type(fast_ion_profiles_t), intent(in) :: source
        real(dp), intent(in) :: rho(:), charges(:)
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(inout) :: input
        real(dp) :: face(0:geometry%n + 1)
        integer :: k
        associate (n => geometry%n, h => geometry%edge/geometry%n)
            face = [0.0_dp, ((k - 0.5_dp)*h, k=1, n), geometry%edge]
            input%heat_e = input%heat_e + on_nodes(source%electrons)
            input%heat_i = input%heat_i + on_nodes(source%ions + source%thermal)
            input%particles = input%particles + on_nodes(source%particles)
            if (.not. any(source%charges > 0)) return
            allocate (input%fast)
            associate (f => input%fast)
                f%mass = source%mass; f%charge = source%charge
                allocate (f%fraction(0:n), f%pressure(0:n), f%reactions(channels, 0:n))
                f%fraction(:) = [(interpolate(rho, charges, geometry%rho(k)), k=0, n)] &
                    /(f%charge*input%density)
                f%pressure(:) = on_nodes((source%parallel + 2*source%perpendicular)/3)
                do k = 1, channels
                    f%reactions(k, :) = on_nodes(source%reactions(k, :))
                end do
            end associate
        end associate
    contains
        function on_nodes(density) result(y)
            real(dp), intent(in) :: density(:)
            real(dp) :: y(0:geometry%n)
            integer :: j
            do j = 0, geometry%n
                y(j) = (source%inside(density, face(j + 1)) - source%inside(density, face(j))) &
                    /geometry%volume(j)
            end do
        end function on_nodes
    end subroutine add_source

    subroutine check_thermal(model, input, message)
        !! Refuses more charge of fast ions than the electrons leave next to the impurities
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        character(:), allocatable, intent(inout) :: message
        real(dp) :: main, ions, pair
        integer :: k
        do k = 0, ubound(input%density, 1)
            call composition(model, main, ions, pair, input=input, nodes=[k])
            if (.not. main > 0) message = 'the fast ions leave no room for thermal ions'
        end do
    end subroutine check_thermal

    subroutine add_fast(model, geometry, input, state, fast, eq, nfp, knots, pressure)
        type(profile_model_t), intent(in) :: model
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        type(steady_fast_t), intent(in) :: fast
        type(vmec_flux_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: knots(:) !! s, the nodes of geometry first
        type(steady_pressure_t), intent(inout) :: pressure
        real(dp) :: alpha(size(knots)), mean(size(knots)), dv(size(knots)), unit(2, size(knots))
        integer :: k, n
        n = geometry%n
        allocate (pressure%parallel(size(knots)), pressure%perpendicular(size(knots)), &
            source=0.0_dp)
        alpha = 0
        if (fast%alphas) then
            alpha(:n + 1) = [(alpha_pressure(model, geometry, input, k, exp(state%u(:, k))), k=0, n)]
            ! Hardly any fusion outside of the transport region
            alpha(n + 2:) = alpha(n + 1)*(1 - sqrt(knots(n + 2:)))/max(1 - geometry%edge, 1.0e-30_dp)
        end if
        if (allocated(fast%rho)) then
            pressure%parallel = [(interpolate(fast%rho, fast%parallel, sqrt(knots(k))), &
                k=1, size(knots))]
            pressure%perpendicular = [(interpolate(fast%rho, fast%perpendicular, &
                sqrt(knots(k))), k=1, size(knots))]
        end if
        call surface_averages(eq, nfp, fast, knots, dv, unit)
        mean = (pressure%parallel + pressure%perpendicular)/2
        pressure%fast_energy = integral(knots, (pressure%parallel/2 + pressure%perpendicular &
            + 1.5_dp*alpha)*dv)
        pressure%alpha_energy = 1.5_dp*integral(knots, alpha*dv)
        if (abs(fast%anisotropy - 1) > 0 .and. allocated(fast%rho)) then
            call pressure_split(knots, pressure%parallel, pressure%perpendicular, unit, fast, &
                pressure%hot, mean, pressure%missed)
        end if
        pressure%parallel = pressure%parallel + alpha
        pressure%perpendicular = pressure%perpendicular + alpha
        pressure%values = pressure%values + mean + alpha
        pressure%slopes = pressure%slopes + monotone_slopes(knots, mean + alpha)
    end subroutine add_fast

    pure real(dp) function alpha_pressure(model, geometry, input, k, state) result(p)
        !! Pressure [Pa] at node k of alpha particles and other charged products of fusion that slow
        !! down on their surface: of each 2/3 of the energy density P_e tau/2, P_e its power into the
        !! electrons, tau/2 the time in which these take the energy. state: T_e, T_i [eV], n_e [m^-3]
        type(profile_model_t), intent(in) :: model
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: k
        real(dp), intent(in) :: state(3)
        real(dp), parameter :: zero(inputs) = 0
        type(composition_t) :: fuel
        type(fast_slowing_t) :: slow
        real(dp) :: power(2), slope(2), fusion, dark, unused(2), main, ions, pair, share, rest, &
            rate(channels), birth
        integer :: i
        call node_power(geometry, model, input, k, state, [0.0_dp, 0.0_dp, 0.0_dp], zero, power, &
            slope, fusion, unused(1), dark, unused(2), rate)
        call composition(model, main, ions, pair, input=input, nodes=[k], change=fuel)
        p = 0
        do i = 1, size(charged_product)
            associate (f => charged_product(i))
                if (.not. rate(f%channel) > 0) cycle
                birth = 1.0e3_dp*f%energy ! [eV]
                slow = fast_slowing(f%mass, f%charge, f%energy, 0.0_dp, fast_plasma_t( &
                    te=state(1)/1000, ti=state(2)/1000, n=state(3), charge=fuel%charge, &
                    mass=fuel%mass, pair=pair), fast_plasma_t())
                call beam_partition(sqrt(f%energy/slow%critical), share, rest)
                p = p + rate(f%channel)*birth*elementary*model%alpha_confined*(1 - share)*slow%time/3
            end associate
        end do
    end function alpha_pressure

    subroutine surface_averages(eq, nfp, fast, s, dv, unit)
        !! dV/ds [m^3] and the averages of h and p_perp for the profile 1 in (24c)
        type(vmec_flux_t), intent(in) :: eq !! in T
        integer, intent(in) :: nfp
        type(steady_fast_t), intent(in) :: fast
        real(dp), intent(in) :: s(:)
        real(dp), intent(out) :: dv(:), unit(:, :)
        integer, parameter :: nt = 48, nz = 48
        type(hot_pressure_t) :: one
        type(flux_point_t) :: p
        real(dp) :: rho, jac, e, h, he, hee, total
        integer :: k, i, j
        one%profile = [1.0_dp]; one%anisotropy = fast%anisotropy
        one%critical_field = merge(fast%critical_field, 1.0_dp, fast%critical_field > 0)
        !$omp parallel do default(shared) private(p, rho, jac, e, h, he, hee, total, i, j)
        do k = 1, size(s)
            rho = max(sqrt(s(k)), 1.0e-3_dp); total = 0; unit(:, k) = 0
            do j = 1, nz
                do i = 1, nt
                    call eq%evaluate(rho, 2*pi*i/nt, 2*pi*j/(nz*nfp), p)
                    jac = abs(flux_jacobian(p))
                    e = sum(flux_field(p)**2)/2
                    call one%parallel(1.0_dp, e, 1.0_dp, h, he, hee)
                    total = total + jac
                    unit(:, k) = unit(:, k) + jac*[h, h - 2*e*he]
                end do
            end do
            unit(:, k) = unit(:, k)/total
            dv(k) = total*(2*pi)**2/(nt*nz)/(2*rho)
        end do
        !$omp end parallel do
    end subroutine surface_averages

    subroutine pressure_split(s, parallel, perpendicular, unit, fast, hot, rest, missed)
        !! Two pressures with given averages p_par and p_perp on every surface: hot carries
        !! p_perp - p_par as a polynomial in s that vanishes at s = 1, rest is isotropic and keeps
        !! the mean (p_par + 2 p_perp)/3. unit: averages of h and p_perp of hot for the profile 1
        real(dp), intent(in) :: s(:), parallel(:), perpendicular(:), unit(:, :)
        type(steady_fast_t), intent(in) :: fast
        type(hot_pressure_t), allocatable, intent(out) :: hot
        real(dp), intent(out) :: rest(:), missed
        integer, parameter :: degree = 10
        interface
            subroutine dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
                import :: dp
                character, intent(in) :: trans
                integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
                real(dp), intent(inout) :: a(lda, *), b(ldb, *), work(*)
                integer, intent(out) :: info
            end subroutine dgels
        end interface
        real(dp) :: t(0:degree), a(size(s), degree), b(max(size(s), degree), 1), work(64*degree), &
            difference(size(s)), held(size(s)), c(0:degree, 0:degree), coefficient(0:degree)
        integer :: k, j, status
        difference = perpendicular - parallel
        ! Chebyshev polynomials in 2 s - 1 minus their value 1 at s = 1
        do k = 1, size(s)
            t(0) = 1; t(1) = 2*s(k) - 1
            do j = 2, degree
                t(j) = 2*t(1)*t(j - 1) - t(j - 2)
            end do
            a(k, :) = (t(1:) - 1)*(unit(2, k) - unit(1, k))
        end do
        b = 0; b(:size(s), 1) = difference
        call dgels('N', size(s), degree, 1, a, size(s), b, size(b), work, size(work), status)
        if (status /= 0) error stop 'pressure_split'
        c = 0; c(0, 0) = 1; c(0, 1) = -1; c(1, 1) = 2
        do j = 2, degree
            c(:, j) = -2*c(:, j - 1) - c(:, j - 2)
            c(1:, j) = c(1:, j) + 4*c(:degree - 1, j - 1)
        end do
        coefficient = matmul(c(:, 1:), b(:degree, 1)); coefficient(0) = coefficient(0) - sum(b(:degree, 1))
        allocate (hot)
        hot%profile = coefficient(:) ! a section starts at 1
        hot%anisotropy = fast%anisotropy
        hot%critical_field = fast%critical_field
        held = [(hot%at(s(k)), k=1, size(s))]
        rest = (parallel + 2*perpendicular)/3 - held*(unit(1, :) + 2*unit(2, :))/3
        missed = maxval(abs(difference - held*(unit(2, :) - unit(1, :)))) &
            /max(maxval(abs(difference)), tiny(1.0_dp))
    end subroutine pressure_split

    pure real(dp) function integral(x, y)
        real(dp), intent(in) :: x(:), y(:)
        integer :: n
        n = size(x)
        integral = sum((x(2:) - x(:n - 1))*(y(2:) + y(:n - 1)))/2
    end function integral

    subroutine add_ohmic(eq, nfp, voltage, geometry, input, message)
        type(vmec_flux_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: voltage
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(inout) :: input
        character(:), allocatable, intent(inout) :: message
        integer, parameter :: angles = 48
        type(bootstrap_surface_t), allocatable :: face(:)
        real(dp) :: current(0:geometry%n + 1)
        integer :: k, status
        associate (n => geometry%n, h => geometry%edge/geometry%n)
            call bootstrap_chart_surfaces(eq, nfp, 1.0_dp, [((k - 0.5_dp)*h, k=1, n), &
                geometry%edge], angles, angles, face, status)
            if (status /= 0) message = 'current through the flux surfaces'
            if (status /= 0) return
            current = [0.0_dp, abs(face%i)*2*pi/mu0]
            input%heat_e = input%heat_e + abs(voltage)*(current(1:) - current(:n))/geometry%volume
        end associate
    end subroutine add_ohmic

    elemental real(dp) function ohmic_parallel(surface, plasma, nfp) result(jb)
        !! <j . B> [T A/m^2] of a loop voltage of 1 V along the torus, positive where it raises the
        !! enclosed current: sigma <E . B> with <B . grad phi> = <tau B^2>/(G + iota I), G and I
        !! of tau B
        type(bootstrap_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp
        jb = neoclassical_conductivity(surface, plasma, nfp)/(2*pi)*surface%weighted &
            /abs(surface%g + surface%iota*surface%i)
    end function ohmic_parallel

    pure function monotone_slopes(x, y) result(slope)
        !! Slopes at the knots of the cubics that rise and fall with the data: the harmonic mean of
        !! Fritsch and Butland, SIAM J. Sci. Stat. Comput. 5, 300 (1984), at the ends the parabola
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: slope(size(x)), h(size(x) - 1), d(size(x) - 1), a
        integer :: k, n
        n = size(x)
        h = x(2:) - x(:n - 1); d = (y(2:) - y(:n - 1))/h
        slope = 0
        do k = 2, n - 1
            if (d(k - 1)*d(k) <= 0) cycle
            a = (h(k - 1) + 2*h(k))/(3*(h(k - 1) + h(k)))
            slope(k) = d(k - 1)*d(k)/(a*d(k) + (1 - a)*d(k - 1))
        end do
        slope(1) = end_slope(h(1), h(2), d(1), d(2))
        slope(n) = end_slope(h(n - 1), h(n - 2), d(n - 1), d(n - 2))
    contains
        pure real(dp) function end_slope(near, next, first, second) result(value)
            real(dp), intent(in) :: near, next, first, second
            value = ((2*near + next)*first - near*second)/(near + next)
            if (value*first <= 0) value = 0
            if (abs(value) > 3*abs(first)) value = 3*first
        end function end_slope
    end function monotone_slopes
end module milca_steady_plasma
