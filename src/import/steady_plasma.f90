module milca_steady_plasma
    !! Density, temperatures and current of a plasma whose transport and equilibrium agree
    !! (docs/steady-plasma.md): the parts that nested_equilibrium computes on its last map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, neoclassical_conductivity, power_series
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_complete_lambda
    use milca_profile_case, only: profile_case_t, profile_case_build, profile_case_solve
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_input_t, profile_state_t, profile_observables, &
        composition, inputs, observables
    use milca_spline_fourier_flux, only: sf_flux
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_surfaces, only: sf_surface_count
    implicit none
    private
    public :: steady_profiles, ohmic_parallel, monotone_slopes
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp
    real(dp), parameter :: mu0 = 4.0e-7_dp*pi
contains
    subroutine steady_profiles(case, map, helicity, voltage, plasma, pressure, slopes, &
            value, message)
        !! Steady state of the transport model on the surfaces of map. plasma: profiles up to the
        !! edge of the plasma, pressure [Pa] and its slopes in s on their knots, value: those of
        !! profile_observables. Between case%edge and the edge of the plasma the temperatures fall
        !! linearly in rho to boundary_te and boundary_ti. voltage: loop voltage along the
        !! torus [V], which heats the electrons between two surfaces with V dI.
        type(profile_case_t), intent(in) :: case
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: helicity
        real(dp), intent(in) :: voltage
        type(bootstrap_plasma_t), intent(out) :: plasma
        real(dp), allocatable, intent(out) :: pressure(:), slopes(:)
        real(dp), intent(out) :: value(observables)
        character(:), allocatable, intent(out) :: message
        type(vmec_flux_t) :: eq
        type(profile_geometry_t) :: geometry
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: drift(2), force(2), main, pair, change(observables, inputs), unused, x
        integer :: n, m, k
        call sf_flux(map, sf_surface_count(map), 1.0_dp, eq)
        call vmec_flux_complete_lambda(eq, drift, force)
        call profile_case_build(case, case%cells, geometry, input, message, eq, map%nfp, 1.0_dp)
        if (message /= '') return
        if (abs(voltage) > 0) call add_ohmic(eq, map%nfp, voltage, geometry, input, message)
        if (message /= '') return
        call profile_case_solve(case, geometry, input, state, message, eq, map%nfp, 1.0_dp)
        if (message /= '') return
        call profile_observables(geometry, case%model, input, state, value, change)
        n = case%cells; m = 0
        if (case%edge < 1) m = max(2, nint((1 - case%edge)*n/case%edge))
        allocate (plasma%knots(n + m + 1), plasma%values(n + m + 1, 3), &
            plasma%slopes(n + m + 1, 3))
        plasma%helicity = helicity
        plasma%z = max(case%model%zeff, case%model%charge)
        call composition(case%model, main, plasma%ions, pair)
        plasma%knots(:n + 1) = geometry%rho**2
        plasma%values(:n + 1, :) = exp(transpose(state%u([3, 1, 2], :)))
        do k = 1, m
            x = k/real(m, dp)
            associate (s => plasma%knots(n + 1 + k), at => plasma%values(n + 1 + k, :))
                s = (case%edge + x*(1 - case%edge))**2
                call power_series(case%density, s, at(1), unused)
                at(2:3) = (1 - x)*[case%edge_te, case%edge_ti] &
                    + x*[case%boundary_te, case%boundary_ti]
            end associate
        end do
        do k = 1, 3
            plasma%slopes(:, k) = monotone_slopes(plasma%knots, plasma%values(:, k))
        end do
        associate (v => plasma%values, d => plasma%slopes, ions => plasma%ions)
            pressure = elementary*v(:, 1)*(v(:, 2) + ions*v(:, 3))
            slopes = elementary*(d(:, 1)*(v(:, 2) + ions*v(:, 3)) &
                + v(:, 1)*(d(:, 2) + ions*d(:, 3)))
        end associate
    end subroutine steady_profiles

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
        !! enclosed current: sigma <E . B> with <B . grad phi> = <B^2>/(G + iota I)
        type(bootstrap_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp
        jb = neoclassical_conductivity(surface, plasma, nfp)/(2*pi)*surface%b2 &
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
