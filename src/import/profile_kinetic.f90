module milca_profile_kinetic
    !! Steady temperatures and density with the collisional fluxes of the local drift-kinetic equation
    !! (docs/profile-transport.md, "Drift-kinetic heat flux"). The closed laws of
    !! milca_profile_transport carry the flux between the outer iterations.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_bootstrap_current, only: bootstrap_plasma_t
    use milca_neoclassical_chart, only: neoclassical_surfaces, neoclassical_options_t, &
        neoclassical_surface_t, NEOCLASSICAL_OK
    use milca_profile_geometry, only: profile_geometry_t, interpolate
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_fluxes, terms
    implicit none
    private
    public :: profile_solve_kinetic, kinetic_faces
    integer, parameter, public :: KINETIC_OK = 0, KINETIC_NO_STATE = 1, KINETIC_FAILED = 2, &
        KINETIC_NO_LAW = 3, KINETIC_NEGATIVE = 4, KINETIC_NOT_SETTLED = 5
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp
contains
    pure function kinetic_faces(n, count) result(face)
        !! Faces of n cells nearest to count Chebyshev points
        integer, intent(in) :: n, count
        integer :: face(count), k
        face = [(nint(0.5_dp + n*(0.5_dp - 0.5_dp*cos(pi*(2*k - 1)/(2*count)))), k=1, count)]
        face = min(max(face, 2), n)
    end function kinetic_faces

    subroutine profile_solve_kinetic(boozer, nfp, unit, g, model, input, centre, options, face, &
            tolerance, state, solved, change, status)
        !! boozer: chart in Boozer angles with the field in units of unit [T]. The drift-kinetic
        !! equation is solved at the given faces, its flux over that of the closed laws is linear in
        !! rho between them. With input%solve_density its particle flux enters too, as a flow
        !! proportional to the density. change: largest change of ln T and ln n in the last iteration.
        class(flux_equilibrium_t), intent(in) :: boozer
        integer, intent(in) :: nfp, face(:)
        real(dp), intent(in) :: unit, centre, tolerance
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(inout) :: input
        type(neoclassical_options_t), intent(in) :: options
        type(profile_state_t), intent(out) :: state
        type(neoclassical_surface_t), intent(out) :: solved(size(face))
        real(dp), intent(out) :: change
        integer, intent(out) :: status
        integer, parameter :: iterations = 20
        type(neoclassical_surface_t), allocatable :: one(:)
        type(profile_model_t) :: pure_plasma
        type(profile_input_t) :: laws
        real(dp) :: factor(2, size(face)), rho(size(face)), speed(size(face)), &
            closed(3, terms, g%n), &
            unused(2, 0:g%n), radiated, before(3, 0:g%n), h, heat(2)
        integer :: k, a, j, step
        h = g%edge/g%n
        rho = (face - 0.5_dp)*h
        ! The kinetic equation holds one ion species. Impurities enter through the closed laws.
        pure_plasma = model; pure_plasma%zeff = model%charge
        laws = input
        if (allocated(laws%kinetic)) deallocate (laws%kinetic)
        if (allocated(laws%impurity)) deallocate (laws%impurity)
        if (allocated(input%kinetic)) deallocate (input%kinetic)
        allocate (input%kinetic(2, g%n), source=1.0_dp)
        if (allocated(laws%drift)) deallocate (laws%drift)
        if (allocated(input%drift)) deallocate (input%drift)
        change = huge(1.0_dp); before = 0
        do step = 1, iterations
            if (step == 1) call profile_solve(g, model, input, centre, state)
            if (step > 1) call profile_solve(g, model, input, centre, state, before)
            status = KINETIC_NO_STATE
            if (state%status /= 0) return
            change = maxval(abs(state%u - before))
            status = KINETIC_OK
            if (step > 1 .and. change <= tolerance) return
            before = state%u
            call profile_fluxes(g, pure_plasma, laws, state, closed, unused, radiated)
            do k = 1, size(face)
                j = face(k)
                call neoclassical_surfaces(boozer, nfp, unit, rho(k:k), plasma_at(j), options, &
                    one, status)
                solved(k) = one(1)
                if (status /= NEOCLASSICAL_OK) then
                    status = KINETIC_FAILED
                    return
                end if
                ! Outward speed of the particles over the radius, finite on the axis
                speed(k) = solved(k)%particle(1)/g%radius(j) &
                    /((exp(state%u(3, j - 1)) + exp(state%u(3, j)))/2)
                ! Conducted heat through the face [W]: V' <(Q - 5/2 T Gamma) . grad rho>
                heat = 4*pi**2*g%major*g%radius(j)*g%slope(j)*(solved(k)%energy &
                    - 2.5_dp*elementary*mean_temperature(j)*solved(k)%particle)
                do a = 1, 2
                    associate (law => sum(closed(a, 4:5, j)))
                        factor(a, k) = 1
                        if (a == 1 .and. solved(k)%asymmetry <= options%symmetry) cycle
                        status = KINETIC_NO_LAW
                        if (.not. abs(law) > 0) return
                        factor(a, k) = heat(a)/law
                        status = KINETIC_NEGATIVE
                        if (.not. factor(a, k) > 0) return
                    end associate
                end do
            end do
            if (input%solve_density) input%drift = [(4*pi**2*g%major*g%radius(j)**2*g%slope(j) &
                *interpolate(rho, speed, (j - 0.5_dp)*h), j=1, g%n)]
            do j = 1, g%n
                do a = 1, 2
                    input%kinetic(a, j) = interpolate(rho, factor(a, :), (j - 0.5_dp)*h)
                end do
            end do
        end do
        status = KINETIC_NOT_SETTLED
    contains
        function mean_temperature(j) result(t)
            integer, intent(in) :: j
            real(dp) :: t(2)
            t = (exp(state%u(1:2, j - 1)) + exp(state%u(1:2, j)))/2
        end function mean_temperature

        type(bootstrap_plasma_t) function plasma_at(j) result(plasma)
            ! Straight lines in s with the values and gradients of the profiles at the face
            integer, intent(in) :: j
            real(dp) :: values(2, 3), slope
            integer :: i
            do i = 1, 3
                associate (low => exp(state%u(i, j - 1)), high => exp(state%u(i, j)), &
                        at => (j - 0.5_dp)*h)
                    slope = (high - low)/h/(2*at)
                    values(:, i) = [(low + high)/2 - slope*at**2, slope]
                end associate
            end do
            plasma = bootstrap_plasma_t(values(:, 3), values(:, 1), values(:, 2), model%charge, 0)
        end function plasma_at
    end subroutine profile_solve_kinetic
end module milca_profile_kinetic
