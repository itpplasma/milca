module milca_profile_turbulence
    !! Steady temperatures and density with the turbulent fluxes of linear modes with kinetic
    !! electrons (docs/profile-transport.md, "Turbulence from linear modes"). Between the outer
    !! iterations the fluxes are linear in the gradients of n, T_i and T_e.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coulomb_logarithm, only: coulomb_electron
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_gk_line, only: gk_species_t
    use milca_gk_turbulent_flux, only: gk_tracks_t, gk_turbulent_flux, gk_electron_scale
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_itg_lines, only: field_line, turn_length
    use milca_profile_geometry, only: profile_geometry_t, interpolate
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_turbulence_t, profile_solve, composition
    implicit none
    private
    public :: profile_solve_turbulent, turbulent_line_t, turbulent_lines, turbulent_ellipses
    public :: turbulent_species
    integer, parameter, public :: TURBULENCE_OK = 0, TURBULENCE_NO_STATE = 1, &
        TURBULENCE_FAILED = 2, TURBULENCE_NOT_SETTLED = 3
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp, &
        electron = 9.1093837e-31_dp, atomic = 1.66053907e-27_dp, eps0 = 8.8541878e-12_dp

    type :: turbulent_line_t
        real(dp), allocatable :: line(:, :) !! as field_line
        real(dp) :: dl = 0, turns = 0
        real(dp) :: minor = 0 !! a [m]
        real(dp) :: unit = 0 !! V'/(r a^3 B_r^2) [T^-2 m^-1], r the local minor radius
        type(gk_tracks_t) :: tracks, electron_tracks
    end type turbulent_line_t
contains
    subroutine turbulent_lines(eq, nfp, unit, g, face, self, status)
        !! Lines through the outboard side at zeta = 0 on the given faces of g: three poloidal turns
        !! of a tokamak, two of a stellarator with at least 16 points per field period. eq has
        !! lengths in m and B in units of unit [T]. x = a rho with the toroidal flux pi x^2 B_r
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp, face(:)
        real(dp), intent(in) :: unit
        type(profile_geometry_t), intent(in) :: g
        type(turbulent_line_t), intent(out) :: self(size(face))
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp) :: length, reference, minor, rho
        integer :: per_turn, k
        minor = minor_radius(g)
        call eq%evaluate(g%edge, 0.0_dp, 0.0_dp, e)
        reference = abs(e%psi1)/(g%edge*minor**2)
        do k = 1, size(face)
            rho = (face(k) - 0.5_dp)*g%edge/g%n
            call turn_length(eq, rho, 0.0_dp, 0.0_dp, minor, length, status)
            if (status /= 0) return
            call eq%evaluate(rho, 0.0_dp, 0.0_dp, e)
            self(k)%turns = merge(3, 2, nfp == 1)
            self(k)%minor = minor
            per_turn = 25
            if (nfp > 1) per_turn = max(per_turn, ceiling(16*nfp/abs(e%iota)))
            allocate (self(k)%line(8, nint(self(k)%turns)*per_turn))
            self(k)%dl = length/per_turn
            call field_line(eq, rho, 0.0_dp, 0.0_dp, minor, reference, self(k)%dl, self(k)%line, &
                status)
            if (status /= 0) return
            self(k)%unit = 4*pi**2*g%major*g%slope(face(k))/(minor**3*(reference*unit)**2)
        end do
    end subroutine turbulent_lines

    subroutine turbulent_ellipses(g, face, self)
        !! The same for a tokamak of which g is all that is known: ellipses with the half width r of
        !! g and the volume inside. Lengths are in units of a = dr/drho of the face, so that a over
        !! a gradient length is d/drho. gk_miller_line has B_unit, whose flux radius is stretched by
        !! (B_unit/B_0)^(1/2) against the half width
        type(profile_geometry_t), intent(in) :: g
        integer, intent(in) :: face(:)
        type(turbulent_line_t), intent(out) :: self(size(face))
        integer, parameter :: points = 75
        real(dp) :: stretch, kappa(g%n), change
        integer :: k, j
        ! V = 2 pi^2 R kappa r^2
        kappa = [(sum(g%volume(0:j - 1)), j=1, g%n)]/(2*pi**2*g%major*g%radius**2)
        do k = 1, size(face)
            j = min(max(face(k), 2), g%n - 1)
            change = g%radius(j)/kappa(j)*(kappa(j + 1) - kappa(j - 1)) &
                /(g%radius(j + 1) - g%radius(j - 1))
            j = face(k)
            allocate (self(k)%line(8, points))
            self(k)%turns = 3
            self(k)%minor = g%slope(j)
            call gk_miller_line(gk_miller_t(r=g%radius(j)/g%slope(j), major=g%major/g%slope(j), &
                q=g%q(j), shear=g%shear(j)*g%radius(j)/(g%slope(j)*(j - 0.5_dp)*g%edge/g%n), &
                kappa=kappa(j), s_kappa=change), self(k)%turns, points, self(k)%dl, &
                self(k)%line, stretch)
            self(k)%unit = 4*pi**2*g%major*kappa(j)*(1 + change/2)/(g%slope(j)*g%field)**2/stretch
        end do
    end subroutine turbulent_ellipses

    pure real(dp) function minor_radius(g)
        !! r extrapolated to rho = 1 from the outermost face
        type(profile_geometry_t), intent(in) :: g
        minor_radius = g%radius(g%n) + g%slope(g%n)*(1 - (g%n - 0.5_dp)*g%edge/g%n)
    end function minor_radius

    subroutine profile_solve_turbulent(lines, g, model, input, centre, face, tolerance, state, &
            change, steps, status)
        !! The modes are solved on lines of the given faces. Values, slopes and gradients are linear
        !! in rho between them. Every step solves the profiles with the fluxes
        !!   y + S (x' - x_f) + mu (x' - x)                                                    (1)
        !! with the gradients x of the last state and x_f of its given faces. S comes from three
        !! probes and then from Broyden's update, and from new probes if the change does not halve.
        !! mu = 0 unless x' leaves the trust region |x' - x| <= reach, and has no effect on the
        !! fixed point x' = x. The last state is checked with a new search for modes.
        !! change: largest change of ln T and ln n in the last of the outer steps
        type(turbulent_line_t), intent(inout) :: lines(:)
        integer, intent(in) :: face(:)
        real(dp), intent(in) :: centre, tolerance
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(inout) :: input
        type(profile_state_t), intent(out) :: state
        real(dp), intent(out) :: change
        integer, intent(out) :: steps, status
        integer, parameter :: iterations = 40, trials = 20
        real(dp), parameter :: probe = 0.1_dp, reach = 0.3_dp, near = 1.0e-6_dp, least = 0.01_dp
        type(profile_state_t) :: next
        real(dp), dimension(3, size(face)) :: value, at
        real(dp) :: slope(3, 3, size(face)), damping(size(face)), rho(size(face)), x(3), y(3), &
            shifted(3), h, last
        logical :: probed(size(face)), searched
        integer :: k, i, j, trial
        h = g%edge/g%n
        rho = (face - 0.5_dp)*h
        change = huge(1.0_dp); steps = 0
        slope = 0; probed = .false.; searched = .true.
        ! The law of a former solution or, without one, the closed laws give the first state
        call profile_solve(g, model, input, centre, state)
        status = merge(TURBULENCE_OK, TURBULENCE_NO_STATE, state%status == 0)
        if (status /= 0) return
        if (allocated(input%turbulence)) deallocate (input%turbulence)
        allocate (input%turbulence)
        allocate (input%turbulence%value(3, g%n), input%turbulence%slope(3, 3, g%n), &
            input%turbulence%at(3, g%n))
        input%turbulence%unit = [(g%radius(j)*interpolate(rho, lines%unit, (j - 0.5_dp)*h), &
            j=1, g%n)]
        do steps = 1, iterations
            do k = 1, size(face)
                x = gradients(state, face(k))
                call modes(k, x, y, status)
                if (status /= 0) return
                if (.not. probed(k) .and. any(abs(y) > 0)) then
                    probed(k) = .true.
                    ! A given density keeps its gradient
                    do i = merge(1, 2, input%solve_density), 3
                        shifted = x
                        shifted(i) = x(i) + probe
                        call modes(k, shifted, slope(:, i, k), status)
                        if (status /= 0) return
                        slope(:, i, k) = (slope(:, i, k) - y)/probe
                    end do
                else if (steps > 1) then
                    associate (dx => x - at(:, k))
                        if (norm2(dx) > near) slope(:, :, k) = slope(:, :, k) + matmul(reshape(y &
                            - value(:, k) - matmul(slope(:, :, k), dx), [3, 1]), &
                            reshape(dx, [1, 3]))/dot_product(dx, dx)
                    end associate
                end if
                value(:, k) = y
                at(:, k) = x
            end do
            damping = 0
            do trial = 1, trials
                call spread_law()
                call profile_solve(g, model, input, centre, next, state%u)
                if (next%status /= 0) then
                    damping = max(least, 4*damping)
                    cycle
                end if
                do k = 1, size(face)
                    if (maxval(abs(gradients(next, face(k)) - at(:, k))) > reach) &
                        damping(k) = max(least, 4*damping(k))
                end do
                if (all(abs([(gradients(next, face(k)) - at(:, k), k=1, size(face))]) &
                    <= reach)) exit
            end do
            status = TURBULENCE_NO_STATE
            if (next%status /= 0) return
            last = change
            change = maxval(abs(next%u - state%u))
            ! New probes where the update does not converge
            if (change > last/2 .and. steps > 2) probed = .false.
            state = next
            status = TURBULENCE_OK
            if (change <= tolerance .and. searched) return
            searched = change <= tolerance
            if (searched) then
                do k = 1, size(face)
                    lines(k)%tracks = gk_tracks_t()
                    lines(k)%electron_tracks = gk_tracks_t()
                end do
            end if
        end do
        status = TURBULENCE_NOT_SETTLED
    contains
        pure function gradients(s, j) result(x)
            !! -d ln(n, T_i, T_e)/d rho
            type(profile_state_t), intent(in) :: s
            integer, intent(in) :: j
            real(dp) :: x(3)
            x = (s%u([3, 2, 1], j - 1) - s%u([3, 2, 1], j))/h
        end function gradients

        subroutine spread_law()
            !! (1) at all faces of the grid
            real(dp) :: here, mu, x(3)
            integer :: i, j, l
            associate (t => input%turbulence)
                do j = 1, g%n
                    here = (j - 0.5_dp)*h
                    do i = 1, 3
                        t%value(i, j) = interpolate(rho, value(i, :), here)
                        t%at(i, j) = interpolate(rho, at(i, :), here)
                        do l = 1, 3
                            t%slope(l, i, j) = interpolate(rho, slope(l, i, :), here)
                        end do
                    end do
                    ! Around the state itself. Fluxes of T_e, T_i, n by gradients of n, T_i, T_e
                    mu = interpolate(rho, damping, here)
                    x = gradients(state, j)
                    do l = 1, 3
                        t%slope(l, 4 - l, j) = t%slope(l, 4 - l, j) + mu
                        t%value(l, j) = t%value(l, j) + mu*(t%at(4 - l, j) - x(4 - l))
                    end do
                end do
            end associate
        end subroutine spread_law

        subroutine modes(k, x, y, status)
            !! Heat of electrons and ions and particle flux of the electrons at gradients x
            integer, intent(in) :: k
            real(dp), intent(in) :: x(3)
            real(dp), intent(out) :: y(3)
            integer, intent(out) :: status
            type(gk_species_t) :: s(3)
            real(dp), allocatable :: flux(:, :, :)
            real(dp) :: electrons, all(2, 3)
            integer :: a, count
            call turbulent_species(lines(k)%minor, model, input, state, face(k), x, s, count)
            allocate (flux(2, 3, count))
            call gk_turbulent_flux(lines(k)%line, lines(k)%dl, lines(k)%turns, s(:count), flux, &
                status, lines(k)%tracks)
            if (status /= 0) status = TURBULENCE_FAILED
            do a = 1, count
                all(:, a) = matmul(flux(:, :, a), [1.0_dp, s(a)%fprim, s(a)%tprim])
                ! The solver adds the enthalpy
                all(2, a) = all(2, a) - 2.5_dp*s(a)%temperature*all(1, a)
            end do
            y = [all(2, 2), all(2, 1), all(1, 2)]
            if (count == 3) y(2) = y(2) + all(2, 3)
            if (status /= 0) return
            call gk_electron_scale(lines(k)%line, lines(k)%dl, lines(k)%turns, s(:count), &
                electrons, status, lines(k)%electron_tracks)
            if (status /= 0) status = TURBULENCE_FAILED
            y(1) = y(1) + electrons
        end subroutine modes
    end subroutine profile_solve_turbulent

    pure subroutine turbulent_species(minor, model, input, state, face, x, s, count)
        !! Main ions, electrons and the impurity of model, if present, at a face for the gradients
        !! x = -d ln(n, T_i, T_e)/d rho. An impurity of input counts in dilution and collisions.
        !! minor as in turbulent_line_t
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        integer, intent(in) :: face
        real(dp), intent(in) :: minor, x(3)
        type(gk_species_t), intent(out) :: s(3)
        integer, intent(out) :: count
        real(dp) :: t(3), main, ions, pair, zeff, light, logarithm, unused
        t = (exp(state%u(:, face - 1)) + exp(state%u(:, face)))/2
        call composition(model, main, ions, pair)
        light = ions - main
        call composition(model, main, ions, pair, zeff, input, [face - 1, face])
        call coulomb_electron(t(3), t(1), logarithm, 0.0_dp, 0.0_dp, unused)
        s(1) = gk_species_t(model%charge, main, t(2)/t(1), 1.0_dp, x(1), x(2))
        s(2) = gk_species_t(-1.0_dp, 1.0_dp, 1.0_dp, electron/(model%mass*atomic), x(1), x(3))
        ! 4 pi n e^4 lnL/((4 pi eps0)^2 (2 T_e)^1.5 m_e^0.5) a/c_s
        s(2)%nu = t(3)*elementary**2.5_dp*logarithm/(4*pi*eps0**2*(2*t(1))**1.5_dp &
            *sqrt(electron))*minor/sqrt(elementary*t(1)/(model%mass*atomic))
        s(2)%zeff = zeff
        count = 2
        if (light > 0) then
            count = 3
            s(3) = gk_species_t(model%impurity_charge, light, t(2)/t(1), &
                2*model%impurity_charge/model%mass, x(1), x(2))
        end if
    end subroutine turbulent_species
end module milca_profile_turbulence
