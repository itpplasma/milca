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
        !> Gradients at which the last search found no mode at the ion and at the electron scale
        real(dp) :: calm(3, 2) = huge(1.0_dp)
    end type turbulent_line_t

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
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
        !! The unknowns are the gradients x at the given faces, linear in rho between them and from
        !! the axis. They fix the profiles, and with these the flux need(x) that the sources leave
        !! to the turbulence. Newton steps solve
        !!   y(x) = need(x),                                                                    (1)
        !! y the flux of the modes on the lines, with dy/dx from finite steps along followed modes
        !! and dneed/dx from the profiles. The last state is checked with a new search for modes.
        !! Newly found modes can move it by more than the tolerance, which ends after some searches.
        !! change: sum of the largest changes of ln T and ln n since the last search
        type(turbulent_line_t), intent(inout) :: lines(:)
        integer, intent(in) :: face(:)
        real(dp), intent(in) :: centre, tolerance
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(inout) :: input
        type(profile_state_t), intent(out) :: state
        real(dp), intent(out) :: change
        integer, intent(out) :: steps, status
        integer, parameter :: iterations = 60, halvings = 7, searches = 3
        real(dp), parameter :: probe = 0.02_dp, &
            stiff = 1.0e5_dp, & !! diffusion that holds the gradients
            calm = 0.05_dp, &
            small = 0.02_dp, & !! share of the largest demand that scales the balance at least
            faint = 0.05_dp, & !! share of the demand below which modes do not count
            most = 0.25_dp !! change of a gradient in one step over the larger of itself and 1
        type(profile_state_t) :: next
        real(dp), dimension(3, size(face)) :: x, y, need, new, fresh, dx
        real(dp) :: slope(3, 3, size(face)), rho(size(face)), was(size(face)), is(size(face)), h
        logical :: silent(2, size(face)) !! heat of the electrons and the ions
        logical :: searched, whole, lost(size(face)), balanced(size(face))
        real(dp), dimension(3, size(face)) :: missed, beyond !! demand less flux, now and refused
        type(turbulent_line_t) :: kept(size(face))
        real(dp) :: found, full
        integer :: k, j, trial, first, count
        h = g%edge/g%n
        rho = (face - 0.5_dp)*h
        change = huge(1.0_dp); steps = 0; count = 0; found = 0
        first = merge(1, 2, input%solve_density) !! a given density keeps its gradient
        slope = 0; searched = .true.
        ! The law of a former solution or, without one, the closed laws give the first gradients
        call profile_solve(g, model, input, centre, state)
        status = merge(TURBULENCE_OK, TURBULENCE_NO_STATE, state%status == 0)
        if (status /= 0) return
        if (allocated(input%turbulence)) deallocate (input%turbulence)
        allocate (input%turbulence)
        allocate (input%turbulence%value(3, g%n), input%turbulence%slope(3, 3, g%n), &
            input%turbulence%at(3, g%n))
        input%turbulence%unit = [(g%radius(j)*interpolate(rho, lines%unit, (j - 0.5_dp)*h), &
            j=1, g%n)]
        do k = 1, size(face)
            x(:, k) = gradients(state, face(k))
        end do
        call hold(x, state, need, status)
        if (status /= 0) return
        call all_modes(state, x, y, status)
        if (status /= 0) return
        do steps = 1, iterations
            call probe_modes(slope, status)
            if (status /= 0) return
            silent = needed(need) .and. y(:2, :) < faint*need(:2, :)
            call newton_step(dx, whole, status)
            if (status /= 0) return
            was = defects(y, need)
            kept = lines
            beyond = 0
            do trial = 0, halvings
                new = x + dx
                call hold(new, next, need, status)
                if (status /= 0) return
                call all_modes(next, new, fresh, status)
                if (status /= 0) return
                is = defects(fresh, need)
                ! Modes that carried a needed flux and are gone leave no slope to follow
                lost = any(needed(need) .and. fresh(:2, :) < faint*need(:2, :) &
                    .and. .not. silent, 1)
                if (trial == halvings) exit
                ! Modes appear at a threshold with more than the demand, from where steps return
                if (.not. any(lost) .and. (norm2(is) <= norm2(was) .or. any(silent))) exit
                beyond = need - fresh
                do k = 1, size(face)
                    if (lost(k) .or. (is(k) > was(k) .and. .not. any(silent(:, k)))) &
                        dx(:, k) = dx(:, k)/2
                end do
                lines = kept
            end do
            change = maxval(abs(next%u - state%u))
            ! A halved step understates the distance to the solution
            full = change*2.0_dp**trial
            found = found + merge(full, change, whole .and. full <= tolerance)
            x = new; y = fresh; state = next
            ! Where a mode appears or goes, the flux jumps. If it jumps across the demand, the state
            ! stays at that gradient
            missed = need - fresh
            do k = 1, size(face)
                j = maxloc(abs(missed(:4 - first, k)), 1)
                balanced(k) = is(k) <= faint .or. missed(j, k)*beyond(j, k) < 0
            end do
            if (whole .and. full <= tolerance .or. &
                change <= tolerance .and. trial >= halvings .and. all(balanced)) then
                if (searched .or. count == searches) exit
                count = count + 1; found = 0
                do k = 1, size(face)
                    lines(k)%tracks%search = .true.
                    lines(k)%electron_tracks%search = .true.
                    lines(k)%calm = huge(1.0_dp)
                end do
                call all_modes(state, x, y, status)
                if (status /= 0) return
                searched = .true.
            else
                searched = .false.
            end if
        end do
        status = merge(TURBULENCE_OK, TURBULENCE_NOT_SETTLED, steps <= iterations)
        change = found
        ! The law of this state for its derivatives and for other grids
        associate (t => input%turbulence)
            do j = 1, g%n
                t%value(:, j) = held(state, j)
                t%at(:, j) = gradients(state, j)
                do k = 1, 3
                    t%slope(:, k, j) = [(interpolate(rho, slope(trial, k, :), (j - 0.5_dp)*h), &
                        trial=1, 3)]
                end do
            end do
        end associate
        call profile_solve(g, model, input, centre, next, state%u)
        if (next%status /= 0) status = TURBULENCE_NO_STATE
        state = next
    contains
        pure function gradients(s, j) result(x)
            !! -d ln(n, T_i, T_e)/d rho
            type(profile_state_t), intent(in) :: s
            integer, intent(in) :: j
            real(dp) :: x(3)
            x = (s%u([3, 2, 1], j - 1) - s%u([3, 2, 1], j))*g%n/g%edge
        end function gradients

        subroutine hold(x, s, need, status)
            !! State s with the gradients x at the faces and the fluxes that it needs there
            real(dp), intent(in) :: x(:, :)
            type(profile_state_t), intent(inout) :: s
            real(dp), intent(out) :: need(:, :)
            integer, intent(out) :: status
            real(dp), allocatable :: u(:, :)
            real(dp) :: here
            integer :: i, j
            associate (t => input%turbulence)
                t%value = 0; t%slope = 0
                do i = 1, 3
                    t%slope(i, 4 - i, :) = stiff
                end do
                do j = 1, g%n
                    here = (j - 0.5_dp)*g%edge/g%n
                    t%at(:, j) = min(1.0_dp, here/rho(1)) &
                        *[(interpolate(rho, x(i, :), here), i=1, 3)]
                end do
            end associate
            allocate (u, source=state%u)
            call profile_solve(g, model, input, centre, s, u)
            status = merge(TURBULENCE_OK, TURBULENCE_NO_STATE, s%status == 0)
            if (status /= 0) return
            do i = 1, size(face)
                need(:, i) = held(s, face(i))
            end do
        end subroutine hold

        pure function held(s, j) result(y)
            !! Fluxes of the law of hold()
            type(profile_state_t), intent(in) :: s
            integer, intent(in) :: j
            real(dp) :: y(3)
            y = gradients(s, j) - input%turbulence%at(:, j)
            y = stiff*y(3:1:-1)
        end function held

        pure function defects(y, need) result(r)
            !! Differences of (1) at the faces in units of the demand
            real(dp), intent(in) :: y(:, :), need(:, :)
            real(dp) :: r(size(y, 2))
            integer :: k
            do k = 1, size(r)
                r(k) = norm2(y(:4 - first, k) - need(:4 - first, k))/scaling(need, k)
            end do
        end function defects

        pure function needed(need) result(yes)
            !! Heat fluxes of the electrons and the ions that count in their balance
            real(dp), intent(in) :: need(:, :)
            logical :: yes(2, size(need, 2))
            integer :: k
            do k = 1, size(need, 2)
                yes(:, k) = need(:2, k) > faint*scaling(need, k)
            end do
        end function needed

        pure real(dp) function scaling(need, k)
            real(dp), intent(in) :: need(:, :)
            integer, intent(in) :: k
            scaling = max(maxval(abs(need(:, k))), small*maxval(abs(need)))
        end function scaling

        subroutine newton_step(dx, whole, status)
            !! Step of (1) at all faces together. The gradient of a needed flux without modes rises
            !! instead, since following modes down costs a small part of a new search. Where a
            !! gradient would change too much, its change is fixed and replaces the balance of its
            !! flux in the equations for the others
            real(dp), intent(out) :: dx(:, :)
            logical, intent(out) :: whole !! nothing fixed
            integer, intent(out) :: status
            real(dp), parameter :: penalty = 1.0e-8_dp !! where no flux depends on a gradient
            type(profile_state_t) :: s
            real(dp), dimension(3, size(face)) :: shifted, there
            real(dp), allocatable :: jacobian(:, :), normal(:, :), r(:), d(:), limit(:)
            logical, allocatable :: fixed(:), beyond(:)
            integer, allocatable :: pivot(:)
            real(dp) :: weight
            integer :: m, i, k, l, column, info
            m = 4 - first
            allocate (jacobian(m*size(face), m*size(face)), r(m*size(face)), pivot(m*size(face)))
            allocate (limit(m*size(face)))
            allocate (fixed(m*size(face)), source=.false.)
            ! Rows: heat of the electrons and the ions, particles. Columns: T_e, T_i, n
            do k = 1, size(face)
                do i = 1, m
                    shifted = x
                    shifted(4 - i, k) = x(4 - i, k) + probe/10
                    call hold(shifted, s, there, status)
                    if (status /= 0) return
                    column = m*(k - 1) + i
                    jacobian(:, column) = reshape((need(:m, :) - there(:m, :))*10/probe, &
                        [m*size(face)])
                    associate (own => jacobian(m*(k - 1) + 1:m*k, column))
                        own = own + slope(:m, 4 - i, k)
                    end associate
                end do
            end do
            do k = 1, size(face)
                weight = 1/scaling(need, k)
                do i = 1, m
                    l = m*(k - 1) + i
                    jacobian(l, :) = weight*jacobian(l, :)
                    r(l) = weight*(need(i, k) - y(i, k))
                    limit(l) = most*max(1.0_dp, abs(x(4 - i, k)))
                    if (i <= 2) fixed(l) = silent(i, k)
                end do
            end do
            whole = .not. any(fixed)
            do
                do l = 1, size(r)
                    if (.not. fixed(l)) cycle
                    jacobian(l, :) = 0
                    jacobian(l, l) = 1
                    r(l) = limit(l)
                end do
                normal = matmul(transpose(jacobian), jacobian)
                d = matmul(transpose(jacobian), r)
                weight = penalty*sum([(normal(l, l), l=1, size(r))])
                do l = 1, size(r)
                    normal(l, l) = normal(l, l) + weight
                end do
                call dgesv(size(r), 1, normal, size(r), pivot, d, size(r), info)
                status = merge(TURBULENCE_OK, TURBULENCE_NO_STATE, info == 0)
                if (status /= 0) return
                beyond = .not. fixed .and. abs(d) > limit
                if (.not. any(beyond)) exit
                whole = .false.
                where (beyond) limit = sign(limit, d)
                fixed = fixed .or. beyond
            end do
            dx = 0
            dx(3:first:-1, :) = reshape(d, [m, size(face)])
        end subroutine newton_step

        subroutine probe_modes(slope, status)
            !! dy/dx at the faces, along the modes of the last call
            real(dp), intent(out) :: slope(:, :, :)
            integer, intent(out) :: status
            type(turbulent_line_t) :: kept
            real(dp) :: shifted(3), there(3)
            integer :: i, k
            slope = 0; status = 0
            do k = 1, size(face)
                if (.not. any(abs(y(:, k)) > 0)) cycle
                kept = lines(k)
                do i = first, 3
                    shifted = x(:, k)
                    shifted(i) = shifted(i) + probe
                    call modes(k, state, shifted, there, status)
                    if (status /= 0) return
                    slope(:, i, k) = (there - y(:, k))/probe
                    lines(k) = kept
                end do
            end do
        end subroutine probe_modes

        subroutine all_modes(s, x, y, status)
            type(profile_state_t), intent(in) :: s
            real(dp), intent(in) :: x(:, :)
            real(dp), intent(out) :: y(:, :)
            integer, intent(out) :: status
            integer :: k
            do k = 1, size(face)
                call modes(k, s, x(:, k), y(:, k), status)
                if (status /= 0) return
            end do
        end subroutine all_modes

        subroutine modes(k, state, x, y, status)
            !! Heat of electrons and ions and particle flux of the electrons at gradients x
            integer, intent(in) :: k
            type(profile_state_t), intent(in) :: state
            real(dp), intent(in) :: x(3)
            real(dp), intent(out) :: y(3)
            integer, intent(out) :: status
            type(gk_species_t) :: s(3)
            real(dp), allocatable :: flux(:, :, :)
            real(dp) :: electrons, all(2, 3)
            integer :: a, count
            call turbulent_species(lines(k)%minor, model, input, state, face(k), x, s, count)
            allocate (flux(2, 3, count))
            y = 0; status = 0
            if (.not. is_calm(k, 1, x)) then
                call gk_turbulent_flux(lines(k)%line, lines(k)%dl, lines(k)%turns, s(:count), &
                    flux, status, lines(k)%tracks)
                if (status /= 0) then
                    status = TURBULENCE_FAILED
                    return
                end if
                do a = 1, count
                    all(:, a) = matmul(flux(:, :, a), [1.0_dp, s(a)%fprim, s(a)%tprim])
                    ! The solver adds the enthalpy of the particle flux it solves for
                    if (input%solve_density) &
                        all(2, a) = all(2, a) - 2.5_dp*s(a)%temperature*all(1, a)
                end do
                y = [all(2, 2), all(2, 1), all(1, 2)]
                if (count == 3) y(2) = y(2) + all(2, 3)
                call remember(k, 1, x, lines(k)%tracks)
            end if
            if (is_calm(k, 2, x)) return
            call gk_electron_scale(lines(k)%line, lines(k)%dl, lines(k)%turns, s(:count), &
                electrons, status, lines(k)%electron_tracks)
            if (status /= 0) status = TURBULENCE_FAILED
            y(1) = y(1) + electrons
            call remember(k, 2, x, lines(k)%electron_tracks)
        end subroutine modes

        logical function is_calm(k, scale, x)
            integer, intent(in) :: k, scale
            real(dp), intent(in) :: x(3)
            is_calm = all(abs(x - lines(k)%calm(:, scale)) <= calm)
        end function is_calm

        subroutine remember(k, scale, x, tracks)
            integer, intent(in) :: k, scale
            real(dp), intent(in) :: x(3)
            type(gk_tracks_t), intent(in) :: tracks
            lines(k)%calm(:, scale) = merge(huge(1.0_dp), x, any(tracks%carrier > 0))
        end subroutine remember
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
