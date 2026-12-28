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
        subroutine dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
            import :: dp
            character, intent(in) :: jobvl, jobvr
            integer, intent(in) :: n, lda, ldvl, ldvr, lwork
            real(dp), intent(inout) :: a(lda, *)
            real(dp), intent(out) :: wr(*), wi(*), vl(ldvl, *), vr(ldvr, *), work(*)
            integer, intent(out) :: info
        end subroutine dgeev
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
        !! The modes are solved on lines of the given faces, where match() finds the gradients x_f
        !! at which they carry the fluxes that the sources demand. The profiles then follow with
        !!   y + S (x' - x_f) + mu (x' - x)                                                    (1)
        !! linear in rho between the faces, x the gradients of the last state, and give the next
        !! demand. S comes from finite steps along followed modes. mu makes the diffusion matrix
        !! of S + mu positive, without which no steady state exists, and bounds the change of the
        !! state. It has no effect on the fixed point x' = x. The last state is checked with a new
        !! search for modes.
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
        real(dp), parameter :: probe = 0.02_dp, least = 0.01_dp, &
            stiff = 1.0e3_dp, calm = 0.05_dp, &
            small = 1.0e-3_dp, & !! share of the largest flux below which one does not matter
            farthest = 0.5_dp !! change of ln T and ln n over which the match is still of use
        type(profile_state_t) :: next
        real(dp), dimension(3, size(face)) :: value, at, need
        real(dp) :: slope(3, 3, size(face)), damping(size(face)), rho(size(face)), h
        logical :: searched, balanced
        integer :: k, j, trial, first
        h = g%edge/g%n
        rho = (face - 0.5_dp)*h
        change = huge(1.0_dp); steps = 0
        first = merge(1, 2, input%solve_density) !! a given density keeps its gradient
        value = 0; slope = 0; searched = .true.
        if (allocated(input%turbulence)) deallocate (input%turbulence)
        ! The closed laws give the first state
        call profile_solve(g, model, input, centre, state)
        status = merge(TURBULENCE_OK, TURBULENCE_NO_STATE, state%status == 0)
        if (status /= 0) return
        allocate (input%turbulence)
        allocate (input%turbulence%value(3, g%n), input%turbulence%slope(3, 3, g%n), &
            input%turbulence%at(3, g%n))
        input%turbulence%unit = [(g%radius(j)*interpolate(rho, lines%unit, (j - 0.5_dp)*h), &
            j=1, g%n)]
        ! The fluxes that hold the gradients of this state
        do k = 1, size(face)
            at(:, k) = gradients(state, face(k))
        end do
        damping = stiff
        call spread_law()
        call profile_solve(g, model, input, centre, next, state%u)
        status = merge(TURBULENCE_OK, TURBULENCE_NO_STATE, next%status == 0)
        if (status /= 0) return
        call demand()
        damping = 0
        do steps = 1, iterations
            do k = 1, size(face)
                ! From the last match, where its modes are known. Without demand any stable gradient
                ! would match, and that of the state counts
                if (steps == 1 .or. maxval(need(:2, k)) <= small*maxval(abs(need))) &
                    at(:, k) = gradients(state, face(k))
                call match(k, at(:, k), value(:, k), status)
                if (status /= 0) return
            end do
            ! Not much weaker than in the last step, which else may find another state. Where nothing
            ! is unstable, the gradient changes by at most a quarter
            do k = 1, size(face)
                damping(k) = max(definite(k), damping(k)/16)
                if (maxval(value(:2, k)) <= small*maxval(abs(need))) &
                    damping(k) = max(damping(k), 4*maxval(abs(need(:, k))))
            end do
            do trial = 1, trials
                call spread_law()
                call profile_solve(g, model, input, centre, next, state%u)
                if (next%status == 0) then
                    if (maxval(abs(next%u - state%u)) <= farthest) exit
                end if
                damping = max(least, 4*damping)
            end do
            status = TURBULENCE_NO_STATE
            if (trial > trials) return
            call demand()
            change = maxval(abs(next%u - state%u))
            balanced = all([(damping(k)*maxval(abs(gradients(next, face(k)) &
                - gradients(state, face(k)))), k=1, size(face))] <= least*maxval(abs(need)))
            state = next
            status = TURBULENCE_OK
            if (change <= tolerance .and. balanced .and. searched) return
            searched = change <= tolerance .and. balanced
            if (searched) then
                do k = 1, size(face)
                    lines(k)%tracks%search = .true.
                    lines(k)%electron_tracks%search = .true.
                    lines(k)%calm = huge(1.0_dp)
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

        subroutine demand()
            !! (1) at the faces in the state next
            real(dp) :: x(3)
            integer :: k
            do k = 1, size(face)
                x = gradients(next, face(k))
                need(:, k) = value(:, k) + matmul(slope(:, :, k), x - at(:, k)) &
                    + damping(k)*reversed(x - gradients(state, face(k)))
            end do
        end subroutine demand

        pure function reversed(x) result(y)
            real(dp), intent(in) :: x(3)
            real(dp) :: y(3)
            y = x(3:1:-1)
        end function reversed

        subroutine match(k, x, y, status)
            !! Gradients x at which the fluxes y of the modes meet the demand, by Newton steps that
            !! reduce the difference, with the slopes at the last x. A heat flux with next to no
            !! modes is reached from above: its gradient rises until they appear, since following
            !! modes down costs a small part of a new search
            integer, intent(in) :: k
            real(dp), intent(inout) :: x(3)
            real(dp), intent(out) :: y(3)
            integer, intent(out) :: status
            integer, parameter :: most = 16, halvings = 5
            real(dp), parameter :: settled = 0.01_dp, faint = 0.05_dp
            type(turbulent_line_t) :: kept
            real(dp) :: r(3), dx(3), new(3), fresh(3), rise
            logical :: silent(2)
            integer :: it, i
            rise = 0.25_dp
            call modes(k, x, y, status)
            do it = 1, most
                if (status /= 0) return
                r = remainder(k, y)
                silent = need(:2, k) > small*maxval(abs(need(:, k))) .and. y(:2) < faint*need(:2, k)
                if (any(silent) .and. it < most) then
                    ! Row 1 belongs to T_e, the third gradient, and row 2 to T_i
                    where (silent([2, 1])) x(2:) = x(2:) + rise*max(1.0_dp, abs(x(2:)))
                    rise = min(1.0_dp, 2*rise)
                    call modes(k, x, y, status)
                    cycle
                end if
                slope(:, :, k) = 0
                if (.not. any(abs(y) > 0)) return
                kept = lines(k)
                do i = first, 3
                    new = x
                    new(i) = x(i) + probe
                    call modes(k, new, fresh, status)
                    if (status /= 0) return
                    slope(:, i, k) = (fresh - y)/probe
                    lines(k) = kept
                end do
                dx = step(slope(:, :, k), r)
                if (maxval(abs(dx)) <= settled .or. norm2(r) <= settled*norm2(need(:, k))) return
                dx = dx*min(1.0_dp, 1/maxval(abs(dx)/(0.25_dp*max(1.0_dp, abs(x)))))
                do i = 0, halvings
                    if (i == halvings) then
                        lines(k) = kept
                        return
                    end if
                    new = x + dx
                    call modes(k, new, fresh, status)
                    if (status /= 0) return
                    ! Not beyond the threshold of either heat flux
                    if (all(abs(fresh(:2)) > 0 .or. .not. abs(y(:2)) > 0) .and. &
                        norm2(remainder(k, fresh)) < norm2(r)) exit
                    lines(k) = kept
                    dx = dx/2
                end do
                x = new; y = fresh
            end do
        end subroutine match

        pure function remainder(k, y) result(r)
            !! Demand without y, of the heat alone where the density is given. Modes carry no heat
            !! inwards, so a negative demand stands for none
            integer, intent(in) :: k
            real(dp), intent(in) :: y(3)
            real(dp) :: r(3)
            r = [max(0.0_dp, need(:2, k)), need(3, k)] - y
            if (first > 1) r(3) = 0
        end function remainder

        function step(s, r) result(dx)
            !! Least squares with a small penalty: a flux may not depend on some gradient
            real(dp), intent(in) :: s(3, 3), r(3)
            real(dp) :: dx(3), a(3, 3)
            integer :: pivot(3), info, i, last
            last = merge(3, 2, first == 1) !! rows
            a = matmul(transpose(s(:last, :)), s(:last, :))
            dx = matmul(transpose(s(:last, :)), r(:last))
            do i = 1, 3
                a(i, i) = a(i, i) + 1.0e-6_dp*(a(1, 1) + a(2, 2) + a(3, 3)) + tiny(1.0_dp)
            end do
            call dgesv(3, 1, a, 3, pivot, dx, 3, info)
            if (info /= 0) dx = 0
            dx(:first - 1) = 0
        end function step

        real(dp) function definite(k)
            !! Smallest mu with which no eigenvalue of the diffusion matrix has a negative real part.
            !! Rows: heat of the electrons and the ions, particles. Columns: T_e, T_i, n
            integer, intent(in) :: k
            real(dp) :: d(3, 3), re(3), im(3), work(24), none(1, 1)
            integer :: m, info
            m = merge(3, 2, input%solve_density)
            d = slope(:, [3, 2, 1], k)
            call dgeev('N', 'N', m, d, 3, re, im, none, 1, none, 1, work, size(work), info)
            definite = max(0.0_dp, -minval(re(:m)))
        end function definite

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
            real(dp) :: t(3), main, ions, pair, logarithm, unused, electrons, &
                all(2, 3)
            integer :: a, count
            t = (exp(state%u(:, face(k) - 1)) + exp(state%u(:, face(k))))/2
            call composition(model, main, ions, pair)
            call coulomb_electron(t(3), t(1), logarithm, 0.0_dp, 0.0_dp, unused)
            s(1) = gk_species_t(model%charge, main, t(2)/t(1), 1.0_dp, x(1), x(2))
            s(2) = gk_species_t(-1.0_dp, 1.0_dp, 1.0_dp, electron/(model%mass*atomic), x(1), x(3))
            ! 4 pi n e^4 lnL/((4 pi eps0)^2 (2 T_e)^1.5 m_e^0.5) a/c_s
            s(2)%nu = t(3)*elementary**2.5_dp*logarithm/(4*pi*eps0**2*(2*t(1))**1.5_dp &
                *sqrt(electron))*lines(k)%minor/sqrt(elementary*t(1)/(model%mass*atomic))
            s(2)%zeff = max(model%zeff, model%charge)
            count = 2
            if (ions > main) then
                count = 3
                s(3) = gk_species_t(model%impurity_charge, ions - main, t(2)/t(1), &
                    2*model%impurity_charge/model%mass, x(1), x(2))
            end if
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
end module milca_profile_turbulence
