module milca_spline_fourier_sensitivity
    ! Response of a solved spline-Fourier equilibrium to its data theta, and the
    ! transpose (docs/spline-fourier-map.md, "Derivatives in the data"). The
    ! gradient of the energy F(y, theta) vanishes at the solution, so
    !     K dy = -F_ytheta dtheta,   dJ/dtheta = J_theta - lambda^T F_ytheta,
    !     K lambda = J_y,
    ! with the exact Hessian K = F_yy, factored once for any number of changes
    ! and observables J. The iteration that found y does not enter. A prescribed
    ! current makes iota part of y. In free boundary y contains the edge, F the
    ! vacuum energy, and K is bordered by the rows that fix the poloidal angle.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_dof, radial_values, radial_state, &
        point_fields, &
        add_point_gradient, current_weight, current_iota, indefinite_factor_t, &
        indefinite_factor, indefinite_solve, sf_boundary_force_t, SF_OK, SF_BAD_INPUT, &
        SF_NOT_CONVERGED, lambda_vector, add_lambda
    use milca_spline_fourier_trust, only: sf_trust_problem_t, sf_trust_init, tangential_part
    use milca_spline_fourier_leaves, only: sf_point_gradient, sf_point_hessian, &
        sf_point_chip_hessian
    use milca_spline_fourier_surfaces, only: sf_profile_basis
    use milca_hot_pressure, only: hot_point_t, hot_point, hot_hessian
    implicit none
    private
    public :: sf_data_t, sf_linear_t

    !> A change of the data, or the derivatives of an observable in them.
    type :: sf_data_t
        !> R and Z of the edge (mode, field). In free boundary, the change of the
        !> gradient of the vacuum energy in them (sf_external_load).
        real(dp), allocatable :: edge(:, :)
        !> Coefficients of iota and mu0 p (sf_profile_basis). With a prescribed
        !> current, the enclosed current (A) at the radial points instead of iota.
        real(dp), allocatable :: iota(:), pressure(:), current(:)
        !> Coefficients of the anisotropic pressure (hot_pressure_t%profile), if the map has one
        real(dp), allocatable :: hot(:)
        real(dp) :: phiedge = 0
    end type sf_data_t

    type :: sf_linear_t
        type(sf_map_t) :: map
        logical :: free = .false.
        type(indefinite_factor_t) :: factor
        real(dp), allocatable :: basis_iota(:, :), basis_pressure(:, :), basis_hot(:, :)
    contains
        procedure :: init => linear_init
        procedure :: follow => linear_follow
        procedure :: tangent => linear_tangent
        procedure :: adjoint => linear_adjoint
    end type sf_linear_t

    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine linear_init(self, map, status, boundary)
        !! map is a converged state with the harmonic lambda. boundary: the vacuum
        !! of a free boundary at fixed circulation, for which the current must be
        !! prescribed.
        class(sf_linear_t), intent(out) :: self
        type(sf_map_t), intent(in) :: map
        integer, intent(out) :: status
        class(sf_boundary_force_t), target, intent(inout), optional :: boundary
        type(sf_trust_problem_t) :: p
        real(dp), allocatable :: x(:), g(:), a(:, :), s(:, :), mu(:), border(:, :), corner(:, :)
        real(dp) :: f
        integer, allocatable :: pivot(:)
        integer :: m, nb, st
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        self%free = present(boundary)
        status = SF_BAD_INPUT
        if (.not. map%harmonic .or. map%annulus .or. map%gamma > 0) return
        if (self%free .and. .not. allocated(map%current_target)) return
        call sf_trust_init(p, map, boundary, x, status, slice=self%free)
        if (status /= SF_OK) return
        status = SF_BAD_INPUT
        allocate (g(p%n))
        call p%evaluate(x, f, st, g)
        if (st /= 0) return
        call p%hessian(x, st)
        if (st /= 0) return
        m = p%constraint_count(); nb = size(p%border, 2)
        allocate (border(p%n, nb + m), corner(nb + m, nb + m), a(m, p%n), source=0.0_dp)
        if (m > 0) then
            ! Hessian of the Lagrangian with the least-squares multipliers mu
            call p%constraint_jacobian(x, a, st)
            s = matmul(a, transpose(a)); mu = -matmul(a, g)
            allocate (pivot(m))
            call dgesv(m, 1, s, m, pivot, mu, m, st)
            if (st /= 0) return
            call p%constraint_curvature(mu, 0.0_dp, st)
        end if
        border(:, :nb) = p%border; border(:, nb + 1:) = transpose(a)
        corner(:nb, :nb) = p%corner
        self%map = p%map
        call sf_profile_basis(map%profile, map%rho**2, self%basis_iota, self%basis_pressure)
        if (allocated(map%hot)) self%basis_hot = &
            spread(map%rho**2, 2, size(map%hot%profile))**spread([(st, st=0, size(map%hot%profile) - 1)], &
            1, map%nrad)
        call indefinite_factor(map, p%ab, self%factor, status, border, corner)
    end subroutine linear_init

    subroutine linear_follow(self, tolerance, status, boundary)
        !! From the state of self to the equilibrium, to a gradient of tolerance: of a map just
        !! refined (sf_map_finer), or in free boundary in the vacuum boundary, for example of
        !! displaced coils, rebased to the state of self.
        !! Newton steps with K, which may be indefinite: the state can be a saddle point of the
        !! energy, a plasma that is unstable to a displacement of the map's own symmetry, where
        !! a minimisation leaves it. Near a marginal state a full step overshoots, so a step is
        !! damped until the correction that the same factor gives at its end is shorter (the
        !! natural monotonicity test of Deuflhard). The factor serves as long as the corrections
        !! shrink by a factor of three, and a step it cannot take asks for a new one. Small
        !! corrections alone do not end the iteration in free boundary: the factor fixes the angle
        !! at the state it was built for, and only one built at the new state shows the remaining
        !! gradient. At a fixed edge a correction of the size of rounding ends it, because in soft
        !! modes at a refined resonance the gradient stays above any tolerance.
        class(sf_linear_t), intent(inout) :: self
        real(dp), intent(in) :: tolerance
        integer, intent(out) :: status
        class(sf_boundary_force_t), target, intent(inout), optional :: boundary
        integer, parameter :: max_factors = 30
        real(dp), parameter :: least_damping = 1e-3_dp, rounding = 1e-10_dp
        type(sf_trust_problem_t) :: p
        type(sf_map_t) :: map
        real(dp), allocatable :: x(:), g(:), next(:), g_next(:), step(:), correction(:)
        real(dp) :: f, damping
        integer :: factors, steps, st
        logical :: converged, accepted

        map = self%map
        ! at a fixed edge the trust region serves a start farther away
        do factors = 1, merge(max_factors, 3, self%free)
            call sf_trust_init(p, map, boundary, x, status, slice=self%free)
            if (status /= SF_OK) return
            status = SF_NOT_CONVERGED
            allocate (g(p%n), g_next(p%n))
            if (self%free) call p%retract(x, st)
            if (self%free .and. st /= 0) return
            call p%evaluate(x, f, st, g)
            if (st /= 0) return
            step = newton_step(self, -g)
            steps = 0
            do
                converged = norm2(tangential_part(p, x, g)) <= tolerance
                if (.not. converged .and. .not. self%free .and. norm2(step) <= rounding*norm2(x)) then
                    converged = .true.
                    x = x + step
                end if
                if (converged) exit
                damping = 1
                do
                    accepted = .false.
                    next = x + damping*step
                    st = 0
                    if (self%free) call p%retract(next, st)
                    if (st == 0) call p%evaluate(next, f, st, g_next)
                    if (st == 0) then
                        correction = newton_step(self, -g_next)
                        accepted = norm2(correction) <= (1 - damping/2)*norm2(step)
                        if (accepted) exit
                    end if
                    if (steps > 0) exit
                    damping = damping/2
                    if (damping < least_damping) return
                end do
                if (.not. accepted) exit
                x = next; g = g_next
                steps = steps + 1
                if (damping < 1 .or. norm2(correction) > norm2(step)/3) exit
                step = correction
            end do
            ! leaves the state of x in p%map
            call p%evaluate(x, f, st)
            if (st /= 0) return
            map = p%map
            call self%init(map, st, boundary)
            if (st /= SF_OK) return
            if (converged) then
                status = SF_OK
                return
            end if
            deallocate (g, g_next)
        end do
    end subroutine linear_follow

    function newton_step(self, b) result(dx)
        type(sf_linear_t), intent(inout) :: self
        real(dp), intent(in) :: b(:)
        real(dp) :: dx(size(b)), xl(self%factor%nl)
        integer :: status
        call indefinite_solve(self%factor, b, dx, xl, status)
        if (status /= SF_OK) dx = 0
    end function newton_step

    subroutine linear_tangent(self, change, response, status)
        !! The change of the state as a map: y, profile and edge flux hold their
        !! changes, so that every linear function of a map applies to it. With a relaxed
        !! region the edge alone may change.
        class(sf_linear_t), intent(inout) :: self
        type(sf_data_t), intent(in) :: change
        type(sf_map_t), intent(out) :: response
        integer, intent(out) :: status
        real(dp), allocatable :: load(:, :, :), slope(:, :), chip(:), extra(:)
        real(dp) :: flux(4, self%map%nrad)
        status = SF_BAD_INPUT
        ! the fluxes and the pressure of a relaxed region follow the profiles too
        if (any(self%map%relaxed)) then
            if (any(abs(change%iota) > 0) .or. any(abs(change%pressure) > 0) &
                .or. abs(change%phiedge) > 0) return
        end if
        associate (map => self%map)
            response = map
            response%y = 0
            if (.not. self%free) response%y(map%nbasis, :, 1:2) = change%edge
            response%phiedge = change%phiedge
            if (allocated(response%profile%step_s)) deallocate (response%profile%step_s)
            flux(1, :) = change%phiedge*map%rho/pi
            flux(2, :) = 0
            if (.not. allocated(map%current_target)) then
                call set_iota(response, change%iota)
                flux(2, :) = matmul(self%basis_iota, change%iota)*map%phip &
                    + map%chip/map%phip*flux(1, :)
            end if
            if (allocated(map%profile%pressure_values)) then
                call response%profile%set_hermite_pressure(map%profile%pressure_knots, &
                    change%pressure(:size(change%pressure)/2), &
                    change%pressure(size(change%pressure)/2 + 1:))
            else
                response%profile%pressure = change%pressure
            end if
            flux(3, :) = matmul(self%basis_pressure, change%pressure)
            flux(4, :) = 0
            if (allocated(map%hot)) response%hot%profile = 0
            if (allocated(map%hot) .and. allocated(change%hot)) then
                response%hot%profile = change%hot
                flux(4, :) = matmul(self%basis_hot, change%hot)
            end if
            call second_variation(map, response%y, flux, load, slope)
            if (self%free) load(map%nbasis, :, 1:2) = load(map%nbasis, :, 1:2) + change%edge
            allocate (chip(map%nrad), source=0.0_dp)
            if (allocated(map%current_target)) then
                extra = slope(2, :) - weighted(map, change%current)
                call solve(self, -load, -extra, response%y, chip, status)
                ! iota = chip/phip
                response%chip = chip - map%chip/map%phip*flux(1, :)
                call current_iota(response)
            else
                call solve(self, -load, chip, response%y, chip, status)
            end if
            if (.not. self%free) response%y(map%nbasis, :, 1:2) = change%edge
        end associate
    end subroutine linear_tangent

    subroutine linear_adjoint(self, y, gradient, status)
        !! y holds the derivatives of an observable in the state, gradient its
        !! explicit derivatives in the data on entry (iota of a prescribed current
        !! included) and the total ones on exit.
        class(sf_linear_t), intent(inout) :: self
        real(dp), intent(in) :: y(:, :, :)
        type(sf_data_t), intent(inout) :: gradient
        integer, intent(out) :: status
        real(dp), allocatable :: lambda(:, :, :), product(:, :, :), slope(:, :)
        real(dp) :: flux(4, self%map%nrad), chip(self%map%nrad), iota(self%map%nrad)
        status = SF_BAD_INPUT
        if (any(self%map%relaxed)) return
        associate (map => self%map)
            allocate (lambda, mold=map%y)
            iota = 0
            if (allocated(map%current_target)) call iota_transpose(map, gradient%iota, iota)
            ! solve sets chip only where a prescribed current makes it an unknown.
            chip = 0
            call solve(self, y, iota/map%phip, lambda, chip, status)
            if (status /= SF_OK) return
            flux = 0; flux(2, :) = chip
            call second_variation(map, lambda, flux, product, slope)
            if (self%free) then
                gradient%edge = -lambda(map%nbasis, :, 1:2)
            else
                gradient%edge = gradient%edge + y(map%nbasis, :, 1:2) &
                    - product(map%nbasis, :, 1:2)
            end if
            gradient%pressure = gradient%pressure - matmul(slope(3, :), self%basis_pressure)
            if (allocated(map%hot)) then
                if (.not. allocated(gradient%hot)) allocate (gradient%hot(size(map%hot%profile)), &
                    source=0.0_dp)
                gradient%hot = gradient%hot - matmul(slope(4, :), self%basis_hot)
            end if
            if (allocated(map%current_target)) then
                gradient%current = weighted(map, chip)
                gradient%iota = 0*gradient%iota
                slope(1, :) = slope(1, :) + map%chip/map%phip**2*iota
            else
                gradient%iota = gradient%iota - matmul(slope(2, :)*map%phip, self%basis_iota)
                slope(1, :) = slope(1, :) + map%chip/map%phip*slope(2, :)
            end if
            gradient%phiedge = gradient%phiedge - sum(slope(1, :)*map%rho)/pi
        end associate
    end subroutine linear_adjoint

    subroutine set_iota(map, c)
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: c(:)
        if (allocated(map%profile%iota_values)) then
            call map%profile%set_hermite_iota(map%profile%iota_knots, c(:size(c)/2), &
                c(size(c)/2 + 1:))
        else
            map%profile%iota = c
        end if
    end subroutine set_iota

    subroutine iota_transpose(map, coefficients, iota)
        !! Derivatives in the Hermite coefficients that current_iota makes of iota
        !! at the radial points become derivatives in these values.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: coefficients(:)
        real(dp), intent(out) :: iota(:)
        type(sf_map_t) :: unit
        integer :: r
        unit = map
        do r = 1, map%nrad
            unit%chip = 0; unit%chip(r) = map%phip(r)
            call current_iota(unit)
            iota(r) = dot_product(coefficients, [unit%profile%iota_values, &
                unit%profile%iota_slopes])
        end do
    end subroutine iota_transpose

    function weighted(map, current) result(c)
        !! The current's weight in F_chip, current_weight for any current.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: current(:)
        real(dp) :: c(size(current))
        type(sf_map_t) :: other
        allocate (other%wrad, source=map%wrad)
        allocate (other%current_target, source=current)
        other%mu0 = map%mu0; other%nrad = map%nrad
        c = current_weight(other)
    end function weighted

    subroutine solve(self, b, bchip, x, chip, status)
        !! K (x, chip) = (b, bchip) on the free coefficients, x = 0 on the fixed ones.
        type(sf_linear_t), intent(inout) :: self
        real(dp), intent(in) :: b(:, :, :), bchip(:)
        real(dp), intent(inout) :: x(:, :, :), chip(:)
        integer, intent(out) :: status
        real(dp) :: rhs(self%factor%n), sol(self%factor%n), rl(self%factor%nl), xl(self%factor%nl)
        integer :: slot, k, f, nm, nl
        associate (map => self%map)
            nm = map%nmode; nl = map%nregion*nm
            rhs = 0
            do f = 1, 2
                do k = 1, nm
                    do slot = 1, map%nbasis
                        if (.not. map%fixed(slot, k, f)) rhs(sf_map_dof(map, slot, k, f)) = &
                            b(slot, k, f)
                    end do
                end do
            end do
            rl = 0
            rl(:nl) = lambda_vector(map, b)
            if (allocated(map%current_target)) rl(nl + 1:nl + map%nrad) = bchip
            call indefinite_solve(self%factor, rhs, sol, xl, status, rl)
            if (status /= SF_OK) return
            x = 0
            do f = 1, 2
                do k = 1, nm
                    do slot = 1, map%nbasis
                        if (.not. map%fixed(slot, k, f)) x(slot, k, f) = &
                            sol(sf_map_dof(map, slot, k, f))
                    end do
                end do
            end do
            ! add_lambda leaves out the constant, which has a unit row.
            call add_lambda(map, x, xl)
            if (allocated(map%current_target)) chip = xl(nl + 1:nl + map%nrad)
        end associate
    end subroutine solve

    subroutine second_variation(map, dy, flux, product, slope)
        !! For the plasma energy W and f = (Phi'/2 pi, iota Phi'/2 pi, mu0 p, amplitude
        !! of the anisotropic pressure) at the radial points: product = W_yy dy + W_yf df on every coefficient, the
        !! fixed ones included, and slope = W_fy dy + W_ff df without the second
        !! derivatives in f_1 alone, which no caller needs. The magnetic part of the point energy is
        !! quadratic in the two fluxes, so Euler's identity gives its derivative
        !! in the first from the one in the second. The pressure part is linear.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: dy(:, :, :), flux(:, :)
        real(dp), allocatable, intent(out) :: product(:, :, :), slope(:, :)
        ! On the heap: the stack of an OpenMP thread, 512 kB on macOS, is too small.
        real(dp), allocatable :: a(:, :, :), v(:, :, :), dv(:, :, :), gp(:, :, :)
        real(dp) :: mixed(10, 4), h(10, 10), ff(4), weight
        integer :: color, ee, r, i, j
        allocate (product, mold=dy)
        allocate (slope(4, map%nrad))
        allocate (a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10), dv(map%ntheta, map%nphi, 10), &
            gp(map%ntheta, map%nphi, 10))
        product = 0; slope = 0
        do color = 0, map%degree
            !$omp parallel do schedule(dynamic) default(shared) &
            !$omp private(ee, r, a, v, dv, gp, mixed, h, ff, weight, i, j)
            do ee = 1, map%nelem
                if (mod(ee, map%degree + 1) /= color) cycle
                do r = map%first(ee), map%first(ee + 1) - 1
                    call radial_state(map, r, a)
                    call point_fields(map, a, v)
                    call radial_values(map, r, dy, a)
                    call point_fields(map, a, dv, tangent=.true.)
                    weight = map%wrad(r)*4*pi**2/(map%ntheta*map%nphi)
                    do j = 1, map%nphi
                        do i = 1, map%ntheta
                            call point(map, r, v(i, j, :), h, mixed, ff)
                            gp(i, j, :) = matmul(h, dv(i, j, :)) + matmul(mixed, flux(:, r))
                            slope(:, r) = slope(:, r) + weight*matmul(dv(i, j, :), mixed)
                            slope(1, r) = slope(1, r) + weight*(ff(1)*flux(2, r) + ff(3)*flux(4, r))
                            slope(2, r) = slope(2, r) + weight*(dot_product(ff(:2), flux(:2, r)) &
                                + ff(4)*flux(4, r))
                            slope(4, r) = slope(4, r) + weight*dot_product(ff(3:), flux(:2, r))
                        end do
                    end do
                    call add_point_gradient(map, r, weight, gp, product)
                end do
            end do
            !$omp end parallel do
        end do
    end subroutine second_variation

    subroutine point(map, r, v, h, mixed, ff)
        !! Second derivatives in v, in v and f, and ff = (w_12, w_22, w_14, w_24) in f.
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: r
        real(dp), intent(in) :: v(10)
        real(dp), intent(out) :: h(10, 10), mixed(10, 4), ff(4)
        type(hot_point_t) :: at
        real(dp) :: g(10), c(10), p(55), w, jac, gc, hcc, q(10), first, unit, slope, unused
        integer :: i, j
        associate (phip => map%phip(r), chip => map%chip(r), pres => map%pres(r), mu0 => map%mu0)
        call sf_point_hessian(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, pres, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), &
            g(9), g(10), p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), p(9), p(10), p(11), &
            p(12), p(13), p(14), p(15), p(16), p(17), p(18), p(19), p(20), p(21), p(22), &
            p(23), p(24), p(25), p(26), p(27), p(28), p(29), p(30), p(31), p(32), p(33), &
            p(34), p(35), p(36), p(37), p(38), p(39), p(40), p(41), p(42), p(43), p(44), &
            p(45), p(46), p(47), p(48), p(49), p(50), p(51), p(52), p(53), p(54), p(55))
        do j = 1, 10
            do i = 1, j
                h(i, j) = p(i + j*(j - 1)/2); h(j, i) = h(i, j)
            end do
        end do
        call sf_point_chip_hessian(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, pres, mu0, gc, c(1), c(2), c(3), c(4), c(5), c(6), c(7), c(8), c(9), &
            c(10), hcc)
        mixed(:, 2) = c
        ff = [(gc - chip*hcc)/phip, hcc, 0.0_dp, 0.0_dp]
        call sf_point_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, 0.0_dp, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), &
            g(9), g(10))
        mixed(:, 1) = (2*g - chip*c)/phip
        call sf_point_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            0.0_dp, 0.0_dp, 1.0_dp, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), &
            g(8), g(9), g(10))
        mixed(:, 3) = g; mixed(:, 4) = 0
        if (.not. allocated(map%hot)) return
        ! The same composition as in milca_hot_pressure for f_1 and f_2, on which J does not
        ! depend, from the derivatives of w0 = J e above. first = dw0/df_1, q = J de.
        at = hot_point(map%hot, map%hot_pres(r), v, phip, chip, pres, mu0)
        call hot_hessian(at, v, phip, chip, mu0, p)
        do j = 1, 10
            do i = 1, j
                h(i, j) = p(i + j*(j - 1)/2); h(j, i) = h(i, j)
            end do
        end do
        first = (2*at%e*at%jac - chip*gc)/phip
        call sf_point_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, at%e, mu0, w, jac, q(1), q(2), q(3), q(4), q(5), q(6), q(7), q(8), &
            q(9), q(10))
        mixed(:, 1) = at%tau*mixed(:, 1) - at%curvature*first*q
        mixed(:, 2) = at%tau*mixed(:, 2) - at%curvature*gc*q
        ff(1) = at%tau*ff(1) - at%curvature*first*gc
        ff(2) = at%tau*ff(2) - at%curvature*gc**2
        ! w = w0 - J (p + f_4 H(e)), and g = -dJ here
        call map%hot%parallel(1.0_dp, at%e, mu0, unit, slope, unused)
        mixed(:, 4) = unit*g - slope*q
        ff(3:) = -slope*[first, gc]
        end associate
    end subroutine point
end module milca_spline_fourier_sensitivity
