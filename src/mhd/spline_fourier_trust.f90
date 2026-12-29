module milca_spline_fourier_trust
    !! The free-boundary equilibrium as one smooth minimisation for the
    !! trust-region Newton of fortopt (Nocedal and Wright, Algorithm 4.1 with
    !! the More-Sorensen subproblem):
    !!     F(x) = min_lambda W(x, lambda) + e(x),
    !! W the plasma energy of the spline-Fourier map with the harmonic lambda
    !! eliminated exactly, e the boundary term of sf_boundary_force_t%energy
    !! (V - E for the Nystrom vacuum at fixed coil currents and circulation).
    !! x holds the R, Z coefficients in the band order of sf_map_dof, the
    !! boundary slot as gauge variables z of a frozen reference boundary,
    !! y_b = y_ref + P z, P the null space of the relabelling rows there
    !! (sf_gauge_basis). The model Hessian is the exact Hessian of W reduced
    !! over lambda plus the exact Hessian of e (energy_hessian).
    !!
    !! slice: the boundary coefficients are free and the angle is fixed by
    !! the stationarity of the spectral width, c_j = dM/d eta_j = 0 for the
    !! relabelling theta -> theta + eta_j sin(alpha_j), M = sum m^4 (R^2 +
    !! Z^2), with linear polar rows for the m = 0 relabellings. The Riemannian
    !! trust region of fortopt moves on that slice: every trial point is
    !! projected back onto it by Gauss-Newton on c (retract), so the
    !! relabelling freedom is gone without weight, penalty or bias.
    !!
    !! Fold barrier: the discrete energy is singular only where J vanishes at
    !! a quadrature point, while the fold check rejects every map with J <= 0
    !! on its finer point set (the radial segments through a grid twice as
    !! fine in angle, up to rho = 1), so a minimisation could end on the edge
    !! of the admissible set at a finite energy. The solve therefore follows
    !! the path of F + mu B, B = sum_q w_q (-log J_q) over the points where
    !! the fold check decides (sf_map_barrier_points), for decreasing mu
    !! (Fiacco and McCormick; Nocedal and Wright, chapter 19), each stage
    !! to a gradient of the barrier force's size, and ends with mu = 0, so
    !! that the returned state minimises F itself.
    !!
    !! Without a boundary term the boundary is fixed and F = min W. With a
    !! prescribed current (sf_map_t%current_target) chip is eliminated with
    !! lambda, F = W_I, and the border carries both (sf_map_border_width).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_smooth_problem, only: OPT_OK, OPT_DOMAIN, OPT_FAILED
    use fortopt_constrained_problem, only: constrained_problem_t
    use fortopt_equality_trust_region, only: equality_trust_region, &
        equality_trust_region_options_t, equality_trust_region_result_t
    use fortopt_trust_region, only: trust_region_newton, trust_region_options_t, &
        trust_region_result_t, TR_CONVERGED, TR_STALLED
    use fortopt_dense_problem, only: dense_problem_t
    use milca_spline_fourier_map, only: sf_map_t, sf_boundary_force_t, sf_map_dof, sf_map_angle, sf_map_fix_origin, &
        sf_map_energy, sf_map_hessian, sf_map_eliminate_lambda, sf_map_adiabatic_pressure, sf_map_fold_check, &
        sf_gauge_basis, gauge_band, SF_OK, SF_R, SF_Z, SF_BAD_INPUT, SF_NOT_CONVERGED, sf_map_set_gauge, &
        sf_gauge_retract, sf_gauge_quality, sf_map_barrier_points, sf_map_border_width
    use milca_spline_fourier_relaxed, only: sf_relaxed_t, sf_relaxed_init, sf_relaxed_energy, &
        sf_relaxed_hessian
    implicit none
    private
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: sf_trust_problem_t, sf_trust_init, sf_trust_solve, sf_slice_boundary, sf_trust_tangent, tangential_part

    type, extends(constrained_problem_t) :: sf_trust_problem_t
        type(sf_map_t) :: map
        class(sf_boundary_force_t), pointer :: boundary => null()
        type(sf_relaxed_t), allocatable :: relaxed(:) !! the relaxed regions of the map
        integer :: n = 0, kd = 0, nm = 0, keep = 0
        ! print the stage at which an evaluation fails
        logical :: talk = .false.
        ! the gauge slice of least spectral width instead of the frozen gauge;
        ! map grid tables of the modes, the spectral width at the start
        logical :: slice = .false.
        ! and the modes of the relabellings, one row of the slice each
        integer, allocatable :: rows(:)
        real(dp), allocatable :: tc(:, :), ts(:, :)
        real(dp) :: width0 = 1, yref_r10 = 0, yref_z10 = 0
        ! frozen gauge basis tgauge = [P, 0], boundary dofs gidx and their
        ! reference values yref
        real(dp), allocatable :: tgauge(:, :), yref(:)
        integer, allocatable :: gidx(:)
        ! model: band ab (gauge variables), border and corner of lambda (and
        ! chip), the corner's Cholesky factor; factor of B + shift D with its
        ! Schur complement; D = |diag ab|
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), cfac(:, :), ab_base(:, :)
        real(dp), allocatable :: fac(:, :), ay(:, :), schur(:, :), d(:)
        ! fold barrier: its weight mu, the map on its points, its Hessian
        real(dp) :: mu = 0
        ! added to F + mu B so that its value is continuous across the rebases
        ! of the boundary term at accepted points (trust_rebase)
        real(dp) :: offset = 0
        type(sf_map_t) :: bmap
        real(dp), allocatable :: bab(:, :), bborder(:, :), bcorner(:, :)
    contains
        procedure :: evaluate => trust_evaluate
        procedure :: hessian => trust_hessian
        procedure :: factor => trust_factor
        procedure :: solve => trust_solve
        procedure :: solve_many => trust_solve_many
        procedure :: apply => trust_apply
        procedure :: scaling => trust_scaling
        procedure :: constraint_count => slice_count
        procedure :: constraints => slice_constraints
        procedure :: constraint_jacobian => slice_jacobian
        procedure :: constraint_curvature => slice_curvature
        procedure :: retract => slice_retract
        procedure :: rebase => trust_rebase
    end type

    ! the spectral width of a relabelled plane of a sampled surface
    ! (sf_slice_boundary), f = |F|^2/2 with the residual F of plane_residual,
    ! as a function of eta in plane_basis
    type, extends(dense_problem_t) :: plane_width_t
        ! quadrature points and harmonics of eta
        integer :: nt = 0, me = 0
        ! residual scales: the width at the start, |R_1c| + |Z_1s|
        real(dp) :: scale = 1, pscale = 1
        ! theta series of R (column 1) and Z (column 2) from the samples
        real(dp), allocatable :: ca(:, :), sa(:, :)
        ! of the last residual: F, X and its first four derivatives at
        ! theta + eta (columns R, Z, R_u, Z_u, ...), the theta derivatives of eta
        real(dp), allocatable :: f(:), x(:, :), et(:), ett(:)
    contains
        procedure :: evaluate => plane_evaluate
        procedure :: dense_hessian => plane_hessian
    end type

    interface
        subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, nrhs, ldab, ldb
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
        end subroutine
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
        subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine
    end interface

contains

    subroutine sf_trust_init(problem, map, boundary, x, status, slice)
        !! The problem at the free boundary of map (harmonic lambda), the
        !! gauge frozen at its boundary or, with slice, the boundary free on
        !! the slice of least spectral width, and the start vector x. Without
        !! boundary the boundary is fixed.
        type(sf_trust_problem_t), intent(out) :: problem
        type(sf_map_t), intent(in) :: map
        class(sf_boundary_force_t), target, intent(in), optional :: boundary
        real(dp), allocatable, intent(out) :: x(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: slice
        integer :: slot, f, k, it, ip, q, i, nb
        real(dp) :: a
        status = SF_BAD_INPUT
        if (.not. map%harmonic) return
        problem%map = map
        allocate (problem%relaxed(count(map%relaxed)))
        i = 0
        do slot = 1, size(map%relaxed)
            if (.not. map%relaxed(slot)) cycle
            i = i + 1
            call sf_relaxed_init(problem%relaxed(i), map, slot, status)
            if (status /= SF_OK) return
        end do
        problem%nm = map%nmode
        problem%n = map%nbasis*map%nband*map%nmode
        problem%kd = (map%degree + 1)*map%nband*map%nmode - 1
        if (present(boundary)) then
            problem%boundary => boundary
            call sf_gauge_basis(problem%map, problem%tgauge, problem%gidx, problem%keep)
        else
            allocate (problem%tgauge(0, 0), problem%gidx(0))
            problem%keep = 0
        end if
        if (present(slice)) problem%slice = slice
        if (problem%slice .and. .not. present(boundary)) return
        if (problem%slice) then
            ! all boundary coefficients free: the identity in place of the gauge
            problem%keep = size(problem%gidx)
            problem%tgauge = 0
            do i = 1, problem%keep
                problem%tgauge(i, i) = 1
            end do
            problem%rows = pack([(k, k=1, map%nmode)], map%m /= 0 .or. map%n /= 0)
            allocate (problem%tc(map%ntheta*map%nphi, map%nmode), &
                problem%ts(map%ntheta*map%nphi, map%nmode))
            do ip = 1, map%nphi
                do it = 1, map%ntheta
                    q = it + (ip - 1)*map%ntheta
                    do k = 1, map%nmode
                        a = sf_map_angle(map, k, map%theta(it), map%phi(ip))
                        problem%tc(q, k) = cos(a); problem%ts(q, k) = sin(a)
                    end do
                end do
            end do
            problem%width0 = max(sum(real(map%m, dp)**4*(map%y(map%nbasis, :, SF_R)**2 &
                + map%y(map%nbasis, :, SF_Z)**2)), tiny(1.0_dp))
            do k = 1, map%nmode
                if (map%m(k) == 1 .and. map%n(k) == 0 .and. map%odd(k) == 0) then
                    problem%yref_r10 = map%y(map%nbasis, k, SF_R)
                    problem%yref_z10 = map%y(map%nbasis, k, SF_Z)
                end if
            end do
        end if
        allocate (x(problem%n))
        do slot = 1, map%nbasis
            do f = 1, map%nband
                do k = 1, map%nmode
                    x(sf_map_dof(map, slot, k, f)) = map%y(slot, k, f)
                end do
            end do
        end do
        problem%yref = x(problem%gidx)
        x(problem%gidx) = 0
        nb = sf_map_border_width(map)
        allocate (problem%ab(problem%kd + 1, problem%n), problem%fac(problem%kd + 1, problem%n))
        allocate (problem%border(problem%n, nb), problem%corner(nb, nb))
        allocate (problem%cfac(nb, nb), problem%schur(nb, nb))
        allocate (problem%ay(problem%n, nb), problem%d(problem%n))
        call sf_map_barrier_points(problem%map, problem%bmap, status)
    end subroutine

    subroutine sf_slice_boundary(map, r, z, rc, zs, dn, status)
        !! The boundary coefficients rc, zs of map for the closed surface
        !! sampled as (r, z)(theta_i, phi_j), theta_i = 2 pi (i - 1)/nt, phi_j =
        !! 2 pi (j - 1)/(nfp np), near the slice of sf_trust_solve. In every
        !! plane, with X the trigonometric interpolant of the samples in theta,
        !! the relabelling eta(theta) below the harmonic nt minimises the
        !! spectral width of Y = X(theta + eta), int |Y_theta theta|^2 = pi
        !! sum m^4 (R^2 + Z^2) over all its modes, by the trust-region Newton
        !! method of fortopt with the exact Hessian. The width is integrated on
        !! 2 nt points, so that the composition does not alias. A rotation of
        !! the plane leaves the width unchanged and is fixed by R_1s = Z_1c of
        !! its m = 1 harmonic, which in every plane is the polar rows of the
        !! slice. The
        !! width of the map modes alone is no objective: it drops when the
        !! spectrum moves past mpol. Only the angle moves, so the map modes
        !! rc, zs keep the surface up to the truncation Y - y, whose part
        !! normal to the surface is dn on the 2 nt x np grid, and they satisfy
        !! the slice up to it, which the retraction of the trust region closes.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), allocatable, intent(out) :: rc(:), zs(:), dn(:, :)
        integer, intent(out) :: status
        type(plane_width_t) :: plane
        type(sf_map_t) :: moved
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp), allocatable :: cg(:, :), sg(:, :), w(:), yr(:, :), yz(:, :), tr(:, :), tz(:, :)
        real(dp), allocatable :: eta(:)
        real(dp) :: a, f, th(size(r, 1))
        integer :: nt, np, nm, ne, i, j, k, l, st, failed
        nt = size(r, 1); np = size(r, 2); nm = map%nmode; ne = 2*nt
        th = 2*pi*[(i - 1, i=1, nt)]/nt
        allocate (yr(ne, np), yz(ne, np), tr(ne, np), tz(ne, np))
        ! absolute on the width scaled to one: each stage starts near the
        ! last minimum, and a tolerance relative to its start gradient fell
        ! below the roundoff of the gradient, a few 1e-12, and stalled
        options%gradient_tolerance = 1.0e-10_dp
        options%relative_tolerance = 0
        options%max_iterations = 100
        failed = 0
        !$omp parallel do default(shared) private(plane, result, eta, f, st, l) &
        !$omp reduction(+:failed) schedule(dynamic)
        do j = 1, np
            plane%nt = ne
            allocate (plane%ca(0:nt/2, 2), plane%sa(0:nt/2, 2))
            do l = 0, nt/2
                plane%ca(l, :) = merge(2.0_dp, 1.0_dp, l > 0 .and. l < nt/2)/nt &
                    *[dot_product(cos(l*th), r(:, j)), dot_product(cos(l*th), z(:, j))]
                plane%sa(l, :) = merge(0.0_dp, 2.0_dp/nt, l == nt/2) &
                    *[dot_product(sin(l*th), r(:, j)), dot_product(sin(l*th), z(:, j))]
            end do
            plane%pscale = abs(plane%ca(1, 1)) + abs(plane%sa(1, 2))
            ! harmonics of eta doubled from 4 to nt - 1, each stage from the
            ! last: the width has local minima in which the full set started
            ! from the sample angle can end
            plane%me = 0
            allocate (eta(1))
            eta = 0
            do while (plane%me < nt - 1)
                plane%me = min(max(4, 2*plane%me), nt - 1)
                eta = [eta, (0.0_dp, l=size(eta) + 1, 2*plane%me + 1)]
                plane%scale = 1
                call plane_residual(plane, eta, st)
                plane%scale = max(norm2(plane%f(:2*ne)), tiny(1.0_dp))
                if (allocated(plane%b)) deallocate (plane%b, plane%d)
                call trust_region_newton(plane, eta, options, result)
            end do
            call plane%evaluate(eta, f, st)
            ! a stall leaves the gradient at its roundoff floor, which grows
            ! with the harmonics: 9e-10 at nt = 96 on the QA boundary
            if (.not. (result%status == TR_CONVERGED .or. (result%status == TR_STALLED &
                .and. result%gradient_norm <= 1.0e-8_dp)) .or. st /= OPT_OK) failed = failed + 1
            yr(:, j) = plane%x(:, 1); yz(:, j) = plane%x(:, 2)
            tr(:, j) = plane%x(:, 3)*(1 + plane%et); tz(:, j) = plane%x(:, 4)*(1 + plane%et)
            deallocate (plane%ca, plane%sa, eta)
        end do
        !$omp end parallel do
        allocate (cg(ne*np, nm), sg(ne*np, nm))
        do j = 1, np
            do i = 1, ne
                do k = 1, nm
                    a = sf_map_angle(map, k, 2*pi*(i - 1)/ne, 2*pi*(j - 1)/(map%nfp*np))
                    cg(i + (j - 1)*ne, k) = cos(a); sg(i + (j - 1)*ne, k) = sin(a)
                end do
            end do
        end do
        w = merge(1.0_dp, 2.0_dp, map%m == 0 .and. map%n == 0)/(ne*np)
        rc = w*matmul(transpose(cg), reshape(yr, [ne*np]))
        zs = w*matmul(transpose(sg), reshape(yz, [ne*np]))
        dn = ((yr - reshape(matmul(cg, rc), [ne, np]))*tz - (yz - reshape(matmul(sg, zs), [ne, np]))*tr) &
            /hypot(tr, tz)
        moved = map
        moved%y(map%nbasis, :, SF_R) = rc; moved%y(map%nbasis, :, SF_Z) = zs
        call sf_map_fix_origin(moved, map%nbasis)
        rc = moved%y(map%nbasis, :, SF_R); zs = moved%y(map%nbasis, :, SF_Z)
        status = merge(SF_OK, SF_NOT_CONVERGED, failed == 0)
    end subroutine

    subroutine plane_basis(self, b, bt, btt)
        ! 1, cos(m theta), sin(m theta), m = 1 .. me, and their derivatives
        class(plane_width_t), intent(in) :: self
        real(dp), allocatable, intent(out) :: b(:, :), bt(:, :), btt(:, :)
        real(dp) :: th(self%nt)
        integer :: i, m
        th = 2*pi*[(i - 1, i=1, self%nt)]/self%nt
        allocate (b(self%nt, 2*self%me + 1), bt(self%nt, 2*self%me + 1), btt(self%nt, 2*self%me + 1))
        b(:, 1) = 1; bt(:, 1) = 0; btt(:, 1) = 0
        do m = 1, self%me
            b(:, 2*m) = cos(m*th); bt(:, 2*m) = -m*sin(m*th); btt(:, 2*m) = -m**2*cos(m*th)
            b(:, 2*m + 1) = sin(m*th); bt(:, 2*m + 1) = m*cos(m*th); btt(:, 2*m + 1) = -m**2*sin(m*th)
        end do
    end subroutine

    subroutine plane_residual(self, x, status)
        ! F: Y_tt = X_uu (1 + eta_t)^2 + X_u eta_tt at u = theta + eta for R
        ! and Z, then sum (Y_R sin theta - Y_Z cos theta) for R_1s = Z_1c
        type(plane_width_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :), bt(:, :), btt(:, :), eta(:)
        real(dp) :: th(self%nt)
        complex(dp) :: u, p
        integer :: nt, i, l
        nt = self%nt
        th = 2*pi*[(i - 1, i=1, nt)]/nt
        call plane_basis(self, b, bt, btt)
        eta = matmul(b, x); self%et = matmul(bt, x); self%ett = matmul(btt, x)
        status = OPT_DOMAIN
        if (minval(self%et) <= -1) return
        if (allocated(self%x)) deallocate (self%x)
        allocate (self%x(nt, 10))
        self%x = 0
        do i = 1, nt
            u = exp(cmplx(0.0_dp, th(i) + eta(i), dp))
            p = 1
            do l = 0, ubound(self%ca, 1)
                self%x(i, 1:2) = self%x(i, 1:2) + self%ca(l, :)*p%re + self%sa(l, :)*p%im
                self%x(i, 3:4) = self%x(i, 3:4) + l*(self%sa(l, :)*p%re - self%ca(l, :)*p%im)
                self%x(i, 5:6) = self%x(i, 5:6) - l**2*(self%ca(l, :)*p%re + self%sa(l, :)*p%im)
                self%x(i, 7:8) = self%x(i, 7:8) - l**3*(self%sa(l, :)*p%re - self%ca(l, :)*p%im)
                self%x(i, 9:10) = self%x(i, 9:10) + l**4*(self%ca(l, :)*p%re + self%sa(l, :)*p%im)
                p = p*u
            end do
        end do
        if (allocated(self%f)) deallocate (self%f)
        allocate (self%f(2*nt + 1))
        self%f(1:nt) = (self%x(:, 5)*(1 + self%et)**2 + self%x(:, 3)*self%ett)/self%scale
        self%f(nt + 1:2*nt) = (self%x(:, 6)*(1 + self%et)**2 + self%x(:, 4)*self%ett)/self%scale
        self%f(2*nt + 1) = sum(self%x(:, 1)*sin(th) - self%x(:, 2)*cos(th))*2/(nt*self%pscale)
        status = OPT_OK
    end subroutine

    subroutine plane_jacobian(self, jac)
        ! dF at the last residual, for eta = s: d Y_tt = X_uuu (1 + eta_t)^2 s
        ! + X_uu (2 (1 + eta_t) s_t + eta_tt s) + X_u s_tt, d Y = X_u s
        type(plane_width_t), intent(in) :: self
        real(dp), allocatable, intent(out) :: jac(:, :)
        real(dp), allocatable :: b(:, :), bt(:, :), btt(:, :)
        real(dp) :: th(self%nt), pe(self%nt)
        integer :: nt, i, j, c
        nt = self%nt
        th = 2*pi*[(i - 1, i=1, nt)]/nt
        pe = 1 + self%et
        call plane_basis(self, b, bt, btt)
        allocate (jac(2*nt + 1, size(b, 2)))
        do j = 1, size(b, 2)
            do c = 1, 2
                jac((c - 1)*nt + 1:c*nt, j) = (self%x(:, 6 + c)*pe**2*b(:, j) + self%x(:, 4 + c) &
                    *(2*pe*bt(:, j) + self%ett*b(:, j)) + self%x(:, 2 + c)*btt(:, j))/self%scale
            end do
            jac(2*nt + 1, j) = sum((self%x(:, 3)*sin(th) - self%x(:, 4)*cos(th))*b(:, j))*2/(nt*self%pscale)
        end do
    end subroutine

    subroutine plane_evaluate(self, x, f, status, g)
        class(plane_width_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        real(dp), allocatable :: jac(:, :)
        f = huge(1.0_dp)
        call plane_residual(self, x, status)
        if (status /= OPT_OK) return
        f = sum(self%f**2)/2
        if (.not. present(g)) return
        call plane_jacobian(self, jac)
        g = matmul(transpose(jac), self%f)
    end subroutine

    subroutine plane_hessian(self, x, b, status)
        ! J^T J + sum_k F_k hess F_k at x, with the second variation along
        ! r, s: d2 Y_tt = X_uuuu (1 + eta_t)^2 r s + X_uuu (2 (1 + eta_t)
        ! (r_t s + r s_t) + eta_tt r s) + X_uu (2 r_t s_t + r_tt s + r s_tt) and
        ! d2 Y = X_uu r s
        class(plane_width_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: jac(:, :), bs(:, :), bt(:, :), btt(:, :), w2(:), w3(:), w4(:)
        real(dp) :: th(self%nt), pe(self%nt)
        integer :: nt, i, c
        nt = self%nt
        call plane_residual(self, x, status)
        if (status /= OPT_OK) return
        call plane_jacobian(self, jac)
        b = matmul(transpose(jac), jac)
        th = 2*pi*[(i - 1, i=1, nt)]/nt
        pe = 1 + self%et
        call plane_basis(self, bs, bt, btt)
        do c = 1, 2
            w4 = self%f((c - 1)*nt + 1:c*nt)/self%scale
            w3 = w4*self%x(:, 6 + c)
            w2 = w4*self%x(:, 4 + c)
            w4 = w4*self%x(:, 8 + c)
            b = b + weighted(bs, w4*pe**2 + w3*self%ett, bs) + 2*weighted(bt, w3*pe, bs) &
                + 2*weighted(bs, w3*pe, bt) + 2*weighted(bt, w2, bt) + weighted(btt, w2, bs) + weighted(bs, w2, btt)
        end do
        b = b + weighted(bs, self%f(2*nt + 1)*2/(nt*self%pscale)*(self%x(:, 5)*sin(th) - self%x(:, 6)*cos(th)), bs)
    contains
        pure function weighted(p, v, q) result(m)
            ! p^T diag(v) q
            real(dp), intent(in) :: p(:, :), v(:), q(:, :)
            real(dp) :: m(size(p, 2), size(q, 2))
            m = matmul(transpose(p), spread(v, 2, size(q, 2))*q)
        end function
    end subroutine

    subroutine sf_trust_solve(map, boundary, options, result, status, restarts, slice, near)
        !! Trust-region Newton from map; map holds the solution on return. A
        !! run that ends unconverged after accepted steps is restarted with
        !! the gauge frozen anew and the boundary term rebased, after the
        !! angle is remapped to the reference density (sf_gauge_retract) when
        !! the spacing fell below half of the reference's; restarts counts
        !! them. slice: the Riemannian trust region on the gauge slice of
        !! least spectral width (no remap). The runs follow the fold barrier
        !! path: stage k at mu_k |grad B| = t_k |grad F| (both at the start)
        !! to |grad| <= t_k |grad F| (the step tolerance only at mu = 0), with t_1 = 1/10 and t_k+1 = min(t_k/10,
        !! t_k^(3/2)), a superlinear decrease of mu, and a last stage at mu = 0
        !! to the requested tolerance. An unconverged stage is restarted. Without
        !! boundary: one run at the fixed boundary. near: from the last stage, for a map
        !! so close to its solution that the barrier would push it away.
        type(sf_map_t), intent(inout) :: map
        class(sf_boundary_force_t), target, intent(inout), optional :: boundary
        type(trust_region_options_t), intent(in) :: options
        type(trust_region_result_t), intent(out) :: result
        integer, intent(out) :: status
        integer, intent(out), optional :: restarts
        logical, intent(in), optional :: slice, near
        type(sf_trust_problem_t) :: problem
        type(trust_region_options_t) :: sopt
        type(trust_region_result_t) :: part
        logical :: on_slice, converged, last, folded
        real(dp), allocatable :: x(:)
        real(dp) :: quality, gf, gb, target, t, bound
        integer :: run, iterations, evaluations, gradients, rejected, factorizations, rebases
        if (present(boundary) .and. .not. allocated(map%gauge_ref)) call sf_map_set_gauge(map)
        on_slice = .false.
        if (present(slice)) on_slice = slice
        iterations = 0; evaluations = 0; gradients = 0; rejected = 0; factorizations = 0
        rebases = 0
        if (present(restarts)) restarts = 0
        target = 0; gf = 0; gb = 1; t = 0.1_dp
        if (present(near)) t = merge(0.0_dp, t, near)
        converged = .false.
        do run = 1, 40
            if (present(boundary)) call boundary%rebase(map)
            call sf_trust_init(problem, map, boundary, x, status, on_slice)
            if (status /= SF_OK) return
            problem%talk = options%verbose
            sopt = options
            sopt%relative_tolerance = 0
            if (run == 1) then
                call start_forces(problem, x, gf, gb, status)
                if (status /= SF_OK) return
                target = max(options%gradient_tolerance, options%relative_tolerance*gf)
            end if
            do
                last = .not. t*gf > target
                problem%mu = merge(0.0_dp, t*gf/gb, last)
                sopt%gradient_tolerance = merge(target, t*gf, last)
                sopt%step_tolerance = merge(options%step_tolerance, 0.0_dp, last)
                call stage_solve()
                if (part%status /= TR_CONVERGED) exit
                converged = last
                if (converged) exit
                t = min(0.1_dp*t, t**1.5_dp)
            end do
            call to_map(problem, x)
            call sf_map_eliminate_lambda(problem%map, status)
            map = problem%map
            if (converged .or. .not. present(boundary)) exit
            quality = sf_gauge_quality(map)
            if (options%verbose) print '(a,i0,a,i0,a,f7.3)', '  trust region: run ', run, &
                ' status ', part%status, ', spacing quality ', quality
            ! a stage without an accepted step is not repeated: the path goes
            ! on at the next barrier weight, the last stage ends the solve
            if (part%rejected >= part%iterations) then
                if (last) exit
                t = min(0.1_dp*t, t**1.5_dp)
            end if
            if (.not. on_slice .and. quality < 0.5_dp) then
                call sf_gauge_retract(map)
                call sf_map_eliminate_lambda(map, status)
                if (status /= SF_OK) exit
            end if
            if (present(restarts)) restarts = restarts + 1
        end do
        result = part
        result%iterations = iterations; result%evaluations = evaluations
        result%gradients = gradients; result%rejected = rejected
        result%factorizations = factorizations; result%rebases = rebases
        if (status == SF_OK .and. map%gamma > 0) call sf_map_adiabatic_pressure(map, status)
        if (options%verbose) then
            call sf_map_fold_check(map, folded, bound)
            print '(a,es10.3)', 'trust region: fold check bound (min J over max |J|) at the end ', bound
        end if
    contains
        subroutine stage_solve()
            ! one minimisation of F + mu B from x, to sopt
            type(equality_trust_region_options_t) :: eopt
            type(equality_trust_region_result_t) :: epart
            if (options%verbose) print '(a,es10.3,a,es10.3)', 'trust region: barrier weight ', &
                problem%mu, ', gradient tolerance ', sopt%gradient_tolerance
            if (on_slice) then
                eopt%gradient_tolerance = sopt%gradient_tolerance
                eopt%relative_tolerance = 0
                eopt%max_iterations = sopt%max_iterations
                eopt%verbose = sopt%verbose
                call equality_trust_region(problem, x, eopt, epart)
                part%status = epart%status; part%iterations = epart%iterations
                part%evaluations = epart%evaluations; part%gradients = epart%gradients
                part%rejected = epart%rejected; part%f = epart%f
                part%gradient_norm = epart%gradient_norm
                part%factorizations = epart%factorizations; part%rebases = epart%rebases
            else
                call trust_region_newton(problem, x, sopt, part)
            end if
            iterations = iterations + part%iterations; evaluations = evaluations + part%evaluations
            gradients = gradients + part%gradients; rejected = rejected + part%rejected
            factorizations = factorizations + part%factorizations
            rebases = rebases + part%rebases
        end subroutine
    end subroutine

    subroutine sf_trust_tangent(map, dpres, dy, positive, status, boundary, slice)
        !! The tangent dy = d map%y/d lambda of the minimiser map of F(x;
        !! lambda) = W_I(x; p + lambda dpres) + e(x) at lambda = 0, on the slice
        !! with slice: with K the Hessian of the Lagrangian (the slice rows
        !! curved by their least-squares multipliers mu) and A their Jacobian,
        !!     K dx + A^T nu = -g_lambda,   A dx = 0,
        !! g_lambda = dg/dlambda = g(p + dpres) - g(p), exact because W is
        !! affine in the pressure at fixed x and the minimisers of lambda and chi
        !! do not depend on it. The null-space solve takes m + 1 solves with the
        !! factor of K + rho A^T A, which equals K on the null space of A.
        !! positive: K is positive definite on that null space, a strict local
        !! minimum; otherwise the state has a negative (or zero) direction there,
        !! no minimum to follow, and dy is zero.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: dpres(:)
        real(dp), allocatable, intent(out) :: dy(:, :, :)
        logical, intent(out) :: positive
        integer, intent(out) :: status
        class(sf_boundary_force_t), target, intent(inout), optional :: boundary
        logical, intent(in), optional :: slice
        type(sf_trust_problem_t) :: p
        real(dp), allocatable :: x(:), g0(:), g1(:), a(:, :), mu(:), y(:), ay(:, :), s(:, :), nu(:)
        real(dp) :: f, rho, rho0
        integer :: m, st, k, j, info
        integer, allocatable :: piv(:)
        positive = .false.
        status = SF_BAD_INPUT
        if (any(map%relaxed)) return ! their pressure is not in dpres
        call sf_trust_init(p, map, boundary, x, status, slice)
        if (status /= SF_OK) return
        status = SF_BAD_INPUT
        allocate (g0(p%n), g1(p%n))
        call p%evaluate(x, f, st, g0)
        if (st /= OPT_OK) return
        if (map%gamma > 0) then
            p%map%mass = map%mass + dpres
            call p%evaluate(x, f, st, g1)
            p%map%mass = map%mass
        else
            p%map%pres = map%pres + dpres
            call p%evaluate(x, f, st, g1)
            p%map%pres = map%pres
        end if
        if (st /= OPT_OK) return
        call p%hessian(x, st)
        if (st /= OPT_OK) return
        m = p%constraint_count()
        allocate (a(m, p%n), mu(m))
        if (m > 0) then
            call p%constraint_jacobian(x, a, st)
            s = matmul(a, transpose(a)); mu = -matmul(a, g0)
            allocate (piv(m))
            call dgesv(m, 1, s, m, piv, mu, m, info)
            if (info /= 0) return
            ! the least rho in 0, rho0, 10 rho0, ... whose K + rho A^T A is
            ! positive definite, as in fortopt's equality trust region
            rho = 0; rho0 = maxval(p%d)/max(maxval(sum(a**2, dim=2)), tiny(1.0_dp))
            do k = 0, 6
                call p%constraint_curvature(mu, rho, st)
                call p%factor(0.0_dp, positive, st)
                if (positive) exit
                rho = merge(rho0, 10*rho, rho == 0)
            end do
        else
            call p%factor(0.0_dp, positive, st)
        end if
        status = SF_OK
        allocate (dy(map%nbasis, map%nmode, 3))
        dy = 0
        if (.not. positive) return
        y = g0 - g1
        call p%solve(y, st)
        if (m > 0) then
            allocate (ay(p%n, m), nu(m))
            do j = 1, m
                ay(:, j) = a(j, :)
                call p%solve(ay(:, j), st)
            end do
            s = matmul(a, ay); nu = matmul(a, y)
            call dgesv(m, 1, s, m, piv, nu, m, info)
            if (info /= 0) then
                status = SF_BAD_INPUT
                return
            end if
            y = y - matmul(ay, nu)
        end if
        call step_to_map(p, y, dy)
    end subroutine

    subroutine step_to_map(self, dx, dy)
        ! a step dx of the band unknowns to the map coefficients, the boundary
        ! through the gauge basis
        class(sf_trust_problem_t), intent(in) :: self
        real(dp), intent(in) :: dx(:)
        real(dp), intent(inout) :: dy(:, :, :)
        real(dp) :: db(size(self%gidx))
        integer :: slot, f, k, i, q
        do slot = 1, self%map%nbasis
            do f = 1, self%map%nband
                do k = 1, self%map%nmode
                    dy(slot, k, f) = dx(sf_map_dof(self%map, slot, k, f))
                end do
            end do
        end do
        db = matmul(self%tgauge(:, 1:self%keep), dx(self%gidx(1:self%keep)))
        do i = 1, size(self%gidx)
            q = self%gidx(i) - 1
            k = mod(q, self%nm) + 1
            f = mod(q/self%nm, self%map%nband) + 1
            slot = q/(self%nm*self%map%nband) + 1
            dy(slot, k, f) = db(i)
        end do
    end subroutine

    subroutine start_forces(problem, x, gf, gb, status)
        ! |grad F| and |grad B| at x, both projected on the tangent space of
        ! the slice when there is one
        type(sf_trust_problem_t), intent(inout) :: problem
        real(dp), intent(inout) :: x(:)
        real(dp), intent(out) :: gf, gb
        integer, intent(out) :: status
        real(dp), allocatable :: g0(:), g1(:)
        real(dp) :: f
        integer :: st
        status = SF_BAD_INPUT
        allocate (g0(size(x)), g1(size(x)))
        if (problem%slice) then
            call problem%retract(x, st)
            if (st /= OPT_OK) return
        end if
        problem%mu = 0
        call problem%evaluate(x, f, st, g0)
        if (st /= OPT_OK) return
        problem%mu = 1
        call problem%evaluate(x, f, st, g1)
        problem%mu = 0
        if (st /= OPT_OK) return
        g1 = g1 - g0
        gf = norm2(tangential_part(problem, x, g0))
        gb = max(norm2(tangential_part(problem, x, g1)), tiny(1.0_dp))
        status = SF_OK
    end subroutine

    function tangential_part(problem, x, g) result(r)
        ! g - A^T (A A^T)^-1 A g on the slice, g otherwise
        type(sf_trust_problem_t), intent(inout) :: problem
        real(dp), intent(in) :: x(:), g(:)
        real(dp) :: r(size(g))
        real(dp), allocatable :: a(:, :), s(:, :), y(:)
        integer, allocatable :: piv(:)
        integer :: m, st, info
        r = g
        m = problem%constraint_count()
        if (m == 0) return
        allocate (a(m, size(x)), s(m, m), y(m), piv(m))
        call problem%constraint_jacobian(x, a, st)
        s = matmul(a, transpose(a)); y = matmul(a, g)
        call dgesv(m, 1, s, m, piv, y, m, info)
        if (info == 0) r = g - matmul(transpose(a), y)
    end function

    subroutine to_map(self, x)
        ! band entries to the coefficients, the boundary through the gauge
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: yb(size(self%gidx))
        integer :: slot, f, k, i, q
        yb = self%yref + matmul(self%tgauge(:, 1:self%keep), x(self%gidx(1:self%keep)))
        do slot = 1, self%map%nbasis
            do f = 1, self%map%nband
                do k = 1, self%map%nmode
                    self%map%y(slot, k, f) = x(sf_map_dof(self%map, slot, k, f))
                end do
            end do
        end do
        do i = 1, size(self%gidx)
            q = self%gidx(i) - 1
            k = mod(q, self%nm) + 1
            f = mod(q/self%nm, self%map%nband) + 1
            slot = q/(self%nm*self%map%nband) + 1
            self%map%y(slot, k, f) = yb(i)
        end do
    end subroutine

    subroutine trust_rebase(self, x, changed)
        ! At an accepted x where the boundary has moved far from the last
        ! rebase (rebase_due), the boundary term follows it (rebase) and the
        ! offset takes up the change of F + mu B at x, so that the accepted
        ! values stay monotone. fortopt then evaluates the gradient of the new
        ! function at x, the exact one, since the rebased choices are constants
        ! of it again.
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        logical, intent(out) :: changed
        real(dp) :: f0, f1
        integer :: st
        changed = .false.
        if (.not. associated(self%boundary)) return
        call to_map(self, x)
        if (.not. self%boundary%rebase_due(self%map)) return
        call self%evaluate(x, f0, st)
        if (st /= OPT_OK) return
        call self%boundary%rebase(self%map)
        changed = .true.
        call self%evaluate(x, f1, st)
        if (st /= OPT_OK) return
        self%offset = self%offset + f0 - f1
        if (self%talk) print '(a,es12.4)', '  trust region: boundary term rebased, offset ', &
            self%offset
    end subroutine

    subroutine trust_evaluate(self, x, f, status, g)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        real(dp), allocatable :: gy(:, :, :), ge(:), gb(:, :, :)
        real(dp) :: w, e, shells, bound, b
        logical :: folded
        integer :: st, slot, fl, k, i, q
        call to_map(self, x)
        f = huge(1.0_dp)
        status = OPT_DOMAIN
        call sf_map_fold_check(self%map, folded, bound)
        if (folded) then
            if (self%talk) print '(a)', '  trust region: the trial map folds'
            return
        end if
        call sf_map_eliminate_lambda(self%map, st)
        if (st /= SF_OK) then
            if (self%talk) print '(a,i0)', '  trust region: lambda elimination status ', st
            return
        end if
        e = 0; shells = 0
        if (present(g)) then
            allocate (gy(self%map%nbasis, self%nm, 3), ge(2*self%nm))
            call sf_map_energy(self%map, w, st, gradient=gy)
            if (st /= SF_OK) return
            do i = 1, size(self%relaxed)
                call sf_relaxed_energy(self%relaxed(i), self%map, shells, st, gradient=gy)
                if (st /= SF_OK) return
            end do
            if (associated(self%boundary)) call self%boundary%energy(self%map, e, st, gradient=ge)
        else
            call sf_map_energy(self%map, w, st)
            if (st /= SF_OK) return
            do i = 1, size(self%relaxed)
                call sf_relaxed_energy(self%relaxed(i), self%map, shells, st)
                if (st /= SF_OK) return
            end do
            if (associated(self%boundary)) call self%boundary%energy(self%map, e, st)
        end if
        if (st /= SF_OK) then
            if (self%talk) print '(a,i0)', '  trust region: energy or boundary term status ', st
            return
        end if
        f = w + shells + e + self%offset
        if (self%mu > 0) then
            ! the barrier points lie on the segments the fold check passed
            self%bmap%y = self%map%y
            if (present(g)) then
                allocate (gb(self%map%nbasis, self%nm, 3))
                call sf_map_energy(self%bmap, b, st, gradient=gb)
                gy = gy + self%mu*gb
            else
                call sf_map_energy(self%bmap, b, st)
            end if
            if (st /= SF_OK) return
            f = f + self%mu*b
        end if
        status = OPT_OK
        if (.not. present(g)) return
        do slot = 1, self%map%nbasis
            do fl = 1, self%map%nband
                do k = 1, self%nm
                    g(sf_map_dof(self%map, slot, k, fl)) = gy(slot, k, fl)
                end do
            end do
        end do
        do i = 1, size(self%gidx)
            q = self%gidx(i) - 1
            k = mod(q, self%nm) + 1
            fl = mod(q/self%nm, self%map%nband) + 1
            g(self%gidx(i)) = g(self%gidx(i)) + ge(merge(k, self%nm + k, fl == SF_R))
        end do
        g(self%gidx) = matmul(transpose(self%tgauge), g(self%gidx))
    end subroutine

    subroutine trust_hessian(self, x, status)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: status
        real(dp), allocatable :: hb(:, :), gdummy(:)
        real(dp) :: block2
        integer :: st, i, j, gi, gj, info, f, k, slot
        call to_map(self, x)
        status = OPT_FAILED
        call sf_map_eliminate_lambda(self%map, st)
        if (st /= SF_OK) return
        call sf_map_hessian(self%map, self%ab, .false., self%border, self%corner)
        do i = 1, size(self%relaxed)
            call sf_relaxed_hessian(self%relaxed(i), self%map, self%ab, st)
            if (st /= SF_OK) return
        end do
        if (self%mu > 0) then
            if (.not. allocated(self%bab)) allocate (self%bab, mold=self%ab)
            ! the barrier map has no current target, so its border is lambda alone
            if (.not. allocated(self%bborder)) &
                allocate (self%bborder(self%n, sf_map_border_width(self%bmap)))
            if (.not. allocated(self%bcorner)) allocate (self%bcorner(size(self%bborder, 2), &
                size(self%bborder, 2)))
            self%bmap%y = self%map%y
            call sf_map_hessian(self%bmap, self%bab, .false., self%bborder, self%bcorner)
            self%ab = self%ab + self%mu*self%bab
            ! the unit rows of the fixed coefficients stay unit rows
            do f = 1, self%map%nband
                do k = 1, self%nm
                    do slot = 1, self%map%nbasis
                        if (self%map%fixed(slot, k, f)) &
                            self%ab(1, sf_map_dof(self%map, slot, k, f)) = 1
                    end do
                end do
            end do
        end if
        if (associated(self%boundary)) then
            allocate (hb(2*self%nm, 2*self%nm))
            call self%boundary%energy_hessian(self%map, hb, st)
            if (st /= SF_OK) return
            do j = 1, 2*self%nm
                gj = sf_map_dof(self%map, self%map%nbasis, mod(j - 1, self%nm) + 1, &
                    merge(SF_R, SF_Z, j <= self%nm))
                do i = 1, 2*self%nm
                    gi = sf_map_dof(self%map, self%map%nbasis, mod(i - 1, self%nm) + 1, &
                        merge(SF_R, SF_Z, i <= self%nm))
                    if (gi >= gj) self%ab(1 + gi - gj, gj) = self%ab(1 + gi - gj, gj) + hb(i, j)
                end do
            end do
            allocate (gdummy(self%n)); gdummy = 0
            call gauge_band(self%ab, gdummy, self%kd, self%tgauge, self%gidx, self%keep, &
                self%border)
        end if
        self%cfac = self%corner
        call dpotrf('L', size(self%cfac, 1), self%cfac, size(self%cfac, 1), info)
        if (info /= 0) return
        self%d = abs(self%ab(1, :))
        ! The basis P of the gauge complement is free up to a rotation, which
        ! round-off picks where pivots of its QR tie. One scale for its
        ! variables, |B|_F/sqrt(keep) of their block, makes the trust region
        ! independent of it.
        if (self%keep > 0 .and. .not. self%slice) then
            block2 = 0
            do j = 1, self%keep
                do i = 1, self%keep
                    gi = max(self%gidx(i), self%gidx(j)); gj = min(self%gidx(i), self%gidx(j))
                    block2 = block2 + self%ab(1 + gi - gj, gj)**2
                end do
            end do
            self%d(self%gidx(:self%keep)) = sqrt(block2/self%keep)
        end if
        self%d = max(self%d, 1.0e-12_dp*maxval(self%d), tiny(1.0_dp))
        self%ab_base = self%ab
        status = OPT_OK
    end subroutine

    subroutine trust_factor(self, shift, positive, status)
        ! B + shift D through the joint band and lambda system: positive
        ! definite exactly when the band factor and the Schur complement are
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        integer :: info, nb
        nb = size(self%border, 2)
        status = OPT_OK
        self%fac = self%ab
        self%fac(1, :) = self%fac(1, :) + shift*self%d
        positive = .false.
        call dpbtrf('L', self%n, self%kd, self%fac, self%kd + 1, info)
        if (info /= 0) return
        self%ay = self%border
        call dpbtrs('L', self%n, self%kd, nb, self%fac, self%kd + 1, self%ay, self%n, info)
        if (info /= 0) return
        self%schur = self%corner
        call dgemm('T', 'N', nb, nb, self%n, -1.0_dp, self%border, self%n, self%ay, self%n, &
            1.0_dp, self%schur, nb)
        call dpotrf('L', nb, self%schur, nb, info)
        positive = info == 0
    end subroutine

    subroutine trust_solve(self, rhs, status)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        real(dp) :: block(size(rhs), 1)
        block(:, 1) = rhs
        call self%solve_many(block, status)
        rhs = block(:, 1)
    end subroutine

    subroutine trust_solve_many(self, rhs, status)
        ! (B + shift D)^-1 rhs: the joint system with no lambda (or chip)
        ! right-hand side
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:, :)
        integer, intent(out) :: status
        real(dp) :: xl(size(self%border, 2), size(rhs, 2))
        integer :: info, nb, nr
        nb = size(xl, 1); nr = size(xl, 2)
        call dpbtrs('L', self%n, self%kd, nr, self%fac, self%kd + 1, rhs, self%n, info)
        call dgemm('T', 'N', nb, nr, self%n, -1.0_dp, self%border, self%n, rhs, self%n, 0.0_dp, xl, nb)
        call dpotrs('L', nb, nr, self%schur, nb, xl, nb, info)
        call dgemm('N', 'N', self%n, nr, nb, -1.0_dp, self%ay, self%n, xl, nb, 1.0_dp, rhs, self%n)
        status = merge(OPT_OK, OPT_FAILED, info == 0)
    end subroutine

    subroutine trust_apply(self, v, bv)
        ! B v = A v - B C^-1 B^T v of the border (reduced Hessian)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        real(dp) :: t(size(self%border, 2))
        integer :: col, row, info
        bv = 0
        do col = 1, self%n
            do row = col, min(self%n, col + self%kd)
                bv(row) = bv(row) + self%ab(1 + row - col, col)*v(col)
                if (row /= col) bv(col) = bv(col) + self%ab(1 + row - col, col)*v(row)
            end do
        end do
        t = matmul(transpose(self%border), v)
        call dpotrs('L', size(t), 1, self%cfac, size(t), t, size(t), info)
        bv = bv - matmul(self%border, t)
    end subroutine

    integer function slice_count(self) result(m)
        ! one constraint per relabelling mode sin(alpha_j), all modes but (0, 0),
        ! which the axis of the angle fixes (sf_map_fix_origin)
        class(sf_trust_problem_t), intent(inout) :: self
        m = 0
        if (self%slice) m = size(self%rows)
    end function

    subroutine slice_fields(self, rt, zt, ha, hb, w)
        ! on the map grid: R_theta, Z_theta of the boundary and the weighted
        ! syntheses A = sum (2/npt) m^4 R_k cos, B = sum (2/npt) m^4 Z_k sin
        class(sf_trust_problem_t), intent(in) :: self
        real(dp), allocatable, intent(out) :: rt(:), zt(:), ha(:), hb(:), w(:)
        real(dp), allocatable :: yr(:), yz(:)
        integer :: npt
        npt = size(self%tc, 1)
        yr = self%map%y(self%map%nbasis, :, SF_R); yz = self%map%y(self%map%nbasis, :, SF_Z)
        w = 2*real(self%map%m, dp)**4/(npt*self%width0)
        rt = -matmul(self%ts, self%map%m*yr); zt = matmul(self%tc, self%map%m*yz)
        ha = matmul(self%tc, w*yr); hb = matmul(self%ts, w*yz)
    end subroutine

    subroutine slice_constraints(self, x, c, status)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: c(:)
        integer, intent(out) :: status
        call to_map(self, x)
        call slice_constraints_map(self, c)
        status = OPT_OK
    end subroutine

    subroutine slice_constraints_map(self, c)
        ! c_j = dM/d eps of the spectral width M = sum m^4 (R^2 + Z^2)/M_0
        ! under theta -> theta + eps sin(alpha_j): 2 sum_q sin alpha_j
        ! (R_theta A + Z_theta B)
        ! For the m = 0 relabellings theta -> theta + eps sin(n nfp phi) M is
        ! stationary to first order (they only rotate power within each m),
        ! so their rows fix the angle origin per plane instead by the linear
        ! polar condition of VMEC's m = 1 constraint, R_(1,n) - R_(1,-n) +
        ! Z_(1,n) - Z_(1,-n) = 0, scaled by |R_(1,0)| + |Z_(1,0)|. The odd modes
        ! of an asymmetric map have + in place of the two minus signs.
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(out) :: c(:)
        real(dp), allocatable :: rt(:), zt(:), ha(:), hb(:), w(:)
        integer :: j, kp, km
        real(dp) :: sc, sign
        call slice_fields(self, rt, zt, ha, hb, w)
        c = 2*matmul(transpose(self%ts(:, self%rows)), rt*ha + zt*hb)
        sc = polar_scale(self)
        do j = 1, size(self%rows)
            if (self%map%m(self%rows(j)) /= 0) cycle
            call polar_modes(self, self%rows(j), kp, km, sign)
            c(j) = 0
            if (kp > 0) c(j) = c(j) + (self%map%y(self%map%nbasis, kp, SF_R) &
                + self%map%y(self%map%nbasis, kp, SF_Z))/sc
            if (km > 0) c(j) = c(j) + sign*(self%map%y(self%map%nbasis, km, SF_R) &
                + self%map%y(self%map%nbasis, km, SF_Z))/sc
        end do
    end subroutine

    real(dp) function polar_scale(self) result(sc)
        class(sf_trust_problem_t), intent(in) :: self
        integer :: k
        sc = 0
        do k = 1, self%nm
            if (self%map%m(k) == 1 .and. self%map%n(k) == 0 .and. self%map%odd(k) == 0) sc = abs(self%yref_r10) + abs(self%yref_z10)
        end do
        sc = max(sc, tiny(1.0_dp))
    end function

    subroutine polar_modes(self, j, kp, km, sign)
        ! the modes (1, n) and (1, -n) of the row of mode j = (0, n), 0 where
        ! absent, and the sign of the second
        class(sf_trust_problem_t), intent(in) :: self
        integer, intent(in) :: j
        integer, intent(out) :: kp, km
        real(dp), intent(out) :: sign
        integer :: k
        kp = 0; km = 0
        sign = merge(-1, 1, self%map%odd(j) == 0)
        do k = 1, self%nm
            if (self%map%m(k) /= 1 .or. self%map%odd(k) /= self%map%odd(j)) cycle
            if (self%map%n(k) == self%map%n(j)) kp = k
            if (self%map%n(k) == -self%map%n(j)) km = k
        end do
    end subroutine

    subroutine slice_jacobian(self, x, a, status)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: a(:, :)
        integer, intent(out) :: status
        call to_map(self, x)
        call slice_jacobian_map(self, a)
        status = OPT_OK
    end subroutine

    subroutine slice_jacobian_map(self, a)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(out) :: a(:, :)
        real(dp), allocatable :: rt(:), zt(:), ha(:), hb(:), w(:), dr(:, :), dz(:, :)
        integer :: i, q, k, fl, l, j, kp, km
        real(dp) :: sign
        call slice_fields(self, rt, zt, ha, hb, w)
        ! d(R_theta A)/dR_l = -m_l sin_l A + R_theta w_l cos_l, likewise for Z
        allocate (dr(size(rt), self%nm), dz(size(rt), self%nm))
        do l = 1, self%nm
            dr(:, l) = -self%map%m(l)*self%ts(:, l)*ha + rt*w(l)*self%tc(:, l)
            dz(:, l) = self%map%m(l)*self%tc(:, l)*hb + zt*w(l)*self%ts(:, l)
        end do
        dr = 2*matmul(transpose(self%ts(:, self%rows)), dr)
        dz = 2*matmul(transpose(self%ts(:, self%rows)), dz)
        ! the polar rows (constant)
        do j = 1, size(self%rows)
            if (self%map%m(self%rows(j)) /= 0) cycle
            call polar_modes(self, self%rows(j), kp, km, sign)
            dr(j, :) = 0; dz(j, :) = 0
            if (kp > 0) then
                dr(j, kp) = 1/polar_scale(self); dz(j, kp) = 1/polar_scale(self)
            end if
            if (km > 0) then
                dr(j, km) = sign/polar_scale(self); dz(j, km) = sign/polar_scale(self)
            end if
        end do
        a = 0
        do i = 1, size(self%gidx)
            q = self%gidx(i) - 1
            k = mod(q, self%nm) + 1
            fl = mod(q/self%nm, self%map%nband) + 1
            if (fl == SF_R) then
                a(:, self%gidx(i)) = dr(:, k)
            else
                a(:, self%gidx(i)) = dz(:, k)
            end if
        end do
    end subroutine

    subroutine slice_curvature(self, mu, rho, status)
        ! The band becomes the Hessian's (ab_base) plus, on the boundary block,
        ! sum_j mu_j hess c_j + rho A^T A: with s(q) =
        ! sum_j mu_j sin alpha_j, H_RR(l, l') = -2 sum s (m_l sin_l w_l' cos_l'
        ! + m_l' sin_l' w_l cos_l) and H_ZZ(l, l') = 2 sum s (m_l cos_l w_l'
        ! sin_l' + m_l' cos_l' w_l sin_l)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: mu(:), rho
        integer, intent(out) :: status
        real(dp), allocatable :: rt(:), zt(:), ha(:), hb(:), w(:), sm(:), p1(:, :), p2(:, :)
        real(dp), allocatable :: hrr(:, :), hzz(:, :), a(:, :), ata(:, :)
        integer :: i, j, gi, gj, ki, kj, fi, fj, l
        status = OPT_OK
        if (.not. self%slice) return
        self%ab = self%ab_base
        allocate (a(size(self%rows), self%n))
        call slice_jacobian_map(self, a)
        ata = rho*matmul(transpose(a(:, self%gidx)), a(:, self%gidx))
        call slice_fields(self, rt, zt, ha, hb, w)
        ! the polar rows are linear: no curvature
        sm = matmul(self%ts(:, self%rows), merge(0.0_dp, mu, self%map%m(self%rows) == 0))
        allocate (p1(size(sm), self%nm), p2(size(sm), self%nm))
        do l = 1, self%nm
            p1(:, l) = sm*self%map%m(l)*self%ts(:, l); p2(:, l) = w(l)*self%tc(:, l)
        end do
        hrr = -2*(matmul(transpose(p1), p2) + matmul(transpose(p2), p1))
        do l = 1, self%nm
            p1(:, l) = sm*self%map%m(l)*self%tc(:, l); p2(:, l) = w(l)*self%ts(:, l)
        end do
        hzz = 2*(matmul(transpose(p1), p2) + matmul(transpose(p2), p1))
        do j = 1, size(self%gidx)
            gj = self%gidx(j); kj = mod(gj - 1, self%nm) + 1
            fj = mod((gj - 1)/self%nm, self%map%nband) + 1
            do i = 1, size(self%gidx)
                gi = self%gidx(i); ki = mod(gi - 1, self%nm) + 1
                fi = mod((gi - 1)/self%nm, self%map%nband) + 1
                if (gi < gj .or. gi - gj > self%kd) cycle
                self%ab(1 + gi - gj, gj) = self%ab(1 + gi - gj, gj) + ata(i, j)
                if (fi /= fj) cycle
                if (fi == SF_R) then
                    self%ab(1 + gi - gj, gj) = self%ab(1 + gi - gj, gj) + hrr(ki, kj)
                else
                    self%ab(1 + gi - gj, gj) = self%ab(1 + gi - gj, gj) + hzz(ki, kj)
                end if
            end do
        end do
    end subroutine

    subroutine slice_retract(self, x, status)
        ! x onto the slice c = 0 by Gauss-Newton projection of the boundary
        ! coefficients, y_b <- y_b - A_b^T (A_b A_b^T)^-1 c with the exact
        ! Jacobian, each step shortened until |c| falls (Armijo); quadratic
        ! near the slice, which makes it a retraction (Absil and Malick 2012)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        integer, intent(out) :: status
        real(dp), allocatable :: c(:), ct(:), a(:, :), ab(:, :), s(:, :), z(:), step(:), xt(:)
        real(dp) :: t
        integer :: it, ls, m, nb, info
        integer, allocatable :: piv(:)
        status = OPT_OK
        if (.not. self%slice) then
            status = 3
            return
        end if
        m = size(self%rows); nb = size(self%gidx)
        allocate (c(m), ct(m), a(m, self%n), ab(m, nb), s(m, m), z(m), step(nb), piv(m))
        call slice_constraints(self, x, c, status)
        do it = 1, 50
            if (norm2(c) <= 1.0e-13_dp) exit
            call slice_jacobian(self, x, a, status)
            ab = a(:, self%gidx)
            s = matmul(ab, transpose(ab)); z = c
            call dgesv(m, 1, s, m, piv, z, m, info)
            if (info /= 0) exit
            step = -matmul(transpose(ab), z)
            t = 1
            do ls = 1, 30
                xt = x
                xt(self%gidx) = xt(self%gidx) + t*step
                call slice_constraints(self, xt, ct, status)
                if (norm2(ct) <= (1 - 1.0e-4_dp*t)*norm2(c)) exit
                t = t/2
            end do
            if (ls > 30) exit
            x = xt; c = ct
        end do
        call to_map(self, x)
        status = merge(OPT_OK, OPT_FAILED, norm2(c) <= 1.0e-10_dp)
    end subroutine

    subroutine trust_scaling(self, d)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = self%d
    end subroutine
end module
