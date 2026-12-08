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
    !! over lambda plus the symmetric part of the boundary stiffness.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_smooth_problem, only: smooth_problem_t, OPT_OK, OPT_DOMAIN, OPT_FAILED
    use fortopt_trust_region, only: trust_region_newton, trust_region_options_t, &
        trust_region_result_t, TR_CONVERGED
    use milca_spline_fourier_map, only: sf_map_t, sf_boundary_force_t, sf_map_dof, &
        sf_map_energy, sf_map_hessian, sf_map_eliminate_lambda, sf_map_fold_check, &
        sf_gauge_basis, gauge_band, SF_OK, SF_R, SF_Z, SF_BAD_INPUT, sf_map_set_gauge, &
        sf_gauge_retract, sf_gauge_quality
    implicit none
    private
    public :: sf_trust_problem_t, sf_trust_init, sf_trust_solve

    type, extends(smooth_problem_t) :: sf_trust_problem_t
        type(sf_map_t) :: map
        class(sf_boundary_force_t), pointer :: boundary => null()
        integer :: n = 0, kd = 0, nm = 0, keep = 0
        ! print the stage at which an evaluation fails
        logical :: talk = .false.
        ! frozen gauge basis tgauge = [P, 0], boundary dofs gidx and their
        ! reference values yref
        real(dp), allocatable :: tgauge(:, :), yref(:)
        integer, allocatable :: gidx(:)
        ! model: band ab (gauge variables), lambda border and corner, the
        ! corner's Cholesky factor; factor of B + shift D with its Schur
        ! complement; D = |diag ab|
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), cfac(:, :)
        real(dp), allocatable :: fac(:, :), ay(:, :), schur(:, :), d(:)
    contains
        procedure :: evaluate => trust_evaluate
        procedure :: hessian => trust_hessian
        procedure :: factor => trust_factor
        procedure :: solve => trust_solve
        procedure :: apply => trust_apply
        procedure :: scaling => trust_scaling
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

    subroutine sf_trust_init(problem, map, boundary, x, status)
        !! The problem at the free boundary of map (harmonic lambda), the
        !! gauge frozen at its boundary, and the start vector x.
        type(sf_trust_problem_t), intent(out) :: problem
        type(sf_map_t), intent(in) :: map
        class(sf_boundary_force_t), target, intent(in) :: boundary
        real(dp), allocatable, intent(out) :: x(:)
        integer, intent(out) :: status
        integer :: slot, f, k
        status = SF_BAD_INPUT
        if (.not. map%harmonic) return
        problem%map = map
        problem%boundary => boundary
        problem%nm = map%nmode
        problem%n = map%nbasis*map%nband*map%nmode
        problem%kd = (map%degree + 1)*map%nband*map%nmode - 1
        call sf_gauge_basis(problem%map, problem%tgauge, problem%gidx, problem%keep)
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
        allocate (problem%ab(problem%kd + 1, problem%n), problem%fac(problem%kd + 1, problem%n))
        allocate (problem%border(problem%n, problem%nm), problem%corner(problem%nm, problem%nm))
        allocate (problem%cfac(problem%nm, problem%nm), problem%schur(problem%nm, problem%nm))
        allocate (problem%ay(problem%n, problem%nm), problem%d(problem%n))
        status = SF_OK
    end subroutine

    subroutine sf_trust_solve(map, boundary, options, result, status, restarts)
        !! Trust-region Newton from map; map holds the solution on return. A
        !! run that ends unconverged after accepted steps is restarted with
        !! the gauge frozen anew and the boundary term rebased, after the
        !! angle is remapped to the reference density (sf_gauge_retract) when
        !! the spacing fell below half of the reference's; restarts counts
        !! them.
        type(sf_map_t), intent(inout) :: map
        class(sf_boundary_force_t), target, intent(inout) :: boundary
        type(trust_region_options_t), intent(in) :: options
        type(trust_region_result_t), intent(out) :: result
        integer, intent(out) :: status
        integer, intent(out), optional :: restarts
        type(sf_trust_problem_t) :: problem
        type(trust_region_result_t) :: part
        real(dp), allocatable :: x(:)
        real(dp) :: quality
        integer :: run, iterations, evaluations, gradients, rejected
        if (.not. allocated(map%gauge_ref)) call sf_map_set_gauge(map)
        iterations = 0; evaluations = 0; gradients = 0; rejected = 0
        if (present(restarts)) restarts = 0
        do run = 1, 20
            call boundary%rebase(map)
            call sf_trust_init(problem, map, boundary, x, status)
            if (status /= SF_OK) return
            problem%talk = options%verbose
            call trust_region_newton(problem, x, options, part)
            call to_map(problem, x)
            call sf_map_eliminate_lambda(problem%map, status)
            map = problem%map
            iterations = iterations + part%iterations; evaluations = evaluations + part%evaluations
            gradients = gradients + part%gradients; rejected = rejected + part%rejected
            if (part%status == TR_CONVERGED) exit
            quality = sf_gauge_quality(map)
            if (options%verbose) print '(a,i0,a,i0,a,f7.3)', '  trust region: run ', run, &
                ' status ', part%status, ', spacing quality ', quality
            ! a run without an accepted step is not repeated
            if (part%rejected >= part%iterations) exit
            if (quality < 0.5_dp) then
                call sf_gauge_retract(map)
                call sf_map_eliminate_lambda(map, status)
                if (status /= SF_OK) exit
            end if
            if (present(restarts)) restarts = restarts + 1
        end do
        result = part
        result%iterations = iterations; result%evaluations = evaluations
        result%gradients = gradients; result%rejected = rejected
    end subroutine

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

    subroutine trust_evaluate(self, x, f, status, g)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f
        integer, intent(out) :: status
        real(dp), intent(out), optional :: g(:)
        real(dp), allocatable :: gy(:, :, :), ge(:)
        real(dp) :: w, e, bound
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
        if (present(g)) then
            allocate (gy(self%map%nbasis, self%nm, 3), ge(2*self%nm))
            call sf_map_energy(self%map, w, st, gradient=gy)
            if (st /= SF_OK) return
            call self%boundary%energy(self%map, e, st, gradient=ge)
        else
            call sf_map_energy(self%map, w, st)
            if (st /= SF_OK) return
            call self%boundary%energy(self%map, e, st)
        end if
        if (st /= SF_OK) then
            if (self%talk) print '(a,i0)', '  trust region: energy or boundary term status ', st
            return
        end if
        f = w + e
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
        integer :: st, i, j, gi, gj, info
        call to_map(self, x)
        status = OPT_FAILED
        call sf_map_eliminate_lambda(self%map, st)
        if (st /= SF_OK) return
        call sf_map_hessian(self%map, self%ab, .false., self%border, self%corner)
        allocate (hb(2*self%nm, 2*self%nm))
        call self%boundary%stiffness(self%map, hb, st)
        if (st /= SF_OK) return
        do j = 1, 2*self%nm
            gj = sf_map_dof(self%map, self%map%nbasis, mod(j - 1, self%nm) + 1, &
                merge(SF_R, SF_Z, j <= self%nm))
            do i = 1, 2*self%nm
                gi = sf_map_dof(self%map, self%map%nbasis, mod(i - 1, self%nm) + 1, &
                    merge(SF_R, SF_Z, i <= self%nm))
                if (gi >= gj) self%ab(1 + gi - gj, gj) = self%ab(1 + gi - gj, gj) &
                    + 0.5_dp*(hb(i, j) + hb(j, i))
            end do
        end do
        allocate (gdummy(self%n)); gdummy = 0
        call gauge_band(self%ab, gdummy, self%kd, self%tgauge, self%gidx, self%keep, self%border)
        self%cfac = self%corner
        call dpotrf('L', self%nm, self%cfac, self%nm, info)
        if (info /= 0) return
        self%d = abs(self%ab(1, :))
        self%d = max(self%d, 1.0e-12_dp*maxval(self%d), tiny(1.0_dp))
        status = OPT_OK
    end subroutine

    subroutine trust_factor(self, shift, positive, status)
        ! B + shift D through the joint band and lambda system: positive
        ! definite exactly when the band factor and the Schur complement are
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: shift
        logical, intent(out) :: positive
        integer, intent(out) :: status
        integer :: info, nm
        nm = self%nm
        status = OPT_OK
        self%fac = self%ab
        self%fac(1, :) = self%fac(1, :) + shift*self%d
        positive = .false.
        call dpbtrf('L', self%n, self%kd, self%fac, self%kd + 1, info)
        if (info /= 0) return
        self%ay = self%border
        call dpbtrs('L', self%n, self%kd, nm, self%fac, self%kd + 1, self%ay, self%n, info)
        if (info /= 0) return
        self%schur = self%corner - matmul(transpose(self%border), self%ay)
        call dpotrf('L', nm, self%schur, nm, info)
        positive = info == 0
    end subroutine

    subroutine trust_solve(self, rhs, status)
        ! (B + shift D)^-1 rhs: the joint system with no lambda right-hand side
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(inout) :: rhs(:)
        integer, intent(out) :: status
        real(dp) :: xl(self%nm)
        integer :: info
        call dpbtrs('L', self%n, self%kd, 1, self%fac, self%kd + 1, rhs, self%n, info)
        xl = -matmul(transpose(self%border), rhs)
        call dpotrs('L', self%nm, 1, self%schur, self%nm, xl, self%nm, info)
        rhs = rhs - matmul(self%ay, xl)
        status = merge(OPT_OK, OPT_FAILED, info == 0)
    end subroutine

    subroutine trust_apply(self, v, bv)
        ! B v = A v - C^-1 terms of the lambda border (reduced Hessian)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: bv(:)
        real(dp) :: t(self%nm)
        integer :: col, row, info
        bv = 0
        do col = 1, self%n
            do row = col, min(self%n, col + self%kd)
                bv(row) = bv(row) + self%ab(1 + row - col, col)*v(col)
                if (row /= col) bv(col) = bv(col) + self%ab(1 + row - col, col)*v(row)
            end do
        end do
        t = matmul(transpose(self%border), v)
        call dpotrs('L', self%nm, 1, self%cfac, self%nm, t, self%nm, info)
        bv = bv - matmul(self%border, t)
    end subroutine

    subroutine trust_scaling(self, d)
        class(sf_trust_problem_t), intent(inout) :: self
        real(dp), intent(out) :: d(:)
        d = self%d
    end subroutine
end module
