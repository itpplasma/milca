module milca_reduced_mhd_gradient
    ! Derivatives of an eigenvalue lambda of the reduced-MHD pencil on an island
    ! state (docs/reduced-mhd-nn2.md, "Derivatives of a growth rate"). With
    !   R(x) = 0,  (J + lambda M) v = 0,  y^T (J + lambda M) = 0,
    !   S = y^T (J + lambda M) v,  J_0^T w = dS/dx,  J_0 = dR/dx,
    ! a change of the data changes lambda by -(dS - w^T dR)/(y^T M v), where S and R
    ! are taken at fixed x, v and y. J and J_0 may differ in their transport coefficients.
    ! An observable Q(x) of the state alone changes by dQ = -w^T dR, J_0^T w = dQ/dx.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_meridian_feec_n, only: meridian_qgrad
    use fortsparse, only: csc_t, csc_matvec, csc_transpose, sparse_solver_t, &
        sparse_solve_op, sparse_destroy, FORTSPARSE_OP_TRANSPOSE, fortsparse_status_t, &
        status_ok
    use milca_equilibrium_nonnested, only: free_b_field_t
    use milca_nonnested_coupled, only: nc_problem_t, nc_trig, nc_factor_reduced, &
        reduced_system, nc_bootstrap
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_fixed, rm_jacobian, &
        rm_motion_t, rm_pencil
    use milca_reduced_mhd_leaves, only: reduced_rows_vjp, reduced_pencil_vjp
    use milca_shift_invert, only: shift_invert_spectrum
    implicit none
    private
    public :: rm_gradient_t, rm_eigenvalue_gradient, rm_state_gradient

    ! d lambda = sum(background*dB) + sum(wall*dx) + sum(residual*dR)
    !   + sum(steady*dc_0) + sum(transport*dc) + density*drho + gamma*dgamma
    !   + sum(bootstrap*dk)
    ! for changes dB of problem%background, dk of problem%bootstrap, dx of the wall data, dR of the residual at
    ! fixed x (sources), dc_0 and dc of (chi_par, chi_perp, g_par, g_perp) in the state
    ! and in its modes. The same for an observable of the state in place of lambda.
    type :: rm_gradient_t
        complex(dp), allocatable :: background(:, :, :, :), bootstrap(:, :, :, :), wall(:), residual(:)
        complex(dp) :: steady(4) = 0, transport(4) = 0, density = 0, gamma = 0
    end type
contains
    subroutine rm_eigenvalue_gradient(field, state, modes, x, motion, lambda, v, &
            gradient, status)
        ! x solves the problem state, and lambda, v belong to the pencil of modes without
        ! the vorticity as a field.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: state, modes
        real(dp), intent(in) :: x(:)
        type(rm_motion_t), intent(in) :: motion
        complex(dp), intent(in) :: lambda, v(:)
        type(rm_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(csc_t) :: shifted, mass
        type(rm_gradient_t) :: held
        logical, allocatable :: massless(:)
        complex(dp), allocatable :: y(:), slope(:)
        complex(dp) :: norm
        status = 1
        if (motion%vorticity) return
        call rm_pencil(field, modes, x, motion, shifted, mass, massless, status)
        if (status /= 0) return
        call left_vector(shifted, mass, massless, motion%shift, lambda, y, status)
        if (status /= 0) return
        norm = sum(y*merge((0.0_dp, 0.0_dp), cmplx(csc_matvec(mass, real(v)), &
            csc_matvec(mass, aimag(v)), dp), massless))
        call sweep(field, modes, x, y, gradient, slope, status, v, lambda, motion)
        if (status /= 0) return
        call rm_state_gradient(field, state, x, slope, held, status)
        if (status /= 0) return
        gradient%wall = -held%wall/norm
        gradient%residual = -held%residual/norm
        gradient%background = -(gradient%background + held%background)/norm
        gradient%bootstrap = -(gradient%bootstrap + held%bootstrap)/norm
        gradient%steady = -held%steady/norm
        gradient%transport = -gradient%transport/norm
        gradient%density = -gradient%density/norm
        gradient%gamma = -gradient%gamma/norm
    end subroutine

    subroutine rm_state_gradient(field, problem, x, slope, gradient, status)
        ! Derivatives of an observable Q of the state x that solves problem, slope = dQ/dx.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        complex(dp), intent(in) :: slope(:)
        type(rm_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(csc_t) :: full, reduced
        type(sparse_solver_t) :: solver
        type(fortsparse_status_t) :: st
        logical, allocatable :: fixed(:)
        complex(dp), allocatable :: w(:), unused(:)
        real(dp), allocatable :: part(:, :), rhs(:)
        integer :: i, k
        call rm_jacobian(field, problem, x, full, status)
        if (status /= 0) return
        status = 1
        if (size(slope) /= size(x)) return
        fixed = rm_fixed(field)
        call reduced_system(full, fixed, [(i, i=1, size(x))], reduced, status)
        if (status /= 0) return
        call nc_factor_reduced(reduced, solver, status)
        if (status /= 0) return
        allocate (part(size(x), 2), source=0.0_dp)
        do k = 1, 2
            rhs = merge(0.0_dp, merge(real(slope), aimag(slope), k == 1), fixed)
            if (.not. any(abs(rhs) > 0)) cycle
            call sparse_solve_op(solver, rhs, part(:, k), FORTSPARSE_OP_TRANSPOSE, st)
            if (.not. status_ok(st)) status = 1
        end do
        call sparse_destroy(solver)
        if (status /= 0) return
        w = merge((0.0_dp, 0.0_dp), cmplx(part(:, 1), part(:, 2), dp), fixed)
        call sweep(field, problem, x, w, gradient, unused, status)
        if (status /= 0) return
        call csc_transpose(full, reduced, st)
        status = merge(0, 1, status_ok(st))
        if (status /= 0) return
        gradient%wall = merge(slope - cmplx(csc_matvec(reduced, real(w)), &
            csc_matvec(reduced, aimag(w)), dp), (0.0_dp, 0.0_dp), fixed)
        gradient%residual = -w
        gradient%background = -gradient%background
        gradient%bootstrap = -gradient%bootstrap
        gradient%steady = -gradient%transport
        gradient%transport = 0
    end subroutine

    subroutine left_vector(shifted, mass, massless, shift, lambda, y, status)
        type(csc_t), intent(in) :: shifted, mass
        logical, intent(in) :: massless(:)
        real(dp), intent(in) :: shift
        complex(dp), intent(in) :: lambda
        complex(dp), allocatable, intent(out) :: y(:)
        integer, intent(out) :: status
        complex(dp) :: values(4)
        complex(dp), allocatable :: vectors(:, :)
        type(csc_t) :: left, weight
        type(fortsparse_status_t) :: st
        real(dp) :: residuals(4)
        integer :: k
        allocate (vectors(size(massless), size(values)))
        call csc_transpose(shifted, left, st)
        if (status_ok(st)) call csc_transpose(mass, weight, st)
        status = 1
        if (.not. status_ok(st)) return
        call shift_invert_spectrum(left, weight, massless, shift, values, vectors, &
            residuals, status)
        if (status /= 0) return
        k = minloc(abs(values - lambda), 1)
        if (abs(values(k) - lambda) > 1e-6_dp*abs(lambda - shift)) status = 1
        y = vectors(:, k)
    end subroutine

    subroutine sweep(field, problem, x, test, gradient, slope, status, v, lambda, motion)
        ! With v: the derivatives of S = test^T (J + lambda M) v, slope the one in x.
        ! Without v: those of test^T R in the field and the transport coefficients.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        complex(dp), intent(in) :: test(:)
        type(rm_gradient_t), intent(out) :: gradient
        complex(dp), allocatable, intent(out) :: slope(:)
        integer, intent(out) :: status
        complex(dp), intent(in), optional :: v(:), lambda
        type(rm_motion_t), intent(in), optional :: motion
        type(rm_layout_t) :: lay
        complex(dp), allocatable :: background(:, :, :, :), bootstrap(:, :, :, :)
        complex(dp) :: coefficients(6)
        integer :: t, nphi, failure
        status = 1
        if (associated(problem%map)) return ! no derivatives on a mapped domain
        lay = rm_layout(field)
        nphi = 4*lay%modes + 1
        if (problem%nphi > 0) nphi = problem%nphi
        allocate (background(3, nphi, field%fs%nq, field%fs%mm%topology%n_triangles))
        allocate (bootstrap, mold=background)
        allocate (slope(lay%n), source=(0.0_dp, 0.0_dp))
        coefficients = 0; failure = 0
        !$omp parallel do default(shared) private(t) schedule(static) &
        !$omp& reduction(+: slope, coefficients) reduction(max: failure)
        do t = 1, size(background, 4)
            call element(t, slope, coefficients, failure)
        end do
        !$omp end parallel do
        status = failure
        call move_alloc(background, gradient%background)
        call move_alloc(bootstrap, gradient%bootstrap)
        gradient%transport = coefficients(:4)
        gradient%density = coefficients(5); gradient%gamma = coefficients(6)
    contains
        subroutine element(t, slope, coefficients, failure)
            integer, intent(in) :: t
            complex(dp), intent(inout) :: slope(:), coefficients(:)
            integer, intent(inout) :: failure
            real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), basis(4, field%fs%nl0)
            real(dp) :: xq(2), wq, phi, tw(4, lay%nb), a(23), fields(4, 4)
            complex(dp) :: local(field%fs%nl0, lay%nb, 4, 3), rows(4, 4), g(23)
            complex(dp) :: direction(4, 4), at(4, 4), acc(4, lay%nb, 4)
            integer :: dof(field%fs%nl0), q, j, k, bk, st
            dof = field%fs%sp(0)%dof(:, t)
            do k = 1, 4
                do bk = 1, lay%nb
                    associate (first => (k - 1)*lay%nv + (bk - 1)*lay%n0)
                        local(:, bk, k, 1) = x(first + dof)
                        local(:, bk, k, 2) = test(first + dof)
                        if (present(v)) local(:, bk, k, 3) = v(first + dof)
                    end associate
                end do
            end do
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                failure = max(failure, st)
                if (st /= 0) return
                basis(1, :) = val; basis(2, :) = grad(1, :)
                basis(3, :) = val/xq(1); basis(4, :) = grad(2, :)
                acc = 0
                do j = 1, nphi
                    phi = 2*acos(-1.0_dp)*(j - 1)/(nphi*lay%period)
                    call nc_trig(lay%modes, phi, tw(1, :), tw(3, :), lay%period)
                    tw(2, :) = tw(1, :); tw(4, :) = tw(1, :)
                    fields = real(at_point(basis, tw, local(:, :, :, 1)))
                    rows = at_point(basis, tw, local(:, :, :, 2))
                    a = [0.0_dp, 0.0_dp, 0.0_dp, fields(2:4, 1), fields(1, 2), &
                        fields(2:4, 3), fields(2:4, 4), problem%chi_par, problem%chi_perp, &
                        problem%g_par, problem%g_perp, fields(1, 3), 0.0_dp, 0.0_dp, &
                        nc_bootstrap(problem, j, q, t)]
                    if (allocated(problem%background)) a(:3) = problem%background(:, j, q, t)
                    a(2) = a(2) + field%f_vac/xq(1)
                    if (present(v)) then
                        a(19:20) = [motion%density, motion%gamma]
                        direction = at_point(basis, tw, local(:, :, :, 3))
                        g = pencil_slope(a, direction, lambda*direction, rows)
                    else
                        g = cmplx(row_slope(a, real(rows)), row_slope(a, aimag(rows)), dp)
                    end if
                    g = g*wq/nphi
                    background(:, j, q, t) = g(:3); bootstrap(:, j, q, t) = g(21:)
                    coefficients = coefficients + [g(14:17), g(19:20)]
                    at = 0
                    at(2:4, 1) = g(4:6); at(1, 2) = g(7); at(2:4, 3) = g(8:10)
                    at(2:4, 4) = g(11:13); at(1, 3) = g(18)
                    do k = 1, 4
                        acc(:, :, k) = acc(:, :, k) + spread(at(:, k), 2, lay%nb)*tw
                    end do
                end do
                do k = 1, 4
                    do bk = 1, lay%nb
                        associate (first => (k - 1)*lay%nv + (bk - 1)*lay%n0)
                            slope(first + dof) = slope(first + dof) &
                                + matmul(acc(:, bk, k), basis)
                        end associate
                    end do
                end do
            end do
        end subroutine
    end subroutine

    pure function at_point(basis, tw, c) result(f)
        ! (value, d_R, d_phi/R, d_Z) of the four fields.
        real(dp), intent(in) :: basis(:, :), tw(:, :)
        complex(dp), intent(in) :: c(:, :, :)
        complex(dp) :: f(4, 4)
        integer :: k
        do k = 1, 4
            f(:, k) = sum(matmul(basis, c(:, :, k))*tw, 2)
        end do
    end function

    function pencil_slope(a, v, vt, w) result(g)
        ! Derivative of the bilinear form in the point data a, for complex directions v
        ! with time derivatives vt, and tests w.
        real(dp), intent(in) :: a(23)
        complex(dp), intent(in) :: v(4, 4), vt(4, 4), w(4, 4)
        complex(dp) :: g(23)
        g = cmplx(one(real(v), real(vt), real(w)) - one(aimag(v), aimag(vt), aimag(w)), &
            one(real(v), real(vt), aimag(w)) + one(aimag(v), aimag(vt), real(w)), dp)
    contains
        function one(v, vt, w) result(g)
            real(dp), intent(in) :: v(4, 4), vt(4, 4), w(4, 4)
            real(dp) :: g(23), unused(28)
            call reduced_pencil_vjp(a(1), a(2), a(3), a(4), a(5), a(6), a(7), a(8), a(9), &
                a(10), a(11), a(12), a(13), a(14), a(15), a(16), a(17), a(18), a(19), a(20), &
                a(21), a(22), a(23), &
                v(2, 1), v(3, 1), v(4, 1), v(1, 2), v(2, 3), v(3, 3), v(4, 3), v(2, 4), &
                v(3, 4), v(4, 4), v(1, 3), vt(1, 1), vt(1, 3), vt(2, 4), vt(3, 4), vt(4, 4), &
                w(1, 1), w(1, 2), w(2, 2), w(3, 2), w(4, 2), w(1, 3), w(2, 3), w(3, 3), &
                w(4, 3), w(2, 4), w(3, 4), w(4, 4), 1.0_dp, &
                g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), g(9), g(10), g(11), g(12), &
                g(13), g(14), g(15), g(16), g(17), g(18), g(19), g(20), g(21), g(22), g(23), unused(1), &
                unused(2), unused(3), unused(4), unused(5), unused(6), unused(7), unused(8), &
                unused(9), unused(10), unused(11), unused(12), unused(13), unused(14), &
                unused(15), unused(16), unused(17), unused(18), unused(19), unused(20), &
                unused(21), unused(22), unused(23), unused(24), unused(25), unused(26), &
                unused(27), unused(28))
        end function
    end function

    function row_slope(a, w) result(g)
        ! Derivative of the residual rows tested with w in the point data a.
        real(dp), intent(in) :: a(23), w(4, 4)
        real(dp) :: g(23)
        g = 0
        call reduced_rows_vjp(a(1), a(2), a(3), a(4), a(5), a(6), a(7), a(8), a(9), a(10), &
            a(11), a(12), a(13), a(14), a(15), a(16), a(17), a(21), a(22), a(23), w(1, 1), w(1, 2), w(2, 2), &
            w(3, 2), w(4, 2), w(2, 3), w(3, 3), w(4, 3), w(2, 4), w(3, 4), w(4, 4), &
            g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), g(9), g(10), g(11), g(12), &
            g(13), g(14), g(15), g(16), g(17), g(21), g(22), g(23))
    end function
end module milca_reduced_mhd_gradient
