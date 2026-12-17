module milca_island_sensitivity
    ! Parameter derivatives of an N-turn periodic orbit z* = M(z*; kappa) of
    ! the field-line map on the section phi0 and of its Greene residue, from
    ! the first- and second-order variational equations along the orbit
    ! (docs/equilibrium-nonnested-nn2.md, "Island orbit derivatives"). The
    ! derivative of B with respect to kappa_p is the field tangents(p). The
    ! Newton iteration that finds z* is not differentiated.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_equilibrium_state, only: field_jet_t, EQ_JET, EQ_BPHI
    use milca_nonnested_leaves, only: fieldline_jet, fieldline_tangent_jet
    use milca_island_leaves, only: poincare_invariants, poincare_invariants_jvp
    use milca_island_diagnostics, only: island_trace_options_t
    use fortnum_ode, only: ode_problem_t, ode_workspace_t, ode_solution_t, &
                           ode_integrate
    use fortnum_ode_cash_karp, only: cash_karp_step
    use fortnum_status, only: fortnum_status_t
    implicit none
    private
    public :: island_orbit_derivative_t, island_orbit_derivative
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: max_newton = 30

    type :: island_orbit_derivative_t
        ! jac = DM_N at x; dx(:, p) = dz*/dkappa_p; djac(:, :, p), dresidue(p)
        ! and ddeterminant(p) are total derivatives along the orbit family.
        real(dp) :: x(2) = 0, jac(2, 2) = 0, closure = huge(1.0_dp)
        real(dp) :: residue = 0, determinant = 0
        real(dp), allocatable :: dx(:, :), djac(:, :, :), dresidue(:), ddeterminant(:)
        integer :: newton_steps = 0
        ! 0: converged; 1: input; 2: trace or domain; 3: unresolved root or
        ! singular DM_N - I (parabolic orbit).
        integer :: status = 1
    end type

    ! Field, parameter tangents and fault flag of the variational
    ! right-hand side; the flag is a pointer because the solvers pass the
    ! context as intent(in).
    type :: variational_context_t
        class(field_jet_t), pointer :: field => null(), tangents(:) => null()
        integer, pointer :: fault => null()
    end type
contains
    subroutine island_orbit_derivative(field, tangents, seed, phi0, turns, opt, report)
        ! Newton on M_N(z) - z with the variational DM_N from seed, then
        !   (DM_N - I) dz*/dkappa = -dM_N/dkappa,
        !   d DM_N/dkappa = D_kappa DM_N + D^2 M_N . dz*/dkappa,
        !   d r/dkappa = -tr(d DM_N/dkappa)/4.
        ! With opt%fixed_steps > 0 these are the exact derivatives of the
        ! discrete Cash-Karp map; adaptive steps give those of the continuous
        ! map within the declared tolerances.
        class(field_jet_t), intent(in) :: field, tangents(:)
        real(dp), intent(in) :: seed(2), phi0
        integer, intent(in) :: turns
        type(island_trace_options_t), intent(in) :: opt
        type(island_orbit_derivative_t), intent(out) :: report
        real(dp), allocatable :: y(:)
        real(dp) :: x(2), a(2, 2), ainv(2, 2), det, hess(2, 2, 2)
        integer :: np, it, p, k, st
        np = size(tangents)
        allocate (report%dx(2, np), report%djac(2, 2, np), report%dresidue(np), &
                  report%ddeterminant(np))
        report%dx = 0; report%djac = 0; report%dresidue = 0; report%ddeterminant = 0
        if (turns < 1 .or. opt%root_tol <= 0 .or. opt%max_step <= 0 .or. &
            opt%rtol <= 0 .or. opt%atol <= 0 .or. opt%fixed_steps < 0) return
        if (.not. all(ieee_is_finite(seed))) return
        x = seed
        do it = 0, max_newton
            call propagate(field, tangents, x, phi0, turns, opt, 0, y, st)
            if (st /= 0) then
                report%status = 2
                return
            end if
            report%x = x; report%closure = norm2(y(1:2) - x)
            report%jac = reshape(y(3:6), [2, 2])
            report%newton_steps = it
            if (report%closure <= opt%root_tol) exit
            a = report%jac - identity()
            det = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1)
            if (abs(det) <= epsilon(1.0_dp)*maxval(abs(a))**2) exit
            x = x - matmul(inverse(a, det), y(1:2) - x)
        end do
        report%status = 3
        if (report%closure > opt%root_tol) return
        call propagate(field, tangents, x, phi0, turns, opt, np, y, st)
        if (st /= 0) then
            report%status = 2
            return
        end if
        report%jac = reshape(y(3:6), [2, 2])
        a = report%jac - identity()
        det = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1)
        if (abs(det) <= epsilon(1.0_dp)*maxval(abs(a))**2) return
        ainv = inverse(a, det)
        hess = reshape(y(7:14), [2, 2, 2])
        call poincare_invariants(report%jac(1, 1), report%jac(1, 2), report%jac(2, 1), &
                                 report%jac(2, 2), report%residue, report%determinant)
        do p = 1, np
            k = 14 + 6*(p - 1)
            report%dx(:, p) = -matmul(ainv, y(k + 1:k + 2))
            report%djac(:, :, p) = reshape(y(k + 3:k + 6), [2, 2]) &
                + hess(:, :, 1)*report%dx(1, p) + hess(:, :, 2)*report%dx(2, p)
            associate (j => report%jac, dj => report%djac(:, :, p))
                call poincare_invariants_jvp(j(1, 1), j(1, 2), j(2, 1), j(2, 2), &
                    dj(1, 1), dj(1, 2), dj(2, 1), dj(2, 2), report%dresidue(p), &
                    report%ddeterminant(p))
            end associate
        end do
        report%status = 0
    end subroutine

    subroutine propagate(field, tangents, x, phi0, turns, opt, np, y, status)
        ! y = (z, Phi, [H, (s, G) for each parameter]) after turns turns:
        ! Phi = Dz M, H = D^2 M, s = d_kappa M, G = d_kappa Dz M, all at fixed
        ! start x; np = 0 integrates z and Phi only.
        class(field_jet_t), intent(in), target :: field, tangents(:)
        real(dp), intent(in) :: x(2), phi0
        integer, intent(in) :: turns, np
        type(island_trace_options_t), intent(in) :: opt
        real(dp), allocatable, intent(out) :: y(:)
        integer, intent(out) :: status
        type(ode_problem_t) :: problem
        type(ode_workspace_t) :: work
        type(ode_solution_t) :: sol
        type(fortnum_status_t) :: stat
        real(dp), allocatable :: k1(:), k2(:), k3(:), k4(:), k5(:), k6(:), tmp(:), &
                                 next(:), err(:)
        real(dp) :: h
        integer :: n, j, count, nfev
        ! volatile: written through the context, which the solvers take
        ! intent(in), so gfortran would keep the value from before the call.
        integer, target, volatile :: fault
        type(variational_context_t) :: context
        context%field => field; context%tangents => tangents; context%fault => fault
        n = 6
        if (np > 0) n = 14 + 6*np
        allocate (y(n))
        y = 0; y(1:2) = x; y(3) = 1; y(6) = 1
        fault = 0; status = 2
        if (opt%fixed_steps > 0) then
            allocate (k1(n), k2(n), k3(n), k4(n), k5(n), k6(n), tmp(n), next(n), err(n))
            count = turns*opt%fixed_steps
            h = 2*pi*turns/count; nfev = 0
            do j = 1, count
                call cash_karp_step(variational_rhs, phi0 + h*(j - 1), y, h, .false., &
                                    k1, k2, k3, k4, k5, k6, tmp, next, err, nfev, context)
                if (fault /= 0) return
                y = next
            end do
        else
            problem%rhs => variational_rhs
            problem%t0 = phi0; problem%t1 = phi0 + 2*pi*turns
            problem%y0 = y; problem%rtol = opt%rtol; problem%atol = opt%atol
            problem%hmax = opt%max_step; problem%max_steps = opt%max_steps
            call ode_integrate(problem, work, sol, stat, context)
            if (stat%code /= 0 .or. fault /= 0) return
            y = sol%y(:, size(sol%t))
        end if
        if (all(ieee_is_finite(y))) status = 0
    end subroutine

    subroutine variational_rhs(t, u, du, ctx)
        real(dp), intent(in) :: t, u(:)
        real(dp), intent(out) :: du(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: b(3, EQ_JET), tb(3, EQ_JET), v(2), dv(2, 2), d2v(2, 2, 2)
        real(dp) :: phi(2, 2), hs(2, 2, 2), s(2), g(2, 2), w(2), dw(2, 2)
        real(dp) :: point(3)
        integer :: p, k, j, m, st
        select type (ctx)
        type is (variational_context_t)
            du = 0
            if (ctx%fault /= 0) return
            point = [u(1), u(2), t]
            call ctx%field%jet(point, b, st)
            if (st /= 0 .or. u(1) <= 0 .or. abs(b(EQ_BPHI, 1)) <= tiny(1.0_dp)) then
                ctx%fault = 1
                return
            end if
            call fieldline_jet(u(1), b(1, 1), b(2, 1), b(3, 1), 0.0_dp, b(1, 2), &
                b(2, 2), b(3, 2), b(1, 3), b(2, 3), b(3, 3), b(1, 4), b(2, 4), &
                b(3, 4), b(1, 5), b(2, 5), b(3, 5), b(1, 6), b(2, 6), b(3, 6), &
                v(1), v(2), dv(1, 1), dv(2, 1), dv(1, 2), dv(2, 2), d2v(1, 1, 1), &
                d2v(2, 1, 1), d2v(1, 1, 2), d2v(2, 1, 2), d2v(1, 2, 2), d2v(2, 2, 2))
            d2v(:, 2, 1) = d2v(:, 1, 2)
            phi = reshape(u(3:6), [2, 2])
            du(1:2) = v
            du(3:6) = reshape(matmul(dv, phi), [4])
            if (size(u) == 6) return
            hs = reshape(u(7:14), [2, 2, 2])
            do k = 1, 2
                do j = 1, 2
                    w = matmul(dv, hs(:, j, k))
                    do m = 1, 2
                        w = w + matmul(d2v(:, :, m), phi(:, j))*phi(m, k)
                    end do
                    du(7 + 2*(j - 1) + 4*(k - 1):8 + 2*(j - 1) + 4*(k - 1)) = w
                end do
            end do
            do p = 1, size(ctx%tangents)
                k = 14 + 6*(p - 1)
                call ctx%tangents(p)%jet(point, tb, st)
                if (st /= 0) then
                    ctx%fault = 1
                    return
                end if
                call fieldline_tangent_jet(u(1), b(1, 1), b(2, 1), b(3, 1), 0.0_dp, &
                    b(1, 2), b(2, 2), b(3, 2), b(1, 3), b(2, 3), b(3, 3), tb(1, 1), &
                    tb(2, 1), tb(3, 1), tb(1, 2), tb(2, 2), tb(3, 2), tb(1, 3), &
                    tb(2, 3), tb(3, 3), w(1), w(2), dw(1, 1), dw(2, 1), dw(1, 2), dw(2, 2))
                s = u(k + 1:k + 2); g = reshape(u(k + 3:k + 6), [2, 2])
                du(k + 1:k + 2) = matmul(dv, s) + w
                du(k + 3:k + 6) = reshape(matmul(dv, g) + matmul(d2v(:, :, 1)*s(1) &
                    + d2v(:, :, 2)*s(2) + dw, phi), [4])
            end do
        end select
    end subroutine

    pure function identity() result(e)
        real(dp) :: e(2, 2)
        e = reshape([1, 0, 0, 1], [2, 2])
    end function

    pure function inverse(a, det) result(b)
        real(dp), intent(in) :: a(2, 2), det
        real(dp) :: b(2, 2)
        b = reshape([a(2, 2), -a(2, 1), -a(1, 2), a(1, 1)], [2, 2])/det
    end function
end module
