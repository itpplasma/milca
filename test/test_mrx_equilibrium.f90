program test_mrx_equilibrium
    ! Two relaxed regions (docs/equilibrium-mrxmhd.md, gate M2) in the exact
    ! field psi = R J1(k R) cos(l Z), k^2 + l^2 = mu^2, mu = 3, inside the
    ! fixed surface psi = 0.42. With the fluxes of the surface psi = 0.48 and
    ! no pressure, the interface in force balance is that flux surface. Newton
    ! starts from a deformed interface; the Jacobian is checked against
    ! central differences of the residual.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_initial, SF_OK, synthesize
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_set_trace, MRX_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, &
        mrx_eq_jacobian, mrx_eq_solve, mrx_eq_circulations, MRX_EQ_OK
    implicit none
    real(dp), parameter :: mu = 3, kr = 2.404825557695773_dp, pi = acos(-1.0_dp)
    integer, parameter :: mpol = 8, nelem = 8, degree = 3, msurf = 16
    real(dp) :: lz, core(4, 0:0, 0:msurf), edge(4, 0:0, 0:msurf), psi_t(2), psi_p(2)
    real(dp), allocatable :: x(:, :, :)
    type(mrx_equilibrium_t) :: eq
    integer :: status, iterations
    lz = sqrt(mu**2 - kr**2)
    call flux_surface(0.48_dp, core)
    call flux_surface(0.42_dp, edge)
    call exact_fluxes(psi_t, psi_p)
    print '(a,4es13.5)', 'fluxes ', psi_t, psi_p
    allocate (x(1 + mpol, 2, 2))
    x(:, :, 1) = coefficients(core)
    x(:, :, 2) = coefficients(edge)
    ! deformed start: shifted and less elongated interface
    x(1, 1, 1) = x(1, 1, 1) + 0.01_dp
    x(3, 1, 1) = 0.8_dp*x(3, 1, 1)
    call mrx_eq_init(eq, 1, mpol, 0, nelem, degree, x, [1.0_dp], [0.0_dp], [mu, mu], &
                     [0.0_dp, 0.0_dp], psi_t, psi_p, status)
    if (status /= MRX_EQ_OK) error stop 'init'
    call check_jacobian()
    call mrx_eq_solve(eq, 1e-12_dp, 10, iterations, status, verbose=.true.)
    if (status /= MRX_EQ_OK) error stop 'newton'
    if (iterations > 6) error stop 'newton is not quadratic'
    print '(a,es10.3)', 'max |psi - 0.48| on the interface ', interface_psi_error()
    if (.not. interface_psi_error() < 1e-4_dp) error stop 'interface is not the flux surface'
    call current_constraint()
contains
    subroutine current_constraint()
        ! Constraint (c): the circulations of the solution above are the
        ! targets; mu and psi_p start wrong and are recovered with the interface.
        type(mrx_equilibrium_t) :: eq2
        real(dp) :: c_out(2), c_in(2), mu_ref(2), pp_ref
        mu_ref = eq%mu; pp_ref = eq%psi_p(2)
        call mrx_eq_circulations(eq, c_out, c_in, status)
        print '(a,4es13.5)', 'circulations ', c_out, c_in
        call mrx_eq_init(eq2, 1, mpol, 0, nelem, degree, x, [1.0_dp], [0.0_dp], [2.8_dp, 3.2_dp], &
                         [0.0_dp, 0.0_dp], psi_t, [0.0_dp, 0.9_dp*pp_ref], status, c_out=c_out, c_in=c_in)
        if (status /= MRX_EQ_OK) error stop 'init (c)'
        call check_jacobian_c(eq2)
        call mrx_eq_solve(eq2, 1e-12_dp, 15, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (c)'
        print '(a,3es13.5)', 'mu and psi_p recovered: ', eq2%mu - mu_ref, eq2%psi_p(2) - pp_ref
        if (.not. maxval(abs(eq2%mu - mu_ref)) < 1e-8_dp) error stop 'mu'
        if (.not. abs(eq2%psi_p(2) - pp_ref) < 1e-8_dp*abs(pp_ref)) error stop 'psi_p'
    end subroutine

    subroutine check_jacobian_c(e2)
        ! mu and psi_p columns against central differences
        type(mrx_equilibrium_t), intent(inout) :: e2
        type(mrx_equilibrium_t) :: tmp
        real(dp), allocatable :: jac(:, :), rp(:), rm(:)
        real(dp), parameter :: h = 1e-6_dp
        real(dp) :: err, mu1(2), pp1(2)
        integer :: n, c, base
        n = 2*e2%nmode - 1 + 3
        base = 2*e2%nmode - 1
        allocate (jac(n, n), rp(n), rm(n))
        call mrx_eq_jacobian(e2, jac, status)
        err = 0
        do c = base + 1, n
            mu1 = e2%mu; pp1 = e2%psi_p
            if (c <= base + 2) then
                mu1(c - base) = mu1(c - base) + h
            else
                pp1(2) = pp1(2) + h
            end if
            call reinit_c(tmp, e2, mu1, pp1, rp)
            mu1 = e2%mu; pp1 = e2%psi_p
            if (c <= base + 2) then
                mu1(c - base) = mu1(c - base) - h
            else
                pp1(2) = pp1(2) - h
            end if
            call reinit_c(tmp, e2, mu1, pp1, rm)
            err = max(err, maxval(abs((rp - rm)/(2*h) - jac(:, c)))/maxval(abs(jac(:, c))))
        end do
        print '(a,es10.3)', 'mu, psi_p columns against central differences, max rel. ', err
        if (.not. err < 1e-6_dp) error stop 'jacobian (c)'
    end subroutine

    subroutine reinit_c(tmp, e2, mu1, pp1, res)
        type(mrx_equilibrium_t), intent(inout) :: tmp
        type(mrx_equilibrium_t), intent(in) :: e2
        real(dp), intent(in) :: mu1(:), pp1(:)
        real(dp), intent(out) :: res(:)
        call mrx_eq_init(tmp, 1, mpol, 0, nelem, degree, e2%x, [1.0_dp], [0.0_dp], mu1, &
                         [0.0_dp, 0.0_dp], psi_t, pp1, status, c_out=e2%c_out, c_in=e2%c_in)
        tmp%scale = e2%scale; tmp%cscale = e2%cscale
        call mrx_eq_residual(tmp, res, status)
    end subroutine

    subroutine check_jacobian()
        real(dp), allocatable :: jac(:, :), rp(:), rm(:), x0(:, :, :)
        real(dp), parameter :: h = 1e-6_dp
        integer :: n, c, k
        real(dp) :: err
        type(mrx_equilibrium_t) :: tmp
        n = 2*eq%nmode - 1
        allocate (jac(n, n), rp(n), rm(n))
        call mrx_eq_jacobian(eq, jac, status)
        if (status /= MRX_EQ_OK) error stop 'jacobian'
        err = 0
        do c = 1, n, 3
            k = merge(c, c - eq%nmode + 1, c <= eq%nmode)
            x0 = eq%x
            x0(k, merge(1, 2, c <= eq%nmode), 1) = x0(k, merge(1, 2, c <= eq%nmode), 1) + h
            call reinit(tmp, x0, rp)
            x0(k, merge(1, 2, c <= eq%nmode), 1) = x0(k, merge(1, 2, c <= eq%nmode), 1) - 2*h
            call reinit(tmp, x0, rm)
            err = max(err, maxval(abs((rp - rm)/(2*h) - jac(:, c)))/maxval(abs(jac)))
        end do
        print '(a,es10.3)', 'Jacobian against central differences, max rel. ', err
        if (.not. err < 1e-6_dp) error stop 'jacobian'
    end subroutine

    subroutine reinit(tmp, xx, res)
        ! residual at xx with the force scale of eq
        type(mrx_equilibrium_t), intent(inout) :: tmp
        real(dp), intent(in) :: xx(:, :, :)
        real(dp), intent(out) :: res(:)
        call mrx_eq_init(tmp, 1, mpol, 0, nelem, degree, xx, [1.0_dp], [0.0_dp], [mu, mu], &
                         [0.0_dp, 0.0_dp], psi_t, psi_p, status)
        tmp%scale = eq%scale
        call mrx_eq_residual(tmp, res, status)
    end subroutine

    real(dp) function interface_psi_error() result(err)
        ! psi of the exact field on the converged interface
        complex(dp) :: c(eq%nmode), grid(eq%map(1)%ntheta, eq%map(1)%nphi)
        real(dp) :: r(eq%map(1)%ntheta), z(eq%map(1)%ntheta)
        c = eq%x(:, 1, 1)
        call synthesize(eq%map(1), c, grid)
        r = real(grid(:, 1))
        c = eq%x(:, 2, 1)
        call synthesize(eq%map(1), c, grid)
        z = aimag(grid(:, 1))
        err = maxval(abs(r*bessel_j1(kr*r)*cos(lz*z) - 0.48_dp))
    end function

    function coefficients(bnd) result(c)
        real(dp), intent(in) :: bnd(4, 0:0, 0:msurf)
        real(dp) :: c(1 + mpol, 2)
        c(:, 1) = bnd(1, 0, 0:mpol)
        c(:, 2) = bnd(4, 0, 0:mpol)
    end function

    subroutine exact_fluxes(pt, pp)
        ! 2 pi [A_theta,00] and -2 pi [A_phi,00] of A = B/mu across each region
        real(dp), intent(out) :: pt(2), pp(2)
        type(sf_map_t) :: map
        type(mrx_region_t) :: reg
        real(dp) :: a_in(2), a_out(2)
        call sf_map_init(map, 1, msurf, 0, nelem, degree, 0, 0, 0, status, annulus=.true.)
        call sf_map_set_boundary(map, edge, 0, status)
        call sf_map_set_boundary(map, core, 0, status, inner=.true.)
        call sf_map_initial(map, [0.0_dp], [0.0_dp], status)
        call mrx_init(reg, map, status)
        call mrx_set_trace(reg, map, beltrami_a, status)
        call mrx_set_trace(reg, map, beltrami_a, status, inner=.true.)
        a_in = reg%y(1, 1, :); a_out = reg%y(reg%nbasis, 1, :)
        pt = 2*pi*[a_in(1), a_out(1) - a_in(1)]
        pp = -2*pi*[0.0_dp, a_out(2) - a_in(2)]
    end subroutine

    subroutine beltrami_a(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        a = [lz*bessel_j1(kr*x(1))*sin(lz*x(3)), mu*bessel_j1(kr*x(1))*cos(lz*x(3)), &
             kr*bessel_j0(kr*x(1))*cos(lz*x(3))]/mu
    end subroutine

    subroutine flux_surface(psi, bnd)
        real(dp), intent(in) :: psi
        real(dp), intent(out) :: bnd(4, 0:0, 0:msurf)
        integer, parameter :: nt = 512
        real(dp) :: t(nt), lo, hi, d, r(nt), z(nt)
        integer :: j, it, m
        t = [(2*pi*(j - 1)/nt, j=1, nt)]
        do j = 1, nt
            lo = 0; hi = 0.9_dp
            do it = 1, 200
                d = (lo + hi)/2
                if ((1 + d*cos(t(j)))*bessel_j1(kr*(1 + d*cos(t(j))))*cos(lz*d*sin(t(j))) > psi) then
                    lo = d
                else
                    hi = d
                end if
            end do
            r(j) = 1 + d*cos(t(j)); z(j) = d*sin(t(j))
        end do
        bnd = 0
        do m = 0, msurf
            bnd(1, 0, m) = sum(r*cos(m*t))*merge(1, 2, m == 0)/nt
            bnd(4, 0, m) = sum(z*sin(m*t))*2/nt
        end do
    end subroutine
end program test_mrx_equilibrium
