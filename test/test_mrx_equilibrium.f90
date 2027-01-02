program test_mrx_equilibrium
    ! Two relaxed regions (docs/equilibrium-mrxmhd.md, gate M2) in the exact
    ! field psi = R J1(k R) cos(l Z), k^2 + l^2 = mu^2, mu = 3, inside the
    ! fixed surface psi = 0.42. With the fluxes of the surface psi = 0.48 and
    ! no pressure, the interface in force balance is that flux surface. Newton
    ! starts from a deformed interface. Every Jacobian column is checked
    ! against central differences of the residual.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_initial, SF_OK, synthesize
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_set_trace, MRX_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, &
        mrx_eq_solve, mrx_eq_circulations, mrx_eq_check, mrx_eq_poincare, MRX_EQ_OK
    implicit none
    ! Static program variables: the internal procedures passed as arguments
    ! then need no trampoline to reach them.
    save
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
    call check_jacobian(eq)
    call mrx_eq_solve(eq, 1e-12_dp, 10, iterations, status, verbose=.true.)
    if (status /= MRX_EQ_OK) error stop 'newton'
    if (iterations > 6) error stop 'newton is not quadratic'
    print '(a,es10.3)', 'max |psi - 0.48| on the interface ', interface_psi_error(eq)
    if (.not. interface_psi_error(eq) < 1e-4_dp) error stop 'interface is not the flux surface'
    call tangent_map()
    call current_constraint()
    call pressure_jump()
    call shifted()
    call interface_resolution()
contains
    subroutine interface_resolution()
        ! Interface displacement resolved to m <= 6, below the field
        ! resolution mpol = 8: 7 unknowns per interface, the exact Jacobian
        ! (also its sin rows without stellarator symmetry), quadratic Newton,
        ! and the interface on the flux surface psi = 0.48.
        type(mrx_equilibrium_t) :: eq6
        real(dp), allocatable :: xa(:, :, :)
        call mrx_eq_init(eq6, 1, mpol, 0, nelem, degree, x, [1.0_dp], [0.0_dp], [mu, mu], &
                         [0.0_dp, 0.0_dp], psi_t, psi_p, status, mint=6)
        if (status /= MRX_EQ_OK) error stop 'init (mint)'
        if (size(eq6%kmode) /= 7) error stop 'interface modes (mint)'
        call check_jacobian(eq6)
        call mrx_eq_solve(eq6, 1e-12_dp, 10, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (mint)'
        if (iterations > 6) error stop 'newton (mint) is not quadratic'
        print '(a,es10.3)', 'mint 6: max |psi - 0.48| on the interface ', interface_psi_error(eq6)
        if (.not. interface_psi_error(eq6) < 1e-4_dp) error stop 'interface (mint) is not the flux surface'
        call mrx_eq_init(eq6, 1, mpol, 0, nelem, degree, x, [1.0_dp], [0.0_dp], [mu, mu], &
                         [0.0_dp, 0.0_dp], psi_t, psi_p, status, mint=6, swept=.true.)
        if (status /= MRX_EQ_OK) error stop 'init (swept)'
        call check_jacobian(eq6)
        call mrx_eq_solve(eq6, 1e-12_dp, 10, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (swept)'
        if (iterations > 6) error stop 'newton (swept) is not quadratic'
        print '(a,es10.3)', 'swept area: max |psi - 0.48| on the interface ', interface_psi_error(eq6)
        if (.not. interface_psi_error(eq6) < 1e-4_dp) error stop 'interface (swept) is not the flux surface'
        allocate (xa(1 + mpol, 4, 2))
        xa = 0
        xa(:, 1:2, :) = x
        call mrx_eq_init(eq6, 1, mpol, 0, nelem, degree, xa, [1.0_dp], [0.0_dp], [mu, mu], &
                         [0.0_dp, 0.0_dp], psi_t, psi_p, status, rsaxis=[0.0_dp], zcaxis=[0.0_dp], mint=6)
        if (status /= MRX_EQ_OK) error stop 'init (mint, asym)'
        call check_jacobian(eq6)
    end subroutine

    subroutine shifted()
        ! The same two regions shifted up by z0 = 0.1 (Z cos (0, 0) = z0, axis
        ! at (1, z0)): without stellarator symmetry the interface must land on
        ! the shifted flux surface psi(R, Z - z0) = 0.48.
        type(mrx_equilibrium_t) :: eq4
        real(dp), allocatable :: xa(:, :, :)
        real(dp), parameter :: z0 = 0.1_dp
        complex(dp) :: c(1 + mpol), grid(4*mpol + 1, 1)
        real(dp) :: r(4*mpol + 1), z(4*mpol + 1), err
        allocate (xa(1 + mpol, 4, 2))
        xa = 0
        xa(:, 1:2, :) = x
        xa(1, 4, :) = z0
        call mrx_eq_init(eq4, 1, mpol, 0, nelem, degree, xa, [1.0_dp], [0.0_dp], [mu, mu], &
                         [0.0_dp, 0.0_dp], psi_t, psi_p, status, rsaxis=[0.0_dp], zcaxis=[z0])
        if (status /= MRX_EQ_OK) error stop 'init (shifted)'
        call check_jacobian(eq4)
        call mrx_eq_solve(eq4, 1e-12_dp, 10, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (shifted)'
        c = eq4%x(:, 1, 1)
        call synthesize(eq4%map(1), c, grid)
        r = real(grid(:, 1))
        c = eq4%x(:, 2, 1)
        call synthesize(eq4%map(1), c, grid)
        z = aimag(grid(:, 1))
        c = eq4%x(:, 4, 1)
        call synthesize(eq4%map(1), c, grid)
        z = z + real(grid(:, 1))
        err = maxval(abs(r*bessel_j1(kr*r)*cos(lz*(z - z0)) - 0.48_dp))
        print '(a,es10.3)', 'shifted: max |psi - 0.48| on the interface ', err
        if (.not. err < 1e-4_dp) error stop 'shifted interface'
    end subroutine


    subroutine pressure_jump()
        ! mu0 p = 0.02 in the core and 0 outside, about 4 % of B^2/2 at the
        ! interface: the interface moves outward until B_out^2 - B_in^2 = 2 p.
        type(mrx_equilibrium_t) :: eq3
        real(dp) :: r0
        call mrx_eq_init(eq3, 1, mpol, 0, nelem, degree, eq%x, [1.0_dp], [0.0_dp], [mu, mu], &
                         [0.02_dp, 0.0_dp], psi_t, psi_p, status)
        if (status /= MRX_EQ_OK) error stop 'init (p)'
        call check_jacobian(eq3)
        call mrx_eq_solve(eq3, 1e-12_dp, 10, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (p)'
        if (iterations > 6) error stop 'newton (p) is not quadratic'
        r0 = sum(eq%x(:, 1, 1))
        print '(a,es11.3)', 'outboard midplane shift of the interface (m) ', sum(eq3%x(:, 1, 1)) - r0
        if (.not. sum(eq3%x(:, 1, 1)) > r0) error stop 'pressure did not push the interface outward'
    end subroutine


    subroutine tangent_map()
        ! Exact tangent of the RK4 field-line map (Greene's residue uses its
        ! trace) against central differences of the same discrete map, for
        ! a line in each region.
        real(dp), parameter :: h = 1e-6_dp, y0(2) = [0.6_dp, 0.4_dp]
        real(dp) :: m(2, 2), fd(2, 2), pp(4, 3), pm(4, 3), y(2), err
        integer :: j, ireg
        do ireg = 1, 2
            call mrx_eq_poincare(eq, ireg, y0(1), y0(2), 3, 40, pp, status, m)
            if (status /= MRX_EQ_OK) error stop 'poincare'
            do j = 1, 2
                y = y0; y(j) = y(j) + h
                call mrx_eq_poincare(eq, ireg, y(1), y(2), 3, 40, pp, status)
                y = y0; y(j) = y(j) - h
                call mrx_eq_poincare(eq, ireg, y(1), y(2), 3, 40, pm, status)
                fd(:, j) = (pp(3:4, 3) - pm(3:4, 3))/(2*h)
            end do
            err = maxval(abs(m - fd))/maxval(abs(m))
            print '(a,i0,a,es10.3,a,4es11.3)', 'region ', ireg, &
                ': tangent map against central differences, max rel. ', err, '  M ', m
            if (.not. err < 1e-7_dp) error stop 'tangent map'
        end do
    end subroutine

    subroutine check_jacobian(e)
        type(mrx_equilibrium_t), intent(inout) :: e
        real(dp) :: err
        call mrx_eq_check(e, 1, 1e-6_dp, err, status)
        print '(a,es10.3)', 'Jacobian against central differences, max rel. ', err
        if (.not. err < 1e-6_dp) error stop 'jacobian'
    end subroutine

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
        call check_jacobian(eq2)
        call mrx_eq_solve(eq2, 1e-12_dp, 15, iterations, status, verbose=.true.)
        if (status /= MRX_EQ_OK) error stop 'newton (c)'
        print '(a,3es13.5)', 'mu and psi_p recovered: ', eq2%mu - mu_ref, eq2%psi_p(2) - pp_ref
        if (.not. maxval(abs(eq2%mu - mu_ref)) < 1e-8_dp) error stop 'mu'
        if (.not. abs(eq2%psi_p(2) - pp_ref) < 1e-8_dp*abs(pp_ref)) error stop 'psi_p'
    end subroutine





    real(dp) function interface_psi_error(e) result(err)
        ! psi of the exact field on the converged interface
        type(mrx_equilibrium_t), intent(in) :: e
        complex(dp) :: c(e%nmode), grid(e%map(1)%ntheta, e%map(1)%nphi)
        real(dp) :: r(e%map(1)%ntheta), z(e%map(1)%ntheta)
        c = e%x(:, 1, 1)
        call synthesize(e%map(1), c, grid)
        r = real(grid(:, 1))
        c = e%x(:, 2, 1)
        call synthesize(e%map(1), c, grid)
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
