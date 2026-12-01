module milca_mrx_equilibrium
    ! Multi-region relaxed equilibrium (docs/equilibrium-mrxmhd.md): N
    ! Beltrami regions on spline-Fourier maps, region 1 around a fixed axis
    ! curve, region i > 1 the annulus between interfaces i - 1 and i, the
    ! outermost surface fixed. Newton on the interface coefficients x solves
    !   f_i = [[p + B^2/2]] = 0 (cos modes),  g_i = 0 (sin modes, angle),
    ! with the exact Jacobian: every column is the shape response of the two
    ! regions next to the moved interface from their kept LU factors.
    ! Constraint (a): mu, toroidal and poloidal flux and pressure per region.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_initial, SF_OK, &
        sf_analyse => analyse, sf_synthesize => synthesize
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_solve, mrx_set_fluxes, &
        mrx_shape_action, mrx_response, mrx_surface_field_jvp, MRX_OK
    use milca_mrx_beltrami_leaves, only: mrx_angle, mrx_angle_jvp
    implicit none
    private
    public :: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, mrx_eq_jacobian, mrx_eq_solve
    integer, parameter, public :: MRX_EQ_OK = 0, MRX_EQ_BAD_INPUT = 1, MRX_EQ_FAILED = 2, &
        MRX_EQ_NOT_CONVERGED = 3

    type :: mrx_equilibrium_t
        integer :: nreg = 0, nmode = 0
        type(sf_map_t), allocatable :: map(:)
        type(mrx_region_t), allocatable :: reg(:)
        ! per region: mu, pressure (mu0 p), toroidal and poloidal flux
        real(dp), allocatable :: mu(:), pres(:), psi_t(:), psi_p(:)
        ! fixed axis curve of region 1 (cos R, sin Z coefficients in n)
        real(dp), allocatable :: raxis(:), zaxis(:)
        ! surfaces x(mode, R:Z, i), i = 1..nreg; x(:, :, nreg) is fixed
        real(dp), allocatable :: x(:, :, :)
        ! force residual max |f|/<B^2/2> after the last evaluation; the
        ! normalisation <B^2/2> per interface is frozen at the initial state
        real(dp) :: force = 0
        real(dp), allocatable :: scale(:)
    end type
contains
    subroutine mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, mu, pres, &
                           psi_t, psi_p, status)
        type(mrx_equilibrium_t), intent(out) :: eq
        integer, intent(in) :: nfp, mpol, ntor, nelem, degree
        real(dp), intent(in) :: x(:, :, :), raxis(0:), zaxis(0:), mu(:), pres(:), psi_t(:), psi_p(:)
        integer, intent(out) :: status
        integer :: i
        status = MRX_EQ_BAD_INPUT
        eq%nreg = size(x, 3)
        if (eq%nreg < 1 .or. any([size(mu), size(pres), size(psi_t), size(psi_p)] /= eq%nreg)) return
        allocate (eq%map(eq%nreg), eq%reg(eq%nreg))
        do i = 1, eq%nreg
            call sf_map_init(eq%map(i), nfp, mpol, ntor, nelem, degree, 0, 0, 0, status, &
                             annulus=i > 1)
            if (status /= SF_OK) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
        end do
        eq%nmode = eq%map(1)%nmode
        if (size(x, 1) /= eq%nmode .or. size(x, 2) /= 2) then
            status = MRX_EQ_BAD_INPUT
            return
        end if
        eq%x = x
        eq%raxis = raxis; eq%zaxis = zaxis
        eq%mu = mu; eq%pres = pres; eq%psi_t = psi_t; eq%psi_p = psi_p
        call rebuild(eq, status)
        if (status /= MRX_EQ_OK) return
        call freeze_scale(eq, status)
    end subroutine

    subroutine freeze_scale(eq, status)
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :, :), db(:, :, :), dy(:, :, :)
        integer :: j
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), dy(m%nbasis, m%nmode, 2))
        end associate
        allocate (eq%scale(max(eq%nreg - 1, 1)))
        eq%scale = 1
        dy = 0
        do j = 1, eq%nreg - 1
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            eq%scale(j) = sum(b**2)/(2*size(b, 1)*size(b, 2))
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine rebuild(eq, status)
        ! Maps from the surfaces, region matrices and fields.
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(out) :: status
        integer :: i
        do i = 1, eq%nreg
            call surface_map(eq, i, eq%x(:, :, max(i - 1, 1)), eq%x(:, :, i), eq%map(i), status)
            if (status /= MRX_EQ_OK) return
            call mrx_init(eq%reg(i), eq%map(i), status)
            if (status /= MRX_OK) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
            call mrx_set_fluxes(eq%reg(i), eq%psi_t(i), eq%psi_p(i))
            call mrx_solve(eq%reg(i), eq%mu(i), status)
            if (status /= MRX_OK) then
                status = MRX_EQ_FAILED
                return
            end if
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine surface_map(eq, i, inner, outer, map, status, linear)
        ! Map of region i from its surfaces. The map is linear in them, so
        ! linear (zero axis) gives its derivative along (inner, outer).
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: i
        real(dp), intent(in) :: inner(:, :), outer(:, :)
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        logical, intent(in), optional :: linear
        real(dp) :: ra(0:size(eq%raxis) - 1), za(0:size(eq%zaxis) - 1)
        ra = eq%raxis; za = eq%zaxis
        if (present(linear)) then
            if (linear) then
                ra = 0; za = 0
            end if
        end if
        map%y = 0
        map%y(map%nbasis, :, 1:2) = outer
        if (i > 1) map%y(1, :, 1:2) = inner
        call sf_map_initial(map, ra, za, status)
        status = merge(MRX_EQ_OK, MRX_EQ_BAD_INPUT, status == SF_OK)
    end subroutine

    integer function nunk(eq)
        ! unknowns per interface: R cos modes and Z sin modes without (0, 0)
        type(mrx_equilibrium_t), intent(in) :: eq
        nunk = 2*eq%nmode - 1
    end function

    subroutine mrx_eq_residual(eq, res, status)
        ! res = (f_i cos coefficients, g_i sin coefficients) per interface,
        ! f in units of <B^2/2> on the interface.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: res(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b1(:, :, :), b2(:, :, :), db(:, :, :), g(:, :), dy(:, :, :)
        real(dp), allocatable :: f(:, :), zero(:, :, :)
        integer :: j, o
        associate (m => eq%map(1))
            allocate (b1(m%ntheta, m%nphi, 3), b2(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3))
            allocate (f(m%ntheta, m%nphi), g(m%ntheta, m%nphi))
            allocate (zero(m%nbasis, m%nmode, 2), dy(m%nbasis, m%nmode, 2))
        end associate
        zero = 0; dy = 0
        eq%force = 0
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, zero, dy, b1, db, status)
            if (status /= MRX_OK) return
            call mrx_surface_field_jvp(eq%reg(j + 1), eq%map(j + 1), 0.0_dp, zero, dy, b2, db, status)
            if (status /= MRX_OK) return
            f = (eq%pres(j + 1) + sum(b2**2, 3)/2 - eq%pres(j) - sum(b1**2, 3)/2)/eq%scale(j)
            eq%force = max(eq%force, maxval(abs(f)))
            call project(eq%map(1), f, .true., res(o + 1:o + eq%nmode))
            call angle(eq%map(1), eq%x(:, :, j), eq%x(:, :, j)*0, g)
            call project(eq%map(1), g, .false., res(o + eq%nmode + 1:o + nunk(eq)))
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_jacobian(eq, jac, status)
        ! jac(:, c) = d res/d x_c, exact: the shape response of the regions
        ! next to the interface of x_c and the tangent of the angle condition.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: jac(:, :)
        integer, intent(out) :: status
        type(sf_map_t) :: dmap
        real(dp), allocatable :: r(:), dy(:, :, :), b(:, :, :), db(:, :, :), dx(:, :)
        real(dp), allocatable :: df(:, :, :), g(:, :)
        integer :: j, c, comp, k, side, ireg, iface, o
        real(dp) :: rho
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3))
            allocate (df(m%ntheta, m%nphi, eq%nreg), g(m%ntheta, m%nphi), dx(eq%nmode, 2))
            allocate (dy(m%nbasis, m%nmode, 2))
        end associate
        jac = 0
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            do c = 1, nunk(eq)
                comp = merge(1, 2, c <= eq%nmode)
                k = merge(c, c - eq%nmode + 1, c <= eq%nmode)
                dx = 0
                dx(k, comp) = 1
                df = 0
                ! region j has interface j outside, region j + 1 inside
                do side = 0, 1
                    ireg = j + side
                    dmap = eq%map(ireg)
                    if (side == 0) then
                        call surface_map(eq, ireg, dx*0, dx, dmap, status, linear=.true.)
                    else
                        call surface_map(eq, ireg, dx, dx*0, dmap, status, linear=.true.)
                    end if
                    if (status /= MRX_EQ_OK) return
                    allocate (r(eq%reg(ireg)%ndof))
                    call mrx_shape_action(eq%reg(ireg), eq%map(ireg), dmap%y, r)
                    call mrx_response(eq%reg(ireg), r, dy, status)
                    deallocate (r)
                    if (status /= MRX_OK) then
                        status = MRX_EQ_FAILED
                        return
                    end if
                    ! the two surfaces of region ireg: interfaces ireg - 1 and ireg
                    do iface = ireg - 1, ireg
                        if (iface < 1 .or. iface > eq%nreg - 1) cycle
                        rho = merge(1.0_dp, 0.0_dp, iface == ireg)
                        call mrx_surface_field_jvp(eq%reg(ireg), eq%map(ireg), rho, dmap%y, dy, &
                                                   b, db, status)
                        if (status /= MRX_OK) return
                        ! B^2/2 outside the interface counts +, inside -
                        df(:, :, iface) = df(:, :, iface) + merge(-1, 1, iface == ireg) &
                            *sum(b*db, 3)/eq%scale(iface)
                    end do
                end do
                do iface = max(1, j - 1), min(eq%nreg - 1, j + 1)
                    call project(eq%map(1), df(:, :, iface), .true., &
                                 jac((iface - 1)*nunk(eq) + 1:(iface - 1)*nunk(eq) + eq%nmode, o + c))
                end do
                call angle(eq%map(1), eq%x(:, :, j), dx, g)
                call project(eq%map(1), g, .false., jac(o + eq%nmode + 1:o + nunk(eq), o + c))
            end do
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_solve(eq, tol, max_iter, iterations, status, verbose)
        ! Newton with backtracking on |res| until every resolved coefficient of
        ! f/<B^2/2> and of the angle condition is at most tol. eq%force, the
        ! pointwise max |f|/<B^2/2>, also contains the unresolved harmonics
        ! and is the discretisation error of the balance, not a stop criterion.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_iter
        integer, intent(out) :: iterations, status
        logical, intent(in), optional :: verbose
        real(dp), allocatable :: res(:), trial(:), jac(:, :), step(:, :), x0(:, :, :)
        integer, allocatable :: piv(:)
        real(dp) :: norm0, t
        integer :: n, it, info, j, ls
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine
        end interface
        n = (eq%nreg - 1)*nunk(eq)
        allocate (res(n), trial(n), jac(n, n), step(n, 1), piv(n))
        iterations = 0
        call mrx_eq_residual(eq, res, status)
        if (status /= MRX_EQ_OK) return
        do it = 1, max_iter
            if (present(verbose)) then
                if (verbose) print '(a,i3,a,es10.3,a,es10.3)', 'mrx newton ', it - 1, &
                    '  max resolved ', maxval(abs(res)), '  pointwise max|f|/<B^2/2> ', eq%force
            end if
            if (maxval(abs(res)) <= tol) then
                status = MRX_EQ_OK
                return
            end if
            call mrx_eq_jacobian(eq, jac, status)
            if (status /= MRX_EQ_OK) return
            step(:, 1) = -res
            call dgesv(n, 1, jac, n, piv, step, n, info)
            if (info /= 0) then
                status = MRX_EQ_FAILED
                return
            end if
            norm0 = norm2(res)
            x0 = eq%x
            t = 1
            do ls = 1, 20
                eq%x = x0
                do j = 1, eq%nreg - 1
                    eq%x(:, 1, j) = x0(:, 1, j) + t*step((j - 1)*nunk(eq) + 1:(j - 1)*nunk(eq) + eq%nmode, 1)
                    eq%x(2:, 2, j) = x0(2:, 2, j) + t*step((j - 1)*nunk(eq) + eq%nmode + 1:j*nunk(eq), 1)
                end do
                call rebuild(eq, status)
                if (status == MRX_EQ_OK) call mrx_eq_residual(eq, trial, status)
                if (status == MRX_EQ_OK) then
                    if (norm2(trial) < norm0) exit
                end if
                t = t/2
            end do
            if (status /= MRX_EQ_OK .or. .not. norm2(trial) < norm0) then
                status = MRX_EQ_NOT_CONVERGED
                return
            end if
            res = trial
            iterations = it
        end do
        status = MRX_EQ_NOT_CONVERGED
    end subroutine

    subroutine angle(map, x, dx, g)
        ! g = R_theta R_w + Z_theta Z_w on the grid, R_w, Z_w weighted by m^2
        ! (spectral condensation), or its tangent along dx when dx /= 0.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :), dx(:, :)
        real(dp), intent(out) :: g(:, :)
        real(dp), dimension(map%ntheta, map%nphi) :: rt, zt, rw, zw, drt, dzt, drw, dzw
        logical :: tangent
        tangent = maxval(abs(dx)) > 0
        call surface_series(map, x, rt, zt, rw, zw)
        if (.not. tangent) then
            call mrx_angle(rt, zt, rw, zw, g)
        else
            call surface_series(map, dx, drt, dzt, drw, dzw)
            call mrx_angle_jvp(rt, zt, rw, zw, drt, dzt, drw, dzw, g)
        end if
    end subroutine

    subroutine surface_series(map, x, rt, zt, rw, zw)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: rt(:, :), zt(:, :), rw(:, :), zw(:, :)
        complex(dp) :: c(map%nmode), grid(map%ntheta, map%nphi)
        c = cmplx(0, map%m, dp)*x(:, 1)
        call sf_synthesize(map, c, grid)
        rt = real(grid)
        c = cmplx(map%m, 0, dp)*x(:, 2)
        call sf_synthesize(map, c, grid)
        zt = real(grid)
        c = cmplx(map%m**2, 0, dp)*x(:, 1)
        call sf_synthesize(map, c, grid)
        rw = real(grid)
        c = cmplx(map%m**2, 0, dp)*x(:, 2)
        call sf_synthesize(map, c, grid)
        zw = aimag(grid)
    end subroutine

    subroutine project(map, f, cosine, coef)
        ! cos coefficients of all modes or sin coefficients of modes 2.. of f.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: f(:, :)
        logical, intent(in) :: cosine
        real(dp), intent(out) :: coef(:)
        complex(dp) :: spec(-map%mpol:map%mpol, -map%ntor:map%ntor)
        integer :: k
        call sf_analyse(map, f, map%mpol, map%ntor, spec)
        if (cosine) then
            do k = 1, map%nmode
                coef(k) = real(spec(map%m(k), map%n(k)))*merge(1, 2, k == 1)/(map%ntheta*map%nphi)
            end do
        else
            do k = 2, map%nmode
                coef(k - 1) = aimag(spec(map%m(k), map%n(k)))*2/(map%ntheta*map%nphi)
            end do
        end if
    end subroutine
end module milca_mrx_equilibrium
