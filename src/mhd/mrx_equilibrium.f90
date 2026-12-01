module milca_mrx_equilibrium
    ! Multi-region relaxed equilibrium (docs/equilibrium-mrxmhd.md): N
    ! Beltrami regions on spline-Fourier maps, region 1 around a fixed axis
    ! curve, region i > 1 the annulus between interfaces i - 1 and i, the
    ! outermost surface fixed. Newton on the interface coefficients x solves
    !   f_i = [[p + B^2/2]] = 0 (cos modes),  g_i = 0 (sin modes, angle),
    ! with the exact Jacobian: every column is the response of the regions
    ! next to the perturbation from their kept LU factors.
    ! Constraints per region: (a) mu, toroidal and poloidal flux given; (c)
    ! toroidal flux given, mu and the poloidal flux (i > 1) unknown, with the
    ! circulation C = oint B . dX/dtheta dtheta (mu0 times the enclosed
    ! toroidal current, averaged over phi) prescribed just inside every
    ! surface and just outside every interface.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_initial, SF_OK, &
        sf_analyse => analyse, sf_synthesize => synthesize
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_solve, mrx_set_fluxes, &
        mrx_shape_action, mrx_response, mrx_surface_field_jvp, mrx_flux_response, MRX_OK
    use milca_mrx_beltrami_leaves, only: mrx_angle, mrx_angle_jvp
    implicit none
    private
    public :: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, mrx_eq_jacobian, mrx_eq_solve
    public :: mrx_eq_circulations
    integer, parameter, public :: MRX_EQ_OK = 0, MRX_EQ_BAD_INPUT = 1, MRX_EQ_FAILED = 2, &
        MRX_EQ_NOT_CONVERGED = 3
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: mrx_equilibrium_t
        integer :: nreg = 0, nmode = 0
        logical :: current = .false.
        type(sf_map_t), allocatable :: map(:)
        type(mrx_region_t), allocatable :: reg(:)
        ! per region: mu, pressure (mu0 p), toroidal and poloidal flux
        real(dp), allocatable :: mu(:), pres(:), psi_t(:), psi_p(:)
        ! constraint (c): circulation targets just inside surface i (c_out)
        ! and just outside surface i - 1 (c_in, i > 1)
        real(dp), allocatable :: c_out(:), c_in(:)
        ! fixed axis curve of region 1 (cos R, sin Z coefficients in n)
        real(dp), allocatable :: raxis(:), zaxis(:)
        ! surfaces x(mode, R:Z, i), i = 1..nreg; x(:, :, nreg) is fixed
        real(dp), allocatable :: x(:, :, :)
        ! pointwise max |f|/<B^2/2> after the last evaluation; <B^2/2> and the
        ! circulation unit per surface are frozen at the initial state
        real(dp) :: force = 0
        real(dp), allocatable :: scale(:), cscale(:)
    end type
contains
    subroutine mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, mu, pres, &
                           psi_t, psi_p, status, c_out, c_in)
        ! With c_out and c_in constraint (c), mu and psi_p are start values.
        type(mrx_equilibrium_t), intent(out) :: eq
        integer, intent(in) :: nfp, mpol, ntor, nelem, degree
        real(dp), intent(in) :: x(:, :, :), raxis(0:), zaxis(0:), mu(:), pres(:), psi_t(:), psi_p(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: c_out(:), c_in(:)
        integer :: i
        status = MRX_EQ_BAD_INPUT
        eq%nreg = size(x, 3)
        if (eq%nreg < 1 .or. any([size(mu), size(pres), size(psi_t), size(psi_p)] /= eq%nreg)) return
        if (present(c_out) .neqv. present(c_in)) return
        if (present(c_out)) then
            if (size(c_out) /= eq%nreg .or. size(c_in) /= eq%nreg) return
            eq%current = .true.
            eq%c_out = c_out; eq%c_in = c_in
        end if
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
        real(dp), allocatable :: b(:, :, :), db(:, :, :), dy(:, :, :), rt(:, :), zt(:, :)
        integer :: j
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), dy(m%nbasis, m%nmode, 2))
            allocate (rt(m%ntheta, m%nphi), zt(m%ntheta, m%nphi))
        end associate
        allocate (eq%scale(eq%nreg), eq%cscale(eq%nreg))
        dy = 0
        do j = 1, eq%nreg
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            eq%scale(j) = sum(b**2)/(2*size(rt))
            call tangent(eq%map(1), eq%x(:, :, j), rt, zt)
            eq%cscale(j) = 2*pi*sqrt(2*eq%scale(j))*sum(sqrt(rt**2 + zt**2))/size(rt)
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

    pure integer function nunk(eq)
        ! unknowns per interface: R cos modes and Z sin modes without (0, 0)
        type(mrx_equilibrium_t), intent(in) :: eq
        nunk = 2*eq%nmode - 1
    end function

    pure integer function nsize(eq)
        ! interface unknowns, then mu_1..mu_N and psi_p,2..psi_p,N for (c)
        type(mrx_equilibrium_t), intent(in) :: eq
        nsize = (eq%nreg - 1)*nunk(eq)
        if (eq%current) nsize = nsize + 2*eq%nreg - 1
    end function

    pure integer function crow(eq, i, inner)
        ! row of the circulation condition of region i at its outer or inner surface
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: i
        logical, intent(in) :: inner
        crow = (eq%nreg - 1)*nunk(eq) + i
        if (inner) crow = (eq%nreg - 1)*nunk(eq) + eq%nreg + i - 1
    end function

    subroutine mrx_eq_residual(eq, res, status)
        ! res = (f_i cos coefficients in units of <B^2/2>, g_i sin
        ! coefficients) per interface, then for (c) the circulation misfits.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: res(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b1(:, :, :), b2(:, :, :), db(:, :, :), g(:, :), dy(:, :, :)
        real(dp), allocatable :: f(:, :)
        integer :: j, o
        associate (m => eq%map(1))
            allocate (b1(m%ntheta, m%nphi, 3), b2(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3))
            allocate (f(m%ntheta, m%nphi), g(m%ntheta, m%nphi), dy(m%nbasis, m%nmode, 2))
        end associate
        dy = 0
        eq%force = 0
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
            if (status /= MRX_OK) return
            call mrx_surface_field_jvp(eq%reg(j + 1), eq%map(j + 1), 0.0_dp, dy, dy, b2, db, status)
            if (status /= MRX_OK) return
            f = (eq%pres(j + 1) + sum(b2**2, 3)/2 - eq%pres(j) - sum(b1**2, 3)/2)/eq%scale(j)
            eq%force = max(eq%force, maxval(abs(f)))
            call project(eq%map(1), f, .true., res(o + 1:o + eq%nmode))
            call angle(eq%map(1), eq%x(:, :, j), eq%x(:, :, j)*0, g)
            call project(eq%map(1), g, .false., res(o + eq%nmode + 1:o + nunk(eq)))
        end do
        if (eq%current) then
            do j = 1, eq%nreg
                call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
                res(crow(eq, j, .false.)) = (circulation(eq, j, b1) - eq%c_out(j))/eq%cscale(j)
                if (j == 1) cycle
                call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 0.0_dp, dy, dy, b1, db, status)
                res(crow(eq, j, .true.)) = (circulation(eq, j - 1, b1) - eq%c_in(j))/eq%cscale(j - 1)
            end do
        end if
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_jacobian(eq, jac, status)
        ! jac(:, c) = d res/d unknown c, exact: interface columns from the
        ! shape response of the two neighbouring regions and the tangent of the
        ! angle condition, mu and psi_p columns from the region's own response.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: jac(:, :)
        integer, intent(out) :: status
        type(sf_map_t) :: dmap
        real(dp), allocatable :: r(:), dy(:, :, :), dx(:, :), g(:, :), zero(:, :)
        integer :: j, c, comp, k, side, ireg, o, col
        associate (m => eq%map(1))
            allocate (g(m%ntheta, m%nphi), dx(eq%nmode, 2), zero(eq%nmode, 2))
            allocate (dy(m%nbasis, m%nmode, 2))
        end associate
        zero = 0
        jac = 0
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            do c = 1, nunk(eq)
                comp = merge(1, 2, c <= eq%nmode)
                k = merge(c, c - eq%nmode + 1, c <= eq%nmode)
                dx = 0
                dx(k, comp) = 1
                ! region j has interface j outside, region j + 1 inside
                do side = 0, 1
                    ireg = j + side
                    dmap = eq%map(ireg)
                    if (side == 0) then
                        call surface_map(eq, ireg, zero, dx, dmap, status, linear=.true.)
                    else
                        call surface_map(eq, ireg, dx, zero, dmap, status, linear=.true.)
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
                    call region_column(eq, ireg, dmap%y, dy, j, dx, jac(:, o + c), status)
                    if (status /= MRX_EQ_OK) return
                end do
                call angle(eq%map(1), eq%x(:, :, j), dx, g)
                call project(eq%map(1), g, .false., jac(o + eq%nmode + 1:o + nunk(eq), o + c))
            end do
        end do
        if (.not. eq%current) return
        do ireg = 1, eq%nreg
            dmap = eq%map(ireg)
            dmap%y = 0
            col = (eq%nreg - 1)*nunk(eq) + ireg
            call region_column(eq, ireg, dmap%y, eq%reg(ireg)%dy, 0, zero, jac(:, col), status)
            if (status /= MRX_EQ_OK) return
            if (ireg == 1) cycle
            call mrx_flux_response(eq%reg(ireg), 0.0_dp, 1.0_dp, dy, status)
            if (status /= MRX_OK) then
                status = MRX_EQ_FAILED
                return
            end if
            col = (eq%nreg - 1)*nunk(eq) + eq%nreg + ireg - 1
            call region_column(eq, ireg, dmap%y, dy, 0, zero, jac(:, col), status)
            if (status /= MRX_EQ_OK) return
        end do
    end subroutine

    subroutine region_column(eq, ireg, dmap, dy, moved, dx, col, status)
        ! Add to col the change of the force at the surfaces of region ireg and
        ! of its circulations when its map changes by dmap and its potential
        ! by dy; surface moved (0: none) changes by dx.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, moved
        real(dp), intent(in) :: dmap(:, :, :), dy(:, :, :), dx(:, :)
        real(dp), intent(inout) :: col(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :, :), db(:, :, :), rt(:, :), zt(:, :), drt(:, :), dzt(:, :)
        real(dp), allocatable :: tmp(:)
        real(dp) :: rho, dc
        integer :: iface, o
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), tmp(eq%nmode))
            allocate (rt(m%ntheta, m%nphi), zt(m%ntheta, m%nphi), drt(m%ntheta, m%nphi), &
                      dzt(m%ntheta, m%nphi))
        end associate
        ! the two surfaces of region ireg: ireg - 1 (rho = 0) and ireg (rho = 1)
        do iface = ireg - 1, ireg
            if (iface < 1) cycle
            rho = merge(1.0_dp, 0.0_dp, iface == ireg)
            call mrx_surface_field_jvp(eq%reg(ireg), eq%map(ireg), rho, dmap, dy, b, db, status)
            if (status /= MRX_OK) return
            if (iface <= eq%nreg - 1) then
                ! B^2/2 outside the interface counts +, inside -
                o = (iface - 1)*nunk(eq)
                call project(eq%map(1), merge(-1, 1, iface == ireg)*sum(b*db, 3)/eq%scale(iface), &
                             .true., tmp)
                col(o + 1:o + eq%nmode) = col(o + 1:o + eq%nmode) + tmp
            end if
            if (eq%current) then
                call tangent(eq%map(1), eq%x(:, :, iface), rt, zt)
                drt = 0; dzt = 0
                if (iface == moved) call tangent(eq%map(1), dx, drt, dzt)
                dc = 2*pi*sum(db(:, :, 1)*rt + db(:, :, 3)*zt + b(:, :, 1)*drt + b(:, :, 3)*dzt) &
                    /size(rt)/eq%cscale(iface)
                col(crow(eq, ireg, iface /= ireg)) = col(crow(eq, ireg, iface /= ireg)) + dc
            end if
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_circulations(eq, c_out, c_in, status)
        ! circulations just inside every surface and just outside every interface
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(out) :: c_out(:), c_in(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :, :), db(:, :, :), dy(:, :, :)
        integer :: j
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), dy(m%nbasis, m%nmode, 2))
        end associate
        dy = 0
        c_in = 0
        do j = 1, eq%nreg
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            c_out(j) = circulation(eq, j, b)
            if (j == 1) cycle
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 0.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            c_in(j) = circulation(eq, j - 1, b)
        end do
        status = MRX_EQ_OK
    end subroutine

    real(dp) function circulation(eq, iface, b) result(c)
        ! oint B . dX/dtheta dtheta averaged over phi on surface iface
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: iface
        real(dp), intent(in) :: b(:, :, :)
        real(dp) :: rt(size(b, 1), size(b, 2)), zt(size(b, 1), size(b, 2))
        call tangent(eq%map(1), eq%x(:, :, iface), rt, zt)
        c = 2*pi*sum(b(:, :, 1)*rt + b(:, :, 3)*zt)/size(rt)
    end function

    subroutine mrx_eq_solve(eq, tol, max_iter, iterations, status, verbose)
        ! Newton with backtracking on |res| until every resolved coefficient is
        ! at most tol. eq%force, the pointwise max |f|/<B^2/2>, also contains
        ! the unresolved harmonics and is the discretisation error of the
        ! balance, not a stop criterion.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_iter
        integer, intent(out) :: iterations, status
        logical, intent(in), optional :: verbose
        real(dp), allocatable :: res(:), trial(:), jac(:, :), step(:, :), x0(:, :, :)
        real(dp), allocatable :: mu0(:), pp0(:)
        integer, allocatable :: piv(:)
        real(dp) :: norm0, t
        integer :: n, it, info, j, ls, o
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine
        end interface
        n = nsize(eq)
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
            x0 = eq%x; mu0 = eq%mu; pp0 = eq%psi_p
            t = 1
            do ls = 1, 20
                do j = 1, eq%nreg - 1
                    o = (j - 1)*nunk(eq)
                    eq%x(:, 1, j) = x0(:, 1, j) + t*step(o + 1:o + eq%nmode, 1)
                    eq%x(2:, 2, j) = x0(2:, 2, j) + t*step(o + eq%nmode + 1:o + nunk(eq), 1)
                end do
                if (eq%current) then
                    o = (eq%nreg - 1)*nunk(eq)
                    eq%mu = mu0 + t*step(o + 1:o + eq%nreg, 1)
                    eq%psi_p(2:) = pp0(2:) + t*step(o + eq%nreg + 1:n, 1)
                end if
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
        call surface_series(map, x, rt, zt, rw, zw)
        if (.not. maxval(abs(dx)) > 0) then
            call mrx_angle(rt, zt, rw, zw, g)
        else
            call surface_series(map, dx, drt, dzt, drw, dzw)
            call mrx_angle_jvp(rt, zt, rw, zw, drt, dzt, drw, dzw, g)
        end if
    end subroutine

    subroutine tangent(map, x, rt, zt)
        ! dR/dtheta, dZ/dtheta of the surface x on the grid
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: rt(:, :), zt(:, :)
        real(dp), dimension(map%ntheta, map%nphi) :: rw, zw
        call surface_series(map, x, rt, zt, rw, zw)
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
