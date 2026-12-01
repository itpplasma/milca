module milca_mrx_equilibrium
    ! Multi-region relaxed equilibrium (docs/equilibrium-mrxmhd.md): N
    ! Beltrami regions on spline-Fourier maps, region 1 around a fixed axis
    ! curve, region i > 1 the annulus between interfaces i - 1 and i, the
    ! outermost surface fixed. Newton solves f_i = [[p + B^2/2]] = 0 on the
    ! cos modes. Each interface moves along (Z_theta, -R_theta) in every
    ! plane phi, by xi_i = sum_k xi_ik cos(m_k theta - n_k nfp phi), so the
    ! poloidal angle of the start is kept and no angle condition is needed.
    ! The Jacobian is exact: every column is the response of the regions next
    ! to the perturbation from their kept LU factors.
    ! Constraints per region: (a) mu, toroidal and poloidal flux given; (c)
    ! toroidal flux given, mu and the poloidal flux (i > 1) unknown, with the
    ! circulation C = oint B . dX/dtheta dtheta (mu0 times the enclosed
    ! toroidal current, averaged over phi) prescribed just inside every
    ! surface and just outside every interface.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_initial, SF_OK, &
        sf_analyse => analyse, sf_synthesize => synthesize
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_solve, mrx_set_fluxes, &
        mrx_shape_action, mrx_response, mrx_surface_field_jvp, mrx_flux_response, mrx_point_b, &
        mrx_set_normal, MRX_OK
    implicit none
    private
    public :: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, mrx_eq_jacobian, mrx_eq_solve
    public :: mrx_eq_circulations, mrx_eq_check, mrx_eq_poincare, mrx_eq_periodic_orbits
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
        ! per interface: pointwise max |f|/<B^2/2> and its (theta, phi)
        real(dp), allocatable :: force_at(:, :)
        real(dp), allocatable :: scale(:), cscale(:)
        real(dp) :: cphiscale = 1
        ! free boundary: region nreg is the vacuum between the plasma boundary
        ! and the fixed computational boundary x(:, :, nreg), with mu = 0, the
        ! normal field bn (sin coefficients of b^rho) on that boundary and its
        ! toroidal flux unknown in place of mu. Its rows are the poloidal
        ! circulation at the computational boundary (c_out(nreg), mu0 I_tor)
        ! and, in place of c_in(nreg), the toroidal circulation
        ! oint B . dX/dphi dphi there (c_phi, mu0 I_pol of the coils).
        logical :: vacuum = .false.
        real(dp), allocatable :: bn(:)
        real(dp) :: c_phi = 0
        ! wall seconds: region assembly, region factorisation, Jacobian columns
        real(dp) :: t_assemble = 0, t_factor = 0, t_jacobian = 0
    end type
contains
    subroutine mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, mu, pres, &
                           psi_t, psi_p, status, c_out, c_in, bn, c_phi)
        ! With c_out and c_in constraint (c), mu and psi_p are start values.
        ! With bn and c_phi (and c_out, c_in) the last region is the vacuum.
        type(mrx_equilibrium_t), intent(out) :: eq
        integer, intent(in) :: nfp, mpol, ntor, nelem, degree
        real(dp), intent(in) :: x(:, :, :), raxis(0:), zaxis(0:), mu(:), pres(:), psi_t(:), psi_p(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: c_out(:), c_in(:), bn(:), c_phi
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
        if (present(bn) .neqv. present(c_phi)) return
        if (present(bn)) then
            if (.not. eq%current .or. eq%nreg < 2) return
            eq%vacuum = .true.
            eq%bn = bn; eq%c_phi = c_phi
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
        if (eq%vacuum) then
            if (size(eq%bn) /= eq%nmode) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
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
        ! toroidal circulation unit: 2 pi R0 |B|
        eq%cphiscale = 2*pi*eq%x(1, 1, eq%nreg)*sqrt(2*eq%scale(eq%nreg))
        status = MRX_EQ_OK
    end subroutine

    subroutine rebuild(eq, status)
        ! Maps from the surfaces, region matrices and fields.
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(out) :: status
        integer :: i
        real(dp) :: t0
        do i = 1, eq%nreg
            call surface_map(eq, i, eq%x(:, :, max(i - 1, 1)), eq%x(:, :, i), eq%map(i), status)
            if (status /= MRX_EQ_OK) return
            t0 = wall()
            call mrx_init(eq%reg(i), eq%map(i), status)
            eq%t_assemble = eq%t_assemble + wall() - t0
            if (status /= MRX_OK) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
            call mrx_set_fluxes(eq%reg(i), eq%psi_t(i), eq%psi_p(i))
            if (eq%vacuum .and. i == eq%nreg) call mrx_set_normal(eq%reg(i), eq%map(i), eq%bn)
            t0 = wall()
            call mrx_solve(eq%reg(i), merge(0.0_dp, eq%mu(i), eq%vacuum .and. i == eq%nreg), status)
            eq%t_factor = eq%t_factor + wall() - t0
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

    real(dp) function wall()
        integer(8) :: count, rate
        call system_clock(count, rate)
        wall = real(count, dp)/rate
    end function

    pure integer function nunk(eq)
        ! unknowns per interface: the cos coefficients of the displacement xi
        type(mrx_equilibrium_t), intent(in) :: eq
        nunk = eq%nmode
    end function

    subroutine direction(eq, j, k, dx)
        ! dx(:, R:Z): the coefficients of the displacement cos(m_k theta -
        ! n_k nfp phi) (Z_theta, -R_theta) of interface j
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: j, k
        real(dp), intent(out) :: dx(:, :)
        real(dp), dimension(eq%map(1)%ntheta, eq%map(1)%nphi) :: rt, zt, c
        complex(dp) :: e(eq%nmode), grid(eq%map(1)%ntheta, eq%map(1)%nphi)
        call tangent(eq%map(1), eq%x(:, :, j), rt, zt)
        e = 0
        e(k) = 1
        call sf_synthesize(eq%map(1), e, grid)
        c = real(grid)
        call project(eq%map(1), c*zt, .true., dx(:, 1))
        dx(1, 2) = 0
        call project(eq%map(1), -c*rt, .false., dx(2:, 2))
    end subroutine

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
        ! res = f_i cos coefficients in units of <B^2/2> per interface, then
        ! for (c) the circulation misfits.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: res(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b1(:, :, :), b2(:, :, :), db(:, :, :), dy(:, :, :)
        real(dp), allocatable :: f(:, :)
        integer :: j, o
        associate (m => eq%map(1))
            allocate (b1(m%ntheta, m%nphi, 3), b2(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3))
            allocate (f(m%ntheta, m%nphi), dy(m%nbasis, m%nmode, 2))
        end associate
        dy = 0
        eq%force = 0
        if (allocated(eq%force_at)) deallocate (eq%force_at)
        allocate (eq%force_at(3, max(eq%nreg - 1, 1)))
        eq%force_at = 0
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
            if (status /= MRX_OK) return
            call mrx_surface_field_jvp(eq%reg(j + 1), eq%map(j + 1), 0.0_dp, dy, dy, b2, db, status)
            if (status /= MRX_OK) return
            f = (eq%pres(j + 1) + sum(b2**2, 3)/2 - eq%pres(j) - sum(b1**2, 3)/2)/eq%scale(j)
            eq%force = max(eq%force, maxval(abs(f)))
            associate (l => maxloc(abs(f)))
                eq%force_at(:, j) = [maxval(abs(f)), eq%map(1)%theta(l(1)), eq%map(1)%phi(l(2))]
            end associate
            call project(eq%map(1), f, .true., res(o + 1:o + eq%nmode))
        end do
        if (eq%current) then
            do j = 1, eq%nreg
                call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
                res(crow(eq, j, .false.)) = (circulation(eq, j, b1) - eq%c_out(j))/eq%cscale(j)
                if (j == 1) cycle
                if (eq%vacuum .and. j == eq%nreg) then
                    res(crow(eq, j, .true.)) = (circulation_phi(eq, j, b1) - eq%c_phi)/eq%cphiscale
                    cycle
                end if
                call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 0.0_dp, dy, dy, b1, db, status)
                res(crow(eq, j, .true.)) = (circulation(eq, j - 1, b1) - eq%c_in(j))/eq%cscale(j - 1)
            end do
        end if
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_jacobian(eq, jac, status)
        ! jac(:, c) = d res/d unknown c, exact: interface columns from the
        ! shape response of the two neighbouring regions, mu and psi_p columns
        ! from the region's own response.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: jac(:, :)
        integer, intent(out) :: status
        type(sf_map_t) :: dmap
        real(dp), allocatable :: r(:), dy(:, :, :), dx(:, :), zero(:, :)
        integer :: j, c, side, ireg, o, st, fail
        real(dp) :: t0
        t0 = wall()
        jac = 0
        fail = MRX_EQ_OK
        ! The columns are independent: every thread solves with the shared
        ! read-only LU factors.
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            !$omp parallel do schedule(dynamic) default(shared) &
            !$omp private(c, side, ireg, dmap, r, dy, dx, zero, st) reduction(max:fail)
            do c = 1, nunk(eq)
                if (.not. allocated(dx)) allocate (dx(eq%nmode, 2), zero(eq%nmode, 2), &
                                                   dy(eq%map(1)%nbasis, eq%nmode, 2))
                zero = 0
                call direction(eq, j, c, dx)
                ! region j has interface j outside, region j + 1 inside
                do side = 0, 1
                    ireg = j + side
                    dmap = eq%map(ireg)
                    if (side == 0) then
                        call surface_map(eq, ireg, zero, dx, dmap, st, linear=.true.)
                    else
                        call surface_map(eq, ireg, dx, zero, dmap, st, linear=.true.)
                    end if
                    if (st /= MRX_EQ_OK) then
                        fail = max(fail, st)
                        exit
                    end if
                    allocate (r(eq%reg(ireg)%ndof))
                    call mrx_shape_action(eq%reg(ireg), eq%map(ireg), dmap%y, r)
                    call mrx_response(eq%reg(ireg), r, dy, st)
                    deallocate (r)
                    if (st /= MRX_OK) then
                        fail = max(fail, MRX_EQ_FAILED)
                        exit
                    end if
                    call region_column(eq, ireg, dmap%y, dy, j, dx, jac(:, o + c), st)
                    if (st /= MRX_EQ_OK) fail = max(fail, st)
                end do
            end do
            !$omp end parallel do
        end do
        status = fail
        eq%t_jacobian = eq%t_jacobian + wall() - t0
        if (status /= MRX_EQ_OK) return
        if (eq%current) call constraint_columns(eq, jac, status)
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
            if (eq%current .and. eq%vacuum .and. ireg == eq%nreg) then
                ! vacuum: poloidal and toroidal circulation at the fixed outer surface
                if (iface == ireg) then
                    call tangent(eq%map(1), eq%x(:, :, iface), rt, zt)
                    dc = 2*pi*sum(db(:, :, 1)*rt + db(:, :, 3)*zt)/size(rt)/eq%cscale(iface)
                    col(crow(eq, ireg, .false.)) = col(crow(eq, ireg, .false.)) + dc
                    col(crow(eq, ireg, .true.)) = col(crow(eq, ireg, .true.)) &
                        + circulation_phi(eq, iface, db)/eq%cphiscale
                end if
            else if (eq%current) then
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

    subroutine mrx_eq_check(eq, stride, h, err, status)
        ! max over every stride-th column of |J_c - (res(+h) - res(-h))/2h| /
        ! max |J_c|: the central-difference check of the exact Jacobian.
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(in) :: stride
        real(dp), intent(in) :: h
        real(dp), intent(out) :: err
        integer, intent(out) :: status
        type(mrx_equilibrium_t) :: tmp
        real(dp), allocatable :: jac(:, :), rp(:), rm(:)
        integer :: n, c, sgn
        n = nsize(eq)
        allocate (jac(n, n), rp(n), rm(n))
        call mrx_eq_jacobian(eq, jac, status)
        if (status /= MRX_EQ_OK) return
        err = 0
        do c = 1, n, stride
            do sgn = -1, 1, 2
                tmp = eq
                call perturb(tmp, c, sgn*h)
                call rebuild(tmp, status)
                if (status /= MRX_EQ_OK) return
                if (sgn < 0) then
                    call mrx_eq_residual(tmp, rm, status)
                else
                    call mrx_eq_residual(tmp, rp, status)
                end if
            end do
            if (maxval(abs(jac(:, c))) > 0) &
                err = max(err, maxval(abs((rp - rm)/(2*h) - jac(:, c)))/maxval(abs(jac(:, c))))
        end do
        call rebuild(eq, status)
    end subroutine

    subroutine perturb(eq, c, h)
        ! unknown c += h
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(in) :: c
        real(dp), intent(in) :: h
        real(dp) :: dx(eq%nmode, 2)
        integer :: j, o
        if (c <= (eq%nreg - 1)*nunk(eq)) then
            j = (c - 1)/nunk(eq) + 1
            call direction(eq, j, c - (j - 1)*nunk(eq), dx)
            eq%x(:, :, j) = eq%x(:, :, j) + h*dx
            return
        end if
        o = c - (eq%nreg - 1)*nunk(eq)
        if (eq%vacuum .and. o == eq%nreg) then
            eq%psi_t(o) = eq%psi_t(o) + h
        else if (o <= eq%nreg) then
            eq%mu(o) = eq%mu(o) + h
        else
            eq%psi_p(o - eq%nreg + 1) = eq%psi_p(o - eq%nreg + 1) + h
        end if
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

    real(dp) function circulation_phi(eq, iface, b) result(c)
        ! oint B . dX/dphi dphi averaged over theta on surface iface,
        ! dX/dphi = R_phi e_R + R e_phi + Z_phi e_Z
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: iface
        real(dp), intent(in) :: b(:, :, :)
        real(dp) :: r(size(b, 1), size(b, 2)), rp(size(b, 1), size(b, 2)), zp(size(b, 1), size(b, 2))
        complex(dp) :: c1(eq%nmode), grid(size(b, 1), size(b, 2))
        c1 = eq%x(:, 1, iface)
        call sf_synthesize(eq%map(1), c1, grid)
        r = real(grid)
        c1 = cmplx(0, -eq%map(1)%n*eq%map(1)%nfp, dp)*eq%x(:, 1, iface)
        call sf_synthesize(eq%map(1), c1, grid)
        rp = real(grid)
        c1 = cmplx(-eq%map(1)%n*eq%map(1)%nfp, 0, dp)*eq%x(:, 2, iface)
        call sf_synthesize(eq%map(1), c1, grid)
        zp = real(grid)
        c = 2*pi*sum(b(:, :, 1)*rp + b(:, :, 2)*r + b(:, :, 3)*zp)/size(r)
    end function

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
        real(dp), allocatable :: mu0(:), pp0(:), dirs(:, :, :, :)
        integer, allocatable :: piv(:)
        real(dp) :: norm0, t, pt0, lambda
        real(dp), allocatable :: j0(:, :), a(:, :)
        logical :: accepted, lm_used
        integer :: n, it, info, j, ls, o, stall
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
        lambda = 1e-6_dp
        lm_used = .false.
        stall = 0
        if (eq%current) then
            call constraint_solve(eq, tol, max_iter, status)
            if (status /= MRX_EQ_OK) return
        end if
        call mrx_eq_residual(eq, res, status)
        if (status /= MRX_EQ_OK) return
        do it = 1, max_iter
            if (present(verbose)) then
                if (verbose) print '(a,i3,a,2es10.3,a,es10.3)', 'mrx newton ', it - 1, &
                    '  max resolved force, circulation ', part_norms(eq, res), &
                    '  pointwise max|f|/<B^2/2> ', eq%force
            end if
            if (maxval(abs(res)) <= tol) then
                status = MRX_EQ_OK
                return
            end if
            call mrx_eq_jacobian(eq, jac, status)
            if (status /= MRX_EQ_OK) return
            j0 = jac
            step(:, 1) = -res
            call dgesv(n, 1, jac, n, piv, step, n, info)
            if (info /= 0) then
                status = MRX_EQ_FAILED
                return
            end if
            norm0 = norm2(res)
            x0 = eq%x; mu0 = eq%mu; pp0 = eq%psi_p; pt0 = eq%psi_t(eq%nreg)
            if (.not. allocated(dirs)) allocate (dirs(eq%nmode, 2, nunk(eq), max(eq%nreg - 1, 1)))
            do j = 1, eq%nreg - 1
                do o = 1, nunk(eq)
                    call direction(eq, j, o, dirs(:, :, o, j))
                end do
            end do
            ! Newton with backtracking down to 1/128 of the step, 1/8 once
            ! Levenberg-Marquardt has been needed
            t = 1
            accepted = .false.
            do ls = 1, merge(4, 8, lm_used)
                call try_step(t*step(:, 1))
                if (accepted) exit
                t = t/2
            end do
            ! Levenberg-Marquardt where Newton fails, as near a resonant interface
            ! whose deformation barely changes the force: (J^T J + lambda diag) s
            ! = -J^T r, lambda kept between iterations and lowered after success
            if (.not. accepted) lm_used = .true.
            do ls = 1, 14
                if (accepted) exit
                a = matmul(transpose(j0), j0)
                do j = 1, n
                    a(j, j) = a(j, j)*(1 + lambda)
                end do
                step(:, 1) = -matmul(transpose(j0), res)
                call dgesv(n, 1, a, n, piv, step, n, info)
                if (info /= 0) exit
                call try_step(step(:, 1))
                if (present(verbose)) then
                    if (verbose) print '(a,es9.2,a,es10.3)', '   Levenberg-Marquardt lambda ', lambda, &
                        '  |res| ', merge(norm2(trial), -1.0_dp, status == MRX_EQ_OK)
                end if
                if (accepted) then
                    lambda = max(lambda/10, 1e-12_dp)
                else
                    lambda = lambda*10
                end if
            end do
            if (.not. accepted) then
                status = MRX_EQ_NOT_CONVERGED
                return
            end if
            ! a plateau: three steps that each remove less than 1 % of |res|
            stall = merge(stall + 1, 0, norm2(trial) > 0.99_dp*norm0)
            res = trial
            iterations = it
            if (stall >= 3) then
                if (present(verbose)) then
                    if (verbose) print '(a,es10.3)', 'mrx newton stalled at max resolved ', maxval(abs(res))
                end if
                status = MRX_EQ_NOT_CONVERGED
                return
            end if
        end do
        status = MRX_EQ_NOT_CONVERGED
    contains
        subroutine try_step(dz)
            ! state at x0 + dz; accepted when |res| decreases
            real(dp), intent(in) :: dz(:)
            integer :: jj, oo
            do jj = 1, eq%nreg - 1
                oo = (jj - 1)*nunk(eq)
                eq%x(:, 1, jj) = x0(:, 1, jj) + matmul(dirs(:, 1, :, jj), dz(oo + 1:oo + nunk(eq)))
                eq%x(:, 2, jj) = x0(:, 2, jj) + matmul(dirs(:, 2, :, jj), dz(oo + 1:oo + nunk(eq)))
            end do
            if (eq%current) then
                oo = (eq%nreg - 1)*nunk(eq)
                eq%mu = mu0 + dz(oo + 1:oo + eq%nreg)
                eq%psi_p(2:) = pp0(2:) + dz(oo + eq%nreg + 1:n)
                if (eq%vacuum) then
                    eq%mu(eq%nreg) = 0
                    eq%psi_t(eq%nreg) = pt0 + dz(oo + eq%nreg)
                end if
            end if
            call rebuild(eq, status)
            if (status == MRX_EQ_OK) call mrx_eq_residual(eq, trial, status)
            accepted = status == MRX_EQ_OK
            if (accepted) accepted = norm2(trial) < norm0
        end subroutine
    end subroutine

    subroutine mrx_eq_poincare(eq, ireg, rho0, theta0, nperiod, nstep, pts, status)
        ! Field line of region ireg from (rho0, theta0) at phi = 0: RK4 in phi
        ! on d(rho, theta)/dphi = (b^rho, b^theta)/b^phi with nstep steps per
        ! field period. pts(:, k) = (R, Z, rho, theta) after k periods, the
        ! section phi = 0 by the field-period symmetry. Lines stay in their
        ! region (B.n = 0 on the interfaces).
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nperiod, nstep
        real(dp), intent(in) :: rho0, theta0
        real(dp), intent(out) :: pts(:, :)
        integer, intent(out) :: status
        real(dp) :: y(2), b(3), rz(2)
        integer :: ip
        y = [rho0, theta0]
        do ip = 1, nperiod
            call follow(eq, ireg, y, 0.0_dp, 2*pi/eq%map(ireg)%nfp, nstep, status)
            if (status /= MRX_OK) return
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), min(max(y(1), 0.0_dp), 1.0_dp), y(2), &
                             0.0_dp, b, rz, status)
            if (status /= MRX_OK) return
            pts(:, ip) = [rz, y(1), modulo(y(2), 2*pi)]
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine follow(eq, ireg, y, phi0, phi1, nstep, status)
        ! y = (rho, theta) from phi0 to phi1 in nstep RK4 steps
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nstep
        real(dp), intent(inout) :: y(2)
        real(dp), intent(in) :: phi0, phi1
        integer, intent(out) :: status
        real(dp) :: k1(2), k2(2), k3(2), k4(2), h, phi, b(3), rz(2)
        integer :: is
        h = (phi1 - phi0)/nstep
        phi = phi0
        status = MRX_OK
        do is = 1, nstep
            call rhs(phi, y, k1)
            call rhs(phi + h/2, y + h/2*k1, k2)
            call rhs(phi + h/2, y + h/2*k2, k3)
            call rhs(phi + h, y + h*k3, k4)
            if (status /= MRX_OK) return
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            phi = phi + h
        end do
    contains
        subroutine rhs(ph, yy, dy)
            real(dp), intent(in) :: ph, yy(2)
            real(dp), intent(out) :: dy(2)
            integer :: st
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), min(max(yy(1), 0.0_dp), 1.0_dp), yy(2), &
                             ph, b, rz, st)
            if (st /= MRX_OK) status = st
            dy = b(1:2)/b(3)
        end subroutine
    end subroutine

    subroutine mrx_eq_periodic_orbits(eq, ireg, theta0, nscan, nstep, orbits, norb, status)
        ! Periodic orbits of one toroidal turn through the symmetry line
        ! theta = theta0 (0 or pi) at phi = 0 of region ireg. Stellarator
        ! symmetry maps (rho, theta, phi) to (rho, -theta, -phi), so an orbit
        ! started on a symmetry line closes iff it meets one at phi = pi:
        ! the roots of sin(theta(pi) - theta0) in rho, bracketed on nscan
        ! points and refined by bisection. orbits(:, i) = (rho, theta0, R, Z,
        ! residue), Greene's residue (2 - tr M)/4 of the full-turn tangent map
        ! M by central differences: 0 < residue < 1 for an O-point, < 0 for an X-point.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nscan, nstep
        real(dp), intent(in) :: theta0
        real(dp), intent(out) :: orbits(:, :)
        integer, intent(out) :: norb, status
        real(dp) :: g(nscan), rho(nscan), a, c, ga, gc, mid, gm, mm(2, 2), y(2), b(3), rz(2)
        real(dp), parameter :: h = 1e-6_dp
        integer :: i, it, j
        norb = 0
        rho = [((i - 0.5_dp)/nscan, i=1, nscan)]
        do i = 1, nscan
            g(i) = half_turn(rho(i))
            if (status /= MRX_OK) return
        end do
        do i = 1, nscan - 1
            if (g(i)*g(i + 1) > 0 .or. norb == size(orbits, 2)) cycle
            ! sin changes sign also where theta(pi) - theta0 jumps by 2 pi between lines
            if (abs(g(i) - g(i + 1)) > 1) cycle
            a = rho(i); c = rho(i + 1); ga = g(i); gc = g(i + 1)
            do it = 1, 60
                mid = (a + c)/2
                gm = half_turn(mid)
                if (gm*ga <= 0) then
                    c = mid; gc = gm
                else
                    a = mid; ga = gm
                end if
            end do
            mid = (a + c)/2
            do j = 1, 2
                y = [mid, theta0]
                y(j) = y(j) + h
                call follow(eq, ireg, y, 0.0_dp, 2*pi, nstep*eq%map(ireg)%nfp, status)
                mm(:, j) = y
                y = [mid, theta0]
                y(j) = y(j) - h
                call follow(eq, ireg, y, 0.0_dp, 2*pi, nstep*eq%map(ireg)%nfp, status)
                mm(:, j) = (mm(:, j) - y)/(2*h)
            end do
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), mid, theta0, 0.0_dp, b, rz, status)
            norb = norb + 1
            orbits(:, norb) = [mid, theta0, rz, (2 - mm(1, 1) - mm(2, 2))/4]
        end do
        status = MRX_EQ_OK
    contains
        real(dp) function half_turn(r0) result(gg)
            real(dp), intent(in) :: r0
            real(dp) :: yy(2)
            yy = [r0, theta0]
            call follow(eq, ireg, yy, 0.0_dp, pi, nstep*eq%map(ireg)%nfp/2, status)
            gg = sin(yy(2) - theta0)
        end function
    end subroutine

    function part_norms(eq, res) result(p)
        ! max |res| over the force and circulation rows
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: res(:)
        real(dp) :: p(2)
        integer :: n
        n = (eq%nreg - 1)*nunk(eq)
        p = 0
        if (n > 0) p(1) = maxval(abs(res(:n)))
        if (eq%current) p(2) = maxval(abs(res(n + 1:)))
    end function

    subroutine constraint_solve(eq, tol, max_iter, status)
        ! (c) at fixed interfaces: Newton on the circulations in mu and psi_p,
        ! as SPECTRE does inside every force evaluation; it starts the full
        ! Newton from fields that carry the prescribed currents.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_iter
        integer, intent(out) :: status
        real(dp), allocatable :: res(:), jac(:, :), a(:, :), step(:, :)
        integer, allocatable :: piv(:)
        integer :: n, nc, o, it, info
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine
        end interface
        n = nsize(eq)
        o = (eq%nreg - 1)*nunk(eq)
        nc = n - o
        allocate (res(n), jac(n, n), a(nc, nc), step(nc, 1), piv(nc))
        do it = 1, max_iter
            call mrx_eq_residual(eq, res, status)
            if (status /= MRX_EQ_OK) return
            if (maxval(abs(res(o + 1:))) <= tol) return
            call constraint_columns(eq, jac, status)
            if (status /= MRX_EQ_OK) return
            a = jac(o + 1:, o + 1:)
            step(:, 1) = -res(o + 1:)
            call dgesv(nc, 1, a, nc, piv, step, nc, info)
            if (info /= 0) then
                status = MRX_EQ_FAILED
                return
            end if
            eq%mu = eq%mu + step(1:eq%nreg, 1)
            eq%psi_p(2:) = eq%psi_p(2:) + step(eq%nreg + 1:, 1)
            if (eq%vacuum) then
                eq%psi_t(eq%nreg) = eq%psi_t(eq%nreg) + eq%mu(eq%nreg)
                eq%mu(eq%nreg) = 0
            end if
            call rebuild(eq, status)
            if (status /= MRX_EQ_OK) return
        end do
        status = MRX_EQ_NOT_CONVERGED
    end subroutine

    subroutine constraint_columns(eq, jac, status)
        ! the mu and psi_p columns of the Jacobian
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(inout) :: jac(:, :)
        integer, intent(out) :: status
        type(sf_map_t) :: dmap
        real(dp), allocatable :: dy(:, :, :), zero(:, :)
        integer :: ireg, col
        allocate (dy(eq%map(1)%nbasis, eq%nmode, 2), zero(eq%nmode, 2))
        zero = 0
        jac(:, (eq%nreg - 1)*nunk(eq) + 1:) = 0
        do ireg = 1, eq%nreg
            dmap = eq%map(ireg)
            dmap%y = 0
            col = (eq%nreg - 1)*nunk(eq) + ireg
            if (eq%vacuum .and. ireg == eq%nreg) then
                call mrx_flux_response(eq%reg(ireg), 1.0_dp, 0.0_dp, dy, status)
                if (status /= MRX_OK) then
                    status = MRX_EQ_FAILED
                    return
                end if
                call region_column(eq, ireg, dmap%y, dy, 0, zero, jac(:, col), status)
            else
                call region_column(eq, ireg, dmap%y, eq%reg(ireg)%dy, 0, zero, jac(:, col), status)
            end if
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

    subroutine tangent(map, x, rt, zt)
        ! dR/dtheta, dZ/dtheta of the surface x on the grid
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: rt(:, :), zt(:, :)
        complex(dp) :: c(map%nmode), grid(map%ntheta, map%nphi)
        c = cmplx(0, map%m, dp)*x(:, 1)
        call sf_synthesize(map, c, grid)
        rt = real(grid)
        c = cmplx(map%m, 0, dp)*x(:, 2)
        call sf_synthesize(map, c, grid)
        zt = real(grid)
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
