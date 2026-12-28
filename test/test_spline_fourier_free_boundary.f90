module sf_fb_test_fields
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    implicit none
    ! nfp z dipoles of moment mz at radius r0 inside the plasma: their field
    ! is curl free and decays outside Gamma, so the exterior field of
    ! B . n = 0 vanishes, B_e + grad u = 0.
    type, extends(sf_external_field_t) :: dipoles_t
        integer :: nfp = 1
        real(dp) :: r0 = 1, mz = 1, turn = 0
    contains
        procedure :: field => dipole_field
        procedure :: field_jacobian => dipole_jacobian
    end type
    type, extends(sf_external_field_t) :: no_field_t
    contains
        procedure :: field => zero_field
        procedure :: field_jacobian => zero_jacobian
    end type
contains
    subroutine dipole_field(self, x, b, status)
        class(dipoles_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: c(3), r(3), d, m(3)
        integer :: k, s
        m = [0.0_dp, 0.0_dp, self%mz]
        b = 0
        do k = 1, size(x, 2)
            do s = 0, self%nfp - 1
                c = self%r0*[cos(2*acos(-1.0_dp)*s/self%nfp + self%turn), sin(2*acos(-1.0_dp)*s/self%nfp + self%turn), 0.0_dp]
                r = x(:, k) - c; d = norm2(r)
                b(:, k) = b(:, k) + 1.0e-7_dp*(3*dot_product(m, r)*r/d**5 - m/d**3)
            end do
        end do
        status = 0
    end subroutine
    subroutine dipole_jacobian(self, x, b, j, status, h)
        class(dipoles_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp) :: c(3), r(3), d, m(3), mr, e(3, 3)
        integer :: k, s, a, i, l
        e = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        m = [0.0_dp, 0.0_dp, self%mz]
        b = 0; j = 0
        if (present(h)) h = 0
        do k = 1, size(x, 2)
            do s = 0, self%nfp - 1
                c = self%r0*[cos(2*acos(-1.0_dp)*s/self%nfp + self%turn), sin(2*acos(-1.0_dp)*s/self%nfp + self%turn), 0.0_dp]
                r = x(:, k) - c; d = norm2(r); mr = dot_product(m, r)
                b(:, k) = b(:, k) + 1.0e-7_dp*(3*mr*r/d**5 - m/d**3)
                do i = 1, 3
                    do a = 1, 3
                        j(a, i, k) = j(a, i, k) + 1.0e-7_dp*(3*(m(i)*r(a) + m(a)*r(i) &
                            + merge(mr, 0.0_dp, a == i))/d**5 - 15*mr*r(a)*r(i)/d**7)
                        if (.not. present(h)) cycle
                        do l = 1, 3
                            h(a, i, l, k) = h(a, i, l, k) + 1.0e-7_dp*(3*(m(i)*e(a, l) &
                                + m(l)*e(a, i) + m(a)*e(i, l))/d**5 - 15*((m(i)*r(a) &
                                + m(a)*r(i) + mr*e(a, i))*r(l) + m(l)*r(a)*r(i) &
                                + mr*(e(a, l)*r(i) + r(a)*e(i, l)))/d**7 &
                                + 105*mr*r(a)*r(i)*r(l)/d**9)
                        end do
                    end do
                end do
            end do
        end do
        status = 0
    end subroutine
    subroutine zero_jacobian(self, x, b, j, status, h)
        class(no_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        b = 0; j = 0; status = 0
        if (present(h)) h = 0
        if (.false.) b = x
    end subroutine
    subroutine zero_field(self, x, b, status)
        class(no_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        b = 0; status = 0
        if (.false.) b = x
    end subroutine
end module

program test_spline_fourier_free_boundary
    ! Exterior field of the spline-Fourier free boundary against two exact
    ! exterior solutions on a rotating-ellipse torus (nfp 3):
    ! 1. dipoles inside the plasma: B_t = 0 (the potential cancels B_e);
    ! 2. no coils, unit circulation: oint B_t . dX/dtheta = 1 on every
    !    plane, and B_t is tangential by construction;
    ! the derivative of the boundary force (dipoles plus circulation),
    ! unsymmetrised, against central differences of the force; and the
    ! boundary-integral (nystrom) force against the point-source force and
    ! between two of its grids; the exact stiffness of the axisymmetric
    ! boundary-integral force against its differences; the vacuum energy:
    ! its exact gradient against differences, and minus its boundary
    ! gradient against the nystrom force, also with the filament off centre;
    ! its exact Hessian: symmetric, the derivative of the exact gradient,
    ! and the Taylor remainder of third order along a direction of the
    ! boundary coefficients, with the outside dipoles, with the filament off
    ! centre and with their field interpolated from an mgrid table; the rebase
    ! of the vacuum term to a moved map; the same configuration without
    ! stellarator symmetry (check_asymmetric).
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_initial, sf_map_centroid_axis, sf_map_free_boundary, SF_OK, SF_R, SF_Z, sf_map_energy
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, &
        sf_vacuum_field, sf_vacuum_energy, sf_vacuum_export, sf_mgrid_field_t, sf_mgrid_field_set_currents
    use milca_mgrid_basis, only: mgrid_basis_init
    use sf_fb_test_fields, only: dipoles_t, no_field_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: nfp = 3
    type(sf_map_t) :: map
    type(dipoles_t) :: dip
    type(no_field_t) :: none
    type(sf_vacuum_t) :: never_set
    real(dp) :: bnd(4, -1:1, 0:1), raxis(0:1), zaxis(0:1), worst, ref, circ(4)
    real(dp), allocatable :: axis(:, :), th(:), ph(:), bt(:, :), be(:, :), x(:, :)
    integer :: status, i, j, nt, level
    logical :: ok
    ok = .true.
    bnd = 0
    bnd(1, 0, 0) = 1.0_dp; bnd(1, 0, 1) = 0.3_dp; bnd(4, 0, 1) = 0.3_dp
    bnd(1, 1, 1) = 0.06_dp; bnd(4, 1, 1) = -0.06_dp
    call sf_map_init(map, nfp, 1, 1, 4, 3, 0, 0, 0, status)
    call check(status == SF_OK, 'map init')
    ! what a failed coarse start leaves
    call sf_vacuum_export(never_set, '.', status)
    call check(status /= SF_OK, 'export of an exterior that was never set up is refused')
    call sf_map_set_boundary(map, bnd, 1, status)
    raxis = [1.0_dp, 0.0_dp]; zaxis = 0
    call sf_map_initial(map, raxis, zaxis, status)
    allocate (axis(3, 64*nfp))
    do i = 1, size(axis, 2)
        axis(:, i) = [cos(2*pi*(i - 1)/size(axis, 2)), sin(2*pi*(i - 1)/size(axis, 2)), 0.0_dp]
    end do
    dip%nfp = nfp; dip%r0 = 1; dip%mz = 1.0e5_dp
    allocate (th(64), ph(64), bt(3, 64), be(3, 64), x(3, 64))
    do i = 1, 8
        do j = 1, 8
            th(i + 8*(j - 1)) = 2*pi*(i - 0.37_dp)/8
            ph(i + 8*(j - 1)) = 2*pi*(j - 0.61_dp)/(8*nfp)
        end do
    end do
    do level = 1, 3
        nt = 16*level + 16
        block
            type(sf_vacuum_t) :: vac
            call sf_vacuum_init(vac, map, dip, axis, status, nsource=[nt, nt/4])
            call check(status == 0, 'vacuum init')
            call sf_vacuum_field(vac, th, ph, bt, status, xout=x)
            call check(status == SF_OK, 'dipole field')
            call dip%field(x, be, status)
            worst = maxval(norm2(bt, dim=1)); ref = maxval(norm2(be, dim=1))
            print '(a,2i4,a,es10.3,a,f7.3)', 'dipoles, sources', nt, nt/4, &
                ': max |B_t|/max |B_e| ', worst/ref, '  s ', vac%field_seconds
            if (level == 3) call check(worst/ref < 2.0e-3_dp, 'dipole field cancelled')
        end block
    end do
    block
        type(sf_vacuum_t) :: vac
        real(dp) :: tq(256), pq(256), bq(3, 256), xq(3, 256), xt(3)
        integer :: plane
        call sf_vacuum_init(vac, map, none, axis, status)
        vac%circulation = 1
        do plane = 1, 4
            do i = 1, 256
                tq(i) = 2*pi*(i - 0.5_dp)/256; pq(i) = 2*pi*(plane - 0.77_dp)/(4*nfp)
            end do
            call sf_vacuum_field(vac, tq, pq, bq, status, xout=xq)
            circ(plane) = 0
            do i = 1, 256
                call tangent(tq(i), pq(i), xt)
                circ(plane) = circ(plane) + dot_product(bq(:, i), xt)*2*pi/256
            end do
        end do
        print '(a,4es12.4)', 'unit circulation - 1: ', circ - 1
        call check(maxval(abs(circ - 1)) < 1.0e-8_dp, 'circulation of the filament field')
    end block
    block
        type(sf_vacuum_t) :: vac
        real(dp), allocatable :: ha(:, :), hd(:, :)
        integer(int64) :: c0, c1, c2, rate
        map%fixed(map%nbasis, :, SF_R) = .false.
        map%fixed(map%nbasis, 2:, SF_Z) = .false.
        call sf_vacuum_init(vac, map, dip, axis, status, nsource=[24, 4])
        vac%circulation = 0.5_dp
        ! unsymmetrised: the asymmetric part of dF/dc is checked as well
        vac%symmetric = .false.
        allocate (ha(2*map%nmode, 2*map%nmode), hd(2*map%nmode, 2*map%nmode))
        call system_clock(c0, rate)
        call vac%stiffness(map, ha, status)
        call check(status == SF_OK, 'force derivative')
        call system_clock(c1)
        ! step small enough that the O(step^2) error is below the tolerance
        vac%differenced = .true.; vac%fd_step = 3.0e-5_dp
        call vac%stiffness(map, hd, status)
        call check(status == SF_OK, 'differenced stiffness')
        call system_clock(c2)
        print '(a,es10.3,a,es10.3,a,2f8.3)', 'stiffness: derivative - differences ', &
            maxval(abs(ha - hd))/maxval(abs(hd)), ', max |h| ', maxval(abs(hd)), &
            ', s ', real(c1 - c0, dp)/rate, real(c2 - c1, dp)/rate
        ! 3.4e-7 with the coil-field gradient by differences, 1.3e-7 exact
        call check(maxval(abs(ha - hd)) < 2.5e-7_dp*maxval(abs(hd)), 'force derivative')
    end block
    block
        ! the point-source force integrates on the map grid, which must
        ! resolve |B_t|^2: the same boundary with 64 x 64 points per period
        type(sf_vacuum_t) :: src, x2
        type(sf_map_t) :: fine
        real(dp), allocatable :: gs(:, :, :), g1(:, :, :), g2(:, :, :)
        real(dp) :: dsrc, dgrid
        call sf_map_init(fine, nfp, 1, 1, 4, 3, 64, 64, 0, status)
        call sf_map_set_boundary(fine, bnd, 1, status)
        call sf_map_initial(fine, raxis, zaxis, status)
        fine%fixed = map%fixed
        call sf_vacuum_init(src, fine, dip, axis, status, nsource=[64, 16])
        call check(status == 0, 'vacuum init, fine sources')
        call sf_vacuum_init(x2, map, dip, axis, status)
        call check(status == 0, 'vacuum init, nystrom')
        src%circulation = 0.5_dp; src%hold_circulation = .true.
        x2%circulation = 0.5_dp; x2%hold_circulation = .true.; x2%nystrom = .true.
        allocate (gs, g1, g2, mold=map%y)
        gs = 0; g1 = 0; g2 = 0
        call src%force(fine, gs, status)
        call check(status == SF_OK, 'point-source force')
        x2%nystrom_grid = [48, 54]
        call x2%force(map, g1, status)
        call check(status == SF_OK, 'nystrom force, 48 x 54')
        x2%nystrom_grid = [64, 72]
        call x2%force(map, g2, status)
        call check(status == SF_OK, 'nystrom force, 64 x 72')
        dsrc = maxval(abs(g2 - gs))/maxval(abs(gs))
        dgrid = maxval(abs(g2 - g1))/maxval(abs(g2))
        print '(a,es10.3,a,es10.3)', 'nystrom force: - point sources ', dsrc, &
            ', 48 x 54 - 64 x 72 ', dgrid
        ! measured 1.0e-6 and 3.3e-7
        call check(dsrc < 1.0e-5_dp, 'nystrom force against point sources')
        call check(dgrid < 1.0e-5_dp, 'nystrom force converged in the grid')
        ! exact stiffness of the nystrom force against its central differences
        block
            real(dp), allocatable :: hx(:, :), hd(:, :), gp(:, :, :), gm(:, :, :)
            real(dp) :: eps
            integer :: col, kk, ff
            x2%nystrom_grid = [32, 36]; x2%symmetric = .false.
            allocate (hx(2*map%nmode, 2*map%nmode), hd(2*map%nmode, 2*map%nmode))
            allocate (gp, gm, mold=map%y)
            call x2%stiffness(map, hx, status)
            call check(status == SF_OK, 'nystrom stiffness')
            eps = 1.0e-5_dp; hd = 0
            do col = 1, 2*map%nmode
                kk = mod(col - 1, map%nmode) + 1; ff = merge(SF_R, SF_Z, col <= map%nmode)
                if (map%fixed(map%nbasis, kk, ff)) cycle
                map%y(map%nbasis, kk, ff) = map%y(map%nbasis, kk, ff) + eps
                gp = 0; call x2%force(map, gp, status)
                map%y(map%nbasis, kk, ff) = map%y(map%nbasis, kk, ff) - 2*eps
                gm = 0; call x2%force(map, gm, status)
                map%y(map%nbasis, kk, ff) = map%y(map%nbasis, kk, ff) + eps
                hd(1:map%nmode, col) = (gp(map%nbasis, :, SF_R) - gm(map%nbasis, :, SF_R))/(2*eps)
                hd(map%nmode + 1:, col) = (gp(map%nbasis, :, SF_Z) - gm(map%nbasis, :, SF_Z))/(2*eps)
            end do
            do col = 1, 2*map%nmode
                kk = mod(col - 1, map%nmode) + 1; ff = merge(SF_R, SF_Z, col <= map%nmode)
                if (map%fixed(map%nbasis, kk, ff)) hd(col, :) = 0
            end do
            print '(a,es10.3)', 'nystrom stiffness: exact - differences ', &
                maxval(abs(hx - hd))/maxval(abs(hd))
            call check(maxval(abs(hx - hd)) < 1.0e-8_dp*maxval(abs(hd)), 'nystrom stiffness')
        end block
    end block
    block
        ! exact stiffness of the axisymmetric (n = 0) boundary-integral force
        ! against its central differences
        type(sf_map_t) :: ax
        type(sf_vacuum_t) :: va
        real(dp) :: bax(4, 0:0, 0:2), eps
        real(dp), allocatable :: hx(:, :), hd(:, :), gp(:, :, :), gm(:, :, :)
        integer :: col, kk, ff
        bax = 0
        bax(1, 0, 0) = 1; bax(1, 0, 1) = 0.3_dp; bax(4, 0, 1) = 0.4_dp
        bax(1, 0, 2) = 0.03_dp; bax(4, 0, 2) = 0.02_dp
        call sf_map_init(ax, nfp, 2, 0, 4, 3, 0, 0, 0, status)
        call check(status == SF_OK, 'axisymmetric map init')
        call sf_map_set_boundary(ax, bax, 0, status)
        call sf_map_initial(ax, raxis(0:0), zaxis(0:0), status)
        call check(status == SF_OK, 'axisymmetric initial map')
        ax%fixed(ax%nbasis, :, SF_R) = .false.; ax%fixed(ax%nbasis, 2:, SF_Z) = .false.
        call sf_vacuum_init(va, ax, dip, axis, status)
        call check(status == 0, 'vacuum init, axisymmetric')
        va%circulation = 0.5_dp; va%hold_circulation = .true.; va%nystrom = .true.
        va%symmetric = .false.
        allocate (hx(2*ax%nmode, 2*ax%nmode), hd(2*ax%nmode, 2*ax%nmode))
        allocate (gp, gm, mold=ax%y)
        call va%stiffness(ax, hx, status)
        call check(status == SF_OK, 'axisymmetric stiffness')
        eps = 1.0e-5_dp; hd = 0
        do col = 1, 2*ax%nmode
            kk = mod(col - 1, ax%nmode) + 1; ff = merge(SF_R, SF_Z, col <= ax%nmode)
            if (ax%fixed(ax%nbasis, kk, ff)) cycle
            ax%y(ax%nbasis, kk, ff) = ax%y(ax%nbasis, kk, ff) + eps
            gp = 0; call va%force(ax, gp, status)
            ax%y(ax%nbasis, kk, ff) = ax%y(ax%nbasis, kk, ff) - 2*eps
            gm = 0; call va%force(ax, gm, status)
            ax%y(ax%nbasis, kk, ff) = ax%y(ax%nbasis, kk, ff) + eps
            hd(1:ax%nmode, col) = (gp(ax%nbasis, :, SF_R) - gm(ax%nbasis, :, SF_R))/(2*eps)
            hd(ax%nmode + 1:, col) = (gp(ax%nbasis, :, SF_Z) - gm(ax%nbasis, :, SF_Z))/(2*eps)
        end do
        do col = 1, 2*ax%nmode
            kk = mod(col - 1, ax%nmode) + 1; ff = merge(SF_R, SF_Z, col <= ax%nmode)
            if (ax%fixed(ax%nbasis, kk, ff)) hd(col, :) = 0
        end do
        print '(a,es10.3)', 'axisymmetric stiffness: exact - differences ', &
            maxval(abs(hx - hd))/maxval(abs(hd))
        call check(maxval(abs(hx - hd)) < 1.0e-7_dp*maxval(abs(hd)), 'axisymmetric stiffness')
    end block
    block
        ! vacuum energy W_v - W_inf = E - V (sf_vacuum_energy) with coil-like
        ! sources outside the plasma: its exact gradient against central
        ! differences, and the force (oint |B_v|^2/2 n) against minus that
        ! gradient on two Nystrom grids
        type(sf_vacuum_t) :: ve
        type(dipoles_t) :: outside
        type(sf_map_t) :: fm
        real(dp), allocatable :: ge(:), gd(:), gf(:, :, :)
        real(dp) :: e0, ep, em, eps, worst, dforce(2)
        integer :: col, kk, ff, level
        fm = map
        fm%fixed(fm%nbasis, :, 1:2) = .false.; fm%fixed(fm%nbasis, 1, SF_Z) = .true.
        outside%nfp = nfp; outside%r0 = 2; outside%mz = 1.0e6_dp
        call sf_vacuum_init(ve, fm, outside, axis, status)
        call check(status == 0, 'vacuum init, energy')
        ve%circulation = 0.5_dp; ve%hold_circulation = .true.; ve%nystrom = .true.
        allocate (ge(2*fm%nmode), gd(2*fm%nmode))
        allocate (gf, mold=fm%y)
        do level = 1, 2
            ve%nystrom_grid = [24, 27]*level
            call sf_vacuum_energy(ve, fm, e0, status, gradient=ge)
            call check(status == SF_OK, 'vacuum energy')
            gf = 0
            call ve%force(fm, gf, status)
            dforce(level) = max(maxval(abs(gf(fm%nbasis, :, SF_R) + ge(:fm%nmode))), &
                maxval(abs(gf(fm%nbasis, :, SF_Z) + ge(fm%nmode + 1:))))/maxval(abs(gf))
        end do
        eps = 1.0e-5_dp; gd = 0
        do col = 1, 2*fm%nmode
            kk = mod(col - 1, fm%nmode) + 1; ff = merge(SF_R, SF_Z, col <= fm%nmode)
            if (fm%fixed(fm%nbasis, kk, ff)) cycle
            fm%y(fm%nbasis, kk, ff) = fm%y(fm%nbasis, kk, ff) + eps
            call sf_vacuum_energy(ve, fm, ep, status)
            fm%y(fm%nbasis, kk, ff) = fm%y(fm%nbasis, kk, ff) - 2*eps
            call sf_vacuum_energy(ve, fm, em, status)
            fm%y(fm%nbasis, kk, ff) = fm%y(fm%nbasis, kk, ff) + eps
            gd(col) = (ep - em)/(2*eps)
        end do
        worst = maxval(abs(ge - gd))/maxval(abs(gd))
        print '(a,es10.3,a,2es10.3)', 'vacuum energy: gradient - differences ', worst, &
            ', force + gradient (24 x 27, 48 x 54) ', dforce
        call check(worst < 1.0e-7_dp, 'vacuum energy: exact gradient')
        ! measured 1.7e-5 and 9.3e-7
        call check(dforce(1) < 5.0e-5_dp .and. dforce(2) < 0.3_dp*dforce(1), &
            'vacuum energy: force and minus the energy gradient converge together')
        ! the filament 0.1 off the centre, 0.2 from Gamma: measured 6.2e-5
        ! and 2.0e-6; a volume swept from the filament with a cut-off band
        ! around it left 3.8e-5 on 48 x 54 and on 72 x 81
        do level = 1, 2
            block
                type(sf_vacuum_t) :: vo
                real(dp) :: off(3, size(axis, 2))
                off = axis
                off(1:2, :) = 1.1_dp*axis(1:2, :)
                call sf_vacuum_init(vo, fm, outside, off, status)
                call check(status == 0, 'vacuum init, filament off centre')
                vo%circulation = 0.5_dp; vo%hold_circulation = .true.; vo%nystrom = .true.
                vo%nystrom_grid = [24, 27]*level
                call sf_vacuum_energy(vo, fm, e0, status, gradient=ge)
                call check(status == SF_OK, 'vacuum energy, filament off centre')
                gf = 0
                call vo%force(fm, gf, status)
                dforce(level) = max(maxval(abs(gf(fm%nbasis, :, SF_R) + ge(:fm%nmode))), &
                    maxval(abs(gf(fm%nbasis, :, SF_Z) + ge(fm%nmode + 1:))))/maxval(abs(gf))
                ! the shell passes 0.1 from the filament, where V varies most
                if (level == 1) call taylor_check(vo, fm, 'filament off centre')
            end block
        end do
        print '(a,2es10.3)', 'vacuum energy, filament off centre: force + gradient ', dforce
        call check(dforce(2) < 5.0e-6_dp .and. dforce(2) < dforce(1), &
            'vacuum energy: force and minus the energy gradient converge with the filament off centre')
        ! the exact Hessian on 24 x 27 points
        ve%nystrom_grid = [24, 27]
        block
            real(dp), allocatable :: he(:, :), hd(:, :), gp(:), gm(:)
            allocate (he(2*fm%nmode, 2*fm%nmode), hd(2*fm%nmode, 2*fm%nmode))
            allocate (gp(2*fm%nmode), gm(2*fm%nmode))
            call sf_vacuum_energy(ve, fm, e0, status, hessian=he)
            call check(status == SF_OK, 'vacuum energy Hessian')
            hd = 0
            do col = 1, 2*fm%nmode
                kk = mod(col - 1, fm%nmode) + 1; ff = merge(SF_R, SF_Z, col <= fm%nmode)
                if (fm%fixed(fm%nbasis, kk, ff)) cycle
                fm%y(fm%nbasis, kk, ff) = fm%y(fm%nbasis, kk, ff) + eps
                call sf_vacuum_energy(ve, fm, ep, status, gradient=gp)
                fm%y(fm%nbasis, kk, ff) = fm%y(fm%nbasis, kk, ff) - 2*eps
                call sf_vacuum_energy(ve, fm, em, status, gradient=gm)
                fm%y(fm%nbasis, kk, ff) = fm%y(fm%nbasis, kk, ff) + eps
                hd(:, col) = (gp - gm)/(2*eps)
            end do
            worst = maxval(abs(he - hd))/maxval(abs(hd))
            print '(a,es10.3)', 'vacuum energy: Hessian - differences of the gradient ', worst
            call check(worst < 1.0e-7_dp, 'vacuum energy: Hessian is the derivative of the gradient')
        end block
        call taylor_check(ve, fm, 'outside dipoles')
    end block
    block
        ! the outside dipoles tabulated on a coarse mgrid (one period, 11 x
        ! 11 nodes, 8 planes) and interpolated by the spline, no filament:
        ! the energy is smooth in Gamma (with the local interpolant the
        ! second-order exponents fall to 2.7 and 2.2 at the small steps)
        integer, parameter :: nr = 11, np = 8
        type(sf_vacuum_t) :: vm
        type(dipoles_t) :: outside
        type(sf_mgrid_field_t) :: table
        type(sf_map_t) :: fm
        real(dp), allocatable :: bg(:, :, :, :, :)
        real(dp) :: xg(3, 1), bx(3, 1), rr, zz, pp
        integer :: l, jj
        fm = map
        fm%fixed(fm%nbasis, :, 1:2) = .false.; fm%fixed(fm%nbasis, 1, SF_Z) = .true.
        outside%nfp = nfp; outside%r0 = 2; outside%mz = 1.0e6_dp
        allocate (bg(3, nr, nr, np, 1))
        do l = 1, np
            pp = 2*pi*(l - 1)/(nfp*np)
            do jj = 1, nr
                zz = -0.5_dp + (jj - 1)/(nr - 1.0_dp)
                do i = 1, nr
                    rr = 0.5_dp + 1.1_dp*(i - 1)/(nr - 1)
                    xg(:, 1) = [rr*cos(pp), rr*sin(pp), zz]
                    call outside%field(xg, bx, status)
                    bg(:, i, jj, l, 1) = [bx(1, 1)*cos(pp) + bx(2, 1)*sin(pp), &
                        -bx(1, 1)*sin(pp) + bx(2, 1)*cos(pp), bx(3, 1)]
                end do
            end do
        end do
        call mgrid_basis_init(table%basis, bg, nfp, 0.5_dp, 1.6_dp, -0.5_dp, 0.5_dp, [1.0_dp], &
            5, status)
        call check(status == 0, 'mgrid table')
        call sf_mgrid_field_set_currents(table, [1.0_dp], status)
        call check(status == 0, 'mgrid spline')
        call sf_vacuum_init(vm, fm, table, axis, status)
        call check(status == 0, 'vacuum init, mgrid')
        vm%circulation = 0; vm%hold_circulation = .true.; vm%nystrom = .true.
        vm%nystrom_grid = [24, 27]
        call taylor_check(vm, fm, 'mgrid spline')
    end block
    block
        ! rebase of the vacuum term (docs/spline-fourier-map.md, (R1) to
        ! (R4)): the map shifted by 0.1 in R00 (axis and boundary) has t =
        ! 4/3 < 3/2 against the start, so the rebase is due; at a shift of
        ! 0.2 (t = 2/3) the shell of the start no longer exists, and after a
        ! rebase there the energy and its exact gradient do. Between two
        ! boundaries G1 and G2 valid for both bases the change of E - V is the
        ! same in both up to the quadrature error, (R2), which falls with the
        ! grid
        type(sf_vacuum_t) :: base, moved
        type(dipoles_t) :: outside
        type(sf_map_t) :: fm, g1, g2
        real(dp) :: e11, e12, e21, e22, de(2), e0, ep, em, eps, worst
        real(dp), allocatable :: ge(:), gd(:)
        integer :: level, col, kk, ff
        fm = map
        fm%fixed(fm%nbasis, :, 1:2) = .false.; fm%fixed(fm%nbasis, 1, SF_Z) = .true.
        outside%nfp = nfp; outside%r0 = 2; outside%mz = 1.0e6_dp
        g1 = fm; g1%y(:, 1, SF_R) = g1%y(:, 1, SF_R) + 0.1_dp
        ! G2: the m = 1, n = 0 boundary coefficients of G1 raised by 3 %
        g2 = g1
        where (g2%m == 1 .and. g2%n == 0)
            g2%y(g2%nbasis, :, SF_R) = 1.03_dp*g2%y(g2%nbasis, :, SF_R)
            g2%y(g2%nbasis, :, SF_Z) = 1.03_dp*g2%y(g2%nbasis, :, SF_Z)
        end where
        do level = 1, 2
            base = sf_vacuum_t()
            call sf_vacuum_init(base, fm, outside, axis, status)
            call check(status == 0, 'rebase: vacuum init')
            base%circulation = 0.5_dp; base%hold_circulation = .true.; base%nystrom = .true.
            base%nystrom_grid = [24, 27]*level
            call base%rebase(fm)
            call check(.not. base%rebase_due(fm), 'rebase: not due at the rebase boundary')
            call check(base%rebase_due(g1), 'rebase: due at t = 4/3')
            moved = base
            call moved%rebase(g1)
            call sf_vacuum_energy(base, g1, e11, status)
            call sf_vacuum_energy(base, g2, e12, status)
            call sf_vacuum_energy(moved, g1, e21, status)
            call sf_vacuum_energy(moved, g2, e22, status)
            call check(status == SF_OK, 'rebase: energies on both bases')
            de(level) = abs((e22 - e21) - (e12 - e11))/abs(e12 - e11)
        end do
        print '(a,2es10.3)', 'rebase: change of E - V between two boundaries, base A - base B' &
            //' over the change (24 x 27, 48 x 54) ', de
        ! measured 1.3e-5 and 1.1e-7
        call check(de(1) < 1.0e-4_dp .and. de(2) < 0.1_dp*de(1), &
            'rebase: E - V changes by a constant up to the quadrature error')
        g1%y(:, 1, SF_R) = g1%y(:, 1, SF_R) + 0.1_dp
        call sf_vacuum_energy(base, g1, e0, status)
        call check(status /= SF_OK, 'rebase: the shell of the start ends at t < 1')
        moved%nystrom_grid = [24, 27]
        call moved%rebase(g1)
        allocate (ge(2*g1%nmode), gd(2*g1%nmode))
        call sf_vacuum_energy(moved, g1, e0, status, gradient=ge)
        call check(status == SF_OK, 'rebase: energy on the rebased shell')
        eps = 1.0e-5_dp; gd = 0
        do col = 1, 2*g1%nmode
            kk = mod(col - 1, g1%nmode) + 1; ff = merge(SF_R, SF_Z, col <= g1%nmode)
            if (g1%fixed(g1%nbasis, kk, ff)) cycle
            g1%y(g1%nbasis, kk, ff) = g1%y(g1%nbasis, kk, ff) + eps
            call sf_vacuum_energy(moved, g1, ep, status)
            g1%y(g1%nbasis, kk, ff) = g1%y(g1%nbasis, kk, ff) - 2*eps
            call sf_vacuum_energy(moved, g1, em, status)
            g1%y(g1%nbasis, kk, ff) = g1%y(g1%nbasis, kk, ff) + eps
            gd(col) = (ep - em)/(2*eps)
        end do
        worst = maxval(abs(ge - gd))/maxval(abs(gd))
        print '(a,es10.3)', 'rebase: gradient - differences on the rebased shell ', worst
        call check(worst < 1.0e-7_dp, 'rebase: exact gradient after the rebase')
    end block
    call check_asymmetric()
    if (.not. ok) error stop 1
contains
    subroutine check_asymmetric()
        ! Turning boundary and dipoles about the vertical axis by three points
        ! of the 24 x 27 grid fills the sine coefficients of R and the
        ! cosine coefficients of Z and leaves the vacuum energy unchanged. Then a
        ! boundary that no turn makes symmetric: exact gradient against
        ! differences, exact Hessian, and the exact stiffness of the
        ! boundary-integral force, of the point-source force and of the
        ! axisymmetric force along one direction against differences.
        type(sf_vacuum_t) :: vac
        type(sf_map_t) :: sym, asym
        type(dipoles_t) :: outside
        real(dp) :: b(4, -1:1, 0:1), turn, d, e(2), eps
        real(dp), allocatable :: g(:, :, :), h(:, :), v(:), fp(:), fm(:), ge(:)
        integer :: m, n, k, kind
        turn = 3*2*pi/(27*nfp); eps = 1.0e-5_dp
        outside%nfp = nfp; outside%r0 = 2; outside%mz = 1.0e6_dp
        b = bnd
        do m = 0, 1
            do n = -1, 1
                d = -n*nfp*turn
                b(2, n, m) = -bnd(1, n, m)*sin(d); b(1, n, m) = bnd(1, n, m)*cos(d)
                b(3, n, m) = bnd(4, n, m)*sin(d); b(4, n, m) = bnd(4, n, m)*cos(d)
            end do
        end do
        do k = 1, 2
            if (k == 2) outside%turn = -turn
            vac = sf_vacuum_t()
            if (k == 1) then
                sym = map
                call sf_vacuum_init(vac, sym, outside, axis, status)
            else
                call asymmetric_map(asym, b, 1)
                call sf_vacuum_init(vac, asym, outside, axis, status)
            end if
            call check(status == SF_OK, 'asymmetric: vacuum init')
            vac%circulation = 0.5_dp; vac%hold_circulation = .true.; vac%nystrom = .true.
            vac%nystrom_grid = [24, 27]
            if (k == 1) call sf_vacuum_energy(vac, sym, e(1), status)
            if (k == 2) call sf_vacuum_energy(vac, asym, e(2), status)
        end do
        print '(a,es10.3)', 'turned torus: change of the vacuum energy ', abs(e(2)/e(1) - 1)
        call check(abs(e(2)/e(1) - 1) < 1.0e-11_dp, 'turned torus: vacuum energy')
        b(2, 1, 1) = b(2, 1, 1) + 0.02_dp; b(3, 0, 1) = 0.05_dp; b(3, 0, 0) = 0.03_dp
        do kind = 1, 4
            ! 1: energy, 2: boundary integral, 3: point sources, 4: axisymmetric
            call asymmetric_map(asym, b(:, merge(0, -1, kind == 4):merge(0, 1, kind == 4), :), &
                merge(0, 1, kind == 4))
            vac = sf_vacuum_t()
            call sf_vacuum_init(vac, asym, outside, axis, status)
            call check(status == SF_OK, 'asymmetric: vacuum init')
            vac%circulation = 0.5_dp; vac%hold_circulation = .true.; vac%nystrom = .true.
            vac%nystrom_grid = [24, 27]
            vac%nystrom = kind /= 3
            if (kind == 1) call taylor_check(vac, asym, 'asymmetric')
            if (allocated(v)) deallocate (v, fp, fm, ge, h, g)
            allocate (v(2*asym%nmode), fp(2*asym%nmode), fm(2*asym%nmode), ge(2*asym%nmode))
            allocate (h(2*asym%nmode, 2*asym%nmode), g(asym%nbasis, asym%nmode, 3))
            v = [(cos(1.7_dp*k), k=1, size(v))]
            where (reshape(asym%fixed(asym%nbasis, :, SF_R:SF_Z), [size(v)])) v = 0
            if (kind == 1) then
                call sf_vacuum_energy(vac, asym, d, status, gradient=ge, hessian=h)
            else
                call vac%stiffness(asym, h, status)
            end if
            call check(status == SF_OK, 'asymmetric: derivative')
            do k = 1, 2
                asym%y(asym%nbasis, :, SF_R:SF_Z) = asym%y(asym%nbasis, :, SF_R:SF_Z) &
                    + merge(1, -2, k == 1)*eps*reshape(v, [asym%nmode, 2])
                g = 0
                if (kind == 1) then
                    call sf_vacuum_energy(vac, asym, e(k), status, gradient=fm)
                else
                    call vac%force(asym, g, status)
                    fm = reshape(g(asym%nbasis, :, SF_R:SF_Z), [size(fm)])
                end if
                if (k == 1) fp = fm
            end do
            if (kind == 1) then
                d = abs((e(1) - e(2))/(2*eps) - dot_product(ge, v))/abs(dot_product(ge, v))
                print '(a,es10.3)', 'asymmetric: gradient of the vacuum energy - differences ', d
                call check(d < 1.0e-7_dp, 'asymmetric: gradient of the vacuum energy')
            end if
            fp = (fp - fm)/(2*eps); fm = matmul(h, v)
            where (reshape(asym%fixed(asym%nbasis, :, SF_R:SF_Z), [size(v)])) fm = 0
            d = maxval(abs(fm - fp))/maxval(abs(fp))
            print '(a,i2,a,es10.3)', 'asymmetric: derivative', kind, ' - differences ', d
            call check(d < merge(1.0e-5_dp, 1.0e-7_dp, kind == 3), 'asymmetric: derivative')
        end do
    end subroutine
    subroutine asymmetric_map(out, b, ntor)
        type(sf_map_t), intent(out) :: out
        real(dp), intent(in) :: b(:, :, :)
        integer, intent(in) :: ntor
        real(dp) :: rc(0:ntor), zs(0:ntor), rs(0:ntor), zc(0:ntor)
        call sf_map_init(out, nfp, 1, ntor, 4, 3, 0, 0, 0, status, asymmetric=.true.)
        call sf_map_set_boundary(out, b, ntor, status)
        call sf_map_centroid_axis(out, rc, zs, rs, zc)
        call sf_map_initial(out, rc, zs, status, raxis_sin=rs, zaxis_cos=zc)
        call sf_map_free_boundary(out)
        call check(status == SF_OK, 'asymmetric map')
    end subroutine
    subroutine taylor_check(vac, fm, label)
        ! E - V at c + h d against its exact gradient g and Hessian H, d a
        ! fixed direction of the free coefficients with max |d| = 1 m:
        ! r1 = |E(c + h d) - E(c) - h g.d| = O(h^2) and r2 = |r1 - h^2/2
        ! d.H d| = O(h^3) for h = 1e-2 .. 1e-4 m; H symmetric to rounding
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(inout) :: fm
        character(*), intent(in) :: label
        real(dp), allocatable :: g(:), h(:, :), d(:), y0(:, :, :)
        real(dp) :: e0, e, hs(5), r1(5), r2(5), p1(4), p2(4), asym, lin, quad
        integer :: col, kk, ff, q, st
        allocate (g(2*fm%nmode), h(2*fm%nmode, 2*fm%nmode), d(2*fm%nmode))
        call sf_vacuum_energy(vac, fm, e0, st, gradient=g, hessian=h)
        call check(st == SF_OK, label//': energy Hessian')
        asym = maxval(abs(h - transpose(h)))/maxval(abs(h))
        do col = 1, 2*fm%nmode
            kk = mod(col - 1, fm%nmode) + 1; ff = merge(SF_R, SF_Z, col <= fm%nmode)
            d(col) = merge(0.0_dp, cos(1.7_dp*col + 0.3_dp), fm%fixed(fm%nbasis, kk, ff))
        end do
        d = d/maxval(abs(d))
        lin = dot_product(g, d); quad = dot_product(d, matmul(h, d))
        y0 = fm%y
        do q = 1, 5
            hs(q) = 1.0e-2_dp*10.0_dp**(-0.5_dp*(q - 1))
            fm%y(fm%nbasis, :, SF_R) = y0(fm%nbasis, :, SF_R) + hs(q)*d(:fm%nmode)
            fm%y(fm%nbasis, :, SF_Z) = y0(fm%nbasis, :, SF_Z) + hs(q)*d(fm%nmode + 1:)
            call sf_vacuum_energy(vac, fm, e, st)
            call check(st == SF_OK, label//': energy along the direction')
            r1(q) = abs(e - e0 - hs(q)*lin)
            r2(q) = abs(e - e0 - hs(q)*lin - 0.5_dp*hs(q)**2*quad)
        end do
        fm%y = y0
        p1 = log(r1(:4)/r1(2:))/log(hs(:4)/hs(2:))
        p2 = log(r2(:4)/r2(2:))/log(hs(:4)/hs(2:))
        print '(2a,es23.15,a,es10.3,a,4f6.2,a,4f6.2,a,2es10.3)', label, ': E - V ', e0, &
            ', |H - H^T|/|H| ', asym, ', Taylor exponents first order', p1, &
            ', second order', p2, ', r2 at the ends', r2(1), r2(5)
        call check(asym < 1.0e-12_dp, label//': Hessian symmetric')
        call check(all(abs(p2 - 3) < 0.2_dp), label//': Taylor remainder of third order')
        call check(all(abs(p1 - 2) < 0.2_dp), label//': first-order remainder of second order')
    end subroutine

    subroutine tangent(t, p, xt)
        real(dp), intent(in) :: t, p
        real(dp), intent(out) :: xt(3)
        real(dp) :: rt, zt
        rt = -0.3_dp*sin(t) - 0.06_dp*sin(t - nfp*p)
        zt = 0.3_dp*cos(t) - 0.06_dp*cos(t - nfp*p)
        xt = [rt*cos(p), rt*sin(p), zt]
    end subroutine
    subroutine check(cond, what)
        logical, intent(in) :: cond
        character(*), intent(in) :: what
        if (.not. cond) then
            print '(2a)', 'FAIL ', what
            ok = .false.
        end if
    end subroutine
end program
