module sf_fb_test_fields
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    implicit none
    ! nfp z dipoles of moment mz at radius r0 inside the plasma: their field
    ! is curl free and decays outside Gamma, so the exterior field of
    ! B . n = 0 vanishes, B_e + grad u = 0.
    type, extends(sf_external_field_t) :: dipoles_t
        integer :: nfp = 1
        real(dp) :: r0 = 1, mz = 1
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
                c = self%r0*[cos(2*acos(-1.0_dp)*s/self%nfp), sin(2*acos(-1.0_dp)*s/self%nfp), 0.0_dp]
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
        real(dp) :: c(3), r(3), d, m(3), mr
        integer :: k, s, a, i
        ! second derivatives not provided
        status = 1
        if (present(h)) return
        m = [0.0_dp, 0.0_dp, self%mz]
        b = 0; j = 0
        do k = 1, size(x, 2)
            do s = 0, self%nfp - 1
                c = self%r0*[cos(2*acos(-1.0_dp)*s/self%nfp), sin(2*acos(-1.0_dp)*s/self%nfp), 0.0_dp]
                r = x(:, k) - c; d = norm2(r); mr = dot_product(m, r)
                b(:, k) = b(:, k) + 1.0e-7_dp*(3*mr*r/d**5 - m/d**3)
                do i = 1, 3
                    do a = 1, 3
                        j(a, i, k) = j(a, i, k) + 1.0e-7_dp*(3*(m(i)*r(a) + m(a)*r(i) &
                            + merge(mr, 0.0_dp, a == i))/d**5 - 15*mr*r(a)*r(i)/d**7)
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
    ! and the derivative of the boundary force (dipoles plus circulation),
    ! unsymmetrised, against central differences of the force.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_initial, SF_OK, SF_R, SF_Z
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, &
        sf_vacuum_field
    use sf_fb_test_fields, only: dipoles_t, no_field_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: nfp = 3
    type(sf_map_t) :: map
    type(dipoles_t) :: dip
    type(no_field_t) :: none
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
    if (.not. ok) error stop 1
contains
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
