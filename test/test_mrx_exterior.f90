module mrx_exterior_test_fields
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! B = -grad w + b0 r0/R e_phi, w = sum q/(4 pi |x - y|) over point charges
    ! y(:, k) inside Gamma and their nfp rotated copies; w decays and is
    ! harmonic outside Gamma, so the exterior potential of B_e = -grad w is
    ! u = w and the exterior field vanishes.
    type, extends(sf_external_field_t) :: test_field_t
        integer :: nfp = 1
        real(dp) :: b0r0 = 0
        real(dp), allocatable :: q(:), y(:, :)
    contains
        procedure :: field => test_field
        procedure :: field_jacobian => test_field_jacobian
    end type
contains
    subroutine test_field(self, x, b, status)
        class(test_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: d(3)
        integer :: k, j, s
        do k = 1, size(x, 2)
            b(:, k) = self%b0r0*[-x(2, k), x(1, k), 0.0_dp]/(x(1, k)**2 + x(2, k)**2)
            do j = 1, size(self%q)
                do s = 0, self%nfp - 1
                    d = x(:, k) - rotated(self, j, s)
                    b(:, k) = b(:, k) + self%q(j)*d/(4*pi*norm2(d)**3)
                end do
            end do
        end do
        status = 0
    end subroutine

    subroutine test_field_jacobian(self, x, b, j, status, h)
        ! with t = (-x2, x1, 0), P = (x1, x2, 0), rho2 = |P|^2 and d the
        ! distance vector of a charge, r = |d|:
        !   d(t/rho2) = dt/rho2 - 2 t P/rho2^2,
        !   d(d/r^3)  = I/r^3 - 3 d d/r^5,
        ! and their derivatives for h
        class(test_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp) :: d(3), t(3), p(3), dt(3, 3), eye(3, 3), r, rho2, c
        integer :: k, jj, s, a, i, l
        eye = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        dt = 0; dt(1, 2) = -1; dt(2, 1) = 1
        call test_field(self, x, b, status)
        j = 0
        if (present(h)) h = 0
        do k = 1, size(x, 2)
            t = [-x(2, k), x(1, k), 0.0_dp]; p = [x(1, k), x(2, k), 0.0_dp]
            rho2 = x(1, k)**2 + x(2, k)**2
            do i = 1, 3
                j(:, i, k) = self%b0r0*(dt(:, i)/rho2 - 2*t*p(i)/rho2**2)
            end do
            if (present(h)) then
                do l = 1, 3
                    do i = 1, 3
                        h(:, i, l, k) = self%b0r0*(-2*(dt(:, i)*p(l) + dt(:, l)*p(i) &
                            + t*eye(i, l)*merge(1, 0, i < 3))/rho2**2 + 8*t*p(i)*p(l)/rho2**3)
                    end do
                end do
            end if
            do jj = 1, size(self%q)
                do s = 0, self%nfp - 1
                    d = x(:, k) - rotated(self, jj, s)
                    r = norm2(d); c = self%q(jj)/(4*pi)
                    do i = 1, 3
                        j(:, i, k) = j(:, i, k) + c*(eye(:, i)/r**3 - 3*d*d(i)/r**5)
                    end do
                    if (.not. present(h)) cycle
                    do l = 1, 3
                        do i = 1, 3
                            do a = 1, 3
                                h(a, i, l, k) = h(a, i, l, k) + c*(-3*(eye(a, i)*d(l) &
                                    + eye(a, l)*d(i) + eye(i, l)*d(a))/r**5 &
                                    + 15*d(a)*d(i)*d(l)/r**7)
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end subroutine

    real(dp) function potential(self, x) result(w)
        type(test_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        integer :: j, s
        w = 0
        do j = 1, size(self%q)
            do s = 0, self%nfp - 1
                w = w + self%q(j)/(4*pi*norm2(x - rotated(self, j, s)))
            end do
        end do
    end function

    function rotated(self, j, s) result(p)
        type(test_field_t), intent(in) :: self
        integer, intent(in) :: j, s
        real(dp) :: p(3), c, sn
        c = cos(2*pi*s/self%nfp); sn = sin(2*pi*s/self%nfp)
        p = [c*self%y(1, j) - sn*self%y(2, j), sn*self%y(1, j) + c*self%y(2, j), self%y(3, j)]
    end function
end module mrx_exterior_test_fields

program test_mrx_exterior
    ! X2 exterior of a relaxed equilibrium (docs/equilibrium-mrxmhd.md
    ! (10)-(13)) on a 3D boundary of two field periods:
    ! - exact field: for B_e = -grad w of point charges inside Gamma the
    !   potential is u = w and the exterior field vanishes;
    ! - circulation: with only the filament, oint B . dX/dtheta dtheta = c;
    ! - invariance: adding the charges to a toroidal field leaves B^2/2 on
    !   the map grid unchanged;
    ! - resampling of a trigonometric polynomial to the map grid is exact;
    ! - the exact derivative of B^2/2 on the map grid along boundary changes
    !   and the second derivative of the test field agree with central
    !   differences;
    ! - the plasma-boundary columns of the free-boundary Jacobian agree with
    !   central differences of the residual.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use mrx_exterior_test_fields, only: test_field_t, potential, pi
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, SF_OK
    use milca_mrx_exterior, only: mrx_exterior_t, mrx_exterior_init, mrx_exterior_field, &
        mrx_exterior_pressure, mrx_exterior_pressure_jvp, mrx_exterior_resample, &
        mrx_exterior_grid, MRX_EXT_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_check, MRX_EQ_OK
    implicit none
    integer, parameter :: nfp = 2, mpol = 3, ntor = 2
    type(sf_map_t) :: mp
    type(test_field_t) :: charges, wire, both
    type(mrx_exterior_t) :: ext
    real(dp), allocatable :: x(:, :), pts(:, :), b(:, :), u(:), w(:), e1(:, :), e2(:, :)
    real(dp) :: raxis(0:ntor), zaxis(0:ntor), bnd(4, -ntor:ntor, 0:mpol), err, circ
    integer :: status, nt, np, k, i, j, ig
    integer, parameter :: grids(2, 2) = reshape([32, 48, 48, 72], [2, 2])
    real(dp) :: errs(2, 2)
    call sf_map_init(mp, nfp, mpol, ntor, 4, 3, 0, 0, 0, status)
    if (status /= SF_OK) error stop 'map'
    bnd = 0
    bnd(1, 0, 0) = 3; bnd(1, 0, 1) = 1; bnd(4, 0, 1) = 1
    bnd(1, 1, 1) = 0.15_dp; bnd(4, 1, 1) = -0.15_dp
    bnd(1, 1, 0) = 0.1_dp; bnd(4, 1, 0) = 0.1_dp
    call sf_map_set_boundary(mp, bnd, ntor, status)
    if (status /= SF_OK) error stop 'boundary'
    x = mp%y(mp%nbasis, :, 1:2)
    call sf_map_centroid_axis(mp, raxis, zaxis)
    charges%nfp = nfp
    charges%q = [1.0_dp, -0.4_dp]
    charges%y = reshape([3.1_dp, 0.0_dp, 0.0_dp, 0.0_dp, 2.9_dp, 0.1_dp], [3, 2])
    wire%b0r0 = 3
    allocate (wire%q(0), wire%y(3, 0))
    both = charges
    both%b0r0 = 3

    ! exact field on two grids: the errors fall with the grid
    do ig = 1, 2
        call mrx_exterior_init(ext, nfp, charges, 0.0_dp, raxis, zaxis, status, grid=grids(:, ig))
        if (status /= MRX_EXT_OK) error stop 'init'
        call mrx_exterior_grid(ext, mp, x, nt, np)
        if (allocated(pts)) deallocate (pts, b, u, w)
        allocate (pts(3, nt*np), b(3, nt*np), u(nt*np), w(nt*np))
        call mrx_exterior_field(ext, mp, x, pts, b, status, u)
        if (status /= MRX_EXT_OK) error stop 'field'
        do k = 1, nt*np
            w(k) = potential(charges, pts(:, k))
        end do
        err = maxval(abs(u - w))/maxval(abs(w))
        call charges%field(pts, b, status)
        circ = maxval(norm2(b, 1))
        call mrx_exterior_field(ext, mp, x, pts, b, status)
        circ = maxval(norm2(b, 1))/circ
        print '(a,2i4,a,es10.3,a,es10.3)', 'charges, grid ', nt, np, ': max |u - w|/max |w| ', err, &
            '  max |B|/max |B_e| ', circ
        errs(:, ig) = [err, circ]
    end do
    if (.not. all(errs(:, 2) < errs(:, 1)/5)) error stop 'exterior error does not fall with the grid'
    if (.not. errs(1, 2) < 3e-6_dp) error stop 'exterior potential'
    if (.not. errs(2, 2) < 1e-5_dp) error stop 'exterior field of the charges'
    ! circulation of the filament field
    wire%b0r0 = 0
    call mrx_exterior_init(ext, nfp, wire, 0.7_dp, raxis, zaxis, status, grid=[48, 72])
    call mrx_exterior_field(ext, mp, x, pts, b, status)
    if (status /= MRX_EXT_OK) error stop 'field (filament)'
    circ = 0
    do j = 1, np
        do i = 1, nt
            k = i + (j - 1)*nt
            circ = circ + 2*pi*dot_product(b(:, k), theta_tangent(i, j))/(nt*np)
        end do
    end do
    print '(a,es10.3)', 'filament: |circulation - c|/c        ', abs(circ - 0.7_dp)/0.7_dp
    if (.not. abs(circ - 0.7_dp) < 1e-9_dp) error stop 'circulation'
    wire%b0r0 = 3

    ! invariance of B^2/2 on the map grid
    allocate (e1(mp%ntheta, mp%nphi), e2(mp%ntheta, mp%nphi))
    call mrx_exterior_init(ext, nfp, wire, 0.0_dp, raxis, zaxis, status, grid=[48, 72])
    call mrx_exterior_pressure(ext, mp, x, e1, status)
    if (status /= MRX_EXT_OK) error stop 'pressure'
    call mrx_exterior_init(ext, nfp, both, 0.0_dp, raxis, zaxis, status, grid=[48, 72])
    call mrx_exterior_pressure(ext, mp, x, e2, status)
    if (status /= MRX_EXT_OK) error stop 'pressure (charges)'
    err = maxval(abs(e2 - e1))/maxval(abs(e1))
    print '(a,es10.3)', 'charges added: max |dB^2|/max B^2     ', err
    if (.not. err < 1e-6_dp) error stop 'invariance'

    call resample_check()
    call derivative_check()
    call jacobian_check()
contains
    function theta_tangent(i, j) result(t)
        ! dX/dtheta of Gamma at grid point (i, j)
        integer, intent(in) :: i, j
        real(dp) :: t(3), th, ph, a, rt, zt
        integer :: kk
        th = 2*pi*(i - 1)/nt; ph = 2*pi*(j - 1)/(np*nfp)
        rt = 0; zt = 0
        do kk = 1, mp%nmode
            a = mp%m(kk)*th - mp%n(kk)*nfp*ph
            rt = rt - mp%m(kk)*x(kk, 1)*sin(a); zt = zt + mp%m(kk)*x(kk, 2)*cos(a)
        end do
        t = [rt*cos(ph), rt*sin(ph), zt]
    end function

    subroutine resample_check()
        ! f = 1 + cos(2 theta - 3 nfp phi) + sin(5 theta + 4 nfp phi)
        real(dp) :: f(20, 11), g(mp%ntheta, mp%nphi), exact
        integer :: ii, jj
        do jj = 1, 11
            do ii = 1, 20
                f(ii, jj) = trig(2*pi*(ii - 1)/20, 2*pi*(jj - 1)/(11*nfp))
            end do
        end do
        call mrx_exterior_resample(mp, f, g)
        err = 0
        do jj = 1, mp%nphi
            do ii = 1, mp%ntheta
                exact = trig(mp%theta(ii), mp%phi(jj))
                err = max(err, abs(g(ii, jj) - exact))
            end do
        end do
        print '(a,es10.3)', 'resampling: max error                 ', err
        if (.not. err < 1e-13_dp) error stop 'resampling'
    end subroutine

    real(dp) function trig(th, ph)
        real(dp), intent(in) :: th, ph
        trig = 1 + cos(2*th - 3*nfp*ph) + sin(5*th + 4*nfp*ph)
    end function

    subroutine derivative_check()
        ! B^2/2 with coils, charges and filament (c = 0.4) along three boundary
        ! changes: one R mode, one Z mode and all modes together
        real(dp), parameter :: step = 1e-5_dp
        real(dp) :: dx(mp%nmode, 2, 3), e(mp%ntheta, mp%nphi), de(mp%ntheta, mp%nphi, 3)
        real(dp) :: ep(mp%ntheta, mp%nphi), em(mp%ntheta, mp%nphi), herr
        real(dp) :: p(3, 2), bb(3, 2), jp(3, 3, 2), jm(3, 3, 2), hh(3, 3, 3, 2)
        integer :: c, kk, l
        dx = 0
        dx(2, 1, 1) = 0.1_dp
        dx(3, 2, 2) = 0.1_dp
        do kk = 1, mp%nmode
            dx(kk, :, 3) = 0.05_dp*[cos(1.0_dp*kk), sin(2.0_dp*kk)]
        end do
        call mrx_exterior_init(ext, nfp, both, 0.4_dp, raxis, zaxis, status, grid=[32, 48])
        if (status /= MRX_EXT_OK) error stop 'init (derivative)'
        call mrx_exterior_pressure_jvp(ext, mp, x, dx, e, de, status)
        if (status /= MRX_EXT_OK) error stop 'pressure derivative'
        err = 0
        do c = 1, 3
            call mrx_exterior_pressure(ext, mp, x + step*dx(:, :, c), ep, status)
            if (status /= MRX_EXT_OK) error stop 'pressure (+)'
            call mrx_exterior_pressure(ext, mp, x - step*dx(:, :, c), em, status)
            if (status /= MRX_EXT_OK) error stop 'pressure (-)'
            err = max(err, maxval(abs(de(:, :, c) - (ep - em)/(2*step))) &
                      /maxval(abs(de(:, :, c))))
        end do
        print '(a,es10.3)', 'dB^2/2 against central differences    ', err
        if (.not. err < 1e-8_dp) error stop 'exterior derivative'
        ! second derivative of the test field
        p(:, 1) = [3.6_dp, 0.4_dp, 0.3_dp]; p(:, 2) = [-0.5_dp, 2.4_dp, -0.6_dp]
        call both%field_jacobian(p, bb, jp, status, hh)
        herr = 0
        do l = 1, 3
            call both%field_jacobian(p + step*spread(eye3(l), 2, 2), bb, jp, status)
            call both%field_jacobian(p - step*spread(eye3(l), 2, 2), bb, jm, status)
            herr = max(herr, maxval(abs(hh(:, :, l, :) - (jp - jm)/(2*step)))/maxval(abs(hh)))
        end do
        print '(a,es10.3)', 'test-field Hessian against differences ', herr
        if (.not. herr < 1e-8_dp) error stop 'test-field hessian'
    end subroutine

    function eye3(l) result(v)
        integer, intent(in) :: l
        real(dp) :: v(3)
        v = 0; v(l) = 1
    end function

    subroutine jacobian_check()
        ! one region with mu = 0.3, pressure and a toroidal current outside
        type(mrx_equilibrium_t) :: eq
        real(dp) :: xx(mp%nmode, 2, 1), jerr
        xx(:, :, 1) = x
        call mrx_eq_init(eq, nfp, mpol, ntor, 4, 3, xx, raxis, zaxis, [0.3_dp], [0.5_dp], &
                         [3.0_dp], [0.0_dp], status, external=wire, c_ext=0.4_dp, x2_grid=[24, 36])
        if (status /= MRX_EQ_OK) error stop 'equilibrium init'
        call mrx_eq_check(eq, 1, 1e-6_dp, jerr, status)
        if (status /= MRX_EQ_OK) error stop 'jacobian'
        print '(a,es10.3)', 'free-boundary Jacobian against central differences ', jerr
        if (.not. jerr < 1e-7_dp) error stop 'free-boundary jacobian'
    end subroutine
end program test_mrx_exterior
