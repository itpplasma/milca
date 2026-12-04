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
    ! (8)-(11)) on a 3D boundary of two field periods:
    ! - exact field: for B_e = -grad w of point charges inside Gamma the
    !   potential is u = w and the exterior field vanishes;
    ! - circulation: with only the filament, oint B . dX/dtheta dtheta = c;
    ! - invariance: adding the charges to a toroidal field leaves B^2/2 on
    !   the map grid unchanged;
    ! - resampling of a trigonometric polynomial to the map grid is exact;
    ! - the plasma-boundary columns of the free-boundary Jacobian agree with
    !   central differences of the residual.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use mrx_exterior_test_fields, only: test_field_t, potential, pi
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, SF_OK
    use milca_mrx_exterior, only: mrx_exterior_t, mrx_exterior_init, mrx_exterior_field, &
        mrx_exterior_pressure, mrx_exterior_resample, mrx_exterior_grid, MRX_EXT_OK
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
        if (.not. jerr < 1e-5_dp) error stop 'free-boundary jacobian'
    end subroutine
end program test_mrx_exterior
