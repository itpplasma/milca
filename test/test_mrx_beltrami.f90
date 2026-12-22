program test_mrx_beltrami
    ! Relaxed region (docs/equilibrium-mrxmhd.md, gate M1) against exact fields:
    ! - mu = 0: B = e_phi/R, A = -ln R e_Z, in a rotating ellipse (two field
    !   periods), with B.n /= 0 on the boundary;
    ! - mu = 3: psi = R J1(k R) cos(l Z), k^2 + l^2 = mu^2,
    !     B = grad psi x grad phi + mu psi grad phi
    !       = (l J1(kR) sin(lZ), mu J1(kR) cos(lZ), k J0(kR) cos(lZ)) in (R, phi, Z),
    !   A = B/mu, in the flux surface psi = 0.42 around its axis (B.n = 0),
    !   and in the annulus between psi = 0.48 and psi = 0.42;
    ! With the argument DATADIR (tables of benchmarks/nn1_qa/qa_data.py) also mu = 0 in the
    ! precise-QA boundary against the Biot-Savart field of its 16 coils
    ! (docs/nn1-qa-benchmark.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_centroid_axis, sf_map_initial, SF_OK
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_set_trace, mrx_solve, &
        mrx_field_grid, mrx_vector_field, mrx_interface_force, mrx_surface_field, MRX_OK, &
        mrx_set_fluxes, mrx_shape_action, mrx_response, mrx_asym_map
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_a_cart, &
        coil_set_b_cart
    implicit none
    ! Static program variables: the internal procedures passed as arguments
    ! then need no trampoline to reach them.
    save
    real(dp), parameter :: mu = 3, kr = 2.404825557695773_dp, level = 0.42_dp, z0 = 0.1_dp
    integer, parameter :: degree = 3, msurf = 16
    type(coil_set_t) :: coils
    real(dp), allocatable :: currents(:), qa_bnd(:, :, :)
    real(dp) :: lz, surf(4, 0:0, 0:msurf), core(4, 0:0, 0:msurf), ell(4, -1:1, 0:1), e(3), dmu, fd
    integer :: qa_nfp = 0, qa_nb = 0, i
    character(256) :: datadir
    lz = sqrt(mu**2 - kr**2)
    ell = 0
    ell(1, 0, 0) = 1; ell(1, 0, 1) = 0.3_dp; ell(4, 0, 1) = 0.3_dp
    ell(1, 1, 1) = 0.06_dp; ell(4, 1, 1) = -0.06_dp
    call flux_surface(level, surf)
    call flux_surface(0.48_dp, core)

    do i = 1, 3
        e(i) = case_error(2, 8, 4, 2**(i + 1), ell, 1, 0.0_dp, vacuum_a, vacuum_b)
        print '(a,i3,a,es10.3)', 'vacuum, elements ', 2**(i + 1), ': L2 error of B ', e(i)
    end do
    call check_order(e, 'vacuum radial order')
    do i = 1, 3
        e(i) = case_error(2, 2 + 2*i, 2*i, 32, ell, 1, 0.0_dp, vacuum_a, vacuum_b)
        print '(a,i3,a,es10.3)', 'vacuum, mpol ', 2 + 2*i, ': L2 error of B ', e(i)
    end do
    call check_fourier(e, 'vacuum Fourier')

    do i = 1, 3
        e(i) = case_error(1, 12, 0, 2**(i + 1), surf, 0, mu, beltrami_a, beltrami_b)
        print '(a,i3,a,es10.3)', 'Beltrami, elements ', 2**(i + 1), ': L2 error of B ', e(i)
    end do
    call check_order(e, 'Beltrami radial order')
    do i = 1, 3
        e(i) = case_error(1, 2 + 2*i, 0, 64, surf, 0, mu, beltrami_a, beltrami_b)
        print '(a,i3,a,es10.3)', 'Beltrami, mpol ', 2 + 2*i, ': L2 error of B ', e(i)
    end do
    call check_fourier(e, 'Beltrami Fourier')

    do i = 1, 3
        ! a thin annulus: the error reaches the boundary truncation at 8 elements
        e(i) = annulus_error(16, 2**i)
        print '(a,i3,a,es10.3)', 'annulus, elements ', 2**i, ': L2 error of B ', e(i)
    end do
    call check_order(e, 'annulus radial order')
    do i = 1, 3
        e(i) = annulus_error(2 + 2*i, 32)
        print '(a,i3,a,es10.3)', 'annulus, mpol ', 2 + 2*i, ': L2 error of B ', e(i)
    end do
    call check_fourier(e, 'annulus Fourier')

    do i = 1, 3
        e(i) = interface_force(4 + 2*i, 16)
        print '(a,i3,a,es10.3)', 'two regions, mpol ', 4 + 2*i, ': max |[[B^2/2]]|/<B^2/2> ', e(i)
    end do
    ! a pointwise surface quantity: geometric, about a factor 2 per mode
    if (.not. (e(2) < e(1) .and. e(3) < e(2) .and. e(3) < 0.1_dp*e(1))) &
        error stop 'interface force Fourier'

    ! without stellarator symmetry: an up-shifted, tilted rotating ellipse
    do i = 1, 3
        e(i) = asym_vacuum_error(8, 4, 2**(i + 1))
        print '(a,i3,a,es10.3)', 'asymmetric vacuum, elements ', 2**(i + 1), ': L2 error of B ', e(i)
    end do
    call check_order(e, 'asymmetric vacuum radial order')
    do i = 1, 3
        e(i) = asym_beltrami_error(2 + 2*i, 32)
        print '(a,i3,a,es10.3)', 'shifted Beltrami, mpol ', 2 + 2*i, ': L2 error of B ', e(i)
    end do
    call check_fourier(e, 'shifted Beltrami Fourier')

    call shape_tangent(fd, dmu)
    print '(a,2es14.6)', 'dy/dR_out and central difference ', dmu, fd
    if (.not. abs(dmu - fd) <= 1e-6_dp*abs(fd)) error stop 'dy/dX'
    do i = 1, 2
        call shape_tangent_3d(i, fd, dmu)
        print '(a,i2,2es11.3)', 'rotating ellipse annulus, max |dy/dX|, max rel. deviation ', i, dmu, fd
        if (.not. fd <= 1e-6_dp) error stop 'dy/dX in 3D'
    end do

    call mu_tangent(fd, dmu)
    print '(a,2es14.6)', 'dy/dmu and central difference ', dmu, fd
    if (.not. abs(dmu - fd) <= 1e-6_dp*abs(fd)) error stop 'dy/dmu'

    if (command_argument_count() > 0) then
        ! The 16 coils ripple at n = 8 per period: B.n needs ntor >= 8.
        call get_command_argument(1, datadir)
        call qa_load(trim(datadir))
        do i = 1, 3
            e(i) = case_error(qa_nfp, 8, 4 + 2*i, 8, qa_bnd, qa_nb, 0.0_dp, coil_a, coil_b)
            print '(a,i3,a,es10.3)', 'QA, ntor ', 4 + 2*i, ': L2 error of B ', e(i)
        end do
        if (.not. (e(2) < e(1) .and. e(3) < e(2)/2 .and. e(3) < 2e-4_dp)) error stop 'QA'
    end if
contains
    subroutine check_order(err, what)
        ! Halving the elements reduces the error of B by 2^p for B-splines of degree p.
        real(dp), intent(in) :: err(3)
        character(*), intent(in) :: what
        real(dp) :: order
        integer :: j
        do j = 1, 2
            order = log(err(j)/err(j + 1))/log(2.0_dp)
            print '(2a,f6.2)', what, ' ', order
            if (.not. order > degree - 0.3_dp) error stop 'radial order'
        end do
    end subroutine

    subroutine check_fourier(err, what)
        ! Two more poloidal and toroidal modes reduce the error at least fourfold.
        real(dp), intent(in) :: err(3)
        character(*), intent(in) :: what
        if (.not. (err(2) < err(1)/4 .and. err(3) < err(2)/4)) error stop what
    end subroutine

    subroutine vacuum_a(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        a = [0.0_dp, 0.0_dp, -log(x(1))]
    end subroutine

    subroutine vacuum_b(x, b)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        b = [0.0_dp, 1/x(1), 0.0_dp]
    end subroutine

    subroutine beltrami_b(x, b)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        b = [lz*bessel_j1(kr*x(1))*sin(lz*x(3)), mu*bessel_j1(kr*x(1))*cos(lz*x(3)), &
             kr*bessel_j0(kr*x(1))*cos(lz*x(3))]
    end subroutine

    subroutine beltrami_a(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        call beltrami_b(x, a)
        a = a/mu
    end subroutine

    subroutine flux_surface(psi, bnd)
        ! psi in polar form about the axis (R, Z) = (1, 0), where
        ! d(R J1(kR))/dR = kR J0(kR) = 0, and its cos/sin coefficients.
        real(dp), intent(in) :: psi
        real(dp), intent(out) :: bnd(4, 0:0, 0:msurf)
        integer, parameter :: nt = 512
        real(dp) :: t(nt), lo, hi, d, r(nt), z(nt)
        integer :: j, it, m
        t = [(2*acos(-1.0_dp)*(j - 1)/nt, j=1, nt)]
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

    subroutine region(map, reg, nfp, mpol, ntor, nelem, bnd, nb, apot)
        type(sf_map_t), intent(out) :: map
        type(mrx_region_t), intent(out) :: reg
        integer, intent(in) :: nfp, mpol, ntor, nelem, nb
        real(dp), intent(in) :: bnd(:, -nb:, 0:)
        procedure(mrx_vector_field) :: apot
        real(dp) :: raxis(0:ntor), zaxis(0:ntor)
        integer :: status, nc
        nc = min(nb, ntor)
        call sf_map_init(map, nfp, mpol, ntor, nelem, degree, 0, 0, 0, status)
        if (status /= SF_OK) error stop 'map init'
        call sf_map_set_boundary(map, bnd(:, -nc:nc, 0:min(ubound(bnd, 3), mpol)), nc, status)
        if (status /= SF_OK) error stop 'boundary'
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= SF_OK) error stop 'initial map'
        call mrx_init(reg, map, status)
        if (status /= MRX_OK) error stop 'region init'
        call mrx_set_trace(reg, map, apot, status)
        if (status /= MRX_OK) error stop 'trace'
    end subroutine

    real(dp) function interface_force(mpol, nelem) result(err)
        ! Core psi >= 0.48 and annulus 0.48 >= psi >= 0.42 of the same exact
        ! field: B is continuous across the interface, so [[B^2/2]] = 0.
        integer, intent(in) :: mpol, nelem
        type(sf_map_t) :: map1, map2
        type(mrx_region_t) :: reg1, reg2
        real(dp), allocatable :: f(:, :), x(:, :, :), b(:, :, :), jac(:, :)
        integer :: status
        call region(map1, reg1, 1, mpol, 0, nelem, core, 0, beltrami_a)
        call mrx_solve(reg1, mu, status)
        if (status /= MRX_OK) error stop 'core solve'
        call annulus(map2, reg2, mpol, nelem)
        call mrx_solve(reg2, mu, status)
        if (status /= MRX_OK) error stop 'annulus solve'
        allocate (f(map1%ntheta, map1%nphi), x(map1%ntheta, map1%nphi, 3))
        allocate (b(map1%ntheta, map1%nphi, 3), jac(map1%ntheta, map1%nphi))
        call mrx_interface_force(reg1, map1, reg2, map2, 0.0_dp, 0.0_dp, f, status)
        if (status /= MRX_OK) error stop 'interface force'
        call mrx_surface_field(reg1, map1, 1.0_dp, x, b, jac, status)
        err = maxval(abs(f))/(sum(b**2)/(2*size(jac)))
    end function

    subroutine annulus(map, reg, mpol, nelem)
        type(sf_map_t), intent(out) :: map
        type(mrx_region_t), intent(out) :: reg
        integer, intent(in) :: mpol, nelem
        integer :: status, mc
        mc = min(msurf, mpol)
        call sf_map_init(map, 1, mpol, 0, nelem, degree, 0, 0, 0, status, annulus=.true.)
        if (status /= SF_OK) error stop 'annulus map init'
        call sf_map_set_boundary(map, surf(:, :, 0:mc), 0, status)
        if (status /= SF_OK) error stop 'annulus outer'
        call sf_map_set_boundary(map, core(:, :, 0:mc), 0, status, inner=.true.)
        if (status /= SF_OK) error stop 'annulus inner'
        call sf_map_initial(map, [0.0_dp], [0.0_dp], status)
        if (status /= SF_OK) error stop 'annulus map'
        call mrx_init(reg, map, status)
        if (status /= MRX_OK) error stop 'annulus region'
        call mrx_set_trace(reg, map, beltrami_a, status)
        if (status /= MRX_OK) error stop 'annulus outer trace'
        call mrx_set_trace(reg, map, beltrami_a, status, inner=.true.)
        if (status /= MRX_OK) error stop 'annulus inner trace'
    end subroutine

    real(dp) function annulus_error(mpol, nelem) result(err)
        integer, intent(in) :: mpol, nelem
        type(sf_map_t) :: map
        type(mrx_region_t) :: reg
        integer :: status
        call annulus(map, reg, mpol, nelem)
        call mrx_solve(reg, mu, status)
        if (status /= MRX_OK) error stop 'annulus solve'
        err = l2_error(map, reg, beltrami_b)
    end function

    real(dp) function case_error(nfp, mpol, ntor, nelem, bnd, nb, muv, apot, bfield) result(err)
        integer, intent(in) :: nfp, mpol, ntor, nelem, nb
        real(dp), intent(in) :: bnd(:, -nb:, 0:), muv
        procedure(mrx_vector_field) :: apot, bfield
        type(sf_map_t) :: map
        type(mrx_region_t) :: reg
        integer :: status
        call region(map, reg, nfp, mpol, ntor, nelem, bnd, nb, apot)
        call mrx_solve(reg, muv, status)
        if (status /= MRX_OK) error stop 'solve'
        err = l2_error(map, reg, bfield)
    end function

    real(dp) function l2_error(map, reg, field) result(err)
        ! ||B_h - B||/||B|| by the quadrature of the region.
        type(sf_map_t), intent(in) :: map
        type(mrx_region_t), intent(in) :: reg
        procedure(mrx_vector_field) :: field
        real(dp) :: x(map%ntheta, map%nphi, 3), b(map%ntheta, map%nphi, 3)
        real(dp) :: jac(map%ntheta, map%nphi), bx(3), num, den
        integer :: r, i, j
        num = 0; den = 0
        do r = 1, map%nrad
            call mrx_field_grid(reg, map, r, x, b, jac)
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    call field(x(i, j, :), bx)
                    num = num + map%wrad(r)*jac(i, j)*sum((b(i, j, :) - bx)**2)
                    den = den + map%wrad(r)*jac(i, j)*sum(bx**2)
                end do
            end do
        end do
        err = sqrt(num/den)
    end function

    real(dp) function asym_vacuum_error(mpol, ntor, nelem) result(err)
        ! B = e_phi/R in the rotating ellipse of the symmetric test plus
        ! R sin and Z cos terms: Z00 = 0.05, (1, 1): 0.03 R sin, 0.02 Z cos.
        integer, intent(in) :: mpol, ntor, nelem
        type(sf_map_t) :: map
        type(mrx_region_t) :: reg
        real(dp), allocatable :: outer(:, :), ga(:, :, :)
        real(dp) :: ra(0:ntor), za(0:ntor)
        integer :: status, k
        call sf_map_init(map, 2, mpol, ntor, nelem, degree, 0, 0, 0, status)
        call sf_map_set_boundary(map, ell, 1, status)
        call sf_map_centroid_axis(map, ra, za)
        call sf_map_initial(map, ra, za, status)
        allocate (outer(map%nmode, 2), ga(map%nbasis, map%nmode, 2))
        outer = 0
        outer(1, 2) = 0.05_dp
        do k = 1, map%nmode
            if (map%m(k) == 1 .and. map%n(k) == 1) outer(k, :) = [0.03_dp, 0.02_dp]
        end do
        call mrx_asym_map(map, outer, outer, [(0.0_dp, k=0, ntor)], [0.05_dp, (0.0_dp, k=1, ntor)], &
                          ga, status)
        if (status /= MRX_OK) error stop 'asymmetric map'
        call mrx_init(reg, map, status, ga=ga)
        if (status /= MRX_OK) error stop 'asymmetric region'
        call mrx_set_trace(reg, map, vacuum_a, status)
        call mrx_solve(reg, 0.0_dp, status)
        if (status /= MRX_OK) error stop 'asymmetric solve'
        err = l2_error(map, reg, vacuum_b)
    end function

    real(dp) function asym_beltrami_error(mpol, nelem) result(err)
        ! The exact field shifted up by z0 = 0.1 inside its flux surface psi = 0.42:
        ! the same surface coefficients plus Z00 = z0, the axis at (1, z0).
        integer, intent(in) :: mpol, nelem
        type(sf_map_t) :: map
        type(mrx_region_t) :: reg
        real(dp), allocatable :: outer(:, :), ga(:, :, :)
        integer :: status, mc
        mc = min(msurf, mpol)
        call sf_map_init(map, 1, mpol, 0, nelem, degree, 0, 0, 0, status)
        call sf_map_set_boundary(map, surf(:, :, 0:mc), 0, status)
        call sf_map_initial(map, [1.0_dp], [0.0_dp], status)
        allocate (outer(map%nmode, 2), ga(map%nbasis, map%nmode, 2))
        outer = 0
        outer(1, 2) = z0
        call mrx_asym_map(map, outer, outer, [0.0_dp], [z0], ga, status)
        call mrx_init(reg, map, status, ga=ga)
        if (status /= MRX_OK) error stop 'shifted region'
        call mrx_set_trace(reg, map, shifted_a, status)
        call mrx_solve(reg, mu, status)
        if (status /= MRX_OK) error stop 'shifted solve'
        err = l2_error(map, reg, shifted_b)
    end function

    subroutine shifted_b(x, b)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        call beltrami_b([x(1), x(2), x(3) - z0], b)
    end subroutine

    subroutine shifted_a(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        call beltrami_a([x(1), x(2), x(3) - z0], a)
    end subroutine

    subroutine shape_tangent(fd, dmu)
        ! The largest coefficient of dy/dX for the outer m = 2 cos coefficient of
        ! R of the annulus, at fixed fluxes, against fourth-order differences.
        real(dp), intent(out) :: fd, dmu
        real(dp), parameter :: h = 1e-4_dp
        type(sf_map_t) :: map, dmap
        type(mrx_region_t) :: reg
        real(dp), allocatable :: r(:), dy(:, :, :)
        real(dp) :: psi_t, psi_p, y(-2:2)
        integer :: status, loc(3), j, k
        call annulus(map, reg, 6, 4)
        psi_t = 2*acos(-1.0_dp)*(reg%y(reg%nbasis, 1, 1) - reg%y(1, 1, 1))
        psi_p = -2*acos(-1.0_dp)*(reg%y(reg%nbasis, 1, 2) - reg%y(1, 1, 2))
        k = 3
        dmap = map
        dmap%y(:, :, 1:2) = 0
        dmap%y(map%nbasis, k, 1) = 1
        call sf_map_initial(dmap, [0.0_dp], [0.0_dp], status)
        call mrx_set_fluxes(reg, psi_t, psi_p)
        call mrx_solve(reg, mu, status)
        allocate (r(reg%ndof), dy(reg%nbasis, reg%nmode, 2))
        call mrx_shape_action(reg, map, dmap%y, r)
        call mrx_response(reg, r, dy, status)
        if (status /= MRX_OK) error stop 'shape response'
        loc = maxloc(abs(dy))
        dmu = dy(loc(1), loc(2), loc(3))
        do j = -2, 2
            dmap = map
            dmap%y(map%nbasis, k, 1) = map%y(map%nbasis, k, 1) + j*h
            call sf_map_initial(dmap, [0.0_dp], [0.0_dp], status)
            call mrx_init(reg, dmap, status)
            call mrx_set_fluxes(reg, psi_t, psi_p)
            call mrx_solve(reg, mu, status)
            if (status /= MRX_OK) error stop 'solve'
            y(j) = reg%y(loc(1), loc(2), loc(3))
        end do
        fd = (y(-2) - 8*y(-1) + 8*y(1) - y(2))/(12*h)
    end subroutine

    subroutine shape_tangent_3d(which, fd, dmu)
        ! As shape_tangent for the annulus between two rotating ellipses (two
        ! field periods), moving the outer R coefficient of (m, n) = (1, 1)
        ! (which = 1) or (1, 0) (which = 2).
        integer, intent(in) :: which
        real(dp), intent(out) :: fd, dmu
        real(dp), parameter :: h = 1e-4_dp
        type(sf_map_t) :: map, dmap
        type(mrx_region_t) :: reg
        real(dp), allocatable :: r(:), dy(:, :, :)
        real(dp) :: inner(4, -1:1, 0:1)
        real(dp), allocatable :: yy(:, :, :, :)
        integer :: status, j, k
        inner = ell
        inner(:, :, 1) = 0.5_dp*ell(:, :, 1)
        call sf_map_init(map, 2, 3, 2, 4, degree, 0, 0, 0, status, annulus=.true.)
        call sf_map_set_boundary(map, ell, 1, status)
        call sf_map_set_boundary(map, inner, 1, status, inner=.true.)
        call sf_map_initial(map, [0.0_dp], [0.0_dp], status)
        do k = 1, map%nmode
            if (map%m(k) == 1 .and. map%n(k) == merge(1, 0, which == 1)) exit
        end do
        call mrx_init(reg, map, status)
        call mrx_set_fluxes(reg, 0.1_dp, 0.05_dp)
        call mrx_solve(reg, 0.5_dp, status)
        dmap = map
        dmap%y(:, :, 1:2) = 0
        dmap%y(map%nbasis, k, 1) = 1
        call sf_map_initial(dmap, [0.0_dp], [0.0_dp], status)
        allocate (r(reg%ndof), dy(reg%nbasis, reg%nmode, 2))
        call mrx_shape_action(reg, map, dmap%y, r)
        call mrx_response(reg, r, dy, status)
        allocate (yy(reg%nbasis, reg%nmode, 2, -2:2))
        do j = -2, 2
            dmap = map
            dmap%y(map%nbasis, k, 1) = map%y(map%nbasis, k, 1) + j*h
            call sf_map_initial(dmap, [0.0_dp], [0.0_dp], status)
            call mrx_init(reg, dmap, status)
            call mrx_set_fluxes(reg, 0.1_dp, 0.05_dp)
            call mrx_solve(reg, 0.5_dp, status)
            yy(:, :, :, j) = reg%y
        end do
        ! whole response: max deviation relative to max |dy|
        fd = maxval(abs((yy(:, :, :, -2) - 8*yy(:, :, :, -1) + 8*yy(:, :, :, 1) - yy(:, :, :, 2))/(12*h) &
                        - dy))/maxval(abs(dy))
        dmu = maxval(abs(dy))
    end subroutine

    subroutine mu_tangent(fd, dmu)
        ! The largest coefficient of dy/dmu at fixed boundary data against
        ! fourth-order central differences.
        real(dp), intent(out) :: fd, dmu
        real(dp), parameter :: h = 1e-3_dp
        type(sf_map_t) :: map
        type(mrx_region_t) :: reg
        real(dp) :: y(-2:2)
        integer :: status, loc(3), j
        call region(map, reg, 1, 8, 0, 8, surf, 0, beltrami_a)
        call mrx_solve(reg, mu, status)
        loc = maxloc(abs(reg%dy))
        dmu = reg%dy(loc(1), loc(2), loc(3))
        do j = -2, 2
            call mrx_solve(reg, mu + j*h, status)
            if (status /= MRX_OK) error stop 'solve'
            y(j) = reg%y(loc(1), loc(2), loc(3))
        end do
        fd = (y(-2) - 8*y(-1) + 8*y(1) - y(2))/(12*h)
    end subroutine

    subroutine qa_load(dir)
        character(*), intent(in) :: dir
        integer :: u, i, c, k, npt, ncoil, ntab, status
        real(dp), allocatable :: pts(:, :), rbc(:), zbs(:)
        integer, allocatable :: tn(:), tm(:)
        open (newunit=u, file=dir//'/qa_boundary.dat', status='old', action='read')
        read (u, *) qa_nfp, ntab
        allocate (tn(ntab), tm(ntab), rbc(ntab), zbs(ntab))
        do i = 1, ntab
            read (u, *) tn(i), tm(i), rbc(i), zbs(i)
        end do
        close (u)
        qa_nb = maxval(abs(tn))
        allocate (qa_bnd(4, -qa_nb:qa_nb, 0:maxval(tm)))
        qa_bnd = 0
        do i = 1, ntab
            qa_bnd(1, tn(i), tm(i)) = rbc(i)
            qa_bnd(4, tn(i), tm(i)) = zbs(i)
        end do
        open (newunit=u, file=dir//'/qa_coils.dat', status='old', action='read')
        read (u, *) ncoil, npt
        allocate (pts(3, ncoil*npt), currents(ncoil))
        do c = 1, ncoil
            read (u, *) currents(c)
            do k = 1, npt
                read (u, *) pts(:, (c - 1)*npt + k)
            end do
        end do
        close (u)
        call coil_set_from_polylines(coils, [(npt, k=1, ncoil)], pts, status=status)
        if (status /= 0) error stop 'QA coils'
    end subroutine

    subroutine coil_a(x, a)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: a(3)
        real(dp) :: ac(3)
        call coil_set_a_cart(coils, currents, [x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)], ac)
        a = [ac(1)*cos(x(2)) + ac(2)*sin(x(2)), -ac(1)*sin(x(2)) + ac(2)*cos(x(2)), ac(3)]
    end subroutine

    subroutine coil_b(x, b)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        real(dp) :: bc(3)
        call coil_set_b_cart(coils, currents, [x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)], bc)
        b = [bc(1)*cos(x(2)) + bc(2)*sin(x(2)), -bc(1)*sin(x(2)) + bc(2)*cos(x(2)), bc(3)]
    end subroutine
end program test_mrx_beltrami
