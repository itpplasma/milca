program test_mgrid_field
    ! mgrid field basis against an analytic vacuum field written to synthetic
    ! mgrid files. Groups (unit EXTCUR), each B = grad Phi with Phi harmonic:
    !   1: Phi = phi                          (toroidal field 1/R)
    !   2: Phi = Z log R                      (B_R = Z/R, B_Z = log R)
    !   3: Phi = Z (R0/R)^N cos(N phi)        (N = nfp, grid harmonic 1)
    !      + Z (R0/R)^(2N) sin(2 N phi)/2     (grid harmonic 2)
    ! Checks: file round trip, harmonics against the exact ones at points off
    ! the nodes with the error falling as h^(p+1) for p = 3 and 5, a raw
    ! grid scaled by EXTCUR alone, unresolved harmonics zero, and rejection
    ! of points outside the grid; no coil found in the vacuum field and a
    ! current sheet found where it is; the Cartesian field gradient against
    ! central differences of the field; the spline through the grid nodes
    ! and its second derivatives continuous across the node planes, where
    ! those of the local interpolant jump.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mgrid_file, only: mgrid_t, mgrid_read, mgrid_write
    use milca_ideal_fb_mgrid, only: mgrid_basis_t, mgrid_basis_init, mgrid_current_nodes
    use milca_spline_fourier_free_boundary, only: sf_mgrid_field_t, sf_mgrid_field_set_currents
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), r0 = 1.5_dp
    real(dp), parameter :: wire_r = 1.5_dp, wire_phi = 2*pi*17.5_dp/72
    integer, parameter :: nfp = 3, kp = 8, npoint = 40, ntor = 3
    real(dp) :: points(2, npoint), error(2, 2), ratio
    integer :: q, degree, level
    character(256) :: mode, path
    if (command_argument_count() == 2) then
        call get_command_argument(1, mode)
        call get_command_argument(2, path)
        if (trim(mode) /= 'tokamak') error stop 'usage: test_mgrid_field [tokamak FILE]'
        call tokamak(trim(path))
        stop
    end if
    do q = 1, npoint
        ! deterministic points off the nodes, away from the grid edge
        points(:, q) = [1.05_dp + 0.9_dp*frac(0.6180339887_dp*q), &
            -0.45_dp + 0.9_dp*frac(0.7548776662_dp*q)]
    end do
    do degree = 3, 5, 2
        do level = 1, 2
            error(level, (degree - 1)/2) = sample_error(16*2**level, degree, level == 1)
        end do
        ratio = error(1, (degree - 1)/2)/error(2, (degree - 1)/2)
        print '(a,i0,a,2es11.3,a,f6.2)', 'degree ', degree, ': max error ', &
            error(:, (degree - 1)/2), ' T, ratio ', ratio
        ! h^(p+1): 16 and 64 for p = 3 and 5, allowed down to 70 %
        if (ratio < 0.7_dp*2.0_dp**(degree + 1)) error stop 'interpolation order'
    end do
    ! |B| reaches 43 T on this grid: about 2e-6 and 2e-8 relative
    if (error(2, 1) > 8e-5_dp .or. error(2, 2) > 8e-7_dp) &
        error stop 'interpolation error'
    call raw_mode_and_bounds()
    call coil_detection()
    call field_jacobian_check()
    call coil_passage()
    call few_planes()
    call spline_nodes_and_continuity()
    print '(a)', 'mgrid field basis: order, harmonics, scaling and bounds verified'
contains
    pure real(dp) function frac(x)
        real(dp), intent(in) :: x
        frac = x - floor(x)
    end function

    pure subroutine exact(r, z, phi, b)
        ! b(:, group) = (B_R, B_phi, B_Z)
        real(dp), intent(in) :: r, z, phi
        real(dp), intent(out) :: b(3, 3)
        real(dp) :: u1, u2
        integer, parameter :: n = nfp
        b(:, 1) = [0.0_dp, 1/r, 0.0_dp]
        b(:, 2) = [z/r, 0.0_dp, log(r)]
        u1 = (r0/r)**n; u2 = (r0/r)**(2*n)/2
        b(:, 3) = [-n*z*u1/r*cos(n*phi) - 2*n*z*u2/r*sin(2*n*phi), &
            -n*z*u1/r*sin(n*phi) + 2*n*z*u2/r*cos(2*n*phi), &
            u1*cos(n*phi) + u2*sin(2*n*phi)]
    end subroutine

    subroutine synthetic(grid, nr, mode, raw, planes)
        type(mgrid_t), intent(out) :: grid
        integer, intent(in) :: nr
        character, intent(in) :: mode
        real(dp), intent(in) :: raw
        integer, intent(in), optional :: planes
        real(dp) :: r, z, phi
        integer :: i, j, l, np
        np = kp
        if (present(planes)) np = planes
        grid%ir = nr; grid%jz = nr; grid%kp = np; grid%nfp = nfp; grid%nextcur = 3
        grid%rmin = 0.9_dp; grid%rmax = 2.1_dp; grid%zmin = -0.6_dp; grid%zmax = 0.6_dp
        grid%mode = mode
        allocate (grid%raw_coil_cur(3), grid%b(3, nr, nr, np, 3))
        grid%raw_coil_cur = raw
        do l = 1, np
            phi = 2*pi*(l - 1)/(nfp*np)
            do j = 1, nr
                z = grid%zmin + (j - 1)*(grid%zmax - grid%zmin)/(nr - 1)
                do i = 1, nr
                    r = grid%rmin + (i - 1)*(grid%rmax - grid%rmin)/(nr - 1)
                    call exact(r, z, phi, grid%b(:, i, j, l, :))
                end do
            end do
        end do
        grid%b = raw*grid%b
    end subroutine

    real(dp) function sample_error(nr, degree, round_trip) result(worst)
        integer, intent(in) :: nr, degree
        logical, intent(in) :: round_trip
        type(mgrid_t) :: grid, back
        type(mgrid_basis_t) :: basis
        real(dp) :: bcos(3, 0:ntor, 3, npoint), bsin(3, 0:ntor, 3, npoint)
        real(dp) :: b(3, 3), sum(3, 3), phi
        integer :: st, q, j, k
        character(256) :: message
        call synthetic(grid, nr, 'S', 1.0_dp)
        call mgrid_write('mgrid_synthetic.nc', grid, st)
        if (st /= 0) error stop 'mgrid write'
        call mgrid_read('mgrid_synthetic.nc', back, st, message)
        if (st /= 0) error stop 'mgrid read'
        if (round_trip) then
            if (any([back%ir, back%jz, back%kp, back%nfp, back%nextcur] &
                /= [grid%ir, grid%jz, grid%kp, grid%nfp, grid%nextcur])) &
                error stop 'round trip dimensions'
            if (any(back%b /= grid%b) .or. back%rmax /= grid%rmax) &
                error stop 'round trip data'
        end if
        call mgrid_basis_init(basis, back%b, back%nfp, back%rmin, back%rmax, &
            back%zmin, back%zmax, back%unit_scale(), degree, st)
        if (st /= 0) error stop 'basis init'
        call basis%sample(points, nfp, ntor, bcos, bsin, st)
        if (st /= 0) error stop 'basis sample'
        ! grid harmonic 3 of the field period is unresolved by kp = 8 planes
        ! (Nyquist 4) only from k = 4 on; the field has none at k = 3
        worst = 0
        do q = 1, npoint
            do j = 0, 6
                phi = 2*pi*j/(7*nfp)
                sum = 0
                do k = 0, ntor
                    sum = sum + bcos(:, k, :, q)*cos(k*nfp*phi) + bsin(:, k, :, q) &
                        *sin(k*nfp*phi)
                end do
                call exact(points(1, q), points(2, q), phi, b)
                worst = max(worst, maxval(abs(sum - b)))
            end do
        end do
    end function

    subroutine tokamak(path)
        ! Synthetic axisymmetric coil field of the free-boundary app test,
        ! per unit EXTCUR: 1 the toroidal field 1/R, 2 a uniform vertical
        ! field, 3 grad(Z log R), whose B_Z = log R gives the vertical field
        ! a decay index, 4 grad(0.8775 log R - R^2/2 + Z^2), which vanishes near
        ! the axis and lifts the plasma through group 3's shallow well: a state
        ! without up-down symmetry. 101 x 101 nodes on [0.55, 1.45] x [-0.45, 0.45].
        character(*), intent(in) :: path
        type(mgrid_t) :: grid
        real(dp) :: r, z
        integer :: i, j, st, nr
        nr = 101
        grid%ir = nr; grid%jz = nr; grid%kp = 1; grid%nfp = 1; grid%nextcur = 4
        grid%rmin = 0.55_dp; grid%rmax = 1.45_dp
        grid%zmin = -0.45_dp; grid%zmax = 0.45_dp
        allocate (grid%raw_coil_cur(4), grid%b(3, nr, nr, 1, 4))
        grid%raw_coil_cur = 1
        do j = 1, nr
            z = grid%zmin + (j - 1)*(grid%zmax - grid%zmin)/(nr - 1)
            do i = 1, nr
                r = grid%rmin + (i - 1)*(grid%rmax - grid%rmin)/(nr - 1)
                grid%b(:, i, j, 1, 1) = [0.0_dp, 1/r, 0.0_dp]
                grid%b(:, i, j, 1, 2) = [0.0_dp, 0.0_dp, 1.0_dp]
                grid%b(:, i, j, 1, 3) = [z/r, 0.0_dp, log(r)]
                grid%b(:, i, j, 1, 4) = [0.8775_dp/r - r, 0.0_dp, 2*z]
            end do
        end do
        call mgrid_write(path, grid, st)
        if (st /= 0) error stop 'mgrid write'
    end subroutine

    subroutine field_jacobian_check()
        ! Gradient of the interpolated Cartesian field (degree 5, 32^2 nodes,
        ! 96 planes for the local interpolation in phi,
        ! all groups at distinct currents) against central differences with
        ! step 1e-5 m, at points off the node lines by more than the step
        ! (1e-9 of max |dB/dx|). div B and curl B of the interpolant are at
        ! its error (5e-5), not at rounding.
        type(mgrid_t) :: grid
        type(sf_mgrid_field_t) :: field
        real(dp), parameter :: h = 1.0e-5_dp
        real(dp) :: x(3, npoint*4), b(3, npoint*4), j(3, 3, npoint*4), bv(3, npoint*4)
        real(dp) :: bp(3, npoint*4), bm(3, npoint*4), fd(3, 3, npoint*4), e(3), phi
        real(dp) :: err, value_err, div, curl, hs(3, 3, 3, npoint*4), b2(3, npoint*4)
        real(dp) :: j2(3, 3, npoint*4), jp(3, 3, npoint*4), jm(3, 3, npoint*4), err2, same
        integer :: st, q, s, i, k
        call synthetic(grid, 32, 'S', 1.0_dp, planes=96)
        call mgrid_basis_init(field%basis, grid%b, nfp, grid%rmin, grid%rmax, grid%zmin, &
            grid%zmax, grid%unit_scale(), 5, st)
        if (st /= 0) error stop 'basis init'
        call sf_mgrid_field_set_currents(field, [0.7_dp, -1.3_dp, 2.1_dp], st)
        if (st /= 0) error stop 'interpolant'
        do q = 1, npoint
            do s = 1, 4
                phi = 2*pi*(s - 0.43_dp + 0.31_dp*frac(0.3819660113_dp*q))/(4*nfp)
                x(:, s + 4*(q - 1)) = [points(1, q)*cos(phi), points(1, q)*sin(phi), &
                    points(2, q)]
            end do
        end do
        call field%field_jacobian(x, b, j, st)
        if (st /= 0) error stop 'field jacobian'
        call field%field(x, bv, st)
        if (st /= 0) error stop 'field'
        value_err = maxval(abs(b - bv))/maxval(abs(bv))
        do i = 1, 3
            e = 0; e(i) = h
            call field%field(x + spread(e, 2, size(x, 2)), bp, st)
            call field%field(x - spread(e, 2, size(x, 2)), bm, st)
            fd(:, i, :) = (bp - bm)/(2*h)
        end do
        err = maxval(abs(j - fd))/maxval(abs(fd))
        div = 0; curl = 0
        do k = 1, size(x, 2)
            div = max(div, abs(j(1, 1, k) + j(2, 2, k) + j(3, 3, k)))
            curl = max(curl, maxval(abs(j(:, :, k) - transpose(j(:, :, k)))))
        end do
        print '(a,es10.3,a,es10.3,a,2es10.3)', 'field Jacobian: value ', value_err, &
            ', vs differences ', err, ', div/curl over max |J| ', &
            div/maxval(abs(fd)), curl/maxval(abs(fd))
        if (value_err > 1.0e-14_dp) error stop 'field_jacobian field differs from field'
        if (err > 1.0e-8_dp) error stop 'field Jacobian against differences'
        if (max(div, curl) > 1.0e-4_dp*maxval(abs(fd))) error stop 'field Jacobian div/curl'
        ! second derivatives against central differences of the exact Jacobian
        call field%field_jacobian(x, b2, j2, st, hs)
        if (st /= 0) error stop 'field second derivatives'
        same = max(maxval(abs(b2 - b))/maxval(abs(b)), maxval(abs(j2 - j))/maxval(abs(j)))
        err2 = 0
        do i = 1, 3
            e = 0; e(i) = h
            call field%field_jacobian(x + spread(e, 2, size(x, 2)), bp, jp, st)
            call field%field_jacobian(x - spread(e, 2, size(x, 2)), bm, jm, st)
            err2 = max(err2, maxval(abs(hs(:, :, i, :) - (jp - jm)/(2*h))))
        end do
        err2 = err2/maxval(abs(hs))
        print '(a,es10.3,a,es10.3)', 'field second derivatives: vs differences ', err2, &
            ', B and dB/dx vs first order ', same
        ! the same formulas on both paths, compiled into different instruction
        ! sequences: equal to a few ulp
        if (same > 4*epsilon(1.0_dp)) error stop 'field_jacobian changes with the second derivatives'
        if (err2 > 1.0e-7_dp) error stop 'field second derivatives against differences'
    end subroutine

    subroutine coil_passage()
        ! Field of a straight wire along Z at R = 1.5 m, between two planes.
        ! The circle through the points, R = 1.512 m, passes it at 12 mm, so
        ! the toroidal Fourier series at fixed (R, Z) does not converge. The
        ! quasi-interpolant (degree 5, 41^2 nodes, 72 planes) stays exact
        ! along phi; the interpolating spline carried the unresolved wire 18
        ! planes along phi (1.6e-4).
        integer, parameter :: nr = 41, np = 72
        type(mgrid_t) :: grid
        type(sf_mgrid_field_t) :: field
        real(dp) :: x(3, 5), b(3, 5), want(3, 5), r, phi, err
        integer :: i, j, l, st
        grid%ir = nr; grid%jz = nr; grid%kp = np; grid%nfp = 1; grid%nextcur = 1
        grid%rmin = 1.0_dp; grid%rmax = 2.0_dp; grid%zmin = -0.5_dp; grid%zmax = 0.5_dp
        grid%mode = 'S'
        allocate (grid%raw_coil_cur(1), grid%b(3, nr, nr, np, 1))
        grid%raw_coil_cur = 1
        do l = 1, np
            phi = 2*pi*(l - 1)/np
            do i = 1, nr
                r = grid%rmin + (i - 1)*(grid%rmax - grid%rmin)/(nr - 1)
                call wire([r*cos(phi), r*sin(phi), 0.0_dp], want(:, 1))
                do j = 1, nr
                    grid%b(:, i, j, l, 1) = [want(1, 1)*cos(phi) + want(2, 1)*sin(phi), &
                        -want(1, 1)*sin(phi) + want(2, 1)*cos(phi), 0.0_dp]
                end do
            end do
        end do
        call mgrid_basis_init(field%basis, grid%b, 1, grid%rmin, grid%rmax, grid%zmin, &
            grid%zmax, grid%unit_scale(), 5, st)
        if (st /= 0) error stop 'coil passage: basis init'
        call sf_mgrid_field_set_currents(field, [1.0_dp], st)
        if (st /= 0) error stop 'coil passage: interpolant'
        do i = 1, 5
            phi = wire_phi + 0.7_dp + 0.9_dp*i
            x(:, i) = [1.512_dp*cos(phi), 1.512_dp*sin(phi), 0.1_dp]
            call wire(x(:, i), want(:, i))
        end do
        call field%field(x, b, st)
        if (st /= 0) error stop 'coil passage: field'
        err = maxval(abs(b - want))/maxval(abs(want))
        print '(a,es10.3)', 'coil passage at 12 mm: field error ', err
        if (err > 1.0e-5_dp) error stop 'coil passage: the field is polluted along phi'
    end subroutine

    subroutine spline_nodes_and_continuity()
        ! Degree 5, 24^2 nodes, 30 planes, all groups at distinct currents:
        ! the quasi-interpolant is within its approximation error of the
        ! summed node values (measured 1.8e-6), and the jump of its
        ! Cartesian second derivatives across a node plane in R, phi and Z
        ! (points 2e-9 of a cell apart) is O(1e-9) of max |d2B/dx2|; that of
        ! the local interpolant is the change of its stencil.
        type(mgrid_t) :: grid
        type(sf_mgrid_field_t) :: field
        real(dp) :: x(3, 6), b(3, 6), j(3, 3, 6), h(3, 3, 3, 6), u(3), step(3), want(3), bc(3)
        real(dp) :: node_err, jump(2), scale
        integer :: st, i, jj, l, side, dir, pass
        integer, parameter :: nr = 24, planes = 30
        call synthetic(grid, nr, 'S', 1.0_dp, planes=planes)
        call mgrid_basis_init(field%basis, grid%b, nfp, grid%rmin, grid%rmax, grid%zmin, &
            grid%zmax, grid%unit_scale(), 5, st)
        if (st /= 0) error stop 'spline: basis init'
        call sf_mgrid_field_set_currents(field, [0.7_dp, -1.3_dp, 2.1_dp], st)
        if (st /= 0) error stop 'spline: interpolant'
        step = [(grid%rmax - grid%rmin)/(nr - 1), 2*pi/(nfp*planes), &
            (grid%zmax - grid%zmin)/(nr - 1)]
        node_err = 0; scale = 0
        do l = 1, planes, 7
            do jj = 1, nr, 5
                do i = 1, nr, 5
                    u = [grid%rmin + (i - 1)*step(1), (l - 1)*step(2), grid%zmin + (jj - 1)*step(3)]
                    x(:, 1) = [u(1)*cos(u(2)), u(1)*sin(u(2)), u(3)]
                    call field%field(x(:, 1:1), b(:, 1:1), st)
                    if (st /= 0) error stop 'spline: field at a node'
                    bc = [b(1, 1)*cos(u(2)) + b(2, 1)*sin(u(2)), -b(1, 1)*sin(u(2)) &
                        + b(2, 1)*cos(u(2)), b(3, 1)]
                    want = matmul(grid%b(:, i, jj, l, :), [0.7_dp, -1.3_dp, 2.1_dp])
                    node_err = max(node_err, maxval(abs(bc - want)))
                    scale = max(scale, maxval(abs(want)))
                end do
            end do
        end do
        node_err = node_err/scale
        ! A node on the R edge can come back from (R cos phi, R sin phi) one
        ! ulp outside the grid, as on glibc for nfp = 3, plane 22. It must still
        ! evaluate, while a point a micrometre outside must not.
        x(:, 1) = [nearest(grid%rmin, -1.0_dp), 0.0_dp, grid%zmin + 7*step(3)]
        call field%field(x(:, 1:1), b(:, 1:1), st)
        if (st /= 0) error stop 'spline: field one ulp outside the R edge'
        x(:, 1) = [grid%rmin - 1.0e-6_dp, 0.0_dp, grid%zmin + 7*step(3)]
        call field%field(x(:, 1:1), b(:, 1:1), st)
        if (st == 0) error stop 'spline: field outside the R edge'
        do pass = 1, 2
            field%local = pass == 2
            jump(pass) = 0
            do dir = 1, 3
                do side = 1, 2
                    ! across the node plane 11 (R, Z) or 9 (phi), off the others
                    u = [grid%rmin + 10.37_dp*step(1), 8.41_dp*step(2), grid%zmin + 12.63_dp*step(3)]
                    u(dir) = merge(grid%rmin + 10*step(1), merge(8*step(2), &
                        grid%zmin + 10*step(3), dir == 2), dir == 1) &
                        + (2*side - 3)*1.0e-9_dp*step(dir)
                    x(:, 2*dir + side - 2) = [u(1)*cos(u(2)), u(1)*sin(u(2)), u(3)]
                end do
            end do
            call field%field_jacobian(x, b, j, st, h)
            if (st /= 0) error stop 'spline: second derivatives'
            do dir = 1, 3
                jump(pass) = max(jump(pass), maxval(abs(h(:, :, :, 2*dir) - h(:, :, :, 2*dir - 1))))
            end do
            jump(pass) = jump(pass)/maxval(abs(h))
        end do
        print '(a,es10.3,a,2es10.3)', 'spline: node values ', node_err, &
            ', jump of d2B/dx2 across node planes (spline, local) ', jump
        if (node_err > 1.0e-5_dp) error stop 'spline: node values'
        if (jump(1) > 1.0e-7_dp) error stop 'spline: second derivatives jump'
        if (jump(2) < 1.0e3_dp*jump(1)) error stop 'spline: continuity check does not separate'
    end subroutine

    pure subroutine wire(x, b)
        ! B = z x (x - x_w)/|x - x_w|^2 in the plane of a wire along Z
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        real(dp) :: dx, dy
        dx = x(1) - wire_r*cos(wire_phi); dy = x(2) - wire_r*sin(wire_phi)
        b = [-dy, dx, 0.0_dp]/(dx*dx + dy*dy)
    end subroutine

    subroutine few_planes()
        ! An axisymmetric field on one plane and on three planes: the
        ! interpolation in phi has the degree the planes allow, so the field
        ! and its gradient do not depend on phi.
        type(mgrid_t) :: grid
        type(sf_mgrid_field_t) :: field
        real(dp) :: x(3, 3), b(3, 3), j(3, 3, 3), r, phi, want(3)
        integer :: planes, i, jj, l, st
        do planes = 1, 3, 2
            grid%ir = 33; grid%jz = 33; grid%kp = planes; grid%nfp = 1; grid%nextcur = 1
            grid%rmin = 1.0_dp; grid%rmax = 2.0_dp; grid%zmin = -0.5_dp; grid%zmax = 0.5_dp
            grid%mode = 'S'; grid%raw_coil_cur = [1.0_dp]
            if (allocated(grid%b)) deallocate (grid%b)
            allocate (grid%b(3, 33, 33, planes, 1))
            do l = 1, planes
                do jj = 1, 33
                    do i = 1, 33
                        r = grid%rmin + (i - 1)/32.0_dp
                        ! B = (z/R, 1/R, log R)
                        grid%b(:, i, jj, l, 1) = [(grid%zmin + (jj - 1)/32.0_dp)/r, 1/r, log(r)]
                    end do
                end do
            end do
            call mgrid_basis_init(field%basis, grid%b, 1, grid%rmin, grid%rmax, grid%zmin, &
                grid%zmax, grid%unit_scale(), 5, st)
            if (st /= 0) error stop 'few planes: basis init'
            call sf_mgrid_field_set_currents(field, [1.0_dp], st)
            if (st /= 0) error stop 'few planes: interpolant'
            do i = 1, 3
                phi = 0.3_dp + 2.0_dp*i
                x(:, i) = [1.47_dp*cos(phi), 1.47_dp*sin(phi), 0.13_dp]
            end do
            call field%field_jacobian(x, b, j, st)
            if (st /= 0) error stop 'few planes: field'
            do i = 1, 3
                phi = 0.3_dp + 2.0_dp*i
                want = [0.13_dp/1.47_dp*cos(phi) - sin(phi)/1.47_dp, &
                    0.13_dp/1.47_dp*sin(phi) + cos(phi)/1.47_dp, log(1.47_dp)]
                if (maxval(abs(b(:, i) - want)) > 1.0e-8_dp) error stop 'few planes: field depends on phi'
            end do
        end do
        print '(a)', 'few planes: axisymmetric field on 1 and 3 planes reproduced'
    end subroutine

    subroutine coil_detection()
        ! The analytic groups are curl free on the 3D grid (kp = 8): no node
        ! may be flagged. Adding the sheet B_Z = tanh((R - 1.5)/0.02), whose
        ! toroidal current density -B_Z'(R) sits at R = 1.5, flags nodes there
        ! only.
        type(mgrid_t) :: grid
        type(mgrid_basis_t) :: basis
        real(dp), allocatable :: points(:, :), b(:, :, :, :, :)
        real(dp) :: r
        integer :: st, i
        call synthetic(grid, 64, 'S', 1.0_dp)
        call mgrid_basis_init(basis, grid%b, nfp, grid%rmin, grid%rmax, grid%zmin, &
            grid%zmax, grid%unit_scale(), 5, st)
        call mgrid_current_nodes(basis, [1.0_dp, 1.0_dp, 1.0_dp], points)
        if (size(points, 2) /= 0) error stop 'coil found in a vacuum field'
        allocate (b(3, 64, 64, kp, 4))
        b(:, :, :, :, :3) = grid%b
        b(:, :, :, :, 4) = 0
        do i = 1, 64
            r = grid%rmin + (i - 1)*(grid%rmax - grid%rmin)/63
            b(3, i, :, :, 4) = tanh((r - 1.5_dp)/0.02_dp)
        end do
        call mgrid_basis_init(basis, b, nfp, grid%rmin, grid%rmax, grid%zmin, &
            grid%zmax, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], 5, st)
        call mgrid_current_nodes(basis, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], points)
        if (size(points, 2) == 0) error stop 'current sheet not found'
        if (maxval(abs(points(1, :) - 1.5_dp)) > 0.2_dp) &
            error stop 'coil nodes misplaced'
        print '(a,i0,a,2f7.3)', 'current sheet: ', size(points, 2), ' nodes in R ', &
            minval(points(1, :)), maxval(points(1, :))
    end subroutine

    subroutine raw_mode_and_bounds()
        ! VMEC2000 and VMEC++ multiply every grid by EXTCUR and never divide
        ! by raw_coil_cur, also in mode 'R'
        type(mgrid_t) :: grid, back
        type(mgrid_basis_t) :: scaled, raw
        real(dp) :: c1(3, 0:ntor, 3, npoint), s1(3, 0:ntor, 3, npoint)
        real(dp) :: c2(3, 0:ntor, 3, npoint), s2(3, 0:ntor, 3, npoint)
        real(dp) :: outside(2, 1), co(3, 0:ntor, 3, 1), so(3, 0:ntor, 3, 1)
        integer :: st
        character(256) :: message
        call synthetic(grid, 32, 'S', 1.0_dp)
        call mgrid_basis_init(scaled, grid%b, nfp, grid%rmin, grid%rmax, grid%zmin, &
            grid%zmax, grid%unit_scale(), 5, st)
        call synthetic(grid, 32, 'R', 2.5_dp)
        grid%b = grid%b/2.5_dp
        call mgrid_write('mgrid_synthetic_raw.nc', grid, st)
        call mgrid_read('mgrid_synthetic_raw.nc', back, st, message)
        if (st /= 0 .or. back%mode /= 'R') error stop 'raw mode read'
        call mgrid_basis_init(raw, back%b, nfp, back%rmin, back%rmax, back%zmin, &
            back%zmax, back%unit_scale(), 5, st)
        call scaled%sample(points, nfp, ntor, c1, s1, st)
        call raw%sample(points, nfp, ntor, c2, s2, st)
        if (maxval(abs(c1 - c2)) + maxval(abs(s1 - s2)) > 1e-14_dp) &
            error stop 'raw scaling'
        ! grid harmonics 1 and 2 only: k = 3 is absent from the field, zero
        if (maxval(abs(c1(:, 3, :, :))) + maxval(abs(s1(:, 3, :, :))) > 1e-13_dp) &
            error stop 'absent harmonic'
        outside(:, 1) = [0.5_dp, 0.0_dp]
        call scaled%sample(outside, nfp, ntor, co, so, st)
        if (st == 0) error stop 'point outside the grid accepted'
        ! a plasma nfp that is not a multiple of the grid's is rejected
        call scaled%sample(points, 2, ntor, c1, s1, st)
        if (st == 0) error stop 'incompatible nfp accepted'
    end subroutine
end program test_mgrid_field
