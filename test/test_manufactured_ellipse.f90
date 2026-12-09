program test_manufactured_ellipse
    ! Manufactured vacuum free boundary whose answer is known: the rotating
    ! ellipse S_e
    !     R = 1 + A cos t + E cos(t - N phi),  Z = A sin t - E sin(t - N phi)
    ! is a flux surface of the coil field
    !     B = (1/R) e_phi + sum_j q_j (x - y_j)/|x - y_j|^3,
    ! a wire on the z axis (1 T at R = 1) and monopoles y_j at the distance
    ! DELTA outside S_e, with all N rotations and stellarator images of
    ! opposite sign, the q_j fitted to B . n = 0 on S_e by least squares.
    ! The zero-pressure, zero-current free boundary with the toroidal flux
    ! through S_e must return S_e.
    !   test_manufactured_ellipse mgrid DIR [E]   writes DIR/mgrid.nc and
    !       DIR/input.nml (the deck without solver settings) and checks the
    !       fit on points not used in it
    !   test_manufactured_ellipse check FILE TOL [E]   largest distance (m) of
    !       the points of a MILCA surface export (columns phi theta R Z) from
    !       S_e, fails above TOL
    ! E (default 0.06) sets the elongation and with it the edge iota.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mgrid_file, only: mgrid_t, mgrid_write
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: a = 0.2_dp, delta = 0.1_dp
    real(dp) :: e = 0.06_dp
    integer, parameter :: nfp = 5, ns_t = 32, ns_p = 24
    real(dp), allocatable :: ys(:, :), sg(:), q(:)
    character(512) :: mode, path, arg
    real(dp) :: tol
    call get_command_argument(1, mode)
    call get_command_argument(2, path)
    select case (trim(mode))
    case ('mgrid')
        if (command_argument_count() >= 3) then
            call get_command_argument(3, arg); read (arg, *) e
        end if
        call build(trim(path))
    case ('check')
        call get_command_argument(3, arg); read (arg, *) tol
        if (command_argument_count() >= 4) then
            call get_command_argument(4, arg); read (arg, *) e
        end if
        call check(trim(path), tol)
    case default
        error stop 'usage: test_manufactured_ellipse mgrid DIR [E] | check FILE TOL [E]'
    end select
contains
    subroutine surface(t, p, x, n)
        ! point and outward unit normal of S_e
        real(dp), intent(in) :: t, p
        real(dp), intent(out) :: x(3), n(3)
        real(dp) :: r, z, rt, zt, rp, zp, xt(3), xp(3)
        r = 1 + a*cos(t) + e*cos(t - nfp*p); z = a*sin(t) - e*sin(t - nfp*p)
        rt = -a*sin(t) - e*sin(t - nfp*p); zt = a*cos(t) - e*cos(t - nfp*p)
        rp = nfp*e*sin(t - nfp*p); zp = nfp*e*cos(t - nfp*p)
        x = [r*cos(p), r*sin(p), z]
        xt = [rt*cos(p), rt*sin(p), zt]
        xp = [rp*cos(p) - r*sin(p), rp*sin(p) + r*cos(p), zp]
        n = [xt(2)*xp(3) - xt(3)*xp(2), xt(3)*xp(1) - xt(1)*xp(3), xt(1)*xp(2) - xt(2)*xp(1)]
        n = -n/norm2(n)
    end subroutine

    function field(x) result(b)
        real(dp), intent(in) :: x(3)
        real(dp) :: b(3), d(3), r2
        integer :: j
        r2 = x(1)**2 + x(2)**2
        b = [-x(2), x(1), 0.0_dp]/r2
        do j = 1, size(ys, 2)
            d = x - ys(:, j)
            b = b + sg(j)*q(mod(j - 1, size(q)) + 1)*d/norm2(d)**3
        end do
    end function

    subroutine build(dir)
        character(*), intent(in) :: dir
        real(dp), allocatable :: m(:, :), rhs(:), s(:), work(:)
        integer, allocatable :: iwork(:)
        real(dp) :: x(3), n(3), y(3), d(3), c, sn, worst, big, flux, b(3), t, p, r, w
        real(dp) :: gx(32), gw(32)
        integer :: i, j, k, l, row, col, nrow, ncol, rank, info, lwork, nimg
        type(mgrid_t) :: grid
        ncol = ns_t*ns_p; nrow = 4*ncol; nimg = 2*nfp
        allocate (ys(3, ncol*nimg), sg(ncol*nimg), q(ncol))
        do j = 1, ns_p
            do i = 1, ns_t
                col = i + (j - 1)*ns_t
                call surface(2*pi*(i - 0.5_dp)/ns_t, 2*pi*(j - 0.5_dp)/(ns_p*nfp), x, n)
                y = x + delta*n
                do k = 0, nfp - 1
                    c = cos(2*pi*k/nfp); sn = sin(2*pi*k/nfp)
                    ys(:, col + 2*k*ncol) = [c*y(1) - sn*y(2), sn*y(1) + c*y(2), y(3)]
                    ys(:, col + (2*k + 1)*ncol) = [c*y(1) + sn*y(2), sn*y(1) - c*y(2), -y(3)]
                    sg(col + 2*k*ncol) = 1; sg(col + (2*k + 1)*ncol) = -1
                end do
            end do
        end do
        allocate (m(nrow, ncol), rhs(nrow))
        do j = 1, 2*ns_p
            do i = 1, 2*ns_t
                row = i + (j - 1)*2*ns_t
                p = 2*pi*(j - 1)/(2*ns_p*nfp)
                call surface(2*pi*(i - 1)/(2*ns_t), p, x, n)
                rhs(row) = -dot_product([-x(2), x(1), 0.0_dp]/(x(1)**2 + x(2)**2), n)
                do col = 1, ncol
                    m(row, col) = 0
                    do k = 0, nimg - 1
                        d = x - ys(:, col + k*ncol)
                        m(row, col) = m(row, col) + sg(col + k*ncol)*dot_product(d, n)/norm2(d)**3
                    end do
                end do
            end do
        end do
        allocate (s(ncol), work(1), iwork(1))
        call dgelsd(nrow, ncol, 1, m, nrow, rhs, nrow, s, 1.0e-13_dp, rank, work, -1, iwork, info)
        lwork = int(work(1)); deallocate (work, iwork); allocate (work(lwork), iwork(max(1, 30*ncol)))
        call dgelsd(nrow, ncol, 1, m, nrow, rhs, nrow, s, 1.0e-13_dp, rank, work, lwork, iwork, info)
        if (info /= 0) error stop 'dgelsd'
        q = rhs(:ncol)
        ! B . n on points not used in the fit
        worst = 0; big = 0
        do k = 1, 2000
            t = 2*pi*modulo(0.6180339887_dp*k, 1.0_dp); p = 2*pi*modulo(0.7548776662_dp*k, 1.0_dp)
            call surface(t, p, x, n)
            b = field(x)
            worst = max(worst, abs(dot_product(b, n))); big = max(big, norm2(b))
        end do
        print '(a,i0,a,es10.3)', 'manufactured ellipse: ', ncol, ' sources per period, max |B.n|/max |B| ', &
            worst/big
        if (worst/big > 1.0e-3_dp) error stop 'the monopole fit does not make S_e a flux surface'
        ! toroidal flux through the section phi = 0: R = 1 + (a+e) cos t, Z = (a-e) sin t
        call gauss(gx, gw)
        flux = 0
        do l = 1, 32
            r = gx(l)
            do i = 1, 256
                t = 2*pi*(i - 1)/256
                x = [1 + r*(a + e)*cos(t), 0.0_dp, r*(a - e)*sin(t)]
                w = gw(l)*r*(a + e)*(a - e)*2*pi/256
                flux = flux + w*dot_product(field(x), [0.0_dp, 1.0_dp, 0.0_dp])
            end do
        end do
        ! mgrid around S_e, inside the source surface
        grid%ir = 121; grid%jz = 121; grid%kp = 36; grid%nfp = nfp; grid%nextcur = 1
        grid%rmin = 1 - a - e - 0.4_dp*delta; grid%rmax = 1 + a + e + 0.4_dp*delta
        grid%zmax = a + e + 0.4_dp*delta; grid%zmin = -grid%zmax
        allocate (grid%raw_coil_cur(1), grid%b(3, grid%ir, grid%jz, grid%kp, 1))
        grid%raw_coil_cur = 1
        !$omp parallel do collapse(2) private(i, j, k, r, x, b, p)
        do l = 1, grid%kp
            do j = 1, grid%jz
                do i = 1, grid%ir
                    p = 2*pi*(l - 1)/(grid%kp*nfp)
                    r = grid%rmin + (grid%rmax - grid%rmin)*(i - 1)/(grid%ir - 1)
                    x = [r*cos(p), r*sin(p), grid%zmin + (grid%zmax - grid%zmin)*(j - 1)/(grid%jz - 1)]
                    b = field(x)
                    grid%b(:, i, j, l, 1) = [b(1)*cos(p) + b(2)*sin(p), -b(1)*sin(p) + b(2)*cos(p), b(3)]
                end do
            end do
        end do
        call mgrid_write(dir//'/mgrid.nc', grid, info)
        if (info /= 0) error stop 'mgrid_write'
        open (newunit=k, file=dir//'/input.nml', status='replace')
        write (k, '(a)') '&nested_input'
        write (k, '(a,i0,a,es24.16,a)') '  nfp = ', nfp, ', mpol = 1, ntor = 1, phiedge = ', flux, ','
        write (k, '(a,es24.16,a,es24.16,a)') '  rbc(0,0) = 1.0, rbc(0,1) = ', a, ', zbs(0,1) = ', a, ','
        write (k, '(a,es24.16,a,es24.16,a)') '  rbc(1,1) = ', e, ', zbs(1,1) = ', -e, ','
        write (k, '(a)') '  prescribe_current = .true., iota(0) = 0.3, free_boundary = .true.,'
        write (k, '(a)') "  mgrid_file = 'mgrid.nc', extcur(1) = 1.0,"
        write (k, '(a)') '/'
        close (k)
        print '(a,es22.14)', 'manufactured ellipse: toroidal flux (Wb) ', flux
    end subroutine

    subroutine gauss(x, w)
        ! Gauss-Legendre nodes and weights on (0, 1)
        real(dp), intent(out) :: x(:), w(:)
        real(dp) :: z, p, dp1
        integer :: i, k, n
        n = size(x)
        do i = 1, n
            z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
            do k = 1, 100
                call legendre(n, z, p, dp1)
                z = z - p/dp1
                if (abs(p/dp1) < 1.0e-15_dp) exit
            end do
            call legendre(n, z, p, dp1)
            x(i) = (1 - z)/2; w(i) = 1/((1 - z*z)*dp1*dp1)
        end do
    end subroutine

    subroutine legendre(n, z, p, dp1)
        integer, intent(in) :: n
        real(dp), intent(in) :: z
        real(dp), intent(out) :: p, dp1
        real(dp) :: p0, p1, p2
        integer :: k
        p0 = 1; p1 = z
        do k = 2, n
            p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k
            p0 = p1; p1 = p2
        end do
        p = p1; dp1 = n*(z*p1 - p0)/(z*z - 1)
    end subroutine

    subroutine check(file, tol)
        character(*), intent(in) :: file
        real(dp), intent(in) :: tol
        real(dp) :: ph, th, r, z, t, best, dist, f, g, h, x(3), n(3), worst
        integer :: u, ios, i, k, npoint
        character(256) :: line
        worst = 0; npoint = 0
        open (newunit=u, file=file, status='old', action='read')
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
            read (line, *) ph, th, r, z
            npoint = npoint + 1
            ! the nearest point of the section of S_e at ph: coarse search, then Newton
            best = huge(1.0_dp)
            do i = 0, 255
                call surface(2*pi*i/256, ph, x, n)
                dist = (hypot(x(1), x(2)) - r)**2 + (x(3) - z)**2
                if (dist < best) then
                    best = dist; t = 2*pi*i/256
                end if
            end do
            do k = 1, 30
                call parts(t, ph, r, z, f, g, h)
                if (abs(g/h) < 1.0e-14_dp) exit
                t = t - g/h
            end do
            call parts(t, ph, r, z, f, g, h)
            worst = max(worst, sqrt(f))
        end do
        close (u)
        if (npoint < 100) error stop 'too few boundary points in the export'
        print '(a,i0,a,es10.3,a)', 'manufactured ellipse: largest distance of ', npoint, &
            ' boundary points from S_e ', worst, ' m'
        if (.not. worst <= tol) error stop 'the free boundary is not S_e'
    end subroutine

    subroutine parts(t, ph, r, z, f, g, h)
        ! f = squared distance in the plane, g = df/dt, h = d2f/dt2
        real(dp), intent(in) :: t, ph, r, z
        real(dp), intent(out) :: f, g, h
        real(dp) :: rs, zs, rt, zt, rtt, ztt
        rs = 1 + a*cos(t) + e*cos(t - nfp*ph); zs = a*sin(t) - e*sin(t - nfp*ph)
        rt = -a*sin(t) - e*sin(t - nfp*ph); zt = a*cos(t) - e*cos(t - nfp*ph)
        rtt = -a*cos(t) - e*cos(t - nfp*ph); ztt = -a*sin(t) + e*sin(t - nfp*ph)
        f = (rs - r)**2 + (zs - z)**2
        g = 2*((rs - r)*rt + (zs - z)*zt)
        h = 2*(rt*rt + (rs - r)*rtt + zt*zt + (zs - z)*ztt)
    end subroutine
end program
