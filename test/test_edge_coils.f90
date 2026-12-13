program test_edge_coils
    ! Coil fields of the divertor geometry layer (docs/edge-divertor.md):
    !   loop      a 4096-gon circular loop against the elliptic-integral field
    !             of a circular filament off the axis;
    !   wire      a long rectangle against the angle form of the straight
    !             segment field, and the infinite-wire limit;
    !   symmetry  W7-X coils: div B and curl B of the exact Jacobian vanish,
    !             the field repeats after 2 pi/5 and obeys stellarator
    !             symmetry B(R, -phi, -Z) = (-B_R, B_phi, B_Z);
    !   grid      the interpolated W7-X field and its Jacobian against the
    !             direct field;
    !   w7x_iota  (slow) iota on the magnetic axis and inside the 5/5
    !             islands of the standard configuration;
    !   star_lite STAR_Lite design A, medium iota, converted from simsopt
    !             JSON: field-period and stellarator symmetry, magnetic axis
    !             and the upper X-point against the simsopt design curves;
    !   star_lite_grid (slow) the interpolated field inside the vessel.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_special_elliptic, only: ellip_k, ellip_e
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_mu0
    use milca_coil_fourier, only: coil_fourier_read, coil_fourier_expand
    use milca_edge_coil_field, only: edge_coil_field_t
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_build
    use milca_edge_field, only: edge_field_cyl
    use milca_edge_fieldline, only: fieldline_axis, fieldline_iota, LINE_HIT
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(len=32) :: check
    character(len=512) :: data_dir

    call get_command_argument(1, check)
    call get_command_argument(2, data_dir)
    select case (trim(check))
    case ('loop')
        call loop_check()
    case ('wire')
        call wire_check()
    case ('symmetry')
        call symmetry_check()
    case ('grid')
        call grid_check()
    case ('w7x_iota')
        call iota_check()
    case ('star_lite')
        call star_lite_check()
    case ('star_lite_grid')
        call star_lite_grid_check()
    case default
        error stop 'usage: test_edge_coils loop|wire|symmetry|grid|w7x_iota|star_lite [data_dir]'
    end select
    print '(a)', 'edge coils: '//trim(check)

contains

    ! Circular filament of radius a, current I in the plane z = 0: with
    ! k^2 = 4 a rho/((a + rho)^2 + z^2) and the complete integrals K, E of
    ! parameter k^2,
    !   B_z   = mu0 I/(2 pi s) [K + (a^2 - rho^2 - z^2)/d^2 E],
    !   B_rho = mu0 I z/(2 pi rho s) [-K + (a^2 + rho^2 + z^2)/d^2 E],
    ! s = sqrt((a + rho)^2 + z^2), d^2 = (a - rho)^2 + z^2.
    subroutine loop_check()
        type(edge_coil_field_t) :: f
        real(dp), allocatable :: pts(:, :)
        real(dp) :: a, rho, z, m, s, d2, bz, brho, b(3), err
        integer :: n, j, st, i
        a = 1.3_dp
        n = 4096
        allocate (pts(3, n))
        ! polygon with the same enclosed area per unit angle as the circle
        do j = 1, n
            pts(:, j) = a*sqrt(2*pi/n/sin(2*pi/n))*[cos(2*pi*(j - 1)/n), &
                sin(2*pi*(j - 1)/n), 0.0_dp]
        end do
        call coil_set_from_polylines(f%coils, [n], pts, status=st)
        f%current = [1e6_dp]
        err = 0
        do i = 1, 12
            rho = 0.1_dp*i
            z = 0.35_dp - 0.07_dp*i
            s = sqrt((a + rho)**2 + z**2)
            d2 = (a - rho)**2 + z**2
            m = 4*a*rho/s**2
            bz = coil_mu0*1e6_dp/(2*pi*s)*(ellip_k(m) + (a**2 - rho**2 - z**2)/d2*ellip_e(m))
            brho = coil_mu0*1e6_dp*z/(2*pi*rho*s)*(-ellip_k(m) + (a**2 + rho**2 + z**2)/d2* &
                ellip_e(m))
            call f%eval([rho*cos(0.3_dp), rho*sin(0.3_dp), z], b, st)
            err = max(err, norm2(b - [brho*cos(0.3_dp), brho*sin(0.3_dp), bz])/hypot(bz, brho))
        end do
        print '(a,es10.2)', '4096-gon against the circular loop, largest relative error:', err
        call require(err < 1e-10_dp, 'circular loop')
    end subroutine loop_check

    subroutine wire_check()
        type(edge_coil_field_t) :: f
        real(dp) :: b(3), half, d, ref, pts(3, 4)
        integer :: st, i
        half = 50
        ! long rectangle; the far side lies 1e4 m away
        pts = reshape([0.0_dp, -half, 0.0_dp, 0.0_dp, half, 0.0_dp, -1e4_dp, half, 0.0_dp, &
            -1e4_dp, -half, 0.0_dp], [3, 4])
        call coil_set_from_polylines(f%coils, [4], pts, status=st)
        f%current = [1e3_dp]
        do i = 1, 5
            d = 0.01_dp*10**(i - 1)
            call f%eval([d, 0.0_dp, 0.0_dp], b, st)
            ref = 0
            do st = 1, 4
                ref = ref + side(pts(:, st), pts(:, modulo(st, 4) + 1), [d, 0.0_dp, 0.0_dp])
            end do
            print '(a,f8.3,2es22.14)', 'd, B_z, four sides in angle form:', d, b(3), ref
            call require(abs(b(3)/ref - 1) < 1e-12_dp, 'finite wire')
        end do
        call f%eval([0.01_dp, 0.0_dp, 0.0_dp], b, st)
        call require(abs(-b(3)/(coil_mu0*1e3_dp/(2*pi*0.01_dp)) - 1) < 1e-3_dp, &
            'infinite wire limit')
    end subroutine wire_check

    ! B_z of the in-plane segment p -> q at x: mu0 I/(4 pi h)
    ! (cos theta_1 - cos theta_2) along u x (x - p).
    function side(p, q, x) result(bz)
        real(dp), intent(in) :: p(3), q(3), x(3)
        real(dp) :: bz, u(3), r1(3), r2(3), n
        u = (q - p)/norm2(q - p)
        r1 = x - p
        r2 = x - q
        n = u(1)*r1(2) - u(2)*r1(1)
        bz = coil_mu0*1e3_dp/(4*pi*abs(n))*(dot_product(u, r1)/norm2(r1) - &
            dot_product(u, r2)/norm2(r2))*sign(1.0_dp, n)
    end function side

    subroutine w7x_coils(f, status)
        type(edge_coil_field_t), intent(out) :: f
        integer, intent(out) :: status
        real(dp), allocatable :: c(:, :, :)
        integer :: i
        call coil_fourier_read(trim(data_dir)//'/W7-X.dat', c, status)
        if (status /= 0) then
            print '(a)', 'SKIP: no W7-X.dat in '//trim(data_dir)//' (tools/fetch_coil_data.sh)'
            stop 77
        end if
        call coil_fourier_expand(c, [(1.62e6_dp, i=1, 5), 0.0_dp, 0.0_dp], 160, 5, .true., &
            f%coils, f%current, status)
        f%periods = 5
    end subroutine w7x_coils

    subroutine symmetry_check()
        type(edge_coil_field_t) :: f
        real(dp) :: x(3), b(3), j(3, 3), bc(3), bm(3), bp(3), r, ph, z, err_div, err_curl, &
            err_sym
        integer :: st, i
        call w7x_coils(f, st)
        call require(st == 0 .and. f%coils%ncoil == 70, 'W7-X coils')
        err_div = 0
        err_curl = 0
        err_sym = 0
        do i = 1, 30
            r = 5.2_dp + 0.04_dp*i
            ph = 0.21_dp*i
            z = -0.6_dp + 0.04_dp*i
            x = [r*cos(ph), r*sin(ph), z]
            call f%eval(x, b, st, j)
            err_div = max(err_div, abs(j(1, 1) + j(2, 2) + j(3, 3))/norm2(j))
            err_curl = max(err_curl, norm2([j(3, 2) - j(2, 3), j(1, 3) - j(3, 1), &
                j(2, 1) - j(1, 2)])/norm2(j))
            call edge_field_cyl(f, r, ph, z, bc, st)
            call edge_field_cyl(f, r, ph + 2*pi/5, z, bp, st)
            call edge_field_cyl(f, r, -ph, -z, bm, st)
            err_sym = max(err_sym, norm2(bp - bc)/norm2(bc), &
                norm2(bm - [-bc(1), bc(2), bc(3)])/norm2(bc))
        end do
        print '(a,3es10.2)', 'div, curl, symmetry (relative):', err_div, err_curl, err_sym
        call require(err_div < 1e-12_dp .and. err_curl < 1e-12_dp, 'div and curl')
        call require(err_sym < 1e-12_dp, 'field-period and stellarator symmetry')
    end subroutine symmetry_check

    subroutine grid_check()
        type(edge_coil_field_t) :: f
        type(edge_grid_field_t) :: g
        real(dp) :: x(3), b(3), bg(3), j(3, 3), jg(3, 3), r, ph, z, eb, ej, ediv
        integer :: st, i
        call w7x_coils(f, st)
        call grid_field_build(g, f, [4.4_dp, 6.8_dp], [-1.45_dp, 1.45_dp], 97, 72, 117, st)
        call require(st == 0, 'grid')
        eb = 0
        ej = 0
        ediv = 0
        ! inside the plasma near the bean-shaped plane, in all five periods
        do i = 1, 30
            r = 5.6_dp + 0.02_dp*i
            ph = 0.003_dp*i + 2*pi*mod(i, 5)/5
            z = -0.3_dp + 0.02_dp*i
            x = [r*cos(ph), r*sin(ph), z]
            call f%eval(x, b, st, j)
            call g%eval(x, bg, st, jg)
            eb = max(eb, norm2(bg - b)/norm2(b))
            ej = max(ej, norm2(jg - j)/norm2(j))
            ediv = max(ediv, abs(jg(1, 1) + jg(2, 2) + jg(3, 3))/norm2(jg))
        end do
        print '(a,3es10.2)', 'grid field, Jacobian, div (relative):', eb, ej, ediv
        call require(eb < 5e-5_dp .and. ej < 2e-3_dp .and. ediv < 1e-3_dp, 'grid field')
    end subroutine grid_check

    ! Published standard configuration: iota 0.85 to 0.87 on the axis and
    ! about 0.97 at the last closed surface inside the 5/5 islands.
    subroutine iota_check()
        type(edge_coil_field_t) :: f
        type(edge_grid_field_t) :: g
        real(dp) :: axis(2), iota, io(0:40), edge
        integer :: st, k, cnt(0:40)
        call w7x_coils(f, st)
        call grid_field_build(g, f, [4.4_dp, 6.8_dp], [-1.45_dp, 1.45_dp], 97, 72, 117, st)
        call fieldline_axis(g, [5.95_dp, 0.0_dp], 0.0_dp, 72, axis, iota, st)
        print '(a,3f10.5)', 'axis R, Z, iota:', axis, iota
        call require(st == LINE_HIT .and. iota > 0.85_dp .and. iota < 0.87_dp, 'iota on axis')
        !$omp parallel do schedule(dynamic)
        do k = 0, 40
            call fieldline_iota(g, [axis(1) + 0.24_dp + 0.001_dp*k, axis(2)], axis, 0.0_dp, 72, &
                500, io(k), cnt(k))
        end do
        ! last start below the island plateau iota = 1
        edge = 0
        do k = 0, 40
            if (io(k) < 0.99_dp) edge = io(k)
            if (io(k) >= 0.99_dp) exit
        end do
        print '(a,f10.5)', 'iota at the last surface inside the islands:', edge
        call require(edge > 0.96_dp .and. edge < 0.99_dp, 'iota at the edge')
    end subroutine iota_check

    ! The six coils are listed one by one (expand_coils = .false.); the
    ! symmetry of the field checks the rotations and flips of the
    ! conversion. Reference points at phi = 0 and 90 deg from the
    ! CurveRZFourier axis and X-point curves of the same JSON file
    ! (simsopt objects CurveRZFourier1 and CurveRZFourier3), which simsopt
    ! computed with its own Biot-Savart quadrature; iota on the axis 0.23
    ! (simsopt configs/zoo.py, STAR_Lite-A_medium).
    subroutine star_lite_check()
        type(edge_coil_field_t) :: f
        real(dp), allocatable :: c(:, :, :)
        real(dp) :: cur(6), bc(3), bp(3), bm(3), r, ph, z, err_sym, axis(2), iota, xp(2), tr, &
            d_axis, d_xp
        real(dp), parameter :: ref_axis(2, 2) = reshape([0.47505_dp, 0.0_dp, 0.52547_dp, &
            0.0_dp], [2, 2]), ref_xp(2, 2) = reshape([0.57142_dp, 0.10722_dp, 0.54568_dp, &
            0.19208_dp], [2, 2])
        integer :: st, i, unit, k
        call coil_fourier_read(trim(data_dir)//'/designA_medium.dat', c, st)
        if (st /= 0) then
            print '(a)', 'SKIP: no designA_medium.dat in '//trim(data_dir)// &
                ' (tools/fetch_coil_data.sh)'
            stop 77
        end if
        open (newunit=unit, file=trim(data_dir)//'/designA_medium.currents', status='old', &
            action='read')
        read (unit, *) cur
        close (unit)
        call require(size(c, 3) == 6, 'six coils')
        call coil_fourier_expand(c, cur, 400, 1, .false., f%coils, f%current, st)
        f%periods = 2
        err_sym = 0
        do i = 1, 30
            r = 0.40_dp + 0.007_dp*i
            ph = 0.21_dp*i
            z = -0.15_dp + 0.01_dp*i
            call edge_field_cyl(f, r, ph, z, bc, st)
            call edge_field_cyl(f, r, ph + pi, z, bp, st)
            call edge_field_cyl(f, r, -ph, -z, bm, st)
            err_sym = max(err_sym, norm2(bp - bc)/norm2(bc), &
                norm2(bm - [-bc(1), bc(2), bc(3)])/norm2(bc))
        end do
        print '(a,es10.2)', 'field-period and stellarator symmetry (relative):', err_sym
        call require(err_sym < 1e-12_dp, 'symmetry')
        d_axis = 0
        d_xp = 0
        do k = 1, 2
            ph = (k - 1)*pi/2
            call fieldline_axis(f, ref_axis(:, k), ph, 90, axis, iota, st)
            call require(st == LINE_HIT .and. abs(iota - 0.23_dp) < 0.01_dp, 'magnetic axis')
            call fieldline_axis(f, ref_xp(:, k), ph, 90, xp, iota, st, trace=tr)
            call require(st == LINE_HIT .and. tr > 2, 'hyperbolic X-point')
            print '(a,f5.1,a,2f9.5,a,f7.4,a,2f9.5,a,f8.3)', 'phi', ph*180/pi, ' deg: axis', &
                axis, ', iota', iota, ', X-point', xp, ', X-point map trace', tr
            d_axis = max(d_axis, norm2(axis - ref_axis(:, k)))
            d_xp = max(d_xp, norm2(xp - ref_xp(:, k)))
        end do
        print '(a,2es10.2)', 'distance to the simsopt axis and X-point [m]:', d_axis, d_xp
        call require(d_axis < 5e-5_dp .and. d_xp < 5e-5_dp, 'axis and X-point')
    end subroutine star_lite_check

    ! Interpolated field inside the STAR_Lite vessel against the direct sum
    ! at 20000 quasi-random points of the box, of which those inside count.
    ! The coils pass through the box 5 cm from the vessel, so the spline
    ! needs 5 mm nodes there.
    subroutine star_lite_grid_check()
        use milca_edge_targets, only: edge_mesh_t, mesh_finalize, mesh_inside
        use milca_edge_obj_mesh, only: mesh_add_obj
        type(edge_coil_field_t) :: f
        type(edge_grid_field_t) :: g
        type(edge_mesh_t) :: mesh
        real(dp), allocatable :: c(:, :, :)
        real(dp) :: cur(6), x(3), b(3), bg(3), j(3, 3), jg(3, 3), u(3), eb, ej
        integer :: st, i, unit, n
        call coil_fourier_read(trim(data_dir)//'/designA_medium.dat', c, st)
        if (st /= 0) stop 77
        open (newunit=unit, file=trim(data_dir)//'/designA_medium.currents', status='old', &
            action='read')
        read (unit, *) cur
        close (unit)
        call coil_fourier_expand(c, cur, 160, 1, .false., f%coils, f%current, st)
        f%periods = 2
        call mesh_add_obj(mesh, 1, trim(data_dir)//'/sheetmetal_chamber.obj', 1.0_dp, st)
        call require(st == 0, 'vessel')
        call mesh_finalize(mesh, 32)
        call grid_field_build(g, f, [0.2_dp, 0.9_dp], [-0.37_dp, 0.37_dp], 141, 314, 149, st)
        call require(st == 0, 'grid')
        eb = 0
        ej = 0
        n = 0
        do i = 1, 20000
            u = mod(i*[0.6180339887_dp, 0.7548776662_dp, 0.5698402910_dp], 1.0_dp)
            x = [0.2_dp + 0.7_dp*u(1), 0.0_dp, -0.37_dp + 0.74_dp*u(3)]
            x = [x(1)*cos(2*pi*u(2)), x(1)*sin(2*pi*u(2)), x(3)]
            if (.not. mesh_inside(mesh, x)) cycle
            n = n + 1
            call f%eval(x, b, st, j)
            call g%eval(x, bg, st, jg)
            eb = max(eb, norm2(bg - b)/norm2(b))
            ej = max(ej, norm2(jg - j)/norm2(j))
        end do
        print '(a,i0,a,2es10.2)', 'grid inside the vessel, ', n, ' points: field, Jacobian', eb, ej
        call require(n > 5000 .and. eb < 1e-5_dp .and. ej < 3e-4_dp, 'grid field')
    end subroutine star_lite_grid_check

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require
end program test_edge_coils
