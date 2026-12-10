module exterior_bench_field
    ! Exact field of straight filament segments (Biot-Savart), the test field
    ! of the exterior benchmark, as an external field of the free boundary.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    implicit none
    type, extends(sf_external_field_t) :: filament_set_t
        real(dp), allocatable :: a(:, :), b(:, :), cur(:)
        real(dp) :: sign = 1
    contains
        procedure :: field => filament_set_field
        procedure :: field_jacobian => filament_set_jacobian
    end type
    ! wall time spent in filament_set_field (s)
    real(dp) :: field_seconds = 0
contains
    subroutine segment_field(self, x, b)
        class(filament_set_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        real(dp) :: ra(3), rb(3), la, lb
        integer :: s
        b = 0
        do s = 1, size(self%cur)
            ra = self%a(:, s) - x; rb = self%b(:, s) - x
            la = norm2(ra); lb = norm2(rb)
            b = b + 1.0e-7_dp*self%cur(s)*(la + lb)/(la*lb*(la*lb + dot_product(ra, rb))) &
                *[ra(2)*rb(3) - ra(3)*rb(2), ra(3)*rb(1) - ra(1)*rb(3), ra(1)*rb(2) - ra(2)*rb(1)]
        end do
    end subroutine
    subroutine filament_set_field(self, x, b, status)
        class(filament_set_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        integer(int64) :: c0, c1, rate
        integer :: k
        call system_clock(c0, rate)
        !$omp parallel do default(shared) private(k) schedule(static)
        do k = 1, size(x, 2)
            call segment_field(self, x(:, k), b(:, k))
            b(:, k) = self%sign*b(:, k)
        end do
        !$omp end parallel do
        call system_clock(c1)
        field_seconds = field_seconds + real(c1 - c0, dp)/rate
        status = 0
    end subroutine
    subroutine filament_set_jacobian(self, x, b, j, status, h)
        ! not used by the exterior solve
        class(filament_set_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        call filament_set_field(self, x, b, status)
        j = 0
        if (present(h)) h = 0
        status = 1
    end subroutine
end module

program exterior_bench
    ! Exterior Neumann problem of the free boundary with a known solution:
    ! the coil field B_c is minus the field B_f of filaments inside the
    ! surface S, so the exterior field B_c + grad u vanishes on and outside S
    ! and the plasma field equals B_f outside. Prints the largest and rms
    ! tangential exterior field on the evaluation points (T), the largest
    ! |B_p - B_f| on the off-surface targets at d = 0.05 a and 0.25 a (T, only
    ! sources, whose representation holds off S), the condition number
    ! estimate of the linear system (LAPACK, 1-norm), the wall time of setup
    ! and solve without the filament field (s) and the peak memory (MB).
    !   exterior_bench nystrom SURF NFP FIL CURRENT TARGETS NT NP [R0 NRADIAL NANGLE ORDER]
    !   exterior_bench sources SURF NFP FIL CURRENT TARGETS ALPHA NST NH
    ! SURF: lines m n rc zs of R = sum rc cos(m theta - n nfp phi),
    ! Z = sum zs sin(...); FIL: lines x y z I (MAKEGRID polygons, all
    ! periods); CURRENT: net toroidal current of FIL (A, along +phi), carried
    ! by a filament through the axis estimate A (midpoint of the theta = 0 and
    ! theta = pi points), as in the free-boundary solve; TARGETS: lines
    ! x y z d/a or "-".
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    !$ use omp_lib, only: omp_get_max_threads
    use exterior_bench_field, only: filament_set_t, field_seconds
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient, TNYS_OK
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_initial, SF_OK
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, &
        sf_vacuum_field, sf_mgrid_field_t, sf_mgrid_field_set_currents
    use milca_mgrid_file, only: mgrid_t, mgrid_read
    use milca_ideal_fb_mgrid, only: mgrid_basis_init
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    integer, parameter :: naxis = 256
    character(256) :: method, surf, fils, tgts, arg
    integer :: nfp, nmode, u, ios, k, threads
    integer, allocatable :: mm(:), nn(:)
    real(dp), allocatable :: rc(:), zs(:), tg(:, :), axis(:, :)
    real(dp) :: inet
    type(filament_set_t) :: fil
    type(coil_set_t) :: axis_wire
    type(toroidal_nystrom_t) :: op
    type(sf_vacuum_t) :: vac
    ! EXTERIOR_MGRID=FILE: the coil field of FILE (unit currents) instead of
    ! the filaments, the error then the tangential grad u on S
    type(sf_mgrid_field_t) :: coils
    logical :: use_mgrid = .false.
    integer :: ns_r
    integer(int64) :: c0, c1, rate

    call get_command_argument(1, method)
    call get_command_argument(2, surf)
    call get_command_argument(3, arg); read (arg, *) nfp
    call get_command_argument(4, fils)
    call get_command_argument(5, arg); read (arg, *) inet
    call get_command_argument(6, tgts)
    call read_surface()
    call read_filaments()
    call read_mgrid()
    call read_targets()
    call axis_curve()
    threads = 1
    !$ threads = omp_get_max_threads()
    select case (trim(method))
    case ('nystrom', 'nystrom-mf')
        call run_nystrom()
    case ('sources', 'sources-offset')
        call run_sources()
    case default
        error stop 'method: nystrom, sources or sources-offset'
    end select
contains
    subroutine read_mgrid()
        type(mgrid_t) :: grid
        character(512) :: file, message
        integer :: length, st
        call get_environment_variable('EXTERIOR_MGRID', file, length)
        if (length == 0) return
        use_mgrid = .true.
        call mgrid_read(trim(file), grid, st, message)
        if (st /= 0) error stop 'mgrid read'
        call mgrid_basis_init(coils%basis, grid%b, grid%nfp, grid%rmin, grid%rmax, &
            grid%zmin, grid%zmax, grid%unit_scale(), 5, st)
        if (st /= 0) error stop 'mgrid basis'
        call sf_mgrid_field_set_currents(coils, [(1.0_dp, k=1, grid%nextcur)], st)
        if (st /= 0) error stop 'mgrid interpolant'
    end subroutine
    subroutine read_surface()
        integer :: m, n
        real(dp) :: r, z
        allocate (mm(0), nn(0), rc(0), zs(0))
        open (newunit=u, file=surf, status='old', action='read')
        do
            read (u, *, iostat=ios) m, n, r, z
            if (ios /= 0) exit
            mm = [mm, m]; nn = [nn, n]; rc = [rc, r]; zs = [zs, z]
        end do
        close (u)
        nmode = size(mm)
    end subroutine
    subroutine read_filaments()
        real(dp), allocatable :: p(:, :), c(:)
        real(dp) :: v(4)
        integer :: n, i, s
        n = 0
        open (newunit=u, file=fils, status='old', action='read')
        do
            read (u, *, iostat=ios) v
            if (ios /= 0) exit
            n = n + 1
        end do
        allocate (p(3, n), c(n))
        rewind (u)
        do i = 1, n
            read (u, *) v
            p(:, i) = v(1:3); c(i) = v(4)
        end do
        close (u)
        s = count(c(1:n - 1) /= 0)
        allocate (fil%a(3, s), fil%b(3, s), fil%cur(s))
        s = 0
        do i = 1, n - 1
            if (c(i) == 0) cycle
            s = s + 1
            fil%a(:, s) = p(:, i); fil%b(:, s) = p(:, i + 1); fil%cur(s) = c(i)
        end do
    end subroutine
    subroutine read_targets()
        real(dp) :: v(4)
        allocate (tg(4, 0))
        if (trim(tgts) == '-') return
        open (newunit=u, file=tgts, status='old', action='read')
        do
            read (u, *, iostat=ios) v
            if (ios /= 0) exit
            tg = reshape([tg, v], [4, size(tg, 2) + 1])
        end do
        close (u)
    end subroutine
    subroutine axis_curve()
        ! midpoint of the theta = 0 and theta = pi points, one full turn
        real(dp) :: phi, x0(3), x1(3), nrm(3)
        integer :: i, st
        allocate (axis(3, naxis*nfp))
        do i = 1, naxis*nfp
            phi = 2*pi*(i - 1)/(naxis*nfp)
            call point(0.0_dp, phi, x0, nrm)
            call point(pi, phi, x1, nrm)
            axis(:, i) = 0.5_dp*(x0 + x1)
        end do
        call coil_set_from_polylines(axis_wire, [naxis*nfp], axis, status=st)
        if (st /= 0) error stop 'axis filament'
    end subroutine
    subroutine point(theta, phi, x, nrm)
        real(dp), intent(in) :: theta, phi
        real(dp), intent(out) :: x(3), nrm(3)
        real(dp) :: r, z, rt, rp, zt, zp, a, xt(3), xp(3)
        integer :: c
        r = 0; z = 0; rt = 0; rp = 0; zt = 0; zp = 0
        do c = 1, nmode
            a = mm(c)*theta - nn(c)*nfp*phi
            r = r + rc(c)*cos(a); z = z + zs(c)*sin(a)
            rt = rt - mm(c)*rc(c)*sin(a); zt = zt + mm(c)*zs(c)*cos(a)
            rp = rp + nn(c)*nfp*rc(c)*sin(a); zp = zp - nn(c)*nfp*zs(c)*cos(a)
        end do
        x = [r*cos(phi), r*sin(phi), z]
        xt = [rt*cos(phi), rt*sin(phi), zt]
        xp = [rp*cos(phi) - r*sin(phi), rp*sin(phi) + r*cos(phi), zp]
        nrm = [xt(2)*xp(3) - xt(3)*xp(2), xt(3)*xp(1) - xt(1)*xp(3), xt(1)*xp(2) - xt(2)*xp(1)]
        nrm = nrm/norm2(nrm)
    end subroutine
    real(dp) function peak_rss_mb() result(mb)
        character(256) :: line
        integer :: v
        mb = -1
        open (newunit=v, file='/proc/self/status', status='old', action='read', iostat=ios)
        if (ios /= 0) return
        do
            read (v, '(a)', iostat=ios) line
            if (ios /= 0) exit
            if (line(1:6) == 'VmHWM:') read (line(7:), *) mb
        end do
        close (v)
        mb = mb/1024
    end function
    subroutine report(name, params, emax, erms, off, cond, seconds)
        character(*), intent(in) :: name, params
        real(dp), intent(in) :: emax, erms, off(2), cond, seconds
        character(16) :: o(2)
        integer :: i
        do i = 1, 2
            if (off(i) < 0) then
                o(i) = 'nan'
            else
                write (o(i), '(es11.4)') off(i)
            end if
        end do
        print '(a,1x,a,a,es11.4,a,es11.4,a,a,a,a,a,es10.3,a,f10.4,a,f9.4,a,f10.1,a,i0)', name, params, &
            ' err_max', emax, ' err_rms', erms, ' off05 ', trim(adjustl(o(1))), ' off25 ', &
            trim(adjustl(o(2))), ' cond', cond, ' time', seconds, ' field', field_seconds, &
            ' rss', peak_rss_mb(), ' threads ', threads
    end subroutine
    subroutine run_nystrom()
        real(dp), allocatable :: x(:, :), be(:, :), g(:), uu(:), gs(:, :)
        real(dp) :: r0, emax, esq, bt(3), bi(3), anorm, rcond
        integer :: nt, np, nr, na, q, i, j, st
        logical :: mf
        character(64) :: params
        call get_command_argument(7, arg); read (arg, *) nt
        call get_command_argument(8, arg); read (arg, *) np
        r0 = 0; nr = 16; na = 40; q = 10
        if (command_argument_count() >= 12) then
            call get_command_argument(9, arg); read (arg, *) r0
            call get_command_argument(10, arg); read (arg, *) nr
            call get_command_argument(11, arg); read (arg, *) na
            call get_command_argument(12, arg); read (arg, *) q
        end if
        allocate (x(3, nt*np), be(3, nt*np), g(nt*np), uu(nt*np), gs(3, nt*np))
        do j = 1, np
            do i = 1, nt
                k = i + (j - 1)*nt
                call point(2*pi*(i - 1)/nt, 2*pi*(j - 1)/(np*nfp), x(:, k), bt)
            end do
        end do
        ! B_e = B_c + (field of the net current on the axis estimate)
        fil%sign = -1
        if (use_mgrid) then
            call coils%field(x, be, st)
        else
            call fil%field(x, be, st)
        end if
        do k = 1, nt*np
            call coil_set_b_cart(axis_wire, [inet], x(:, k), bi)
            be(:, k) = be(:, k) + bi
        end do
        ! nystrom-mf: matrix-free operator, GMRES to the relative residual 1e-12
        mf = trim(method) == 'nystrom-mf'
        call system_clock(c0, rate)
        if (r0 > 0) then
            call toroidal_nystrom_build(op, x, nt, np, nfp, st, r0=r0, nradial=nr, nangle=na, &
                order=q, matrix_free=mf)
        else
            call toroidal_nystrom_build(op, x, nt, np, nfp, st, matrix_free=mf)
        end if
        if (st /= TNYS_OK) error stop 'nystrom build'
        ! du/dn = -B_e . n with the outward normal of the operator
        g = -sum(be*op%normal, dim=1)
        call toroidal_nystrom_exterior_neumann(op, g, uu, st)
        if (st /= TNYS_OK) error stop 'nystrom solve'
        call toroidal_nystrom_surface_gradient(op, uu, gs, st)
        call system_clock(c1)
        emax = 0; esq = 0
        do k = 1, nt*np
            bt = gs(:, k) + be(:, k) - dot_product(be(:, k), op%normal(:, k))*op%normal(:, k)
            if (use_mgrid) bt = gs(:, k)
            emax = max(emax, norm2(bt)); esq = esq + sum(bt**2)
        end do
        ! 1-norm condition estimate of 1/2 - K from its LU factors (dense only)
        rcond = -1
        if (.not. mf) then
            anorm = 0
            do k = 1, op%n1
                anorm = max(anorm, sum(abs(op%double(:, k))) - abs(op%double(k, k)) &
                    + abs(0.5_dp - op%double(k, k)))
            end do
            rcond = 1/(anorm*inverse_norm1(op%n1, lu_solve))
        end if
        write (params, '(2i5,a,f5.1,3i4)') nt, np, ' params', op%r0, nr, na, op%q
        field_seconds = 0
        call report(trim(method), trim(params), emax, sqrt(esq/(nt*np)), [-1.0_dp, -1.0_dp], &
            1/rcond, real(c1 - c0, dp)/rate)
    end subroutine
    subroutine lu_solve(trans, v)
        character, intent(in) :: trans
        real(dp), intent(inout) :: v(:)
        integer :: info
        call dgetrs(trans, op%n1, 1, op%factors, op%n1, op%pivots, v, op%n1, info)
    end subroutine
    subroutine run_sources()
        type(sf_map_t) :: map
        real(dp), allocatable :: bnd(:, :, :), th(:), ph(:), bt(:, :), strength(:), xo(:, :), &
            nrm(:, :), bc(:, :)
        real(dp) :: alpha, emax, esq, off(2), bp(3), bf(3), y(3), d(3), cs, sn, rcond, t, anorm
        integer :: nst, nh_, mb, nb, st, i, j, nte, npe, ns, p
        character(64) :: params
        call get_command_argument(7, arg); read (arg, *) alpha
        call get_command_argument(8, arg); read (arg, *) nst
        call get_command_argument(9, arg); read (arg, *) nh_
        mb = maxval(mm); nb = maxval(abs(nn))
        allocate (bnd(4, -nb:nb, 0:mb)); bnd = 0
        do k = 1, nmode
            bnd(1, nn(k), mm(k)) = rc(k); bnd(4, nn(k), mm(k)) = zs(k)
        end do
        call sf_map_init(map, nfp, mb, nb, 2, 3, 0, 0, 0, st)
        if (st /= SF_OK) error stop 'map init'
        call sf_map_set_boundary(map, bnd, nb, st)
        if (st /= SF_OK) error stop 'map boundary'
        call sf_map_initial(map, [sum(rc, mask=mm == 0)], [0.0_dp], st)
        nte = 128; npe = 32
        allocate (th(nte*npe), ph(nte*npe), bt(3, nte*npe))
        do j = 1, npe
            do i = 1, nte
                th(i + (j - 1)*nte) = 2*pi*(i - 1)/nte; ph(i + (j - 1)*nte) = 2*pi*(j - 1)/(npe*nfp)
            end do
        end do
        fil%sign = -1
        call system_clock(c0, rate)
        ! sources-offset: argument 7 is the depth over the minor radius, not alpha
        if (use_mgrid .and. trim(method) == 'sources-offset') then
            call sf_vacuum_init(vac, map, coils, axis, st, nsource=[nst, nh_], depth=alpha)
        else if (use_mgrid) then
            call sf_vacuum_init(vac, map, coils, axis, st, alpha=alpha, nsource=[nst, nh_])
        else if (trim(method) == 'sources-offset') then
            call sf_vacuum_init(vac, map, fil, axis, st, nsource=[nst, nh_], depth=alpha)
        else
            call sf_vacuum_init(vac, map, fil, axis, st, alpha=alpha, nsource=[nst, nh_])
        end if
        if (st /= 0) error stop 'vacuum init'
        ! a current I along +phi has the circulation -mu0 I along theta
        vac%circulation = -mu0*inet
        if (use_mgrid) then
            allocate (xo(3, nte*npe), nrm(3, nte*npe), bc(3, nte*npe))
            call sf_vacuum_field(vac, th, ph, bt, st, xout=xo, normal=nrm)
            if (st /= SF_OK) error stop 'vacuum field'
            call coils%field(xo, bc, st)
            do k = 1, nte*npe
                nrm(:, k) = nrm(:, k)/norm2(nrm(:, k))
                bt(:, k) = bt(:, k) - (bc(:, k) - dot_product(bc(:, k), nrm(:, k))*nrm(:, k))
            end do
        else
            call sf_vacuum_field(vac, th, ph, bt, st)
        end if
        if (st /= SF_OK) error stop 'vacuum field'
        call system_clock(c1)
        t = real(c1 - c0, dp)/rate - field_seconds
        emax = maxval(norm2(bt, dim=1)); esq = sum(bt**2)
        ! the plasma field off S: the axis current and the point sources
        ns = size(vac%ys, 2)
        strength = reshape(matmul(vac%q, transpose(vac%w)), [ns])
        off = -1
        if (size(tg, 2) > 0) off = 0
        fil%sign = 1
        do k = 1, size(tg, 2)
            call coil_set_b_cart(axis_wire, [inet], tg(1:3, k), bp)
            do p = 0, nfp - 1
                cs = cos(2*pi*p/nfp); sn = sin(2*pi*p/nfp)
                do j = 1, ns
                    y = [cs*vac%ys(1, j) - sn*vac%ys(2, j), sn*vac%ys(1, j) + cs*vac%ys(2, j), &
                         vac%ys(3, j)]
                    d = tg(1:3, k) - y
                    bp = bp - strength(j)*d/(4*pi*norm2(d)**3)
                end do
            end do
            call segment_field_of(tg(1:3, k), bf)
            i = merge(1, 2, tg(4, k) < 0.1_dp)
            off(i) = max(off(i), norm2(bp - bf))
        end do
        ! 1-norm condition estimate of the triangular factor R of the
        ! collocation matrix (equal singular values to the matrix)
        ns_r = size(vac%qr, 2)
        anorm = 0
        do j = 1, ns_r
            anorm = max(anorm, sum(abs(vac%qr(1:j, j))))
        end do
        rcond = 1/(anorm*inverse_norm1(ns_r, r_solve))
        write (params, '(a,f6.2,2i5,a,i7,a,es10.3)') merge('alpha nst nh', 'depth nst nh', &
            trim(method) == 'sources'), alpha, nst, nh_, ' nsrc', &
            ns*nfp, ' fitres', vac%fit_residual
        field_seconds = real(c1 - c0, dp)/rate - t
        call report(trim(method), trim(params), emax, sqrt(esq/(nte*npe)), off, 1/rcond, t)
    end subroutine
    subroutine r_solve(trans, v)
        character, intent(in) :: trans
        real(dp), intent(inout) :: v(:)
        call dtrsv('U', trans, 'N', ns_r, vac%qr, size(vac%qr, 1), v, 1)
    end subroutine
    real(dp) function inverse_norm1(n, solve) result(est)
        ! Hager's estimate of the 1-norm of A^-1 from solves with A and A^T
        integer, intent(in) :: n
        interface
            subroutine solve(trans, v)
                import :: dp
                character, intent(in) :: trans
                real(dp), intent(inout) :: v(:)
            end subroutine
        end interface
        real(dp) :: x(n), y(n), z(n)
        integer :: it, j
        x = 1.0_dp/n
        est = 0
        do it = 1, 5
            y = x
            call solve('N', y)
            est = sum(abs(y))
            z = sign(1.0_dp, y)
            call solve('T', z)
            j = maxloc(abs(z), 1)
            if (abs(z(j)) <= dot_product(z, x)) exit
            x = 0; x(j) = 1
        end do
    end function
    subroutine segment_field_of(x, b)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        real(dp) :: xx(3, 1), bb(3, 1)
        integer :: st
        xx(:, 1) = x
        call fil%field(xx, bb, st)
        b = bb(:, 1)
    end subroutine
end program
