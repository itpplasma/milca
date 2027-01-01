program test_edge_divertor_gs
    ! Alternative divertors on free-boundary Grad-Shafranov equilibria
    ! (docs/edge-divertor.md, Free-boundary equilibria), from gs_free mesh
    ! files whose flux is measured from the separatrix:
    !   xdivertor XD dpsin    second null near (1.74, -1.30) m in the
    !                         scrape-off layer below psi_n = 1 + 5 dpsin,
    !                         B_p ~ s towards it
    !   superx SX             separatrix through the leg points, a line just
    !                         outside it runs along the leg, R_x/R_t
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_grad_shafranov, only: gs_state_t
    use milca_edge_gs_field, only: gs_mesh_read, gs_mesh_sample, gs_mesh_grid_field, &
        geqdsk_grid_field
    use milca_edge_grid_field, only: edge_grid_field_t
    use milca_edge_field, only: FIELD_OK
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_jet, SOLOVEV_SN, SOLOVEV_OK
    implicit none
    real(dp), parameter :: f_vac = 1.65_dp*2.5_dp
    real(dp), parameter :: xs_sn(2) = [1.458_dp, -0.987_dp]
    character(len=512) :: check, a1, a2
    integer :: failures = 0
    ! field and orientation of the poloidal line tracer
    type(edge_grid_field_t) :: g
    real(dp) :: sg = 1

    call get_command_argument(1, check)
    call get_command_argument(2, a1)
    call get_command_argument(3, a2)
    select case (trim(check))
    case ('xdivertor')
        call xdivertor_check()
    case ('superx')
        call superx_check()
    case ('geqdsk')
        call geqdsk_check()
    case default
        error stop 'usage: test_edge_divertor_gs xdivertor XD dpsin | superx SX | geqdsk'
    end select
    if (failures > 0) error stop 1

contains

    ! Solov'ev flux with constant F through a G-EQDSK file. Cubic splines leave h^3 in B.
    subroutine geqdsk_check()
        type(edge_solovev_t) :: sv
        real(dp), parameter :: pi = acos(-1.0_dp)
        character(*), parameter :: path = 'edge_divertor_check.eqdsk'
        real(dp), allocatable :: psi(:, :)
        real(dp) :: jet(6), axis(2), b(3), exact(3), x(3), error(2)
        integer :: c, i, k, nr, nz, u, st, turn
        sv%psi0 = 5
        call solovev_fit(sv, SOLOVEV_SN, 0.32_dp, 1.7_dp, 0.33_dp, [0.88_dp, -0.6_dp], &
            [0.88_dp, 0.6_dp], 0.0_dp, st)
        call require(st == SOLOVEV_OK, 'Solovev fit')
        do c = 1, 2
            turn = 3 - 2*c
            nr = 32*c + 1; nz = 64*c + 1
            allocate (psi(nr, nz))
            do k = 1, nz
                do i = 1, nr
                    x = [1 + 1.2_dp*i/nr, 0.0_dp, -1.4_dp + 2.6_dp*(k - 1)/(nz - 1)]
                    call solovev_jet(sv, x([1, 3])/sv%r0, jet)
                    psi(i, k) = turn*2*pi*sv%psi0*jet(1)
                end do
            end do
            open (newunit=u, file=path, status='replace', action='write')
            write (u, '(a48,3i4)') 'test', 0, nr, nz
            write (u, '(5es16.9)') 1.2_dp*(nr - 1)/nr, 2.6_dp, sv%r0, 1 + 1.2_dp/nr, -0.1_dp
            ! The second file states the same plasma with the opposite sign of the flux.
            write (u, '(5es16.9)') sv%axis, turn*2*pi*sv%psi0*sv%psi_axis, 0.0_dp, sv%b0, &
                sign(1.0e6_dp, sv%psi0*sv%psi_axis), spread(0.0_dp, 1, 9)
            write (u, '(5es16.9)') spread(0.0_dp, 1, nr)
            write (u, '(5es16.9)') spread(0.0_dp, 1, nr)
            write (u, '(5es16.9)') spread(0.0_dp, 1, nr)
            write (u, '(5es16.9)') spread(0.0_dp, 1, nr)
            write (u, '(5es16.9)') psi
            close (u)
            deallocate (psi)
            call geqdsk_grid_field(path, .true., sv%r0*sv%b0, g, axis, st)
            call require(st == 0, 'G-EQDSK file')
            call require(maxval(abs(axis - sv%axis)) < 1e-8_dp, 'axis of the file')
            error(c) = 0
            do i = 1, 200
                x = [1.1_dp + i*0.005_dp, 0.0_dp, -1.3_dp + 2.3_dp*modulo(i*0.618_dp, 1.0_dp)]
                call g%eval(x, b, st)
                call sv%eval(x, exact, st)
                error(c) = max(error(c), norm2(b - exact)/norm2(exact))
            end do
        end do
        open (newunit=u, file=path, status='old')
        close (u, status='delete')
        print '(a, 2es10.2)', 'field of a G-EQDSK file, two grids', error
        call require(error(2) < 1e-4_dp .and. error(1)/error(2) > 6, 'field of the file')
    end subroutine geqdsk_check

    subroutine load(path, gs)
        character(*), intent(in) :: path
        type(gs_state_t), intent(out) :: gs
        integer :: st
        call gs_mesh_read(trim(path), gs, st)
        if (st /= 0) error stop 'cannot read '//trim(path)
    end subroutine load

    !> (psi, B_R, B_Z, B_phi) at the points p(2, n).
    function sample(gs, p) result(v)
        type(gs_state_t), intent(in) :: gs
        real(dp), intent(in) :: p(:, :)
        real(dp) :: v(4, size(p, 2))
        integer :: st
        call gs_mesh_sample(gs, p, f_vac, v, st)
        if (st /= 0) error stop 'sample point outside the mesh'
    end function sample

    !> Point of smallest B_p: 41 x 41 grids within h of p, then within
    !> 2 h/20 and 2 h/400 of the previous best point.
    function null_near(gs, p, h) result(x)
        type(gs_state_t), intent(in) :: gs
        real(dp), intent(in) :: p(2), h
        real(dp) :: x(2), w
        real(dp) :: q(2, 41*41), v(4, 41*41)
        integer :: i, j, k, level
        x = p
        w = h
        do level = 1, 3
            do j = -20, 20
                do i = -20, 20
                    q(:, i + 21 + 41*(j + 20)) = x + w/20*[i, j]
                end do
            end do
            v = sample(gs, q)
            k = minloc(hypot(v(2, :), v(3, :)), 1)
            x = q(:, k)
            w = w/10
        end do
    end function null_near


    !> Flux on the magnetic axis (largest psi near the plasma centre).
    real(dp) function psi_axis(gs) result(pa)
        type(gs_state_t), intent(in) :: gs
        real(dp) :: q(2, 41*41), v(4, 41*41)
        integer :: i, j
        do j = 1, 41
            do i = 1, 41
                q(:, i + 41*(j - 1)) = [1.55_dp, -0.15_dp] + 0.01_dp*[i, j]
            end do
        end do
        v = sample(gs, q)
        pa = maxval(v(1, :))
    end function psi_axis



    subroutine xdivertor_check()
        type(gs_state_t) :: xd
        real(dp) :: p2(2), u(2), dpsin, v(4, 1), b(3), psin
        integer :: k
        call load(a1, xd)
        read (a2, *) dpsin
        p2 = null_near(xd, [1.74_dp, -1.30_dp], 0.03_dp)
        v = sample(xd, reshape(p2, [2, 1]))
        psin = 1 - v(1, 1)/psi_axis(xd)
        print '(a,2f8.4,a,f9.5,a,f9.5)', 'second null at', p2, ' m, psi_n =', psin, &
            ', requested', 1 + dpsin
        call require(norm2(p2 - [1.74_dp, -1.30_dp]) < 0.02_dp, 'second null position')
        call require(psin > 1 .and. psin - 1 < 5*dpsin, 'second null in the scrape-off layer')
        u = (xs_sn - p2)/norm2(xs_sn - p2)
        do k = 1, 3
            v = sample(xd, reshape(p2 + 0.01_dp*2**(k - 1)*u, [2, 1]))
            b(k) = hypot(v(2, 1), v(3, 1))
        end do
        print '(a,2f7.3)', 'B_p(2s)/B_p(s) at s = 1, 2 cm towards the primary X-point:', &
            b(2)/b(1), b(3)/b(2)
        call require(abs(b(2)/b(1) - 2) < 0.25_dp, 'B_p ~ s at the second null')
    end subroutine xdivertor_check

    subroutine superx_check()
        type(gs_state_t) :: sx
        real(dp), parameter :: legs(2, 2) = reshape([1.80_dp, -1.22_dp, 2.15_dp, -1.32_dp], &
            [2, 2]), zt = -1.40_dp
        real(dp) :: v(4, 2), pa, lo, hi, mid, dmin(2), y(2), bb(3), h, w(4, 1), xp(2)
        integer :: k, st, it
        call load(a1, sx)
        pa = psi_axis(sx)
        v = sample(sx, legs)
        do k = 1, 2
            print '(a,2f6.2,a,es10.2)', 'leg point', legs(:, k), ' m: psi_n - 1 =', -v(1, k)/pa
        end do
        call require(all(abs(v(1, :)/pa) < 0.02_dp), 'leg points on the separatrix')
        ! outer-midplane point at psi_n = 1 + 1e-3, then down along B_p
        lo = 1.9_dp
        hi = 2.4_dp
        do it = 1, 60
            mid = (lo + hi)/2
            w = sample(sx, reshape([mid, 0.0_dp], [2, 1]))
            if (1 - w(1, 1)/pa < 1 + 1e-3_dp) then
                lo = mid
            else
                hi = mid
            end if
        end do
        call gs_mesh_grid_field(sx, [0.97_dp, 2.55_dp, -1.6_dp, 1.2_dp], 317, 561, f_vac, g, st)
        if (st /= 0) error stop 'field grid'
        y = [mid, 0.0_dp]
        call g%eval([y(1), 0.0_dp, y(2)], bb, st)
        sg = -sign(1.0_dp, bb(3))
        h = 1e-3_dp
        dmin = huge(1.0_dp)
        do it = 1, 100000
            y = y + h*dir(y)
            dmin = min(dmin, norm2(legs - spread(y, 2, 2), dim=1))
            if (y(2) < zt) exit
        end do
        print '(a,2f7.2,a)', 'line at psi_n = 1 + 1e-3 passes the leg points at', 1e3*dmin, ' mm'
        call require(all(dmin < 0.005_dp), 'leg connected to the X-point')
        xp = null_near(sx, xs_sn, 0.02_dp)
        print '(a,f6.3,a,f6.3,a,f6.3)', 'strike point at Z = -1.40 m: R_t =', y(1), ' m, R_x =', &
            xp(1), ' m, R_x/R_t =', xp(1)/y(1)
        call require(y(1) > legs(1, 2), 'leg reaches beyond the last leg point')
    end subroutine superx_check

    !> Unit poloidal direction sg (B_R, B_Z)/B_p of the field g at (R, Z).
    function dir(q) result(d)
        real(dp), intent(in) :: q(2)
        real(dp) :: d(2), b(3)
        integer :: s
        call g%eval([q(1), 0.0_dp, q(2)], b, s)
        if (s /= FIELD_OK) error stop 'line left the field grid'
        d = sg*[b(1), b(3)]/hypot(b(1), b(3))
    end function dir

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAIL: '//what
            failures = failures + 1
        end if
    end subroutine require
end program test_edge_divertor_gs
