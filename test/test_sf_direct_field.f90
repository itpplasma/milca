program test_sf_direct_field
    ! The directly evaluated external field (sf_direct_field_t): the field of
    ! one source by hand, its gradient and second derivatives against central
    ! differences, and div B = 0, curl B = 0 off the sources and the wire;
    ! the same with a square coil added (Biot-Savart).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_direct_field_t, sf_direct_field_read
    use milca_coils_3d, only: coil_set_from_polylines
    implicit none
    type(sf_direct_field_t) :: f
    real(dp) :: x(3, 1), xp(3, 1), xm(3, 1), b(3, 1), j(3, 3, 1), h(3, 3, 3, 1)
    real(dp) :: bp(3, 1), bm(3, 1), jp(3, 3, 1), jm(3, 3, 1), fd(3), fdj(3, 3), eps
    integer :: st, i, u
    logical :: ok
    ok = .true.
    open (newunit=u, file='test_sf_direct_field.txt', status='replace')
    write (u, '(a)') '3 0.7'
    write (u, '(a)') '1.6 0.1 0.2 0.3'
    write (u, '(a)') '0.4 -1.3 -0.3 -0.5'
    write (u, '(a)') '-1.2 0.5 0.6 0.2'
    close (u)
    call sf_direct_field_read(f, 'test_sf_direct_field.txt', st)
    open (newunit=u, file='test_sf_direct_field.txt', status='old')
    close (u, status='delete')
    call check(st == 0 .and. size(f%q) == 3 .and. f%wire == 0.7_dp, 'read')
    x(:, 1) = [1.1_dp, 0.3_dp, -0.1_dp]
    ! one source alone: b = q r/|r|^3
    block
        type(sf_direct_field_t) :: one
        real(dp) :: r(3)
        one%y = f%y(:, 1:1); one%q = f%q(1:1)
        call one%field(x, b, st)
        r = x(:, 1) - one%y(:, 1)
        call check(maxval(abs(b(:, 1) - one%q(1)*r/norm2(r)**3)) < 1e-14_dp, 'source field')
    end block
    call derivative_checks('sources and wire')
    ! a square coil of 0.8 A through the sources and the wire
    block
        real(dp) :: pts(3, 5)
        pts = reshape([1.5_dp, -0.5_dp, -0.4_dp, 1.5_dp, 0.5_dp, -0.4_dp, 1.5_dp, 0.5_dp, 0.4_dp, &
            1.5_dp, -0.5_dp, 0.4_dp, 1.5_dp, -0.5_dp, -0.4_dp], [3, 5])
        call coil_set_from_polylines(f%coils, [5], pts, status=st)
        call check(st == 0, 'coil')
        f%weight = [0.8_dp]
    end block
    call derivative_checks('with a coil')
    if (.not. ok) error stop 1
    print '(a)', 'direct external field: PASS'
contains
    subroutine derivative_checks(label)
        character(*), intent(in) :: label
        call f%field_jacobian(x, b, j, st, h)
        call check(st == 0, 'status '//label)
        eps = 1e-5_dp
        do i = 1, 3
            xp = x; xm = x
            xp(i, 1) = xp(i, 1) + eps; xm(i, 1) = xm(i, 1) - eps
            call f%field_jacobian(xp, bp, jp, st)
            call f%field_jacobian(xm, bm, jm, st)
            fd = (bp(:, 1) - bm(:, 1))/(2*eps)
            fdj = (jp(:, :, 1) - jm(:, :, 1))/(2*eps)
            call check(maxval(abs(fd - j(:, i, 1))) < 1e-8_dp*maxval(abs(j)), 'gradient '//label)
            call check(maxval(abs(fdj - h(:, :, i, 1))) < 1e-8_dp*maxval(abs(h)), 'second derivatives '//label)
        end do
        call check(abs(j(1, 1, 1) + j(2, 2, 1) + j(3, 3, 1)) < 1e-12_dp*maxval(abs(j)), 'div B '//label)
        call check(maxval(abs(j(:, :, 1) - transpose(j(:, :, 1)))) < 1e-12_dp*maxval(abs(j)), 'curl B '//label)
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
