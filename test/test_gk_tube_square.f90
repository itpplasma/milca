!> v^2 in the curvature drift of the flux tube with v2_hermite (milca_gk_tube_nonlinear) against the ladder of the Hermite
!! functions psi_m(v) = He_m(v) exp(-v^2/4)/(m! (2 pi)^(1/2))^(1/2), cut behind m = nv - 1 as the moments of GX:
!!   v^2 psi_m = ((m + 1)(m + 2))^(1/2) psi_(m+2) + (2 m + 1) psi_m + (m (m - 1))^(1/2) psi_(m-2).
!! The square at the nodes has the same elements but the last, nv - 1 in place of 2 nv - 1. The functions have a complex
!! factor, because the real and the imaginary part take separate lines of the operator.
!! usage: test_gk_tube_square CBC24_EIK
program test_gk_tube_square
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_rhs
    implicit none
    integer, parameter :: nv = 8
    complex(dp), parameter :: factor = (1, 2)
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    character(512) :: path
    complex(dp), allocatable :: d(:, :, :, :, :), still(:, :, :, :, :)
    real(dp) :: psi(nv, -2:nv + 1), expected(nv), diagonal, wrong
    real(dp), allocatable :: cvd(:, :, :)
    integer :: status, m, k, i, j, b
    logical :: as_gx
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, status)
    if (status /= 0) error stop 'gk_eik_read'
    call gk_nl_segment(e, 1, size(e%theta) - 1, g)
    do b = 1, 2
        as_gx = b == 2
        s = gk_nl_t(nx=10, ny=8, nv=nv, nmu=3, y0=10, x0=12, periodic=.true., par_fourier=.true., nonlinear=.false., v2_hermite=as_gx)
        call gk_nl_init(s, g, status)
        if (status /= 0) error stop 'gk_nl_init'
        allocate (d, still, mold=s%q)
        psi = 0
        psi(:, 0) = exp(-s%v**2/4); psi(:, 1) = s%v*psi(:, 0)
        do m = 1, nv - 2
            psi(:, m + 1) = (s%v*psi(:, m) - sqrt(real(m, dp))*psi(:, m - 1))/sqrt(m + 1.0_dp)
        end do
        cvd = s%cvd
        ! These functions have no density, so that phi = 0 and h = q
        do m = 3, nv - 1
            s%q = spread(spread(spread(spread(factor*psi(:, m), 2, s%nmu), 3, s%nz), 4, s%nkx), 5, s%nky)
            call gk_nl_rhs(s, s%q, d)
            s%cvd = 0
            call gk_nl_rhs(s, s%q, still)
            s%cvd = cvd
            diagonal = merge(2*m + 1, nv - 1, as_gx .or. m < nv - 1)
            expected = sqrt((m + 1.0_dp)*(m + 2))*merge(psi(:, min(m + 2, nv - 1)), 0.0_dp, m + 2 < nv) + diagonal*psi(:, m) &
                + sqrt(m*(m - 1.0_dp))*psi(:, m - 2)
            wrong = 0
            do j = 1, s%nky
                do i = 1, s%nkx
                    if (i == 1 .and. j == 1) cycle
                    do k = 1, s%nz
                        wrong = max(wrong, maxval(abs(d(:, 2, k, i, j) - still(:, 2, k, i, j) + (0, 1)*factor*cvd(k, i, j)*expected)))
                    end do
                end do
            end do
            wrong = wrong/(maxval(abs(cvd))*maxval(abs(expected)))
            print '(a, l2, a, i2, a, es9.1)', 'as GX', as_gx, '  m', m, '  largest difference from the ladder', wrong
            if (.not. wrong < 1e-12_dp) error stop 'FAIL'
        end do
        deallocate (d, still)
    end do
    print '(a)', 'All tests passed!'
end program test_gk_tube_square
