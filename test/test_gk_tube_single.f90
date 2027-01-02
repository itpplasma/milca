!> Steps of the flux tube in single precision on the processor (milca_gk_tube_single) against double precision: the
!! right-hand side and ten RK4 steps at a state where the bracket is as large as the linear terms, for linked chains with
!! all dissipation and for a periodic tube with upwind differences. A setting or an array that is not handed over fails.
program test_gk_tube_single
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_rhs, gk_nl_step, gk_nl_dt, &
        gk_nl_random_state
    use milca_gk_tube_single, only: gk_nl_single_t, gk_nl_single_init, gk_nl_single_rk4, gk_nl_single_dt, gk_nl_single_rhs
    implicit none
    character(512) :: path
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    type(gk_nl_t) :: s
    integer :: status, kind_of_box
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, status)
    if (status /= 0) error stop 'gk_eik_read'
    call gk_nl_segment(e, 1, size(e%theta) - 1, g)
    do kind_of_box = 1, 2
        call compare(kind_of_box == 2)
    end do
    s = gk_nl_t(nx=16, ny=10, nv=8, nmu=4, y0=10, jtwist=5, nu=0.05_dp, rkc_stages=3)
    call gk_nl_init(s, g, status)
    if (status /= 0) error stop 'gk_nl_init'
    block
        type(gk_nl_single_t) :: f
        call gk_nl_single_init(f, s, status)
    end block
    if (status /= 1) error stop 'FAIL: split collisions accepted'
    print '(a)', 'All tests passed!'
contains
    subroutine compare(periodic)
        logical, intent(in) :: periodic
        type(gk_nl_single_t) :: f
        complex(dp), allocatable :: d(:, :, :, :, :), linear(:, :, :, :, :)
        real(dp) :: dt, rhs, steps, share
        integer :: n
        s = gk_nl_t(nx=16, ny=10, nv=8, nmu=6, y0=10, x0=12, jtwist=5, fprim=0.8_dp, tprim=2.49_dp, tau_ie=1.3_dp, d_perp=0.05_dp, &
            nu_v=1, nu_mu=0.3_dp, nu=0.05_dp, periodic=periodic, v2_hermite=.not. periodic, par_fourier=.not. periodic, nu_v_kpar=.not. periodic, &
            damp_ends=merge(0.0_dp, 0.1_dp, periodic), ends_step=0.03_dp)
        call gk_nl_init(s, g, status)
        if (status /= 0) error stop 'gk_nl_init'
        call gk_nl_random_state(s, 3.0_dp, 1)
        s%dt_step = s%ends_step
        call gk_nl_single_init(f, s, status)
        if (status /= 0) error stop 'gk_nl_single_init'
        f%dt_step = f%ends_step
        allocate (d, linear, mold=s%q)
        s%nonlinear = .false.; call gk_nl_rhs(s, s%q, linear); s%nonlinear = .true.
        call gk_nl_rhs(s, s%q, d)
        share = distance(linear, d)
        call gk_nl_single_rhs(f, f%q, f%rate)
        rhs = distance(cmplx(f%rate, kind=dp), d)
        dt = gk_nl_dt(s)
        if (abs(gk_nl_single_dt(f)/dt - 1) > 1e-5_dp) error stop 'FAIL: step'
        do n = 1, 10
            call gk_nl_step(s, dt)
            call gk_nl_single_rk4(f, real(dt, kind(f%t)))
        end do
        steps = distance(cmplx(f%q, kind=dp), s%q)
        print '(a, l2, 3(a, es9.1))', 'periodic', periodic, '  bracket', share, '  right-hand side', rhs, '  ten steps', steps
        if (share < 0.1_dp) error stop 'FAIL: the bracket is too small to be tested'
        ! Sums of about 100 terms of both signs in an arithmetic of 6e-8
        if (.not. max(rhs, steps) < 3e-6_dp) error stop 'FAIL: single against double precision'
        if (rhs < 1e-9_dp) error stop 'FAIL: the steps are not in single precision'
    end subroutine compare

    real(dp) function distance(a, b)
        complex(dp), intent(in) :: a(:, :, :, :, :), b(:, :, :, :, :)
        distance = norm2([norm2(a%re - b%re), norm2(a%im - b%im)])/norm2([norm2(b%re), norm2(b%im)])
    end function distance
end program test_gk_tube_single
