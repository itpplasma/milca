!> The steps of the flux tube from the measured spectral radius of its linear terms (gk_nl_measure_rate,
!! gk_plasma_measure_rate), for ions with Boltzmann electrons and for ions and electrons with phi and A:
!! - without gradients every eigenvalue lies left of the imaginary axis. RK4 steps of 2.5 over the rate then lose energy, and
!!   steps of 3.6 over the radius, outside the region of RK4 for every angle, gain it without limit. A radius
!!   too small by 10 % fails the first check, the sum of the bounds of all terms the second;
!! - with ends_step the damping at the ends keeps its rate, so that a state at a given time does not depend on the step,
!!   but for the fourth order of RK4. Without it the rate follows the step.
!! usage: test_gk_tube_rate CBC32_EIK
program test_gk_tube_rate
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_step, gk_nl_measure_rate, &
        gk_nl_noise
    use milca_gk_tube_species, only: gk_plasma_t, gk_state_t, gk_plasma_init, gk_plasma_step, gk_plasma_measure_rate
    implicit none
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    integer :: st
    logical :: bad = .false.
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, 33, 32, g)
    call ions()
    call ions_and_electrons()
    if (bad) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    elemental subroutine settings(s)
        type(gk_nl_t), intent(inout) :: s
        s%nx = 16; s%ny = 10; s%nv = 8; s%nmu = 4; s%y0 = 10; s%nonlinear = .false.; s%par_fourier = .true.
        s%d_perp = 0.05_dp; s%nu_v = 1; s%nu_v_kpar = .true.; s%damp_ends = 0.1_dp
    end subroutine settings

    subroutine ions()
        type(gk_nl_t) :: s
        complex(dp), allocatable :: x(:, :, :, :, :), y(:, :, :, :, :)
        real(dp) :: sum_of_bounds, gain(2)
        integer :: n, k, way
        call settings(s); s%nu = 0.05_dp
        call gk_nl_init(s, g, st)
        if (st /= 0) error stop 'gk_nl_init'
        call gk_nl_measure_rate(s, st)
        if (st /= 1) error stop 'FAIL: damping that depends on the step accepted'
        s%ends_step = 0.03_dp; sum_of_bounds = s%rate_lin
        call gk_nl_measure_rate(s, st)
        if (st /= 0) error stop 'gk_nl_measure_rate'
        call gk_nl_noise(s, x)
        do way = 1, 2
            s%q = x
            do n = 1, merge(400, 100, way == 1)
                call gk_nl_step(s, merge(2.5_dp, 3.6_dp*1.05_dp, way == 1)/s%rate_lin)
            end do
            gain(way) = norm2(abs(s%q))/norm2(abs(x))
        end do
        call report('ions', sum_of_bounds, s%rate_lin, gain)
        do way = 1, 2
            s%ends_step = merge(0.03_dp, 0.0_dp, way == 1)
            do n = 1, 2
                s%q = x
                do k = 1, 200*n
                    call gk_nl_step(s, 0.01_dp/n)
                end do
                if (n == 1) y = s%q
            end do
            gain(way) = norm2(abs(y - s%q))/norm2(abs(y))
        end do
        call compare(gain)
    end subroutine ions

    subroutine ions_and_electrons()
        type(gk_plasma_t) :: p
        type(gk_state_t) :: x(2), y(2), z(2)
        real(dp) :: sum_of_bounds, gain(2)
        integer :: n, way, k
        allocate (p%s(2)); call settings(p%s); p%beta = 0.01_dp
        p%s%nu = [0.01_dp, 0.05_dp]; p%s(2)%charge = -1; p%s(2)%mass = 0.01_dp; p%s%damp_ends = 0.01_dp  ! more exceeds the limit of this small box
        call gk_plasma_init(p, g, st)
        if (st /= 0) error stop 'gk_plasma_init'
        p%s%ends_step = 0.005_dp; sum_of_bounds = maxval(p%s%rate_lin)
        call gk_plasma_measure_rate(p, st)
        if (st /= 0) error stop 'gk_plasma_measure_rate'
        do n = 1, 2
            call gk_nl_noise(p%s(n), x(n)%q)
        end do
        do way = 1, 2
            y = x
            do n = 1, merge(400, 100, way == 1)
                call gk_plasma_step(p, y, merge(2.5_dp, 3.6_dp*1.05_dp, way == 1)/p%s(1)%rate_lin)
            end do
            gain(way) = size_of(y)/size_of(x)
        end do
        call report('ions and electrons', sum_of_bounds, p%s(1)%rate_lin, gain)
        do way = 1, 2
            p%s%ends_step = merge(0.005_dp, 0.0_dp, way == 1)
            y = x; z = x
            do k = 1, 200
                call gk_plasma_step(p, y, 0.0015_dp)
                call gk_plasma_step(p, z, 0.00075_dp); call gk_plasma_step(p, z, 0.00075_dp)
            end do
            do n = 1, 2
                z(n)%q = z(n)%q - y(n)%q
            end do
            gain(way) = size_of(z)/size_of(y)
        end do
        call compare(gain)
    end subroutine ions_and_electrons

    real(dp) function size_of(x)
        type(gk_state_t), intent(in) :: x(:)
        integer :: n
        size_of = norm2([(norm2(abs(x(n)%q)), n=1, size(x))])
    end function size_of

    subroutine report(name, sum_of_bounds, rate, gain)
        character(*), intent(in) :: name
        real(dp), intent(in) :: sum_of_bounds, rate, gain(2)
        print '(2a, f8.1, a, f8.1, a, 2es10.2)', name, ': sum of bounds', sum_of_bounds, '  measured rate', rate, &
            '  state after 400 steps of 2.5 and 100 of 3.6 over its start', gain
        if (.not. (gain(1) < 1 .and. gain(2) > 1e10_dp)) bad = .true.
    end subroutine report

    subroutine compare(change)
        real(dp), intent(in) :: change(2)
        print '(a, 2es10.2)', '  change with half the step, with and without ends_step', change
        if (.not. (change(1) < 1e-3_dp .and. change(2) > 10*change(1))) bad = .true.
    end subroutine compare
end program test_gk_tube_rate
