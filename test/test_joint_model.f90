program test_joint_model
    !! Joint model of several plasmas against the exact solution of each plasma, its differences under pushes, and
    !! the mean of simulated measurements
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortinfer_gaussian, only: gaussian_logpdf
    use milca_joint_model
    use milca_plasma_response
    implicit none
    integer, parameter :: n = 3
    type(joint_model_t) :: model, near, world
    type(joint_prior_t) :: prior
    type(fortnum_status_t) :: status
    type(rng_t) :: generator
    real(dp) :: x(unknowns), change(changes), exact(responses, n), up(responses), down(responses), within(EDGE)
    real(dp) :: mean(measured, n), row(measured, 9, n), rv(9, n), group(measured, 9, n), gv(9), variance(measured, n), &
        sum_(measured, n), square(measured, n), by(n), best(n), worst
    real(dp), parameter :: h = 0.05_dp
    integer, parameter :: draws = 4000
    real(dp), allocatable :: cloud(:, :)
    real(dp) :: y(unknowns)
    real(dp) :: solved(measured, n), covariance(CENTRE_I, CENTRE_I)
    integer :: k, i, j
    logical :: good, failed = .false.

    x = joint_unknowns(prior, spread(0.5_dp, 1, unknowns))
    call check('median of a normal prior', abs(x(BARRIER)), 1e-14_dp)
    call check('median of a spread', abs(x(ROW_FLUX) - 0.3_dp*0.674489750196082_dp), 1e-12_dp)

    allocate (model%row(n))
    model%row(1)%plasma = plasma_tokamak(1e6_dp, 2.5_dp, 7e19_dp, 8e6_dp, 1.65_dp, 1.7_dp, 0.3_dp, 2.0_dp, 40)
    model%row(2)%plasma = plasma_tokamak(0.2e6_dp, 1.3_dp, 3e19_dp, 1e6_dp, 1.3_dp, 1.3_dp, 0.25_dp, 2.0_dp, 40)
    model%row(3)%plasma = plasma_tokamak(0.7e6_dp, 0.45_dp, 4e19_dp, 3e6_dp, 0.85_dp, 1.7_dp, 0.65_dp, 2.0_dp, 40)
    model%row%device = [character(32) :: 'A', 'B', 'C']; model%row(3)%class = SPHERICAL
    do k = 1, n
        model%row(k)%error(ENERGY:CENTRE_I) = 0.1_dp
    end do
    call model%groups()
    within = [0.6_dp, 0.6_dp, 0.6_dp, 0.15_dp, 0.15_dp, 0.15_dp, 0.3_dp, 0.2_dp, 0.3_dp]
    call model%learn(prior%centre, within, 700, 5_int64, status)
    call check('surfaces', real(abs(status%code - FORTNUM_OK), dp), 0.5_dp)
    call check('error of the surfaces', maxval(model%rms(:measured, :)), 0.03_dp)
    x([LEVEL, ELECTRONS, RESIDUAL, LIMIT_I, EXPONENT_Q, BARRIER]) = [0.3_dp, -0.3_dp, 0.2_dp, -0.1_dp, 0.2_dp, 0.1_dp]
    x([EXPONENT_SIZE, EXPONENT_BETA, EXPONENT_COLLISIONS]) = [-0.1_dp, 0.2_dp, 0.1_dp]
    x([BARRIER_Q, BARRIER_DENSITY, BARRIER_BETA]) = [1.1_dp, 0.3_dp, 0.45_dp]
    x([TRANSFER, CLASS_1, CLASS_1 + 1, BARRIER_SPHERICAL]) = [0.3_dp, 0.5_dp, -1.0_dp, -0.3_dp]
    call model%rows(x, mean, row, rv, group, gv, variance, good, full=.true.)
    call check('solved', merge(0.0_dp, 1.0_dp, good), 0.5_dp)
    do k = 1, n
        change = model%shift(x, model%row(k)%class, .false.)
        call check('class of the device', abs(change(EDGE) - merge(-0.2_dp, 0.1_dp, k == 3)) + abs(change(STRENGTH_I) &
            - 0.3_dp - 0.3_dp*merge(-1.0_dp, 0.5_dp, k == 3)), 1e-14_dp)
        call plasma_response(model%row(k)%plasma, change, model%law(x), exact(:, k), good, top=model%barrier_law(x))
        ! Feedback on the turbulence enlarges the error of a surface by less than 2, and 4 standard errors
        call check('expected logarithms', maxval(abs(exact(:measured, k) - mean(:, k))/model%rms(:measured, k)), 8.0_dp)
        call check('their size against the errors', maxval(model%rms(:measured, k))/0.3_dp, 0.1_dp)
        do j = 1, 2
            ! More turbulence, or a higher barrier
            do i = -1, 1, 2
                change = model%shift(x, model%row(k)%class, .false.)
                if (j == 1) change(:STRENGTH_RESIDUAL) = change(:STRENGTH_RESIDUAL) + i*h
                if (j == 2) change(EDGE) = change(EDGE) + i*h
                if (i < 0) call plasma_response(model%row(k)%plasma, change, model%law(x), down, good, &
                    top=model%barrier_law(x))
                if (i > 0) call plasma_response(model%row(k)%plasma, change, model%law(x), up, good, &
                    top=model%barrier_law(x))
            end do
            worst = maxval(abs((up(:measured) - down(:measured))/(2*h) - group(:, j, k)))
            call check('effect of a deviation of the device', worst, 0.06_dp)
            call check('not zero', 0.02_dp/maxval(abs(group(:, j, k))), 0.5_dp)
        end do
    end do

    ! Surfaces around another point hold there, with the same reference of the size law
    near = model
    call near%learn(x, 0.3_dp*within, 300, 6_int64, status)
    call near%rows(x, mean, row, rv, group, gv, variance, good, full=.true.)
    call check('surfaces around a point', maxval(abs(exact(:measured, :) - mean)), 2e-3_dp)
    call check('their reference', maxval(abs(near%reference - model%reference)), 1e-14_dp)
    call model%rows(x, mean, row, rv, group, gv, variance, good, full=.true.)

    ! Surfaces that cover draws, whose strengths of the turbulence are correlated, hold at draws far from their mean
    allocate (cloud(unknowns, 200))
    call rng_seed(generator, 3_int64, status)
    do k = 1, size(cloud, 2)
        cloud(:, k) = x
        call rng_normal(generator, worst); cloud([LEVEL, EXPONENT_Q], k) = x([LEVEL, EXPONENT_Q]) + [0.5_dp, -0.3_dp]*worst
        call rng_normal(generator, worst); cloud(LIMIT_I, k) = x(LIMIT_I) + 0.03_dp*worst
    end do
    call near%learn(x, within, 500, 7_int64, status, draws=cloud)
    y = x; y([LEVEL, EXPONENT_Q]) = x([LEVEL, EXPONENT_Q]) + 2*[0.5_dp, -0.3_dp]
    call near%rows(y, mean, row, rv, group, gv, variance, good, full=.true.)
    do k = 1, n
        change = near%shift(y, near%row(k)%class, .false.)
        call plasma_response(near%row(k)%plasma, change, near%law(y), up, good, top=near%barrier_law(y))
        call check('surfaces along draws', maxval(abs(up(:measured) - mean(:, k))), 0.03_dp)
    end do
    call model%rows(x, mean, row, rv, group, gv, variance, good, full=.true.)

    ! The density is highest, on average, where the measurements come from
    call rng_seed(generator, 11_int64, status)
    sum_ = 0; square = 0
    do k = 1, draws
        world = model
        call world%simulate(x, generator, good)
        do i = 1, n
            sum_(:, i) = sum_(:, i) + (world%row(i)%y - mean(:, i))/draws
            square(:, i) = square(:, i) + (world%row(i)%y - mean(:, i))**2/draws
        end do
    end do
    do i = 1, n
        do j = 1, CENTRE_I
            worst = sum(group(j, :, i)**2*gv) + sum(row(j, :, i)**2*rv(:, i)) + variance(j, i)
            call check('simulated: mean/error', abs(sum_(j, i))/sqrt(worst/draws), 4.0_dp)
            call check('simulated: variance/error', abs(square(j, i)/worst - 1)/sqrt(2.0_dp/draws), 4.0_dp)
        end do
    end do
    call world%density(x, best, good)
    ! The exact numbers replace the surfaces and their error, against the normal distribution of the first device
    call world%solve(x, solved, good)
    ! The correction of the feedback is of second order in the error of the surfaces
    call check('exact numbers', maxval(abs(solved - exact(:measured, :))), maxval(model%rms(:measured, :))**2)
    call world%density(x, by, good, exact=solved)
    do i = 1, CENTRE_I
        do j = 1, CENTRE_I
            covariance(i, j) = sum(group(i, :, 1)*gv*group(j, :, 1)) + sum(row(i, :, 1)*rv(:, 1)*row(j, :, 1))
        end do
        covariance(i, i) = covariance(i, i) + 0.1_dp**2*merge(1.0_dp, exp(2*x(ERROR_SCALE)), i == ENERGY)
    end do
    call gaussian_logpdf(world%row(1)%y(:CENTRE_I), solved(:CENTRE_I, 1), covariance, worst, status)
    call check('density with exact numbers', abs(by(1) - worst), 1e-9_dp)
    call check('which differs from the surfaces', 1e-3_dp/abs(best(1) - worst), 1.0_dp)
    world%row(2)%counts = .false.
    call world%density(x, by, good)
    call check('a device that does not count', abs(by(2)) + abs(by(1) - best(1)) + abs(by(3) - best(3)), 1e-12_dp)
    if (failed) error stop 1
contains
    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a42, 2es10.2)', name, error, limit
        failed = failed .or. .not. error < limit
    end subroutine check
end program test_joint_model
