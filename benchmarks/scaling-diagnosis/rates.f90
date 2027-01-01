program rates
    !! Rate of false alarms and of found differences on synthetic devices.
    !! Usage: rates CASES SEED [TABLE]. TABLE: device number and logarithms of the inputs, one row per line, from
    !! thin.py. Without it the inputs are synthetic as well.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_split, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_scaling_diagnosis
    implicit none
    type(rng_t) :: root
    type(fortnum_status_t) :: status
    character(256) :: text
    real(dp), allocatable :: x(:, :)
    integer, allocatable :: at(:)
    integer :: cases, seed, p, k

    call get_command_argument(1, text); read (text, *) cases
    call get_command_argument(2, text); read (text, *) seed
    call rng_seed(root, int(seed, int64), status)
    print '(a)', '| devices | inputs | rows per device | scatter of exponents | trend, no difference | difference 0.3 found | ' &
        //'0.6 | 1.2 | far | one input | combination | lonely, stated | any of the four |', repeat('|---', 13)//'|'
    if (command_argument_count() > 2) then
        call get_command_argument(3, text); call read_rows(trim(text))
        do k = 0, 1
            call study(maxval(at), size(x, 2), 0, 0.3_dp*k)
        end do
        call good_cases()
    else
        do k = 1, 2
            do p = 1, 5, 2
                call study(merge(8, 16, k == 1), p, 8, 0.0_dp)
                call study(merge(8, 16, k == 1), p, 8, 0.3_dp)
                call study(merge(8, 16, k == 1), p, 64, 0.3_dp)
            end do
        end do
    end if

contains

    subroutine read_rows(file)
        character(*), intent(in) :: file
        integer :: io, n, st, rows, columns
        open (newunit=io, file=file, status='old', action='read')
        read (io, *) rows, columns
        allocate (x(rows, columns), at(rows))
        do n = 1, rows
            read (io, *, iostat=st) at(n), x(n, :)
            if (st /= 0) error stop 'table'
        end do
        close (io)
    end subroutine read_rows

    subroutine good_cases()
        ! The mean plasma of each device of the table against the others
        type(distance_t) :: d
        real(dp), allocatable :: mean(:, :)
        logical :: far(4)
        integer :: g, warned(4)
        call device_means(x, at, mean); warned = 0
        print '(/, a, /, a)', '| device of the table | probability of a larger distance | smallest of one input | ' &
            //'of a combination | rank of the nearest row |', '|---|---|---|---|---|'
        do g = 1, size(mean, 1)
            call find_distance(x(pack([(k, k=1, size(at))], at /= g), :), pack(merge(at - 1, at, at > g), at /= g), &
                mean(g, :), d)
            print '(a, i0, 4(a, f6.4), a)', '| ', g, ' | ', d%tail, ' | ', minval(d%alone_tail), ' | ', minval(d%given_tail), &
                ' | ', d%nearest_tail, ' |'
            far = [d%tail < FALSE_ALARM, minval(d%alone_tail) < FALSE_ALARM/size(x, 2), &
                minval(d%given_tail) < FALSE_ALARM/size(x, 2), d%nearest_tail < 1.5_dp/size(mean, 1)]
            where (far) warned = warned + 1
        end do
        print '(a, 4(i0, a))', '| warnings | ', (warned(k), ' | ', k=1, 4)
    end subroutine good_cases

    subroutine study(devices, p, rows, slopes)
        integer, intent(in) :: devices, p, rows
        real(dp), intent(in) :: slopes
        real(dp), parameter :: true_difference(4) = [0.0_dp, 0.3_dp, 0.6_dp, 1.2_dp]
        integer :: warned(4), distant(5), k, trends_done
        warned = 0; distant = 0; trends_done = 0
        !$omp parallel do schedule(dynamic) reduction(+:warned, distant, trends_done)
        do k = 1, cases
            call one(k, devices, p, rows, slopes, true_difference, warned, distant, trends_done)
        end do
        print '(a, i0, a, i0, a, i0, a, f4.1, 4(a, f6.4), 4(a, f6.4), 2(a, f6.4), a)', '| ', devices, ' | ', p, ' | ', &
            rows, ' | ', slopes, (' | ', real(warned(k), dp)/trends_done, k=1, 4), &
            (' | ', real(distant(k), dp)/cases, k=1, 4), ', ', 1.0_dp/(devices + 1), ' | ', real(distant(5), dp)/cases, ' |'
    end subroutine study

    subroutine one(k, devices, p, rows, slopes, true_difference, warned, distant, done)
        ! y = 0.5 sum(mean x) + (0.5 - difference in input 1) (x - mean) + scatter, where inputs of the devices are
        ! correlated with 0.7 for p > 1
        integer, intent(in) :: k, devices, p, rows
        real(dp), intent(in) :: slopes, true_difference(:)
        integer, intent(inout) :: warned(:), distant(:), done
        type(rng_t) :: generator
        type(fortnum_status_t) :: status
        type(trend_t), allocatable :: trend(:)
        type(distance_t) :: d
        real(dp), allocatable :: z(:, :), y(:), mean(:, :), level(:), slope(:, :), noise(:)
        integer, allocatable :: owner(:)
        real(dp) :: point(p), common, v
        logical :: good, far(4)
        integer :: g, j, i, n
        call rng_split(root, int(k, int64), generator, status)
        if (rows == 0) then
            z = x; owner = at; n = size(at)
        else
            n = devices*rows
            allocate (z(n, p), owner(n))
            do g = 1, devices + 1
                call rng_normal(generator, common)
                do j = 1, p
                    call rng_normal(generator, point(j))
                    if (p > 1) point(j) = sqrt(0.7_dp)*common + sqrt(0.3_dp)*point(j)
                end do
                if (g > devices) exit
                do i = (g - 1)*rows + 1, g*rows
                    owner(i) = g
                    do j = 1, p
                        call rng_normal(generator, v); z(i, j) = point(j) + 0.3_dp*v
                    end do
                end do
            end do
            ! The last point is a new device of the same kind
            call find_distance(z, owner, point, d)
            far = [d%tail < FALSE_ALARM, any(d%alone_tail < FALSE_ALARM/p), any(d%given_tail < FALSE_ALARM/p), &
                d%nearest_tail < 1.5_dp/(devices + 1)]
            where (far) distant(:4) = distant(:4) + 1
            if (any(far)) distant(5) = distant(5) + 1
        end if
        call device_means(z, owner, mean)
        allocate (y(n), level(devices), slope(devices, p), noise(n))
        do g = 1, devices
            call rng_normal(generator, level(g))
            do j = 1, p
                call rng_normal(generator, slope(g, j))
            end do
        end do
        do i = 1, n
            call rng_normal(generator, noise(i))
        end do
        done = done + 1
        do j = 1, size(warned)
            do i = 1, n
                g = owner(i)
                y(i) = 0.5_dp*sum(z(i, :)) + 0.2_dp*level(g) + 0.13_dp*noise(i) &
                    + dot_product(slopes*slope(g, :), z(i, :) - mean(g, :)) - true_difference(j)*(z(i, 1) - mean(g, 1))
            end do
            call find_trends(z, y, owner, trend, good)
            if (.not. good) cycle
            if (any(trend%verdict > TREND_OPEN)) warned(j) = warned(j) + 1
        end do
    end subroutine one
end program rates
