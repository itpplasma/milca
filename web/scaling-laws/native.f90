!> The page's calls natively, numbers in the order of check.mjs:
!>   native ROWS < points
!> ROWS: number of rows, then per row the device, the discharge and ten logarithms.
program native
    use, intrinsic :: iso_c_binding, only: c_int, c_double
    implicit none
    interface
        subroutine sl_load(n, values, device, shot, devices, numbers) bind(C, name='sl_load')
            import
            integer(c_int), value :: n
            real(c_double), intent(in) :: values(10, n)
            integer(c_int), intent(in) :: device(n), shot(n)
            integer(c_int), intent(out) :: devices, numbers
        end subroutine sl_load
        subroutine sl_trends(input, out, disagree) bind(C, name='sl_trends')
            import
            integer(c_int), value :: input
            real(c_double), intent(out) :: out(10, 9)
            integer(c_int), intent(out) :: disagree
        end subroutine sl_trends
        subroutine sl_slopes(input, slope, error, points) bind(C, name='sl_slopes')
            import
            integer(c_int), value :: input
            real(c_double), intent(out) :: slope(*), error(*)
            integer(c_int), intent(out) :: points(*)
        end subroutine sl_slopes
        subroutine sl_fit(without, out, status) bind(C, name='sl_fit')
            import
            integer(c_int), value :: without
            real(c_double), intent(out) :: out(5)
            integer(c_int), intent(out) :: status
        end subroutine sl_fit
        subroutine sl_predict(point, out) bind(C, name='sl_predict')
            import
            real(c_double), intent(in) :: point(9)
            real(c_double), intent(out) :: out(3)
        end subroutine sl_predict
        subroutine sl_distance(kind, point, time, variable, whole, means) bind(C, name='sl_distance')
            import
            integer(c_int), value :: kind
            real(c_double), intent(in) :: point(9)
            real(c_double), value :: time
            real(c_double), intent(out) :: variable(10, 9), whole(6), means(*)
        end subroutine sl_distance
    end interface
    character(1024) :: path
    real(c_double), allocatable :: values(:, :), slope(:), error(:), means(:)
    integer(c_int), allocatable :: device(:), shot(:), points(:)
    real(c_double) :: out(10, 9), fit(5), predicted(3), whole(6), point(9)
    integer(c_int) :: devices, numbers, flag
    integer :: n, k, io, st
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read')
    read (io, *) n
    allocate (values(10, n), device(n), shot(n))
    do k = 1, n
        read (io, *) device(k), shot(k), values(:, k)
    end do
    close (io)
    call sl_load(n, values, device, shot, devices, numbers)
    allocate (slope(devices), error(devices), points(devices), means(9*devices))
    do k = 0, 9
        call sl_trends(k, out, flag)
        call show('trends', [reshape(out(:, :merge(9, 1, k == 0)), [10*merge(9, 1, k == 0)]), real(flag, c_double)])
        if (k == 0) cycle
        call sl_slopes(k, slope, error, points)
        call show('slopes', [slope, error, real(points, c_double)])
    end do
    do k = 0, devices
        call sl_fit(k, fit, flag)
        call show('fit', [fit, real(flag, c_double)])
    end do
    do
        read (*, *, iostat=st) point
        if (st /= 0) exit
        call sl_predict(point, predicted)
        call show('predict', predicted)
        do k = 0, 1
            means = 0
            call sl_distance(k, point, predicted(1), out, whole, means)
            call show('distance', [reshape(out, [90]), whole, means])
        end do
    end do
contains
    subroutine show(name, v)
        character(*), intent(in) :: name
        real(c_double), intent(in) :: v(:)
        write (*, '(a, *(1x, es24.16))') name, v
    end subroutine show
end program native
