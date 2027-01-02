!> Derivative of a time average in a parameter from independent runs (milca_mean_derivative).
!! Input: a text file with the parameter and the mean of one run per line, # for comments.
!! usage: mean_derivative FILE P0
program mean_derivative_app
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mean_derivative, only: mean_derivative
    implicit none
    character(512) :: text
    real(dp), allocatable :: p(:), y(:)
    real(dp) :: row(2), p0, value(2), slope(2), truncation
    integer :: u, ios, freedom, status
    if (command_argument_count() /= 2) error stop 'usage: mean_derivative FILE P0'
    call get_command_argument(2, text); read (text, *) p0
    call get_command_argument(1, text)
    open (newunit=u, file=trim(text), status='old', action='read')
    allocate (p(0), y(0))
    do
        read (u, '(a)', iostat=ios) text
        if (ios /= 0) exit
        text = adjustl(text)
        if (text == '' .or. text(1:1) == '#') cycle
        read (text, *) row
        p = [p, row(1)]; y = [y, row(2)]
    end do
    close (u)
    call mean_derivative(p, y, p0, value, slope, truncation, freedom, status)
    if (status /= 0) then
        print '(a, i0)', 'mean_derivative: no derivative, status ', status
        error stop 1
    end if
    print '(a, i0, a, i0)', 'runs ', size(p), ', degrees of freedom of the variance ', freedom
    print '(a, es14.6, a, es10.2)', 'mean       ', value(1), ' +-', value(2)
    print '(a, es14.6, a, es10.2, a, es10.2)', 'derivative ', slope(1), ' +-', slope(2), '  (one standard error), truncation', truncation
end program mean_derivative_app
