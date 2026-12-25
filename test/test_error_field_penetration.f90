program test_error_field_penetration
    ! The program reduced_tearing with an error field that grows at the edge of a rotating plasma, against a
    ! quasi-linear cylinder (benchmarks/error-field/cylinder.py, 300 cells): time at which the rotation at the
    ! resonance has fallen to one half, flux and rotation afterwards.
    ! Usage: test_error_field_penetration REDUCED_TEARING EXAMPLE, next to wout_rotating.nc.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: half = 78.28e-3_dp, locked = 2.527e-4_dp, slip = 0.0511_dp
    character(1024) :: program_name, deck
    character(256) :: line
    real(dp) :: row(8), before(8), start, time
    integer :: unit, io, status
    call get_command_argument(1, program_name)
    call get_command_argument(2, deck)
    call execute_command_line('"'//trim(program_name)//'" "'//trim(deck)//'" > error_field.txt', exitstat=status)
    if (status /= 0) error stop 'reduced_tearing'
    open (newunit=unit, file='error_field.txt', status='old', action='read')
    start = 0; time = 0; before = 0
    do
        read (unit, '(a)', iostat=io) line
        if (io /= 0) exit
        if (line(1:1) == '#') cycle
        read (line, *) row
        if (.not. start > 0) start = row(8)
        row(8) = row(8)/start
        if (.not. time > 0 .and. row(8) < 0.5_dp) &
            time = before(1) + (row(1) - before(1))*(before(8) - 0.5_dp)/(before(8) - row(8))
        before = row
    end do
    close (unit)
    print '(a, 2es12.4)', 'rotation at one half, time and reference [s] ', time, half
    print '(a, 2es12.4)', 'resonant field at the end and reference [T] ', before(6), locked
    print '(a, 2es12.4)', 'rotation at the end over the initial one and reference ', before(8), slip
    ! The torus reaches one half 2.8 % earlier than the cylinder, and this mesh 2.2 % earlier than a fine one.
    if (abs(time/half - 1) > 0.06_dp) error stop 'time of the penetration'
    if (abs(before(6)/locked - 1) > 0.03_dp) error stop 'resonant field'
    if (abs(before(8) - slip) > 0.01_dp) error stop 'rotation after the penetration'
end program test_error_field_penetration
