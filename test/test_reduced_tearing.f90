program test_reduced_tearing
    ! The program reduced_tearing on the example of a neoclassical tearing mode, on a coarse mesh:
    ! the mode is stable without bootstrap current. With it, it grows, and the energy of the
    ! evolution grows at the rate of the eigenvalue solver. The final state, still with a small
    ! island, has the same growth rate.
    ! Usage: test_reduced_tearing REDUCED_TEARING, next to wout_neoclassical.nc.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: duration = 1.0e-3_dp
    character(1024) :: program_name
    character(*), parameter :: bootstrap = &
        "density = 5e17, electron_temperature = 2900, -2900, ion_temperature = 2900, -2900"
    real(dp) :: rate, energy(0:2), final, measured
    integer :: status
    call get_command_argument(1, program_name)
    call run('', rate, energy, final, status)
    print '(a, es12.4)', 'growth rate without bootstrap current ', rate
    if (status == 0 .or. rate > 0) error stop 'unstable without bootstrap current'
    call run(bootstrap//', eigenvalues = 1, near = 2000', rate, energy, final, status)
    if (status /= 0) error stop 'reduced_tearing'
    measured = log(energy(2)/energy(1))/duration
    print '(a, 2es12.4)', 'growth rate with bootstrap current, eigenvalue and energy ', rate, measured
    if (.not. rate > 0) error stop 'stable with bootstrap current'
    ! The time steps of the default tolerance leave 1e-3.
    if (abs(measured/rate - 1) > 1.0e-2_dp) error stop 'energy of the evolution'
    print '(a, es12.4)', 'growth rate of the final state ', final
    if (abs(final/rate - 1) > 1.0e-2_dp) error stop 'growth rate of the final state'
contains
    subroutine run(drive, rate, energy, final, status)
        character(*), intent(in) :: drive
        real(dp), intent(out) :: rate, energy(0:2), final
        integer, intent(out) :: status
        character(256) :: line
        real(dp) :: values(3)
        integer :: unit, io, k, at
        open (newunit=unit, file='reduced_tearing.nml', status='replace', action='write')
        write (unit, '(a)') "&evolution equilibrium = 'wout_neoclassical.nc', mass_density = 3.344e-7", &
            'resistivity = 5e-5, viscosity = 0.1546, chi_parallel = 1e8, chi_perp = 1', &
            'growth = 2000, q = 2, rings = 6, modes = 1, outputs = 2', drive
        write (unit, '(a, es10.3, a)') 'duration = ', duration, ' /'
        close (unit)
        call execute_command_line('"'//trim(program_name)//'" reduced_tearing.nml > reduced_tearing.txt', &
            exitstat=status)
        rate = -huge(1.0_dp); energy = 0; final = 0; k = 0
        open (newunit=unit, file='reduced_tearing.txt', status='old', action='read')
        do
            read (unit, '(a)', iostat=io) line
            if (io /= 0) exit
            at = index(line, 'growth rate')
            if (line(1:4) == 'mode') then
                read (line(5:), *) final
            else if (line(1:1) /= '#' .and. at > 0) then
                read (line(at + 11:), *) rate
            else if (line(1:1) == ' ' .and. k <= 2) then
                read (line, *) values
                energy(k) = values(3); k = k + 1
            end if
        end do
        close (unit)
        if (.not. rate > -huge(1.0_dp)) error stop 'no growth rate'
    end subroutine
end program test_reduced_tearing
