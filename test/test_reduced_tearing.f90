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
    real(dp) :: rate, energy(0:2), axisymmetric, final, measured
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
    call check_field()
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
        write (unit, '(a, es10.3, a)') "field_file = 'field.txt', duration = ", duration, ' /'
        close (unit)
        call execute_command_line('"'//trim(program_name)//'" reduced_tearing.nml > reduced_tearing.txt', &
            exitstat=status)
        rate = -huge(1.0_dp); energy = 0; axisymmetric = 0; final = 0; k = 0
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
                energy(k) = values(3); axisymmetric = values(2); k = k + 1
            end if
        end do
        close (unit)
        if (.not. rate > -huge(1.0_dp)) error stop 'no growth rate'
    end subroutine

    subroutine check_field()
        ! The written field has the energies that the program computes from Ampere's law, and the
        ! axisymmetric part of its poloidal field runs along the circular surfaces.
        real(dp), parameter :: mu0 = 16.0e-7_dp*atan(1.0_dp), pi = 4*atan(1.0_dp)
        real(dp) :: row(15), sums(0:1), across, along, centre(2), area
        integer :: unit, io, pass
        character(256) :: line
        centre = 0; area = 0
        do pass = 1, 2
            sums = 0; across = 0; along = 0
            open (newunit=unit, file='field.txt', status='old', action='read')
            read (unit, '(a)') line
            read (unit, '(a)') line
            do
                read (unit, *, iostat=io) row
                if (io /= 0) exit
                associate (r => row(1), w => row(3), b0 => row(4:6), c1 => row(10:12), s1 => row(13:15))
                    if (pass == 1) then
                        centre = centre + w*row(1:2); area = area + w
                    end if
                    sums(0) = sums(0) + w*2*pi*(b0(1)**2 + b0(3)**2)/(2*mu0)
                    sums(1) = sums(1) + w*pi*(c1(1)**2 + c1(3)**2 + s1(1)**2 + s1(3)**2)/(2*mu0)
                    across = across + w*(b0(1)*(r - centre(1)) + b0(3)*(row(2) - centre(2)))
                    along = along + w*(b0(3)*(r - centre(1)) - b0(1)*(row(2) - centre(2)))
                end associate
            end do
            close (unit)
            if (pass == 1) centre = centre/area
        end do
        print '(a, 4es12.4)', 'energies of n = 0, 1 from the field and the program ', sums, axisymmetric, energy(2)
        if (any(abs(sums/[axisymmetric, energy(2)] - 1) > 1.0e-2_dp)) error stop 'energy of the written field'
        if (abs(across) > 1.0e-2_dp*abs(along)) error stop 'direction of the written field'
    end subroutine check_field
end program test_reduced_tearing
