program test_helical_evolution
    ! The program helical_evolution on examples/stability/helical_tearing.nml against reduced MHD in the
    ! same cylinder (benchmarks/reduced-mhd/helical_tearing.py), which differs by O(1/r0^2).
    ! Usage: test_helical_evolution PROGRAM linear | saturation
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    ! Growth rate and energy in B of the harmonic in the saturated state for r0 = 10, five harmonics
    real(dp), parameter :: rate = 1.359895e-3_dp, energy = 7.7692e-7_dp
    character(1024) :: program_name, gate
    character(256) :: line
    real(dp) :: values(3), linear, last, slowest
    integer :: unit, io, status, block
    call get_command_argument(1, program_name)
    call get_command_argument(2, gate)
    open (newunit=unit, file='helix.nml', status='replace', action='write')
    write (unit, '(a)') '&helix m = 2, n = 1, r0 = 10, q0 = 1.5, q_width = 0.7, q_power = 2, beta_poloidal = 0.1', &
        'isothermal = .true., lundquist = 3.3333333e4, prandtl = 0.1, growth = 1.5e-3, rings = 8, packing = 2'
    if (gate == 'saturation') write (unit, '(a)') &
        'seed = 1e-4, duration = 20000, output_step = 1000, eigenvalues = 16, near = -1e-4'
    write (unit, '(a)') '/'
    close (unit)
    call execute_command_line('"'//trim(program_name)//'" helix.nml > helix.txt', exitstat=status)
    if (status /= 0) error stop 'helical_evolution'
    linear = -huge(1.0_dp); last = 0; slowest = -huge(1.0_dp); block = 0
    open (newunit=unit, file='helix.txt', status='old', action='read')
    do
        read (unit, '(a)', iostat=io) line
        if (io /= 0) exit
        if (line(1:1) == '#') then
            block = block + 1
        else if (line(1:1) == ' ' .and. block > 0) then
            read (line, *) values
            if (block == 1 .and. index(line, 'm') == 0) linear = max(linear, values(1))
            if (block == 2) last = values(2)
            if (block == 3) slowest = max(slowest, values(1))
        end if
    end do
    close (unit)
    print '(a, 2es14.6)', 'growth rate and reference ', linear, rate
    ! 8 rings leave 1.6 %, 12 rings agree with 16 to 0.2 %, 0.6 % above the reference.
    if (abs(linear/rate - 1) > 0.025_dp) error stop 'growth rate'
    if (gate /= 'saturation') stop
    print '(a, 3es14.6)', 'energy of the island, reference, largest rate ', last, energy, slowest
    if (abs(last/energy - 1) > 0.05_dp) error stop 'energy of the island'
    if (.not. slowest < 0) error stop 'the saturated island is unstable'
end program test_helical_evolution
