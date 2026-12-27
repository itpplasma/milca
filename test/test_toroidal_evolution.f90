program test_toroidal_evolution
    ! The program toroidal_evolution for a 2/1 tearing mode in a circular torus at a pressure of 1.3e-6 B0^2/mu0.
    ! linear: growth rate against mhd_stability, a spectral solver in flux coordinates that shares no
    ! discretisation with it (docs/stability-benchmarks.md#tearing-mode-of-a-torus-in-full-mhd).
    ! evolution: energies of a small mode against exp(2 t rate) with the rate of the same run, and the energies
    ! of the field in field_file against those printed.
    ! Usage: test_toroidal_evolution PROGRAM linear | evolution
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: reference = 1.3058e-3_dp
    character(1024) :: program_name, gate
    character(256) :: line
    real(dp) :: values(9), rate, first(3), last(3), grown, axisymmetric, point(15), energy(2)
    integer :: unit, io, status, block
    call get_command_argument(1, program_name)
    call get_command_argument(2, gate)
    open (newunit=unit, file='torus.nml', status='replace', action='write')
    write (unit, '(a)') '&torus m = 2, n = 1, r0 = 10, q0 = 1.5, q_width = 0.7, q_power = 2, beta_poloidal = 4.87e-3', &
        'isothermal = .true., lundquist = 3.3333333e4, prandtl = 0.1, growth = 1.5e-3, packing = 2'
    if (gate == 'linear') write (unit, '(a)') 'rings = 8, degree = 3 /'
    if (gate == 'evolution') write (unit, '(a)') &
        'rings = 5, degree = 2, harmonics = 1, seed = 1e-6, duration = 400, output_step = 200,', &
        "field_file = 'field.txt' /"
    close (unit)
    call execute_command_line('"'//trim(program_name)//'" torus.nml > torus.txt', exitstat=status)
    if (status /= 0) error stop 'toroidal_evolution'
    rate = -huge(1.0_dp); first = 0; last = 0; block = 0
    open (newunit=unit, file='torus.txt', status='old', action='read')
    do
        read (unit, '(a)', iostat=io) line
        if (io /= 0) exit
        if (line(1:16) == '# rates of n = 1') then
            block = 1
        else if (line(1:6) == '# time') then
            block = 2
        else if (block == 1) then
            read (line, *) values(:3)
            rate = max(rate, values(1))
        else if (block == 2) then
            read (line, *) values(:8)
            last = [values(1), values(7), values(8)]; axisymmetric = values(5)
            if (first(2) <= 0) first = last
        end if
    end do
    close (unit)
    print '(a, 2es14.6)', 'growth rate and reference ', rate, reference
    if (gate == 'linear') then
        if (abs(rate/reference - 1) > 0.05_dp) error stop 'growth rate'
        stop
    end if
    grown = log(last(2)/first(2))/(2*last(1))
    print '(a, 2es14.6)', 'rate of the energies in B and v ', grown, log(last(3)/first(3))/(2*last(1))
    if (.not. last(1) >= 400) error stop 'time'
    ! The tolerance of a time step is 1e-4.
    if (abs(grown/rate - 1) > 2.0e-3_dp) error stop 'growth of the field'
    if (abs(log(last(3)/first(3))/(2*last(1)*rate) - 1) > 2.0e-3_dp) error stop 'growth of the flow'
    energy = 0
    open (newunit=unit, file='field.txt', status='old', action='read')
    read (unit, '(a)') line, line
    do
        read (unit, *, iostat=io) point
        if (io /= 0) exit
        energy = energy + acos(-1.0_dp)*point(3)*[sum(point(4:6)**2), sum(point(10:15)**2)/2]
    end do
    close (unit)
    print '(a, 4es16.8)', 'energies of the field in the file ', energy, axisymmetric, last(2)
    if (any(abs(energy/[axisymmetric, last(2)] - 1) > 1.0e-6_dp)) error stop 'field_file'
end program test_toroidal_evolution
