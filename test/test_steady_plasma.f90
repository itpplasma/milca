program test_steady_plasma
    ! Results of nested_equilibrium (docs/steady-plasma.md).
    ! voltage FILE: test/data/ohmic_tokamak.nml. benchmarks/steady-plasma/ohmic.py gives 48.922 mV
    !     in the limit of a large aspect ratio R/a = 20. The deviation of 1.07 %, 0.33 % and 0.08 % for
    !     R/a = 10, 20 and 40 falls as (a/R)^2.
    ! balance FILE: examples/steady-plasma/iter.nml. The heating is the injected power, the
    !     3.52 of the 17.59 MeV of each D-T reaction that the alpha particle takes, and the loop
    !     voltage times the current inside rho = 0.94.
    !     iota stays below sawtooth_iota.
    ! beam FILE: examples/steady-plasma/beam.nml with the table beam-fast.csv of neutral_beam and its
    !     output beam.log. The heating adds the shells of the table inside rho = 0.9, which are whole
    !     shells. The driven current is that of neutral_beam, which integrates it on the surfaces of the
    !     equilibrium without the beam and leaves out the current across the field that closes it:
    !     0.9 %, and 0.7 % for another equilibrium and 20 shells (benchmarks/steady-plasma/beam_loop.py).
    !     The energy of the fast ions is that of the table, on the volumes of this equilibrium. Carbon
    !     with Z_eff = 1.8 leaves 0.86667 n_e for all ions (0.84 + 0.02667), and of these the density of
    !     the fast deuterons in the table is missing among the thermal ones.
    ! ash FILE OTHER: the ITER plasma with 5 % helium ash and no other impurity. Once Z_eff is left to the
    !     program, once it is given as 0.90 + 4*0.05 = 1.10. Both are the same plasma, up to the last
    !     change of the iteration.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, &
        nf90_inquire_dimension, nf90_get_var, NF90_NOWRITE, NF90_NOERR
    implicit none
    character(512) :: mode, path
    real(dp), allocatable :: s(:), current(:), iota(:)
    real(dp) :: inside, t, ohmic, found(2)
    integer :: ncid, j
    call get_command_argument(1, mode)
    call get_command_argument(2, path)
    if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open'
    select case (mode)
    case ('voltage')
        call close_to('loop voltage', scalar('loop_voltage'), 4.892213e-2_dp, 5.0e-3_dp)
        call close_to('current', scalar('ctor'), 1.0e6_dp, 1.0e-6_dp)
    case ('balance')
        s = array('s'); current = array('toroidal_current'); iota = array('iota')
        j = count(s <= 0.94_dp**2); t = (0.94_dp**2 - s(j))/(s(j + 1) - s(j))
        inside = (1 - t)*current(j) + t*current(j + 1)
        ohmic = scalar('transport_heating') - scalar('transport_fusion')*3.52_dp/17.59_dp - 50.0e6_dp
        ! The difference of 255 MW keeps the 3.10^-6 of the last change of the iteration
        call close_to('ohmic heating', ohmic, scalar('loop_voltage')*inside, 2.0e-2_dp)
        if (maxval(iota) > 1 + 1.0e-6_dp) error stop 'iota above the limit of sawteeth'
        if (abs(iota(1) - 1) > 1.0e-6_dp) error stop 'no sawteeth'
        call close_to('current', scalar('ctor'), 15.0e6_dp, 1.0e-3_dp)
    case ('beam')
        call beam()
    case ('ash')
        found = [scalar('loop_voltage'), scalar('bootstrap_current')]
        call get_command_argument(3, path)
        if (nf90_close(ncid) /= NF90_NOERR) error stop 'close'
        if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open'
        call close_to('loop voltage', found(1), scalar('loop_voltage'), 1.0e-4_dp)
        call close_to('bootstrap current', found(2), scalar('bootstrap_current'), 1.0e-4_dp)
    case default
        error stop 'usage: test_steady_plasma voltage|balance|beam|ash FILE [OTHER]'
    end select
    if (nf90_close(ncid) /= NF90_NOERR) error stop 'close'
contains
    subroutine beam()
        character(200) :: line
        real(dp) :: row(12), heat, energy, driven, fast, missing
        real(dp), allocatable :: x(:), dense(:), thermal(:)
        integer :: io, status, i
        heat = 0; energy = 0; driven = 0; fast = 0; missing = 0
        x = array('profile_s'); dense = array('electron_density'); thermal = array('ion_density')
        dense = dense*(1 - 5*0.8_dp/30) - thermal
        open (newunit=io, file='beam-fast.csv', status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            if (scan(line(:1), '#r') > 0) cycle
            backspace (io)
            read (io, *) row
            if (row(2) < 0.9_dp + 1.0e-9_dp) heat = heat + row(3)*sum(row(4:6))
            energy = energy + row(3)*(row(9)/2 + row(10))
            if (row(2) > 0.9_dp + 1.0e-9_dp) cycle
            fast = fast + row(3)*row(8)
            ! Mean over ten points of the shell, whose volume is uniform in s
            do i = 1, 10
                missing = missing + row(3)/10*linear(x, dense, row(1)**2 &
                    + (i - 0.5_dp)/10*(row(2)**2 - row(1)**2))
            end do
        end do
        close (io)
        open (newunit=io, file='beam.log', status='old', action='read')
        do while (.not. abs(driven) > 0)
            read (io, '(a)') line
            if (line(:14) == 'driven current') read (line(18:), *) driven
        end do
        close (io)
        s = array('s'); current = array('toroidal_current')
        j = count(s <= 0.9_dp**2); t = (0.9_dp**2 - s(j))/(s(j + 1) - s(j))
        inside = (1 - t)*current(j) + t*current(j + 1)
        call close_to('power of the beam', scalar('transport_heating') - 1.0e6_dp &
            - scalar('loop_voltage')*inside, heat, 2.0e-3_dp)
        call close_to('driven current', scalar('fast_current'), driven*1.0e3_dp, 3.0e-2_dp)
        call close_to('energy of the fast ions', scalar('fast_energy'), energy, 3.0e-2_dp)
        call close_to('current', scalar('ctor'), 1.0e6_dp, 1.0e-3_dp)
        call close_to('thermal ions displaced', missing, fast, 1.0e-2_dp)
    end subroutine beam

    pure real(dp) function linear(x, y, at)
        real(dp), intent(in) :: x(:), y(:), at
        integer :: j
        j = max(1, min(count(x <= at), size(x) - 1))
        linear = y(j) + (at - x(j))/(x(j + 1) - x(j))*(y(j + 1) - y(j))
    end function linear

    subroutine close_to(name, found, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: found, expected, tolerance
        print '(a, 2es14.6, a, es8.1)', name, found, expected, ' tolerance ', tolerance
        if (.not. abs(found/expected - 1) <= tolerance) error stop 'deviation'
    end subroutine close_to

    real(dp) function scalar(name) result(value)
        character(*), intent(in) :: name
        integer :: id
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) error stop 'variable'
        if (nf90_get_var(ncid, id, value) /= NF90_NOERR) error stop 'read'
    end function scalar

    function array(name) result(values)
        character(*), intent(in) :: name
        real(dp), allocatable :: values(:)
        integer :: id, dims(1), n
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) error stop 'variable'
        if (nf90_inquire_variable(ncid, id, dimids=dims) /= NF90_NOERR) error stop 'shape'
        if (nf90_inquire_dimension(ncid, dims(1), len=n) /= NF90_NOERR) error stop 'size'
        allocate (values(n))
        if (nf90_get_var(ncid, id, values) /= NF90_NOERR) error stop 'read'
    end function array
end program test_steady_plasma
