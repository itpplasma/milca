!> Heat load of a wall by beams and lost fast ions: power and peak of every cause and of all
!! together with their errors, and the time until the surface is too hot (docs/beam-loads.md).
!! Usage: wall_heat INPUT, with INPUT a namelist &heat (doc/user/mhd/beam-loads.md,
!! examples/beam-loads).
program wall_heat
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_edge_case, only: geometry_read, geometry_setup, mesh
    use milca_wall_heat
    implicit none
    integer, parameter :: most = 16, inputs = 5
    character(14), parameter :: slope_name(inputs) = [character(14) :: 'ln_density', &
        'ln_temperature', 'zeff', 'ln_energy', 'ln_stopping']
    ! Case with &geometry, tables of power on its triangles (loads_file of neutral_beam, hits_file
    ! of alpha_orbits) with their names, and the table of the loads of every triangle
    character(1024) :: wall_file = '', power_files(most) = '', table_file = ''
    character(32) :: causes(most) = ''
    ! Only the rows of hits_file with this loss: 1 prompt, 2 later, 3 as atoms, 0 all
    integer :: losses(most) = 0
    ! Plate [W/(m K)], [J/(m^3 K)], [m], cooling of its back [W/(m^2 K)], temperature at the start
    ! and limit [C]
    real(dp) :: conductivity = 0, heat_capacity = 0, thickness = 0, cooling = 0
    real(dp) :: start_temperature = 20, limit_temperature = 0
    ! Errors of the plasma and of the beam: relative ones of density, temperature, energy and
    ! stopping cross section, absolute of Zeff
    real(dp) :: density_error = 0, temperature_error = 0, zeff_error = 0, energy_error = 0
    real(dp) :: stopping_error = 0.15_dp
    namelist /heat/ wall_file, power_files, causes, losses, table_file, conductivity, heat_capacity, &
        thickness, cooling, start_temperature, limit_temperature, density_error, &
        temperature_error, zeff_error, energy_error, stopping_error
    type(wall_load_t), allocatable :: load(:)
    type(wall_load_t) :: total
    type(wall_plate_t) :: plate
    real(dp) :: errors(inputs)
    character(1024) :: arg, reason
    integer :: io, status, files, k
    if (command_argument_count() /= 1) call fail('usage: wall_heat INPUT')
    call get_command_argument(1, arg)
    call open_old(arg)
    read (io, nml=heat, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist heat: '//trim(reason))
    close (io)
    files = count(power_files /= '')
    if (files == 0) call fail('no power_files')
    call open_old(wall_file)
    call geometry_read(io, status, reason)
    if (status /= 0) call fail('namelist geometry: '//trim(reason))
    close (io)
    call geometry_setup(trim(wall_file))
    if (limit_temperature > 0) then
        if (.not. min(conductivity, heat_capacity, thickness) > 0 .or. cooling < 0) &
            call fail('a limit needs conductivity, heat_capacity and thickness')
    end if
    plate = wall_plate_t(conductivity, heat_capacity, thickness, cooling)
    errors = [density_error, temperature_error, zeff_error, energy_error, stopping_error]
    allocate (load(files))
    call total%start(mesh%ntri, inputs)
    print '(a)', 'cause,power_MW,beside_MW,peak_MW_m2,statistical,input,least_MW_m2,'// &
        'triangle,x_m,y_m,z_m,time_s,time_error_s'
    do k = 1, files
        call read_power(power_files(k), losses(k), load(k))
        if (causes(k) == '') write (causes(k), '(a, i0)') 'file ', k
        call report(causes(k), load(k))
        call total%join(load(k))
    end do
    if (files > 1) call report('all', total)
    if (table_file /= '') call write_table()
contains
    subroutine report(name, o)
        character(*), intent(in) :: name
        type(wall_load_t), intent(in) :: o
        type(wall_peak_t) :: peak
        real(dp) :: input, time, change, error
        character(24) :: text(2)
        peak = wall_peak(mesh, o)
        associate (t => peak%triangle)
            input = norm2(o%slope(:, t)*errors)/mesh%area(t)
            text = ''
            if (limit_temperature > 0 .and. peak%largest > 0) then
                time = plate_time(plate, peak%largest, limit_temperature - start_temperature)
                text = 'never'
                if (time < huge(time)) then
                    call plate_rise(plate, peak%largest, time, error, change)
                    error = hypot(peak%error, input)/peak%largest*error/change
                    write (text, '(es11.4)') time, error
                end if
            end if
            print '(a, 6(",", es11.4), ",", i0, 3(",", f9.4), 2(",", a))', trim(name), &
                sum(o%power)/1.0e6_dp, o%beside/1.0e6_dp, peak%largest/1.0e6_dp, &
                peak%error/1.0e6_dp, input/1.0e6_dp, peak%fair/1.0e6_dp, t, &
                sum(mesh%v(:, :, t), 2)/3, trim(adjustl(text(1))), trim(adjustl(text(2)))
        end associate
    end subroutine report

    subroutine read_power(path, loss, o)
        !! Columns by their names: triangle, and power_W or energy_J and ions_per_s
        character(*), intent(in) :: path
        integer, intent(in) :: loss
        type(wall_load_t), intent(out) :: o
        character(1024) :: text
        integer :: where_triangle, where_power, energy, rate, slopes(inputs), columns, &
            where_loss, i
        real(dp), allocatable :: row(:)
        real(dp) :: power, slope(inputs)
        call open_old(path)
        read (io, '(a)', iostat=status) text
        if (status /= 0) call fail(trim(path)//' is empty')
        where_triangle = column(text, 'triangle'); where_power = column(text, 'power_W')
        energy = column(text, 'energy_J'); rate = column(text, 'ions_per_s')
        where_loss = column(text, 'loss')
        if (loss > 0 .and. where_loss == 0) call fail(trim(path)//' has no column loss')
        slopes = [(column(text, slope_name(i)), i=1, inputs)]
        columns = 1 + count([(text(i:i) == ',', i=1, len(text))])
        if (where_triangle == 0 .or. where_power == 0 .and. min(energy, rate) == 0) &
            call fail(trim(path)//' has no columns triangle and power_W')
        allocate (row(columns))
        call o%start(mesh%ntri, inputs)
        do
            read (io, *, iostat=status) row
            if (status /= 0) exit
            if (loss > 0) then
                if (nint(row(where_loss)) /= loss) cycle
            end if
            if (nint(row(where_triangle)) > mesh%ntri) call fail(trim(path)//' is for another wall')
            if (where_power > 0) then
                power = row(where_power)
            else
                power = row(energy)*row(rate)
            end if
            slope = 0
            do i = 1, inputs
                if (slopes(i) > 0) slope(i) = row(slopes(i))
            end do
            call o%add(nint(row(where_triangle)), power, slope)
        end do
        if (.not. is_iostat_end(status)) call fail(trim(path)//' has a broken line')
        close (io)
    end subroutine read_power

    pure integer function column(header, name) result(k)
        character(*), intent(in) :: header, name
        integer :: at, i
        at = index(','//trim(header)//',', ','//trim(name)//',')
        k = 0
        if (at > 0) k = 1 + count([(header(i:i) == ',', i=1, at - 1)])
    end function column

    subroutine write_table()
        integer :: t
        open (newunit=io, file=trim(table_file), status='replace', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(table_file))
        write (io, '(*(a))') 'triangle,x_m,y_m,z_m,area_m2,load_W_m2,error_W_m2', &
            (','//trim(causes(k)), k=1, files)
        do t = 1, mesh%ntri
            if (.not. total%power(t) > 0) cycle
            write (io, '(i0, *(",", es13.5))') t, sum(mesh%v(:, :, t), 2)/3, mesh%area(t), &
                total%power(t)/mesh%area(t), sqrt(total%square(t))/mesh%area(t), &
                (load(k)%power(t)/mesh%area(t), k=1, files)
        end do
        close (io)
    end subroutine write_table

    subroutine open_old(path)
        character(*), intent(in) :: path
        open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(path))
    end subroutine open_old

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'wall_heat: '//message
        error stop 1
    end subroutine fail
end program wall_heat
