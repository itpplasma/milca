!! Fit of a power law to measurements on several devices and its error on a device that was left out
!! (docs/scaling-laws.md).
!!
!! Usage: scaling_law INPUT. INPUT: a namelist &data, then any number of &published and &point.
!! data: `file` is a table with commas and one header line, relative to the working
!! directory. `device` and `output` name columns, `inputs` the columns of the power law. `roles` gives
!! each input its part in the similarity constraint: current, field, density, power, size or blank.
!! `free` = -1: no constraint. 0: tau B depends on rho_*, beta, nu_* and geometry. 1: not on
!! nu_*. 2: neither on nu_* nor on beta. Signs, as of current and field, are
!! dropped. Rows with a missing or zero value are left out.
!! published: a law from the literature with `name`, `factor` and `exponents`, compared on the same
!! rows.
!! point: `label` and `values` of the inputs of a device to predict.
program scaling_law
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_scaling_law, only: scaling_law_t, similarity_constraint, LAW_OK
    implicit none
    integer, parameter :: most = 16
    type(scaling_law_t) :: law
    character(1024) :: path, file
    character(256) :: reason
    character(32) :: device, output, inputs(most), roles(most), name, label
    character(32), allocatable :: devices(:)
    real(dp), allocatable :: x(:, :), y(:), constraint(:, :), value(:)
    integer, allocatable :: at(:)
    real(dp) :: factor, exponents(most), values(most), ln_tau, sigma
    integer :: free, p, i, io, st, skipped
    logical :: valid
    namelist /data/ file, device, output, inputs, roles, free
    namelist /published/ name, factor, exponents
    namelist /point/ label, values

    if (command_argument_count() /= 1) call fail('usage: scaling_law INPUT')
    call get_command_argument(1, path)
    file = ''; device = ''; output = ''; inputs = ''; roles = ''; free = 0
    open (newunit=io, file=path, status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(path))
    read (io, nml=data, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist data: '//trim(reason))
    p = count(inputs /= '')
    call read_table()
    if (free < 0) then
        allocate (constraint(0, p), value(0))
    else
        call similarity_constraint(roles(:p), free, constraint, value, valid)
        if (.not. valid) call fail('unknown role or free')
    end if
    call law%fit(x, y, at, constraint, value)
    if (law%status /= LAW_OK) call fail('the inputs do not determine the exponents')
    call print_law()
    call print_left_out()
    call print_points()
    close (io)

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'scaling_law: '//message
        error stop 1
    end subroutine fail

    subroutine read_table()
        ! One pass to count the rows, one to read them
        character(4096) :: line
        character(32), allocatable :: cell(:), part(:)
        integer, allocatable :: column(:)
        real(dp) :: numbers(p + 1)
        integer :: table, pass, n, k
        open (newunit=table, file=file, status='old', action='read', iostat=st)
        if (st /= 0) call fail('cannot open '//trim(file))
        read (table, '(a)', iostat=st) line
        cell = split(line)
        column = [findloc(cell, output, 1), [(findloc(cell, inputs(k), 1), k=1, p)], &
            findloc(cell, device, 1)]
        if (any(column == 0)) call fail('a column is missing in '//trim(file))
        do pass = 1, 2
            rewind (table); read (table, '(a)') line
            n = 0; skipped = 0
            allocate (character(32) :: devices(0))
            do
                read (table, '(a)', iostat=st) line
                if (st /= 0) exit
                cell = split(line)
                skipped = skipped + 1
                if (size(cell) < maxval(column)) cycle
                part = cell(column(:p + 1))
                if (any(part == '')) cycle
                read (part, *, iostat=st) numbers
                if (st /= 0) cycle
                if (.not. all(abs(numbers) > 0)) cycle
                skipped = skipped - 1
                n = n + 1
                if (findloc(devices, cell(column(p + 2)), 1) == 0) &
                    devices = [devices, cell(column(p + 2))]
                if (pass == 1) cycle
                y(n) = log(abs(numbers(1))); x(n, :) = log(abs(numbers(2:)))
                at(n) = findloc(devices, cell(column(p + 2)), 1)
            end do
            if (pass == 2) exit
            allocate (x(n, p), y(n), at(n))
            deallocate (devices)
        end do
        close (table)
    end subroutine read_table

    pure function split(line) result(cell)
        character(*), intent(in) :: line
        character(32), allocatable :: cell(:)
        integer :: i, first, k
        allocate (cell(1 + count([(line(i:i) == ',', i=1, len_trim(line))])))
        first = 1
        do k = 1, size(cell)
            i = index(line(first:), ',')
            if (i == 0) i = len_trim(line) - first + 2
            cell(k) = line(first:first + i - 2)
            first = first + i
        end do
    end function split

    subroutine print_law()
        integer :: k
        print '(3(i0, a))', size(y), ' rows of ', size(devices), ' devices, ', skipped, ' left out'
        call law%predict(0*law%mean, ln_tau, sigma)
        print '(/, a, es10.3)', 'factor   ', exp(ln_tau)
        do k = 1, p
            print '(a10, f8.3, 2(a, f6.3))', inputs(k), law%b(k + 1), ' +- ', &
                sqrt(max(0.0_dp, law%covariance(k + 1, k + 1))), ', inside devices +- ', &
                law%sigma_device(k + 1)
        end do
        print '(a, f6.3)', 'scatter of rows           ', law%sigma_row, &
            'scatter between devices   ', law%sigma_device(1)
    end subroutine print_law

    subroutine print_left_out()
        ! Each device is predicted by a fit to the others
        type(scaling_law_t) :: other
        logical :: inside(size(y))
        real(dp) :: guess(size(y)), error(size(y)), ratio(size(devices)), measured, spread_
        integer :: k, j, rows
        print '(/, a, /, a)', '| Device | rows | ln measured/predicted | expected error | rms |', &
            '|---|---|---|---|---|'
        do k = 1, size(devices)
            inside = at /= k; rows = count(.not. inside)
            call other%fit(x(pack([(j, j=1, size(y))], inside), :), pack(y, inside), &
                pack(merge(at - 1, at, at > k), inside), constraint, value)
            if (other%status /= LAW_OK) call fail('no fit without '//trim(devices(k)))
            call other%predict(sum(x, 1, spread(.not. inside, 2, p))/rows, measured, sigma)
            measured = sum(y, .not. inside)/rows - measured
            ! The mean of few rows scatters as well
            sigma = sqrt(sigma**2 + other%sigma_row**2/rows)
            ratio(k) = measured/sigma
            do j = 1, size(y)
                if (inside(j)) cycle
                call other%predict(x(j, :), guess(j), spread_)
            end do
            error = merge(0.0_dp, y - guess, inside)
            print '(a, i0, 3(a, f6.3), a)', '| '//trim(devices(k))//' | ', rows, ' | ', measured, &
                ' | ', sigma, ' | ', sqrt(sum(error**2)/rows), ' |'
        end do
        print '(/, a, f6.3)', &
            'rms of all rows, device left out   ', norm2(y - guess)/sqrt(real(size(y), dp)), &
            'rms of measured/expected error     ', norm2(ratio)/sqrt(real(size(devices), dp))
        rewind (io)
        do
            name = ''; factor = 0; exponents = 0
            read (io, nml=published, iostat=st, iomsg=reason)
            if (is_iostat_end(st)) exit
            if (st /= 0 .or. .not. factor > 0) call fail('namelist published: '//trim(reason))
            guess = log(factor) + matmul(x, exponents(:p))
            print '(a35, f6.3)', 'rms of all rows, '//name, norm2(y - guess)/sqrt(real(size(y), dp))
        end do
    end subroutine print_left_out

    subroutine print_points()
        print '(a)', ''
        rewind (io)
        do
            label = ''; values = 0
            read (io, nml=point, iostat=st, iomsg=reason)
            if (is_iostat_end(st)) exit
            if (st /= 0 .or. .not. all(values(:p) > 0)) call fail('namelist point: '//trim(reason))
            call law%predict(log(values(:p)), ln_tau, sigma)
            print '(a, es10.3, 2(a, es9.2))', trim(label)//': ', exp(ln_tau), ', one sigma from ', &
                exp(ln_tau - sigma), ' to ', exp(ln_tau + sigma)
        end do
    end subroutine print_points
end program scaling_law
