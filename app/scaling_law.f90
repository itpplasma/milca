!! Fit of a power law to measurements on several devices and its error on a device that was left out
!! (docs/scaling-laws.md).
!!
!! Usage: scaling_law INPUT. INPUT: a namelist &data, then any number of &published and &point.
!! data: `file` is a table with commas and one header line, relative to the working
!! directory. `device` and `output` name columns, `inputs` the columns of the power law. `roles` gives
!! each input its part in the similarity constraint: current, field, density, power, size or blank.
!! aspect (inverse aspect ratio), elongation and mass (of the ions) complete rho_*, beta, nu_* and q.
!! `free` = -1: no constraint. 0: tau B depends on rho_*, beta, nu_* and geometry. 1: not on
!! nu_*. 2: neither on nu_* nor on beta. Signs, as of current and field, are
!! dropped. Rows with a missing or zero value are left out.
!! published: a law from the literature with `name`, `factor` and `exponents`, compared on the same
!! rows.
!! point: `label` and `values` of the inputs of a device to predict.
!!
!! Warnings: trends that differ between and inside the devices, points far from the devices or in a hole
!! between them, and intervals that hold the left-out devices more or less often than stated.
!!
!! hierarchy (optional): the posterior distribution of the law is printed as well. `class`,
!! `configuration` and `discharge` name columns with the groups above and below the device, blank if there are
!! none. `slopes` = class, device, configuration: whether the exponents differ between these groups.
!! `student`: errors with heavy tails, needs the sampler. `method`: fast or sample. `errors`: relative
!! errors of the inputs, `error_output` of the output without the error of the input `shared`, by which
!! the output was divided. `share`: part of these variances that changes from row to row. Priors:
!! `prior_scale` multiplies the scales of all standard deviations, `prior_degrees` (0: half-normal),
!! `prior_exponent`. `leave_out`: each device is predicted from the others. `draws`, `chains`, `seed`.
!! law (any number, with hierarchy): `name`, `free` and `exponents`, where given ones are held. The laws
!! are weighted by their predictions of left-out devices, and by their marginal likelihoods beside it.
program scaling_law
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    use milca_law_average, only: stacking_weights, pseudo_weights, bridge_evidence
    use milca_posterior_checks, only: mixture_log_density, mixture_cdf, mixture_quantile
    use milca_scaling_diagnosis, only: trend_t, distance_t, find_trends, device_slopes, slopes_disagree, &
        find_distance, dimensionless_map, device_means, binomial_limit, calibration_distance, &
        calibration_limit, FALSE_ALARM, TREND_AGREES, TREND_OPEN, TREND_SIZE, TREND_SIGN
    use milca_scaling_law, only: scaling_law_t, similarity_constraint, LAW_OK
    use milca_scaling_posterior, only: scaling_posterior_t, hierarchy_level_t, scaling_prior_t, &
        sampling_t, POSTERIOR_OK
    implicit none
    integer, parameter :: most = 16
    type(scaling_law_t) :: fitted
    character(1024) :: path, file
    character(256) :: reason
    character(32) :: device, output, inputs(most), roles(most), name, label
    character(32), allocatable :: devices(:)
    real(dp), allocatable :: x(:, :), y(:), constraint(:, :), value(:)
    integer, allocatable :: at(:), groups(:, :)
    character(32) :: class, configuration, discharge, method, shared
    logical :: slopes(3), student, leave_out, bayes
    real(dp) :: errors(most), error_output, share, prior_scale, prior_degrees, prior_exponent
    integer :: draws, chains, seed
    real(dp) :: factor, exponents(most), values(most), ln_tau, sigma
    integer :: free, p, i, io, st, skipped
    logical :: valid
    namelist /data/ file, device, output, inputs, roles, free
    namelist /published/ name, factor, exponents
    namelist /point/ label, values
    namelist /law/ name, free, exponents
    namelist /hierarchy/ class, configuration, discharge, slopes, student, method, errors, error_output, &
        shared, share, prior_scale, prior_degrees, prior_exponent, leave_out, draws, chains, seed

    if (command_argument_count() /= 1) call fail('usage: scaling_law INPUT')
    call get_command_argument(1, path)
    file = ''; device = ''; output = ''; inputs = ''; roles = ''; free = 0
    open (newunit=io, file=path, status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(path))
    read (io, nml=data, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist data: '//trim(reason))
    p = count(inputs /= '')
    class = ''; configuration = ''; discharge = ''; slopes = [.false., .true., .false.]
    student = .false.; method = 'fast'; errors = 0; error_output = 0; shared = ''; share = 1
    prior_scale = 1; prior_degrees = 3; prior_exponent = 1.5_dp; leave_out = .true.
    draws = 4000; chains = 4; seed = 1
    rewind (io)
    read (io, nml=hierarchy, iostat=st, iomsg=reason); bayes = st == 0
    if (st /= 0 .and. .not. is_iostat_end(st)) call fail('namelist hierarchy: '//trim(reason))
    if (student .and. method /= 'sample') call fail("student needs method = 'sample'")
    call read_table()
    call set_constraint()
    call fitted%fit(x, y, at, constraint, value)
    if (fitted%status /= LAW_OK) call fail('the inputs do not determine the exponents')
    call print_law()
    call print_trends()
    call print_left_out()
    call print_points()
    if (bayes) call print_posterior()
    close (io)

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'scaling_law: '//message
        error stop 1
    end subroutine fail

    subroutine set_constraint()
        if (free < 0) then
            constraint = reshape([real(dp) ::], [0, p]); value = [real(dp) ::]
        else
            call similarity_constraint(roles(:p), free, constraint, value, valid)
            if (.not. valid) call fail('unknown role or free')
        end if
    end subroutine set_constraint

    subroutine read_table()
        ! One pass to count the rows, one to read them
        character(4096) :: line
        character(32), allocatable :: cell(:), part(:), names(:, :)
        character(32) :: wanted(3)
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
        wanted = [class, configuration, discharge]
        do k = 1, 3
            if (wanted(k) == '') cycle
            column = [column, findloc(cell, wanted(k), 1)]
            if (column(size(column)) == 0) call fail('no column '//trim(wanted(k)))
        end do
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
                i = p + 2
                do k = 1, 3
                    if (wanted(k) == '') cycle
                    i = i + 1; names(n, k) = cell(column(i))
                    groups(n, k) = findloc(names(:n, k), names(n, k), 1)
                end do
            end do
            if (pass == 2) exit
            allocate (x(n, p), y(n), at(n), names(n, 3), groups(n, 3))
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
        call fitted%predict(0*fitted%mean, ln_tau, sigma)
        print '(/, a, es10.3)', 'factor   ', exp(ln_tau)
        do k = 1, p
            print '(a10, f8.3, 2(a, f6.3))', inputs(k), fitted%b(k + 1), ' +- ', &
                sqrt(max(0.0_dp, fitted%covariance(k + 1, k + 1))), ', inside devices +- ', &
                fitted%sigma_device(k + 1)
        end do
        print '(a, f6.3)', 'scatter of rows           ', fitted%sigma_row, &
            'scatter between devices   ', fitted%sigma_device(1)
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
            call fitted%predict(log(values(:p)), ln_tau, sigma)
            print '(a, es10.3, 2(a, es9.2))', trim(label)//': ', exp(ln_tau), ', one sigma from ', &
                exp(ln_tau - sigma), ' to ', exp(ln_tau + sigma)
            call print_distance()
        end do
    end subroutine print_points

    subroutine print_trends()
        character(21), parameter :: verdict(0:3) = [character(21) :: 'agree', 'open', 'CONFLICT IN SIZE', &
            'CONFLICT IN SIGN']
        type(trend_t), allocatable :: together(:), one(:)
        real(dp), allocatable :: slope(:), error(:)
        integer, allocatable :: points(:), discharges(:)
        character(:), allocatable :: text, open_, turned, split_
        integer :: k, g
        logical :: good, disagree
        if (size(devices) < 3) return
        discharges = [(k, k=1, size(y))]
        if (discharge /= '') discharges = groups(:, 3)
        call find_trends(x, y, at, together, good)
        if (.not. good) return
        if (p > 1) then
            print '(/, a, /, a, /, a)', 'Trends, all other inputs held', &
                '| Input | all rows | between devices | inside devices | scatter of the exponent inside | ' &
                //'smallest visible difference | verdict |', '|---|---|---|---|---|---|---|'
            do k = 1, p
                call print_trend(inputs(k), together(k), trim(verdict(together(k)%verdict)))
            end do
        end if
        turned = ''; split_ = ''
        print '(/, a, /, a, /, a)', 'Trends of one input alone, as in a plot', &
            '| Input | all rows | between devices | inside devices | scatter of the exponent inside | ' &
            //'smallest visible difference | verdict |', '|---|---|---|---|---|---|---|'
        do k = 1, p
            call find_trends(x(:, k:k), y, at, one, good)
            if (.not. good) cycle
            call device_slopes(x(:, k), y, at, discharges, slope, error, points)
            disagree = slopes_disagree(slope, error, points); text = ''
            if (disagree) text = ', DEVICES DISAGREE'
            call print_trend(inputs(k), one(1), trim(verdict(one(1)%verdict))//text)
            if (one(1)%verdict == TREND_SIGN) turned = turned//', '//trim(inputs(k))
            if (.not. disagree) cycle
            ! The clearest rise and the clearest fall
            g = maxloc(slope/max(error, tiny(1.0_dp)), 1, mask=error >= 0)
            text = trim(devices(g))//' '//number(slope(g))//' +- '//number(error(g)); split_ = split_//', '//trim(inputs(k))
            g = minloc(slope/max(error, tiny(1.0_dp)), 1, mask=error >= 0)
            print '(a)', '| | | | '//text//', '//trim(devices(g))//' '//number(slope(g))//' +- '//number(error(g)) &
                //' | | | |'
        end do
        print '(a)', ''; open_ = ''
        if (turned /= '') print '(a)', 'WARNING: a plot over all devices shows the wrong sign for the change inside a device: ' &
            //turned(3:)
        if (split_ /= '') print '(a)', 'WARNING: seen alone, devices have clear trends of opposite sign in: '//split_(3:)
        do k = 1, p
            select case (together(k)%verdict)
            case (TREND_SIGN)
                print '(a)', 'WARNING: the exponent of '//trim(inputs(k))//' has one sign between the devices and the other ' &
                    //'inside them. The law is not valid for a change in one device.'
            case (TREND_SIZE)
                print '(a)', 'WARNING: the exponent of '//trim(inputs(k))//' inside the devices differs from that between ' &
                    //'them. The law is not valid for a change in one device.'
            case (TREND_OPEN)
                open_ = open_//', '//trim(inputs(k))
            end select
        end do
        if (open_ /= '') print '(a)', 'Open: the rows cannot tell whether an exponent is the same inside the devices and ' &
            //'between them for '//open_(3:)
    end subroutine print_trends

    subroutine print_trend(name, t, text)
        character(*), intent(in) :: name, text
        type(trend_t), intent(in) :: t
        print '(a)', '| '//trim(name)//' | '//number(t%all)//' +- '//known(t%all_error)//' | '//number(t%between) &
            //' +- '//known(t%between_error)//' | '//number(t%inside)//' +- '//known(t%inside_error)//' | ' &
            //number(t%scatter)//' | '//known(merge(t%visible, -1.0_dp, t%visible < 1e3_dp))//' | '//text//' |'
    end subroutine print_trend

    function number(v) result(text)
        real(dp), intent(in) :: v
        character(:), allocatable :: text
        character(16) :: buffer
        write (buffer, '(f16.3)') v
        text = trim(adjustl(buffer))
    end function number

    function known(error) result(text)
        ! Negative errors stand for unknown ones
        real(dp), intent(in) :: error
        character(:), allocatable :: text
        text = '?'
        if (error >= 0) text = number(error)
    end function known

    subroutine print_distance()
        ! In the inputs, and in rho_*, beta, nu_*, q and the dimensionless inputs at the predicted time
        real(dp), allocatable :: matrix(:, :), z(:, :)
        character(32), allocatable :: text(:)
        integer :: k
        if (size(devices) < 3) return
        call print_warnings(x, log(values(:p)), inputs(:p), 'inputs')
        call dimensionless_map(roles(:p), inputs(:p), matrix, text, valid)
        if (.not. valid) return
        allocate (z(size(y), size(text)))
        do k = 1, size(y)
            z(k, :) = matmul(matrix, [x(k, :), y(k)])
        end do
        call print_warnings(z, matmul(matrix, [log(values(:p)), ln_tau]), text, 'dimensionless numbers')
    end subroutine print_distance

    subroutine print_warnings(z, at_point, names, kind)
        real(dp), intent(in) :: z(:, :), at_point(:)
        character(*), intent(in) :: names(:), kind
        type(distance_t) :: d
        character(:), allocatable :: text
        real(dp) :: limit
        integer :: k
        call find_distance(z, at, at_point, d)
        limit = FALSE_ALARM/size(names)
        if (d%joint) then
            print '(a, f8.1, a, es8.1)', '  '//kind//': distance^2 from the devices', d%square, &
                ', probability of a larger one', d%tail
        else
            print '(a)', '  '//kind//': too few devices for a joint distance'
        end if
        if (d%joint .and. d%tail < FALSE_ALARM) print '(a)', '  WARNING: far from the devices'
        do k = 1, size(names)
            text = ''
            if (.not. d%low(k) > -huge(limit)) text = ', factor '//number(exp(d%high(k) - at_point(k)))//' below all rows'
            if (.not. d%high(k) < huge(limit)) text = ', factor '//number(exp(at_point(k) - d%low(k)))//' above all rows'
            if (d%alone_tail(k) < limit) then
                print '(a)', '  WARNING: '//trim(names(k))//' lies '//number(d%alone(k)) &
                    //' standard deviations from the devices'//text
            else if (text /= '') then
                print '(a)', '  '//trim(names(k))//text
            end if
            if (size(names) > 1 .and. d%given_tail(k) < limit) print '(a)', '  WARNING: '//trim(names(k)) &
                //' lies '//number(d%given(k))//' standard deviations from its value in devices with the same other '//kind
        end do
        if (d%nearest_tail < 1.5_dp/(size(devices) + 1)) then
            k = maxloc(abs(d%step), 1)
            print '(a)', '  WARNING: no device is near. The nearest row is from '//trim(devices(at(d%row)))//', '// &
                number(d%nearest)//' away, most of it in '//trim(names(k))
        end if
    end subroutine print_warnings

    subroutine print_calibration(position, width)
        ! position: quantile of each device in its own prediction. width: half width of 68 %
        real(dp), intent(in) :: position(:), width(:)
        real(dp), parameter :: level(3) = [0.5_dp, 0.6827_dp, 0.95_dp]
        character(:), allocatable :: text
        real(dp) :: low, high
        integer :: k, n, hits
        n = size(position)
        print '(/, a, /, a)', '| Stated | devices inside | share | 95 % interval of the share |', '|---|---|---|---|'
        do k = 1, size(level)
            hits = count(abs(position - 0.5_dp) < level(k)/2)
            low = binomial_limit(hits, n, .true.); high = binomial_limit(hits, n, .false.)
            print '(a, f5.1, 2(a, i0), 3(a, f5.3), a)', '| ', 100*level(k), ' % | ', hits, ' of ', n, ' | ', &
                real(hits, dp)/n, ' | ', low, ' to ', high, ' |'
            if (level(k) < low .or. level(k) > high) print '(a)', 'WARNING: the intervals hold the devices '// &
                trim(merge('less', 'more', level(k) > high))//' often than stated'
        end do
        print '(/, a, /, a, 9(f4.1, a), /, a, 9(i0, a))', 'Share of devices below each quantile', &
            '| stated |', (0.1_dp*k, ' |', k=1, 9), '| devices | ', (count(position < 0.1_dp*k), ' | ', k=1, 9)
        print '(a, f5.3, a, f5.3, a)', 'largest difference from the stated share ', calibration_distance(position), &
            ', correct predictions stay below ', calibration_limit(n), ' in 95 % of the cases'
        if (calibration_distance(position) > calibration_limit(n)) &
            print '(a)', 'WARNING: the distribution of the predictions is wrong'
        print '(a, f5.3, a, f5.2)', 'mean half width of the 68 % interval ', sum(width)/n, ', a factor of ', exp(sum(width)/n)
        text = ''
        do k = 1, n
            if (abs(position(k) - 0.5_dp) < 0.475_dp) cycle
            text = text//', '//trim(devices(k))//merge(' above', ' below', position(k) > 0.5_dp)
        end do
        if (text /= '') print '(a)', 'outside of 95 %: '//text(3:)
    end subroutine print_calibration

    subroutine set_up(fit, rows, levels)
        ! levels: the rows of the levels class, device, configuration that are in use
        type(scaling_posterior_t), intent(out) :: fit
        integer, intent(in) :: rows(:)
        integer, intent(out), allocatable :: levels(:)
        type(hierarchy_level_t), allocatable :: level(:)
        type(scaling_prior_t) :: prior
        real(dp) :: covariance(p + 1, p + 1, 1)
        integer, allocatable :: number(:)
        integer :: k, i, part
        levels = pack([1, 2, 3], [class /= '', .true., configuration /= ''])
        allocate (level(size(levels)))
        do k = 1, size(levels)
            select case (levels(k))
            case (1); number = groups(rows, 1)
            case (2); number = at(rows)
            case (3); number = groups(rows, 2)
            end select
            call renumber(number)
            level(k)%at = number; level(k)%slopes = slopes(levels(k))
        end do
        prior%group = 0.5_dp*prior_scale; prior%slope = 0.5_dp*prior_scale; prior%row = 0.5_dp*prior_scale
        prior%degrees = prior_degrees; prior%exponent = prior_exponent
        number = groups(rows, 3)
        if (discharge == '') number = [integer ::]
        covariance = 0
        do i = 1, p
            covariance(i, i, 1) = share*errors(i)**2
        end do
        covariance(p + 1, p + 1, 1) = share*error_output**2
        if (shared /= '') then
            part = findloc(inputs(:p), shared, 1)
            if (part == 0) call fail('shared is no input')
            covariance(p + 1, p + 1, 1) = covariance(p + 1, p + 1, 1) + covariance(part, part, 1)
            covariance(p + 1, part, 1) = -covariance(part, part, 1)
            covariance(part, p + 1, 1) = covariance(p + 1, part, 1)
        end if
        if (any(covariance /= 0)) then
            call fit%setup(x(rows, :), y(rows), level, number, constraint, value, prior, student, covariance)
        else
            call fit%setup(x(rows, :), y(rows), level, number, constraint, value, prior, student)
        end if
        if (fit%status /= POSTERIOR_OK) call fail('the hierarchy does not fit the table')
        if (method == 'sample') then
            call fit%sample(sampling_t(chains=chains, draws=draws/chains, seed=int(seed, int64)))
        else
            call fit%approximate(draws, int(seed, int64))
        end if
    end subroutine set_up

    subroutine renumber(number)
        ! Groups 1, 2, ... in the order of their first row
        integer, intent(inout) :: number(:)
        integer :: old(size(number)), found(size(number)), k, n
        old = number; n = 0
        do k = 1, size(old)
            number(k) = findloc(found(:n), old(k), 1)
            if (number(k) > 0) cycle
            n = n + 1; found(n) = old(k); number(k) = n
        end do
    end subroutine renumber

    subroutine print_posterior()
        character(13), parameter :: names(3) = [character(13) :: 'class', 'device', 'configuration']
        type(scaling_posterior_t) :: fit
        integer, allocatable :: levels(:)
        real(dp), allocatable :: b(:, :), mean(:), variance(:), score(:), middle(:, :)
        integer :: k, l, i
        call set_up(fit, [(k, k=1, size(y))], levels)
        print '(/, a)', 'Posterior, method '//trim(method)
        call print_diagnosis(fit)
        b = fit%coefficients()
        print '(/, a, /, a)', '| Parameter | 2.5 % | 16 % | median | 84 % | 97.5 % | width/prior |', &
            '|---|---|---|---|---|---|---|'
        call print_row('ln value at the mean', b(1, :), -1.0_dp)
        do k = 1, p
            call print_row('exponent of '//inputs(k), b(k + 1, :), -1.0_dp)
        end do
        do l = 1, size(levels)
            call print_row('scatter between, '//names(levels(l)), exp(fit%theta(fit%scale_index(l, 1), :)), &
                0.5_dp*prior_scale)
            if (.not. slopes(levels(l))) cycle
            do k = 1, p
                call print_row('exponent of '//trim(inputs(k))//' between, '//names(levels(l)), &
                    exp(fit%theta(fit%scale_index(l, k + 1), :)), 0.5_dp*prior_scale)
            end do
        end do
        if (discharge /= '') call print_row('scatter between, discharge', &
            exp(fit%theta(fit%scale_index(0, 2), :)), 0.5_dp*prior_scale)
        call print_row('scatter of rows', exp(fit%theta(fit%scale_index(0, 1), :)), 0.5_dp*prior_scale)
        if (student) call print_row('degrees of freedom', 1 + exp(fit%theta(fit%scale_index(0, 3), :)), -1.0_dp)
        rewind (io)
        do
            label = ''; values = 0
            read (io, nml=point, iostat=st, iomsg=reason)
            if (st /= 0) exit
            do i = 1, 2
                call fit%predict(log(values(:p)), [(0, k=1, size(levels))], i - 1, int(seed, int64), mean, variance)
                call print_interval(trim(label)//trim(merge(', new device   ', ', one discharge', i == 1))//': ', mean, variance)
            end do
            call device_means(x, at, middle)
            if (class == '') then
                call fit%predict(log(values(:p)), [(0, k=1, size(levels))], 0, int(seed, int64), mean, variance)
                call print_widening(fit, [(0, k=1, size(levels))], middle, mean, variance)
                cycle
            end if
            ! A new device of a class in the fit
            do i = 1, maxval(fit%level(1)%at)
                call fit%predict(log(values(:p)), [i, (0, k=2, size(levels))], 0, int(seed, int64), mean, variance)
                call print_interval(trim(label)//', class of '//trim(devices(at(findloc(fit%level(1)%at, i, 1)))) &
                    //': ', mean, variance)
                call print_widening(fit, [i, (0, k=2, size(levels))], middle, mean, variance)
            end do
        end do
        allocate (score(size(devices)))
        if (leave_out) call print_devices(score, .true.)
        call print_laws()
    end subroutine print_posterior

    subroutine print_widening(fit, group, middle, mean, variance)
        ! How much of the interval comes from the distance to the data: the same device in their middle
        type(scaling_posterior_t), intent(in) :: fit
        integer, intent(in) :: group(:)
        real(dp), intent(in) :: middle(:, :), mean(:), variance(:)
        real(dp), allocatable :: m(:), v(:)
        call fit%predict(sum(middle, 1)/size(middle, 1), group, 0, int(seed, int64), m, v)
        print '(a, f5.3, a, f5.3)', '  half width of 68 %: ', half(mean, variance), &
            ', of the same kind of device in the middle of the data: ', half(m, v)
    end subroutine print_widening

    real(dp) function half(mean, variance)
        real(dp), intent(in) :: mean(:), variance(:)
        half = 0.5_dp*(mixture_quantile(mean, variance, 0.8413_dp) - mixture_quantile(mean, variance, 0.1587_dp))
    end function half

    subroutine print_interval(text, mean, variance)
        character(*), intent(in) :: text
        real(dp), intent(in) :: mean(:), variance(:)
        print '(a, es10.3, 2(a, es9.2, a, es9.2))', text, exp(mixture_quantile(mean, variance, 0.5_dp)), &
            ', 68 %: ', exp(mixture_quantile(mean, variance, 0.1587_dp)), ' to ', &
            exp(mixture_quantile(mean, variance, 0.8413_dp)), ', 95 %: ', &
            exp(mixture_quantile(mean, variance, 0.025_dp)), ' to ', exp(mixture_quantile(mean, variance, 0.975_dp))
    end subroutine print_interval

    subroutine print_row(name, v, scale)
        ! Width of the 68 % interval over that of a half-t prior with 3 degrees of freedom, 0.2160 to 1.8889
        ! scales. Near 1 the data do not identify the parameter.
        character(*), intent(in) :: name
        real(dp), intent(in) :: v(:), scale
        real(dp) :: q(5), none(size(v)), width
        none = 1e-16_dp*max(maxval(v) - minval(v), tiny(width))**2
        q = [mixture_quantile(v, none, 0.025_dp), mixture_quantile(v, none, 0.1587_dp), &
            mixture_quantile(v, none, 0.5_dp), mixture_quantile(v, none, 0.8413_dp), &
            mixture_quantile(v, none, 0.975_dp)]
        if (scale > 0 .and. prior_degrees == 3) then
            width = (q(4) - q(2))/(half_width()*scale)
            print '(a, 6(f8.3, a))', '| '//trim(name)//' | ', q(1), ' | ', q(2), ' | ', q(3), ' | ', q(4), &
                ' | ', q(5), ' | ', width, ' |'
        else
            print '(a, 5(f8.3, a))', '| '//trim(name)//' | ', q(1), ' | ', q(2), ' | ', q(3), ' | ', q(4), &
                ' | ', q(5), ' | |'
        end if
    end subroutine print_row

    pure real(dp) function half_width()
        ! Distance of the 15.87 and 84.13 % quantiles of |t| with 3 degrees of freedom, from
        ! P(|t| < r) = (2/pi) (atan(u) + u/(1 + u^2)), u = r/sqrt(3)
        real(dp) :: u(2), goal(2)
        integer :: i
        goal = [0.1587_dp, 0.8413_dp]; u = 0.5_dp
        do i = 1, 60
            u = u - (2/acos(-1.0_dp)*(atan(u) + u/(1 + u**2)) - goal)*acos(-1.0_dp)*(1 + u**2)**2/4
        end do
        half_width = sqrt(3.0_dp)*(u(2) - u(1))
    end function half_width

    subroutine print_diagnosis(fit)
        type(scaling_posterior_t), intent(in) :: fit
        print '(a, f9.3, a, f6.3, a, f5.2)', 'ln evidence (normal errors) ', fit%log_evidence, ' +- ', &
            fit%log_evidence_error, ', khat ', fit%khat
        if (method == 'sample' .and. .not. allocated(fit%rhat)) call fail('the chains did not start')
        if (method == 'sample') print '(3(i0, a), f6.4, 2(a, i0))', size(fit%theta, 2), ' draws, ', &
            fit%divergent, ' divergent, ', fit%evaluations, ' gradients, largest R-hat ', maxval(fit%rhat), &
            ', smallest effective size ', nint(minval(fit%bulk)), ', of the tails ', nint(minval(fit%tail))
        if (fit%status /= POSTERIOR_OK) call fail('the posterior is not reliable, more draws are needed')
    end subroutine print_diagnosis

    subroutine print_devices(score, show)
        ! Each device is predicted from the others as a new device, of a known class if others are in it
        real(dp), intent(out) :: score(:)
            !! ln of the predictive density of each device
        logical, intent(in) :: show
        type(scaling_posterior_t) :: fit
        integer, allocatable :: inside(:), outside(:), levels(:), group(:)
        real(dp), allocatable :: mean(:), variance(:)
        real(dp) :: measured, position, extra, place(size(devices)), width(size(devices))
        integer :: k, j, discharges
        if (show) print '(/, a, /, a)', '| Device | rows | ln measured/median | ' &
            //'68 % half width | 95 % half width | quantile | ln density |', '|---|---|---|---|---|---|---|'
        do k = 1, size(devices)
            inside = pack([(j, j=1, size(y))], at /= k); outside = pack([(j, j=1, size(y))], at == k)
            call set_up(fit, inside, levels)
            if (fit%status /= POSTERIOR_OK) call fail('no reliable posterior without '//trim(devices(k)))
            group = 0*levels
            if (class /= '') then
                j = findloc(groups(inside, 1), groups(outside(1), 1), 1)
                if (j > 0) group(1) = fit%level(1)%at(j)
            end if
            measured = sum(y(outside))/size(outside)
            call fit%predict(sum(x(outside, :), 1)/size(outside), group, 0, int(seed, int64), mean, variance)
            ! Scatter of the mean of these rows
            discharges = size(outside)
            if (discharge /= '') discharges = count([(all(groups(outside(:j - 1), 3) /= groups(outside(j), 3)), &
                j=1, size(outside))])
            do j = 1, size(mean)
                extra = exp(2*fit%theta(fit%scale_index(0, 1), j))/size(outside)
                if (discharge /= '') extra = extra + exp(2*fit%theta(fit%scale_index(0, 2), j))/discharges
                variance(j) = variance(j) + extra
            end do
            position = mixture_cdf(mean, variance, measured); place(k) = position
            width(k) = half(mean, variance)
            score(k) = mixture_log_density(mean, variance, measured)
            if (show) print '(a, i0, 5(a, f7.3), a)', '| '//trim(devices(k))//' | ', size(outside), ' | ', &
                measured - mixture_quantile(mean, variance, 0.5_dp), ' | ', &
                width(k), ' | ', &
                0.5_dp*(mixture_quantile(mean, variance, 0.975_dp) - mixture_quantile(mean, variance, 0.025_dp)), ' | ', &
                position, ' | ', score(k), ' |'
        end do
        if (.not. show) return
        print '(/, a, f7.3, a, f6.3)', 'mean ln density of left-out devices ', sum(score)/size(score), ' +- ', &
            sqrt(sum((score - sum(score)/size(score))**2)/size(score)/(size(score) - 1))
        call print_calibration(place, width)
    end subroutine print_devices

    subroutine print_laws()
        type(scaling_posterior_t) :: fit
        real(dp), allocatable :: score(:, :), gain(:), weight(:, :), other(:, :), average(:), best(:)
        real(dp) :: evidence(64), error(64)
        character(32) :: names(64)
        integer, allocatable :: levels(:)
        integer :: laws, k, i, n
        logical :: good
        laws = 0; n = size(devices); rewind (io); allocate (score(n, 64))
        do
            name = ''; free = -1; exponents = huge(exponents)
            read (io, nml=law, iostat=st, iomsg=reason)
            if (is_iostat_end(st)) exit
            if (st /= 0) call fail('namelist law: '//trim(reason))
            laws = laws + 1; names(laws) = name
            call set_constraint()
            do k = 1, p
                if (.not. exponents(k) < huge(1.0_dp)) cycle
                constraint = reshape([transpose(constraint), [(merge(1.0_dp, 0.0_dp, i == k), i=1, p)]], &
                    [size(value) + 1, p], order=[2, 1])
                value = [value, exponents(k)]
            end do
            call set_up(fit, [(k, k=1, size(y))], levels)
            if (fit%status /= POSTERIOR_OK) call fail('no reliable posterior of the law '//trim(name))
            evidence(laws) = fit%log_evidence; error(laws) = fit%log_evidence_error
            if (method == 'sample') then
                call bridge_evidence(fit, chains, int(seed, int64), evidence(laws), error(laws), good)
                if (.not. good) call fail('no marginal likelihood of '//trim(name))
            end if
            call print_devices(score(:, laws), .false.)
        end do
        if (laws == 0) return
        allocate (weight(laws, 2), other(n - 1, laws))
        print '(/, a)', 'ln density of each device left out'
        print '(*(a))', '| Device | ', (trim(names(k))//' | ', k=1, laws)
        print '(*(a))', '|---', ('|---', k=1, laws), '|'
        do i = 1, n
            print '(a, *(f8.4, a))', '| '//trim(devices(i))//' | ', (score(i, k), ' | ', k=1, laws)
        end do
        weight(:, 1) = stacking_weights(score(:, :laws))
        weight(:, 2) = pseudo_weights(score(:, :laws), 20000, int(seed, int64))
        print '(/, a, /, a)', '| Law | mean ln density | minus that of the first law | ' &
            //'stacking | pseudo weight | ln marginal likelihood |', '|---|---|---|---|---|---|'
        do k = 1, laws
            gain = score(:, k) - score(:, 1)
            print '(a, f7.3, 2(a, f6.3), 2(a, f6.3), a, f10.3, a, f6.3, a)', '| '//trim(names(k))//' | ', &
                sum(score(:, k))/n, ' | ', sum(gain)/n, ' +- ', sqrt(sum((gain - sum(gain)/n)**2)/n/(n - 1)), &
                ' | ', weight(k, 1), ' | ', weight(k, 2), ' | ', evidence(k), ' +- ', error(k), ' |'
        end do
        ! The weights for one device come from the scores of the others. Choosing one law by them is compared.
        allocate (average(n), best(n))
        do i = 1, n
            other(:i - 1, :) = score(:i - 1, :laws); other(i:, :) = score(i + 1:, :laws)
            average(i) = log(sum(stacking_weights(other)*exp(score(i, :laws))))
            best(i) = score(i, maxloc(sum(other, 1), 1))
        end do
        do k = 1, 2
            gain = merge(average, best, k == 1) - score(:, 1)
            print '(a, f7.3, 2(a, f6.3))', merge('stacked laws, weights without the device ', &
                'best law, chosen without the device      ', k == 1), sum(merge(average, best, k == 1))/n, &
                ', minus the first law ', sum(gain)/n, ' +- ', sqrt(sum((gain - sum(gain)/n)**2)/n/(n - 1))
        end do
    end subroutine print_laws
end program scaling_law
