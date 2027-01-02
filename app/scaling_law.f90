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
!!
!! With the roles elongation, aspect and mass beside those above, the exponents are printed for the dimensionless
!! variables rho, beta, nu and q too. belief (any number): `exponent` of one of them, or of the size at
!! fixed values of them (length), `mean` and `width` of its normal prior. scan: `exponent`, its `value` and
!! `error` from experiments in the device `device`. The mean over the scans is a belief, and the scans of a
!! device are dropped when this device is predicted. `laws` of both: names of &law to which it applies, blank for
!! all. `scan_wide` in hierarchy: the scatter between the scans adds to the error of their mean.
!!
!! calculation (optional): `column` holds a calculated output, `changes` the changes of its ln by one
!! standard deviation of each uncertain input of the calculation. A law with `calculated` = T starts from it instead of a
!! power law: ln output = ln column + level + (sum of changes times normal numbers, if `uncertain`) + `discrepancy`:
!! none, linear (normal exponents of rho, beta, nu, q, elongation and inverse aspect ratio, 0 +- 0.3, with the calculated temperature) or
!! process (Gaussian process in them, averaged over `amplitudes` and `lengths`). point then needs `calculated`:
!! column and changes. The process is a sum of functions that leave the part `rest_variance`
!! of its variance at the rows, default 0.01, or of `features` ones, default 2000.
program scaling_law
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    use fortinfer_weights, only: stacking_weights, pseudo_weights
    use fortinfer_mixture, only: mixture_log_density, mixture_cdf, mixture_quantile
    use milca_scaling_diagnosis, only: trend_t, distance_t, find_trends, device_slopes, slopes_disagree, &
        find_distance, dimensionless_map, device_means, FALSE_ALARM, TREND_AGREES, TREND_OPEN, TREND_SIZE, TREND_SIGN
    use fortinfer_tails, only: binomial_limit, calibration_distance, calibration_limit
    use fortinfer_random_effects, only: random_effects_t, RANDOM_EFFECTS_OK
    use milca_scaling_law, only: similarity_constraint
    use fortinfer_hierarchy, only: hierarchy_evidence, hierarchy_t, hierarchy_level_t, hierarchy_prior_t, &
        sampling_t, POSTERIOR_OK
    use fortinfer_process, only: process_features_t
    use milca_scaling_variables, only: scaling_variables_t, scan_mean, variable_name
    implicit none
    integer, parameter :: most = 16
    type(random_effects_t) :: fitted
    character(1024) :: path, file
    character(256) :: reason
    character(32) :: device, output, inputs(most), roles(most), name, label
    character(32), allocatable :: devices(:)
    real(dp), allocatable :: x(:, :), y(:), constraint(:, :), value(:)
    integer, allocatable :: at(:), groups(:, :)
    character(32) :: class, configuration, discharge, method, shared
    logical :: slopes(3), student, leave_out, bayes, scan_wide
    type :: statement_t
        !! A belief, or a scan if device is not blank
        character(32) :: device = '', laws(8) = ''
        integer :: exponent = 0
        real(dp) :: mean = 0, width = 0
    end type statement_t
    type(statement_t), allocatable :: statements(:)
    type(scaling_variables_t) :: variables
    character(32) :: current = ''
    type :: design_t
        !! The law as ln output = offset + design b with the priors b_i = 0 +- width_i. amplitude^2 rest is the
        !! variance of a row that the features of the Gaussian process leave
        real(dp), allocatable :: design(:, :), offset(:), width(:), rest(:)
        real(dp) :: amplitude = 0
        logical :: power = .true.
        type(process_features_t) :: process
    end type design_t
    type :: fit_t
        type(hierarchy_t) :: fit
    end type fit_t
    type :: mode_t
        real(dp), allocatable :: at(:)
        real(dp) :: log_evidence = 0
            !! Of the normal approximation
    end type mode_t
    type :: draws_t
        real(dp), allocatable :: mean(:), variance(:)
        real(dp) :: log_evidence = 0
    end type draws_t
    type(design_t), allocatable :: designs(:)
    type(mode_t), allocatable :: modes(:, :)
        !! modes(design, device left out), device 0: none. Not for the sampler, nor with statements, whose priors
        !! follow from a fit before
    character(32) :: column_of_mean = '', changes(20) = '', discrepancy
    real(dp) :: amplitudes(8) = 0, lengths(8) = 0, calculated_point(21)
    real(dp), allocatable :: extra(:, :), middle(:), spread_of(:)
    integer :: extras = 0, features = 2000
    real(dp) :: rest_variance = 0.01_dp
    logical :: calculated, uncertain
    real(dp) :: errors(most), error_output, share, prior_scale, prior_degrees, prior_exponent
    integer :: draws, chains, seed
    real(dp) :: factor, exponents(most), values(most), ln_tau, sigma
    integer :: free, p, i, io, st, skipped
    logical :: valid
    namelist /data/ file, device, output, inputs, roles, free
    namelist /published/ name, factor, exponents
    namelist /law/ name, free, exponents, calculated, uncertain, discrepancy
    namelist /hierarchy/ class, configuration, discharge, slopes, student, method, errors, error_output, &
        shared, share, prior_scale, prior_degrees, prior_exponent, leave_out, draws, chains, seed, scan_wide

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
    draws = 4000; chains = 4; seed = 1; scan_wide = .false.
    rewind (io)
    read (io, nml=hierarchy, iostat=st, iomsg=reason); bayes = st == 0
    if (st /= 0 .and. .not. is_iostat_end(st)) call fail('namelist hierarchy: '//trim(reason))
    if (student .and. method /= 'sample') call fail("student needs method = 'sample'")
    call read_calculation()
    call read_table()
    call variables%setup(roles(:p))
    call power_law()
    call read_statements()
    call set_constraint()
    call fitted%fit(x, y, at, constraint, value)
    if (fitted%status /= RANDOM_EFFECTS_OK) call fail('the inputs do not determine the exponents')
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

    subroutine read_statements()
        character(32) :: exponent, laws(8), device
        real(dp) :: mean, width, value, error
        integer :: pass
        namelist /belief/ exponent, mean, width, laws
        namelist /scan/ device, exponent, value, error, laws
        allocate (statements(0))
        do pass = 1, 2
            rewind (io)
            do
                exponent = ''; mean = 0; width = 0; laws = ''; device = ''; value = 0; error = 0
                if (pass == 1) read (io, nml=belief, iostat=st, iomsg=reason)
                if (pass == 2) read (io, nml=scan, iostat=st, iomsg=reason)
                if (is_iostat_end(st)) exit
                if (st /= 0) call fail('namelist belief or scan: '//trim(reason))
                if (pass == 2) then
                    mean = value; width = error
                    if (device == '') call fail('scan without device')
                end if
                statements = [statements, statement_t(device, laws, findloc(variable_name, exponent(:8), 1), mean, width)]
                if (statements(size(statements))%exponent == 0 .or. .not. width > 0) &
                    call fail('belief or scan needs a known exponent and a positive error')
            end do
        end do
        if (size(statements) > 0 .and. .not. variables%valid) &
            call fail('belief needs the roles current, field, density, power and size')
    end subroutine read_statements

    subroutine read_calculation()
        character(32) :: column
        namelist /calculation/ column, changes, amplitudes, lengths, features, rest_variance
        column = ''
        rewind (io)
        read (io, nml=calculation, iostat=st, iomsg=reason)
        if (is_iostat_end(st)) return
        if (st /= 0) call fail('namelist calculation: '//trim(reason))
        column_of_mean = column; extras = 1 + count(changes /= '')
    end subroutine read_calculation

    logical function read_point()
        ! The next point of the file, with its calculated values if there are any
        real(dp) :: calculated(size(calculated_point))
        namelist /point/ label, values, calculated
        label = ''; values = 0; calculated = 0
        read (io, nml=point, iostat=st, iomsg=reason)
        read_point = .not. is_iostat_end(st)
        if (.not. read_point) return
        if (st /= 0 .or. .not. all(values(:p) > 0)) call fail('namelist point: '//trim(reason))
        calculated_point = calculated
    end function read_point

    subroutine power_law()
        if (allocated(designs)) deallocate (designs)
        allocate (designs(1))
        designs(1)%design = x; designs(1)%offset = 0*y; designs(1)%rest = 0*y
        designs(1)%width = spread(prior_exponent, 1, p)
    end subroutine power_law

    subroutine calculated_law()
        ! One design for each amplitude and length of the Gaussian process, otherwise one
        real(dp), allocatable :: d(:, :), phi(:)
        integer :: i, k, c, lengths_used, shape(2)
        if (extras == 0) call fail('calculated needs the namelist calculation')
        shape = [findloc(roles, 'elongation', 1), findloc(roles, 'aspect', 1)]
        if (.not. variables%valid .or. any(shape == 0)) call fail('calculated needs all roles')
        d = reshape([variables%values(x, extra(:, 1)), x(:, shape)], [size(y), 6])
        middle = sum(d, 1)/size(y)
        d = d - spread(middle, 1, size(y)); spread_of = sqrt(sum(d**2, 1)/size(y))
        d = d/spread(spread_of, 1, size(y))
        deallocate (designs); lengths_used = count(lengths > 0)
        allocate (designs(merge(max(1, lengths_used*count(amplitudes > 0)), 1, discrepancy == 'process')))
        do c = 1, size(designs)
            associate (now => designs(c))
                now%power = .false.; now%offset = extra(:, 1); now%rest = 0*y
                ! The devices differ in their own trends with the inputs, which have no common exponent
                now%width = [spread(0.0_dp, 1, p), spread(merge(1.0_dp, 0.0_dp, uncertain), 1, extras - 1)]
                select case (discrepancy)
                case ('linear')
                    now%design = reshape([x, extra(:, 2:), d*spread(spread_of, 1, size(y))], [size(y), p + extras + 5])
                    now%width = [now%width, spread(0.3_dp, 1, 6)]
                case ('process')
                    if (lengths_used == 0 .or. .not. any(amplitudes > 0)) call fail('amplitudes and lengths are missing')
                    i = 1 + mod(c - 1, lengths_used); now%amplitude = amplitudes(1 + (c - 1)/lengths_used)
                    if (c <= lengths_used) then
                        call now%process%setup(d, spread(lengths(i), 1, 6), rest_variance, features)
                        print '(a, f4.1, a, i0, a, f6.4)', 'length ', lengths(i), ': ', &
                            size(now%process%points, 2), ' features, variance left over that of the process ', now%process%left
                    else
                        now%process = designs(i)%process
                    end if
                    allocate (phi(size(now%process%points, 2)), now%design(size(y), p + extras - 1 + size(now%process%points, 2)))
                    do k = 1, size(y)
                        call now%process%features(d(k, :), phi, now%rest(k))
                        now%design(k, :) = [x(k, :), extra(k, 2:), phi]
                    end do
                    now%width = [now%width, spread(now%amplitude, 1, size(phi))]
                    deallocate (phi)
                case ('none', '')
                    now%design = reshape([x, extra(:, 2:)], [size(y), p + extras - 1])
                case default
                    call fail('unknown discrepancy '//trim(discrepancy))
                end select
            end associate
        end do
    end subroutine calculated_law

    subroutine point_design(c, row, offset, rest)
        ! The plasma of the last namelist point as a row of design c
        integer, intent(in) :: c
        real(dp), intent(out), allocatable :: row(:)
        real(dp), intent(out) :: offset, rest
        real(dp) :: d(6), v(1, 4)
        row = log(values(:p)); offset = 0; rest = 0
        if (designs(c)%power) return
        if (.not. calculated_point(1) > 0) call fail('point needs calculated')
        offset = log(calculated_point(1))
        v = variables%values(reshape(row, [1, p]), [offset])
        d = [v(1, :), row(findloc(roles, 'elongation', 1)), row(findloc(roles, 'aspect', 1))] - middle
        row = [row, calculated_point(2:extras)]
        if (size(designs(c)%width) == size(row)) return
        if (designs(c)%amplitude > 0) then
            block
                real(dp) :: phi(size(designs(c)%process%points, 2))
                call designs(c)%process%features(d/spread_of, phi, rest)
                row = [row, phi]
            end block
        else
            row = [row, d]
        end if
    end subroutine point_design

    subroutine join(parts, mean, variance)
        ! Draws of the average over the designs, with equal prior weights
        type(draws_t), intent(in) :: parts(:)
        real(dp), intent(out), allocatable :: mean(:), variance(:)
        real(dp) :: w(size(parts))
        integer :: c, n
        w = exp(parts%log_evidence - maxval(parts%log_evidence)); w = w/sum(w)
        mean = [real(dp) ::]; variance = [real(dp) ::]
        do c = 1, size(parts)
            n = nint(w(c)*size(parts(c)%mean))
            mean = [mean, parts(c)%mean(:n)]; variance = [variance, parts(c)%variance(:n)]
        end do
    end subroutine join

    subroutine set_constraint()
        character(32) :: part(p)
        if (free < 0) then
            constraint = reshape([real(dp) ::], [0, p]); value = [real(dp) ::]
        else
            ! The shape and the ion mass do not enter the constraint
            part = roles(:p)
            where (part == 'elongation' .or. part == 'aspect' .or. part == 'mass') part = ''
            call similarity_constraint(part, free, constraint, value, valid)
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
        do k = 1, extras
            if (k == 1) column = [column, findloc(cell, column_of_mean, 1)]
            if (k > 1) column = [column, findloc(cell, changes(k - 1), 1)]
            if (column(size(column)) == 0) call fail('a column of calculation is missing')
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
                if (extras == 0) cycle
                part = cell(column(i + 1:)); read (part, *, iostat=st) extra(n, :)
                if (st /= 0 .or. .not. extra(n, 1) > 0) call fail('a calculated value is missing')
                extra(n, 1) = log(extra(n, 1))
            end do
            if (pass == 2) exit
            allocate (x(n, p), y(n), at(n), names(n, 3), groups(n, 3), extra(n, extras))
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
        type(random_effects_t) :: other
        logical :: inside(size(y))
        real(dp) :: guess(size(y)), error(size(y)), ratio(size(devices)), measured, spread_
        integer :: k, j, rows
        print '(/, a, /, a)', '| Device | rows | ln measured/predicted | expected error | rms |', &
            '|---|---|---|---|---|'
        do k = 1, size(devices)
            inside = at /= k; rows = count(.not. inside)
            call other%fit(x(pack([(j, j=1, size(y))], inside), :), pack(y, inside), &
                pack(merge(at - 1, at, at > k), inside), constraint, value)
            if (other%status /= RANDOM_EFFECTS_OK) call fail('no fit without '//trim(devices(k)))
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
        do while (read_point())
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

    subroutine believed(without, exponent, mean, width)
        ! The priors of the current law. without: a device whose scans do not count
        character(*), intent(in) :: without
        integer, intent(out), allocatable :: exponent(:)
        real(dp), intent(out), allocatable :: mean(:), width(:)
        logical :: counts(size(statements))
        real(dp) :: m, w, scatter
        integer :: k
        do k = 1, size(statements)
            counts(k) = all(statements(k)%laws == '') .or. any(statements(k)%laws == current .and. current /= '')
            if (without /= '') counts(k) = counts(k) .and. statements(k)%device /= without
        end do
        associate (own => counts .and. statements%device == '')
            exponent = pack(statements%exponent, own); mean = pack(statements%mean, own)
            width = pack(statements%width, own)
        end associate
        do k = 1, size(variable_name)
            associate (scans => counts .and. statements%device /= '' .and. statements%exponent == k)
                if (.not. any(scans)) cycle
                call scan_mean(pack(statements%mean, scans), pack(statements%width, scans), 0.5_dp*prior_scale, &
                    m, w, scatter)
            end associate
            if (scan_wide) w = sqrt(w**2 + scatter**2)
            exponent = [exponent, k]; mean = [mean, m]; width = [width, w]
        end do
    end subroutine believed

    subroutine set_up(fit, rows, levels, without, which, only_mode, start)
        ! levels: the rows of the levels class, device, configuration that are in use
        type(hierarchy_t), intent(out) :: fit
        integer, intent(in) :: rows(:)
        integer, intent(out), allocatable :: levels(:)
        character(*), intent(in), optional :: without
        integer, intent(in), optional :: which
            !! One of designs, default 1
        logical, intent(in), optional :: only_mode
            !! The evidence of the normal approximation at the mode, without draws
        real(dp), intent(in), optional :: start(:)
            !! The mode, if known
        type(hierarchy_level_t), allocatable :: level(:)
        real(dp), allocatable :: design(:, :), ln_y(:), bound(:, :)
        integer, allocatable :: exponent(:)
        real(dp), allocatable :: mean(:), width(:), b(:, :), at_b(:)
        integer :: pass, passes
        logical :: good
        type(hierarchy_prior_t) :: prior
        real(dp) :: covariance(p + 1, p + 1, 1)
        integer, allocatable :: number(:)
        integer :: k, i, part, c
        c = 1
        if (present(which)) c = which
        design = designs(c)%design(rows, :); ln_y = y(rows) - designs(c)%offset(rows)
        prior%widths = designs(c)%width
        allocate (bound(size(value), size(design, 2))); bound = 0
        if (designs(c)%power) bound = constraint
        levels = pack([1, 2, 3], [class /= '', .true., configuration /= ''])
        allocate (level(size(levels)))
        do k = 1, size(levels)
            select case (levels(k))
            case (1); number = groups(rows, 1)
            case (2); number = at(rows)
            case (3); number = groups(rows, 2)
            end select
            call renumber(number)
            level(k)%at = number; level(k)%slopes = slopes(levels(k)); level(k)%only = [(i, i=1, p)]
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
        exponent = [integer ::]
        if (size(statements) > 0 .and. designs(c)%power) then
            if (present(without)) then
                call believed(without, exponent, mean, width)
            else
                call believed('', exponent, mean, width)
            end if
        end if
        ! A statement about a dimensionless exponent is linear in those of the inputs only about one law,
        ! here the mean of the fit before. The first one holds no statement.
        passes = merge(4, 1, size(exponent) > 0)
        do pass = 1, passes
            if (pass > 1) then
                b = fit%coefficients(); at_b = sum(b(2:, :), 2)/size(b, 2)
                if (.not. allocated(prior%known)) allocate (prior%known(size(exponent), p), &
                    prior%known_value(size(exponent)), prior%known_width(size(exponent)))
                do k = 1, size(exponent)
                    call variables%believe(exponent(k), mean(k), width(k), at_b, prior%known(k, :), &
                        prior%known_value(k), prior%known_width(k), good)
                    if (.not. good) call fail('the law has no form in dimensionless variables')
                end do
            end if
            if (any(covariance /= 0)) then
                if (.not. designs(c)%power) call fail('a calculated mean with errors of the inputs is not available')
                call fit%setup(design, ln_y, level, number, bound, value, prior, student, covariance)
            else if (designs(c)%power) then
                call fit%setup(design, ln_y, level, number, bound, value, prior, student)
            else
                call fit%setup(design, ln_y, level, number, bound(:0, :), value(:0), prior, student)
            end if
            if (fit%status /= POSTERIOR_OK) call fail('the hierarchy does not fit the table')
            if (pass < passes) call fit%approximate(1000, int(seed, int64))
        end do
        if (present(only_mode)) then
            call fit%approximate(0, int(seed, int64))
        else if (method == 'sample') then
            call fit%sample(sampling_t(chains=chains, draws=draws/chains, seed=int(seed, int64)))
        else
            call fit%approximate(draws, int(seed, int64), start)
        end if
    end subroutine set_up

    subroutine find_modes()
        type(hierarchy_t) :: fit
        integer, allocatable :: levels(:)
        logical :: good
        integer :: k, c, j
        if (allocated(modes)) deallocate (modes)
        if (method == 'sample' .or. size(statements) > 0) return
        allocate (modes(size(designs), 0:size(devices))); good = .true.
        !$omp parallel do collapse(2) private(fit, levels, j) reduction(.and.: good) schedule(dynamic)
        do k = 0, size(devices)
            do c = 1, size(designs)
                call set_up(fit, pack([(j, j=1, size(y))], at /= k), levels, which=c, only_mode=.true.)
                good = good .and. fit%status == POSTERIOR_OK
                if (fit%status == POSTERIOR_OK) modes(c, k) = mode_t(fit%mode, fit%log_evidence)
            end do
        end do
        !$omp end parallel do
        if (.not. good) call fail('no maximum of the density with or without one of the devices')
    end subroutine find_modes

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
        type(fit_t) :: fits(1)
        integer, allocatable :: levels(:)
        real(dp), allocatable :: b(:, :), score(:)
        integer :: k, l
        associate (fit => fits(1)%fit)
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
        if (variables%valid) call print_dimensionless(b(2:, :))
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
        end associate
        call print_predictions(fits, levels)
        allocate (score(size(devices)))
        if (leave_out) call print_devices(score, .true.)
        call print_laws()
    end subroutine print_posterior

    subroutine print_predictions(fits, levels)
        type(fit_t), intent(in) :: fits(:)
            !! One for each design
        integer, intent(in) :: levels(:)
        real(dp), allocatable :: mean(:), variance(:), middle(:, :)
        integer :: k, i
        logical :: plain
        ! A calculated mean has no value in the middle of the data
        plain = designs(1)%power
        rewind (io)
        do while (read_point())
            do i = 1, 2
                call at_point(fits, [(0, k=1, size(levels))], i - 1, mean, variance)
                call print_interval(trim(label)//trim(merge(', new device   ', ', one discharge', i == 1))//': ', mean, variance)
            end do
            call device_means(x, at, middle)
            if (class == '') then
                call at_point(fits, [(0, k=1, size(levels))], 0, mean, variance)
                if (plain) call print_widening(fits(1)%fit, [(0, k=1, size(levels))], middle, mean, variance)
                cycle
            end if
            ! A new device of a class in the fit
            do i = 1, maxval(fits(1)%fit%level(1)%at)
                call at_point(fits, [i, (0, k=2, size(levels))], 0, mean, variance)
                call print_interval(trim(label)//', class of ' &
                    //trim(devices(at(findloc(fits(1)%fit%level(1)%at, i, 1))))//': ', mean, variance)
                if (plain) call print_widening(fits(1)%fit, [i, (0, k=2, size(levels))], middle, mean, variance)
            end do
        end do
    end subroutine print_predictions

    subroutine at_point(fits, group, rows, mean, variance)
        ! Draws for the plasma of the last namelist point
        type(fit_t), intent(in) :: fits(:)
        integer, intent(in) :: group(:), rows
        real(dp), intent(out), allocatable :: mean(:), variance(:)
        type(draws_t) :: parts(size(fits))
        real(dp), allocatable :: row(:)
        real(dp) :: offset, rest
        integer :: c
        do c = 1, size(fits)
            call point_design(c, row, offset, rest)
            call fits(c)%fit%predict(row, group, rows, int(seed, int64), parts(c)%mean, parts(c)%variance)
            parts(c)%mean = parts(c)%mean + offset
            parts(c)%variance = parts(c)%variance + designs(c)%amplitude**2*rest
            parts(c)%log_evidence = fits(c)%fit%log_evidence
        end do
        call join(parts, mean, variance)
    end subroutine at_point

    subroutine print_dimensionless(b)
        !! Draws of the exponents, turned into those of the dimensionless variables one by one, and the
        !! standard deviations that the derivative at their mean gives. Statements were linear in the fit: the
        !! draws are weighted with their exact form, and the change that this makes is printed.
        real(dp), intent(in) :: b(:, :)
        real(dp) :: u(p, size(b, 2)), derivative(p, p), centre(p), covariance(p, p), deviation(p), ln_w(size(b, 2))
        real(dp) :: at_mean(p), known(p), goal, scatter
        real(dp), allocatable :: mean(:), width(:), w(:)
        integer, allocatable :: exponent(:)
        integer :: k, i, n
        logical :: good
        n = size(b, 2); centre = sum(b, 2)/n
        call variables%dimensionless(centre, at_mean, derivative, good)
        do k = 1, n
            if (good) call variables%dimensionless(b(:, k), u(:, k), good=good)
        end do
        if (.not. good) return
        covariance = matmul(b - spread(centre, 2, n), transpose(b - spread(centre, 2, n)))/(n - 1)
        covariance = matmul(derivative, matmul(covariance, transpose(derivative)))
        do k = 1, 5 + size(variables%shape)
            if (k <= 5) then
                call print_row('tau field, exponent of '//variable_name(k), u(k, :), -1.0_dp)
            else
                call print_row('tau field, exponent of '//inputs(variables%shape(k - 5)), u(k, :), -1.0_dp)
            end if
            deviation(k) = sqrt(max(0.0_dp, covariance(k, k)))
        end do
        print '(a, *(f7.3))', 'their standard deviations by the derivative at the mean ', deviation(:5)
        allocate (exponent(0))
        if (size(statements) > 0) call believed('', exponent, mean, width)
        if (size(exponent) == 0) return
        ln_w = 0
        do i = 1, size(exponent)
            call variables%believe(exponent(i), mean(i), width(i), centre, known, goal, scatter, good)
            ln_w = ln_w + 0.5_dp*((matmul(known, b) - goal)/scatter)**2 - 0.5_dp*((u(exponent(i), :) - mean(i))/width(i))**2
            print '(a, f7.3, a, f6.3)', 'prior of the exponent of '//variable_name(exponent(i)), mean(i), ' +- ', width(i)
        end do
        w = exp(ln_w - maxval(ln_w)); w = w/sum(w)
        print '(a, f6.3, a, *(f7.3))', 'exact statements: effective share of the draws ', 1/sum(w**2)/n, &
            ', change of the means over their errors ', (matmul(u(:4, :), w) - sum(u(:4, :), 2)/n)/deviation(:4)
    end subroutine print_dimensionless

    subroutine print_widening(fit, group, middle, mean, variance)
        ! How much of the interval comes from the distance to the data: the same device in their middle
        type(hierarchy_t), intent(in) :: fit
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
        type(hierarchy_t), intent(in) :: fit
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
        type(hierarchy_t) :: fit
        integer, allocatable :: inside(:), outside(:), levels(:), group(:)
        real(dp), allocatable :: mean(:), variance(:)
        ! Designs whose evidence is smaller by this factor get no draws, exp(-30) = 1e-13 of all
        real(dp), parameter :: negligible = 30
        real(dp) :: measured, position, place(size(devices)), width(size(devices))
        type(draws_t) :: parts(size(designs))
        integer :: k, j, c, discharges
        if (show) print '(/, a, /, a)', '| Device | rows | ln measured/median | ' &
            //'68 % half width | 95 % half width | quantile | ln density |', '|---|---|---|---|---|---|---|'
        do k = 1, size(devices)
            inside = pack([(j, j=1, size(y))], at /= k); outside = pack([(j, j=1, size(y))], at == k)
            measured = sum(y(outside))/size(outside)
            discharges = size(outside)
            if (discharge /= '') discharges = count([(all(groups(outside(:j - 1), 3) /= groups(outside(j), 3)), &
                j=1, size(outside))])
            do c = 1, size(designs)
                if (allocated(modes)) then
                    parts(c)%log_evidence = modes(c, k)%log_evidence; parts(c)%mean = [real(dp) ::]; parts(c)%variance = [real(dp) ::]
                    if (modes(c, k)%log_evidence < maxval([(modes(j, k)%log_evidence, j=1, size(designs))]) - negligible) cycle
                    call set_up(fit, inside, levels, trim(devices(k)), c, start=modes(c, k)%at)
                else
                    call set_up(fit, inside, levels, trim(devices(k)), c)
                end if
                if (fit%status /= POSTERIOR_OK) call fail('no reliable posterior without '//trim(devices(k)))
                group = 0*levels
                if (class /= '') then
                    j = findloc(groups(inside, 1), groups(outside(1), 1), 1)
                    if (j > 0) group(1) = fit%level(1)%at(j)
                end if
                associate (now => designs(c))
                    ! With the scatter of the mean of these rows
                    call fit%predict(sum(now%design(outside, :), 1)/size(outside), group, size(outside), int(seed, int64), &
                        parts(c)%mean, parts(c)%variance, discharges)
                    parts(c)%mean = parts(c)%mean + sum(now%offset(outside))/size(outside)
                    parts(c)%variance = parts(c)%variance + now%amplitude**2*sum(now%rest(outside))/size(outside)
                    parts(c)%log_evidence = fit%log_evidence
                end associate
            end do
            call join(parts, mean, variance)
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
        type(fit_t), allocatable :: fits(:)
        real(dp), allocatable :: score(:, :), gain(:), weight(:, :), other(:, :), average(:), best(:), b(:, :)
        real(dp) :: evidence(64), error(64)
        character(32) :: names(64)
        integer, allocatable :: levels(:)
        integer :: laws, k, i, n
        logical :: good
        laws = 0; n = size(devices); allocate (score(n, 64))
        do
            ! The namelists of the points are read between the laws
            rewind (io)
            do k = 0, laws
                name = ''; free = -1; exponents = huge(exponents)
                calculated = .false.; uncertain = .false.; discrepancy = 'none'
                read (io, nml=law, iostat=st, iomsg=reason)
                if (st /= 0) exit
            end do
            if (is_iostat_end(st)) exit
            if (st /= 0) call fail('namelist law: '//trim(reason))
            laws = laws + 1; names(laws) = name; current = name
            call set_constraint()
            do k = 1, p
                if (.not. exponents(k) < huge(1.0_dp)) cycle
                constraint = reshape([transpose(constraint), [(merge(1.0_dp, 0.0_dp, i == k), i=1, p)]], &
                    [size(value) + 1, p], order=[2, 1])
                value = [value, exponents(k)]
            end do
            print '(/, a)', 'Law '//trim(name)
            call power_law()
            if (calculated) call calculated_law()
            if (allocated(fits)) deallocate (fits)
            allocate (fits(size(designs)))
            call find_modes()
            do k = 1, size(designs)
                associate (fit => fits(k)%fit)
                    if (allocated(modes)) then
                        call set_up(fit, [(i, i=1, size(y))], levels, which=k, start=modes(k, 0)%at)
                    else
                        call set_up(fit, [(i, i=1, size(y))], levels, which=k)
                    end if
                    if (fit%status /= POSTERIOR_OK) call fail('no reliable posterior of the law '//trim(name))
                    if (method == 'sample') then
                        call hierarchy_evidence(fit, chains, int(seed, int64), fit%log_evidence, fit%log_evidence_error, good)
                        if (.not. good) call fail('no marginal likelihood of '//trim(name))
                    end if
                    if (size(designs) > 1) print '(a, 2f6.2, a, f10.3)', 'amplitude, length ', designs(k)%amplitude, &
                        designs(k)%process%length(1), ', ln marginal likelihood ', fit%log_evidence
                end associate
            end do
            evidence(laws) = maxval([(fits(k)%fit%log_evidence, k=1, size(fits))])
            evidence(laws) = evidence(laws) + log(sum([(exp(fits(k)%fit%log_evidence - evidence(laws)), &
                k=1, size(fits))])/size(fits))
            error(laws) = maxval([(fits(k)%fit%log_evidence_error, k=1, size(fits))])
            b = fits(1)%fit%coefficients()
            if (variables%valid .and. designs(1)%power) call print_dimensionless(b(2:, :))
            if (.not. designs(1)%power) then
                do k = 1, extras - 1
                    if (uncertain) call print_row('change '//changes(k), b(p + 1 + k, :), -1.0_dp)
                end do
                if (discrepancy == 'linear') then
                    do k = 1, 6
                        associate (names => [character(10) :: variable_name(:4), 'elongation', 'aspect'])
                            call print_row('discrepancy, exponent of '//names(k), b(p + extras + k, :), -1.0_dp)
                        end associate
                    end do
                end if
            end if
            call print_row('ln of the level at the mean', b(1, :), -1.0_dp)
            call print_row('scatter between, device', exp(fits(1)%fit%theta(fits(1)%fit%scale_index( &
                merge(2, 1, class /= ''), 1), :)), 0.5_dp*prior_scale)
            call print_predictions(fits, levels)
            call print_devices(score(:, laws), .true.)
        end do
        current = ''
        if (allocated(modes)) deallocate (modes)
        call power_law()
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
