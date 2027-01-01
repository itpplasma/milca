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
        end do
    end subroutine print_points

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
        real(dp), allocatable :: b(:, :), mean(:), variance(:), score(:)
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
            if (class == '') cycle
            ! A new device of a class in the fit
            do i = 1, maxval(fit%level(1)%at)
                call fit%predict(log(values(:p)), [i, (0, k=2, size(levels))], 0, int(seed, int64), mean, variance)
                call print_interval(trim(label)//', class of '//trim(devices(at(findloc(fit%level(1)%at, i, 1)))) &
                    //': ', mean, variance)
            end do
        end do
        allocate (score(size(devices)))
        if (leave_out) call print_devices(score, .true.)
        call print_laws()
    end subroutine print_posterior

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
        real(dp) :: measured, position, extra
        integer :: k, j, covered(2), discharges
        if (show) print '(/, a, /, a)', '| Device | rows | ln measured/median | ' &
            //'68 % half width | 95 % half width | quantile | ln density |', '|---|---|---|---|---|---|---|'
        covered = 0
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
            position = mixture_cdf(mean, variance, measured)
            score(k) = mixture_log_density(mean, variance, measured)
            covered = covered + merge(1, 0, abs(position - 0.5_dp) < [0.3413_dp, 0.475_dp])
            if (show) print '(a, i0, 5(a, f7.3), a)', '| '//trim(devices(k))//' | ', size(outside), ' | ', &
                measured - mixture_quantile(mean, variance, 0.5_dp), ' | ', &
                0.5_dp*(mixture_quantile(mean, variance, 0.8413_dp) - mixture_quantile(mean, variance, 0.1587_dp)), ' | ', &
                0.5_dp*(mixture_quantile(mean, variance, 0.975_dp) - mixture_quantile(mean, variance, 0.025_dp)), ' | ', &
                position, ' | ', score(k), ' |'
        end do
        if (.not. show) return
        print '(/, a, f7.3, a, f6.3)', 'mean ln density of left-out devices ', sum(score)/size(score), ' +- ', &
            sqrt(sum((score - sum(score)/size(score))**2)/size(score)/(size(score) - 1))
        print '(a, i0, a, i0, 2(a, f5.3, a, f5.3))', 'inside 68 %: ', covered(1), ' of ', size(devices), &
            ', 95 % interval of the coverage ', binomial_limit(covered(1), .true.), ' to ', binomial_limit(covered(1), .false.)
        print '(a, i0, a, i0, 2(a, f5.3, a, f5.3))', 'inside 95 %: ', covered(2), ' of ', size(devices), &
            ', 95 % interval of the coverage ', binomial_limit(covered(2), .true.), ' to ', binomial_limit(covered(2), .false.)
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

    real(dp) function binomial_limit(hits, lower) result(q)
        ! Exact limits of Clopper and Pearson (1934)
        integer, intent(in) :: hits
        logical, intent(in) :: lower
        real(dp) :: low, high, tail
        integer :: i, j, n
        n = size(devices); q = merge(0.0_dp, 1.0_dp, lower)
        if (hits == merge(0, n, lower)) return
        low = 0; high = 1
        do i = 1, 60
            q = 0.5_dp*(low + high); tail = 0
            do j = merge(hits, 0, lower), merge(n, hits, lower)
                tail = tail + exp(log_gamma(n + 1.0_dp) - log_gamma(j + 1.0_dp) - log_gamma(n - j + 1.0_dp) &
                    + j*log(q) + (n - j)*log(1 - q))
            end do
            if ((tail > 0.025_dp) .eqv. lower) then
                high = q
            else
                low = q
            end if
        end do
    end function binomial_limit
end program scaling_law
