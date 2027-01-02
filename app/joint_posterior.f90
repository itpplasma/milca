!! Joint posterior distribution of the physics of confinement in tokamaks and stellarators (docs/joint-posterior.md)
!!
!! Usage: joint_posterior INPUT, a file with the namelists &run, &plasma (any number, measured plasmas of
!! profile_transport) and &target (any number, plasmas to predict). Writes PREFIX-*.csv and a summary.
program joint_posterior
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    use fortnum_rng, only: rng_t, rng_seed, rng_normal, rng_uniform
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortinfer_nested, only: nested_options_t, nested_result_t, nested_sample
    use fortinfer_psis, only: psis_smooth
    use milca_joint_model
    use milca_plasma_response
    use milca_profile_case, only: profile_case_t, profile_case_read
    implicit none
    integer, parameter :: most = 40
    !> A new plasma with its heating from outside [W]. Tokamaks take the numbers of plasma_tokamak, others a case
    type :: target_t
        character(32) :: name = ''
        integer :: class = CONVENTIONAL
        real(dp) :: external = 0
        type(plasma_t) :: plasma
    end type target_t
    type(joint_model_t) :: model
    type(target_t), allocatable :: goal(:)
    type(nested_options_t) :: options
    type(nested_result_t) :: fit
    type(fortnum_status_t) :: status
    character(1024) :: input, table, prefix
    character(32) :: left_out(most), prior_name(most)
    real(dp) :: prior_scale(most), prior_centre(most), within(EDGE), truth(unknowns)
    logical :: exact !! weights of the exact equations for the draws
    integer :: points, cells, seed, live, batch, slices, draws, synthetic
    real(dp) :: alpha_effect !! width of the effect of alpha heating on turbulence, for which there is no measurement
    logical :: use_energy, use_temperature, use_centre, sample
    real(dp), allocatable :: x(:, :), weight(:)
    real(dp) :: off(measured)
    real(dp), allocatable :: ratio(:)
    integer, parameter :: passes = 6
    real(dp), parameter :: enough = 0.035_dp
    integer :: outside
    integer :: k, pass, missing
    integer(int64) :: t0, t1, rate
    namelist /run/ table, prefix, left_out, prior_name, prior_scale, prior_centre, within, points, exact, cells, seed, &
        live, batch, slices, draws, synthetic, use_energy, use_temperature, use_centre, sample, alpha_effect
    call get_command_argument(1, input)
    call system_clock(t0, rate)
    call read_input()
    call model%groups()
    call stamp('read', size(model%row))
    call model%learn(model%prior%centre, within, points, int(seed, int64), status)
    if (status%code /= FORTNUM_OK) call fail(status%msg)
    call report_surfaces()
    call stamp('surfaces', points)
    if (synthetic > 0) call make_data()
    if (.not. sample) stop
    ! Rough posteriors show where the surfaces have to be good, until the exact model confirms them there
    do pass = 1, passes
        options = nested_options_t(live=100, batch=batch, slices=20, draws=500, seed=int(seed + 100*pass, int64))
        call nested_sample(unknowns, joint_likelihood, options, model, fit, status)
        if (status%code /= FORTNUM_OK) call fail(status%msg)
        allocate (x(unknowns, size(fit%u, 2)))
        do k = 1, size(x, 2)
            x(:, k) = joint_unknowns(model%prior, fit%u(:, k))
        end do
        call at_draws(32, off, ratio, missing)
        print '(a, 7f8.4, a, i0, a)', '# error of the surfaces at draws of a rough posterior', off, ', ', outside, ' of 32 at the edge of the window'
        if (sqrt(sum(off**2)/measured) < enough .and. outside < 4) exit
        call model%learn(sum(x, 2)/size(x, 2), within, points, int(seed + pass, int64), status, draws=x)
        if (status%code /= FORTNUM_OK) call fail(status%msg)
        call report_surfaces()
        call stamp('surfaces around the posterior', points)
        deallocate (x)
    end do
    if (allocated(x)) deallocate (x)
    options = nested_options_t(live=live, batch=batch, slices=slices, draws=draws, seed=int(seed, int64) + 77_int64)
    call nested_sample(unknowns, joint_likelihood, options, model, fit, status)
    if (status%code /= FORTNUM_OK) call fail(status%msg)
    call stamp('nested sampling', int(fit%evaluations))
    allocate (x(unknowns, size(fit%u, 2)))
    do k = 1, size(x, 2)
        x(:, k) = joint_unknowns(model%prior, fit%u(:, k))
    end do
    if (exact) call correct()
    call stamp('exact model', size(x, 2))
    call summary()
    call fits()
    if (size(goal) > 0) call predict()
    call stamp('end', 0)
contains
    subroutine read_input()
        character(1024) :: case, reason
        character(32) :: name, device, class
        real(dp) :: w, te_mean, te0, ti_mean, ti0, te, ti, at, e_w, e_te, e_ti, external, current, field, density, &
            major, elongation, aspect, mass, zeff, fuel, share, peaking
        logical :: border_known
        type(joint_plasma_t) :: one
        type(target_t) :: new
        type(profile_case_t) :: read_case
        character(:), allocatable :: message
        integer :: io, st, k
        namelist /plasma/ name, device, case, at, w, te_mean, te0, ti_mean, ti0, te, ti, e_w, e_te, e_ti, border_known
        namelist /target/ name, class, case, external, current, field, density, major, elongation, aspect, mass, zeff, fuel, &
            share, peaking
        table = ''; prefix = 'joint'; left_out = ''; prior_name = ''; prior_scale = 1; prior_centre = 0
        within = [1.3_dp, 1.3_dp, 1.1_dp, 0.3_dp, 0.25_dp, 0.3_dp, 0.5_dp, 0.3_dp, 0.6_dp]
        points = 900; exact = .true.; cells = 40; seed = 1; live = 400; batch = 32; slices = 0; draws = 2000; synthetic = 0
        use_energy = .true.; use_temperature = .true.; use_centre = .true.; sample = .true.; alpha_effect = 0.2_dp
        open (newunit=io, file=trim(input), status='old', action='read', iostat=st)
        if (st /= 0) call fail('cannot open '//trim(input))
        read (io, nml=run, iostat=st, iomsg=reason)
        if (st /= 0) call fail(trim(reason))
        allocate (model%row(0), goal(0))
        model%uses = use_temperature; model%uses(ENERGY) = use_energy
        model%uses([CENTRE_E, CENTRE_I]) = use_temperature .and. use_centre
        call set_prior()
        if (table /= '') call read_rows()
        rewind (io)
        do
            case = ''; name = ''; device = ''; at = 0.5_dp; w = 0; te_mean = 0; te0 = 0; ti_mean = 0; ti0 = 0; te = 0; ti = 0
            e_w = 0.1_dp; e_te = 0.1_dp; e_ti = 0.1_dp; border_known = .false.
            read (io, nml=plasma, iostat=st, iomsg=reason)
            if (st < 0) exit
            if (st > 0) call fail(trim(reason))
            one = joint_plasma_t(name=name, device=device, class=STELLARATOR, border_known=border_known)
            call profile_case_read(trim(case), read_case, message)
            if (message /= '') call fail(trim(case)//': '//message)
            call plasma_from_case(read_case, one%plasma, message)
            if (message /= '') call fail(trim(case)//': '//message)
            one%plasma%at = at
            call put(one, [w, te_mean, te0, ti_mean, ti0, te, ti], [e_w, e_te, e_te, e_ti, e_ti, e_te, e_ti])
            one%counts = .not. any(left_out == device)
            model%row = [model%row, one]
        end do
        rewind (io)
        do
            case = ''; name = ''; class = 'conventional'; external = 0; current = 0; fuel = 0; zeff = 2; mass = 2.5_dp
            share = 0.5_dp; peaking = 0.4_dp
            read (io, nml=target, iostat=st, iomsg=reason)
            if (st < 0) exit
            if (st > 0) call fail(trim(reason))
            new = target_t(name=name, external=external)
            if (case /= '') then
                call profile_case_read(trim(case), read_case, message)
                if (message /= '') call fail(trim(case)//': '//message)
                call plasma_from_case(read_case, new%plasma, message)
                if (message /= '') call fail(trim(case)//': '//message)
                new%class = STELLARATOR
            else
                new%plasma = plasma_tokamak(current, field, density, external, major, elongation, aspect, mass, 60)
                new%plasma%case%model%zeff = zeff; new%plasma%case%model%fuel = fuel
                new%plasma%share = share; new%plasma%drop = peaking
                new%class = merge(SPHERICAL, CONVENTIONAL, class == 'spherical')
            end if
            goal = [goal, new]
        end do
        close (io)
        do k = 1, size(left_out)
            if (left_out(k) == '') cycle
            if (.not. any(model%row%device == left_out(k))) call fail('no device '//trim(left_out(k)))
        end do
    end subroutine read_input

    subroutine set_prior()
        integer :: i, k
        do i = 1, most
            if (prior_name(i) == '') cycle
            k = findloc(unknown_name, prior_name(i), 1)
            if (k == 0) call fail('no unknown '//trim(prior_name(i)))
            model%prior%width(k) = model%prior%width(k)*prior_scale(i)
            model%prior%centre(k) = model%prior%centre(k) + prior_centre(i)
        end do
    end subroutine set_prior

    subroutine read_rows()
        !! Name, device, class, IP [MA], BT [T], NEL [1e19 m^-3], PLTH [MW], RGEO [m], KAPPAA, EPS, MEFF, W [MJ], T_e average,
        !! T_e axis, T_i average, T_i axis [eV], 0 if not measured
        character(1024) :: line
        type(joint_plasma_t) :: one
        integer :: io, st
        real(dp) :: v(13)
        open (newunit=io, file=trim(table), status='old', action='read', iostat=st)
        if (st /= 0) call fail('cannot open '//trim(table))
        do
            read (io, '(a)', iostat=st) line
            if (st /= 0) exit
            if (line(1:1) == '#' .or. line == '') cycle
            one = joint_plasma_t()
            read (line, *, iostat=st) one%name, one%device, one%class, v
            if (st /= 0) call fail('table: '//trim(line))
            v(:8) = abs(v(:8))
            one%plasma = plasma_tokamak(v(1)*1e6_dp, v(2), v(3)*1e19_dp, v(4)*1e6_dp, v(5), v(6), v(7), v(8), cells)
            ! Relative errors of the ITPA database: 10 % for the energy. Temperatures scatter by 10 to 15 % within a
            ! discharge, and averages depend on the definition
            call put(one, [v(9)*1e6_dp, v(10:13), 0.0_dp, 0.0_dp], [0.1_dp, 0.1_dp, 0.1_dp, 0.12_dp, 0.12_dp, 0.1_dp, 0.1_dp])
            one%counts = .not. any(left_out == one%device)
            model%row = [model%row, one]
        end do
        close (io)
    end subroutine read_rows

    subroutine put(one, v, e)
        type(joint_plasma_t), intent(inout) :: one
        real(dp), intent(in) :: v(measured), e(measured)
        where (v > 0)
            one%y = log(v); one%error = e
        end where
    end subroutine put

    subroutine report_surfaces()
        integer :: i
        real(dp) :: s(measured)
        s = [(sqrt(sum(model%rms(i, :)**2)/size(model%row)), i=1, measured)]
        print '(a, i0, a, i0, a)', '# ', size(model%row), ' plasmas of ', size(model%device), ' devices'
        print '(a, 7f8.4)', '# error of the surfaces, root mean square in each response', s
        print '(a, 7f8.4)', '# largest                                                ', maxval(model%rms(:measured, :), 2)
        print '(a, 3f8.3)', '# ln of rho_*, beta, nu_* at the reference', model%reference
    end subroutine report_surfaces

    subroutine make_data()
        !! Measurements of a world drawn from the prior
        type(rng_t) :: generator
        real(dp) :: u(unknowns)
        integer :: k, tries
        logical :: good
        call rng_seed(generator, int(synthetic, int64), status)
        do tries = 1, 1000
            do k = 1, unknowns
                call rng_uniform(generator, u(k))
            end do
            truth = joint_unknowns(model%prior, u)
            call model%simulate(truth, generator, good)
            if (good) exit
        end do
        if (.not. good) call fail('no synthetic world')
    end subroutine make_data

    subroutine summary()
        integer :: io, k
        allocate (weight(size(x, 2))); weight = 1.0_dp/size(weight)
        print '(a, f12.3, a, f7.3)', 'ln evidence', fit%log_evidence, ' +- ', fit%error
        print '(a, f8.2, a, f9.0, 2(a, f7.4))', 'information', fit%information, ' nats, effective draws', fit%samples, &
            ', distance of ranks ', fit%rank_distance, ' limit ', fit%rank_limit
        print '(a)', '# unknown, mean, standard deviation, 16 %, 84 %, prior centre and width'//merge(', truth, rank', '             ', &
            synthetic > 0)
        do k = 1, unknowns
            associate (v => x(k, :))
                print '(a24, *(f9.3))', unknown_name(k), sum(v)/size(v), sqrt(sum((v - sum(v)/size(v))**2)/size(v)), &
                    quantile(v, weight, 0.16_dp), quantile(v, weight, 0.84_dp), model%prior%centre(k), model%prior%width(k), &
                    pack([truth(k), count(v < truth(k))/real(size(v), dp)], synthetic > 0)
            end associate
        end do
        open (newunit=io, file=trim(prefix)//'-draws.csv', status='replace', action='write')
        write (io, '(*(a, :, ","))') 'log_likelihood', (trim(unknown_name(k)), k=1, unknowns)
        do k = 1, size(x, 2)
            write (io, '(*(es14.6, :, ","))') fit%log_likelihood(k), x(:, k)
        end do
        close (io)
    end subroutine summary

    subroutine fits()
        !! Prediction of every measured number from the unknowns, with the deviations of its device where it counted, and
        !! the predictive density of each device that is left out or would be, by importance sampling
        integer, parameter :: d = 2 + 7
        real(dp), allocatable :: density(:, :), smooth(:), expected(:, :), low(:, :), square(:, :), deviation(:, :), &
            cov(:, :, :), row(:, :, :), rv(:, :), group(:, :, :), var(:, :), mean(:, :), a(:, :), b(:, :)
        real(dp) :: gv(d), khat, value, spread_, h(d)
        integer :: io, i, k, g, n, m
        logical :: good
        n = size(model%row); m = size(x, 2)
        allocate (density(size(model%device), m), smooth(m), a(measured, n), b(measured, n), source=0.0_dp)
        !$omp parallel private(expected, low, square, deviation, cov, row, rv, group, var, mean, gv, good, i, k, g, spread_, h, value)
        allocate (mean(measured, n), row(measured, 9, n), rv(9, n), group(measured, 9, n), var(measured, n), &
            deviation(9, size(model%device)), cov(9, 9, size(model%device)))
        !$omp do schedule(dynamic) reduction(+:a, b)
        do k = 1, m
            call model%density(x(:, k), density(:, k), good, deviation, cov)
            call model%rows(x(:, k), mean, row, rv, group, gv, var, good)
            do i = 1, n
                do g = 1, measured
                    h = group(g, :, i)
                    associate (e => model%row(i)%group)
                        value = mean(g, i) + dot_product(h, deviation(:, e))
                        spread_ = dot_product(h, matmul(cov(:, :, e), h)) + sum(row(g, :, i)**2*rv(:, i)) + var(g, i)
                    end associate
                    a(g, i) = a(g, i) + value/m; b(g, i) = b(g, i) + (value**2 + spread_)/m
                end do
            end do
        end do
        !$omp end parallel
        open (newunit=io, file=trim(prefix)//'-rows.csv', status='replace', action='write')
        write (io, '(a)') 'name,device,class,counts,quantity,measured,predicted,error'
        do i = 1, n
            do g = 1, measured
                if (.not. model%row(i)%error(g) > 0) cycle
                write (io, '(2(a, ","), i0, ",", l1, ",", i0, 3(",", es14.6))') trim(model%row(i)%name), &
                    trim(model%row(i)%device), model%row(i)%class, model%row(i)%counts .and. model%uses(g), g, model%row(i)%y(g), a(g, i), &
                    sqrt(b(g, i) - a(g, i)**2)
            end do
        end do
        close (io)
        print '(a)', '# device, ln density of its measurements if it is left out, khat (above 0.7: needs its own run)'
        open (newunit=io, file=trim(prefix)//'-devices.csv', status='replace', action='write')
        write (io, '(a)') 'device,counts,log_density,khat'
        do g = 1, size(model%device)
            k = findloc(model%row%group, g, 1)
            if (model%row(k)%counts) then
                call psis_smooth(-density(g, :), smooth, khat, status)
                value = log_sum(smooth + density(g, :)) - log_sum(smooth)
            else
                khat = 0; value = left_density(g)
            end if
            print '(a16, l2, f12.3, f8.2)', model%device(g), model%row(k)%counts, value, khat
            write (io, '(a, ",", l1, 2(",", f12.4))') trim(model%device(g)), model%row(k)%counts, value, khat
        end do
        close (io)
    end subroutine fits

    real(dp) function left_density(g) result(value)
        !! ln of the predictive density of all measurements of a device that did not count
        integer, intent(in) :: g
        type(joint_model_t) :: other
        real(dp) :: each(size(x, 2))
        real(dp), allocatable :: by(:)
        integer :: k
        logical :: good
        other = model
        other%row%counts = other%row%group == g
        !$omp parallel private(by, good)
        allocate (by(size(other%device)))
        !$omp do schedule(dynamic)
        do k = 1, size(x, 2)
            call other%density(x(:, k), by, good)
            each(k) = merge(by(g), -huge(1.0_dp), good)
        end do
        !$omp end parallel
        value = log_sum(each) - log(real(size(each), dp))
    end function left_density

    subroutine at_draws(n, off, ratio, missing)
        !! The exact model at n of the draws x. off: root mean square error of the surfaces in each response, ratio: ln of the
        !! exact density over that with the surfaces, missing: number of plasmas without a solution
        integer, intent(in) :: n
        real(dp), intent(out) :: off(measured)
        real(dp), allocatable, intent(out) :: ratio(:)
        integer, intent(out) :: missing
        type(joint_model_t) :: other
        real(dp) :: old(size(model%device)), new(size(model%device)), change(changes), value(responses)
        real(dp), allocatable :: expected(:, :), y(:, :)
        integer :: k, i, j
        logical :: good
        allocate (expected(measured, size(model%row)), y(measured, size(model%row)), ratio(n))
        off = 0; missing = 0; outside = 0
        do k = 1, n
            j = 1 + (k - 1)*(size(x, 2)/n)
            call model%density(x(:, j), old, good, expected=expected)
            !$omp parallel do schedule(dynamic) private(change, value, good) reduction(+:missing)
            do i = 1, size(model%row)
                change = model%shift(x(:, j), model%row(i)%class, model%row(i)%border_known)
                call plasma_response(model%row(i)%plasma, change, model%law(x(:, j)), value, good, &
                    top=model%barrier_law(x(:, j)))
                if (.not. good) missing = missing + 1
                y(:, i) = merge(value(:measured), expected(:, i), good)
            end do
            off = off + sum((y - expected)**2, 2)/(n*size(model%row))
            ! The same residuals with the exact mean
            other = model; other%rms = 0
            do i = 1, size(other%row)
                other%row(i)%y = other%row(i)%y - (y(:, i) - expected(:, i))
            end do
            call other%density(x(:, j), new, good)
            ratio(k) = sum(new - old) - model%window(x(:, j))
            outside = outside + merge(1, 0, model%window(x(:, j)) < 0)
        end do
        off = sqrt(off)
    end subroutine at_draws

    subroutine correct()
        !! Draws of the posterior of the exact model: those of the surfaces, drawn again with the ratio of both densities
        real(dp) :: smooth(size(x, 2)), khat, total, u
        type(rng_t) :: generator
        integer :: pick(size(x, 2)), n, j, k
        n = size(x, 2)
        call at_draws(n, off, ratio, missing)
        call psis_smooth(ratio, smooth, khat, status)
        print '(a, 7f8.4)', '# error of the surfaces at the draws', off
        print '(a, f8.3, a, f8.3, a, f6.2, a, f7.1, a, i0, a, i0, a, i0)', 'exact model: correction of ln evidence ', &
            log_sum(smooth) - log(real(n, dp)), ', spread ', sqrt(sum((ratio - sum(ratio)/n)**2)/n), ', khat ', khat, &
            ', effective draws ', sum(exp(smooth - maxval(smooth)))**2/sum(exp(2*(smooth - maxval(smooth)))), ' of ', n, &
            ', not solved ', missing, ', at the edge of the window ', outside
        smooth = exp(smooth - log_sum(smooth))
        call rng_seed(generator, int(seed, int64) + 991_int64, status); call rng_uniform(generator, u)
        ! Systematic resampling: the number of copies differs from n times the weight by less than one
        k = 1; total = smooth(1)
        do j = 1, n
            do while (total*n < j - 1 + u .and. k < n)
                k = k + 1; total = total + smooth(k)
            end do
            pick(j) = k
        end do
        x = x(:, pick); fit%log_likelihood = fit%log_likelihood(pick) + ratio(pick)
    end subroutine correct

    subroutine predict()
        !! Every target at every draw with new deviations of a device of its class, and of a plasma, by the exact model
        integer, parameter :: d = 9
        real(dp) :: change(changes), value(responses), other(responses), e(d), q
        real(dp), allocatable :: out(:, :, :), push_(:, :, :)
        logical, allocatable :: fine(:, :)
        type(rng_t) :: generator
        type(fortnum_status_t) :: info
        integer :: k, g, i, io
        logical :: good, found
        real(dp), parameter :: quiet(4) = [0.15_dp, 0.3_dp, 0.2_dp, 0.07_dp]
        allocate (out(responses + 1, size(x, 2), size(goal)), fine(size(x, 2), size(goal)), push_(d, size(x, 2), size(goal)))
        do g = 1, size(goal)
            !$omp parallel do schedule(dynamic) private(generator, info, e, i, change, value, other, good, found, q)
            do k = 1, size(x, 2)
                call rng_seed(generator, int(seed, int64)*100003_int64 + k, info)
                do i = 1, d
                    call rng_normal(generator, e(i))
                end do
                change = model%shift(x(:, k), goal(g)%class, .false.)
                associate (push => x(SPREAD_FLUX, k)*e(1) + alpha_effect*e(7) + x(ROW_FLUX, k)*e(8))
                    change([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL]) = change([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL]) + push
                end associate
                if (goal(g)%class == STELLARATOR) then
                    change(RIPPLE) = 0.5_dp*e(3)
                else
                    change(EDGE) = change(EDGE) + x(SPREAD_BARRIER, k)*e(2) + x(ROW_BARRIER, k)*e(9)
                    change([SHARE, CHARGE, WIDTH, PEAK]) = quiet*e(3:6)
                end if
                call plasma_response(goal(g)%plasma, change, model%law(x(:, k)), value, good, &
                    top=model%barrier_law(x(:, k)))
                ! The hotter state of two starts
                call plasma_response(goal(g)%plasma, change, model%law(x(:, k)), other, found, &
                    top=model%barrier_law(x(:, k)), first=-2.0_dp)
                if (found .and. (.not. good .or. other(ENERGY) > value(ENERGY))) value = other
                good = good .or. found
                q = 0
                if (good) q = exp(value(FUSION_POWER))/goal(g)%external
                out(:, k, g) = [value, q]; push_(:, k, g) = e; fine(k, g) = good
            end do
            print '(/, 2a)', 'Target ', trim(goal(g)%name)
            print '(a, i0, a, i0)', 'without a steady plasma below 500 keV: ', count(.not. fine(:, g)), ' of ', size(x, 2)
            associate (w => merge(weight, 0.0_dp, fine(:, g)))
                print '(a, 3f10.3)', 'Q, 16, 50, 84 %              ', [(quantile(out(responses + 1, :, g), w/sum(w), p_of(i)), i=1, 3)]
                print '(a, 3f10.1)', 'fusion power [MW]            ', [(1e-6_dp*exp(quantile(out(FUSION_POWER, :, g), w/sum(w), p_of(i))), i=1, 3)]
                print '(a, 3f10.1)', 'stored energy [MJ]           ', [(1e-6_dp*exp(quantile(out(ENERGY, :, g), w/sum(w), p_of(i))), i=1, 3)]
                print '(a, 3f10.2)', 'central T_i [keV]            ', [(1e-3_dp*exp(quantile(out(CENTRE_I, :, g), w/sum(w), p_of(i))), i=1, 3)]
                print '(a, 2f8.3)', 'P(Q >= 5), P(Q >= 10)', sum(merge(weight, 0.0_dp, out(responses + 1, :, g) >= 5)), &
                    sum(merge(weight, 0.0_dp, out(responses + 1, :, g) >= 10))
            end associate
        end do
        open (newunit=io, file=trim(prefix)//'-targets.csv', status='replace', action='write')
        write (io, '(a)') 'target,draw,solved,energy,te_mean,te0,ti_mean,ti0,te_local,ti_local,gyroradius,beta,collisionality,'// &
            'fusion_power,heating_power,edge_share,q,device_flux,device_barrier,share,charge,width,peak,alpha,plasma_flux,'// &
            'plasma_barrier'
        do g = 1, size(goal)
            do k = 1, size(x, 2)
                write (io, '(a, ",", i0, ",", l1, *(",", es13.5))') trim(goal(g)%name), k, fine(k, g), out(:, k, g), push_(:, k, g)
            end do
        end do
        close (io)
    end subroutine predict

    pure real(dp) function p_of(i)
        integer, intent(in) :: i
        real(dp), parameter :: p(3) = [0.16_dp, 0.5_dp, 0.84_dp]
        p_of = p(i)
    end function p_of

    real(dp) function quantile(v, w, p) result(q)
        !! of weighted values
        real(dp), intent(in) :: v(:), w(:), p
        real(dp) :: low, high
        integer :: i
        low = minval(v); high = maxval(v)
        do i = 1, 60
            q = (low + high)/2
            if (sum(w, mask=v <= q) < p) then
                low = q
            else
                high = q
            end if
        end do
    end function quantile

    pure real(dp) function log_sum(v)
        real(dp), intent(in) :: v(:)
        log_sum = maxval(v) + log(sum(exp(max(v - maxval(v), -700.0_dp))))
    end function log_sum

    subroutine stamp(what, n)
        character(*), intent(in) :: what
        integer, intent(in) :: n
        call system_clock(t1)
        write (error_unit, '(a, i0, a, f8.1, a)') what//' ', n, ', ', real(t1 - t0, dp)/rate, ' s'
    end subroutine stamp

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') trim(message)
        stop 1
    end subroutine fail
end program joint_posterior
