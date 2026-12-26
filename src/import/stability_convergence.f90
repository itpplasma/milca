module milca_stability_convergence
    ! Growth rate of one mode family with a numerical uncertainty. The groups of settings
    ! are refined one after the other, and a refinement that changes the rate noticeably is
    ! kept. This is repeated until the changes of one pass sum up to the tolerance and the next
    ! toroidal mode numbers of the family hold no faster ideal mode. The change
    ! with a better resolved equilibrium adds to the uncertainty.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_stability_driver
    use milca_ideal_flux, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, band_file
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, NF90_NOWRITE, NF90_NOERR
    implicit none
    private
    public :: device_growth

    integer, parameter :: GROUPS = 4
    character(20), parameter :: names(GROUPS) = [character(20) :: 'harmonics', &
        'radial cells', 'rigid core', 'angles']

    ! Lowest eigenvalue Lambda of the previous run, 0 if there is none.
    real(dp) :: known = 0

    type :: settings_t
        integer :: cells, mpad, ksides, bm, bk, bnt, bnz, ntheta, nzeta, nvt, nvz, rows(3, 24)
        real(dp) :: core
    end type settings_t
contains
    subroutine device_growth(path)
        ! Growth rate of the family n0 or, for n0 = -1, of every family, whose modes are
        ! independent. The fastest one decides.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        type(settings_t) :: start
        real(dp) :: rate, uncertainty, guess, factor
        character(:), allocatable :: other
        integer :: member, family, first, last, status
        call load(path, eq)
        first = n0; last = n0
        if (n0 == -1) then
            if (any(rows /= 0)) call fail('n0 = -1 (all families) needs a run without rows')
            first = 0; last = eq%state%nfp/2
            if (free) then
                first = 1; last = (eq%state%nfp - 1)/2
                print '(a)', 'families n = 0 and nfp/2 are left out with a free edge'
            end if
        end if
        ! A single run can miss the unstable mode of a family, and the change with a finer
        ! equilibrium means nothing next to unknown errors of the settings.
        if ((n0 == -1 .or. len_trim(equilibrium_fine) > 0) .and. .not. accuracy > 0) &
            accuracy = 0.01_dp
        other = trim(equilibrium_fine); factor = 0
        if (len(other) == 0) call neighbour_of(path, other, factor)
        call settings_get(start)
        guess = growth
        do member = first, last
            n0 = member; family = member; growth = guess; known = 0
            uncertainty = 0; status = 0
            if (accuracy > 0) then
                call converged_growth(path, accuracy, rate, uncertainty, status)
                if (len_trim(other) > 0 .and. .not. too_large) &
                    call add_equilibrium_error(other, factor, eq%b0, rate, uncertainty, status)
                call settings_put(start)
            else
                call family_study(path)
                rate = found_growth
            end if
            if (.not. (accuracy > 0 .or. last > first)) return
            if (any(rows /= 0)) family = modulo(rows(1, 1), eq%state%nfp)
            if (rate > 0) then
                print '(a,i3,2(a,es11.4),2a)', 'family n =', family, ': growth rate', &
                    rate*unit_rate, ' +- ', uncertainty*unit_rate, ' 1/s', &
                    trim(merge(', accuracy not reached', repeat(' ', 22), status /= 0))
            else
                print '(a,i3,2a)', 'family n =', family, ': stable', &
                    trim(merge(', accuracy not reached', repeat(' ', 22), status /= 0))
            end if
        end do
    end subroutine device_growth

    subroutine converged_growth(path, accuracy, rate, uncertainty, status)
        ! status 1: accuracy not reached, the last rate and its uncertainty are returned.
        character(*), intent(in) :: path
        real(dp), intent(in) :: accuracy
        real(dp), intent(out) :: rate, uncertainty
        integer, intent(out) :: status
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: pt
        type(settings_t) :: base
        real(dp) :: change(GROUPS), iota(2), limit, refined
        integer :: pass, k
        call load(path, eq)
        call eq%evaluate(1e-3_dp, 0.0_dp, 0.0_dp, pt); iota(1) = pt%iota
        call eq%evaluate(1.0_dp, 0.0_dp, 0.0_dp, pt); iota(2) = pt%iota
        rate = growth_of(path)
        change = 0; status = 1
        do pass = 1, 8
            do k = 1, GROUPS
                call settings_get(base)
                call refine(k, eq%state%nfp, iota)
                size_may_fail = .true.
                refined = growth_of(path)
                size_may_fail = .false.
                if (too_large) then
                    call settings_put(base)
                    print '(3a)', 'refined ', trim(names(k)), ': too many entries in the matrix'
                    uncertainty = sum(abs(change))
                    return
                end if
                change(k) = refined - rate
                limit = accuracy*max(refined, rate, sqrt(delta))
                print '(3a,es11.4,a,es9.1,a)', 'refined ', names(k), ': growth rate', &
                    refined*unit_rate, ' 1/s, change', change(k)*unit_rate, ' 1/s'
                if (abs(change(k)) > limit/GROUPS) then
                    rate = refined
                else
                    call settings_put(base)
                end if
                ! The other groups wait until this one has settled.
                if (abs(change(k)) > limit) exit
            end do
            uncertainty = sum(abs(change))
            if (k > GROUPS .and. uncertainty <= limit) then
                if (faster_beyond(path, eq%state%nfp, iota, rate, limit)) cycle
                status = 0
                return
            end if
        end do
    end subroutine converged_growth

    logical function faster_beyond(path, nfp, iota, rate, limit) result(faster)
        ! Small changes with more harmonics do not exclude a faster mode with a higher n that is not in
        ! the table. If the next four n of the family hold one, they become the table.
        character(*), intent(in) :: path
        integer, intent(in) :: nfp
        real(dp), intent(in) :: iota(2), limit
        real(dp), intent(inout) :: rate
        type(settings_t) :: base
        real(dp) :: beyond, held, m(2)
        integer :: used, last, n, k
        faster = .false.
        if (eta > 0 .or. minval(abs(iota)) < 0.01_dp) return
        call settings_get(base)
        held = known; known = 0
        used = count(any(rows /= 0, dim=1))
        last = n0 + ksides*nfp
        if (used > 0) last = rows(1, maxloc(abs(rows(1, :used)), dim=1))
        rows = 0
        do k = 1, 4
            n = last + sign(k*nfp, last)
            m = -n/iota
            rows(:, k) = [n, floor(minval(m)) - 3, ceiling(maxval(m)) + 3]
        end do
        size_may_fail = .true.
        beyond = growth_of(path)
        size_may_fail = .false.
        faster = beyond > rate + limit .and. .not. too_large
        if (.not. faster) then
            call settings_put(base)
            known = held; too_large = .false.
            return
        end if
        print '(2(a,i4),a,es11.4,a)', 'faster mode from n =', rows(1, 1), ' to', n, &
            ': growth rate', beyond*unit_rate, ' 1/s'
        rate = beyond
    end function faster_beyond

    subroutine neighbour_of(path, other, factor)
        ! The equilibrium at another resolution that nested_equilibrium writes next to its wout file,
        ! and the ratio of the error band of a result to its change with this equilibrium, negative
        ! where the resolution is too low for a band.
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: other
        real(dp), intent(out) :: factor
        integer :: file, variable, ok
        other = band_file(path); factor = 0
        ok = nf90_open(other, NF90_NOWRITE, file)
        if (ok == NF90_NOERR) then
            ok = nf90_inq_varid(file, 'band_factor', variable)
            if (ok == NF90_NOERR) ok = nf90_get_var(file, variable, factor)
            if (nf90_close(file) /= NF90_NOERR) factor = 0
        end if
        if (factor == 0) other = ''
    end subroutine neighbour_of

    subroutine add_equilibrium_error(path, factor, b0, rate, uncertainty, status)
        ! A finer equilibrium (factor = 0) gives the rate, and its change adds to the uncertainty. One
        ! at a neighbouring resolution leaves the rate and adds factor times the change.
        character(*), intent(in) :: path
        real(dp), intent(in) :: factor, b0
        real(dp), intent(inout) :: rate, uncertainty
        integer, intent(inout) :: status
        type(vmec_flux_t) :: eq
        real(dp) :: fine
        call load(path, eq)
        ! Rates are in units of v_A/r0 with the field b0 of the equilibrium in use.
        fine = growth_of(path)*eq%b0/b0
        if (factor < 0) then
            print '(2(a,es11.4),a)', 'equilibrium too coarse for an error band: growth rate at another resolution', &
                fine*unit_rate, ' 1/s, change', (fine - rate)*unit_rate, ' 1/s'
            uncertainty = uncertainty + abs(fine - rate)
            status = 1
            return
        else if (factor > 0) then
            print '(2(a,es11.4),a)', 'equilibrium at another resolution: growth rate', fine*unit_rate, &
                ' 1/s, error band', factor*abs(fine - rate)*unit_rate, ' 1/s'
            uncertainty = uncertainty + factor*abs(fine - rate)
            if (uncertainty > accuracy*max(fine, rate, sqrt(delta))) status = 1
            return
        end if
        print '(2(a,es11.4),a)', 'finer equilibrium: growth rate', fine*unit_rate, &
            ' 1/s, change', (fine - rate)*unit_rate, ' 1/s'
        uncertainty = uncertainty + abs(fine - rate)
        if (uncertainty > accuracy*max(fine, rate, sqrt(delta))) status = 1
        rate = fine
    end subroutine add_equilibrium_error

    real(dp) function growth_of(path) result(rate)
        character(*), intent(in) :: path
        if (eta > 0 .or. target < 0 .or. wall_conductance > 0) then
            call family_study(path)
            ! Next to the expected rate, not on it, where the shifted matrix is singular and
            ! the inverse iteration stalls.
            if (eta > 0 .and. found_growth > 0) growth = 1.05_dp*found_growth
        else
            ! The eigenvalue nearest to a point below the known one is the lowest if none
            ! lies below that point. This takes one factorization.
            found_below = 1
            if (known < 0) then
                target = 1.2_dp*known; near_may_fail = .true.
                call family_study(path)
                target = 0; near_may_fail = .false.
            end if
            if (found_below > 0 .and. .not. too_large) call family_study(path)
            if (too_large) return
            known = 0
            if (found_growth > 0) known = found_lambda
        end if
        rate = found_growth
    end function growth_of

    subroutine refine(group, nfp, iota)
        integer, intent(in) :: group, nfp
        real(dp), intent(in) :: iota(2)
        select case (group)
        case (1)
            if (any(rows /= 0)) then
                call extend_rows(nfp, iota)
            else
                mpad = mpad + 2; ksides = ksides + 1
            end if
        case (2)
            cells = (3*cells + 1)/2
        case (3)
            core = core/10
        case (4)
            bm = (5*bm + 3)/4; bk = (5*bk + 3)/4; bnt = 4*bm; bnz = 4*bk + 2
            ntheta = (5*ntheta + 3)/4; nzeta = (5*nzeta + 3)/4
            nvt = (5*nvt + 3)/4; nvz = (5*nvz + 3)/4
        end select
    end subroutine refine

    subroutine extend_rows(nfp, iota)
        ! Two more m on both sides of every row, and one more n of the family on both sides
        ! with the m near -n/iota.
        integer, intent(in) :: nfp
        real(dp), intent(in) :: iota(2)
        integer :: used, side, n
        real(dp) :: m(2)
        used = count(any(rows /= 0, dim=1))
        rows(2, :used) = rows(2, :used) - 2
        rows(3, :used) = rows(3, :used) + 2
        do side = -1, 1, 2
            if (used == size(rows, 2) .or. minval(abs(iota)) < 0.01_dp) exit
            n = merge(maxval(rows(1, :used)), minval(rows(1, :used)), side == 1) + side*nfp
            m = -n/iota
            used = used + 1
            rows(:, used) = [n, floor(minval(m)) - 3, ceiling(maxval(m)) + 3]
        end do
    end subroutine extend_rows

    subroutine settings_get(s)
        type(settings_t), intent(out) :: s
        s = settings_t(cells, mpad, ksides, bm, bk, bnt, bnz, ntheta, nzeta, nvt, nvz, rows, &
            core)
    end subroutine settings_get

    subroutine settings_put(s)
        type(settings_t), intent(in) :: s
        cells = s%cells; mpad = s%mpad; ksides = s%ksides; bm = s%bm; bk = s%bk
        bnt = s%bnt; bnz = s%bnz; ntheta = s%ntheta; nzeta = s%nzeta
        nvt = s%nvt; nvz = s%nvz; rows = s%rows; core = s%core
    end subroutine settings_put
end module milca_stability_convergence
