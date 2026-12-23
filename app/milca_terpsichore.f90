!> TERPSICHORE files in MILCA.
!!   milca_terpsichore < DECK                       runs a TERPSICHORE case in place of
!!       tpr_ap.x: reads fort.18, writes the eigenvalue lines to fort.16
!!   milca_terpsichore to-milca DECK EQUILIBRIUM INPUT      input file of mhd_stability
!!   milca_terpsichore from-milca INPUT DECK EQUILIBRIUM    files of TERPSICHORE
program milca_terpsichore
    use, intrinsic :: iso_fortran_env, only: dp => real64, input_unit, error_unit
    use milca_stability_driver
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_terpsichore_files
    implicit none
    character(1024) :: args(4) = ''
    integer :: k
    do k = 1, min(4, command_argument_count())
        call get_command_argument(k, args(k))
    end do
    select case (args(1))
    case ('')
        call run()
    case ('to-milca')
        if (command_argument_count() /= 4) call usage()
        call to_milca(trim(args(2)), trim(args(3)), trim(args(4)))
    case ('from-milca')
        if (command_argument_count() /= 4) call usage()
        call from_milca(trim(args(2)), trim(args(3)), trim(args(4)))
    case default
        call usage()
    end select
contains
    subroutine run()
        type(deck_t) :: deck
        type(vmec_flux_t) :: eq
        integer :: status, unit
        call deck_read(input_unit, deck, status)
        if (status /= 0) call fail('cannot read the deck on standard input')
        call program_defaults()
        call load('fort.18', eq)
        call settings(deck, eq%state%nfp)
        ! TERPSICHORE's eigenvalue is omega^2 mu0 rho, Lambda = omega^2 mu0 rho r0^2/b0^2.
        target = deck%al0*(r0/eq%b0)**2
        call family_study('fort.18')
        open(newunit=unit, file='fort.16', status='replace', action='write')
        write(unit, '(1x,a,es14.5)') 'EIGENVALUE SHIFT              =', deck%al0
        write(unit, '(1x,a,i10)') 'NUMBER OF NEGATIVE EIGENVALUES =', found_below
        write(unit, '(1x,a,es17.8)') 'EIGENVALUE FROM WP / WK = ', &
            found_lambda*(eq%b0/r0)**2
        close(unit)
        print '(a,es17.8)', 'EIGENVALUE FROM WP / WK = ', found_lambda*(eq%b0/r0)**2
    end subroutine run

    subroutine settings(deck, nfp)
        type(deck_t), intent(in) :: deck
        integer, intent(in) :: nfp
        integer :: m(size(deck%m)), n(size(deck%n)), nn, k, lo, hi, at
        if (size(deck%m) == 0) call fail('the deck has no displacement harmonics')
        if (deck%nowall > 0) call fail('only walls with NOWALL = -1 are read')
        if (.not. deck%al0 < 0) call fail('AL0 must be negative')
        if (deck%modelk /= 2) write(error_unit, '(a,i0,a)') 'MODELK = ', deck%modelk, &
            ': MILCA uses the full kinetic energy, as MODELK = 2'
        if (modulo(2*deck%n(1), nfp) == 0) write(error_unit, '(a)') 'MILCA includes both '// &
            'parities in this family, TERPSICHORE the one of PARFAC'
        gam = 0; nmodes = 1
        bm = deck%mm; bk = max(abs(deck%nmin), deck%nmax); bnt = 4*bm; bnz = 4*bk + 2
        free = deck%ivac > 0; wall = merge(deck%awall, 0.0_dp, free)
        rows = 0
        ! The harmonic (m, n) of TERPSICHORE is exp(i(m theta - n phi)) and its complex
        ! conjugate. MILCA takes the one in the family of the first harmonic.
        m = deck%m; n = -deck%n
        where (modulo(n - n(1), nfp) /= 0)
            m = -m; n = -n
        end where
        if (any(modulo(n - n(1), nfp) /= 0)) call fail('the harmonics of the deck are not one family')
        ! Angle grid that resolves products of two harmonics with the table of B; NJ and NK
        ! belong to the quadrature of TERPSICHORE.
        ntheta = max(64, maxval(m) - minval(m) + bm)
        nzeta = max(24, (maxval(n) - minval(n))/nfp + bk)
        at = 0
        do nn = maxval(n), minval(n), -1
            lo = -99
            do k = -56, 56
                if (any(m == k .and. n == nn)) then
                    if (lo == -99) lo = k
                    hi = k
                else if (lo /= -99) then
                    at = at + 1
                    if (at > size(rows, 2)) call fail('more than 24 rows of harmonics')
                    rows(:, at) = [nn, lo, hi]; lo = -99
                end if
            end do
        end do
    end subroutine settings

    subroutine to_milca(deckfile, equilibrium, output)
        character(*), intent(in) :: deckfile, equilibrium, output
        type(deck_t) :: deck
        type(vmec_flux_t) :: eq
        integer :: status, unit, k
        open(newunit=unit, file=deckfile, status='old', action='read', iostat=status)
        if (status == 0) call deck_read(unit, deck, status)
        if (status /= 0) call fail('cannot read the deck '//deckfile)
        close(unit)
        call program_defaults()
        call load(equilibrium, eq)
        call settings(deck, eq%state%nfp)
        open(newunit=unit, file=output, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//output)
        write(unit, '(a)') '&stability', "  equilibrium = '"//equilibrium//"'", &
            '  mass_density = 3.34e-7   ! kg/m^3, not in the files of TERPSICHORE', &
            "  problem = 'ideal'", '  gam = 0'
        write(unit, '(a,es14.6)') '  target = ', deck%al0*(r0/eq%b0)**2
        write(unit, '(a,f12.6)') '  r0 = ', r0
        write(unit, '(4(a,i0))') '  bm = ', bm, ', bk = ', bk, ', bnt = ', bnt, ', bnz = ', bnz
        write(unit, '(2(a,i0))') '  ntheta = ', ntheta, ', nzeta = ', nzeta
        if (free) write(unit, '(a,f8.4)') '  free = T, wall = ', wall
        write(unit, '(a)', advance='no') '  rows ='
        do k = 1, count(any(rows /= 0, dim=1))
            write(unit, '(3(1x,i0,a))', advance='no') rows(1, k), ',', rows(2, k), ',', &
                rows(3, k), ','
        end do
        write(unit, '(/,a)') '/'
        close(unit)
    end subroutine to_milca

    subroutine from_milca(input, deckfile, equilibrium)
        character(*), intent(in) :: input, deckfile, equilibrium
        type(deck_t) :: deck
        type(vmec_flux_t) :: eq
        integer :: status, unit, k, j, modes, m, n
        call read_program_input(input)
        if (.not. any(rows /= 0)) call fail('rows are missing in '//input)
        call load(trim(equilibrium_file), eq)
        call terpsichore_equilibrium_write(trim(equilibrium_file), equilibrium, modes, status)
        if (status /= 0) call fail('needs a VMEC wout file, not '//trim(equilibrium_file))
        allocate(deck%m(0), deck%n(0))
        do k = 1, size(rows, 2)
            if (all(rows(:, k) == 0)) exit
            do j = rows(2, k), rows(3, k)
                ! exp(i(m theta + n phi)) is the harmonic (m, -n) of TERPSICHORE, with
                ! m >= 0 and n > 0 for m = 0.
                m = j; n = -rows(1, k)
                if (m < 0 .or. (m == 0 .and. n < 0)) then
                    m = -m; n = -n
                end if
                if (m == 0 .and. n == 0) cycle
                if (any(deck%m == m .and. deck%n == n)) cycle
                deck%m = [deck%m, m]; deck%n = [deck%n, n]
            end do
        end do
        if (maxval(deck%m) > 55 .or. bm > 36) call fail('m > 55 in rows or bm > 36')
        deck%mm = bm; deck%nmax = bk; deck%nmin = -bk
        ! Fewer than four points per harmonic change the eigenvalue by percents.
        deck%nj = max(ntheta, 4*bm); deck%nk = max(nzeta, 4*bk)
        ! TERPSICHORE 1.2 writes outside its arrays with a smaller Boozer table.
        if ((bm + 1)*(2*bk + 1) - bk < modes) call fail('raise bm or bk, the table is '// &
            'smaller than the spectrum of the equilibrium')
        deck%nsta = eq%state%nfp
        if (modulo(2*deck%n(1), deck%nsta) == 0) write(error_unit, '(a)') 'PARFAC = 0 '// &
            'selects one parity in this family. Repeat TERPSICHORE with PARFAC = 0.5'
        if (free) deck%ivac = 32
        if (free) deck%awall = merge(wall, 3.0_dp, wall > 0)
        deck%al0 = merge(target, -1e-2_dp, target < 0)*(eq%b0/r0)**2
        open(newunit=unit, file=deckfile, status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//deckfile)
        call deck_write(unit, deck)
        close(unit)
    end subroutine from_milca

    subroutine usage()
        call fail('usage: milca_terpsichore < DECK, or to-milca DECK EQUILIBRIUM INPUT, '// &
            'or from-milca INPUT DECK EQUILIBRIUM')
    end subroutine usage
end program milca_terpsichore
