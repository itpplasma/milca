!! Two accounts of a plasma entry by entry (docs/power-ledger.md)
!!
!! Usage: ledger_compare FILE [OTHER [TOLERANCE]]. Without OTHER the first two ledgers of FILE are
!! compared. Text around a ledger is skipped, so the output of any program serves. Stops with an
!! error if the boundaries differ, if both hold a quantity only under unlike definitions, or if a
!! ratio differs from 1 by more than TOLERANCE.
program ledger_compare
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_power_ledger, only: power_ledger_t, entry_t, entry_of, entries, balances, &
        VERDICT_VIOLATED, ORIGIN_UNKNOWN, ORIGIN_NEGLECTED, ORIGIN_CONTAINED, operator(/)
    implicit none
    type(power_ledger_t) :: a, b
    type(entry_t) :: e, f
    character(1024) :: path
    character(:), allocatable :: message
    logical :: stands(entries, 2), common, apart
    real(dp) :: tolerance, ratio
    integer :: io, k, j, status
    if (command_argument_count() < 1) call fail('usage: ledger_compare FILE [OTHER [TOLERANCE]]')
    tolerance = huge(1.0_dp)
    call open_argument(1)
    call a%read(io, message)
    if (message /= '') call fail(trim(path)//': '//message)
    if (command_argument_count() > 1) then
        close (io)
        call open_argument(2)
    end if
    call b%read(io, message)
    if (message /= '') call fail(trim(path)//', other ledger: '//message)
    close (io)
    if (command_argument_count() > 2) then
        call get_command_argument(3, path)
        read (path, *, iostat=status) tolerance
        if (status /= 0) call fail('no number: '//trim(path))
    end if
    call check_balances(a); call check_balances(b)
    stands(:, 1) = known(a); stands(:, 2) = known(b)
    print '(4a)', '# ', trim(a%title), ' and ', trim(b%title)
    print '(a)', '| Entry | Unit | first | second | first/second - 1 |', '|---|---|---|---|---|'
    apart = .false.
    do k = 1, entries
        if (.not. all(stands(k, :))) cycle
        e = entry_of(k)
        if (abs(b%value(k)) > 0) then
            ! The quotient refuses unlike boundaries
            ratio = a%get(k)/b%get(k) - 1
            print '(5a, 2(es12.4, a), es10.2, a)', '| ', trim(e%name), ' | ', trim(e%unit), ' | ', &
                a%value(k), ' | ', b%value(k), ' | ', ratio, ' |'
            apart = apart .or. .not. abs(ratio) <= tolerance
        else
            print '(5a, 2(es12.4, a), a)', '| ', trim(e%name), ' | ', trim(e%unit), ' | ', &
                a%value(k), ' | ', b%value(k), ' | ', ' |'
            apart = apart .or. (abs(a%value(k)) > 0 .and. tolerance < huge(1.0_dp))
        end if
    end do
    ! A group of which both hold members and none in common
    do k = 1, entries
        e = entry_of(k)
        if (e%group == '' .or. .not. stands(k, 1)) cycle
        common = .false.
        do j = 1, entries
            f = entry_of(j)
            if (f%group == e%group) common = common .or. all(stands(j, :))
        end do
        if (common) cycle
        do j = 1, entries
            f = entry_of(j)
            if (f%group == e%group .and. stands(j, 2)) ratio = a%get(k)/b%get(j)
        end do
    end do
    if (apart) call fail('the ledgers differ by more than the tolerance')
contains
    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'ledger_compare: '//text
        error stop 1
    end subroutine fail

    subroutine open_argument(k)
        integer, intent(in) :: k
        call get_command_argument(k, path)
        open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(path))
    end subroutine open_argument

    subroutine check_balances(l)
        type(power_ledger_t), intent(in) :: l
        real(dp) :: defect, relative
        integer :: i, verdict
        do i = 1, balances
            call l%balance(i, defect, relative, verdict)
            if (verdict == VERDICT_VIOLATED) write (error_unit, '(a, es9.1)') &
                'ledger_compare: '//trim(l%title)//': balance violated by', relative
        end do
    end subroutine check_balances

    pure function known(l)
        type(power_ledger_t), intent(in) :: l
        logical :: known(entries)
        known = .not. (l%origin == ORIGIN_UNKNOWN .or. l%origin == ORIGIN_NEGLECTED .or. &
            l%origin == ORIGIN_CONTAINED)
    end function known
end program ledger_compare
