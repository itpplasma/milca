!! Choice of the next device for a prediction, tested on published discharges
!! (docs/next-measurement.md). The confinement law is known from some tokamaks and predicts
!! another one. milca_model_budget ranks the remaining tokamaks by the expected narrowing of this
!! prediction. The published confinement of each then shows the real gain.
!!
!! Usage: next_device STD5.csv (ITPA database, https://osf.io/drwcq, CC-BY 4.0)
program next_device
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_model_budget, only: model_budget_t
    use fortinfer_random_effects, only: random_effects_t, RANDOM_EFFECTS_OK
    use milca_scaling_law, only: similarity_constraint
    implicit none
    integer, parameter :: p = 9, known_devices = 8, draws = 20
    character(8), parameter :: roles(p) = [character(8) :: 'current', 'field', 'density', 'power', &
        'size', '', '', '', '']
    ! Small tokamaks of the first H-mode years, then the question of a large one
    character(7), parameter :: early(5) = [character(7) :: 'ASDEX', 'PDX', 'PBXM', 'JFT2M', 'D3D']
    character(7), allocatable :: devices(:)
    real(dp), allocatable :: x(:, :), y(:), constraint(:, :), value(:), center(:, :), level(:)
    real(dp), allocatable :: start(:), chosen(:), typical(:), best(:), promised(:), moved(:)
    integer, allocatable :: at(:), rows(:)
    logical, allocatable :: known(:)
    character(1024) :: file
    logical :: valid
    integer :: g, target, draw, seed_size

    if (command_argument_count() /= 1) call fail('usage: next_device STD5.csv')
    call get_command_argument(1, file)
    call read_table()
    call similarity_constraint(roles, 0, constraint, value, valid)
    rows = [(count(at == g), g=1, size(devices))]
    allocate (center(p, size(devices)), level(size(devices)))
    do g = 1, size(devices)
        center(:, g) = sum(x, 1, spread(at == g, 2, p))/rows(g)
        level(g) = sum(y, at == g)/rows(g)
    end do
    allocate (start(0), chosen(0), typical(0), best(0), promised(0), moved(0), known(size(devices)))

    print '(a, *(1x, a))', 'Known:', (trim(early(g)), g=1, size(early))
    known = [(any(early == devices(g)), g=1, size(devices))]
    do target = 1, size(devices)
        if (any(devices(target) == ['JET    ', 'JT60U  '])) call study(.true.)
    end do

    call random_seed(size=seed_size)
    call random_seed(put=[(4711 + g, g=1, seed_size)])
    ! The two cases above do not count
    deallocate (start, chosen, typical, best, promised, moved)
    allocate (start(0), chosen(0), typical(0), best(0), promised(0), moved(0))
    do target = 1, size(devices)
        do draw = 1, draws
            call draw_known()
            call study(.false.)
        end do
    end do
    print '(/, 2(i0, a))', size(start), ' cases, ', known_devices, ' known devices each'
    print '(a, f6.3)', 'squared shift / promised reduction of the variance ', &
        sum(moved)/sum(promised)
    print '(/, a, /, a)', '| Next device | rms error of ln tau |', '|---|---|'
    call line('none', start)
    call line('largest expected narrowing', chosen)
    call line('any, on average', typical)
    call line('best in hindsight', best)
    print '(/, a, /, a)', &
        '| Predicted device | none | largest expected narrowing | any, on average |', &
        '|---|---|---|---|'
    do target = 1, size(devices)
        g = draws*(target - 1)
        print '(2a, 3(a, f6.3), a)', '| ', devices(target), ' | ', rms(start(g + 1:g + draws)), &
            ' | ', rms(chosen(g + 1:g + draws)), ' | ', rms(typical(g + 1:g + draws)), ' |'
    end do

contains

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'next_device: '//message
        error stop 1
    end subroutine fail

    subroutine line(name, error)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error(:)
        print '(a, f6.3, a)', '| '//name//' | ', rms(error), ' |'
    end subroutine line

    subroutine study(show)
        ! Expected and real gain of every remaining device for the present target
        logical, intent(in) :: show
        type(random_effects_t) :: law
        type(model_budget_t) :: budget, after
        real(dp) :: power(p + 3, p + 3), own(p + 3), root(p + 1, p + 1), guess, sigma, noise
        real(dp) :: error, variance(size(devices)), new(size(devices)), shift(size(devices)), other
        integer :: number(size(devices)), k, c
        logical :: use(size(y)), open(size(devices))
        number = 0; k = 0
        do c = 1, size(devices)
            if (.not. known(c)) cycle
            k = k + 1; number(c) = k
        end do
        use = known(at)
        call law%fit(x(pack([(k, k=1, size(y))], use), :), pack(y, use), number(pack(at, use)), &
            constraint, value)
        if (law%status /= RANDOM_EFFECTS_OK) call fail('no fit without '//trim(devices(target)))
        call root_of(law%covariance, root)
        call law%predict(center(:, target), guess, sigma)
        error = level(target) - guess
        if (show) then
            print '(/, 3a, f5.2, a, f4.2)', 'Prediction for ', trim(devices(target)), &
                ': ln measured/predicted ', error, ', expected error ', sigma
            print '(a, /, a)', &
                '| Next device | expected error after it | ln measured/predicted |', &
                '|---|---|---|'
        end if
        open = .not. known; open(target) = .false.
        variance = huge(1.0_dp); new = 0; shift = 0
        do c = 1, size(devices)
            if (.not. open(c)) cycle
            ! Unit errors of the law, then the levels of target and candidate
            power = 0; own = 1; own(p + 2:) = law%sigma_device(1)
            power(p + 2, :p + 1) = matmul([1.0_dp, center(:, target) - law%mean], root)
            power(p + 3, :p + 1) = matmul([1.0_dp, center(:, c) - law%mean], root)
            call budget%init(power, own)
            after = budget
            noise = law%sigma_row/sqrt(real(rows(c), dp))
            call after%measure(p + 3, noise)
            call law%predict(center(:, c), other, sigma)
            shift(c) = after%measured_part(p + 2, 1)*(level(c) - other)
            variance(c) = after%sigma(p + 2)**2; new(c) = error - shift(c)
            if (show) print '(3a, f6.3, a, f6.3, a)', '| ', devices(c), ' | ', sqrt(variance(c)), &
                ' | ', new(c), ' |'
            promised = [promised, budget%sigma(p + 2)**2 - variance(c)]
            moved = [moved, shift(c)**2]
        end do
        c = minloc(variance, 1, open)
        start = [start, error]; chosen = [chosen, new(c)]
        typical = [typical, sqrt(sum(new**2, open)/count(open))]
        best = [best, minval(abs(new), open)]
    end subroutine study

    subroutine draw_known()
        real(dp) :: rank(size(devices))
        integer :: k, c
        call random_number(rank)
        rank(target) = 2; known = .false.
        do k = 1, known_devices
            c = minloc(rank, 1); known(c) = .true.; rank(c) = 2
        end do
    end subroutine draw_known

    subroutine root_of(covariance, root)
        ! covariance = root root'. The similarity constraint makes it singular.
        real(dp), intent(in) :: covariance(:, :)
        real(dp), intent(out) :: root(:, :)
        real(dp) :: lambda(size(covariance, 1)), work(64*size(covariance, 1))
        integer :: info, k
        interface
            subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
                import :: dp
                character, intent(in) :: jobz, uplo
                integer, intent(in) :: n, lda, lwork
                real(dp), intent(inout) :: a(lda, *)
                real(dp), intent(out) :: w(*), work(*)
                integer, intent(out) :: info
            end subroutine dsyev
        end interface
        root = covariance
        call dsyev('V', 'U', size(lambda), root, size(lambda), lambda, work, size(work), info)
        if (info /= 0) call fail('eigenvalues of the covariance')
        do k = 1, size(lambda)
            root(:, k) = root(:, k)*sqrt(max(lambda(k), 0.0_dp))
        end do
    end subroutine root_of

    pure real(dp) function rms(error)
        real(dp), intent(in) :: error(:)
        rms = sqrt(sum(error**2)/size(error))
    end function rms

    subroutine read_table()
        ! Columns IND, TOK, DATE, SHOT, TIME, TAUTH, then the inputs
        character(512) :: text
        character(32) :: cell(6 + p)
        real(dp) :: number(p + 1)
        integer :: io, st, k, comma
        allocate (devices(0), y(0), at(0), x(0, p))
        open (newunit=io, file=file, status='old', action='read', iostat=st)
        if (st /= 0) call fail('cannot open '//trim(file))
        read (io, '(a)') text
        if (index(text, 'IND,TOK,DATE,SHOT,TIME,TAUTH,IP,BT,NEL,PLTH,RGEO,DELTA1,KAPPAA,EPS,MEFF') &
            /= 1) call fail('unexpected columns')
        block
            real(dp), allocatable :: table(:, :)
            allocate (table(p, 0))
            do
                read (io, '(a)', iostat=st) text
                if (st /= 0) exit
                cell = ''
                do k = 1, size(cell)
                    comma = index(text, ',')
                    if (comma == 0) comma = len(text)
                    cell(k) = text(:comma - 1); text = text(comma + 1:)
                end do
                if (any(cell(6:) == '')) cycle
                read (cell(6:), *, iostat=st) number
                if (st /= 0) cycle
                if (.not. all(abs(number) > 0)) cycle
                ! One machine with two wall materials is no second device
                if (cell(2) == 'JETILW') cell(2) = 'JET'
                if (cell(2) == 'AUGW') cell(2) = 'AUG'
                if (findloc(devices, cell(2), 1) == 0) devices = [devices, cell(2) (:7)]
                at = [at, findloc(devices, cell(2), 1)]; y = [y, log(abs(number(1)))]
                table = reshape([table, log(abs(number(2:)))], [p, size(y)])
            end do
            x = transpose(table)
        end block
        close (io)
    end subroutine read_table
end program next_device
