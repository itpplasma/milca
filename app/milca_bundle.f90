!> Plasma bundles: check, import from and export to IMAS, run all models, compare two runs (docs/plasma-bundle.md).
!!
!! Usage: milca_bundle check BUNDLE
!!        milca_bundle import FILE... DIRECTORY [--time S] [--cocos N]
!!        milca_bundle export BUNDLE FILE.nc
!!        milca_bundle run BUNDLE DIRECTORY
!!        milca_bundle compare DIRECTORY DIRECTORY
!! BUNDLE is a directory with bundle.nml, such a file, or an IMAS file.
program milca_bundle_program
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_bundle
    use milca_bundle_difference, only: bundle_difference
    use milca_bundle_results, only: results_t, results_write, results_read, results_report, &
        results_compare
    use milca_bundle_run, only: bundle_run_all
    use milca_bundle_imas, only: imas_read, imas_write
    use milca_gfile, only: gfile_read, gfile_write, cocos_known
    use milca_vmec_state, only: vmec_state_t, vmec_state_read
    implicit none
    character(1024), allocatable :: words(:)
    character(:), allocatable :: command, message
    type(bundle_t) :: bundle
    real(dp), allocatable :: time
    integer :: cocos
    call arguments()
    if (size(words) < 2) call usage()
    command = trim(words(1))
    select case (command)
    case ('check')
        if (size(words) /= 2) call usage()
        call load(trim(words(2)))
        call print_notes()
        call summary()
    case ('import')
        if (size(words) < 3) call usage()
        call import_files()
    case ('export')
        if (size(words) /= 3) call usage()
        call load(trim(words(2)))
        call imas_write(trim(words(3)), bundle, message)
        call stop_on(message)
        call print_notes()
    case ('run')
        if (size(words) /= 3) call usage()
        call load(trim(words(2)))
        call run(trim(words(3)))
    case ('compare')
        if (size(words) /= 3) call usage()
        call compare(trim(words(2)), trim(words(3)))
    case default
        call usage()
    end select
contains
    subroutine run(directory)
        !! The bundle is copied first, so that the results stay with their input
        character(*), intent(in) :: directory
        type(results_t) :: results
        character(:), allocatable :: programs
        integer :: io
        call freeze_input(directory//'/input')
        programs = own_directory(directory)
        call bundle_run_all(bundle, directory, programs, results, message)
        call stop_on(message)
        results%code = 'MILCA'
        call results_write(directory, results, message)
        call stop_on(message)
        open (newunit=io, file=directory//'/report.md', status='replace', action='write')
        call results_report(io, results, bundle%notes)
        close (io)
        call results_report(output_unit, results, bundle%notes)
        if (any(results%models%state == 'failed')) call fail('a model failed, see the table of models')
    end subroutine run

    subroutine compare(first, second)
        character(*), intent(in) :: first, second
        type(results_t) :: a, b
        type(bundle_t) :: other
        logical :: same
        call results_read(first, a, message)
        call stop_on(message)
        call results_read(second, b, message)
        call stop_on(message)
        call bundle_read(first//'/input', bundle, message)
        call stop_on(message)
        call bundle_read(second//'/input', other, message)
        call stop_on(message)
        print '(a)', '# '//first//' ('//trim(a%code)//') and '//second//' ('//trim(b%code)//')', ''
        call bundle_difference(output_unit, bundle, other, same)
        call results_compare(output_unit, a, b, same)
    end subroutine compare

    subroutine freeze_input(directory)
        character(*), intent(in) :: directory
        logical, allocatable :: from_file(:)
        logical :: coils_from_file
        integer :: k
        call make_directory(directory)
        ! Files that are written here are not copied
        from_file = bundle%walls%file /= ''; coils_from_file = bundle%coils /= ''
        call bundle_keep_parts(bundle, directory, message)
        call stop_on(message)
        if (bundle%equilibrium == '' .and. allocated(bundle%gfile)) then
            bundle%equilibrium = 'equilibrium.eqdsk'
            call gfile_write(directory//'/equilibrium.eqdsk', bundle%gfile, message)
            call stop_on(message)
        else if (bundle%equilibrium /= '') then
            call keep(bundle%equilibrium, directory)
        end if
        if (coils_from_file) call keep(bundle%coils, directory)
        do k = 1, size(bundle%walls)
            if (from_file(k)) call keep(bundle%walls(k)%file, directory)
        end do
        call bundle_write(directory//'/bundle.nml', bundle, message)
        call stop_on(message)
    end subroutine freeze_input

    subroutine keep(file, directory)
        !! Copies and leaves the name without its path
        character(*), intent(inout) :: file
        character(*), intent(in) :: directory
        character(:), allocatable :: path
        path = trim(file)
        if (path(1:1) /= '/') path = trim(bundle%path)//path
        call copy(path, directory)
        file = base_name(path)
    end subroutine keep

    function own_directory(scratch) result(path)
        !! The other programs of MILCA stand next to this one
        character(*), intent(in) :: scratch
        character(:), allocatable :: path
        character(1024) :: line
        integer :: io, status
        call get_command_argument(0, line)
        call execute_command_line('(cd "$(dirname "$(command -v '//quoted(trim(line))// &
            ')")" && pwd) > '//quoted(scratch//'/programs.txt'), exitstat=status)
        open (newunit=io, file=scratch//'/programs.txt', status='old', action='read')
        read (io, '(a)', iostat=status) line
        close (io, status='delete')
        if (status /= 0) call fail('cannot find the directory of the programs')
        path = trim(line)
    end function own_directory

    subroutine arguments()
        character(1024) :: word, value
        integer :: k, status
        cocos = 0
        allocate (words(0))
        k = 1
        do while (k <= command_argument_count())
            call get_command_argument(k, word)
            if (word == '--time' .or. word == '--cocos') then
                value = ''
                if (k < command_argument_count()) call get_command_argument(k + 1, value)
                if (word == '--time') then
                    allocate (time)
                    read (value, *, iostat=status) time
                else
                    read (value, *, iostat=status) cocos
                end if
                if (status /= 0) call fail(trim(word)//' needs a number')
                k = k + 2
            else
                words = [words, word]
                k = k + 1
            end if
        end do
    end subroutine arguments

    subroutine usage()
        write (error_unit, '(a)') 'usage: milca_bundle check BUNDLE', &
            '       milca_bundle import FILE... DIRECTORY [--time S] [--cocos N]', &
            '       milca_bundle export BUNDLE FILE.nc', &
            '       milca_bundle run BUNDLE DIRECTORY', &
            '       milca_bundle compare DIRECTORY DIRECTORY'
        stop 2, quiet=.true.
    end subroutine usage

    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'milca_bundle: '//text
        stop 1, quiet=.true.
    end subroutine fail

    subroutine stop_on(text)
        character(*), intent(in) :: text
        if (text /= '') call fail(text)
    end subroutine stop_on

    subroutine load(path)
        character(*), intent(in) :: path
        if (file_format(path) == 'netcdf') then
            call bundle_start(bundle)
            call imas_read(path, time, cocos, bundle, message)
            call stop_on(message)
            bundle%device = 'tokamak'
            call bundle_check(bundle, message)
            if (message /= '') message = path//': '//message
            if (index(message, 'which cocos') > 0 .and. cocos == 0) message = message// &
                '. The file breaks the convention of its dictionary, state its own with --cocos'
        else
            call bundle_read(path, bundle, message)
        end if
        call stop_on(message)
    end subroutine load

    subroutine print_notes()
        integer :: k
        do k = 1, size(bundle%notes)
            print '(a)', 'note: '//trim(bundle%notes(k))
        end do
    end subroutine print_notes

    subroutine summary()
        integer :: k
        print '(a)', trim(trim(bundle%device)//' '//bundle%title)
        if (bundle%format /= '') print '(a)', 'equilibrium '//trim(bundle%format)
        if (bundle%coils /= '') print '(a)', 'coils       '//trim(bundle%coils)
        do k = 1, size(bundle%walls)
            print '(a)', 'wall        '//trim(bundle%walls(k)%name)//' '//trim(bundle%walls(k)%format)
        end do
        if (allocated(bundle%rho)) print '(a, i0, a, es10.3, a, es10.3, a)', 'profiles    ', &
            size(bundle%rho), ' radii, n_e(0)', bundle%density(1), ' m^-3, T_e(0)', &
            bundle%temperature(1), ' eV'
        do k = 1, size(bundle%ions)
            print '(a, 2es11.3)', 'ion         '//bundle%ions(k)%name, bundle%ions(k)%density(1), &
                bundle%ions(k)%temperature(1)
        end do
        do k = 1, size(bundle%sources)
            print '(a)', 'source      '//trim(bundle%sources(k)%name)
        end do
        do k = 1, size(bundle%beams)
            print '(a, 2es11.3)', 'beam        '//trim(bundle%beams(k)%name), bundle%beams(k)%power, &
                bundle%beams(k)%energy
        end do
        do k = 1, size(bundle%launchers)
            print '(a, 2es11.3)', 'launcher    '//trim(bundle%launchers(k)%name)//' '// &
                bundle%launchers(k)%mode, bundle%launchers(k)%power, bundle%launchers(k)%frequency
        end do
        do k = 1, size(bundle%antennas)
            print '(a, 2es11.3)', 'antenna     '//trim(bundle%antennas(k)%name), &
                bundle%antennas(k)%power, bundle%antennas(k)%frequency
        end do
        print '(a)', 'complete'
    end subroutine summary

    subroutine import_files()
        character(:), allocatable :: target, path, kind
        character(1024) :: reason
        type(vmec_state_t) :: state
        integer :: k, status
        target = trim(words(size(words)))
        if (file_format(target//'/bundle.nml') /= 'missing') call fail(target//'/bundle.nml exists and '// &
            'may hold profiles that are not in the files. Move it away or name another directory')
        call bundle_start(bundle)
        bundle%device = 'tokamak'
        do k = 2, size(words) - 1
            path = trim(words(k)); kind = file_format(path)
            select case (kind)
            case ('missing'); call fail('cannot open '//path)
            case ('stl')
                bundle%walls = [bundle%walls, wall_t(name=base_name(path), file=base_name(path), &
                    format='stl')]
                call copy(path, target)
            case ('netcdf')
                call vmec_state_read(path, state, status, reason)
                if (status == 0) then
                    bundle%equilibrium = base_name(path); bundle%format = 'wout'
                    if (any(abs(state%xn) > 0.5_dp)) bundle%device = 'stellarator'
                    call copy(path, target)
                else
                    call imas_read(path, time, cocos, bundle, message)
                    call stop_on(message)
                end if
            case default
                if (.not. cocos_known(cocos)) call fail(path//' is taken for a G-EQDSK file. '// &
                    'Its sign convention is needed: --cocos N')
                if (allocated(bundle%gfile)) deallocate (bundle%gfile)
                allocate (bundle%gfile)
                call gfile_read(path, cocos, bundle%gfile, message)
                call stop_on(message)
                bundle%format = 'eqdsk'; bundle%cocos = cocos
            end select
        end do
        bundle%source = 'imported from '//base_name(trim(words(2)))
        call bundle_check(bundle, message)
        if (index(message, 'which cocos') > 0 .and. cocos == 0) message = message// &
            '. The file breaks the convention of its dictionary, state its own with --cocos'
        call stop_on(message)
        call make_directory(target)
        if (allocated(bundle%gfile)) then
            bundle%equilibrium = 'equilibrium.eqdsk'
            call gfile_write(target//'/equilibrium.eqdsk', bundle%gfile, message)
            call stop_on(message)
        end if
        call bundle_keep_parts(bundle, target, message)
        call stop_on(message)
        call bundle_write(target//'/bundle.nml', bundle, message)
        call stop_on(message)
        if (bundle%cocos /= 0) call bundle_note(bundle, 'cocos = '//integer_text(bundle%cocos)// &
            ' says that phi is '//trim(merge('clockwise        ', 'counter-clockwise', &
            mod(bundle%cocos, 2) == 0))//' seen from above. Nothing in a G-EQDSK file can confirm it')
        call print_notes()
    end subroutine import_files

    function base_name(path) result(name)
        character(*), intent(in) :: path
        character(:), allocatable :: name
        name = trim(path(index(path, '/', back=.true.) + 1:))
    end function base_name

    subroutine make_directory(path)
        character(*), intent(in) :: path
        integer :: status
        call execute_command_line('mkdir -p '//quoted(path), exitstat=status)
        if (status /= 0) call fail('cannot make the directory '//path)
    end subroutine make_directory

    subroutine copy(path, directory)
        character(*), intent(in) :: path, directory
        integer :: status
        call make_directory(directory)
        call execute_command_line('cp '//quoted(path)//' '//quoted(directory), exitstat=status)
        if (status /= 0) call fail('cannot copy '//path//' to '//directory)
    end subroutine copy

    function quoted(path) result(word)
        !! One word for the shell
        character(*), intent(in) :: path
        character(:), allocatable :: word
        integer :: k
        word = "'"
        do k = 1, len_trim(path)
            if (path(k:k) == "'") then
                word = word//"'\''"
            else
                word = word//path(k:k)
            end if
        end do
        word = word//"'"
    end function quoted
end program milca_bundle_program
