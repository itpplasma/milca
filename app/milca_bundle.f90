!> Plasma bundles: check, import from and export to IMAS (docs/plasma-bundle.md).
!!
!! Usage: milca_bundle check BUNDLE
!!        milca_bundle import FILE... DIRECTORY [--time S] [--cocos N]
!!        milca_bundle export BUNDLE FILE.nc
!! BUNDLE is a directory with bundle.nml, such a file, or an IMAS file.
program milca_bundle_program
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_bundle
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
    case default
        call usage()
    end select
contains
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
            '       milca_bundle export BUNDLE FILE.nc'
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
            call empty(bundle)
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
        if (bundle%format == 'wout') call check_wout()
    end subroutine load

    subroutine empty(b)
        type(bundle_t), intent(out) :: b
        allocate (b%ions(0), b%sources(0), b%beams(0), b%launchers(0), b%antennas(0), b%walls(0), &
            b%notes(0))
    end subroutine empty

    subroutine check_wout()
        type(vmec_state_t) :: state
        character(1024) :: reason
        character(:), allocatable :: path
        integer :: status
        path = trim(bundle%equilibrium)
        if (path(1:1) /= '/') path = trim(bundle%path)//path
        call vmec_state_read(path, state, status, reason)
        if (status /= 0) call fail('&equilibrium: '//path//': '//trim(reason))
        if (bundle%device == 'tokamak' .and. any(abs(state%xn) > 0.5_dp)) call fail( &
            "&bundle: device = 'tokamak', but the equilibrium depends on the toroidal angle")
    end subroutine check_wout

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
        call empty(bundle)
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
        call bundle_write(target//'/bundle.nml', bundle, message)
        call stop_on(message)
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
