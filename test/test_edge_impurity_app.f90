program test_edge_impurity_app
    ! Repeat test of the trace-impurity application (docs/edge-impurities.md):
    ! two runs of test/edge_impurity_slab.nml give identical numeric
    ! variables and global attributes (except the creation time); the
    ! result records the SHA-256 of the background file, the force model,
    ! ln Lambda, the impact-energy model, the data provenance and the seed;
    ! the ledger closes. Arguments: FIRST SECOND BACKGROUND.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortio, only: fortio_file_t, fortio_status_t, hdf5_attribute_t
    use milca_mhd_perturbation_n, only: sha256_file
    implicit none
    type(fortio_file_t) :: a, b
    type(fortio_status_t) :: st
    type(hdf5_attribute_t), allocatable :: att_a(:), att_b(:)
    character(len=:), allocatable :: names(:)
    logical, allocatable :: groups(:)
    real(dp), allocatable :: va(:), vb(:)
    real(dp) :: launched, residual
    character(len=512) :: path(3)
    character(len=64) :: sha
    integer :: k, compared, failures, status

    if (command_argument_count() /= 3) error stop 'usage: test_edge_impurity_app FIRST SECOND BACKGROUND'
    do k = 1, 3
        call get_command_argument(k, path(k))
    end do
    failures = 0
    call a%open(trim(path(1)), st); if (.not. st%ok()) error stop 'open first'
    call b%open(trim(path(2)), st); if (.not. st%ok()) error stop 'open second'

    ! numeric variables
    call a%list_children('/', names, groups, st)
    if (.not. st%ok()) error stop 'list'
    compared = 0
    do k = 1, size(names)
        if (groups(k)) cycle
        call a%read_numeric_r64_flat('/'//trim(names(k)), va, st)
        if (.not. st%ok()) then
            st = fortio_status_t()
            cycle
        end if
        call b%read_numeric_r64_flat('/'//trim(names(k)), vb, st)
        if (.not. st%ok()) then
            call fail('missing in the second result: '//trim(names(k)))
            st = fortio_status_t()
            cycle
        end if
        compared = compared + 1
        if (size(va) /= size(vb)) then
            call fail('shape differs: '//trim(names(k)))
        else if (any(va /= vb .and. .not. (va /= va .and. vb /= vb))) then
            call fail('values differ: '//trim(names(k)))
        end if
    end do
    print '(a,i0,a)', 'compared ', compared, ' numeric variables'
    call expect('at least 30 numeric variables', compared >= 30)

    ! global attributes
    call a%get_attributes('/', att_a, st); if (.not. st%ok()) error stop 'attributes'
    call b%get_attributes('/', att_b, st); if (.not. st%ok()) error stop 'attributes'
    call expect('same attribute count', size(att_a) == size(att_b))
    do k = 1, size(att_a)
        if (trim(att_a(k)%name) == 'created_utc') cycle
        if (text(att_b, att_a(k)%name) /= text(att_a, att_a(k)%name)) &
            call fail('attribute differs: '//trim(att_a(k)%name))
    end do

    ! provenance
    call sha256_file(trim(path(3)), sha, status)
    call expect('background hash recorded', status == 0 .and. text(att_a, 'background_sha256') == sha)
    call expect('background schema', text(att_a, 'background_schema') == 'milca-edge-background-v1')
    call expect('force model recorded', index(text(att_a, 'force_model'), 'fluid: Stangeby (2000)') == 1)
    call expect('impact-energy model recorded', index(text(att_a, 'impact_energy_model'), 'mean') == 1)
    call expect('seed recorded', text(att_a, 'seed') == '7')
    call expect('yield data provenance', index(text(att_a, 'data_yield_background_ions'), &
        'D -> C') > 0 .and. index(text(att_a, 'data_yield_background_ions'), 'version:') > 0)
    call expect('run status ok', text(att_a, 'run_status') == '0')
    ! the runs with scaled data state their status (3: no steady state of
    ! self-sputtering, without numbers)
    print '(8a)', 'data-effect run status: yield_low ', text(att_a, 'run_status_yield_low'), &
        ', yield_high ', text(att_a, 'run_status_yield_high'), ', reflection_low ', &
        text(att_a, 'run_status_reflection_low'), ', reflection_high ', &
        text(att_a, 'run_status_reflection_high')
    call expect('data-effect run status recorded', text(att_a, 'run_status_yield_low') /= '(absent)' &
        .and. text(att_a, 'run_status_yield_high') /= '(absent)' .and. &
        text(att_a, 'run_status_reflection_low') /= '(absent)' .and. &
        text(att_a, 'run_status_reflection_high') /= '(absent)')
    call a%read('/lnlambda', launched, st)
    call expect('ln Lambda recorded', st%ok() .and. launched == 15)

    ! ledger
    call a%read('/launched', launched, st)
    call a%read('/ledger_residual', residual, st)
    call expect('ledger closes', st%ok() .and. launched > 0 .and. abs(residual) <= 1e-10_dp*launched)
    ! prompt return: recorded, and a part of the deposition (the B1 slab
    ! targets are normal to B, so no pre-sheath drop: ions near the targets
    ! return on their first gyration in the file's field only)
    call expect('prompt-return model recorded', index(text(att_a, 'prompt_return'), 'presheath') == 1)
    ! default ion path limit: half a bin of the 20 bins along the line of
    ! length 2 L (L = half_length of the background file)
    block
        type(fortio_file_t) :: bgf
        real(dp), allocatable :: half(:, :, :)
        character(len=32) :: want
        call bgf%open(trim(path(3)), st)
        call bgf%read('half_length', half, st)
        call expect('half length read', st%ok() .and. allocated(half))
        if (allocated(half)) then
            write (want, '(es12.5)') 0.5_dp*2*half(1, 1, 1)/20
            print '(2a)', 'ion step: ', text(att_a, 'ion_step')
            call expect('default path limit of half a bin recorded', &
                index(text(att_a, 'ion_step'), 'path at most '//trim(adjustl(want))//' m') > 0)
        end if
        call bgf%close(st)
    end block
    block
        real(dp) :: deposited, prompt
        call a%read('/deposited', deposited, st)
        call a%read('/deposited_prompt', prompt, st)
        call expect('prompt deposition within the deposition', st%ok() .and. prompt > 0 .and. &
            prompt <= deposited)
    end block
    call a%close(st); call b%close(st)
    if (failures > 0) then
        print '(a,i0,a)', 'FAIL ', failures, ' comparisons'
        error stop 1
    end if
    print '(a)', 'PASS edge_impurity_repeat'

contains

    subroutine fail(what)
        character(*), intent(in) :: what
        print '(a,1x,a)', 'FAIL', what
        failures = failures + 1
    end subroutine

    subroutine expect(what, ok)
        character(*), intent(in) :: what
        logical, intent(in) :: ok
        print '(a,1x,a)', merge('ok  ', 'FAIL', ok), what
        if (.not. ok) failures = failures + 1
    end subroutine

    function text(att, name) result(value)
        type(hdf5_attribute_t), intent(in) :: att(:)
        character(*), intent(in) :: name
        character(len=:), allocatable :: value
        integer :: n
        value = '(absent)'
        do n = 1, size(att)
            if (trim(att(n)%name) /= trim(name)) cycle
            if (allocated(att(n)%value_text)) value = att(n)%value_text
            return
        end do
    end function
end program test_edge_impurity_app
