program test_edge_impurity_app_rates
    ! Rate coefficients through the atomic-data interface in the trace-impurity
    ! application (docs/edge-impurities.md): test/edge_impurity_slab_rates.nml
    ! reads as MILCA tables the constant coefficients of
    ! test/edge_impurity_slab.nml. The result records the provenance of each
    ! rate (dataset, version, units, validity range), reports no query outside
    ! the ranges, closes its ledger, and its densities by charge state and
    ! deposition per wall element agree with the constant-rate run within
    ! three standard errors of the difference. Both runs use the same seed,
    ! so with equal rates they differ only by the rounding of the table
    ! evaluation; a rate of the wrong charge state changes the charge-state
    ! balance and fails by many standard errors. With FORMAT adf11 the
    ! coefficients come from synthetic iso-nuclear ADF11 files
    ! (test/edge_impurity_slab_adf11.nml): block Z1 = Z + 1 of scd ionises
    ! charge Z, block Z1 = Z of acd recombines it, and each record carries
    ! the SHA-256 of its file. Arguments: CONSTANT DATA [milca|adf11].
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortio, only: fortio_file_t, fortio_status_t, hdf5_attribute_t
    implicit none
    type(fortio_file_t) :: a, b
    type(fortio_status_t) :: st
    type(hdf5_attribute_t), allocatable :: att(:)
    real(dp) :: launched, residual, out_of_range
    real(dp), allocatable :: counts(:)
    character(len=512) :: path(2)
    character(len=8) :: form
    character(len=16) :: z_text
    character(len=:), allocatable :: record
    integer :: k, z, failures

    if (command_argument_count() < 2 .or. command_argument_count() > 3) &
        error stop 'usage: test_edge_impurity_app_rates CONSTANT DATA [milca|adf11]'
    do k = 1, 2
        call get_command_argument(k, path(k))
    end do
    form = 'milca'
    if (command_argument_count() == 3) call get_command_argument(3, form)
    if (form /= 'milca' .and. form /= 'adf11') error stop 'FORMAT is milca or adf11'
    failures = 0
    call a%open(trim(path(1)), st); if (.not. st%ok()) error stop 'open constant-rate result'
    call b%open(trim(path(2)), st); if (.not. st%ok()) error stop 'open data-rate result'

    ! provenance of every rate: ionisation of C0..C5+, recombination of C+..C6+
    call b%get_attributes('/', att, st); if (.not. st%ok()) error stop 'attributes'
    call expect('rates recorded as data', index(text('rates'), 'data:') == 1)
    do z = 0, 6
        write (z_text, '(i0)') z
        record = text('data_rate_ionisation_'//trim(z_text))
        if (z < 6) then
            if (form == 'milca') then
                call expect('ionisation rate of charge '//trim(z_text)//' with dataset, version, '// &
                    'units and range', index(record, 'dataset: MILCA test rates C ionisation '// &
                    trim(z_text)) > 0 .and. index(record, 'version: 1') > 0 .and. &
                    index(record, 'y m3/s') > 0 .and. index(record, 'x range: 1.00000E-01') > 0)
            else
                call expect('ionisation rate of charge '//trim(z_text)//' from scd block Z1 = '// &
                    trim(z_label(z + 1))//' with hash, units and ranges', &
                    adf11_record(record, 'scd96_c.dat', z + 1))
            end if
        else
            call expect('no ionisation rate of the bare nucleus', record == '(absent)')
        end if
        record = text('data_rate_recombination_'//trim(z_text))
        if (z > 0) then
            if (form == 'milca') then
                call expect('recombination rate of charge '//trim(z_text)//' with dataset and range', &
                    index(record, 'dataset: MILCA test rates C recombination') > 0 .and. &
                    index(record, 'x range: 1.00000E-01  1.00000E+04') > 0)
            else
                call expect('recombination rate of charge '//trim(z_text)//' from acd block Z1 = '// &
                    trim(z_label(z))//' with hash, units and ranges', &
                    adf11_record(record, 'acd96_c.dat', z))
            end if
        else
            call expect('no recombination rate of the atom', record == '(absent)')
        end if
    end do
    call expect('run status ok', text('run_status') == '0')
    call b%read('/queries_out_of_range', out_of_range, st)
    call expect('no query outside the data ranges', st%ok() .and. out_of_range == 0)
    call b%read_numeric_r64_flat('/rate_queries_out_of_range', counts, st)
    call expect('per-rate out-of-range counts for charge 0..6, ionisation and recombination', &
        st%ok() .and. size(counts) == 14 .and. all(counts == 0))
    call b%read('/surface_queries_out_of_range', out_of_range, st)
    call expect('no surface-data query outside the data ranges', st%ok() .and. out_of_range == 0)
    call b%read('/launched', launched, st)
    call b%read('/ledger_residual', residual, st)
    call expect('ledger closes', st%ok() .and. launched > 0 .and. abs(residual) <= 1e-10_dp*launched)

    ! same physics as the constant-rate run
    call compare('density', 'density_se')
    call compare('deposition', 'deposition_se')
    call a%close(st); call b%close(st)
    if (failures > 0) then
        print '(a,i0,a)', 'FAIL ', failures, ' comparisons'
        error stop 1
    end if
    print '(a)', 'PASS edge_impurity_rates ('//trim(form)//')'

contains
    function z_label(z) result(t)
        integer, intent(in) :: z
        character(len=8) :: t
        write (t, '(i0)') z
    end function

    ! Record of an ADF11 block: file, block label, 64 hexadecimal digits of
    ! SHA-256, units and the temperature and density ranges of the file.
    logical function adf11_record(record, file, z1)
        character(*), intent(in) :: record, file
        integer, intent(in) :: z1
        integer :: at
        adf11_record = index(record, 'dataset: ADAS ADF11 '//file) > 0 .and. &
            index(record, 'isotope: Z1 = '//trim(z_label(z1))//achar(10)) > 0 .and. &
            index(record, 'y m3/s') > 0 .and. &
            index(record, 'x range: 1.00000E-01  1.00000E+04') > 0 .and. &
            index(record, 'second range: 1.00000E+16  1.00000E+22') > 0
        at = index(record, 'sha256: ')
        if (at == 0 .or. len(record) < at + 8 + 63) then
            adf11_record = .false.
        else
            adf11_record = adf11_record .and. &
                verify(record(at + 8:at + 8 + 63), '0123456789abcdef') == 0
        end if
    end function


    ! Largest |a - b|/sqrt(se_a^2 + se_b^2) over all entries with a
    ! nonzero standard error, at most 3 (or both entries without error equal).
    subroutine compare(name, se_name)
        character(*), intent(in) :: name, se_name
        real(dp), allocatable :: va(:), vb(:), sa(:), sb(:)
        real(dp) :: worst, d
        integer :: i, n
        call a%read_numeric_r64_flat('/'//name, va, st); if (.not. st%ok()) error stop name
        call b%read_numeric_r64_flat('/'//name, vb, st); if (.not. st%ok()) error stop name
        call a%read_numeric_r64_flat('/'//se_name, sa, st); if (.not. st%ok()) error stop se_name
        call b%read_numeric_r64_flat('/'//se_name, sb, st); if (.not. st%ok()) error stop se_name
        if (size(va) /= size(vb)) then
            call expect(name//': same shape', .false.)
            return
        end if
        worst = 0; n = 0
        do i = 1, size(va)
            d = sqrt(sa(i)**2 + sb(i)**2)
            if (d > 0) then
                worst = max(worst, abs(va(i) - vb(i))/d)
                n = n + 1
            else if (va(i) /= vb(i)) then
                worst = huge(1.0_dp)
            end if
        end do
        print '(a,a,i0,a,es10.3,a)', name, ': ', n, ' entries with errors, largest difference ', &
            worst, ' standard errors'
        call expect(name//' agrees with the constant-rate run (3 s.e.)', n > 0 .and. worst <= 3)
    end subroutine

    subroutine expect(what, ok)
        character(*), intent(in) :: what
        logical, intent(in) :: ok
        print '(a,1x,a)', merge('ok  ', 'FAIL', ok), what
        if (.not. ok) failures = failures + 1
    end subroutine

    function text(name) result(value)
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
end program test_edge_impurity_app_rates
