program test_edge_charge_state_default
    ! Carbon charge-state balance from the fetched open default data: the
    ! CollisionDB ionization rate coefficients of Phaneuf, Janev and Pindzola
    ! (ORNL-6090, 1987; records D110737 to D110742) with the recombination of
    ! Shull and van Steenberg (1982). Checks that the records enter through
    ! the data interface as the ionization of C^k+ in order, that the
    ! balance conserves the atoms, and that the residence-time balance tends
    ! to coronal equilibrium. Prints the coronal fractions next to those of
    ! the Shull and van Steenberg ionization rates; the two ionization data
    ! sets differ by up to a factor 2. Skips (77) when the data directory
    ! MILCA_ATOMIC_DATA_DIR, by default $HOME/.cache/milca/atomic-data, has
    ! not been fetched. The temperatures lie in the ranges of all records
    ! (C4+ and C5+ from 40 eV, Shull and van Steenberg to 862 eV).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data
    use milca_edge_atomic_fits
    use milca_edge_atomic_readers
    use milca_edge_charge_state
    implicit none
    character(:), allocatable :: root
    character(6) :: record
    character(16) :: expected
    type(atomic_data_t) :: ion(6), rec(6), ion_sv(6)
    real(dp) :: f(0:6), fc(0:6), fs(0:6), d(0:6), te(4) = [50.0_dp, 100.0_dp, 300.0_dp, 800.0_dp]
    real(dp) :: defect(2)
    integer :: status, k, i
    logical :: exists

    root = data_root()
    do k = 0, 5
        write (record, '(i6)') 110737 + k
        inquire (file=root//'collisiondb/'//record//'.txt', exist=exists)
        if (.not. exists) then
            print '(2a)', 'SKIP: carbon CollisionDB records not fetched under ', root
            stop 77
        end if
        call atomic_read_collisiondb(root//'collisiondb/'//record//'.txt', ion(k + 1), status)
        call require(status == ATOMIC_OK, 'CollisionDB D'//record//' read')
        ! the reactant and a blank: 'e- + C ', 'e- + C+ ', 'e- + C+2 ', ...
        write (expected, '(a,i0)') 'e- + C+', k
        if (k == 0) expected = 'e- + C'
        if (k == 1) expected = 'e- + C+'
        call require(index(ion(k + 1)%provenance%process, trim(expected)//' ') == 1, &
            'D'//record//' is the ionization of C'//achar(48 + k)//'+')
        call shull_van_steenberg(rec(k + 1), 'C', k, .false., status)
        call shull_van_steenberg(ion_sv(k + 1), 'C', k, .true., status)
    end do

    print '(a)', ' T_e/eV  state  f(CollisionDB)  f(Shull-van Steenberg)'
    do i = 1, size(te)
        call charge_state_balance(ion, rec, te(i), 1e19_dp, fc, d, status)
        call require(status == CHARGE_OK, 'coronal balance')
        call require(abs(sum(fc) - 1) < 1e-14_dp, 'coronal fractions sum to 1')
        call charge_state_balance(ion_sv, rec, te(i), 1e19_dp, fs, d, status)
        do k = 0, 6
            if (max(fc(k), fs(k)) > 1e-2_dp) print '(f8.1,i5,2f14.4)', te(i), k, fc(k), fs(k)
        end do
        call charge_state_balance(ion, rec, te(i), 1e19_dp, f, d, status, ne_tau=1e22_dp)
        defect(1) = maxval(abs(f - fc))
        print '(a,es10.2)', '   |sum f - 1| at n_e tau = 1e22 s/m^3: ', abs(sum(f) - 1)
        ! the solve's rounding grows with x S, about 1e7 here
        call require(abs(sum(f) - 1) < 1e-8_dp, 'residence fractions sum to 1')
        call charge_state_balance(ion, rec, te(i), 1e19_dp, f, d, status, ne_tau=1e24_dp)
        defect(2) = maxval(abs(f - fc))
        call require(defect(2) < defect(1) .and. defect(2) < 1e-3_dp, &
            'residence balance tends to coronal equilibrium')
    end do
    print '(a)', 'carbon balance from the CollisionDB ionization data passes'

contains

    function data_root() result(path)
        character(:), allocatable :: path
        character(1024) :: value
        integer :: length, env_status
        call get_environment_variable('MILCA_ATOMIC_DATA_DIR', value, length, env_status)
        if (env_status == 0 .and. length > 0) then
            path = trim(value)
        else
            call get_environment_variable('HOME', value, length, env_status)
            path = trim(value)//'/.cache/milca/atomic-data'
        end if
        if (path(len(path):) /= '/') path = path//'/'
    end function

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAILED: ', what
            error stop 1
        end if
    end subroutine
end program test_edge_charge_state_default
