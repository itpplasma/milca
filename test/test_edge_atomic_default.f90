program test_edge_atomic_default
    ! The fetched open default data (tools/fetch_atomic_data.sh) against the
    ! owned fits. CollisionDB D110652 tabulates the Janev et al. (1987) fit
    ! of e + H ionization and must agree with the owned coefficients to the
    ! four printed digits. pwiDB D+ on W at normal incidence (Eckstein 2007
    ! fit values and the 1982 measurements) is compared with the
    ! Yamamura-Tawara (1996) yield, an independent empirical fit, above
    ! 2 E_th where both fits are constrained by data, within a factor 2.
    ! Skips (77) when the data directory MILCA_ATOMIC_DATA_DIR, by default
    ! $HOME/.cache/milca/atomic-data, has not been fetched.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data
    use milca_edge_atomic_fits
    use milca_edge_atomic_readers
    implicit none
    character(:), allocatable :: root
    type(atomic_data_t) :: table, fit
    real(dp) :: t, k_table, k_fit, unused, worst, ratio_min, ratio_max, e, y_data, y_fit
    integer :: status, i, n
    logical :: present_files(2)
    character(*), parameter :: eckstein = '10.1007/978-3-540-44502-9_3'

    root = data_root()
    inquire (file=root//'collisiondb/110652.txt', exist=present_files(1))
    inquire (file=root//'pwidb/psi_all.json', exist=present_files(2))
    if (.not. all(present_files)) then
        print '(2a)', 'SKIP: default atomic data not fetched under ', root
        stop 77
    end if

    call atomic_read_collisiondb(root//'collisiondb/110652.txt', table, status)
    call require(status == ATOMIC_OK, 'CollisionDB D110652 read')
    call require(len_trim(table%provenance%sha256) == 64, 'release SHA-256 recorded')
    call janev_h_ionization(fit, status)
    worst = 0; n = 0
    do i = 0, 200
        t = 2.0_dp*1.0e4_dp**(i/200.0_dp)
        call atomic_eval(table, t, 0.0_dp, k_table, unused, unused, status)
        if (status /= ATOMIC_OK) cycle
        call atomic_eval(fit, t, 0.0_dp, k_fit, unused, unused, status)
        worst = max(worst, abs(k_table/k_fit - 1)); n = n + 1
    end do
    print '(a,i0,a,es10.3)', 'CollisionDB D110652 vs owned Janev fit, ', n, &
        ' temperatures, max relative difference ', worst
    call require(n > 150 .and. worst < 2e-3_dp, 'CollisionDB table reproduces the Janev fit')

    call yamamura_tawara(fit, 'D', 1.0_dp, 2.0141_dp, 'W', 183.84_dp, status)
    call compare_yield(eckstein, 'Eckstein 2007 fit values', 0.5_dp, 2.0_dp)
    call compare_yield('10.1016/0022-3115(82)90295-1', 'measurements 1982', 0.5_dp, 2.0_dp)
    print '(a)', 'default atomic data agree with the owned fits'

contains

    subroutine compare_yield(match, label, low, high)
        character(*), intent(in) :: match, label
        real(dp), intent(in) :: low, high
        type(atomic_data_t) :: pwi
        integer :: j
        call atomic_read_pwidb(root//'pwidb/psi_all.json', 'Sputtering', 'W', 'D+', 0.0_dp, &
            match, pwi, status)
        call require(status == ATOMIC_OK, 'pwiDB D+ on W read: '//label)
        ratio_min = huge(1.0_dp); ratio_max = 0; n = 0
        do j = 0, 100
            e = pwi%provenance%x_range(1)*(pwi%provenance%x_range(2)/pwi%provenance%x_range(1)) &
                **(j/100.0_dp)
            if (e < 2*fit%yt%eth .or. e > 1e4_dp) cycle
            call atomic_eval(pwi, e, 0.0_dp, y_data, unused, unused, status)
            call atomic_eval(fit, e, 0.0_dp, y_fit, unused, unused, status)
            ratio_min = min(ratio_min, y_fit/y_data); ratio_max = max(ratio_max, y_fit/y_data)
            n = n + 1
        end do
        print '(a,a,a,i0,a,f6.3,a,f6.3)', 'Yamamura-Tawara / pwiDB D->W (', label, '), ', n, &
            ' energies in [2 E_th, 10 keV]: ratio ', ratio_min, ' to ', ratio_max
        call require(n > 0, 'pwiDB series overlaps [2 E_th, 10 keV]: '//label)
        call require(ratio_min > low .and. ratio_max < high, 'fits agree within the band: '//label)
    end subroutine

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
end program test_edge_atomic_default
