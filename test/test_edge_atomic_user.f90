program test_edge_atomic_user
    ! Datasets the user holds, read from the directory MILCA_ATOMIC_DATA_USER;
    ! skips (77) when it is unset. Each file present is compared with the
    ! owned Janev et al. (1987) H ionization fit, and absent files are
    ! listed, not failed:
    !   hydhel.tex  H.2 2.1.5 prints the same coefficients (agreement 1e-12);
    !   amjuel.tex  H.4 2.1.5, the Sawada-Fujimoto collisional-radiative
    !               effective rate, at n_e = 1e14 m^-3 (its low-density
    !               limit), where multi-step ionization is negligible;
    !   scd12_h.dat ADF11 effective ionization, Z1 = 1, at its lowest density.
    ! The last two are different physics models from the single-step fit,
    ! so they are compared within a factor band over 5 eV to 1 keV.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data
    use milca_edge_atomic_fits
    use milca_edge_atomic_readers
    implicit none
    character(1024) :: value
    character(:), allocatable :: root
    type(atomic_data_t) :: janev, data
    integer :: length, status, used
    logical :: exists

    call get_environment_variable('MILCA_ATOMIC_DATA_USER', value, length, status)
    if (status /= 0 .or. length == 0) then
        print '(a)', 'SKIP: MILCA_ATOMIC_DATA_USER is not set'
        stop 77
    end if
    root = trim(value)
    if (root(len(root):) /= '/') root = root//'/'
    call janev_h_ionization(janev, status)
    used = 0

    inquire (file=root//'hydhel.tex', exist=exists)
    if (exists) then
        call atomic_read_amjuel(root//'hydhel.tex', 'H.2', '2.1.5', data, status)
        call require(status == ATOMIC_OK, 'HYDHEL H.2 2.1.5 read')
        call compare('HYDHEL H.2 2.1.5', data, 1.0e14_dp, 1.0_dp - 1e-12_dp, 1.0_dp + 1e-12_dp)
    else
        print '(a)', 'absent: hydhel.tex'
    end if
    inquire (file=root//'amjuel.tex', exist=exists)
    if (exists) then
        call atomic_read_amjuel(root//'amjuel.tex', 'H.4', '2.1.5', data, status)
        call require(status == ATOMIC_OK, 'AMJUEL H.4 2.1.5 read')
        call compare('AMJUEL H.4 2.1.5 at 1e14 m^-3', data, 1.0e14_dp, 0.5_dp, 2.0_dp)
    else
        print '(a)', 'absent: amjuel.tex'
    end if
    inquire (file=root//'scd12_h.dat', exist=exists)
    if (exists) then
        call atomic_read_adf11(root//'scd12_h.dat', 1, data, status)
        call require(status == ATOMIC_OK, 'ADF11 scd12_h Z1 = 1 read')
        call compare('ADF11 scd12_h at lowest density', data, data%provenance%second_range(1), &
            0.5_dp, 2.0_dp)
    else
        print '(a)', 'absent: scd12_h.dat'
    end if
    if (used == 0) then
        print '(2a)', 'SKIP: no known dataset under ', root
        stop 77
    end if
    print '(a)', 'user atomic data agree with the owned fits'

contains

    subroutine compare(label, data, density, low, high)
        character(*), intent(in) :: label
        type(atomic_data_t), intent(in) :: data
        real(dp), intent(in) :: density, low, high
        real(dp) :: t, k, k_fit, unused, rmin, rmax
        integer :: i, n
        rmin = huge(1.0_dp); rmax = 0; n = 0
        do i = 0, 100
            t = 5.0_dp*200.0_dp**(i/100.0_dp)
            call atomic_eval(data, t, density, k, unused, unused, status)
            if (status /= ATOMIC_OK) cycle
            call atomic_eval(janev, t, 0.0_dp, k_fit, unused, unused, status)
            rmin = min(rmin, k/k_fit); rmax = max(rmax, k/k_fit); n = n + 1
        end do
        print '(a,a,i0,a,es14.7,a,es14.7)', label, ': ', n, ' temperatures in [5 eV, 1 keV], '// &
            'ratio to Janev fit ', rmin, ' to ', rmax
        call require(n > 50, label//' covers [5 eV, 1 keV]')
        call require(rmin >= low .and. rmax <= high, label//' within its band')
        used = used + 1
    end subroutine

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAILED: ', what
            error stop 1
        end if
    end subroutine
end program test_edge_atomic_user
