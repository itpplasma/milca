!> Normalised D11* of mono_coefficients_3d on one surface of a Boozer file
!! over pairs (nu*, v_E) in the ICNTS conventions (Beidler et al. 2011),
!! r = a sqrt(s) with a, R0 of the file header and B0 the (0, 0) harmonic.
!! Usage: icnts_scan FILE S N_THETA N_ZETA N_LEG NU* V_E [NU* V_E ...]
program icnts_scan
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    use milca_dk_mono, only: mono_coefficients_t, mono_coefficients_3d
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_icnts
    implicit none
    type(boozer_file_t) :: eq
    type(boozer_surface_t) :: surf
    type(mono_coefficients_t) :: c
    real(dp), allocatable :: b(:, :)
    real(dp) :: s, b0, q, ig, kappa, psi_r, nustar, ve, d11_star, nu, omega, unused
    integer :: st, nt, nz, nl, k
    character(1024) :: path, arg
    call get_command_argument(1, path)
    call get_command_argument(2, arg); read (arg, *) s
    call get_command_argument(3, arg); read (arg, *) nt
    call get_command_argument(4, arg); read (arg, *) nz
    call get_command_argument(5, arg); read (arg, *) nl
    call load_boozer_file(trim(path), eq, st)
    if (st /= BOOZER_OK) error stop 'cannot read the Boozer file'
    call boozer_surface(eq, s, surf, st)
    if (st /= BOOZER_OK) error stop 'surface outside the file'
    call dk_surface_geometry(surf, nt, nz, b, b0, q, ig, kappa, st)
    if (st /= DKS_OK) error stop 'bad surface grid'
    psi_r = surf%psi_prime*2*sqrt(s)/eq%d%a
    do k = 6, command_argument_count() - 1, 2
        call get_command_argument(k, arg); read (arg, *) nustar
        call get_command_argument(k + 1, arg); read (arg, *) ve
        call dk_ambipolar_icnts(0.0_dp, nustar, ve, surf%g_cov, surf%i_cov, abs(surf%iota), &
            b0, eq%d%R, psi_r, surf%iota, unused, nu, omega)
        call mono_coefficients_3d(b, eq%d%nper, q, ig, kappa, nu, nl, c, st, omega_e=omega)
        call dk_ambipolar_icnts(c%d11, nustar, ve, surf%g_cov, surf%i_cov, abs(surf%iota), &
            b0, eq%d%R, psi_r, surf%iota, d11_star, nu, omega)
        print '(es11.3,es11.3,i4,i4,i5,i3,es16.8)', nustar, ve, nt, nz, nl, st, d11_star
    end do
end program icnts_scan
