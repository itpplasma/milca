!> Shear-Alfven continuum of a Boozer .bc equilibrium (milca_alfven_continuum).
!! Usage: alfven_continuum INPUT. INPUT, SI units, free format:
!!   equilibrium .bc path
!!   mass density [kg/m^3] ntheta nphi (grid over one field period) parity
!!   (0 complex harmonics, +1 cos, -1 sin on a stellarator-symmetric file)
!!   number of harmonics, then per harmonic: m n (n over the whole torus,
!!   phase m theta - n phi_B in the chart of the file)
!!   number of surfaces, then their s (normalized toroidal flux)
!! Prints per surface and branch: s, frequency omega/(2 pi) [kHz], and m, n of
!! the dominant harmonic. Ends with an error when a surface fails.
program alfven_continuum
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, BOOZER_OK
    use milca_alfven_continuum, only: alfven_continuum_profile, ALFVEN_OK
    implicit none
    type(boozer_file_t) :: bf
    character(1024) :: path, bc_path
    real(dp) :: rho
    real(dp), allocatable :: s(:), omega2(:, :)
    integer, allocatable :: m(:), n(:), dominant(:, :), status(:)
    integer :: unit, ntheta, nphi, parity, nh, ns, j, k, d, st

    if (command_argument_count() /= 1) error stop 'usage: alfven_continuum INPUT'
    call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status='old', action='read')
    read (unit, '(a)') bc_path
    read (unit, *) rho, ntheta, nphi, parity
    read (unit, *) nh
    allocate (m(nh), n(nh))
    read (unit, *) (m(j), n(j), j=1, nh)
    read (unit, *) ns
    allocate (s(ns))
    read (unit, *) s
    close (unit)

    call load_boozer_file(trim(adjustl(bc_path)), bf, st)
    if (st /= BOOZER_OK) error stop 'cannot read the equilibrium file'
    allocate (omega2(nh, ns), dominant(nh, ns), status(ns))
    call alfven_continuum_profile(bf, s, m, n, rho, ntheta, nphi, omega2, dominant, status, &
        parity)
    do k = 1, ns
        if (status(k) /= ALFVEN_OK) cycle
        do j = 1, nh
            d = dominant(j, k)
            print '(es24.16, es24.16, 2i6)', s(k), &
                sign(sqrt(abs(omega2(j, k))), omega2(j, k))/(8*atan(1.0_dp))/1e3_dp, m(d), n(d)
        end do
    end do
    if (any(status /= ALFVEN_OK)) error stop 'a surface failed'
end program alfven_continuum
