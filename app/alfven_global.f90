!> Global shear-Alfven eigenmodes of a Boozer .bc equilibrium (milca_alfven_global).
!! Usage: alfven_global INPUT [PROFILES]. INPUT, SI units, free format:
!!   equilibrium .bc path
!!   mass density [kg/m^3] ntheta nphi (grid over one field period)
!!   elements order s_in s_out
!!   number of harmonics, then per harmonic: m n (one toroidal family)
!!   target frequency [kHz] and number of modes (0: all, dense solve)
!! Prints per mode: f [kHz] (negative for omega^2 < 0), the relative residual,
!! m and n of the harmonic with the largest amplitude and the s of its peak.
!! PROFILES receives per mode and node: mode index, s and |phi_a| of every harmonic.
program alfven_global
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, BOOZER_OK
    use milca_alfven_continuum, only: ALFVEN_OK
    use milca_alfven_global
    implicit none
    type(boozer_file_t) :: bf
    type(alfven_global_t) :: sys
    character(1024) :: path, bc_path, profiles
    real(dp) :: rho, s_in, s_out, f_target, twopi
    real(dp), allocatable :: omega2(:), residual(:), amp(:, :)
    complex(dp), allocatable :: x(:, :)
    integer, allocatable :: m(:), n(:)
    integer :: unit, ntheta, nphi, nel, order, nh, nev, j, k, st, peak(2)

    twopi = 8*atan(1.0_dp)
    if (command_argument_count() < 1) error stop 'usage: alfven_global INPUT [PROFILES]'
    call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status='old', action='read')
    read (unit, '(a)') bc_path
    read (unit, *) rho, ntheta, nphi
    read (unit, *) nel, order, s_in, s_out
    read (unit, *) nh
    allocate (m(nh), n(nh))
    read (unit, *) (m(j), n(j), j=1, nh)
    read (unit, *) f_target, nev
    close (unit)

    call load_boozer_file(trim(adjustl(bc_path)), bf, st)
    if (st /= BOOZER_OK) error stop 'cannot read the equilibrium file'
    call alfven_global_assemble(bf, m, n, rho, s_in, s_out, nel, order, ntheta, nphi, sys, st)
    if (st /= ALFVEN_OK) then
        print '(a, i0, a)', 'assembly failed with status ', st, &
            ' (1 surface outside the file, 2 grid, 5 not one toroidal family)'
        error stop 1
    end if
    if (nev == 0) then
        call alfven_global_dense(sys, omega2, x, st)
        allocate (residual(size(omega2)))
        residual = 0
    else
        call alfven_global_target(sys, (twopi*1e3_dp*f_target)**2, nev, 1e-8_dp, omega2, x, &
            residual, st)
    end if
    if (st /= ALFVEN_OK) error stop 'eigenvalue solve failed'
    allocate (amp(sys%nnode, nh))
    if (command_argument_count() >= 2) then
        call get_command_argument(2, profiles)
        open (newunit=unit, file=trim(profiles), status='replace', action='write')
    end if
    do k = 1, size(omega2)
        call alfven_global_profile(sys, x(:, k), amp)
        peak = maxloc(amp)
        print '(es24.16, es12.4, 2i6, f10.5)', sign(sqrt(abs(omega2(k))), omega2(k))/twopi/1e3_dp, &
            residual(k), m(peak(2)), n(peak(2)), sys%node_s(peak(1))
        if (command_argument_count() >= 2) then
            do j = 1, sys%nnode
                write (unit, '(i6, es16.8, *(es14.6))') k, sys%node_s(j), amp(j, :)
            end do
        end if
    end do
    if (command_argument_count() >= 2) close (unit)
end program alfven_global
