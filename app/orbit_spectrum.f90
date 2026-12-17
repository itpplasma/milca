!> Orbit spectrum and collisionless resonant torque of thin orbits on one
!! surface of an axisymmetric Boozer file (milca_orbit_spectrum).
!! Usage: orbit_spectrum INPUT, with INPUT
!!   field .bc file
!!   perturbation .bc file
!!   s  n_tor  n_cheb
!!   A  Z  density/[m^-3]  d density/ds  T/[eV]  dT/ds/[eV]  Omega_tE/[rad/s]
!!   mb_min  mb_max  u_max  tol
!!   [k, then k lines: class eta]   (class 1 co-, 2 counter-passing, 3 trapped)
!! Prints per harmonic mb the torque dT/ds [N m] of the co-passing,
!! counter-passing and trapped orbits, or with the optional orbit list per
!! orbit: class, eta, v tau [m], omega_theta/v [1/m], <Omega_tB> Z e/(m v^2)
!! [1/(T m^2)] and |H_mb|^2/(m v^2/2)^2 for mb_min..mb_max, after B_min, B_max,
!! iota and psi' of the surface on standard error.
program orbit_spectrum
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, boozer_adopt_chart, BOOZER_OK
    use milca_orbit_spectrum
    implicit none
    real(dp), parameter :: e = 1.602176634e-19_dp, amu = 1.66053906660e-27_dp
    type(boozer_file_t), target :: bf, pert
    type(spectrum_surface_t), target :: surf
    type(spectrum_species_t) :: sp
    character(1024) :: arg, field_file, pert_file
    real(dp) :: s, a_mass, z, t_ev, dt_ev, u_max, tol, eta, tau_hat, omega_hat, drift_hat
    real(dp), allocatable :: torque(:, :)
    complex(dp), allocatable :: h(:)
    integer, allocatable :: mb(:)
    integer :: unit, n_tor, n_cheb, mb_min, mb_max, k, j, nk, cls, st, ios

    if (command_argument_count() /= 1) error stop 'usage: orbit_spectrum INPUT'
    call get_command_argument(1, arg)
    open (newunit=unit, file=trim(arg), status='old', action='read')
    read (unit, '(a)') field_file
    read (unit, '(a)') pert_file
    read (unit, *) s, n_tor, n_cheb
    read (unit, *) a_mass, z, sp%density, sp%density_s, t_ev, dt_ev, sp%omega_e
    read (unit, *) mb_min, mb_max, u_max, tol
    sp%mass = a_mass*amu
    sp%charge = z*e
    sp%temperature = t_ev*e
    sp%temperature_s = dt_ev*e
    call load_boozer_file(trim(field_file), bf, st)
    if (st /= BOOZER_OK) error stop 'cannot read the field file'
    call load_boozer_file(trim(pert_file), pert, st)
    if (st /= BOOZER_OK) then
        write (error_unit, '(a,i0)') 'cannot read the perturbation file, status ', st
        error stop 1
    end if
    call boozer_adopt_chart(pert, bf, st)
    if (st /= BOOZER_OK) error stop 'perturbation and field files in different charts'
    call spectrum_surface(bf, pert, n_tor, s, n_cheb, surf, st)
    if (st /= SPECTRUM_OK) error stop 'surface outside the files or no perturbation harmonic'
    mb = [(k, k=mb_min, mb_max)]
    allocate (h(size(mb)))

    read (unit, *, iostat=ios) nk
    if (ios == 0) then
        write (error_unit, '(a,4es16.8)') 'B_min, B_max [T], iota, psi_prime: ', surf%b_min, &
            surf%b_max, surf%iota, surf%psi_prime
        do j = 1, nk
            read (unit, *) cls, eta
            call spectrum_orbit(surf, eta, cls, mb, tau_hat, omega_hat, drift_hat, h, st)
            if (st /= SPECTRUM_OK) then
                write (*, '(i2,es24.16,a)') cls, eta, ' no orbit'
                cycle
            end if
            write (*, '(i2,es24.16,3es24.16,*(es14.6))') cls, eta, tau_hat, omega_hat, &
                drift_hat, abs(h)**2
        end do
    else
        allocate (torque(3, size(mb)))
        call spectrum_torque(surf, sp, mb, u_max, tol, torque, st)
        if (st /= SPECTRUM_OK) error stop 'torque failed'
        do k = 1, size(mb)
            write (*, '(i5,3es24.16)') mb(k), torque(:, k)
        end do
    end if
    close (unit)
end program orbit_spectrum
