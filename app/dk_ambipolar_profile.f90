!> Ambipolar radial electric field on the surfaces of a Boozer `.bc` file for
!! electrons and one ion species (milca_dk_ambipolar).
!! Usage: dk_ambipolar_profile NAMELIST
!!
!! &ambipolar_profile
!!   boozer_file   path of the .bc file
!!   profile_file  table: rho, n [m^-3], dn/dr [m^-4], T_i [eV], dT_i/dr [eV/m],
!!                 T_e [eV], dT_e/dr [eV/m], one surface per line, r = a rho
!!   minor_radius  a [m] of r = a sqrt(s); 0 takes a of the file header
!!   n_theta, n_zeta (odd), n_leg (even), x_max, nelem, order: resolution
!!   collisions    1 pitch-angle scattering (default), 3 full linearised operator
!!   ion_mass [kg], ion_z, lnlambda (one Coulomb logarithm for all pairs)
!!   er_min, er_max [V/m], n_scan: uniform scan that brackets the roots, or
!!   er_list       an increasing list of scan points [V/m] instead
!!   tolerance     Newton step at which a root is accepted [V/m]
!! /
!!
!! Output, one record per line:
!!   surface rho r s status iterations
!!   scan rho E_r J dJ/dE_r Gamma_e Gamma_i Q_e Q_i
!!   drive rho E_r, then per species (e, i) Gamma and Q driven by dn/dr, dT/dr
!!     and E_r: Gamma_e(3) Q_e(3) Gamma_i(3) Q_i(3), at every scan and Newton point
!!   root rho E_r dJ/dE_r kind potential selected
!! The last scan and drive records before a root line of the same E_r hold its fluxes.
!! in SI units (E_r in V/m, J in A/m^2, fluxes per m^2 s and W/m^2); kind 1
!! ion, 2 unstable, 3 electron root; potential int J dE_r from the first root.
program dk_ambipolar_profile
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    use milca_dk_collop, only: collop_species_t, collop_make_grid, COLLOP_OK
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_root_t, &
        ambipolar_current, ambipolar_roots, ambipolar_select, AMBIPOLAR_OK
    implicit none
    ! Static program variables: the internal procedures passed as arguments
    ! then need no trampoline to reach them.
    save
    real(dp), parameter :: qe = 1.602176634e-19_dp, me = 9.1093837015e-31_dp
    character(1024) :: boozer_file = '', profile_file = '', path
    real(dp) :: minor_radius = 0, x_max = 5, ion_mass = 1.67262192369e-27_dp, ion_z = 1, &
        lnlambda = 17, er_min = -20e3_dp, er_max = 20e3_dp, tolerance = 0.1_dp, &
        er_list(500) = huge(1.0_dp)
    integer :: n_theta = 25, n_zeta = 25, n_leg = 60, nelem = 12, order = 5, &
        collisions = 1, n_scan = 21
    namelist /ambipolar_profile/ boozer_file, profile_file, minor_radius, n_theta, n_zeta, &
        n_leg, x_max, nelem, order, collisions, ion_mass, ion_z, lnlambda, er_min, er_max, &
        n_scan, tolerance, er_list
    type(boozer_file_t) :: eq
    type(boozer_surface_t) :: surf
    type(ambipolar_surface_t) :: s
    type(ambipolar_root_t), allocatable :: roots(:)
    real(dp), allocatable :: er(:), points(:), current(:), slope(:), potential(:)
    real(dp) :: row(7), b0, a, sflux
    integer :: u, io, status, i, k, selected, iterations

    if (command_argument_count() < 1) error stop 'usage: dk_ambipolar_profile NAMELIST'
    call get_command_argument(1, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, nml=ambipolar_profile)
    close (u)
    call load_boozer_file(trim(boozer_file), eq, status)
    if (status /= BOOZER_OK) error stop 'cannot read the Boozer file'
    a = minor_radius
    if (a <= 0) a = eq%d%a
    if (any(er_list < huge(1.0_dp))) then
        er = pack(er_list, er_list < huge(1.0_dp))
    else
        er = [(er_min + (er_max - er_min)*(i - 1)/(n_scan - 1), i=1, n_scan)]
    end if
    s%n_leg = n_leg
    s%model = collisions
    s%nper = eq%d%nper
    s%lnlambda = reshape([lnlambda, lnlambda, lnlambda, lnlambda], [2, 2])
    call collop_make_grid(x_max, nelem, order, s%grid, status)
    if (status /= COLLOP_OK) error stop 'bad speed grid'
    open (newunit=u, file=trim(profile_file), status='old', action='read')
    do
        read (u, *, iostat=io) row
        if (io /= 0) exit
        sflux = row(1)**2
        call boozer_surface(eq, sflux, surf, status)
        if (status /= BOOZER_OK) then
            write (error_unit, '(a,f8.4)') 'surface outside the file: rho = ', row(1)
            cycle
        end if
        call dk_surface_geometry(surf, n_theta, n_zeta, s%b, b0, s%q, s%i_over_g, s%kappa, &
            status)
        if (status /= DKS_OK) error stop 'bad surface grid'
        ! dpsi/dr = dpsi/ds ds/dr with r = a sqrt(s).
        s%psi_r = surf%psi_prime*2*row(1)/a
        s%species = [collop_species_t(me, -1.0_dp, row(2), row(6)*qe), &
            collop_species_t(ion_mass, ion_z, row(2)/ion_z, row(4)*qe)]
        s%dln_n = [row(3)/row(2), row(3)/row(2)]
        s%dln_t = [row(7)/row(6), row(5)/row(4)]
        iterations = 0
        call ambipolar_roots(current_at, er, tolerance, roots, points, current, slope, status)
        print '(a,3f10.5,2i8)', 'surface ', row(1), a*row(1), sflux, status, iterations
        if (size(roots) == 0) cycle
        allocate (potential(size(roots)))
        call ambipolar_select(roots, points, current, slope, selected, potential, status)
        do k = 1, size(roots)
            print '(a,f9.5,2es15.6,i3,es15.6,l3)', 'root ', row(1), roots(k)%er, &
                roots(k)%slope, roots(k)%kind, potential(k), k == selected
        end do
        deallocate (potential)
    end do
    close (u)
contains
    subroutine current_at(e, j, dj, st)
        real(dp), intent(in) :: e
        real(dp), intent(out) :: j, dj
        integer, intent(out) :: st
        type(ambipolar_point_t) :: p
        call ambipolar_current(s, e, p, st)
        j = p%current
        dj = p%slope
        if (st /= AMBIPOLAR_OK) return
        iterations = iterations + p%iterations
        print '(a,f9.5,7es15.6)', 'scan ', row(1), e, j, dj, p%gamma_r, p%q_r
        print '(a,f9.5,13es15.6)', 'drive ', row(1), e, p%gamma_part(1, :), p%q_part(1, :), &
            p%gamma_part(2, :), p%q_part(2, :)
    end subroutine current_at
end program dk_ambipolar_profile
