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
!!   ion_mass [kg], ion_z
!!   lnlambda      one Coulomb logarithm for all pairs, 0 (default): each pair of the plasma
!!   er_min, er_max [V/m], n_scan: uniform scan that brackets the roots, or
!!   er_list       an increasing list of scan points [V/m] instead
!!   tolerance     Newton step at which a root is accepted [V/m]
!!   errors        numerical error of every stable root from three coarser solutions (default T)
!! /
!!
!! Output, one record per line:
!!   surface rho r s status iterations
!!   scan rho E_r J dJ/dE_r Gamma_e Gamma_i Q_e Q_i
!!   drive rho E_r, then per species (e, i) Gamma and Q driven by dn/dr, dT/dr
!!     and E_r: Gamma_e(3) Q_e(3) Gamma_i(3) Q_i(3), at every scan and Newton point
!!   root rho E_r dJ/dE_r kind potential selected
!!   error rho E_r, then the numerical errors of E_r, Gamma_e, Gamma_i, Q_e, Q_i of this root
!! in SI units (E_r in V/m, J in A/m^2, fluxes per m^2 s and W/m^2); kind 1
!! ion, 2 unstable, 3 electron root; potential int J dE_r from the first root.
!! The scan and drive lines with the E_r of a root hold its fluxes.
module dk_ambipolar_profile_scan
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_current, &
        radial_current_t, AMBIPOLAR_OK
    implicit none
    private

    !> Radial current of the surface s at the label, prints every point of the scan
    type, extends(radial_current_t), public :: printed_current_t
        type(ambipolar_surface_t) :: s
        real(dp) :: label = 0
        integer :: iterations = 0
    contains
        procedure :: at => current_at
    end type printed_current_t
contains
    subroutine current_at(self, er, current, slope, status)
        class(printed_current_t), intent(inout) :: self
        real(dp), intent(in) :: er
        real(dp), intent(out) :: current, slope
        integer, intent(out) :: status
        type(ambipolar_point_t) :: p
        call ambipolar_current(self%s, er, p, status)
        current = p%current
        slope = p%slope
        if (status /= AMBIPOLAR_OK) return
        self%iterations = self%iterations + p%iterations
        print '(a,f9.5,7es15.6)', 'scan ', self%label, er, current, slope, p%gamma_r, p%q_r
        print '(a,f9.5,13es15.6)', 'drive ', self%label, er, p%gamma_part(1, :), &
            p%q_part(1, :), p%gamma_part(2, :), p%q_part(2, :)
    end subroutine current_at
end module dk_ambipolar_profile_scan

program dk_ambipolar_profile
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    use milca_dk_collop, only: collop_species_t, collop_make_grid, COLLOP_OK
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_root_t, &
        ambipolar_roots, ambipolar_select, ambipolar_refine, ambipolar_logarithms, &
        coarser_resolution, COARSER, ROOT_UNSTABLE, AMBIPOLAR_OK
    use dk_ambipolar_profile_scan, only: printed_current_t
    implicit none
    real(dp), parameter :: qe = 1.602176634e-19_dp, me = 9.1093837015e-31_dp
    character(1024) :: boozer_file = '', profile_file = '', path
    real(dp) :: minor_radius = 0, x_max = 5, ion_mass = 1.67262192369e-27_dp, ion_z = 1, &
        lnlambda = 0, er_min = -20e3_dp, er_max = 20e3_dp, tolerance = 0.1_dp, &
        er_list(500) = huge(1.0_dp)
    integer :: n_theta = 25, n_zeta = 25, n_leg = 60, nelem = 12, order = 5, &
        collisions = 1, n_scan = 21
    logical :: errors = .true.
    namelist /ambipolar_profile/ boozer_file, profile_file, minor_radius, n_theta, n_zeta, &
        n_leg, x_max, nelem, order, collisions, ion_mass, ion_z, lnlambda, er_min, er_max, &
        n_scan, tolerance, er_list, errors
    type(boozer_file_t) :: eq
    type(boozer_surface_t) :: surf
    type(printed_current_t), target :: scan
    type(ambipolar_root_t), allocatable :: roots(:)
    real(dp), allocatable :: er(:), points(:), current(:), slope(:), potential(:)
    real(dp) :: row(7), b0, a, sflux
    integer :: u, io, status, i, k, selected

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
    scan%s%n_leg = n_leg
    scan%s%model = collisions
    scan%s%nper = eq%d%nper
    call collop_make_grid(x_max, nelem, order, scan%s%grid, status)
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
        call dk_surface_geometry(surf, n_theta, n_zeta, scan%s%b, b0, scan%s%q, scan%s%i_over_g, &
            scan%s%kappa, status)
        if (status /= DKS_OK) error stop 'bad surface grid'
        ! dpsi/dr = dpsi/ds ds/dr with r = a sqrt(s).
        scan%s%psi_r = surf%psi_prime*2*row(1)/a
        scan%s%species = [collop_species_t(me, -1.0_dp, row(2), row(6)*qe), &
            collop_species_t(ion_mass, ion_z, row(2)/ion_z, row(4)*qe)]
        scan%s%lnlambda = ambipolar_logarithms(scan%s%species)
        if (lnlambda > 0) scan%s%lnlambda = lnlambda
        scan%s%dln_n = [row(3)/row(2), row(3)/row(2)]
        scan%s%dln_t = [row(7)/row(6), row(5)/row(4)]
        scan%iterations = 0; scan%label = row(1)
        call ambipolar_roots(scan, er, tolerance, roots, points, current, slope, status)
        print '(a,3f10.5,2i8)', 'surface ', row(1), a*row(1), sflux, status, scan%iterations
        if (size(roots) == 0) cycle
        allocate (potential(size(roots)))
        call ambipolar_select(roots, points, current, slope, selected, potential, status)
        do k = 1, size(roots)
            print '(a,f9.5,2es15.6,i3,es15.6,l3)', 'root ', row(1), roots(k)%er, &
                roots(k)%slope, roots(k)%kind, potential(k), k == selected
            if (errors .and. roots(k)%kind /= ROOT_UNSTABLE) call error_line(roots(k)%er)
        end do
        deallocate (potential)
    end do
    close (u)
contains
    subroutine error_line(root)
        ! Twice the sum of the changes of the root and of the fluxes there with coarser_resolution
        real(dp), intent(in) :: root
        type(ambipolar_surface_t) :: fewer
        type(ambipolar_point_t) :: fine, p
        real(dp) :: x, x0, band(5)
        integer :: direction, points(4), st
        band = 0; x0 = root
        call ambipolar_refine(scan%s, x0, tolerance, fine, st)
        do direction = 1, COARSER
            if (st /= AMBIPOLAR_OK) exit
            fewer = scan%s
            points = [n_theta, n_zeta, n_leg, nelem]
            call coarser_resolution(direction, points(1), points(2), points(3), points(4), st)
            fewer%n_leg = points(3)
            if (st == AMBIPOLAR_OK) call dk_surface_geometry(surf, points(1), points(2), fewer%b, &
                b0, fewer%q, fewer%i_over_g, fewer%kappa, st)
            if (st == AMBIPOLAR_OK) call collop_make_grid(x_max, points(4), order, fewer%grid, st)
            x = x0
            if (st == AMBIPOLAR_OK) call ambipolar_refine(fewer, x, tolerance, p, st)
            if (st == AMBIPOLAR_OK) band = band + 2*abs([x - x0, p%gamma_r - fine%gamma_r, &
                p%q_r - fine%q_r])
        end do
        if (st /= AMBIPOLAR_OK) then
            print '(a,f9.5,es15.6,a)', 'error ', row(1), root, ' unknown: no root next to it on coarser grids'
        else
            print '(a,f9.5,6es15.6)', 'error ', row(1), root, band
        end if
    end subroutine error_line
end program dk_ambipolar_profile
