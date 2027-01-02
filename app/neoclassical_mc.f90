!> Radial fluxes of electrons or ions by guiding centres with pitch-angle
!! scattering, local or through the plasma (milca_neoclassical_mc).
!! Usage: neoclassical_mc NAMELIST
!!
!! &neoclassical_mc_input
!!   boozer_file   path of the .bc file
!!   profile_file  table: r [m], n [m^-3], T_i [eV], T_e [eV], E_r [V/m], one radius per line,
!!                 r = a sqrt(s)
!!   species       'e' or 'i'
!!   minor_radius  a [m]; 0 takes a of the file header
!!   r_low, r_high range of the field [m]; n_r, n_theta, n_zeta its grid
!!   radii         local: surfaces, global: edges of the bins [m]
!!   global, width, markers, seed, step, c0, c1, longest: see nmc_control_t
!!   start         global without source: markers start between these radii [m], by default in the whole field
!!   source        global: keeps the profiles by a source of radius and total energy (default). Without
!!                 it the fluxes fall with time where orbits are wide. hold, cell, groups: see nmc_control_t
!!   ion_mass [kg], ion_z
!!   lnlambda      Coulomb logarithm, by default (0) that of the plasma at each radius
!!   errors        print the numerical errors (default), for twice the computing time
!!   nu_star, v_e  local, one speed: conventions of Beidler et al. (2011), nu* =
!!                 R_0 nu_D/(|iota| v), v_E = E_r/(v B_0), at v = the thermal speed
!! /
!!
!! Output in SI units, each number with its standard error:
!!   flux r, Gamma and Q driven by dn/dr, dT/dr, E_r and all three
!!   d r x D    local: diffusion coefficient of the markers near x = v/v_th
!!   dstar r nu* v_E D*  local, one speed: over the plateau value of the tokamak
!!   error steps|times ...  after a line of fluxes or D*: its change with steps twice as long, and
!!                 with half the time before and while fluxes are taken, each with its standard error
program neoclassical_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_neoclassical_mc
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837015e-31_dp
    character(1024) :: boozer_file = '', profile_file = '', path
    character(1) :: species = 'e'
    real(dp) :: minor_radius = 0, r_low = 0, r_high = 0, radii(200) = huge(1.0_dp), width = 1, &
        step = 0.25_dp, c0 = 3, c1 = 3, longest = 3e3_dp, start(2) = 0, ion_mass = 1.67262192369e-27_dp, ion_z = 1, &
        lnlambda = 0, nu_star(100) = 0, v_e(100) = 0, hold = 0.25_dp, cell = 0.02_dp
    integer :: n_r = 40, n_theta = 64, n_zeta = 64, markers = 1000, groups = 16
    integer(int64) :: seed = 1
    logical :: global = .false., errors = .true., source = .true.
    namelist /neoclassical_mc_input/ boozer_file, profile_file, species, minor_radius, r_low, &
        r_high, n_r, n_theta, n_zeta, radii, global, width, markers, seed, step, c0, c1, longest, start, &
        ion_mass, ion_z, lnlambda, nu_star, v_e, errors, source, hold, cell, groups
    type(boozer_file_t) :: eq
    type(boozer_surface_t) :: surf
    type(nmc_field_t) :: f
    type(nmc_plasma_t) :: p
    type(nmc_control_t) :: control
    type(nmc_flux_t) :: flux, steps, times
    real(dp), allocatable :: row(:, :), place(:)
    real(dp) :: line(5), a, b0, v, plateau
    integer :: u, io, status, k, j, s
    if (command_argument_count() < 1) error stop 'usage: neoclassical_mc NAMELIST'
    call get_command_argument(1, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, nml=neoclassical_mc_input)
    close (u)
    call load_boozer_file(trim(boozer_file), eq, status)
    if (status /= BOOZER_OK) error stop 'cannot read the Boozer file'
    a = minor_radius
    if (a <= 0) a = eq%d%a
    allocate (row(5, 0))
    open (newunit=u, file=trim(profile_file), status='old', action='read')
    do
        read (u, *, iostat=io) line
        if (io /= 0) exit
        row = reshape([row, line], [5, size(row, 2) + 1])
    end do
    close (u)
    call nmc_field(f, eq, a, r_low, r_high, [n_r, n_theta, n_zeta], status)
    if (status /= NMC_OK) error stop 'field'
    s = merge(1, 2, species == 'e')
    associate (density => transpose(row([2, 2], :))*spread([1.0_dp, 1/ion_z], 1, size(row, 2)))
        if (lnlambda > 0) then
            call nmc_plasma(p, f, row(1, :), density, transpose(row([4, 3], :)), row(5, :), &
                [me, ion_mass], [-1.0_dp, ion_z], s, status, lnlambda)
        else
            call nmc_plasma(p, f, row(1, :), density, transpose(row([4, 3], :)), row(5, :), &
                [me, ion_mass], [-1.0_dp, ion_z], s, status)
        end if
    end associate
    if (status /= NMC_OK) error stop 'profiles'
    place = pack(radii, radii < huge(1.0_dp))
    source = source .and. global
    ! markers of one total energy have to keep their kinetic energy within a cell
    if (source .and. any(abs(row(5, :)*p%z)*cell/width > row(merge(4, 3, species == 'e'), :))) &
        error stop 'source: the potential changes by more than T in a cell, take a smaller cell or source = F'
    if (source .and. any(abs(start) > 0)) error stop 'start: with the source the markers start in the whole field'
    control = nmc_control_t(markers=markers, seed=seed, global=global, width=width, step=step, &
        c0=c0, c1=c1, longest=longest, start=start, source=source, hold=hold, &
        cell=cell, groups=groups)
    if (nu_star(1) > 0) then
        call boozer_surface(eq, (place(1)/a)**2, surf, status)
        if (status /= BOOZER_OK .or. size(place) /= 1) error stop 'one surface is needed'
        b0 = surf%bmn(findloc(surf%m == 0 .and. surf%n == 0, .true., 1))
        v = sqrt(2*interpolated_temperature()/p%mass)
        plateau = pi/4*(p%mass*v**2/(2*abs(p%z)*qe*eq%d%R*b0))**2*eq%d%R/(v*abs(surf%iota))
        do k = 1, count(nu_star > 0)
            control%speed = v
            control%nu = nu_star(k)*abs(surf%iota)*v/eq%d%R
            control%phi_prime = -v_e(k)*v*b0/(2*surf%psi_prime*place(1)/a**2)
            call nmc_run(f, p, control, place, flux, status)
            if (status /= NMC_OK) error stop 'run'
            print '(a,f9.5,4es14.6,i15)', 'dstar ', place(1), nu_star(k), v_e(k), &
                flux%d(1, 1)/plateau, flux%d_error(1, 1)/plateau, flux%steps
            if (.not. errors) cycle
            call nmc_changes(f, p, control, place, flux, steps, times, status)
            if (status /= NMC_OK) error stop 'run'
            print '(a,2es14.6)', 'error steps ', steps%d(1, 1)/plateau, steps%d_error(1, 1)/plateau, &
                'error times ', times%d(1, 1)/plateau, times%d_error(1, 1)/plateau
        end do
        stop
    end if
    call nmc_run(f, p, control, place, flux, status)
    if (status /= NMC_OK) error stop 'run'
    print '(a,i12,i16,es12.3)', '# lost, steps, largest error of v^2 in a step:', flux%lost, flux%steps, &
        flux%energy_error
    if (errors) then
        call nmc_changes(f, p, control, place, flux, steps, times, status)
        if (status /= NMC_OK) error stop 'run'
    end if
    do k = 1, size(flux%gamma, 1)
        call print_fluxes('flux ', flux)
        if (.not. errors) cycle
        call print_fluxes('error steps ', steps)
        call print_fluxes('error times ', times)
    end do
    if (.not. global) then
        do k = 1, size(place)
            do j = 1, nmc_speed_bins
                print '(a,f9.5,f8.3,2es14.6)', 'd ', place(k), (j - 0.5_dp)*6/nmc_speed_bins, &
                    flux%d(k, j), flux%d_error(k, j)
            end do
        end do
    end if
contains
    subroutine print_fluxes(name, x)
        character(*), intent(in) :: name
        type(nmc_flux_t), intent(in) :: x
        print '(a,f9.5,16es14.6)', name, merge((place(k) + place(min(k + 1, size(place))))/2, &
            place(k), global), (x%gamma(k, j), x%gamma_error(k, j), j=1, 4), &
            (x%q(k, j), x%q_error(k, j), j=1, 4)
    end subroutine print_fluxes

    !> temperature of the species at the first surface [J]
    real(dp) function interpolated_temperature() result(t)
        integer :: m
        m = merge(4, 3, species == 'e')
        k = max(1, min(count(row(1, :) <= place(1)), size(row, 2) - 1))
        t = qe*(row(m, k) + (row(m, k + 1) - row(m, k))*(place(1) - row(1, k))/(row(1, k + 1) - row(1, k)))
    end function interpolated_temperature
end program neoclassical_mc
