!> Share of the bootstrap current that islands of an equilibrium lose, from the drift kinetics of
!! their ions and electrons on the actual surface (docs/island-kinetics.md)
module milca_island_drive
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, banana_width
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth, collop_qe
    use milca_dk_island, only: island_field_t, island_plasma_t, island_grid_t, island_share, &
        DK_ISLAND_NO_CONVERGENCE
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_island_width, only: island_drive_t
    implicit none
    private
    public :: island_drive, island_surface, island_kinetics, island_surface_t

    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: dalton = 1.66053906892e-27_dp, electron_mass = 9.1093837139e-31_dp

    !> Surface for the drift kinetics: |B| over reference, its change per rho, and the largest
    !! part of |B| without the symmetry over the modulation of the symmetric part
    type :: island_surface_t
        type(bootstrap_surface_t) :: average
        type(island_field_t) :: field
        real(dp) :: reference = 1, shear = 0, gradient = 0, asymmetry = 0
    end type island_surface_t
contains
    subroutine island_surface(equilibrium, nfp, helicity, unit, rho, angles, surface, status)
        !! equilibrium: chart in Boozer angles with the field in units of unit [T]. angles: points
        !! in theta and in phi on a field period
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, helicity, angles(2)
        real(dp), intent(in) :: unit, rho
        type(island_surface_t), intent(out) :: surface
        integer, intent(out) :: status
        integer, parameter :: harmonics = 12
        type(bootstrap_surface_t), allocatable :: average(:)
        type(flux_point_t) :: e
        real(dp) :: b(angles(1), angles(2)), eta(angles(1), angles(2)), symmetric
        real(dp) :: jac, field(3), g(3, 3), q(3), t(12, 12), normal(3), slope, weight, volume
        integer :: i, j, k
        call bootstrap_chart_surfaces(equilibrium, nfp, unit, [rho], angles(1), angles(2), &
            average, status)
        if (status /= 0) return
        surface%average = average(1)
        associate (f => surface%field)
            allocate (f%cosine(0:harmonics), f%sine(0:harmonics), f%slope_cosine(0:harmonics), &
                f%slope_sine(0:harmonics), source=0.0_dp)
            volume = 0
            do j = 1, angles(2)
                do i = 1, angles(1)
                    eta(i, j) = 2*pi*(real(i, dp)/angles(1) - helicity*real(j, dp)/angles(2))
                    call equilibrium%evaluate(rho, 2*pi*i/angles(1), 2*pi*j/(angles(2)*nfp), e)
                    call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, &
                        e%lam, jac, field, g, q, t)
                    b(i, j) = norm2(field)
                    slope = dot_product(field, g(:, 1))/b(i, j)
                    normal = [e%xu(2, 2)*e%xu(3, 3) - e%xu(3, 2)*e%xu(2, 3), &
                        e%xu(3, 2)*e%xu(1, 3) - e%xu(1, 2)*e%xu(3, 3), &
                        e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)]
                    surface%gradient = surface%gradient + sum(normal**2)/abs(jac)
                    volume = volume + abs(jac)
                    do k = 0, harmonics
                        weight = merge(1, 2, k == 0)/real(size(b), dp)
                        f%cosine(k) = f%cosine(k) + weight*b(i, j)*cos(k*eta(i, j))
                        f%sine(k) = f%sine(k) + weight*b(i, j)*sin(k*eta(i, j))
                        f%slope_cosine(k) = f%slope_cosine(k) + weight*slope*cos(k*eta(i, j))
                        f%slope_sine(k) = f%slope_sine(k) + weight*slope*sin(k*eta(i, j))
                    end do
                end do
            end do
            surface%gradient = surface%gradient/volume
            surface%shear = e%iota1
            surface%reference = f%cosine(0)
            slope = 0
            do j = 1, angles(2)
                do i = 1, angles(1)
                    symmetric = sum([(f%cosine(k)*cos(k*eta(i, j)) + f%sine(k)*sin(k*eta(i, j)), &
                        k=0, harmonics)])
                    surface%asymmetry = max(surface%asymmetry, abs(b(i, j) - symmetric))
                    slope = max(slope, abs(symmetric - f%cosine(0)))
                end do
            end do
            if (slope > 0) surface%asymmetry = surface%asymmetry/slope
            f%cosine = f%cosine/surface%reference; f%sine = f%sine/surface%reference
            f%slope_cosine = f%slope_cosine/surface%reference
            f%slope_sine = f%slope_sine/surface%reference
        end associate
        surface%reference = unit*surface%reference
    end subroutine island_surface

    subroutine island_kinetics(surface, plasma, nfp, mass, diffusivity, m, width, field, kinetics)
        !! Input of the drift kinetics for an island of full width width in rho. One species of
        !! ions with charge 1, mass [u] and the density of the electrons, whose collisions carry the
        !! effective charge. diffusivity [m^2/s] of both species across the surfaces.
        type(island_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp, m
        real(dp), intent(in) :: mass, diffusivity, width
        type(island_field_t), intent(out) :: field
        type(island_plasma_t), intent(out) :: kinetics
        type(collop_species_t) :: ion, electron
        real(dp) :: n, te, ti, dn, dte, dti, twist, momentum, transit, half, log_e, log_i
        half = width/2
        associate (o => surface%average)
            call plasma%at(o%s, n, te, ti, dn, dte, dti)
            ion = collop_species_t(mass*dalton, 1.0_dp, n, ti*collop_qe)
            electron = collop_species_t(electron_mass, 1.0_dp, n, te*collop_qe)
            twist = o%iota - plasma%helicity*nfp
            ! Canonical momentum of the symmetry over the charge per rho
            momentum = (o%g + plasma%helicity*nfp*o%i)/(surface%reference*twist &
                *2*sqrt(o%s)*o%psi_s*collop_qe)
            transit = abs((o%g + o%iota*o%i)/(surface%reference*twist))/collop_vth(ion)
        end associate
        call coulomb_electron(n, te, log_e)
        call coulomb_ion(n, ti, 1.0_dp, log_i)
        kinetics%shear = surface%shear*half/twist
        kinetics%m = abs(m)
        kinetics%speed = collop_vth(electron)/collop_vth(ion)
        kinetics%ratio = te/ti
        kinetics%ion_radius = momentum*ion%m*collop_vth(ion)/half
        kinetics%electron_radius = -momentum*electron%m*collop_vth(electron)/half
        kinetics%ii = plasma%z*collop_nuhat(ion, ion, log_i)*transit
        kinetics%ee = collop_nuhat(electron, electron, log_e)*transit/kinetics%speed
        kinetics%ei = plasma%z*kinetics%ee
        kinetics%diffusion = diffusivity*surface%gradient*transit/half**2
        associate (per => 2*sqrt(surface%average%s)*half)
            kinetics%density = per*dn/n
            kinetics%ion_temperature = per*dti/ti
            kinetics%electron_temperature = per*dte/te
        end associate
        field = surface%field
        field%slope_cosine = half*field%slope_cosine
        field%slope_sine = half*field%slope_sine
    end subroutine island_kinetics

    subroutine island_drive(equilibrium, nfp, unit, plasma, mass, diffusivity, m, rho, angles, &
            table, status, grid)
        !! Shares for an island of poloidal mode number m at rho, for widths from 0.4 to 20
        !! poloidal gyroradii of the ions, narrower than the distance to the axis and the edge,
        !! with m |L| < 1/2 (docs/island-kinetics.md#dropped-terms), or none. The error
        !! contains the residual of a potential that did not converge
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: nfp, m, angles(2)
        real(dp), intent(in) :: unit, mass, diffusivity, rho
        type(bootstrap_plasma_t), intent(in) :: plasma
        type(island_drive_t), intent(out) :: table
        integer, intent(out) :: status
        type(island_grid_t), intent(in), optional :: grid
        real(dp), parameter :: over(7) = [0.4_dp, 0.7_dp, 1.2_dp, 2.2_dp, 4.0_dp, 9.0_dp, 20.0_dp]
        real(dp), parameter :: slowness = 0.5_dp
        real(dp) :: widest
        type(island_surface_t) :: surface
        type(island_field_t) :: field
        type(island_plasma_t) :: kinetics
        type(island_grid_t) :: mesh
        integer :: i, k
        call island_surface(equilibrium, nfp, plasma%helicity, unit, rho, angles, surface, status)
        if (status /= 0) return
        mesh = island_grid_t(harmonics=4)
        if (present(grid)) mesh = grid
        call island_kinetics(surface, plasma, nfp, mass, diffusivity, m, 2.0_dp, field, kinetics)
        table%gyroradius = abs(kinetics%ion_radius)
        table%orbit = banana_width(surface%average, plasma, nfp, mass)
        table%asymmetry = surface%asymmetry
        ! The average over the orbits needs particles that pass the island slowly
        widest = min(2*min(rho, 1 - rho), 2*slowness/abs(kinetics%m*kinetics%shear))
        table%width = pack(over, over*table%gyroradius < widest)*table%gyroradius
        allocate (table%share(3, size(table%width)), table%error(3, size(table%width)))
        do k = 1, size(table%width)
            do i = 1, 3
                call island_kinetics(surface, plasma, nfp, mass, diffusivity, m, table%width(k), &
                    field, kinetics)
                ! Electric drift against the diamagnetic drift of electrons or ions
                if (i == 2) kinetics%potential = kinetics%density + kinetics%electron_temperature
                if (i == 3) kinetics%potential = -(kinetics%density + kinetics%ion_temperature) &
                    /kinetics%ratio
                call island_share(field, kinetics, mesh, table%share(i, k), table%error(i, k), &
                    status)
                ! The error contains what is missing
                if (status == DK_ISLAND_NO_CONVERGENCE) status = 0
                if (status /= 0) return
            end do
        end do
    end subroutine island_drive
end module milca_island_drive
