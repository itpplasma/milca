program test_profile_transport_kinetic
    !! Closed collisional laws of the profile transport against the local drift-kinetic equation
    !! with the full linearised collision operator, on a circular tokamak surface and on a
    !! stellarator surface with one helical harmonic (docs/profile-transport.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
    use milca_wells_ripple, only: wells_eps_eff
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, COLLOP_FULL
    use milca_dk_surface, only: surface_transport, surface_fluxes, SURFACE_OK
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_fluxes, terms
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837e-31_dp, &
        amu = 1.66053907e-27_dp
    real(dp), parameter :: b0 = 2, r0 = 3, minor = 0.5_dp, x = sqrt(0.5_dp), t = 3.0e3_dp
    character(16) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('tokamak'); call tokamak()
    case ('stellarator'); call stellarator()
    case default; error stop 'unknown case'
    end select
contains
    subroutine tokamak()
        integer, parameter :: points = 4
        real(dp), parameter :: density(points) = [2.0e18_dp, 2.0e19_dp, 2.0e20_dp, 2.0e21_dp], &
            iota = 0.5_dp
        real(dp) :: b(25, 1), kinetic(2), closed(2), ratio(points)
        integer :: i, k
        b(:, 1) = [(1 - minor*x/r0*cos(2*pi*(i - 1)/25), i=1, 25)]
        do k = 1, points
            call drift_kinetic(b, 1, iota, density(k), 0.0_dp, 60, 8, kinetic)
            call closed_laws(iota, density(k), 0.0_dp, 0.0_dp, 0.0_dp, closed)
            ratio(k) = closed(2)/kinetic(2)
            print '(a, es8.1, a, 2es11.3, a, f7.3)', 'tokamak, n = ', density(k), &
                ' m^-3: chi_i closed, kinetic [m^2/s] ', closed(2), kinetic(2), ', ratio ', ratio(k)
        end do
        if (any(abs(ratio - 1) > 0.15_dp)) error stop 'tokamak'
    end subroutine tokamak

    subroutine stellarator()
        integer, parameter :: nt = 15, nz = 11
        real(dp), parameter :: density = 2.0e19_dp, iota = 0.37_dp, helical = 0.08_dp, field = 2
        type(boozer_surface_t) :: surface
        real(dp) :: b(nt, nz), kinetic(2), closed(2), ripple, eps
        integer :: i, j, status
        eps = minor*x/r0
        call boozer(surface, iota, eps, helical)
        call wells_eps_eff(surface, r0, b0, 0.3_dp, 60, 8, 16, 32, ripple, status)
        print '(a, f8.5)', 'effective ripple ', ripple**(2.0_dp/3)
        do j = 1, nz
            do i = 1, nt
                b(i, j) = 1 - eps*cos(2*pi*(i - 1)/nt) &
                    - helical*cos(2*pi*(i - 1)/nt - 2*pi*(j - 1)/nz)
            end do
        end do
        call drift_kinetic(b, 4, iota, density, field*t/minor, 40, 3, kinetic)
        call closed_laws(iota, density, ripple, 1.0_dp, field, closed)
        print '(2(a, 2es10.2), a, 2f7.3)', 'closed and kinetic, chi_e', closed(1), kinetic(1), &
            ', chi_i', closed(2), kinetic(2), ', ratios', closed/kinetic
        if (any(abs(log(closed/kinetic)) > log(2.0_dp))) error stop 'stellarator'
    end subroutine stellarator

    subroutine drift_kinetic(b, nper, iota, density, electric, legendre, elements, chi)
        !! Heat diffusivities of electrons and ions at the radial field electric [V/m]
        real(dp), intent(in) :: b(:, :), iota, density, electric
        integer, intent(in) :: nper, legendre, elements
        real(dp), intent(out) :: chi(2)
        type(collop_species_t) :: species(2)
        type(collop_grid_t) :: grid
        real(dp) :: d(2, 2, 3, 3), lne, lni, q, ig, slope, particles(2), energy(2), flow(2), &
            gradient(2)
        integer :: a, its, status
        call collop_make_grid(5.0_dp, elements, 4, grid, status)
        species = [collop_species_t(me, -1.0_dp, density, qe*t), &
            collop_species_t(2.5_dp*amu, 1.0_dp, density, qe*t)]
        call coulomb_electron(density, t, lne)
        call coulomb_ion(density, t, 1.0_dp, lni)
        q = 1/iota; ig = iota*(minor*x/r0)**2; slope = b0*minor*x
        call surface_transport(b, nper, q, ig, 1/(r0*(q + ig)), species, &
            reshape([lne, lne, lne, lni], [2, 2]), grid, COLLOP_FULL, legendre, d, its, status, &
            electric_rate=-electric/slope*q/(q + ig), drives=[.true., .true., .false.])
        if (status /= SURFACE_OK) error stop 'drift kinetics'
        do a = 1, 2
            ! The density gradient that stops the particles of the species, no other force
            gradient = 0; gradient(a) = 1
            call surface_fluxes(d, q, ig, species, gradient, [0.0_dp, 0.0_dp], 0.0_dp, 0.0_dp, &
                particles, energy, flow, status)
            chi(a) = energy(a)/particles(a)
            lne = particles(a); lni = energy(a)
            call surface_fluxes(d, q, ig, species, [0.0_dp, 0.0_dp], gradient, 0.0_dp, 0.0_dp, &
                particles, energy, flow, status)
            chi(a) = -(energy(a) - particles(a)/lne*lni)/(density*qe*t*slope**2)
        end do
    end subroutine drift_kinetic

    subroutine closed_laws(iota, density, ripple, harmonic, electric, chi)
        !! From the fluxes through the face at rho = x of nearly flat profiles
        real(dp), intent(in) :: iota, density, ripple, harmonic, electric
        real(dp), intent(out) :: chi(2)
        integer, parameter :: n = 50
        real(dp), parameter :: edge = x*n/(n - 0.5_dp)
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: flux(3, terms, n), source(2, 0:n), radiated
        integer :: i
        call geometry_ellipse(r0, minor, 1.0_dp, b0, [iota], n, edge, g)
        model%stiffness_i = 0; model%stiffness_e = 0; model%residual_i = 0; model%residual_e = 0
        model%ripple = ripple; model%harmonic = harmonic; model%electric = electric
        allocate (input%heat_e(0:n), input%heat_i(0:n), input%loss(0:n), source=0.0_dp)
        allocate (state%u(3, 0:n))
        state%u(1, :) = log(t) + 1.0e-3_dp*(edge - g%rho); state%u(2, :) = state%u(1, :)
        state%u(3, :) = log(density)
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        do i = 1, 2
            chi(i) = sum(flux(i, 4:5, n))/(g%area(n)*density*qe &
                *(exp(state%u(i, n - 1)) - exp(state%u(i, n)))*n/edge)
        end do
    end subroutine closed_laws

    subroutine boozer(surface, iota, eps, helical)
        !! Circular surface, B = B0 (1 - eps cos theta - helical cos(theta - 4 phi))
        type(boozer_surface_t), intent(out) :: surface
        real(dp), intent(in) :: iota, eps, helical
        real(dp), parameter :: zero(3) = 0
        surface%s = x**2; surface%iota = iota; surface%g_cov = b0*r0
        surface%i_cov = iota*b0*(minor*x)**2/r0; surface%psi_prime = b0*minor**2/2
        surface%nper = 1; surface%chart = 1
        surface%m = [0, 1, 1]; surface%n = [0, 4, 0]
        surface%bmn = b0*[1.0_dp, -helical, -eps]
        surface%rmn = [r0, 0.0_dp, minor*x]; surface%zmn = [0.0_dp, 0.0_dp, minor*x]
        surface%rmn_s = [0.0_dp, 0.0_dp, minor/(2*x)]; surface%zmn_s = surface%rmn_s
        surface%vmn = zero; surface%vmn_s = zero; surface%bmn_s = zero
        surface%rma = zero; surface%zma = zero; surface%vma = zero; surface%bma = zero
        surface%rma_s = zero; surface%zma_s = zero; surface%vma_s = zero; surface%bma_s = zero
    end subroutine boozer
end program test_profile_transport_kinetic
