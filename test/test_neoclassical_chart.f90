module boozer_field
    !! Surface with |B|(theta - turns phi), iota, G and I in Boozer angles of either handedness.
    !! The basis vectors have the dot products of these angles and belong to no torus.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    type, extends(flux_equilibrium_t) :: boozer_field_t
        real(dp) :: iota = 0, g = 0, i = 0, side = 1, ripple = 0
        integer :: turns = 0
    contains
        procedure :: evaluate
    end type boozer_field_t
contains
    subroutine evaluate(self, rho, theta, zeta, point)
        class(boozer_field_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: b, t
        t = self%side*theta - self%turns*zeta
        b = 1 + 0.1_dp*cos(t) + 0.03_dp*sin(2*t) + self%ripple*cos(self%side*theta)
        ! B along the third axis, e_phi + iota e_theta along B, sqrt(g) = psi' (G + iota I)/B^2
        point%xu(:, 2) = self%side*[1.0_dp, 0.0_dp, self%i/b]
        point%xu(:, 3) = [-self%iota, 0.0_dp, self%g/b]
        point%xu(:, 1) = [0.0_dp, -rho/b, 0.0_dp]
        point%psi1 = self%side*rho; point%iota = self%side*self%iota
    end subroutine evaluate
end module boozer_field

program test_neoclassical_chart
    ! With |B|(theta - N phi) the drift-kinetic equation is that of a tokamak with the transform
    ! iota - N and the component G + N I (docs/bootstrap-current.md). Both give the same <j . B>,
    ! also in angles of the other handedness and nearly so in an electric field.
    ! At moderate collisionality it agrees with the formula fitted to other drift-kinetic solutions.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_field, only: boozer_field_t
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, bootstrap_parallel
    use milca_neoclassical_chart, only: neoclassical_surfaces, neoclassical_options_t, &
        neoclassical_surface_t, NEOCLASSICAL_OK
    implicit none
    integer, parameter :: n = 4
    type(boozer_field_t) :: tokamak, helical
    type(bootstrap_plasma_t) :: plasma
    type(bootstrap_surface_t), allocatable :: surface(:)
    type(neoclassical_options_t) :: options
    type(neoclassical_surface_t), allocatable :: s(:)
    type(neoclassical_surface_t) :: reference
    real(dp) :: rho(1), formula
    integer :: status
    rho = 0.6_dp
    plasma = bootstrap_plasma_t(5e19_dp*[1.0_dp, -0.5_dp], 1500*[1.0_dp, -0.8_dp], &
        1200*[1.0_dp, -0.7_dp], 1.0_dp, 0)
    helical = boozer_field_t(iota=1.3_dp, g=8.0_dp, i=0.4_dp, turns=-n)
    tokamak = boozer_field_t(iota=1.3_dp + n, g=8.0_dp - n*0.4_dp, i=0.4_dp)
    options%ntheta = 11; options%nzeta = 11; options%legendre = 24; options%elements = 6
    call solve(tokamak, 1, 0)
    reference = s(1)
    call bootstrap_chart_surfaces(tokamak, 1, 1.0_dp, rho, 65, 1, surface, status)
    formula = bootstrap_parallel(surface(1), plasma, 1)
    print '(a,2es14.6)', 'tokamak, drift kinetics and formula ', reference%parallel, formula
    if (abs(reference%parallel/formula - 1) > 0.05_dp) error stop 'formula'
    print '(a,2es14.6)', 'particle fluxes of electrons and ions ', reference%particle
    ! Momentum conservation makes them equal: 1.6 % apart with 4 elements of order 4 in speed,
    ! 0.06 % with 6 of order 5 and 0.02 % with 12.
    if (abs(reference%particle(2)/reference%particle(1) - 1) > 2e-3_dp) error stop 'ambipolar'
    tokamak%side = -1
    call solve(tokamak, 1, 0)
    call equal(1e-9_dp, 'other handedness')
    ! One angle along the symmetry, then both
    call solve(helical, n, -1)
    call equal(1e-9_dp, 'helical field with its symmetry')
    helical%side = -1
    call solve(helical, n, 1)
    call equal(1e-9_dp, 'other handedness with its symmetry')
    helical%side = 1
    call solve(helical, n, 0)
    if (s(1)%asymmetry < 0.5_dp) error stop 'asymmetry'
    call equal(1e-6_dp, 'helical field without its symmetry')
    ! The drift in the electric field is incompressible, which costs the equivalence 0.4 % here.
    options%potential(2) = 3000
    call solve(helical, n, 0)
    print '(a,es10.2)', 'electric field ', s(1)%parallel/reference%parallel - 1
    if (abs(s(1)%parallel/reference%parallel - 1) > 0.02_dp) error stop 'electric field'
    ! Without symmetry the electric field that pitch-angle scattering alone finds leaves fluxes that
    ! differ by a factor of two under the full operator.
    helical%ripple = 0.05_dp; options%ambipolar = .true.
    options%legendre = 16; options%elements = 5
    call solve(helical, n, 0)
    print '(a,3es14.6)', 'ambipolar field and fluxes ', s(1)%potential, s(1)%particle
    if (abs(s(1)%particle(2)/s(1)%particle(1) - 1) > 3e-3_dp) error stop 'net radial current'
contains
    subroutine solve(field, nfp, helicity)
        type(boozer_field_t), intent(in) :: field
        integer, intent(in) :: nfp, helicity
        plasma%helicity = helicity
        call neoclassical_surfaces(field, nfp, 1.0_dp, rho, plasma, options, s, status)
        if (status /= NEOCLASSICAL_OK) error stop 'solution'
    end subroutine solve

    subroutine equal(tolerance, what)
        real(dp), intent(in) :: tolerance
        character(*), intent(in) :: what
        real(dp) :: error(5)
        error = abs([s(1)%parallel, s(1)%particle, s(1)%energy] &
            /[reference%parallel, reference%particle, reference%energy] - 1)
        print '(a,5es10.2)', what//': errors of the current and the fluxes ', error
        if (any(error > tolerance)) error stop 'symmetry'
    end subroutine equal
end program test_neoclassical_chart
