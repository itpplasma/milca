program test_dk_island
    ! Drift kinetics of a magnetic island (docs/island-kinetics.md) against a rigid rotation,
    ! MILCA's monoenergetic solver, the ion flow of the banana regime, islands much wider and much
    ! narrower than the ion orbits, and the mirrored island.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_dk_island, only: island_field_t, island_plasma_t, island_grid_t, island_response_t, &
        island_response, island_share, wide_island, DK_ISLAND_OK
    use milca_dk_mono, only: mono_coefficients, mono_coefficients_t
    use milca_boozer_file, only: boozer_file_t, load_boozer_file
    use milca_boozer_orbit, only: orbit_particle_t, orbit_state, orbit_frequencies
    use milca_dk_island_leaves, only: dk_island_orbit
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! Gradients per half-width, orbit drift included
    real(dp), parameter :: eps = 0.1_dp, shear = 0.04_dp
    character(16) :: check
    call get_command_argument(1, check)
    select case (check)
    case ('frozen'); call frozen()
    case ('wide'); call wide()
    case ('narrow'); call narrow()
    case ('mirror'); call mirror()
    case ('rotation'); call rotation()
    case ('drift'); call drift()
    case default; error stop 'unknown check'
    end select
    print '(2a)', 'PASS ', trim(check)
contains
    !> Currents without the island
    subroutine frozen()
        type(island_plasma_t) :: plasma
        type(island_response_t) :: at
        type(mono_coefficients_t) :: c(2)
        type(island_grid_t) :: coarse
        real(dp) :: b(257), inverse, trapped, weights(2), ratio, flow
        integer :: k, status
        integer, parameter :: points(2) = [129, 257], degree(2) = [400, 800]
        real(dp), parameter :: nu(2) = [1e-4_dp, 2.5e-5_dp]
        coarse = island_grid_t(harmonics=1, momenta=20, speeds=8)
        ! mean of 1/b^2 for b = 1/(1 + eps cos)
        inverse = 1 + eps**2/2
        ! Ions in a density gradient rotate rigidly, <j/b> = -radius/2 <1/b^2> per gradient
        plasma = case(1.0_dp, 0.05_dp, 1e-2_dp)
        plasma%ion_temperature = 0; plasma%electron_temperature = 0
        call island_response(tokamak(1.0_dp), plasma, coarse, at, status)
        if (status /= DK_ISLAND_OK) error stop 'frozen: no solution'
        call compare('rigid rotation', at%far(1), -0.5_dp*inverse*plasma%density, 1e-4_dp)
        ! Electrons that only scatter at ions at rest: the fraction 3 D31 of it, without the
        ! error sqrt(nu) of D31
        do k = 1, 2
            b(:points(k)) = 1/(1 + eps*cos([(2*pi*status/points(k), status=0, points(k) - 1)]))
            call mono_coefficients(b(:points(k)), 1.0_dp, nu(k), degree(k), c(k), status)
            if (status /= 0) error stop 'frozen: monoenergetic'
        end do
        trapped = 3*(2*c(2)%d31 - c(1)%d31)
        plasma%potential = -plasma%density; plasma%ee = 1e-12_dp*plasma%ei
        call island_response(tokamak(1.0_dp), plasma, coarse, at, status)
        if (status /= DK_ISLAND_OK) error stop 'frozen: no solution of electrons'
        call compare('trapped electrons', at%far(2), -0.5_dp*inverse*2*plasma%density*trapped, &
            2e-4_dp)
        ! Ions in a temperature gradient: collisions leave their flow along B with the
        ! coefficient 1 - 1.173 of the banana regime
        plasma = case(1.0_dp, 0.05_dp, 1e-2_dp)
        plasma%density = 0; plasma%electron_temperature = 0
        call island_response(tokamak(1.0_dp), plasma, coarse, at, status)
        if (status /= DK_ISLAND_OK) error stop 'frozen: no solution of ions'
        weights = 0
        call energy(weights)
        ratio = 1 - weights(2)/weights(1)
        flow = 1 - (1 - trapped)*ratio
        print '(a,2f9.4)', 'collisional coefficient ', ratio, 1.173_dp
        if (abs(ratio - 1.173_dp) > 2e-3_dp) error stop 'collisional coefficient'
        call compare('ion temperature gradient', at%far(1), &
            -0.5_dp*inverse*plasma%ion_temperature*flow, 3e-4_dp)
    end subroutine frozen

    !> int nu v^4 exp(-v^2) (1, v^2 - 3/2) with the pitch-angle scattering of like particles
    subroutine energy(weights)
        real(dp), intent(out) :: weights(2)
        integer, parameter :: n = 200
        real(dp) :: v(n), w(n), nu(n)
        call gauss_legendre(n, v, w)
        v = 4*(1 + v); w = 4*w
        nu = erf(v)*(1 - 1/(2*v**2)) + exp(-v**2)/(sqrt(pi)*v)
        weights = [sum(w*v*nu*exp(-v**2)), sum(w*v*nu*exp(-v**2)*(v**2 - 1.5_dp))]
    end subroutine energy

    !> Flat inside and constant flux between the surfaces outside
    subroutine wide()
        type(island_plasma_t) :: plasma
        real(dp) :: share, error
        integer :: status
        plasma = case(0.02_dp, 0.05_dp, 1e-4_dp)
        call island_share(tokamak(0.0_dp), plasma, island_grid_t(), share, error, status)
        if (status /= DK_ISLAND_OK) error stop 'wide: no solution'
        call compare('wide island', share, 1.0_dp, 0.06_dp)
    end subroutine wide

    !> Ions average over an island of a third of their gyroradius. The electrons lose their part of
    !! the current as in a wide island
    subroutine narrow()
        type(island_plasma_t) :: plasma
        type(island_response_t) :: at
        type(island_grid_t) :: grid
        real(dp) :: electrons, total, lost(2)
        integer :: status
        grid = island_grid_t(harmonics=3)
        plasma = case(3.0_dp, 0.05_dp, 1e-2_dp)
        plasma%speed = 1e3_dp; plasma%electron_radius = -plasma%ion_radius/plasma%speed
        call island_response(tokamak(0.0_dp), plasma, grid, at, status)
        if (status /= DK_ISLAND_OK) error stop 'narrow: no solution'
        total = sum(at%far); lost(1) = sum(at%cosine)
        ! Ions without a force, the same force on the electrons
        plasma%density = plasma%density/2; plasma%potential = -plasma%density
        plasma%ion_temperature = 0
        call island_response(tokamak(0.0_dp), plasma, grid, at, status)
        if (status /= DK_ISLAND_OK) error stop 'narrow: no solution of electrons'
        electrons = sum(at%far); lost(2) = sum(at%cosine)
        print '(a,4f9.4)', 'lost by both, by electrons, their part of the current ', &
            lost(1)/(wide_island*total), lost(2)/(wide_island*total), electrons/total
        if (abs(lost(1)/lost(2) - 1) > 0.15_dp) error stop 'narrow island'
        if (lost(1)/(wide_island*total) > 0.7_dp) error stop 'the ions lose their current'
    end subroutine narrow

    !> x to -x reverses shear and gradients. The current changes its sign, the share does not
    subroutine mirror()
        type(island_plasma_t) :: plasma
        type(island_field_t) :: field
        type(island_response_t) :: at(2)
        type(island_grid_t) :: grid
        integer :: k, status
        grid = island_grid_t(harmonics=2, momenta=30, layers=2)
        field = tokamak(1.0_dp)
        plasma = case(1.0_dp, 0.05_dp, 1e-2_dp)
        plasma%potential = 0.7_dp*plasma%density
        do k = 1, 2
            call island_response(field, plasma, grid, at(k), status)
            if (status /= DK_ISLAND_OK) error stop 'mirror: no solution'
            plasma%shear = -plasma%shear; plasma%density = -plasma%density
            plasma%ion_temperature = -plasma%ion_temperature
            plasma%electron_temperature = -plasma%electron_temperature
            plasma%potential = -plasma%potential
            field%slope_cosine = -field%slope_cosine
        end do
        call compare('mirrored ions', -at(2)%cosine(1), at(1)%cosine(1), 1e-3_dp)
        call compare('mirrored electrons', -at(2)%cosine(2), at(1)%cosine(2), 1e-3_dp)
        field%slope_cosine = 3*field%slope_cosine
        call island_response(field, plasma, grid, at(2), status)
        if (abs(at(2)%cosine(1)/at(1)%cosine(1) - 1) < 1e-2_dp) error stop 'drift without effect'
    end subroutine mirror

    !> The part of the current that is not linear in the gradients damps the island outside of the
    !! range between rest and the motion of the ions and drives it inside
    subroutine rotation()
        real(dp), parameter :: motion(3) = [-0.5_dp, 1.0_dp, 2.0_dp], small = 1e-3_dp
        type(island_plasma_t) :: plasma
        type(island_response_t) :: at(2)
        type(island_grid_t) :: grid
        real(dp) :: polarisation(3)
        integer :: k, j, status
        grid = island_grid_t(harmonics=3, layers=2, tolerance=1e-4_dp)
        do k = 1, 3
            do j = 1, 2
                plasma = case(0.5_dp, 0.05_dp, 3e-3_dp)
                plasma%ion_temperature = 0; plasma%electron_temperature = 0
                plasma%density = plasma%density*merge(1.0_dp, small, j == 1)
                plasma%potential = motion(k)*plasma%density
                call island_response(tokamak(0.0_dp), plasma, grid, at(j), status)
                if (status /= DK_ISLAND_OK) error stop 'rotation: no solution'
            end do
            polarisation(k) = (sum(at(1)%cosine) - sum(at(2)%cosine)/small)/sum(at(1)%far)
        end do
        print '(a,3f9.4)', 'polarisation over bootstrap current ', polarisation
        ! A positive current far away over a negative loss
        if (.not. (polarisation(1) < 0 .and. polarisation(2) > 0 .and. &
            polarisation(3) > 1.5_dp*polarisation(2))) error stop 'polarisation current'
    end subroutine rotation

    !> Slow motion of thin orbits against their exact return: change of m theta - n phi per orbit
    !! on the resonant surface, passing and trapped
    subroutine drift()
        integer, parameter :: points = 200, quadrature = 64
        real(dp), parameter :: s = 0.3_dp, energy = 1e-19_dp, field0 = 2.3_dp
        real(dp), parameter :: mirror(4) = [0.3_dp, 0.8_dp, 1.02_dp, 1.07_dp]
        type(boozer_file_t) :: bf
        type(orbit_particle_t) :: ion
        real(dp) :: g, i, g_s, i_s, iota, psi_s, iota_s, step, radius, v, exact, mean
        real(dp) :: b, b_s, theta, y, shift, time, change, pitch, scatter(3), omega(2), low, &
            high, turn, angle, weight
        integer :: k, j, side, status, unit
        logical :: trapped
        open (newunit=unit, file='dk_island_drift.bc', status='replace', action='write')
        write (unit, '(a)') 'CC circular tokamak', ' m0b n0b nsurf nper flux a R', &
            ' 1 0 19 1 -1.3 0.5 1.7'
        do k = 1, 19
            associate (s => k/20.0_dp)
                write (unit, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)', ' [A]'
                write (unit, '(6es24.16)') s, 0.9_dp - 0.3_dp*s, -1.2e7_dp, 0.0_dp, 0.0_dp, 0.0_dp
                write (unit, '(a)') ' m n r z phib-phi bmn'
                write (unit, '(2i5,4es24.16)') 0, 0, 1.7_dp, 0.0_dp, 0.0_dp, field0*(1 + 0.1_dp*s)
                write (unit, '(2i5,4es24.16)') 1, 0, 0.5_dp*sqrt(s), 0.5_dp*sqrt(s), 0.0_dp, &
                    -0.2_dp*sqrt(s)
            end associate
        end do
        close (unit)
        call load_boozer_file('dk_island_drift.bc', bf, status)
        if (status /= 0) error stop 'drift: field'
        ion%mass = 3.34e-27_dp; ion%charge = 1.602e-19_dp; ion%energy = energy; ion%s_ref = s
        v = sqrt(2*energy/ion%mass)
        call orbit_state(bf, s, 0.0_dp, low, b_s, g, i, g_s, i_s, iota, psi_s, status)
        call orbit_state(bf, s, pi, high, b_s, g, i, g_s, i_s, iota, psi_s, status)
        step = 1e-4_dp
        call orbit_state(bf, s + step, 0.0_dp, b, b_s, g, i, g_s, i_s, iota_s, psi_s, status)
        iota_s = (iota_s - iota)/step
        ! Gyroradius in the field that closes the orbits per unit of s, |B| over field0
        radius = ion%mass*v/(ion%charge*field0)*g/(iota*psi_s)
        do k = 1, size(mirror)
            pitch = mirror(k)*field0/max(low, high)
            ion%mu = pitch*energy/field0
            exact = 0
            do side = 1, -1, -2
                call orbit_frequencies(bf, ion, s, real(side, dp), quadrature, omega(1), omega(2), &
                    trapped, status)
                if (status /= 0) error stop 'drift: orbit'
                if (trapped) exact = -iota*omega(2)/omega(1)
                if (.not. trapped) exact = exact &
                    + side*(1 - abs(iota*omega(2)/omega(1)))/2
            end do
            mean = 0
            ! Without the singularity at the turning points, where |B| = field0/pitch
            turn = acos(max((field0*(1 + 0.1_dp*s) - field0/pitch)/(0.2_dp*sqrt(s)), -1.0_dp))
            do j = 1, points
                angle = pi*((j - 0.5_dp)/points - 0.5_dp)
                theta = 2*angle; weight = 1.0_dp/points
                if (trapped) then
                    theta = turn*sin(angle); weight = turn*cos(angle)/points
                end if
                call orbit_state(bf, s, theta, b, b_s, g, i, g_s, i_s, iota, psi_s, status)
                b = b/field0; b_s = b_s/field0
                call dk_island_orbit(pitch, b, b_s, radius, 1.0_dp, y, shift, time, change, &
                    scatter(1), scatter(2), scatter(3))
                mean = mean + (iota_s/iota*shift + radius/2*change)*weight
            end do
            print '(a,l2,3es13.4)', 'change of the angle ', trapped, mean, exact, mean/exact - 1
            if (abs(mean/exact - 1) > 1e-5_dp) error stop 'drift of the orbits'
        end do
    end subroutine drift

    !> Circular tokamak, half-width of 0.02 radii at unit shear for a slope of 1
    type(island_field_t) function tokamak(slope) result(field)
        real(dp), intent(in) :: slope
        integer, parameter :: harmonics = 8, points = 64
        real(dp) :: angle, b
        integer :: i, k
        allocate (field%cosine(0:harmonics), field%sine(0:harmonics), &
            field%slope_cosine(0:harmonics), field%slope_sine(0:harmonics), source=0.0_dp)
        do i = 1, points
            angle = 2*pi*i/points; b = 1/(1 + eps*cos(angle))
            do k = 0, harmonics
                field%cosine(k) = field%cosine(k) + merge(1, 2, k == 0)*b*cos(k*angle)/points
                field%slope_cosine(k) = field%slope_cosine(k) + merge(1, 2, k == 0)*slope*shear &
                    *b*(1 - b)*cos(k*angle)/points
            end do
        end do
    end function tokamak

    !> Equal gradients of density and temperatures at the ion gyroradius radius in half-widths
    type(island_plasma_t) function case(radius, nu, diffusion) result(plasma)
        real(dp), intent(in) :: radius, nu, diffusion
        plasma%shear = shear; plasma%m = 2
        plasma%ion_radius = radius; plasma%electron_radius = -radius/plasma%speed
        plasma%ii = nu*eps**1.5_dp; plasma%ee = plasma%ii; plasma%ei = plasma%ii
        plasma%diffusion = diffusion*plasma%m*shear
        plasma%density = shear; plasma%ion_temperature = shear; plasma%electron_temperature = shear
    end function case

    subroutine compare(name, value, exact, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, exact, tolerance
        print '(a,3es12.4)', name//' ', value, exact, value/exact - 1
        if (abs(value/exact - 1) > tolerance) error stop 'deviation too large'
    end subroutine compare
end program test_dk_island
