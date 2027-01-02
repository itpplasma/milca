!> Derivatives of roots and quasilinear fluxes of the line solver against central differences of
!! solved roots, which converge with the square of the step: two and three species, trapped and
!! passing particles, collisions, sheared flow, magnetic fluctuations of direction and strength, slowing-down distribution. Every kind of input is
!! varied alone, the fields of the line along a pattern without symmetry. Also of the flux times the
!! intensity I = r^2 gamma/(gamma + c r)/k_y of a stellarator, with r dr = gamma d gamma + max(omega, 0) d omega
!! and dI/I = 2 dr/r + d gamma/gamma - (d gamma + c dr)/(gamma + c r).
!! usage: test_gk_line_gradient CBC32_EIK
program test_gk_line_gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_line
    use milca_gk_line_gradient
    use milca_gk_turbulent_flux, only: gk_stellarator_intensity
    implicit none
    character(12), parameter :: inputs(15) = [character(12) :: 'B', 'grad y', 'curvature', 'grad B', &
        'step', 'beta', 'density', 'temperature', 'a/L_n', 'a/L_T', 'nu', 'Z_eff', 'flow', 'birth', 'critical']
    type(gk_eik_t) :: e
    type(gk_line_t) :: line
    type(gk_species_t) :: pair(2), one(1), beam(3)
    character(512) :: path
    integer :: st
    logical :: ok = .true.

    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    line%dl = (e%theta(2) - e%theta(1))/e%gradpar(1)
    ! Without equal maxima at the ends, where the derivative differs between the directions
    line%bmag = e%bmag*[(1 + 1e-3_dp*sin(0.9_dp*st), st=1, size(e%bmag))]
    line%wave2 = e%gds2/e%bmag**2; line%curvature = e%cvdrift/2; line%gradb = e%gbdrift/2
    one(1) = gk_species_t(fprim=0.8_dp, tprim=2.49_dp)
    pair(1) = one(1)
    pair(1)%boltzmann = .false.
    pair(2) = gk_species_t(charge=-1.0_dp, mass=1/3670.0_dp, fprim=0.8_dp, tprim=2.49_dp)
    call compare('ions, electrons', line, pair, 0.3_dp, (0.24_dp, 0.23_dp), 8, 4)
    pair%nu = [0.01_dp, 0.3_dp]; pair(2)%zeff = 1.4_dp; pair(1)%sheared = 0.4_dp
    call compare('collisions, flow', line, pair, 0.3_dp, (0.24_dp, 0.2_dp), 6, 4)
    pair%nu = [0.002_dp, 0.02_dp]; pair%tprim = 6; pair%fprim = 3
    call compare('trapped alone', line, pair, 0.3_dp, (0.118_dp, 0.283_dp), 8, 0)
    pair%tprim = 2.49_dp; pair%fprim = 0.8_dp
    line%beta = 0.015_dp
    pair%nu = [0.0_dp, 0.1_dp]; pair%temperature = [1.0_dp, 1.1_dp]
    call compare('magnetic', line, pair, 0.3_dp, (1.07_dp, 0.31_dp), 6, 4)
    line%compression = .true.
    call compare('field strength', line, pair, 0.3_dp, (1.07_dp, 0.31_dp), 6, 4)
    beam(1:2) = pair
    beam(1)%density = 0.9_dp; beam(2)%sheared = 0
    beam(3) = gk_slowing_down(1.0_dp, 1.0_dp, 0.1_dp, 40.0_dp, 18.0_dp, 3.0_dp, 2.0_dp)
    beam(3)%sheared = 0.3_dp
    line%beta = 0.004_dp
    call compare('slowing-down ions, field strength', line, beam, 0.3_dp, (0.24_dp, 0.15_dp), 8, 4)
    line%compression = .false.
    call compare('slowing-down ions', line, beam, 0.3_dp, (0.24_dp, 0.15_dp), 8, 4)
    if (.not. ok) error stop 'derivatives of the line solver'
    print '(a)', 'gk_line_gradient: PASS'
contains
    subroutine compare(title, line, species, ky, guess, trapped, passing)
        character(*), intent(in) :: title
        type(gk_line_t), intent(in) :: line
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: guess
        integer, intent(in) :: trapped, passing
        real(dp), parameter :: plan(2, 3) = reshape([0.3_dp, 1.0_dp, -0.7_dp, 0.8_dp, 0.5_dp, 1.2_dp], [2, 3]), &
            far = 2e-5_dp, near = 2e-6_dp
        integer, parameter :: steps(4) = [1, -1, 2, -2]
        type(gk_line_t) :: t
        type(gk_gradient_t) :: g, q
        complex(dp), allocatable :: phi(:)
        complex(dp) :: omega, d_omega, root(4), exact
        real(dp) :: flux, fluxes(4), values(2, size(species)), pattern(size(line%bmag)), d_flux, exact_flux, &
            errors(3), weight(2, size(species)), h, limit, level, d_level, d_heat, exact_heat, rate, d_rate, &
            unity(8, size(line%bmag))
        integer :: n, k, i, status
        weight = plan(:, :size(species))
        t = line
        call gk_line_setup(t, trapped, passing, 6)
        n = t%nz*t%fields
        allocate (phi(n), source=(0.0_dp, 0.0_dp))
        omega = guess
        call gk_line_root(t, species, ky, 1e-13_dp, omega, phi, status)
        if (status /= 0) error stop 'root'
        call gk_line_root_gradient(t, species, ky, omega, phi, g, status)
        call gk_line_flux_gradient(t, species, ky, omega, phi, weight, flux, q, status)
        call fluxes_of(t, species, ky, omega, phi, values)
        print '(2a, 2f10.6, a, 2f12.6)', title, ', omega ', omega, ', flux ', flux, sum(weight*values)
        if (abs(flux - sum(weight*values)) > 1e-12_dp*abs(flux)) ok = .false.
        pattern = [(sin(1.3_dp*i) + 0.5_dp*cos(0.37_dp*i*i), i=1, t%nz)]
        unity = 1
        level = gk_stellarator_intensity(omega, ky, unity)
        do k = 1, size(inputs)
            if (inputs(k) == 'beta' .and. t%fields == 1) cycle
            if (any(inputs(k) == ['nu   ', 'Z_eff']) .and. all(species%nu <= 0)) cycle
            if (any(inputs(k) == ['birth   ', 'critical']) .and. all(species%birth <= 0)) cycle
            if (inputs(k) == 'grad B' .and. t%fields == 2) cycle
            ! Points of the line near a turning point change as the root of their distance from it.
            ! The difference in B deviates by 1e-3 at the far step, 1.5e-5 at the near one and, from
            ! two steps without the quadratic term, by the rounding of the roots
            h = merge(near, far, inputs(k) == 'B')
            limit = merge(1e-5_dp, 1e-6_dp, inputs(k) == 'B')
            do i = 1, 4
                call solve(inputs(k), h*steps(i), line, species, ky, omega, phi, trapped, passing, &
                    root(i), fluxes(i), weight, pattern)
            end do
            d_omega = (8*(root(1) - root(2)) - (root(3) - root(4)))/(12*h)
            d_flux = (8*(fluxes(1) - fluxes(2)) - (fluxes(3) - fluxes(4)))/(12*h)
            exact = along(inputs(k), g, line, species, pattern)
            exact_flux = real(along(inputs(k), q, line, species, pattern), dp)
            rate = hypot(aimag(omega), max(real(omega), 0.0_dp))
            d_rate = (aimag(omega)*aimag(exact) + max(real(omega), 0.0_dp)*real(exact))/rate
            d_level = level*(2*d_rate/rate + aimag(exact)/aimag(omega) &
                - (aimag(exact) + 0.3_dp*d_rate)/(aimag(omega) + 0.3_dp*rate))
            exact_heat = exact_flux*level + flux*d_level
            fluxes = fluxes*[(gk_stellarator_intensity(root(i), ky, unity), i=1, 4)]
            d_heat = (8*(fluxes(1) - fluxes(2)) - (fluxes(3) - fluxes(4)))/(12*h)
            errors = [abs(d_omega - exact)/max(abs(exact), 1e-3_dp), &
                abs(d_flux - exact_flux)/max(abs(exact_flux), 1e-3_dp*abs(flux)), &
                abs(d_heat - exact_heat)/max(abs(exact_heat), 1e-3_dp*abs(flux*level))]
            print '(2x, a, 2es14.6, a, es14.6, a, 3es9.1)', inputs(k), exact, ', flux ', exact_flux, &
                ', deviation ', errors
            if (any(.not. errors < limit)) ok = .false.
        end do
    end subroutine compare

    subroutine change(name, step, line, species, pattern)
        !! Every species gets another share of the change
        character(*), intent(in) :: name
        real(dp), intent(in) :: step, pattern(:)
        type(gk_line_t), intent(inout) :: line
        type(gk_species_t), intent(inout) :: species(:)
        real(dp) :: part(size(species))
        integer :: i
        part = [(step/i, i=1, size(species))]
        select case (name)
        case ('B'); line%bmag = line%bmag*(1 + step*pattern)
        case ('grad y'); line%wave2 = line%wave2*(1 + step*pattern)
        case ('curvature'); line%curvature = line%curvature + step*pattern
        case ('grad B'); line%gradb = line%gradb + step*pattern
        case ('step'); line%dl = line%dl*(1 + step)
        case ('beta'); line%beta = line%beta*(1 + step)
        case ('density'); species%density = species%density*(1 + part)
        case ('temperature'); species%temperature = species%temperature*(1 + part)
        case ('a/L_n'); species%fprim = species%fprim + part
        case ('a/L_T'); species%tprim = species%tprim + part
        case ('nu'); species%nu = species%nu*(1 + part)
        case ('Z_eff'); species%zeff = species%zeff + part
        case ('flow'); species%sheared = species%sheared + part
        case ('birth'); species%birth = species%birth*(1 + part)
        case ('critical'); species%critical = species%critical*(1 + part)
        end select
    end subroutine change

    complex(dp) function along(name, g, line, species, pattern) result(d)
        !! Derivative g along change
        character(*), intent(in) :: name
        type(gk_gradient_t), intent(in) :: g
        type(gk_line_t), intent(in) :: line
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: pattern(:)
        real(dp) :: part(size(species))
        integer :: i
        part = [(1.0_dp/i, i=1, size(species))]
        select case (name)
        case ('B'); d = sum(g%bmag*line%bmag*pattern)
        case ('grad y'); d = sum(g%wave2*line%wave2*pattern)
        case ('curvature'); d = sum(g%curvature*pattern)
        case ('grad B'); d = sum(g%gradb*pattern)
        case ('step'); d = g%dl*line%dl
        case ('beta'); d = g%beta*line%beta
        case ('density'); d = sum(g%species(GK_DENSITY, :)*species%density*part)
        case ('temperature'); d = sum(g%species(GK_TEMPERATURE, :)*species%temperature*part)
        case ('a/L_n'); d = sum(g%species(GK_FPRIM, :)*part)
        case ('a/L_T'); d = sum(g%species(GK_TPRIM, :)*part)
        case ('nu'); d = sum(g%species(GK_NU, :)*species%nu*part)
        case ('Z_eff'); d = sum(g%species(GK_ZEFF, :)*part)
        case ('flow'); d = sum(g%species(GK_SHEARED, :)*part)
        case ('birth'); d = sum(g%species(GK_BIRTH, :)*species%birth*part)
        case ('critical'); d = sum(g%species(GK_CRITICAL, :)*species%critical*part)
        case default; error stop 'input'
        end select
    end function along

    subroutine solve(name, step, line, species, ky, omega, phi, trapped, passing, root, flux, weight, &
            pattern)
        character(*), intent(in) :: name
        real(dp), intent(in) :: step, ky, weight(:, :), pattern(:)
        type(gk_line_t), intent(in) :: line
        type(gk_species_t), intent(in) :: species(:)
        complex(dp), intent(in) :: omega, phi(:)
        integer, intent(in) :: trapped, passing
        complex(dp), intent(out) :: root
        real(dp), intent(out) :: flux
        type(gk_line_t) :: t
        type(gk_species_t) :: s(size(species))
        complex(dp) :: mode(size(phi))
        real(dp) :: values(2, size(species))
        integer :: status
        t = line; s = species; root = omega; mode = phi
        call change(name, step, t, s, pattern)
        call gk_line_setup(t, trapped, passing, 6)
        call gk_line_root(t, s, ky, 1e-13_dp, root, mode, status)
        if (status /= 0) error stop 'changed root'
        call fluxes_of(t, s, ky, root, mode, values)
        flux = sum(weight*values)
    end subroutine solve

    subroutine fluxes_of(t, species, ky, omega, phi, values)
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:)
        real(dp), intent(out) :: values(:, :)
        real(dp) :: flux(2, 3)
        integer :: s
        do s = 1, size(species)
            call gk_line_flux(t, species(s), ky, omega, phi, flux)
            values(:, s) = flux(:, 1) + species(s)%fprim*flux(:, 2) + species(s)%tprim*flux(:, 3)
        end do
    end subroutine fluxes_of
end program test_gk_line_gradient
