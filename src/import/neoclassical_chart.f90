module milca_neoclassical_chart
    !! Neoclassical fluxes and bootstrap current on surfaces of any nested equilibrium from local
    !! drift kinetics with the full linearised collision operator (docs/bootstrap-current.md,
    !! "Drift kinetics"). Fields with |B|(theta - N phi) in Boozer angles take one angle.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_weights
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field, flux_jacobian
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_complete_lambda
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_flux, only: sf_flux
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        power_series
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, collop_gauss_grid, &
        COLLOP_OK, COLLOP_LORENTZ, COLLOP_FULL
    use milca_dk_surface_gpu, only: surface_device_t
    use milca_dk_surface, only: surface_transport, surface_fluxes, surface_prescribed_fluxes, &
        surface_coefficients, surface_drive, SURFACE_OK
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_root_t, &
        ambipolar_current, ambipolar_roots, ambipolar_select, radial_current_t, &
        ambipolar_logarithms, coarser_resolution, COARSER, AMBIPOLAR_OK
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric
    implicit none
    private
    public :: neoclassical_surfaces, neoclassical_errors, neoclassical_parallel, neoclassical_geometry, &
        neoclassical_profiles, neoclassical_speeds, neoclassical_coarser

    integer, parameter, public :: NEOCLASSICAL_OK = 0, NEOCLASSICAL_BAD_INPUT = 1, &
        NEOCLASSICAL_NO_ROOT = 2, NEOCLASSICAL_FAILED = 3
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp
    real(dp), parameter :: electron_mass = 9.1093837015e-31_dp, dalton = 1.66053906892e-27_dp

    type, extends(radial_current_t) :: surface_current_t
        type(ambipolar_surface_t) :: s
    contains
        procedure :: at => surface_current_at
    end type surface_current_t

    type, public :: neoclassical_options_t
        !> Points on one field period (odd), Legendre polynomials (even), Gauss points in speed
        integer :: ntheta = 25, nzeta = 25, legendre = 60, speeds = 8
        !> With elements > 0 instead elements of this order up to speed times the thermal speed
        integer :: elements = 0, order = 5
        real(dp) :: speed = 5
        !> Ion mass in u
        real(dp) :: mass = 2.014_dp
        !> Coulomb logarithms of electrons with any species and of ions with ions, 0: from the plasma
        real(dp) :: logarithms(2) = 0
        !> A field takes one angle if |B| deviates from |B|(theta - helicity nfp phi) by less than
        !! this part of its variation, root mean square.
        real(dp) :: symmetry = 0.02_dp
        !> The electric potential follows from ambipolar fluxes, otherwise it is the series
        !! potential(1) + potential(2) s + ... [V]. It changes nothing in a symmetric field.
        logical :: ambipolar = .false.
        real(dp) :: potential(10) = 0
        !> A GPU with gpu%bits = 32 for the full drift-kinetic equation (docs/drift-kinetics.md)
        type(surface_device_t) :: gpu
        !> Several kinds of ions, up to the first charge of 0, in place of the one of the plasma: mass
        !! [u], coefficients in s of the density [m^-3] and the temperature [eV]. Their charge has to
        !! be that of the electrons
        real(dp) :: ion_charge(12) = 0, ion_mass(12) = 2.014_dp
        real(dp) :: ion_density(10, 12) = 0, ion_temperature(10, 12) = 0
    end type neoclassical_options_t

    type, public :: neoclassical_surface_t
        !> <j.B> [T A/m^2] along B, d Phi/d rho [V], deviation of |B| from its symmetry
        real(dp) :: parallel = 0, potential = 0, asymmetry = 0
        !> <Gamma . grad rho> [m^-3 s^-1] and <Q . grad rho> [W/m^3] of electrons and of all ions,
        !! rho = sqrt(s) without unit, Q the flux of kinetic energy
        real(dp) :: particle(2) = 0, energy(2) = 0
        !> The same of each kind of ions, and the sum of the charges that the ions carry [e]
        real(dp), allocatable :: ion_particle(:), ion_energy(:)
        real(dp) :: ion_charge = 0
        integer :: status = NEOCLASSICAL_BAD_INPUT
    end type neoclassical_surface_t
contains
    subroutine neoclassical_surfaces(boozer, nfp, unit, rho, plasma, options, surfaces, status)
        !! boozer: chart in Boozer angles with the field in units of unit [T].
        class(flux_equilibrium_t), intent(in) :: boozer
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit, rho(:)
        type(bootstrap_plasma_t), intent(in) :: plasma
        type(neoclassical_options_t), intent(in) :: options
        type(neoclassical_surface_t), allocatable, intent(out) :: surfaces(:)
        integer, intent(out) :: status
        type(ambipolar_surface_t) :: s
        real(dp) :: b0, unused, slope
        integer :: k
        allocate (surfaces(size(rho)))
        status = NEOCLASSICAL_BAD_INPUT
        if (options%legendre < 4 .or. mod(options%legendre, 2) /= 0) return
        call neoclassical_speeds(options, s%grid, status)
        if (status /= NEOCLASSICAL_OK) return
        s%n_leg = options%legendre
        s%gpu = options%gpu
        do k = 1, size(rho)
            associate (o => surfaces(k))
                call neoclassical_geometry(boozer, nfp, unit, rho(k), plasma%helicity, options, s, &
                    b0, o%asymmetry, status)
                if (status == NEOCLASSICAL_OK) &
                    call neoclassical_profiles(plasma, options, rho(k), s, status)
                call power_series(options%potential, rho(k)**2, unused, slope)
                o%potential = 2*rho(k)*slope
                if (size(s%b, 2) == 1) then
                    ! A field without variation along phi turns with the plasma: no potential.
                    o%potential = 0
                else if (options%ambipolar) then
                    if (status == NEOCLASSICAL_OK) call electric_field(s, b0, o, status)
                    o%status = status
                    cycle
                end if
                if (status == NEOCLASSICAL_OK) call fluxes(s, b0, o, status)
                o%status = status
            end associate
        end do
        status = maxval(surfaces%status)
    end subroutine neoclassical_surfaces

    subroutine neoclassical_speeds(options, grid, status)
        type(neoclassical_options_t), intent(in) :: options
        type(collop_grid_t), intent(out) :: grid
        integer, intent(out) :: status
        if (options%elements == 0) then
            call collop_gauss_grid(options%speeds, grid, status)
        else
            call collop_make_grid(options%speed, options%elements, options%order, grid, status)
        end if
        status = merge(NEOCLASSICAL_OK, NEOCLASSICAL_BAD_INPUT, status == COLLOP_OK)
    end subroutine neoclassical_speeds

    subroutine neoclassical_coarser(direction, options, status)
        !! coarser_resolution in the points or elements in speed that the options use
        integer, intent(in) :: direction
        type(neoclassical_options_t), intent(inout) :: options
        integer, intent(out) :: status
        integer :: speeds
        speeds = merge(options%speeds, options%elements, options%elements == 0)
        call coarser_resolution(direction, options%ntheta, options%nzeta, options%legendre, speeds, status)
        if (options%elements == 0) then
            options%speeds = speeds
        else
            options%elements = speeds
        end if
        status = merge(NEOCLASSICAL_OK, NEOCLASSICAL_BAD_INPUT, status == AMBIPOLAR_OK)
    end subroutine neoclassical_coarser

    subroutine neoclassical_errors(boozer, nfp, unit, rho, plasma, options, surfaces, errors, status)
        !! Numerical errors of surfaces, the solutions of neoclassical_surfaces, from the changes
        !! with coarser_resolution. While the polynomials do not
        !! resolve the layer at the trapped orbits, the error falls with the inverse of their number
        !! and is twice the change. Once resolved it falls faster, as in speed, where the splines are
        !! or Gauss points are of high order. No bound: the speed of the convergence is assumed, and the
        !! harmonics of the Boozer angles and the equilibrium are the same.
        class(flux_equilibrium_t), intent(in) :: boozer
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit, rho(:)
        type(bootstrap_plasma_t), intent(in) :: plasma
        type(neoclassical_options_t), intent(in) :: options
        type(neoclassical_surface_t), intent(in) :: surfaces(:)
        type(neoclassical_surface_t), allocatable, intent(out) :: errors(:)
        integer, intent(out) :: status
        type(neoclassical_options_t) :: fewer
        type(neoclassical_surface_t), allocatable :: other(:)
        integer :: direction, k
        allocate (errors(size(rho)))
        errors%status = surfaces%status
        do direction = 1, COARSER
            fewer = options
            call neoclassical_coarser(direction, fewer, status)
            if (status /= NEOCLASSICAL_OK) then
                status = NEOCLASSICAL_BAD_INPUT
                return
            end if
            call neoclassical_surfaces(boozer, nfp, unit, rho, plasma, fewer, other, status)
            do k = 1, size(rho)
                associate (e => errors(k), o => surfaces(k), c => other(k))
                    e%parallel = e%parallel + 2*abs(c%parallel - o%parallel)
                    e%potential = e%potential + 2*abs(c%potential - o%potential)
                    e%particle = e%particle + 2*abs(c%particle - o%particle)
                    e%energy = e%energy + 2*abs(c%energy - o%energy)
                    e%status = max(e%status, c%status)
                end associate
            end do
        end do
        status = maxval(errors%status)
    end subroutine neoclassical_errors

    subroutine neoclassical_parallel(map, surfaces, plasma, options, nodes, jb, change, solved, status)
        !! <j . B> [T A/m^2] at the surfaces of a solved map from drift kinetics at the given number
        !! of radii, positive where it raises the enclosed current. Between them jb over its scale
        !! for few collisions,
        !!     f_t |G/(iota psi_s)| e ((T_e + T_i/Z)|n'| + n |T_e'| + n |T_i'|/Z),  ' = d/ds,
        !! is a polynomial in rho. change: largest change of jb over its maximum if the
        !! polynomial leaves out the radius that matters most.
        type(sf_map_t), intent(in) :: map
        type(bootstrap_surface_t), intent(in) :: surfaces(:)
        type(bootstrap_plasma_t), intent(in) :: plasma
        type(neoclassical_options_t), intent(in) :: options
        integer, intent(in) :: nodes
        real(dp), allocatable, intent(out) :: jb(:)
        real(dp), intent(out) :: change
        type(neoclassical_surface_t), allocatable, intent(out) :: solved(:)
        integer, intent(out) :: status
        type(vmec_flux_t) :: eq
        type(sfl_flux_t) :: boozer
        type(bootstrap_surface_t) :: at
        real(dp) :: rho(nodes), ratio(nodes), weight(nodes, size(surfaces)), base(size(surfaces))
        real(dp) :: drift(2), force(2)
        integer :: k, m, n
        status = NEOCLASSICAL_BAD_INPUT; change = 0
        if (nodes < 3) return
        rho = [(0.5_dp - 0.5_dp*cos(pi*(2*k - 1)/(2*nodes)), k=1, nodes)]
        m = max(2*maxval(map%m), 8); n = 2*maxval(abs(map%n))
        call sf_flux(map, 201, 1.0_dp, eq)
        call vmec_flux_complete_lambda(eq, drift, force)
        call sfl_flux_init(boozer, eq, SFL_BOOZER, map%nfp, 51, m, n, 4*m + 1, 4*n + 1, status)
        if (status /= 0) then
            status = NEOCLASSICAL_BAD_INPUT
            return
        end if
        call neoclassical_surfaces(boozer, map%nfp, 1.0_dp, rho, plasma, options, solved, status)
        if (status /= NEOCLASSICAL_OK) return
        do k = 1, nodes
            at%s = rho(k)**2
            at%trapped = between(surfaces%trapped); at%g = between(surfaces%g)
            at%iota = between(surfaces%iota); at%psi_s = between(surfaces%psi_s)
            ratio(k) = solved(k)%parallel/scale(at)
        end do
        do k = 1, size(surfaces)
            call lagrange_weights(nodes, sqrt(surfaces(k)%s), rho, weight(:, k))
            base(k) = scale(surfaces(k))
        end do
        ! In the left-handed angles of the map a current along B lowers the enclosed current.
        jb = -base*matmul(ratio, weight)
        change = left_out()
    contains
        real(dp) function between(values)
            ! Linear in rho between the surfaces
            real(dp), intent(in) :: values(:)
            real(dp) :: x
            integer :: i
            i = min(max(count(sqrt(surfaces%s) < rho(k)), 1), size(surfaces) - 1)
            x = (rho(k) - sqrt(surfaces(i)%s))/(sqrt(surfaces(i + 1)%s) - sqrt(surfaces(i)%s))
            between = values(i) + x*(values(i + 1) - values(i))
        end function between

        real(dp) function scale(o)
            type(bootstrap_surface_t), intent(in) :: o
            real(dp) :: n, te, ti, dn, dte, dti
            call plasma%at(o%s, n, te, ti, dn, dte, dti)
            scale = o%trapped*abs(o%g/(o%iota*o%psi_s))*elementary*((te + ti/plasma%z)*abs(dn) &
                + n*(abs(dte) + abs(dti)/plasma%z))
        end function scale

        real(dp) function left_out()
            real(dp) :: w(nodes - 1), rest(nodes - 1)
            integer :: i, j
            left_out = 0
            do j = 1, nodes
                rest = [ratio(:j - 1), ratio(j + 1:)]
                do i = 1, size(surfaces)
                    call lagrange_weights(nodes - 1, sqrt(surfaces(i)%s), [rho(:j - 1), rho(j + 1:)], w)
                    left_out = max(left_out, abs(base(i)*dot_product(w, rest) + jb(i)))
                end do
            end do
            left_out = left_out/maxval(abs(jb))
        end function left_out
    end subroutine neoclassical_parallel

    subroutine neoclassical_geometry(boozer, nfp, unit, rho, helicity, options, s, b0, asymmetry, &
            status, geometric)
        ! |B| and the coefficients of the drift-kinetic equation in right-handed
        ! (psi, theta, phi). For |B|(theta - N phi) it is the equation of a tokamak with
        ! iota - N and G + N I. geometric: <|grad psi|^2/b^2>/(G q)^2 of moment_transport
        class(flux_equilibrium_t), intent(in) :: boozer
        integer, intent(in) :: nfp, helicity
        real(dp), intent(in) :: unit, rho
        type(neoclassical_options_t), intent(in) :: options
        type(ambipolar_surface_t), intent(inout) :: s
        real(dp), intent(out) :: b0, asymmetry
        integer, intent(out) :: status
        real(dp), intent(out), optional :: geometric
        type(flux_point_t) :: p
        real(dp) :: b(options%ntheta, options%nzeta), mean(options%ntheta), g, i, hand
        real(dp) :: steep, weight
        integer :: turns
        call sample(helicity*nfp)
        mean = sum(b, 2)/size(b, 2)
        asymmetry = norm2(b - spread(mean, 2, size(b, 2))) &
            /max(tiny(1.0_dp), norm2(b - sum(b)/size(b)))
        if (asymmetry <= max(options%symmetry, 1.0e-10_dp)) then
            turns = nint(hand)*helicity*nfp
            s%b = reshape(mean, [size(mean), 1]); s%nper = 1
        else
            if (helicity /= 0) call sample(0)
            turns = 0
            s%b = b; s%nper = nfp
        end if
        s%psi_r = hand*unit*p%psi1
        call surface_coefficients(s%b, hand*p%iota - turns, g + turns*hand*i, hand*i, b0, s%q, &
            s%i_over_g, s%kappa, status)
        status = merge(NEOCLASSICAL_OK, NEOCLASSICAL_BAD_INPUT, status == SURFACE_OK)
        if (present(geometric)) geometric = steep/weight*(s%psi_r*b0/((g + turns*hand*i)*s%q))**2
    contains
        subroutine sample(turns)
            ! At theta + turns phi. In left-handed angles theta runs backwards.
            integer, intent(in) :: turns
            real(dp) :: f(3), phi, normal(3)
            integer :: j, k, at
            g = 0; i = 0; steep = 0; weight = 0
            do j = 1, size(b, 2)
                phi = 2*pi*(j - 1)/(size(b, 2)*nfp)
                do k = 1, size(b, 1)
                    call boozer%evaluate(rho, 2*pi*(k - 1)/size(b, 1) + turns*phi, phi, p)
                    f = unit*flux_field(p)
                    hand = sign(1.0_dp, flux_jacobian(p))
                    at = merge(k, modulo(1 - k, size(b, 1)) + 1, hand > 0)
                    b(at, j) = norm2(f)
                    associate (u => p%xu(:, 2), v => p%xu(:, 3))
                        normal = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), &
                            u(1)*v(2) - u(2)*v(1)]/flux_jacobian(p)
                    end associate
                    steep = steep + sum(normal**2)/b(at, j)**4
                    weight = weight + 1/b(at, j)**2
                    i = i + dot_product(f, p%xu(:, 2))/size(b)
                    g = g + dot_product(f, p%xu(:, 3))/size(b)
                end do
            end do
        end subroutine sample
    end subroutine neoclassical_geometry

    subroutine neoclassical_profiles(plasma, options, rho, s, status)
        ! Species, Coulomb logarithms and gradients in rho
        type(bootstrap_plasma_t), intent(in) :: plasma
        type(neoclassical_options_t), intent(in) :: options
        real(dp), intent(in) :: rho
        type(ambipolar_surface_t), intent(inout) :: s
        integer, intent(out) :: status
        ! Largest charge of a plasma that is not neutral, in that of the electrons. Its part of the
        ! current depends on the electric field
        real(dp), parameter :: neutral = 1.0e-3_dp
        real(dp), allocatable :: z(:), mass(:), density(:), t(:), slope(:), t_slope(:)
        real(dp) :: n, te, ti, dn, dte, dti
        integer :: k, kinds
        call plasma%at(rho**2, n, te, ti, dn, dte, dti)
        status = NEOCLASSICAL_BAD_INPUT
        if (.not. (n > 0 .and. te > 0)) return
        kinds = count(options%ion_charge /= 0)
        if (kinds == 0) then
            z = [plasma%z]; mass = [options%mass]; density = [n/plasma%z]; t = [ti]
            slope = [dn/plasma%z]; t_slope = [dti]
        else
            if (any(options%ion_charge(:kinds) == 0)) return
            z = options%ion_charge(:kinds); mass = options%ion_mass(:kinds)
            allocate (density(kinds), t(kinds), slope(kinds), t_slope(kinds))
            do k = 1, kinds
                call power_series(options%ion_density(:, k), rho**2, density(k), slope(k))
                call power_series(options%ion_temperature(:, k), rho**2, t(k), t_slope(k))
            end do
            if (abs(sum(z*density)/n - 1) > neutral) return
        end if
        if (.not. (all(density > 0) .and. all(t > 0) .and. all(z > 0) .and. all(mass > 0))) return
        kinds = size(z)
        s%species = [collop_species_t(electron_mass, -1.0_dp, n, te*elementary), &
            (collop_species_t(mass(k)*dalton, z(k), density(k), t(k)*elementary), k=1, kinds)]
        s%lnlambda = ambipolar_logarithms(s%species)
        if (options%logarithms(1) > 0) then
            s%lnlambda(1, :) = options%logarithms(1); s%lnlambda(:, 1) = options%logarithms(1)
        end if
        if (options%logarithms(2) > 0) s%lnlambda(2:, 2:) = options%logarithms(2)
        s%dln_n = 2*rho*[dn/n, slope/density]
        s%dln_t = 2*rho*[dte/te, t_slope/t]
        status = NEOCLASSICAL_OK
    end subroutine neoclassical_profiles

    subroutine electric_field(given, b0, o, status)
        ! Potential without radial current and the fluxes there. A scan with pitch-angle scattering
        ! finds the stable root, secant steps with the full operator move it to equal fluxes.
        type(ambipolar_surface_t), intent(in) :: given
        real(dp), intent(in) :: b0
        type(neoclassical_surface_t), intent(inout) :: o
        integer, intent(out) :: status
        integer, parameter :: points = 9, max_steps = 12
        real(dp), parameter :: tolerance = 1.0e-3_dp
        type(surface_current_t) :: lorentz
        type(ambipolar_root_t), allocatable :: roots(:)
        real(dp), allocatable :: er(:), j(:), slope(:), area(:)
        real(dp) :: scale, rate, excess, last, step
        integer :: k, selected
        lorentz%s = given
        lorentz%s%model = COLLOP_LORENTZ
        ! The ion root balances the ion gradients, the electron root the electron gradients.
        scale = 2*maxval(given%species%t*(abs(given%dln_n) + 2*abs(given%dln_t)))/elementary
        call ambipolar_roots(lorentz, [(scale*(2*k - points - 1)/(points - 1), k=1, points)], &
            1.0e-3_dp*scale, roots, er, j, slope, status)
        if (status == AMBIPOLAR_OK) then
            allocate (area(size(roots)))
            call ambipolar_select(roots, er, j, slope, selected, area, status)
        end if
        if (status /= AMBIPOLAR_OK) then
            status = NEOCLASSICAL_NO_ROOT
            return
        end if
        o%potential = -roots(selected)%er
        rate = -roots(selected)%slope/elementary
        do k = 1, max_steps
            call fluxes(given, b0, o, status)
            if (status /= NEOCLASSICAL_OK) return
            excess = o%ion_charge - o%particle(1)
            if (abs(excess) <= tolerance*(abs(o%ion_charge) + abs(o%particle(1)))) return
            ! The radial current of a stable root falls with the potential.
            if (k > 1) then
                if (excess < last .eqv. step > 0) rate = (excess - last)/step
            end if
            step = -excess/rate; last = excess
            o%potential = o%potential + step
        end do
        status = NEOCLASSICAL_NO_ROOT
    end subroutine electric_field

    subroutine surface_current_at(self, er, current, slope, status)
        class(surface_current_t), intent(inout) :: self
        real(dp), intent(in) :: er
        real(dp), intent(out) :: current, slope
        integer, intent(out) :: status
        type(ambipolar_point_t) :: p
        call ambipolar_current(self%s, er, p, status)
        current = p%current; slope = p%slope
    end subroutine surface_current_at

    subroutine fluxes(s, b0, o, status)
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: b0
        type(neoclassical_surface_t), intent(inout) :: o
        integer, intent(out) :: status
        real(dp) :: phi_prime, rate
        real(dp), allocatable :: d(:, :, :, :), flow(:), particle(:), energy(:), drive(:, :), response(:, :)
        integer :: iterations, ns
        ns = size(s%species)
        allocate (d(ns, ns, 3, 3), flow(ns), particle(ns), energy(ns), drive(3, ns), response(3, ns))
        call dk_ambipolar_electric(-o%potential, s%psi_r, s%q, s%i_over_g, phi_prime, rate)
        call surface_drive(s%q, s%i_over_g, s%species, s%dln_n/s%psi_r, s%dln_t/s%psi_r, phi_prime, 0.0_dp, drive)
        call surface_transport(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%species, s%lnlambda, &
            s%grid, COLLOP_FULL, s%n_leg, d, iterations, status, electric_rate=rate, &
            drives=[.true., .true., .false.], gpu=s%gpu, combined=drive, response=response)
        if (status == SURFACE_OK) call surface_prescribed_fluxes(response, s%q, s%i_over_g, s%species, &
            particle, energy, flow, status)
        if (status == SURFACE_OK) then
            o%parallel = b0*elementary*sum(s%species%z*s%species%n*flow)
            particle = particle/s%psi_r; energy = energy/s%psi_r
            o%ion_particle = particle(2:); o%ion_energy = energy(2:)
            o%ion_charge = sum(s%species(2:)%z*o%ion_particle)
            o%particle = [particle(1), sum(o%ion_particle)]; o%energy = [energy(1), sum(o%ion_energy)]
        end if
        status = merge(NEOCLASSICAL_OK, NEOCLASSICAL_FAILED, status == SURFACE_OK)
    end subroutine fluxes
end module milca_neoclassical_chart
