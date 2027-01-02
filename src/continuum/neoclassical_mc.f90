!> Radial fluxes of one species from guiding centres with pitch-angle
!> scattering, on single surfaces or through the plasma
!> (docs/ambipolar-electric-field.md, "Radially global fluxes").
!>
!> The deviation from the Maxwellian f_M(r, K) at the end of an orbit is
!>   df = -int f_M dW,  dW = dln(n) + (K/T - 3/2) dln(T) - dK/T,
!> along the orbit, as pitch-angle scattering leaves f_M unchanged. The three
!> terms of dW are the shares of the density gradient, the temperature gradient
!> and the electric field. Each marker starts with df = 0, runs for c0
!> relaxation times and then adds df dr to the flux of the bin it is in for
!> another c1 relaxation times. The relaxation time is that of the pitch plus that
!> of the diffusion along B between high and low field,
!>   1/nu_D + 3 nu_D/(v iota B/(G + iota I))^2,
!> the second of which is the longer one in the Pfirsch-Schlueter regime.
!>
!> local:  r and K stay fixed, E x B is incompressible, the motion along B is
!>         that of milca_dk_mono. The result is that of milca_dk_ambipolar.
!> global: r, K and the pitch follow the guiding centre of boozer_drift in the
!>         full field, B . grad(r) = 0. width multiplies the magnetic drift at
!>         unchanged E x B drift, and the fluxes are divided by width^2, so that
!>         width -> 0 is a local limit that keeps the exchange of K with E_r.
!>
!> source: pitch-angle scattering leaves the total energy H of a marker unchanged, so without a
!>         source the particles of each H spread over the radius until their flux is zero. A source of
!>         r and H alone keeps the mean of df over the surface and the pitch at zero and with it the
!>         profiles, as the local equation does. Markers of similar H then run together, and
!>         the mean of df/f_M in a radial cell is taken from each.
module milca_neoclassical_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use fortnum_rng, only: rng_t, rng_next_u64, rng_uniform
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, boozer_surface, BOOZER_OK
    use milca_boozer_orbit_leaves, only: boozer_drift
    use milca_dk_ambipolar, only: ambipolar_logarithms
    use milca_dk_collop, only: collop_species_t, collop_deflection, qe => collop_qe, eps0 => collop_eps0
    use milca_edge_impurity_mc, only: marker_rng
    implicit none
    private
    public :: nmc_field_t, nmc_field, nmc_plasma_t, nmc_plasma, nmc_control_t, nmc_flux_t, &
        nmc_run, nmc_changes
    integer, parameter, public :: NMC_OK = 0, NMC_BAD_INPUT = 1, NMC_NO_FIELD = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: lanes = 16, fine = 4000
    !> speed bins of the diffusion coefficients and the range of the speed over the thermal one
    integer, parameter, public :: nmc_speed_bins = 24
    real(dp), parameter :: fastest = 6
    integer, parameter :: nx = 400, nr = 200

    !> |B| [T] over (r, theta, zeta) between two radii, r = a sqrt(s) [m].
    type :: nmc_field_t
        integer :: nfp = 1
        real(dp) :: a = 0, r_low = 0, r_high = 0
        !> d psi/ds [Wb/rad]
        real(dp) :: psi_s = 0
        !> coefficients of the uniform cubic B-splines at the nodes of theta, zeta and r,
        !> with rows repeated around the angles and one beyond each end in r
        integer :: n(3) = 0
        real(dp), allocatable :: b(:, :, :)
        !> at fine + 1 radii: iota, G, I [T m], dG/ds, dI/ds, <B^2> [T^2],
        !> dV/dr [m^2], smallest |B|
        real(dp), allocatable :: table(:, :)
    end type

    !> At the radii of the field: ln n, ln T and T [J] of the species followed, Phi [V], E_r,
    !> and their gradients; share(x, r) = sum_b ln(Lambda_ab) n_b Z_b^2 (erf - G) for the deflection.
    type :: nmc_plasma_t
        real(dp) :: mass = 0, z = 0
        real(dp), allocatable :: table(:, :), share(:, :)
    end type

    type :: nmc_control_t
        integer :: markers = 1000
        integer(int64) :: seed = 1
        logical :: global = .false.
        real(dp) :: width = 1
        !> length of a step along the orbit [m], relaxation times before and while fluxes are taken
        real(dp) :: step = 0.25_dp, c0 = 3, c1 = 3
        !> largest step in time over the deflection time
        real(dp) :: collision = 0.02_dp
        !> largest relaxation time over the deflection time, reached by slow particles only
        real(dp) :: longest = 3e3_dp
        !> global: markers start between start(1) and start(2) [m], by default (0) in the whole field. The source
        !> needs the default: markers that spread into an empty part of the field would be missing in the bins
        real(dp) :: start(2) = 0
        !> local, one speed for all markers if positive: v [m/s], nu_D [1/s], and dPhi/dpsi [1/s]
        real(dp) :: speed = 0, nu = 0, phi_prime = 0
        !> global: source that keeps the profiles, acting every hold relaxation times on cells of
        !> the width cell [m] and the given number of groups of the total energy
        logical :: source = .false.
        real(dp) :: hold = 0.25_dp, cell = 0.02_dp
        integer :: groups = 16
    end type

    !> A marker between two actions of the source, in the variables of follow.
    type :: marker_t
        real(dp) :: y(4), w, t, energy, kinetic, weight, v, f_ratio, log_n, log_t, temp, deviation(3), relax
        type(rng_t) :: g
        integer(int64) :: word
        integer :: bits
    end type

    !> Markers that run together: order(first:last) from their time t until finish, fluxes from start on.
    type :: together_t
        type(marker_t), allocatable :: marker(:)
        real(dp), allocatable :: sums(:, :, :, :)
        integer, allocatable :: order(:)
        integer :: last = 0
        real(dp) :: start = 0, finish = 0
    end type

    !> mean and standard error, (bin, drive): particle [1/(m^2 s)] and kinetic
    !> energy [W/m^2], drive 1 dn/dr, 2 dT/dr, 3 E_r, 4 all.
    !> local: D(bin, speed) [m^2/s] of markers with x = v/v_th in
    !> [speed - 1, speed] fastest/nmc_speed_bins, for one speed in the first.
    type :: nmc_flux_t
        real(dp), allocatable :: gamma(:, :), gamma_error(:, :), q(:, :), q_error(:, :), &
            d(:, :), d_error(:, :)
        !> markers that left the field (with a source they come back with df = 0), all steps,
        !> global: largest change of v^2 in a step against that from the conserved energy
        integer :: lost = 0
        integer(int64) :: steps = 0
        real(dp) :: energy_error = 0
    end type
contains

    !> Table of |B| between r_low and r_high on n(1) radii and n(2) x n(3) angles of a period.
    subroutine nmc_field(f, eq, a, r_low, r_high, n, status)
        type(nmc_field_t), intent(out) :: f
        type(boozer_file_t), intent(in) :: eq
        real(dp), intent(in) :: a, r_low, r_high
        integer, intent(in) :: n(3)
        integer, intent(out) :: status
        type(boozer_surface_t) :: surf
        type(cubic_spline_t) :: profile
        real(dp), allocatable :: c(:, :, :), b(:, :), r(:), theta(:), zeta(:), ct(:, :), st(:, :), &
            cz(:, :), sz(:, :), y(:, :), part(:, :), other(:, :)
        real(dp) :: value(8), slope(8), symbol
        integer :: j, k, ms, nm, nt, nz
        status = NMC_BAD_INPUT
        if (.not. (r_low > 0 .and. r_high > r_low .and. a > 0) .or. minval(n) < 8) return
        f%nfp = eq%d%nper; f%a = a; f%r_low = r_low; f%r_high = r_high; f%n = n
        nm = eq%d%nmode; nt = n(2); nz = n(3)
        r = [(r_low + (r_high - r_low)*(j - 1)/(n(1) - 1), j=1, n(1))]
        theta = [(2*pi*(j - 1)/nt, j=1, nt)]
        zeta = [(2*pi*(j - 1)/(nz*f%nfp), j=1, nz)]
        allocate (c(nt, nz, -1:n(1) + 2), y(n(1), 8), ct(nt, nm), st(nt, nm), &
            cz(nz, nm), sz(nz, nm), part(nt, nm), other(nt, nm))
        status = NMC_NO_FIELD
        do j = 1, n(1)
            call boozer_surface(eq, (r(j)/a)**2, surf, ms)
            if (ms /= BOOZER_OK) return
            if (j == 1) then
                do k = 1, nm
                    ct(:, k) = cos(surf%m(k)*theta); st(:, k) = sin(surf%m(k)*theta)
                    cz(:, k) = cos(surf%n(k)*f%nfp*zeta); sz(:, k) = sin(surf%n(k)*f%nfp*zeta)
                end do
            end if
            do k = 1, nm
                part(:, k) = surf%bmn(k)*ct(:, k) + surf%bma(k)*st(:, k)
                other(:, k) = surf%bmn(k)*st(:, k) - surf%bma(k)*ct(:, k)
            end do
            b = matmul(part, transpose(cz)) + matmul(other, transpose(sz))
            y(j, :) = [surf%iota, surf%g_cov, surf%i_cov, surf%g_cov_s, surf%i_cov_s, &
                size(b)/sum(1/b**2), 0.0_dp, minval(b)]
            ! V' = (2 pi)^2 |psi_s (G + iota I)| <1/B^2>_angles ds/dr
            y(j, 7) = (2*pi)**2*abs(surf%psi_prime*(surf%g_cov + surf%iota*surf%i_cov)) &
                /y(j, 6)*2*r(j)/a**2
            f%psi_s = surf%psi_prime
            ! a spline with the coefficients c cos(m theta) is s cos(m theta) at the nodes,
            ! s = (2 + cos(2 pi m/n))/3, so a harmonic over s is interpolated
            do k = 1, nm
                symbol = (2 + cos(2*pi*surf%m(k)/nt))*(2 + cos(2*pi*surf%n(k)/nz))/9
                part(:, k) = part(:, k)/symbol; other(:, k) = other(:, k)/symbol
            end do
            c(:, :, j) = matmul(part, transpose(cz)) + matmul(other, transpose(sz))
        end do
        ! in r two nodes beyond each end by cubic extrapolation, then the coefficients
        ! c - c''/6 that reproduce cubics
        do j = 0, -1, -1
            c(:, :, j) = 4*c(:, :, j + 1) - 6*c(:, :, j + 2) + 4*c(:, :, j + 3) - c(:, :, j + 4)
        end do
        do j = n(1) + 1, n(1) + 2
            c(:, :, j) = 4*c(:, :, j - 1) - 6*c(:, :, j - 2) + 4*c(:, :, j - 3) - c(:, :, j - 4)
        end do
        allocate (f%b(0:nt + 2, 0:nz + 2, 0:n(1) + 1))
        do j = 0, n(1) + 1
            b = (8*c(:, :, j) - c(:, :, j - 1) - c(:, :, j + 1))/6
            f%b(:, :, j) = b([nt, (k, k=1, nt), 1, 2], [nz, (k, k=1, nz), 1, 2])
        end do
        call cubic_spline_init(r, y, profile, k)
        if (k /= 0) return
        allocate (f%table(8, 0:fine))
        do j = 0, fine
            call cubic_spline_eval(profile, min(r_low + (r_high - r_low)*j/fine, r_high), value, slope)
            f%table(:, j) = value
        end do
        status = NMC_OK
    end subroutine nmc_field

    !> Profiles at the radii r [m], which enclose those of the field: density [m^-3] and
    !> temperature [eV] (radius, species) of all species, E_r [V/m]. Species a is followed.
    !> Without lnlambda the Coulomb logarithms of the plasma at each radius are taken, where species 1 are electrons.
    subroutine nmc_plasma(p, f, r, density, temperature, er, mass, z, a, status, lnlambda)
        type(nmc_plasma_t), intent(out) :: p
        type(nmc_field_t), intent(in) :: f
        real(dp), intent(in) :: r(:), density(:, :), temperature(:, :), er(:), mass(:), z(:)
        integer, intent(in) :: a
        integer, intent(out) :: status
        real(dp), intent(in), optional :: lnlambda
        type(cubic_spline_t) :: profile
        real(dp) :: value(2*size(z) + 1), slope(2*size(z) + 1), x, h, s, last, &
            logarithm(size(z), size(z))
        integer :: j, k, b, ns
        ns = size(z)
        status = NMC_BAD_INPUT
        if (any(density <= 0) .or. any(temperature <= 0) .or. a < 1 .or. a > ns) return
        if (r(1) > f%r_low .or. r(size(r)) < f%r_high) return
        p%mass = mass(a); p%z = z(a)
        if (.not. present(lnlambda)) then
            if (z(1) >= 0 .or. ns < 2) return
        end if
        call cubic_spline_init(r, reshape([log(density), log(temperature*qe), er], &
            [size(r), 2*ns + 1]), profile, k)
        if (k /= 0) return
        ! ln n, ln T, T, Phi, E_r, dln n/dr, dln T/dr
        allocate (p%table(7, 0:fine), p%share(0:nx, 0:nr))
        h = (f%r_high - f%r_low)/fine
        do j = 0, fine
            x = min(f%r_low + h*j, f%r_high)
            call cubic_spline_eval(profile, x, value, slope)
            p%table(:, j) = [value(a), value(ns + a), exp(value(ns + a)), 0.0_dp, &
                value(2*ns + 1), slope(a), slope(ns + a)]
            if (j > 0) then
                ! corrected trapezoidal rule, fourth order
                p%table(4, j) = p%table(4, j - 1) - h*(last + value(2*ns + 1))/2 &
                    + h**2*(slope(2*ns + 1) - s)/12
            end if
            last = value(2*ns + 1); s = slope(2*ns + 1)
        end do
        p%share = 0
        do j = 0, nr
            call cubic_spline_eval(profile, min(f%r_low + (f%r_high - f%r_low)*j/nr, f%r_high), &
                value, slope)
            if (present(lnlambda)) then
                logarithm = lnlambda
            else
                logarithm = ambipolar_logarithms([(collop_species_t(mass(b), z(b), exp(value(b)), &
                    exp(value(ns + b))), b=1, ns)])
            end if
            do b = 1, ns
                p%share(1:, j) = p%share(1:, j) + logarithm(a, b)*exp(value(b))*z(b)**2*collop_deflection( &
                    [(fastest*k/nx, k=1, nx)]*sqrt(exp(value(ns + a) - value(ns + b))*mass(b)/mass(a)))
            end do
        end do
        status = NMC_OK
    end subroutine nmc_plasma

    !> Deflection frequency nu_D [1/s] at the speed v [m/s], x thermal speeds, and radius r.
    pure real(dp) function deflection(p, f, v, x, r) result(nu)
        type(nmc_plasma_t), intent(in) :: p
        type(nmc_field_t), intent(in) :: f
        real(dp), intent(in) :: v, x, r
        real(dp) :: s, t
        integer :: i, j
        s = min(x*nx/fastest, nx - 1e-9_dp); i = int(s); s = s - i
        t = min(max((r - f%r_low)/(f%r_high - f%r_low)*nr, 0.0_dp), nr - 1e-9_dp); j = int(t); t = t - j
        nu = ((1 - s)*(1 - t)*p%share(i, j) + s*(1 - t)*p%share(i + 1, j) + (1 - s)*t*p%share(i, j + 1) &
            + s*t*p%share(i + 1, j + 1))*(p%z*qe**2)**2/(4*pi*eps0**2*p%mass**2*v**3)
    end function deflection

    !> Row of a table at the radius r, linear between its fine + 1 radii.
    pure subroutine look_up(n, table, f, r, y)
        integer, intent(in) :: n
        real(dp), intent(in) :: table(n, 0:fine)
        type(nmc_field_t), intent(in) :: f
        real(dp), intent(in) :: r
        real(dp), intent(out) :: y(n)
        real(dp) :: u
        integer :: i, k
        u = min(max((r - f%r_low)/(f%r_high - f%r_low)*fine, 0.0_dp), real(fine, dp))
        k = min(int(u), fine - 1); u = u - k
        do i = 1, n
            y(i) = (1 - u)*table(i, k) + u*table(i, k + 1)
        end do
    end subroutine look_up

    !> Fluxes at the surfaces place (local), or between the edges place (global) [m].
    subroutine nmc_run(f, p, control, place, flux, status)
        type(nmc_field_t), intent(in) :: f
        type(nmc_plasma_t), intent(in) :: p
        type(nmc_control_t), intent(in) :: control
        real(dp), intent(in) :: place(:)
        type(nmc_flux_t), intent(out) :: flux
        integer, intent(out) :: status
        real(dp), allocatable :: total(:, :, :), square(:, :, :), d(:, :, :), volume(:)
        type(nmc_control_t) :: run
        real(dp) :: scale, worst
        integer :: nb, k, next, lost
        integer(int64) :: steps
        status = NMC_BAD_INPUT
        run = control
        nb = size(place) - merge(1, 0, control%global)
        if (nb < 1 .or. control%markers < 2*nb .or. .not. (control%step > 0 .and. control%collision > 0 .and. control%c0 >= 0 &
            .and. control%c1 > 0 .and. control%width > 0)) return
        if (control%speed > 0 .and. (control%global .or. .not. control%nu > 0)) return
        if (minval(place) < f%r_low .or. maxval(place) > f%r_high) return
        if (control%global) then
            if (.not. any(abs(control%start) > 0)) run%start = [f%r_low, f%r_high]
            if (run%start(1) < f%r_low .or. run%start(2) > f%r_high .or. &
                run%start(2) <= run%start(1) .or. any(place(2:) <= place(:nb))) return
            if (control%source .and. (run%start(1) > f%r_low .or. run%start(2) < f%r_high)) return
        else if (control%width /= 1 .or. control%source) then
            return
        end if
        if (control%source .and. .not. (control%hold > 0 .and. control%cell > 0 .and. control%groups > 0)) return
        allocate (total(nb, 4, 2), square(nb, 4, 2), d(nb, nmc_speed_bins, 0:2), volume(nb), source=0.0_dp)
        next = 0; lost = 0; steps = 0; worst = 0
        if (control%source) then
            call run_together(f, p, run, place, nb, total, square, d, lost, steps, worst)
        else
            !$omp parallel reduction(+: total, square, d, lost, steps) reduction(max: worst)
            call follow(f, p, run, place, nb, next, total, square, d, lost, steps, worst)
            !$omp end parallel
        end if
        ! total: sums over the markers, square: of the squares per marker
        if (control%global) then
            volume = [(volume_between(f, place(k), place(k + 1)), k=1, nb)]
            scale = volume_between(f, run%start(1), run%start(2))
            total = total*scale; square = square*scale**2
        else
            volume = 1.0_dp/nb
        end if
        volume = volume*control%width**2
        flux%lost = lost; flux%steps = steps; flux%energy_error = worst
        allocate (flux%gamma(nb, 4), flux%gamma_error(nb, 4), flux%q(nb, 4), flux%q_error(nb, 4))
        total = total/control%markers
        square = sqrt(max(square/control%markers - total**2, 0.0_dp)/(control%markers - 1))
        do k = 1, 4
            flux%gamma(:, k) = total(:, k, 1)/volume; flux%gamma_error(:, k) = square(:, k, 1)/volume
            flux%q(:, k) = total(:, k, 2)/volume; flux%q_error(:, k) = square(:, k, 2)/volume
        end do
        if (.not. control%global) then
            flux%d = d(:, :, 1)/max(d(:, :, 0), 1.0_dp)
            flux%d_error = sqrt(max(d(:, :, 2)/max(d(:, :, 0), 1.0_dp) - flux%d**2, 0.0_dp) &
                /max(d(:, :, 0) - 1, 1.0_dp))
        end if
        status = NMC_OK
    end subroutine nmc_run

    !> Numerical errors of flux, the result of nmc_run with the same arguments: its change with steps
    !> twice as long and a source twice as coarse in time, radius and energy, and with half the
    !> time before and while fluxes are taken. The errors of the changes are statistical and hold the noise of both runs.
    subroutine nmc_changes(f, p, control, place, flux, steps, times, status)
        type(nmc_field_t), intent(in) :: f
        type(nmc_plasma_t), intent(in) :: p
        type(nmc_control_t), intent(in) :: control
        real(dp), intent(in) :: place(:)
        type(nmc_flux_t), intent(in) :: flux
        type(nmc_flux_t), intent(out) :: steps, times
        integer, intent(out) :: status
        type(nmc_control_t) :: other
        other = control
        other%step = 2*control%step; other%collision = 2*control%collision
        other%hold = 2*control%hold; other%cell = 2*control%cell; other%groups = max(1, control%groups/2)
        call nmc_run(f, p, other, place, steps, status)
        if (status /= NMC_OK) return
        call change(steps)
        other = control
        other%c0 = control%c0/2; other%c1 = control%c1/2
        call nmc_run(f, p, other, place, times, status)
        if (status == NMC_OK) call change(times)
    contains
        subroutine change(run)
            type(nmc_flux_t), intent(inout) :: run
            run%gamma = run%gamma - flux%gamma
            run%gamma_error = sqrt(run%gamma_error**2 + flux%gamma_error**2)
            run%q = run%q - flux%q
            run%q_error = sqrt(run%q_error**2 + flux%q_error**2)
            if (.not. allocated(flux%d)) return
            run%d = run%d - flux%d
            run%d_error = sqrt(run%d_error**2 + flux%d_error**2)
        end subroutine change
    end subroutine nmc_changes

    pure real(dp) function volume_between(f, r1, r2) result(v)
        type(nmc_field_t), intent(in) :: f
        real(dp), intent(in) :: r1, r2
        integer, parameter :: n = 200
        real(dp) :: y(8)
        integer :: k
        v = 0
        do k = 0, n
            call look_up(8, f%table, f, r1 + (r2 - r1)*k/n, y)
            v = v + y(7)*merge(1, 2*(1 + mod(k, 2)), k == 0 .or. k == n)
        end do
        v = v*(r2 - r1)/(3*n)
    end function volume_between

    !> Groups of markers of similar total energy, one after the other, with the source between
    !> stretches of hold relaxation times.
    subroutine run_together(f, p, control, place, nb, total, square, d, lost, steps, worst)
        type(nmc_field_t), intent(in) :: f
        type(nmc_plasma_t), intent(in) :: p
        type(nmc_control_t), intent(in) :: control
        real(dp), intent(in) :: place(:)
        integer, intent(in) :: nb
        real(dp), intent(inout) :: total(:, :, :), square(:, :, :), d(:, :, 0:), worst
        integer, intent(inout) :: lost
        integer(int64), intent(inout) :: steps
        type(together_t) :: kept
        type(rng_t) :: g
        real(dp), allocatable :: relax(:)
        real(dp) :: own(nb, 4, 2), time, shift
        integer :: group, first, next, j, n, stretches
        n = control%markers
        allocate (kept%marker(n))
        allocate (kept%sums(nb, 3, 2, n), source=0.0_dp)
        next = 0
        !$omp parallel reduction(+: total, square, d, lost, steps) reduction(max: worst)
        call follow(f, p, control, place, nb, next, total, square, d, lost, steps, worst, kept)
        !$omp end parallel
        kept%order = ascending(kept%marker%energy)
        call marker_rng(control%seed, n + 1, g)
        stretches = max(1, nint((control%c0 + control%c1)/control%hold))
        do group = 1, min(control%groups, n)
            first = 1 + int((group - 1)*int(n, int64)/min(control%groups, n))
            kept%last = int(group*int(n, int64)/min(control%groups, n))
            ! one clock per group: the median of the relaxation times at the starts
            relax = kept%marker(kept%order(first:kept%last))%relax
            relax = relax(ascending(relax))
            time = relax((size(relax) + 1)/2)
            kept%start = control%c0*time
            do j = 1, stretches
                kept%finish = (control%c0 + control%c1)*time*j/stretches
                next = first - 1
                !$omp parallel reduction(+: total, square, d, lost, steps) reduction(max: worst)
                call follow(f, p, control, place, nb, next, total, square, d, lost, steps, worst, kept)
                !$omp end parallel
                ! cells at a random place each time, so that no steps of df stay at their edges
                call rng_uniform(g, shift)
                call keep_profiles(kept%marker, kept%order(first:kept%last), f%r_low - shift*control%cell, &
                    control%cell, 2 + int((f%r_high - f%r_low)/control%cell))
            end do
            do j = first, kept%last
                associate (m => kept%order(j))
                    own(:, :3, :) = kept%sums(:, :, :, m)*kept%marker(m)%weight/(control%c1*time)
                end associate
                own(:, 4, :) = sum(own(:, :3, :), 2)
                total = total + own
                square = square + own**2
            end do
        end do
    end subroutine run_together

    !> Takes from df of each marker the mean of df/f_M of its cell, per drive. Its own part of the
    !> mean damps df by 1/(markers in the cell) per action. Without this part few markers in a cell
    !> would amplify each other.
    pure subroutine keep_profiles(marker, those, r_first, cell, n)
        type(marker_t), intent(inout) :: marker(:)
        integer, intent(in) :: those(:), n
        real(dp), intent(in) :: r_first, cell
        real(dp) :: df(3, n), maxwellian(n)
        integer :: i, c
        df = 0; maxwellian = 0
        do i = 1, size(those)
            associate (q => marker(those(i)))
                c = min(n, 1 + int((q%y(1) - r_first)/cell))
                df(:, c) = df(:, c) + q%weight*q%deviation
                maxwellian(c) = maxwellian(c) + q%weight*q%f_ratio
            end associate
        end do
        do i = 1, size(those)
            associate (q => marker(those(i)))
                c = min(n, 1 + int((q%y(1) - r_first)/cell))
                if (maxwellian(c) > 0) q%deviation = q%deviation - df(:, c)/maxwellian(c)*q%f_ratio
            end associate
        end do
    end subroutine keep_profiles

    !> Places of the values of x in ascending order (merge sort).
    pure function ascending(x) result(order)
        real(dp), intent(in) :: x(:)
        integer :: order(size(x)), old(size(x)), n, width, low, middle, high, i, j, k
        logical :: left
        n = size(x)
        order = [(i, i=1, n)]
        width = 1
        do while (width < n)
            old = order
            do low = 1, n, 2*width
                middle = min(low + width, n + 1); high = min(low + 2*width, n + 1)
                i = low; j = middle
                do k = low, high - 1
                    left = j >= high
                    if (.not. left .and. i < middle) left = x(old(i)) <= x(old(j))
                    if (left) then
                        order(k) = old(i); i = i + 1
                    else
                        order(k) = old(j); j = j + 1
                    end if
                end do
            end do
            width = 2*width
        end do
    end function ascending

    !> The markers of one thread. next is the last marker taken by any thread. With kept the markers of
    !> a group go on until its finish and are stored again. The first call, without a group, only starts them.
    subroutine follow(f, p, control, place, nb, next, total, square, d, lost, steps, &
            worst, kept)
        type(nmc_field_t), intent(in) :: f
        type(nmc_plasma_t), intent(in) :: p
        type(nmc_control_t), intent(in) :: control
        real(dp), intent(in) :: place(:)
        integer, intent(in) :: nb
        integer, intent(inout) :: next, lost
        real(dp), intent(inout) :: total(:, :, :), square(:, :, :), d(:, :, 0:)
        integer(int64), intent(inout) :: steps
        real(dp), intent(inout) :: worst
        type(together_t), intent(inout), optional :: kept
        !> y = (r, theta, zeta, xi or u); k the four slopes of a step
        real(dp) :: y(4, lanes), stage(4, lanes), k(4, lanes, 4), b(lanes), db(3, lanes)
        real(dp), dimension(lanes) :: w, h, t, start, finish, energy, kinetic, weight, v, moved, &
            dt, f_ratio, log_n, log_t, temp, product, relax
        real(dp) :: deviation(3, lanes), sums(nb, 3, 2, lanes), km, xi, nu, kick, tp(7), mean, dw(3), &
            dr, new_ratio, k_new, middle, flux_part(3), part
        type(rng_t) :: g(lanes)
        integer(int64) :: word(lanes)
        integer, dimension(lanes) :: bits, marker, surface, speed_bin
        integer :: active, i, j, m
        logical :: gone, go_on
        km = control%width*p%mass/(p%z*qe)
        active = 0
        go_on = .false.
        if (present(kept)) then
            go_on = kept%last > 0
            if (.not. go_on) then
                do while (fresh(1))
                    call store(1)
                end do
                return
            end if
        end if
        do i = 1, lanes
            if (.not. fresh(i)) exit
            active = i
        end do
        do while (active > 0)
            call field(f, y(:, :active), b(:active), db(:, :active))
            do i = 1, active
                ! the pitch is scattered at the start of a step, at the speed that H fixes
                xi = y(4, i)
                if (control%global) then
                    xi = y(4, i)*b(i)/(km*v(i))
                    if (t(i) > 0) worst = max(worst, abs(xi**2 + 2*w(i)*b(i)/(km*v(i)**2) - 1))
                    xi = min(max(xi, -1.0_dp), 1.0_dp)
                end if
                if (control%speed > 0) then
                    nu = control%nu
                else
                    nu = deflection(p, f, v(i), v(i)*sqrt(p%mass/(2*temp(i))), y(1, i))
                end if
                dt(i) = min(h(i)/v(i), control%collision/nu)
                kick = nu*dt(i)
                if (bits(i) == 0) then
                    call rng_next_u64(g(i), word(i)); bits(i) = 64
                end if
                bits(i) = bits(i) - 1
                xi = xi*(1 - kick) + sign(sqrt((1 - xi**2)*kick), merge(1.0_dp, -1.0_dp, btest(word(i), bits(i))))
                xi = min(max(xi, -1.0_dp), 1.0_dp)
                y(4, i) = xi
                if (control%global) then
                    y(4, i) = km*v(i)*xi/b(i)
                    w(i) = km*v(i)**2*(1 - xi**2)/(2*b(i))
                end if
            end do
            call slopes(y(:, :active), b(:active), db(:, :active), k(:, :active, 1))
            do j = 2, 4
                part = merge(0.5_dp, 1.0_dp, j < 4)
                do i = 1, active
                    do m = 1, 4
                        stage(m, i) = y(m, i) + part*dt(i)*k(m, i, j - 1)
                    end do
                end do
                call field(f, stage(:, :active), b(:active), db(:, :active))
                call slopes(stage(:, :active), b(:active), db(:, :active), k(:, :active, j))
            end do
            steps = steps + active
            i = 1
            do while (i <= active)
                do m = 1, 4
                    k(m, i, 1) = dt(i)*(k(m, i, 1) + 2*k(m, i, 2) + 2*k(m, i, 3) + k(m, i, 4))/6
                end do
                dr = k(1, i, 1)
                t(i) = t(i) + dt(i)
                gone = .false.
                if (control%global) then
                    middle = y(1, i) + dr/2
                    y(:, i) = y(:, i) + k(:, i, 1)
                    gone = y(1, i) <= f%r_low .or. y(1, i) >= f%r_high
                    call look_up(7, p%table, f, y(1, i), tp)
                    k_new = energy(i) - p%z*qe*tp(4)/control%width
                    gone = gone .or. .not. k_new > 0
                    if (.not. gone) then
                        new_ratio = exp(tp(1) - log_n(i) - 1.5_dp*(tp(2) - log_t(i)) &
                            + kinetic(i)/temp(i) - k_new/tp(3))*f_ratio(i)
                        mean = (f_ratio(i) + new_ratio)/2
                        dw = mean*[tp(1) - log_n(i), ((kinetic(i)/temp(i) + k_new/tp(3))/2 - 1.5_dp) &
                            *(tp(2) - log_t(i)), -control%width*(k_new - kinetic(i))*2/(temp(i) + tp(3))]
                        flux_part = -(deviation(:, i) + dw/2)*dr
                        if (t(i) > start(i)) then
                            m = count(place <= middle)
                            if (m >= 1 .and. m <= nb) then
                                sums(m, :, 1, i) = sums(m, :, 1, i) + flux_part
                                sums(m, :, 2, i) = sums(m, :, 2, i) + flux_part*(kinetic(i) + k_new)/2
                            end if
                        end if
                        deviation(:, i) = deviation(:, i) + dw
                        f_ratio(i) = new_ratio; kinetic(i) = k_new
                        log_n(i) = tp(1); log_t(i) = tp(2); temp(i) = tp(3)
                        v(i) = sqrt(2*k_new/p%mass)
                    end if
                else
                    do m = 2, 4
                        y(m, i) = y(m, i) + k(m, i, 1)
                    end do
                    if (t(i) > start(i)) product(i) = product(i) + (moved(i) + dr/2)*dr
                    moved(i) = moved(i) + dr
                end if
                if (gone) lost = lost + 1
                if (gone .and. go_on) then
                    ! back from the edge with f_M, at the angles where a stellarator-symmetric field has
                    ! the same |B| and the opposite radial drift, which keeps the density of markers
                    y(:, i) = y(:, i) - k(:, i, 1)
                    y(2:3, i) = -y(2:3, i)
                    deviation(:, i) = 0
                    gone = .false.
                end if
                if (gone .or. t(i) >= finish(i)) then
                    call done(i)
                    if (.not. fresh(i)) then
                        call copy(active, i)
                        active = active - 1
                        cycle
                    end if
                end if
                i = i + 1
            end do
        end do
    contains
        subroutine slopes(y, b, db, rate)
            real(dp), intent(in) :: y(:, :), b(:), db(:, :)
            real(dp), intent(out) :: rate(:, :)
            real(dp) :: e(8), pr(7), s, r, sg, along, electric, xi, phi
            integer :: i
            do i = 1, size(b)
                call look_up(8, f%table, f, y(1, i), e)
                if (control%global) then
                    call look_up(7, p%table, f, y(1, i), pr)
                    r = y(1, i)/f%a
                    ! Phi enters H as w B + u^2 B^2/(2 km) + Phi, so with the radial derivative of B
                    call boozer_drift(r, y(4, i), w(i), km, b(i), f%a*(db(1, i) - pr(5) &
                        /(y(4, i)**2*b(i)/km + w(i))), db(2, i)/r, db(3, i), 0.0_dp, 0.0_dp, 0.0_dp, &
                        e(1), e(2), e(3), e(4), e(5), f%psi_s, rate(1, i), rate(2, i), rate(3, i), rate(4, i))
                    rate(1, i) = f%a*rate(1, i)
                    rate(2, i) = rate(2, i)/r
                else
                    call look_up(7, p%table, f, y(1, i), pr)
                    xi = y(4, i)
                    s = 2*f%psi_s*y(1, i)/f%a**2 ! dpsi/dr
                    sg = e(2) + e(1)*e(3)
                    phi = -pr(5)/s
                    if (control%speed > 0) phi = control%phi_prime
                    along = v(i)*b(i)/sg
                    electric = phi/sg*b(i)**2/e(6)
                    rate(1, i) = km*v(i)**2*(1 + xi**2)/(2*b(i)*sg)*(e(3)*db(3, i) - e(2)*db(2, i))/s
                    rate(2, i) = xi*along*e(1) + electric*e(2)
                    rate(3, i) = xi*along - electric*e(3)
                    rate(4, i) = -(1 - xi**2)/2*along*(e(1)*db(2, i) + db(3, i))/b(i)
                end if
            end do
        end subroutine slopes

        !> Next marker in lane i, false if there is none.
        logical function fresh(i)
            integer, intent(in) :: i
            real(dp) :: u(3), e(8), pr(7), x, largest, cold
            integer :: m
            logical :: hot
            !$omp atomic capture
            next = next + 1
            m = next
            !$omp end atomic
            if (go_on) then
                fresh = m <= kept%last
                if (fresh) call load(i, kept%order(m))
                return
            end if
            fresh = m <= control%markers
            if (.not. fresh) return
            marker(i) = m
            call marker_rng(control%seed, m, g(i))
            if (control%global) then
                largest = max(maxval(f%table(7, :)), tiny(1.0_dp))
                do
                    call rng_uniform(g(i), u(1)); call rng_uniform(g(i), u(2))
                    y(1, i) = control%start(1) + u(1)*(control%start(2) - control%start(1))
                    call look_up(8, f%table, f, y(1, i), e)
                    if (u(2)*largest <= e(7)) exit
                end do
            else
                surface(i) = 1 + mod(m - 1, nb)
                y(1, i) = place(surface(i))
                call look_up(8, f%table, f, y(1, i), e)
            end if
            do
                call rng_uniform(g(i), u(1)); call rng_uniform(g(i), u(2)); call rng_uniform(g(i), u(3))
                y(2, i) = 2*pi*u(1); y(3, i) = 2*pi*u(2)
                call field(f, y(:, i:i), b(i:i), db(:, i:i))
                if (u(3)*b(i)**2 <= (0.98_dp*e(8))**2) exit
            end do
            call look_up(7, p%table, f, y(1, i), pr)
            log_n(i) = pr(1); log_t(i) = pr(2); temp(i) = pr(3)
            if (control%speed > 0) then
                v(i) = control%speed
                kinetic(i) = p%mass*v(i)**2/2
                weight(i) = 0
                speed_bin(i) = 1
            else
                ! K/T from the Maxwellian or from a gamma distribution of shape 3, where most
                ! of the 1/nu fluxes come from, with the weight to the Maxwellian. Half of the markers of a
                ! global run take the highest T of the field: f_M(r, K) of a marker that comes from a colder
                ! place is otherwise many times its density, and a few markers hold the flux of a hot bin
                cold = 1
                if (control%global) then
                    call rng_uniform(g(i), u(1))
                    cold = temp(i)/maxval(p%table(3, :))
                end if
                hot = control%global .and. u(1) < 0.5_dp
                do
                    call rng_uniform(g(i), u(1)); call rng_uniform(g(i), u(2)); call rng_uniform(g(i), u(3))
                    x = -log(1 - u(1)) - log(1 - u(2))*cos(2*pi*u(3))**2
                    call rng_uniform(g(i), largest)
                    if (largest < 0.5_dp) x = -log((1 - u(1))*(1 - u(2))*(1 - u(3)))
                    if (x < fastest**2 .and. x > 0) exit
                end do
                if (hot) x = x/cold
                kinetic(i) = x*temp(i)
                v(i) = sqrt(2*kinetic(i)/p%mass)
                weight(i) = exp(pr(1))*4/(1 + sqrt(pi)/4*x**1.5_dp &
                    + cold**1.5_dp*exp(x*(1 - cold))*(1 + sqrt(pi)/4*(cold*x)**1.5_dp))
                speed_bin(i) = min(1 + int(sqrt(x)*nmc_speed_bins/fastest), nmc_speed_bins)
            end if
            energy(i) = kinetic(i) + p%z*qe*pr(4)/control%width
            call rng_uniform(g(i), u(1))
            y(4, i) = 2*u(1) - 1
            if (control%global) then
                y(4, i) = km*v(i)*y(4, i)/b(i)
            end if
            if (control%speed > 0) then
                nu = control%nu
            else
                nu = deflection(p, f, v(i), v(i)*sqrt(p%mass/(2*temp(i))), y(1, i))
            end if
            h(i) = control%step
            call look_up(8, f%table, f, y(1, i), e)
            x = v(i)*e(1)*b(i)/(e(2) + e(1)*e(3))/nu
            x = min(1 + 3/x**2, control%longest)/nu
            relax(i) = x
            t(i) = 0; start(i) = control%c0*x; finish(i) = (control%c0 + control%c1)*x
            moved(i) = 0; product(i) = 0; f_ratio(i) = 1; bits(i) = 0
            deviation(:, i) = 0; sums(:, :, :, i) = 0
        end function fresh

        subroutine load(i, m)
            integer, intent(in) :: i, m
            marker(i) = m
            associate (q => kept%marker(m))
                y(:, i) = q%y; w(i) = q%w; t(i) = q%t; energy(i) = q%energy; kinetic(i) = q%kinetic
                weight(i) = q%weight; v(i) = q%v; f_ratio(i) = q%f_ratio; log_n(i) = q%log_n; log_t(i) = q%log_t
                temp(i) = q%temp; deviation(:, i) = q%deviation; relax(i) = q%relax
                g(i) = q%g; word(i) = q%word; bits(i) = q%bits
            end associate
            h(i) = control%step; start(i) = kept%start; finish(i) = kept%finish
            sums(:, :, :, i) = 0
        end subroutine load

        subroutine store(i)
            integer, intent(in) :: i
            kept%marker(marker(i)) = marker_t(y(:, i), w(i), t(i), energy(i), kinetic(i), weight(i), v(i), &
                f_ratio(i), log_n(i), log_t(i), temp(i), deviation(:, i), relax(i), g(i), word(i), bits(i))
            kept%sums(:, :, :, marker(i)) = kept%sums(:, :, :, marker(i)) + sums(:, :, :, i)
        end subroutine store

        subroutine done(i)
            integer, intent(in) :: i
            real(dp) :: coefficient, x, pr(7), own(nb, 4, 2)
            if (go_on) then
                call store(i)
                return
            end if
            own = 0
            if (control%global) then
                own(:, :3, :) = sums(:, :, :, i)*weight(i)/(finish(i) - start(i))
            else
                coefficient = product(i)/(t(i) - start(i))
                m = surface(i)
                associate (c => d(m, speed_bin(i), :))
                    c = c + [1.0_dp, coefficient, coefficient**2]
                end associate
                call look_up(7, p%table, f, y(1, i), pr)
                x = kinetic(i)/pr(3)
                own(m, :3, 1) = -weight(i)*coefficient*[pr(6), (x - 1.5_dp)*pr(7), -p%z*qe*pr(5)/pr(3)]
                own(m, :3, 2) = own(m, :3, 1)*kinetic(i)
            end if
            own(:, 4, :) = sum(own(:, :3, :), 2)
            total = total + own
            square = square + own**2
        end subroutine done

        subroutine copy(from, to)
            integer, intent(in) :: from, to
            if (from == to) return
            y(:, to) = y(:, from); w(to) = w(from); h(to) = h(from); t(to) = t(from)
            start(to) = start(from); finish(to) = finish(from); energy(to) = energy(from)
            kinetic(to) = kinetic(from); weight(to) = weight(from); v(to) = v(from)
            moved(to) = moved(from); product(to) = product(from); f_ratio(to) = f_ratio(from)
            log_n(to) = log_n(from); log_t(to) = log_t(from); temp(to) = temp(from)
            deviation(:, to) = deviation(:, from); sums(:, :, :, to) = sums(:, :, :, from)
            g(to) = g(from); word(to) = word(from); bits(to) = bits(from); marker(to) = marker(from)
            surface(to) = surface(from); speed_bin(to) = speed_bin(from); relax(to) = relax(from)
            k(:, to, :) = k(:, from, :); dt(to) = dt(from)
        end subroutine copy
    end subroutine follow

    !> |B| and its derivatives in r, theta and zeta at the places y(:3, :).
    pure subroutine field(f, y, b, db)
        type(nmc_field_t), intent(in) :: f
        real(dp), intent(in) :: y(:, :)
        real(dp), intent(out) :: b(:), db(:, :)
        real(dp) :: u, t(0:3), t_d(0:3), z(0:3), z_d(0:3), r(0:3), r_d(0:3), rate(3), &
            c1, c2, c3, c4, line, slope, v, v_t, v_z, total, d1, d2, d3
        integer :: i, j, k, it, iz, ir
        rate(1) = (f%n(1) - 1)/(f%r_high - f%r_low)
        rate(2) = f%n(2)/(2*pi); rate(3) = f%n(3)*f%nfp/(2*pi)
        do i = 1, size(b)
            u = min(max((y(1, i) - f%r_low)*rate(1), 0.0_dp), f%n(1) - 1.0_dp)
            ir = min(int(u), f%n(1) - 2); call basis(u - ir, r, r_d)
            u = y(2, i)*rate(2); u = u - f%n(2)*floor(u/f%n(2)); it = min(int(u), f%n(2) - 1)
            call basis(u - it, t, t_d)
            u = y(3, i)*rate(3); u = u - f%n(3)*floor(u/f%n(3)); iz = min(int(u), f%n(3) - 1)
            call basis(u - iz, z, z_d)
            total = 0; d1 = 0; d2 = 0; d3 = 0
            do k = 0, 3
                v = 0; v_t = 0; v_z = 0
                do j = 0, 3
                    c1 = f%b(it, iz + j, ir + k); c2 = f%b(it + 1, iz + j, ir + k)
                    c3 = f%b(it + 2, iz + j, ir + k); c4 = f%b(it + 3, iz + j, ir + k)
                    line = c1*t(0) + c2*t(1) + c3*t(2) + c4*t(3)
                    slope = c1*t_d(0) + c2*t_d(1) + c3*t_d(2) + c4*t_d(3)
                    v = v + z(j)*line; v_t = v_t + z(j)*slope; v_z = v_z + z_d(j)*line
                end do
                total = total + r(k)*v
                d1 = d1 + r_d(k)*v; d2 = d2 + r(k)*v_t; d3 = d3 + r(k)*v_z
            end do
            b(i) = total
            db(1, i) = d1*rate(1); db(2, i) = d2*rate(2); db(3, i) = d3*rate(3)
        end do
    end subroutine field

    !> The four uniform cubic B-splines at t in [0, 1] of an interval and their slopes.
    pure subroutine basis(t, v, d)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: v(0:3), d(0:3)
        real(dp) :: o
        o = 1 - t
        v(0) = o**3/6; v(1) = (4 - 3*t**2*(1 + o))/6; v(2) = (4 - 3*o**2*(1 + t))/6; v(3) = t**3/6
        d(0) = -o**2/2; d(1) = t*(3*t - 4)/2; d(2) = o*(4 - 3*o)/2; d(3) = t**2/2
    end subroutine basis
end module milca_neoclassical_mc
