!> Monte Carlo thermal test ions in the B1 torus with a poloidal limiter and a
!> wall (docs/edge-wall-loads.md).
!>
!> Guiding centres move in the circular torus field of constant safety factor
!> (milca_edge_torus_orbit_leaves: drifts, mirror force and, with the B1
!> background, the electric field of its potential), one RK4 step at a time,
!> and receive after each step the collision kicks of edge_wall_mc in the
!> frame of the local background flow. The background is either the W05
!> profiles n(r), T(r) at rest or the B1 two-point background, interpolated
!> by a tensor B-spline in (r, theta, phi). The source is S0 n_u(r)/n_sep per
!> volume in r_lcfs < r < r_wall. A marker ends on the limiter faces phi = 0
!> (moving to -phi) or phi = 2 pi, on the wall r = r_wall, on the core
!> boundary r = r_core <= r_lcfs, or stays confined until t_max; field lines
!> inside r_lcfs are closed. Energies at a boundary are kinetic plus
!> Z e Phi, Phi the potential against the grounded wall, so they include the
!> sheath drop at the limiter. The step is dt_factor times the shorter of the
!> collision time of edge_wall_mc and the transit time qs r0/v, so the scheme
!> is first order in dt_factor; crossings are interpolated linearly within
!> the step.
module milca_edge_wall_torus
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_edge_background, only: b1_t, b1_state_t, b1_tube_t, b1_tube, b1_setup, b1_chart_point, B1_OK, &
        B1_TORUS
    use milca_edge_test_collisions, only: landau_rates, landau_kick, landau_step
    use milca_edge_wall_mc, only: wall_mc_marker_rng
    use milca_edge_torus_orbit_leaves, only: torus_gc, torus_gc_e
    implicit none
    private
    public :: wall_torus_t, wall_torus_result_t, wall_torus_background_t, wall_torus_run, &
        wall_torus_flux, wall_torus_profile, wall_torus_b1_build, wall_torus_b1_eval, &
        wall_torus_collide, wall_torus_collision_time, wall_logarithm, wall_b1_logarithm

    integer, parameter, public :: TORUS_OK = 0, TORUS_BAD_INPUT = 1
    !> Surfaces of a tally bin; confined and born bins are radial shells, the
    !> two Larmor bins count limiter hits within one Larmor radius of the
    !> limiter edge r = r_lcfs, per face.
    integer, parameter, public :: TORUS_LIMITER_MINUS = 1, TORUS_LIMITER_PLUS = 2, &
        TORUS_WALL = 3, TORUS_CORE = 4, TORUS_CONFINED = 5, TORUS_BORN = 6, TORUS_LARMOR = 7
    real(dp), parameter :: pi = 4*atan(1.0_dp), qe = 1.602176634e-19_dp
    integer, parameter :: ngrid = 4000
    integer(int64), parameter :: max_steps = 100000000_int64

    !> Case in SI units; t_sep in J, source S0 in m^-3 s^-1. r_core < 0
    !> puts the core boundary at r_lcfs. coulomb_log = 0 takes that of the plasma at the place of the ion.
    type :: wall_torus_t
        real(dp) :: r0 = 1, qs = 3, b0 = 1, r_lcfs = 0.25_dp, r_wall = 0.3_dp, r_core = -1
        real(dp) :: mass = 3.3435837768e-27_dp, charge_number = 1
        real(dp) :: n_sep = 1e19_dp, t_sep = 20*qe, lambda_n = 0.02_dp, lambda_t = 0.03_dp
        real(dp) :: coulomb_log = 0, source = 1e22_dp, t_max = huge(1.0_dp)
        integer :: radial_bins = 10, poloidal_bins = 12
    end type

    !> B1 background: potential [V], density [m^-3], temperature [J] and flow
    !> along b [m/s] on (r, theta, phi), r_core <= r <= r_wall.
    type :: wall_torus_background_t
        logical :: on = .false.
        type(b1_t) :: b1
        type(tensor_bspline_t) :: spline
    end type

    !> Bins of all surfaces: coordinate range (m for radial, rad for
    !> poloidal bins), area (m^2) or shell volume (m^3) and the sums of
    !> count, energy [J], energy^2, time [s] and time^2 over markers; born
    !> bins carry the birth energy and no time.
    type :: wall_torus_result_t
        integer :: markers = 0, stuck = 0
        real(dp) :: source_rate = 0
        integer, allocatable :: surface(:)
        real(dp), allocatable :: lo(:), hi(:), measure(:), s(:, :)
    end type

    type :: birth_t
        real(dp) :: rr(0:ngrid), cdf(0:ngrid)
    end type
contains

    !> Coulomb logarithm of ions with each other: the given one, or with given = 0 that of their plasma
    pure real(dp) function wall_logarithm(ions, given) result(value)
        type(collop_species_t), intent(in) :: ions
        real(dp), intent(in) :: given
        value = given
        ! Without ions there are no collisions, whatever the logarithm
        if (.not. given > 0 .and. ions%n > 0) call coulomb_ion(ions%n, ions%t/qe, ions%z, value)
    end function wall_logarithm

    !> Coulomb logarithm of the electrons at the upstream end of the tube at the last closed surface with
    !> the half length l: its temperature follows from the heat conduction, which needs the logarithm
    subroutine wall_b1_logarithm(b, l, value, status)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: l
        real(dp), intent(out) :: value
        integer, intent(out) :: status
        type(b1_t) :: now
        type(b1_tube_t) :: tube
        real(dp) :: last
        integer :: i
        now = b; value = 15
        ! T_u grows as the logarithm to 2/7, so every step divides the error by more than 30
        do i = 1, 20
            last = value; now%lnlambda = value
            call b1_setup(now, status)
            if (status == B1_OK) call b1_tube(now, 0.0_dp, l, tube, status)
            if (status /= B1_OK) return
            call coulomb_electron(tube%n_u, tube%t_u/qe, value)
            if (abs(value - last) < 1.0e-12_dp*value) exit
        end do
    end subroutine wall_b1_logarithm

    !> n(r)/n_sep or T(r)/T_sep: flat inside r_lcfs, exponential outside.
    pure real(dp) function wall_torus_profile(c, r, decay)
        type(wall_torus_t), intent(in) :: c
        real(dp), intent(in) :: r, decay
        wall_torus_profile = exp(-max(r - c%r_lcfs, 0.0_dp)/decay)
    end function wall_torus_profile

    pure real(dp) function core_radius(c)
        type(wall_torus_t), intent(in) :: c
        core_radius = merge(c%r_core, c%r_lcfs, c%r_core > 0)
    end function core_radius

    !> Tabulate the B1 torus background of b (geometry, field and upstream
    !> parameters; r0, qs, b0, rho_lcfs and r_wall are taken from c) on nr x
    !> nth x nph nodes and fit a cubic tensor B-spline, periodic in theta.
    subroutine wall_torus_b1_build(c, b, nr, nth, nph, bg, status)
        type(wall_torus_t), intent(in) :: c
        type(b1_t), intent(in) :: b
        integer, intent(in) :: nr, nth, nph
        type(wall_torus_background_t), intent(out) :: bg
        integer, intent(out) :: status
        real(dp), allocatable :: xr(:), xt(:), xp(:), y(:, :, :, :)
        type(b1_state_t) :: st
        type(fortnum_status_t) :: fs
        integer :: i, j, k, st1, bad
        status = TORUS_BAD_INPUT
        if (nr < 4 .or. nth < 4 .or. nph < 4) return
        bg%b1 = b
        bg%b1%geometry = B1_TORUS
        bg%b1%r0 = c%r0
        bg%b1%qs = c%qs
        bg%b1%b0 = c%b0
        bg%b1%rho_lcfs = c%r_lcfs
        bg%b1%r_wall = c%r_wall
        call b1_setup(bg%b1, st1)
        if (st1 /= B1_OK) return
        xr = [(core_radius(c) + (c%r_wall - core_radius(c))*i/real(nr - 1, dp), i=0, nr - 1)]
        xt = [(2*pi*j/real(nth, dp), j=0, nth - 1)]
        xp = [(2*pi*k/real(nph - 1, dp), k=0, nph - 1)]
        allocate (y(4, nr, nth, nph))
        bad = 0
        !$omp parallel do collapse(2) private(i, st, st1) reduction(+:bad)
        do k = 1, nph
            do j = 1, nth
                do i = 1, nr
                    call b1_chart_point(bg%b1, [xr(i), xt(j), xp(k)], st, st1)
                    if (st1 /= B1_OK) bad = bad + 1
                    y(:, i, j, k) = [st%phi, st%n, st%t, st%u_par]
                end do
            end do
        end do
        !$omp end parallel do
        if (bad > 0) return
        call tensor_bspline_init(bg%spline, xr, xt, xp, y, 3, [.false., .true., .false.], &
            [0.0_dp, 2*pi, 0.0_dp], fs)
        if (fs%code /= FORTNUM_OK) return
        bg%on = .true.
        status = TORUS_OK
    end subroutine wall_torus_b1_build

    !> Background [Phi, n, T, u_par] at (r, theta, phi) and its gradient
    !> d/d(r, theta, phi).
    subroutine wall_torus_b1_eval(bg, r, th, ph, f, df)
        type(wall_torus_background_t), intent(in) :: bg
        real(dp), intent(in) :: r, th, ph
        real(dp), intent(out) :: f(4)
        real(dp), intent(out), optional :: df(3, 4)
        real(dp) :: x(3, 1), f1(4, 1), d1(3, 4, 1)
        type(fortnum_status_t) :: fs
        x(:, 1) = [r, modulo(th, 2*pi), min(max(ph, 0.0_dp), 2*pi)]
        if (present(df)) then
            call tensor_bspline_eval_grad(bg%spline, x, f1, d1, fs)
            df = d1(:, :, 1)
        else
            call tensor_bspline_eval(bg%spline, x, f1, fs)
        end if
        f = f1(:, 1)
    end subroutine wall_torus_b1_eval

    subroutine wall_torus_run(c, markers, dt_factor, seed, res, status, background)
        type(wall_torus_t), intent(in) :: c
        integer, intent(in) :: markers
        real(dp), intent(in) :: dt_factor
        integer(int64), intent(in) :: seed
        type(wall_torus_result_t), intent(out) :: res
        integer, intent(out) :: status
        type(wall_torus_background_t), intent(in), optional :: background
        type(wall_torus_background_t) :: bg
        type(birth_t) :: birth
        type(rng_t) :: g
        real(dp), allocatable :: s(:, :)
        real(dp) :: coord, e, eb, rb, t, rho
        integer :: m, kind, b, nbin, stuck
        logical :: ok
        status = TORUS_BAD_INPUT
        if (.not. (c%r_wall > c%r_lcfs .and. c%r_lcfs > 0 .and. c%r0 > c%r_wall .and. &
            c%b0 > 0 .and. c%qs > 0 .and. dt_factor > 0 .and. c%t_max > 0 .and. &
            core_radius(c) <= c%r_lcfs .and. core_radius(c) > 0) .or. &
            markers < 2 .or. c%radial_bins < 1 .or. c%poloidal_bins < 1) return
        if (present(background)) bg = background
        call make_bins(c, res)
        nbin = size(res%surface)
        birth%rr = [(c%r_lcfs + (c%r_wall - c%r_lcfs)*m/real(ngrid, dp), m=0, ngrid)]
        birth%cdf(0) = 0
        do m = 1, ngrid
            rb = (birth%rr(m) + birth%rr(m - 1))/2
            birth%cdf(m) = birth%cdf(m - 1) + wall_torus_profile(c, rb, c%lambda_n)*rb* &
                (birth%rr(m) - birth%rr(m - 1))
        end do
        ! int R dtheta dphi = 4 pi^2 r0
        res%source_rate = c%source*4*pi**2*c%r0*birth%cdf(ngrid)
        birth%cdf = birth%cdf/birth%cdf(ngrid)
        allocate (s(5, nbin))
        s = 0
        stuck = 0
        !$omp parallel do schedule(dynamic, 16) private(g, kind, coord, e, t, rb, eb, rho, ok, b) &
        !$omp reduction(+:s, stuck)
        do m = 1, markers
            call wall_mc_marker_rng(seed, m, g)
            call trace(c, bg, birth, dt_factor, g, kind, coord, e, t, rb, eb, rho, ok)
            if (.not. ok) then
                stuck = stuck + 1
                cycle
            end if
            b = bin_of(c, res, TORUS_BORN, rb)
            s(:, b) = s(:, b) + [1.0_dp, eb, eb**2, 0.0_dp, 0.0_dp]
            b = bin_of(c, res, kind, coord)
            s(:, b) = s(:, b) + [1.0_dp, e, e**2, t, t**2]
            if (kind <= TORUS_LIMITER_PLUS .and. coord - c%r_lcfs < rho) then
                b = bin_of(c, res, TORUS_LARMOR, real(kind, dp))
                s(:, b) = s(:, b) + [1.0_dp, e, e**2, t, t**2]
            end if
        end do
        !$omp end parallel do
        res%s = s
        res%markers = markers - stuck
        res%stuck = stuck
        status = TORUS_OK
    end subroutine wall_torus_run

    !> Flux density [m^-2 s^-1] and energy flux density [W/m^2] of bin b
    !> with standard errors; per volume [m^-3 s^-1, W/m^3] for shell bins,
    !> and rates [s^-1, W] for the Larmor bins.
    pure subroutine wall_torus_flux(res, b, gam, gam_se, q, q_se)
        type(wall_torus_result_t), intent(in) :: res
        integer, intent(in) :: b
        real(dp), intent(out) :: gam, gam_se, q, q_se
        real(dp) :: wgt, n, mk
        mk = res%markers
        wgt = res%source_rate/mk/res%measure(b)
        n = res%s(1, b)
        gam = wgt*n
        gam_se = wgt*sqrt(max(n*(1 - n/mk), 0.0_dp))
        q = wgt*res%s(2, b)
        q_se = wgt*sqrt(max(res%s(3, b) - res%s(2, b)**2/mk, 0.0_dp))
    end subroutine wall_torus_flux

    subroutine make_bins(c, res)
        type(wall_torus_t), intent(in) :: c
        type(wall_torus_result_t), intent(inout) :: res
        integer :: nb, nt, j, k, n
        real(dp) :: lo, hi, rs
        nb = c%radial_bins
        nt = c%poloidal_bins
        n = 4*nb + 2*nt + 2
        allocate (res%surface(n), res%lo(n), res%hi(n), res%measure(n))
        n = 0
        do k = TORUS_LIMITER_MINUS, TORUS_LARMOR
            if (k == TORUS_LARMOR) then
                do j = 1, 2
                    n = n + 1
                    res%surface(n) = k
                    res%lo(n) = j
                    res%hi(n) = j
                    res%measure(n) = 1
                end do
            else if (k == TORUS_WALL .or. k == TORUS_CORE) then
                rs = merge(c%r_wall, core_radius(c), k == TORUS_WALL)
                do j = 1, nt
                    n = n + 1
                    lo = -pi + 2*pi*(j - 1)/nt
                    hi = -pi + 2*pi*j/nt
                    res%surface(n) = k
                    res%lo(n) = lo
                    res%hi(n) = hi
                    ! int R dphi = 2 pi R over r_s dtheta
                    res%measure(n) = 2*pi*rs*(c%r0*(hi - lo) + rs*(sin(hi) - sin(lo)))
                end do
            else
                do j = 1, nb
                    n = n + 1
                    lo = c%r_lcfs + (c%r_wall - c%r_lcfs)*(j - 1)/nb
                    hi = c%r_lcfs + (c%r_wall - c%r_lcfs)*j/nb
                    res%surface(n) = k
                    res%lo(n) = lo
                    res%hi(n) = hi
                    ! limiter face: annulus; shells: 2 pi^2 r0 (hi^2 - lo^2)
                    res%measure(n) = merge(pi, 2*pi**2*c%r0, k <= TORUS_LIMITER_PLUS)* &
                        (hi**2 - lo**2)
                end do
            end if
        end do
    end subroutine make_bins

    pure integer function bin_of(c, res, kind, coord) result(b)
        type(wall_torus_t), intent(in) :: c
        type(wall_torus_result_t), intent(in) :: res
        integer, intent(in) :: kind
        real(dp), intent(in) :: coord
        integer :: first, n, j
        first = findloc(res%surface, kind, dim=1)
        n = count(res%surface == kind)
        if (kind == TORUS_LARMOR) then
            j = nint(coord)
        else if (kind == TORUS_WALL .or. kind == TORUS_CORE) then
            j = int((modulo(coord + pi, 2*pi))/(2*pi)*n) + 1
        else
            j = int((coord - c%r_lcfs)/(c%r_wall - c%r_lcfs)*n) + 1
        end if
        b = first - 1 + max(1, min(n, j))
    end function bin_of

    !> Collisions over dt [s] of the guiding-centre velocity (u = v_par,
    !> vperp2 = v_perp^2) in the frame of the background flow along b: kicks
    !> of edge_wall_mc with the Ito coefficients at the speed in that frame,
    !> each over at most dt_factor min(1, 1/nu_D, x^2/k)/nuhat; vt [m/s],
    !> nuhat [1/s].
    subroutine wall_torus_collide(flow, vt, nuhat, dt, dt_factor, g, u, vperp2)
        real(dp), intent(in) :: flow, vt, nuhat, dt, dt_factor
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: u, vperp2
        real(dp) :: v(3), drag, par, perp, rest, h
        v = [sqrt(vperp2), 0.0_dp, u - flow]
        if (.not. (norm2(v) > 0 .and. nuhat > 0)) return
        rest = dt
        do while (rest > 0)
            call landau_rates(norm2(v), vt, 1.0_dp, nuhat*vt**3, drag, par, perp)
            h = min(rest, dt_factor*min(1/nuhat, landau_step(norm2(v), par, perp)))
            call landau_kick([0.0_dp, 0.0_dp, 0.0_dp], drag, par, perp, h, g, v)
            rest = rest - h
        end do
        u = v(3) + flow
        vperp2 = v(1)**2 + v(2)**2
    end subroutine wall_torus_collide

    !> Time in which collisions change the velocity, at the speed v relative to
    !> the background.
    pure real(dp) function wall_torus_collision_time(v, vt, nuhat) result(h)
        real(dp), intent(in) :: v, vt, nuhat
        real(dp) :: drag, par, perp
        call landau_rates(v, vt, 1.0_dp, nuhat*vt**3, drag, par, perp)
        h = min(1/nuhat, landau_step(v, par, perp))
    end function wall_torus_collision_time

    !> One marker from birth to its end: surface kind, coordinate there
    !> (radius on the limiter and for confined markers, poloidal angle on
    !> wall and core), energy e [J] against the grounded wall, time t [s];
    !> birth radius and energy, and the Larmor radius at the end.
    subroutine trace(c, bg, birth, dt_factor, g, kind, coord, e, t, rb, eb, rho, ok)
        type(wall_torus_t), intent(in) :: c
        type(wall_torus_background_t), intent(in) :: bg
        type(birth_t), intent(in) :: birth
        real(dp), intent(in) :: dt_factor
        type(rng_t), intent(inout) :: g
        integer, intent(out) :: kind
        real(dp), intent(out) :: coord, e, t, rb, eb, rho
        logical, intent(out) :: ok
        real(dp) :: y(4), y1(4), mw, km, bmod, v, vt, nuhat, flow, pot, dt, &
            f, fk, u3(3), uu, vperp2, zq, rc
        integer(int64) :: step
        integer :: j
        km = c%mass/(c%charge_number*qe)
        zq = c%charge_number*qe
        rc = core_radius(c)
        ok = .false.
        kind = 0
        coord = 0
        e = 0
        t = 0
        rho = 0
        ! radius from the cumulative source, theta with weight R, phi uniform
        call rng_uniform(g, uu)
        j = max(1, min(ngrid, count(birth%cdf < uu)))
        y(1) = birth%rr(j - 1) + (birth%rr(j) - birth%rr(j - 1))*(uu - birth%cdf(j - 1))/ &
            (birth%cdf(j) - birth%cdf(j - 1))
        do
            call rng_uniform(g, uu)
            y(2) = pi*(2*uu - 1)
            call rng_uniform(g, uu)
            if (uu*(c%r0 + y(1)) <= c%r0 + y(1)*cos(y(2))) exit
        end do
        call rng_uniform(g, uu)
        y(3) = 2*pi*uu
        call plasma(c, bg, y, vt, nuhat, flow, pot)
        do j = 1, 3
            call rng_normal(g, u3(j))
        end do
        u3 = u3*vt/sqrt(2.0_dp)
        y(4) = u3(3) + flow
        bmod = field(c, y)
        vperp2 = u3(1)**2 + u3(2)**2
        mw = km*vperp2/(2*bmod)
        rb = y(1)
        eb = c%mass*(y(4)**2 + vperp2)/2 + zq*pot
        do step = 1, max_steps
            v = sqrt(y(4)**2 + vperp2)
            dt = c%qs*c%r0/v
            if (nuhat > 0) dt = min(dt, &
                wall_torus_collision_time(sqrt((y(4) - flow)**2 + vperp2), vt, nuhat))
            dt = min(dt_factor*dt, c%t_max - t)
            call rk4(c, bg, mw, km, dt, y, y1)
            ! earliest crossing within the step; the limiter covers r >= r_lcfs
            f = 2
            if (y1(3) <= 0) call limiter(y(3)/(y(3) - y1(3)), TORUS_LIMITER_MINUS)
            if (y1(3) >= 2*pi) call limiter((2*pi - y(3))/(y1(3) - y(3)), TORUS_LIMITER_PLUS)
            if (y1(1) >= c%r_wall) call earliest((c%r_wall - y(1))/(y1(1) - y(1)), TORUS_WALL)
            if (y1(1) <= rc) call earliest((y(1) - rc)/(y(1) - y1(1)), TORUS_CORE)
            if (f <= 1) then
                fk = max(f, 0.0_dp)
                ! energy against the wall is constant along the step
                e = c%mass*(y(4)**2 + vperp2)/2 + zq*pot
                rho = km*sqrt(vperp2)/bmod
                y1 = y + fk*(y1 - y)
                coord = merge(y1(1), y1(2), kind <= TORUS_LIMITER_PLUS)
                t = t + fk*dt
                ok = .true.
                return
            end if
            ! closed field lines inside r_lcfs pass the limiter plane
            if (y1(3) <= 0) y1(3) = y1(3) + 2*pi
            if (y1(3) >= 2*pi) y1(3) = y1(3) - 2*pi
            y = y1
            t = t + dt
            bmod = field(c, y)
            vperp2 = 2*mw*bmod/km
            call plasma(c, bg, y, vt, nuhat, flow, pot)
            if (t >= c%t_max) then
                kind = TORUS_CONFINED
                coord = y(1)
                e = c%mass*(y(4)**2 + vperp2)/2 + zq*pot
                ok = .true.
                return
            end if
            if (nuhat > 0) then
                call wall_torus_collide(flow, vt, nuhat, dt, dt_factor, g, y(4), vperp2)
                mw = km*vperp2/(2*bmod)
            end if
        end do
    contains
        subroutine earliest(fr, which)
            real(dp), intent(in) :: fr
            integer, intent(in) :: which
            if (fr < f) then
                f = fr
                kind = which
            end if
        end subroutine earliest
        subroutine limiter(fr, which)
            real(dp), intent(in) :: fr
            integer, intent(in) :: which
            if (y(1) + fr*(y1(1) - y(1)) >= c%r_lcfs) call earliest(fr, which)
        end subroutine limiter
    end subroutine trace

    !> |B| [T] at the state y = (r, theta, phi, v_par).
    pure real(dp) function field(c, y)
        type(wall_torus_t), intent(in) :: c
        real(dp), intent(in) :: y(4)
        real(dp) :: d(4)
        call torus_gc(y(1), y(2), y(4), 0.0_dp, 1.0_dp, c%r0, c%b0, c%qs, d(1), d(2), d(3), &
            d(4), field)
    end function field

    !> Thermal speed [m/s], nuhat [1/s], flow along b [m/s] and potential
    !> [V] of the background at y.
    subroutine plasma(c, bg, y, vt, nuhat, flow, pot)
        type(wall_torus_t), intent(in) :: c
        type(wall_torus_background_t), intent(in) :: bg
        real(dp), intent(in) :: y(4)
        real(dp), intent(out) :: vt, nuhat, flow, pot
        type(collop_species_t) :: sp
        real(dp) :: f(4)
        if (bg%on) then
            call wall_torus_b1_eval(bg, y(1), y(2), y(3), f)
            sp = collop_species_t(m=c%mass, z=c%charge_number, n=max(f(2), 0.0_dp), &
                t=f(3))
            pot = f(1)
            flow = f(4)
        else
            sp = collop_species_t(m=c%mass, z=c%charge_number, &
                n=c%n_sep*wall_torus_profile(c, y(1), c%lambda_n), &
                t=c%t_sep*wall_torus_profile(c, y(1), c%lambda_t))
            pot = 0
            flow = 0
        end if
        vt = collop_vth(sp)
        nuhat = collop_nuhat(sp, sp, wall_logarithm(sp, c%coulomb_log))
    end subroutine plasma

    !> Classical RK4 step of (r, theta, phi, v_par) at fixed mu.
    subroutine rk4(c, bg, mw, km, dt, y, y1)
        type(wall_torus_t), intent(in) :: c
        type(wall_torus_background_t), intent(in) :: bg
        real(dp), intent(in) :: mw, km, dt, y(4)
        real(dp), intent(out) :: y1(4)
        real(dp) :: k1(4), k2(4), k3(4), k4(4)
        call rhs(y, k1)
        call rhs(y + dt/2*k1, k2)
        call rhs(y + dt/2*k2, k3)
        call rhs(y + dt*k3, k4)
        y1 = y + dt/6*(k1 + 2*k2 + 2*k3 + k4)
    contains
        subroutine rhs(z, d)
            real(dp), intent(in) :: z(4)
            real(dp), intent(out) :: d(4)
            real(dp) :: bmod, f(4), df(3, 4)
            ! the leaves return (r, phi, theta, u) rates; the state is (r, theta, phi, u)
            if (bg%on) then
                call wall_torus_b1_eval(bg, z(1), z(2), z(3), f, df)
                ! E = -grad Phi in (r, phi, theta)
                call torus_gc_e(z(1), z(2), z(4), mw, km, c%r0, c%b0, c%qs, -df(1, 1), &
                    -df(3, 1)/(c%r0 + z(1)*cos(z(2))), -df(2, 1)/z(1), d(1), d(3), d(2), &
                    d(4), bmod)
            else
                call torus_gc(z(1), z(2), z(4), mw, km, c%r0, c%b0, c%qs, d(1), d(3), d(2), &
                    d(4), bmod)
            end if
        end subroutine rhs
    end subroutine rk4
end module milca_edge_wall_torus
