!> Monte Carlo thermal test ions in the B1 torus with a poloidal limiter and a
!> wall (docs/edge-wall-loads.md).
!>
!> Guiding centres move in the circular torus field of constant safety factor
!> (milca_edge_torus_orbit_leaves: drifts, mirror force, no electric field),
!> one RK4 step at a time, and receive after each step the collision kicks of
!> edge_wall_mc in the local background n(r), T(r). The source is
!> S0 n(r)/n_sep per volume in r_lcfs < r < r_wall. A marker ends on the
!> limiter faces phi = 0 (moving to -phi) or phi = 2 pi, on the wall
!> r = r_wall, at the last closed surface r = r_lcfs (back to the core), or
!> stays confined until t_max. The step is dt_factor times the shorter of the
!> collision time of edge_wall_mc and the transit time qs r0/v, so the
!> scheme is first order in dt_factor; crossings are interpolated linearly
!> within the step.
module milca_edge_wall_torus
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth
    use milca_edge_wall_mc, only: wall_mc_marker_rng, wall_mc_rates, wall_mc_kick
    use milca_edge_torus_orbit_leaves, only: torus_gc
    implicit none
    private
    public :: wall_torus_t, wall_torus_result_t, wall_torus_run, wall_torus_flux, &
        wall_torus_profile

    integer, parameter, public :: TORUS_OK = 0, TORUS_BAD_INPUT = 1
    !> Surfaces of a tally bin; confined and born bins are radial shells.
    integer, parameter, public :: TORUS_LIMITER_MINUS = 1, TORUS_LIMITER_PLUS = 2, &
        TORUS_WALL = 3, TORUS_CORE = 4, TORUS_CONFINED = 5, TORUS_BORN = 6
    real(dp), parameter :: pi = 4*atan(1.0_dp), qe = 1.602176634e-19_dp
    integer, parameter :: ngrid = 4000
    integer(int64), parameter :: max_steps = 100000000_int64

    !> Case in SI units; t_sep in J, source S0 in m^-3 s^-1.
    type :: wall_torus_t
        real(dp) :: r0 = 1, qs = 3, b0 = 1, r_lcfs = 0.25_dp, r_wall = 0.3_dp
        real(dp) :: mass = 3.3435837768e-27_dp, charge_number = 1
        real(dp) :: n_sep = 1e19_dp, t_sep = 20*qe, lambda_n = 0.02_dp, lambda_t = 0.03_dp
        real(dp) :: coulomb_log = 15, source = 1e22_dp, t_max = huge(1.0_dp)
        integer :: radial_bins = 10, poloidal_bins = 12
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

    !> n(r)/n_sep or T(r)/T_sep: flat inside r_lcfs, exponential outside.
    pure real(dp) function wall_torus_profile(c, r, decay)
        type(wall_torus_t), intent(in) :: c
        real(dp), intent(in) :: r, decay
        wall_torus_profile = exp(-max(r - c%r_lcfs, 0.0_dp)/decay)
    end function wall_torus_profile

    subroutine wall_torus_run(c, markers, dt_factor, seed, res, status)
        type(wall_torus_t), intent(in) :: c
        integer, intent(in) :: markers
        real(dp), intent(in) :: dt_factor
        integer(int64), intent(in) :: seed
        type(wall_torus_result_t), intent(out) :: res
        integer, intent(out) :: status
        type(birth_t) :: birth
        type(rng_t) :: g
        real(dp), allocatable :: s(:, :)
        real(dp) :: coord, e, eb, rb, t
        integer :: m, kind, b, nbin, stuck
        logical :: ok
        status = TORUS_BAD_INPUT
        if (.not. (c%r_wall > c%r_lcfs .and. c%r_lcfs > 0 .and. c%r0 > c%r_wall .and. &
            c%b0 > 0 .and. c%qs > 0 .and. dt_factor > 0 .and. c%t_max > 0) .or. &
            markers < 2 .or. c%radial_bins < 1 .or. c%poloidal_bins < 1) return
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
        !$omp parallel do schedule(dynamic, 16) private(g, kind, coord, e, t, rb, eb, ok, b) &
        !$omp reduction(+:s, stuck)
        do m = 1, markers
            call wall_mc_marker_rng(seed, m, g)
            call trace(c, birth, dt_factor, g, kind, coord, e, t, rb, eb, ok)
            if (.not. ok) then
                stuck = stuck + 1
                cycle
            end if
            b = bin_of(c, res, TORUS_BORN, rb)
            s(:, b) = s(:, b) + [1.0_dp, eb, eb**2, 0.0_dp, 0.0_dp]
            b = bin_of(c, res, kind, coord)
            s(:, b) = s(:, b) + [1.0_dp, e, e**2, t, t**2]
        end do
        !$omp end parallel do
        res%s = s
        res%markers = markers - stuck
        res%stuck = stuck
        status = TORUS_OK
    end subroutine wall_torus_run

    !> Flux density [m^-2 s^-1] and energy flux density [W/m^2] of bin b
    !> with standard errors; per volume [m^-3 s^-1, W/m^3] for shell bins.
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
        n = 4*nb + 2*nt
        allocate (res%surface(n), res%lo(n), res%hi(n), res%measure(n))
        n = 0
        do k = TORUS_LIMITER_MINUS, TORUS_BORN
            if (k == TORUS_WALL .or. k == TORUS_CORE) then
                rs = merge(c%r_wall, c%r_lcfs, k == TORUS_WALL)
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
        if (kind == TORUS_WALL .or. kind == TORUS_CORE) then
            j = int((modulo(coord + pi, 2*pi))/(2*pi)*n) + 1
        else
            j = int((coord - c%r_lcfs)/(c%r_wall - c%r_lcfs)*n) + 1
        end if
        b = first - 1 + max(1, min(n, j))
    end function bin_of

    !> One marker from birth to its end: surface kind, coordinate there
    !> (radius on the limiter and for confined markers, poloidal angle on
    !> wall and core), energy e [J], time t [s]; birth radius and energy.
    subroutine trace(c, birth, dt_factor, g, kind, coord, e, t, rb, eb, ok)
        type(wall_torus_t), intent(in) :: c
        type(birth_t), intent(in) :: birth
        real(dp), intent(in) :: dt_factor
        type(rng_t), intent(inout) :: g
        integer, intent(out) :: kind
        real(dp), intent(out) :: coord, e, t, rb, eb
        logical, intent(out) :: ok
        real(dp) :: y(4), y1(4), mw, km, bmod, v, vt, nuhat, x, xi, nud, k, a, dt, f, fk, &
            u3(3), uu
        integer(int64) :: step
        integer :: j
        km = c%mass/(c%charge_number*qe)
        ok = .false.
        kind = 0
        coord = 0
        e = 0
        t = 0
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
        call local(c, y(1), vt, nuhat)
        do j = 1, 3
            call rng_normal(g, u3(j))
        end do
        u3 = u3*vt/sqrt(2.0_dp)
        y(4) = u3(3)
        bmod = field(c, y)
        mw = km*(u3(1)**2 + u3(2)**2)/(2*bmod)
        rb = y(1)
        eb = c%mass*sum(u3**2)/2
        do step = 1, max_steps
            call local(c, y(1), vt, nuhat)
            bmod = field(c, y)
            v = sqrt(y(4)**2 + 2*mw*bmod/km)
            x = v/vt
            call wall_mc_rates(x, 1.0_dp, nud, k, a)
            dt = c%qs*c%r0/v
            if (nuhat > 0) dt = min(dt, min(1.0_dp, 1/nud, x**2/k)/nuhat)
            dt = min(dt_factor*dt, c%t_max - t)
            call rk4(c, mw, km, dt, y, y1)
            ! earliest crossing within the step
            f = 2
            if (y1(3) <= 0) call earliest(y(3)/(y(3) - y1(3)), TORUS_LIMITER_MINUS)
            if (y1(3) >= 2*pi) call earliest((2*pi - y(3))/(y1(3) - y(3)), TORUS_LIMITER_PLUS)
            if (y1(1) >= c%r_wall) call earliest((c%r_wall - y(1))/(y1(1) - y(1)), TORUS_WALL)
            if (y1(1) <= c%r_lcfs) call earliest((y(1) - c%r_lcfs)/(y(1) - y1(1)), TORUS_CORE)
            if (f <= 1) then
                fk = max(f, 0.0_dp)
                y1 = y + fk*(y1 - y)
                coord = merge(y1(1), y1(2), kind <= TORUS_LIMITER_PLUS)
                e = c%mass*v**2/2
                t = t + fk*dt
                ok = .true.
                return
            end if
            y = y1
            t = t + dt
            if (t >= c%t_max) then
                kind = TORUS_CONFINED
                coord = y(1)
                e = c%mass*v**2/2
                ok = .true.
                return
            end if
            if (nuhat > 0) then
                bmod = field(c, y)
                v = sqrt(y(4)**2 + 2*mw*bmod/km)
                x = v/vt
                xi = y(4)/v
                call wall_mc_kick(nud, k, a, nuhat*dt, g, x, xi)
                v = x*vt
                y(4) = v*xi
                mw = km*v**2*(1 - xi**2)/(2*bmod)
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
    end subroutine trace

    !> |B| [T] at the state y = (r, theta, phi, v_par).
    pure real(dp) function field(c, y)
        type(wall_torus_t), intent(in) :: c
        real(dp), intent(in) :: y(4)
        real(dp) :: d(4)
        call torus_gc(y(1), y(2), y(4), 0.0_dp, 1.0_dp, c%r0, c%b0, c%qs, d(1), d(2), d(3), &
            d(4), field)
    end function field

    !> Thermal speed [m/s] and nuhat [1/s] of the background at radius r.
    subroutine local(c, r, vt, nuhat)
        type(wall_torus_t), intent(in) :: c
        real(dp), intent(in) :: r
        real(dp), intent(out) :: vt, nuhat
        type(collop_species_t) :: sp
        sp = collop_species_t(m=c%mass, z=c%charge_number, &
            n=c%n_sep*wall_torus_profile(c, r, c%lambda_n), &
            t=c%t_sep*wall_torus_profile(c, r, c%lambda_t))
        vt = collop_vth(sp)
        nuhat = collop_nuhat(sp, sp, c%coulomb_log)
    end subroutine local

    !> Classical RK4 step of (r, theta, phi, v_par) at fixed mu.
    subroutine rk4(c, mw, km, dt, y, y1)
        type(wall_torus_t), intent(in) :: c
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
            real(dp) :: bmod
            ! the leaf returns (r, phi, theta, u) rates; the state is (r, theta, phi, u)
            call torus_gc(z(1), z(2), z(4), mw, km, c%r0, c%b0, c%qs, d(1), d(3), d(2), &
                d(4), bmod)
        end subroutine rhs
    end subroutine rk4
end module milca_edge_wall_torus
