!> Monte Carlo thermal test ions in a general field with triangulated
!> targets and the B1 background of its open flux tubes
!> (docs/edge-divertor.md).
!>
!> Guiding centres move in Cartesian coordinates (gc_cart: drifts, mirror
!> force and E = -grad Phi of the background), one RK4 step at a time, and
!> receive after each step the collision kicks of edge_wall_mc in the frame
!> of the background flow (wall_torus_collide). The source is
!> S0 n_u(rho)/n_sep per volume on open field lines with 0 <= rho <= rho_birth,
!> uniform along each line. A marker ends where its chord crosses the mesh,
!> where its label falls below -delta_core (core boundary), or at t_max.
!> Energies at the end are kinetic plus Z e Phi against the grounded wall.
module milca_edge_wall_3d
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_segment_hit, mesh_inside
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_eval, BG_PHI, BG_N, BG_T, BG_U, &
        BG_RHO, BG_NF
    use milca_edge_wall_mc, only: wall_mc_marker_rng, wall_mc_rates
    use milca_edge_wall_torus, only: wall_torus_collide
    use milca_edge_divertor_leaves, only: gc_cart
    implicit none
    private
    public :: wall3d_t, wall3d_result_t, wall3d_run, wall3d_flux

    integer, parameter, public :: W3D_OK = 0, W3D_BAD_INPUT = 1
    !> End kinds besides the triangles of the mesh.
    integer, parameter, public :: END_CORE = 1, END_CONFINED = 2, END_LOST = 3
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp
    integer(int64), parameter :: max_steps = 100000000_int64

    !> Species and source; lengths in m, energies in J, source S0 in
    !> m^-3 s^-1; step_length sets the transit part of the time step.
    type :: wall3d_t
        real(dp) :: mass = 3.3435837768e-27_dp, charge_number = 1
        real(dp) :: n_sep = 1e19_dp, lambda_n = 0.02_dp, source = 1e22_dp
        real(dp) :: coulomb_log = 15, rho_birth = 0.1_dp, delta_core = 0
        real(dp) :: step_length = 1, t_max = huge(1.0_dp)
        logical :: collisions = .true.
    end type

    !> Per triangle s(5, ntri) and per other end s(5, 3): count, energy,
    !> energy^2, time, time^2; birth energy sum and trials of the source
    !> sampling; source rate [s^-1] with its standard error.
    type :: wall3d_result_t
        integer :: markers = 0, stuck = 0
        integer(int64) :: trials = 0
        real(dp) :: source_rate = 0, source_rate_se = 0, birth_energy = 0, box_volume = 0
        real(dp), allocatable :: tri(:, :), other(:, :)
    end type
contains

    subroutine wall3d_run(c, field, mesh, bg, markers, dt_factor, seed, res, status)
        type(wall3d_t), intent(in) :: c
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: mesh
        type(edge_bg3d_t), intent(in) :: bg
        integer, intent(in) :: markers
        real(dp), intent(in) :: dt_factor
        integer(int64), intent(in) :: seed
        type(wall3d_result_t), intent(out) :: res
        integer, intent(out) :: status
        type(rng_t) :: g
        real(dp), allocatable :: st(:, :), so(:, :)
        real(dp) :: e, t, eb, p
        integer :: m, kind, stuck
        integer(int64) :: trials, tr
        logical :: ok
        status = W3D_BAD_INPUT
        if (markers < 2 .or. .not. (dt_factor > 0 .and. c%rho_birth > 0 .and. &
            c%step_length > 0 .and. c%t_max > 0)) return
        allocate (st(5, mesh%ntri), so(5, 3))
        st = 0
        so = 0
        stuck = 0
        trials = 0
        eb = 0
        !$omp parallel do schedule(dynamic, 8) private(g, kind, e, t, tr, ok, p) &
        !$omp reduction(+:st, so, stuck, trials, eb)
        do m = 1, markers
            call wall_mc_marker_rng(seed, m, g)
            call trace(c, field, mesh, bg, dt_factor, g, kind, e, t, p, tr, ok)
            trials = trials + tr
            if (.not. ok) then
                stuck = stuck + 1
                cycle
            end if
            eb = eb + p
            if (kind > 0) then
                st(:, kind) = st(:, kind) + [1.0_dp, e, e**2, t, t**2]
            else
                so(:, -kind) = so(:, -kind) + [1.0_dp, e, e**2, t, t**2]
            end if
        end do
        !$omp end parallel do
        res%tri = st
        res%other = so
        res%markers = markers - stuck
        res%stuck = stuck
        res%trials = trials
        res%birth_energy = eb
        ! accepted fraction of uniform draws in the grid box times its volume
        res%box_volume = pi*(bg%r(size(bg%r))**2 - bg%r(1)**2)*(bg%z(size(bg%z)) - bg%z(1))
        p = real(markers, dp)/real(trials, dp)
        res%source_rate = c%source*res%box_volume*p
        res%source_rate_se = res%source_rate*sqrt((1 - p)/(p*trials))
        status = W3D_OK
    end subroutine wall3d_run

    !> Rate [s^-1] and energy rate [W] of the markers in sums s(5) with
    !> standard errors (source-rate error not included).
    pure subroutine wall3d_flux(res, s, gam, gam_se, q, q_se)
        type(wall3d_result_t), intent(in) :: res
        real(dp), intent(in) :: s(5)
        real(dp), intent(out) :: gam, gam_se, q, q_se
        real(dp) :: wgt, mk
        mk = res%markers
        wgt = res%source_rate/mk
        gam = wgt*s(1)
        gam_se = wgt*sqrt(max(s(1)*(1 - s(1)/mk), 0.0_dp))
        q = wgt*s(2)
        q_se = wgt*sqrt(max(s(3) - s(2)**2/mk, 0.0_dp))
    end subroutine wall3d_flux

    !> One marker: end kind (triangle > 0, -END_* otherwise), energy e [J],
    !> time t [s], birth energy p [J] and the number of source draws.
    subroutine trace(c, field, mesh, bg, dt_factor, g, kind, e, t, p, trials, ok)
        type(wall3d_t), intent(in) :: c
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: mesh
        type(edge_bg3d_t), intent(in) :: bg
        real(dp), intent(in) :: dt_factor
        type(rng_t), intent(inout) :: g
        integer, intent(out) :: kind
        real(dp), intent(out) :: e, t, p
        integer(int64), intent(out) :: trials
        logical, intent(out) :: ok
        real(dp) :: y(4), y1(4), f(BG_NF), b(3), bmod, vt, nuhat, x, nud, k, a, dt, uu, &
            u3(3), vperp2, mw, km, zq, fr, r2lo, r2hi, v, rr, ph
        integer(int64) :: step
        integer :: j, tri, st
        km = c%mass/(c%charge_number*qe)
        zq = c%charge_number*qe
        ok = .false.
        kind = 0
        e = 0
        t = 0
        p = 0
        trials = 0
        r2lo = bg%r(1)**2
        r2hi = bg%r(size(bg%r))**2
        ! uniform in the grid box, accepted on open lines with probability
        ! n_u(rho)/n_sep
        do
            trials = trials + 1
            call rng_uniform(g, uu)
            rr = sqrt(r2lo + (r2hi - r2lo)*uu)
            call rng_uniform(g, uu)
            ph = 2*pi*uu
            call rng_uniform(g, uu)
            y(1:3) = [rr*cos(ph), rr*sin(ph), bg%z(1) + (bg%z(size(bg%z)) - bg%z(1))*uu]
            call bg3d_eval(bg, y(1:3), f)
            if (f(BG_RHO) < 0 .or. f(BG_RHO) > c%rho_birth) cycle
            call rng_uniform(g, uu)
            if (uu > exp(-f(BG_RHO)/c%lambda_n)) cycle
            if (mesh_inside(mesh, y(1:3))) exit
            if (trials > 100000000_int64) return
        end do
        call plasma(f, vt, nuhat)
        do j = 1, 3
            call rng_normal(g, u3(j))
        end do
        u3 = u3*vt/sqrt(2.0_dp)
        y(4) = u3(3) + f(BG_U)
        call field%eval(y(1:3), b, st)
        if (st /= FIELD_OK) return
        bmod = norm2(b)
        vperp2 = u3(1)**2 + u3(2)**2
        mw = km*vperp2/(2*bmod)
        p = c%mass*(y(4)**2 + vperp2)/2 + zq*f(BG_PHI)
        do step = 1, max_steps
            v = sqrt(y(4)**2 + vperp2)
            x = sqrt((y(4) - f(BG_U))**2 + vperp2)/vt
            call wall_mc_rates(x, 1.0_dp, nud, k, a)
            dt = c%step_length/v
            if (c%collisions .and. nuhat > 0) dt = min(dt, min(1.0_dp, 1/nud, x**2/k)/nuhat)
            dt = min(dt_factor*dt, c%t_max - t)
            call rk4(dt, y, y1, st)
            if (st /= FIELD_OK) then
                kind = -END_LOST
                e = c%mass*(y(4)**2 + vperp2)/2 + zq*f(BG_PHI)
                ok = .true.
                return
            end if
            call mesh_segment_hit(mesh, y(1:3), y1(1:3), fr, tri)
            if (tri > 0) then
                kind = tri
                e = c%mass*(y(4)**2 + vperp2)/2 + zq*f(BG_PHI)
                t = t + fr*dt
                ok = .true.
                return
            end if
            y = y1
            t = t + dt
            call bg3d_eval(bg, y(1:3), f)
            if (f(BG_RHO) < -c%delta_core) then
                kind = -END_CORE
                call field%eval(y(1:3), b, st)
                vperp2 = 2*mw*norm2(b)/km
                e = c%mass*(y(4)**2 + vperp2)/2 + zq*f(BG_PHI)
                ok = .true.
                return
            end if
            call field%eval(y(1:3), b, st)
            bmod = norm2(b)
            vperp2 = 2*mw*bmod/km
            call plasma(f, vt, nuhat)
            if (t >= c%t_max) then
                kind = -END_CONFINED
                e = c%mass*(y(4)**2 + vperp2)/2 + zq*f(BG_PHI)
                ok = .true.
                return
            end if
            if (c%collisions .and. nuhat > 0) then
                call wall_torus_collide(f(BG_U), vt, nuhat, dt, dt_factor, g, y(4), vperp2)
                mw = km*vperp2/(2*bmod)
            end if
        end do
    contains
        subroutine plasma(f, vt, nuhat)
            real(dp), intent(in) :: f(BG_NF)
            real(dp), intent(out) :: vt, nuhat
            type(collop_species_t) :: sp
            sp = collop_species_t(m=c%mass, z=c%charge_number, n=max(f(BG_N), 0.0_dp), &
                t=max(f(BG_T), 1e-3_dp*qe))
            vt = collop_vth(sp)
            nuhat = collop_nuhat(sp, sp, c%coulomb_log)
        end subroutine plasma

        subroutine rk4(h, y, y1, status)
            real(dp), intent(in) :: h, y(4)
            real(dp), intent(out) :: y1(4)
            integer, intent(out) :: status
            real(dp) :: k1(4), k2(4), k3(4), k4(4)
            integer :: s(4)
            call rhs(y, k1, s(1))
            call rhs(y + h/2*k1, k2, s(2))
            call rhs(y + h/2*k2, k3, s(3))
            call rhs(y + h*k3, k4, s(4))
            status = maxval(s)
            y1 = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
        end subroutine rk4

        subroutine rhs(z, d, s1)
            real(dp), intent(in) :: z(4)
            real(dp), intent(out) :: d(4)
            integer, intent(out) :: s1
            real(dp) :: bb(3), jj(3, 3), ff(BG_NF), df(3, BG_NF), bm
            d = 0
            call field%eval(z(1:3), bb, s1, jj)
            if (s1 /= FIELD_OK) return
            call bg3d_eval(bg, z(1:3), ff, df)
            ! E = -grad Phi
            call gc_cart(bb(1), bb(2), bb(3), jj(1, 1), jj(1, 2), jj(1, 3), jj(2, 1), &
                jj(2, 2), jj(2, 3), jj(3, 1), jj(3, 2), jj(3, 3), -df(1, BG_PHI), &
                -df(2, BG_PHI), -df(3, BG_PHI), z(4), mw, km, d(1), d(2), d(3), d(4), bm)
        end subroutine rhs
    end subroutine trace
end module milca_edge_wall_3d
