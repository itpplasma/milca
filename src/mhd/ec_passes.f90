module milca_ec_passes
    ! Electron cyclotron waves after the first pass (docs/electron-cyclotron-waves.md): reflection
    ! at a triangulated wall with its losses, split into O and X mode at every entry into the
    ! plasma, and an isotropic background of the power that is left. No power is dropped.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_status, only: fortnum_status_t
    use fortnum_rng, only: rng_t, rng_seed, rng_uniform
    use milca_edge_targets, only: edge_mesh_t, mesh_segment_hit
    use milca_flux_chart, only: flux_point_t
    use milca_flux_line, only: line_bundle
    use milca_ec_waves, only: ec_point_t, ec_wave_t, ec_ray_t, ec_trace, ec_trace_tangent, &
        ec_rate, ec_refract, ec_solve_transposed, ec_vector_y, ec_polarisation, ec_across, &
        EC_O_MODE, EC_X_MODE, EC_OK, &
        EC_MISSED, EC_RESONANCE, EC_STATE
    use milca_ec_deposition, only: ec_flux_medium_t, ec_beam_t, ec_enter, ec_deposit, &
        ec_directions, EC_PARAMETERS
    use milca_ec_wave_leaves, only: ec_reflection, ec_reflection_jvp, ec_reflection_mean, &
        ec_reflection_mean_jvp, ec_impedance, ec_impedance_jvp
    implicit none
    private
    public :: ec_wall_t, ec_passes_t, ec_background_t
    public :: ec_multipass, ec_background, ec_reflect, ec_wall_absorption

    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp, mu0 = 1.25663706127e-6_dp

    type :: ec_wall_t
        type(edge_mesh_t) :: mesh
        real(dp) :: resistivity = 0 !! [ohm m], absorption of a smooth metal
        real(dp) :: loss = 0 !! Further fraction lost at every reflection: ports, absorbers
        !> The wall returns the mode that hits it, as mirrors with a polarising grating do
        logical :: keep_mode = .false.
        !> Rough wall: direction by the cosine law and no polarisation, by random numbers
        logical :: diffuse = .false.
    end type ec_wall_t

    !> Fractions of the launched power. absorbed(k) is that of pass k, wall(k) of the reflection
    !> after it, and sum(absorbed) + sum(wall) + hybrid + left = 1. left is what remains after the
    !> last pass or in branches below the smallest power, hybrid reaches the upper hybrid layer.
    type :: ec_passes_t
        real(dp), allocatable :: power(:) !! in every shell, from the passes
        real(dp), allocatable :: absorbed(:), wall(:)
        real(dp) :: hybrid = 0, hybrid_rho = 0, left = 0
        real(dp) :: mean = 0, width = 0 !! of rho over the absorbed power
        !> Every way through the plasma: pass, mode, power before it, optical depth, start [m] and
        !> direction of the line in front of it
        real(dp), allocatable :: branch(:, :)
        !> Derivatives of the absorbed fraction, int rho dP, int rho^2 dP and left
        real(dp) :: derivative(4, EC_PARAMETERS) = 0
    end type ec_passes_t

    !> Isotropic waves without polarisation around the plasma
    type :: ec_background_t
        real(dp) :: crossing = 0 !! absorbed fraction of what enters the surface of the plasma
        real(dp) :: crossing_error = 0
        real(dp) :: wall = 0 !! absorbed fraction of what hits the wall
        real(dp) :: plasma_area = 0, wall_area = 0 !! [m^2]
        real(dp) :: path = 0 !! mean length of the rays in vacuum [m]
        real(dp) :: plasma = 0 !! share of the plasma in the power of the background
        real(dp) :: hybrid = 0 !! share that reaches the upper hybrid layer, the wall has the rest
        real(dp), allocatable :: power(:) !! that share in every shell
    end type ec_background_t

    type :: work_t
        type(ec_flux_medium_t), pointer :: medium => null()
        type(ec_wall_t), pointer :: wall => null()
        type(ec_wave_t) :: wave
        real(dp), allocatable :: edges(:), dscale(:, :), share(:)
        real(dp) :: cut = 0, reach = 0
        integer :: passes = 1, np = 0
        type(rng_t) :: rng
        type(ec_passes_t) :: sum
        real(dp) :: first = 0, second = 0
    end type work_t
contains
    subroutine ec_multipass(medium, beam, wall, edges, passes, cut, result, purity, gradient)
        !! The beam over up to `passes` passes. Branches below the fraction cut of the launched
        !! power end. purity is the launched fraction in beam%wave%mode, the rest is in the other.
        type(ec_flux_medium_t), intent(in), target :: medium
        type(ec_beam_t), intent(in) :: beam
        type(ec_wall_t), intent(in), target :: wall
        real(dp), intent(in) :: edges(:), cut
        integer, intent(in) :: passes
        type(ec_passes_t), intent(out) :: result
        real(dp), intent(in), optional :: purity
        logical, intent(in), optional :: gradient
        type(work_t), allocatable :: work(:)
        real(dp), allocatable :: weight(:), x0(:, :), d0(:, :), dx(:, :), dd(:, :), dscale(:, :)
        complex(dp), allocatable :: de(:, :)
        type(fortnum_status_t) :: seeded
        real(dp) :: shares(2), total
        integer :: k, n, np
        shares = 1
        if (present(purity)) shares = [purity, 1 - purity]
        if (.not. present(purity)) shares(2) = 0
        if (beam%wave%mode == EC_X_MODE) shares = shares([2, 1])
        np = 0
        if (present(gradient)) np = merge(EC_PARAMETERS, 0, gradient .and. .not. wall%diffuse)
        call line_bundle(beam%position, beam%direction, beam%radius, beam%focus, beam%rings, &
            beam%spokes, weight, x0, d0)
        n = size(weight)
        allocate (work(n))
        !$omp parallel do default(none) schedule(dynamic) private(k, dx, dd, dscale, de, seeded) &
        !$omp shared(n, work, medium, wall, beam, edges, passes, cut, np, shares, weight, x0, d0)
        do k = 1, n
            associate (w => work(k))
                w%medium => medium; w%wall => wall; w%wave = beam%wave
                w%edges = edges; w%passes = passes; w%np = np
                w%cut = cut/max(weight(k), tiny(1.0_dp))
                w%reach = 2*norm2(maxval(maxval(wall%mesh%v, 3), 2) - minval(minval( &
                    wall%mesh%v, 3), 2)) + norm2(x0(:, k))
                allocate (w%share(size(edges) - 1), w%sum%power(size(edges) - 1), &
                    w%sum%absorbed(passes), w%sum%wall(passes), source=0.0_dp)
                allocate (w%sum%branch(10, 0))
                call rng_seed(w%rng, int(k, int64), seeded)
                call ec_directions(beam%position, x0(:, k), d0(:, k), dx, dd, dscale)
                dx = dx(:, :np); dd = dd(:, :np); w%dscale = dscale(:, :np)
                allocate (de(3, np), source=(0.0_dp, 0.0_dp))
                call follow(w, x0(:, k), d0(:, k), [(0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp), &
                    (0.0_dp, 0.0_dp)], 1.0_dp, 1, beam%wave%mode, dx, dd, de, &
                    spread(0.0_dp, 1, np), shares)
                deallocate (de)
            end associate
        end do
        !$omp end parallel do
        allocate (result%power(size(edges) - 1), result%absorbed(passes), result%wall(passes), &
            source=0.0_dp)
        allocate (result%branch(10, 0))
        do k = 1, n
            associate (s => work(k)%sum, r => result, w => weight(k))
                r%power = r%power + w*s%power; r%absorbed = r%absorbed + w*s%absorbed
                r%wall = r%wall + w*s%wall; r%hybrid = r%hybrid + w*s%hybrid
                r%hybrid_rho = r%hybrid_rho + w*s%hybrid_rho; r%left = r%left + w*s%left
                r%mean = r%mean + w*work(k)%first; r%width = r%width + w*work(k)%second
                r%derivative = r%derivative + w*s%derivative
                s%branch(3, :) = w*s%branch(3, :)
                r%branch = reshape([r%branch, s%branch], [10, size(r%branch, 2) &
                    + size(s%branch, 2)])
            end associate
        end do
        total = sum(result%absorbed)
        if (result%hybrid > 0) result%hybrid_rho = result%hybrid_rho/result%hybrid
        if (total > 0) then
            result%mean = result%mean/total
            result%width = sqrt(max(result%width/total - result%mean**2, 0.0_dp))
        end if
    end subroutine ec_multipass

    recursive subroutine follow(w, x_in, d_in, e_in, weight, pass_in, source, dx_in, dd_in, de_in, &
            dw_in, launched)
        ! The wave of the power `weight` from x_in along d_in with the field e_in through vacuum to
        ! the next reflection or entry, and every branch that follows from it. source is the mode
        ! that left the plasma with e_in, e_in = 0 a wave without polarisation. The tangents dx, dd,
        ! de and dw belong to the parameters of milca_ec_deposition.
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: x_in(3), d_in(3), weight, dx_in(:, :), dd_in(:, :), dw_in(:)
        complex(dp), intent(in) :: e_in(3), de_in(:, :)
        integer, intent(in) :: pass_in, source
        real(dp), intent(in), optional :: launched(2)
        type(ec_wave_t) :: wave
        type(ec_ray_t) :: ray
        type(ec_point_t) :: point
        real(dp) :: x(3), d(3), p, far, near, z0(EC_STATE, 2), share(2), fraction
        real(dp) :: dx(3, size(dw_in)), dd(3, size(dw_in)), dw(size(dw_in)), dshare(size(dw_in), 2)
        real(dp) :: dz0(EC_STATE, size(dw_in), 2), dp_mode(size(dw_in)), out(3), direction(3)
        real(dp) :: dout(3, size(dw_in)), ddir(3, size(dw_in)), decay, u, tau
        real(dp), allocatable :: dz(:, :)
        complex(dp) :: e(3), de(3, size(dw_in)), field(3), dfield(3, size(dw_in))
        integer :: pass, status(2), triangle, mode, last, kept
        logical :: first
        x = x_in; d = d_in; e = e_in; p = weight; pass = pass_in
        dx = dx_in; dd = dd_in; de = de_in; dw = dw_in
        kept = 0; first = present(launched)
        do
            if (pass > w%passes .or. p < w%cut) then
                call leave(p, dw)
                return
            end if
            call mesh_segment_hit(w%wall%mesh, x + 1.0e-7_dp*d, x + w%reach*d, far, triangle)
            far = merge(1.0e-7_dp + far*(w%reach - 1.0e-7_dp), huge(1.0_dp), triangle > 0)
            do mode = 1, 2
                wave = w%wave; wave%mode = mode
                call ec_enter(w%medium, wave, x + 1.0e-7_dp*d, d, z0(:, mode), status(mode), &
                    dx, dd, w%dscale, dz0(:, :, mode))
            end do
            near = huge(1.0_dp)
            if (status(1) /= EC_MISSED) then
                call w%medium%evaluate(z0(1:3, 1), point)
                near = dot_product(point%x - x, d)
            end if
            ! The launched beam comes through a port if the launcher is outside of the wall
            if (near < far .or. (first .and. near < huge(1.0_dp))) exit
            if (triangle == 0) then ! a gap in the wall
                call leave(p, dw)
                return
            end if
            call reflect(far, triangle)
        end do
        if (first) then
            share = launched; dshare = 0
        else if (kept > 0) then
            share = 0; share(kept) = 1; dshare = 0
        else
            call split()
        end if
        if (w%wall%diffuse .and. .not. first) then
            call rng_uniform(w%rng, u)
            share = [merge(1.0_dp, 0.0_dp, u < share(1)), merge(0.0_dp, 1.0_dp, u < share(1))]
        end if
        do mode = 1, 2
            fraction = p*share(mode); dp_mode = dw*share(mode) + p*dshare(:, mode)
            if (.not. fraction > 0) cycle
            if (fraction < w%cut) then
                call leave(fraction, dp_mode)
                cycle
            end if
            wave = w%wave; wave%mode = mode
            if (status(mode) /= EC_OK) then
                ! The edge is denser than the cut-off and reflects the wave like a mirror
                dz0(4:6, :, mode) = dd
                call to_vacuum([z0(1:3, mode), d], dz0(1:6, :, mode))
                call follow(w, out, direction, field, fraction, pass, mode, dout, ddir, dfield, &
                    dp_mode)
                cycle
            end if
            call ec_trace(w%medium, wave, z0(1:3, mode), z0(4:6, mode), ray)
            last = size(ray%t)
            tau = ray%z(7, last); decay = exp(-tau)
            w%sum%branch = reshape([w%sum%branch, real(pass, dp), real(mode, dp), fraction, tau, &
                x, d], [10, size(w%sum%branch, 2) + 1])
            call ec_deposit(ray, w%edges, w%share)
            w%sum%power = w%sum%power + fraction*w%share
            w%sum%absorbed(pass) = w%sum%absorbed(pass) + fraction*(1 - decay)
            w%first = w%first + fraction*ray%z(8, last)
            w%second = w%second + fraction*ray%z(9, last)
            allocate (dz(EC_STATE, w%np), source=0.0_dp)
            if (w%np > 0) then
                deallocate (dz)
                call ec_trace_tangent(w%medium, wave, ray, dz0(:, :, mode), w%dscale, dz)
                associate (s => w%sum%derivative)
                    s(1, :) = s(1, :) + dp_mode*(1 - decay) + fraction*decay*dz(7, :)
                    s(2, :) = s(2, :) + dp_mode*ray%z(8, last) + fraction*dz(8, :)
                    s(3, :) = s(3, :) + dp_mode*ray%z(9, last) + fraction*dz(9, :)
                end associate
                dp_mode = decay*(dp_mode - fraction*dz(7, :))
            end if
            fraction = fraction*decay
            if (ray%status == EC_RESONANCE) then
                w%sum%hybrid = w%sum%hybrid + fraction
                w%sum%hybrid_rho = w%sum%hybrid_rho + fraction*norm2(ray%z(1:2, last))
            else if (ray%status /= EC_OK .or. fraction < w%cut) then
                call leave(fraction, dp_mode)
            else
                if (w%np > 0) call stop_at_edge(wave, ray%z(:, last), dz)
                call to_vacuum(ray%z(1:6, last), dz(1:6, :))
                call follow(w, out, direction, field, fraction, pass, mode, dout, ddir, dfield, &
                    dp_mode)
            end if
            deallocate (dz)
        end do
    contains
        subroutine leave(power, slope)
            real(dp), intent(in) :: power, slope(:)
            w%sum%left = w%sum%left + power
            if (w%np > 0) w%sum%derivative(4, :) = w%sum%derivative(4, :) + slope
        end subroutine leave

        subroutine reflect(length, hit)
            ! At the wall, the end of a pass
            real(dp), intent(in) :: length
            integer, intent(in) :: hit
            real(dp) :: n(3), kept_power, change, r, dr, turn(3), a, b
            complex(dp) :: e0(3)
            integer :: k
            n = w%wall%mesh%normal(:, hit)
            if (dot_product(n, d) > 0) n = -n
            do k = 1, w%np
                dx(:, k) = dx(:, k) + length*dd(:, k)
                dx(:, k) = dx(:, k) - d*dot_product(n, dx(:, k))/dot_product(n, d)
            end do
            x = x + length*d
            e0 = e
            call ec_impedance(w%wave%frequency, w%wall%resistivity, mu0, light, r)
            call ec_reflect(e0, d, n, (1, -1)*r, e, kept_power)
            kept_power = kept_power*(1 - w%wall%loss)
            do k = 1, w%np
                dr = 0
                if (r > 0) call ec_impedance_jvp(w%wave%frequency, w%wall%resistivity, mu0, light, &
                    w%wave%frequency*w%dscale(1, k), 0.0_dp, 0.0_dp, 0.0_dp, dr)
                turn = dd(:, k) - d*dot_product(d, dd(:, k))
                call reflect_change(e0, d, n, (1, -1)*r, de(:, k), turn, (1, -1)*dr, change)
                dw(k) = dw(k)*kept_power + p*(1 - w%wall%loss)*change
                dd(:, k) = dd(:, k) - 2*n*dot_product(n, dd(:, k))
            end do
            d = unit(d - 2*n*dot_product(n, d))
            if (w%wall%diffuse) then
                call rng_uniform(w%rng, a); call rng_uniform(w%rng, b)
                d = about(n, sqrt(a), 2*pi*b)
                e = 0
            end if
            w%sum%wall(pass) = w%sum%wall(pass) + p*(1 - kept_power)
            p = p*kept_power
            pass = pass + 1
            kept = merge(source, 0, w%wall%keep_mode .and. .not. first)
            first = .false.
        end subroutine reflect

        subroutine split()
            ! Shares of both modes in the field e and their derivatives
            real(dp), parameter :: h = 1.0e-6_dp
            type(ec_point_t) :: q
            real(dp) :: up(2), down(2), hs
            integer :: k
            share = shares_of(e, d, ec_vector_y(point, w%wave))
            do k = 1, w%np
                hs = h/max(norm2(dd(:, k)) + norm2(abs(de(:, k))) + norm2(dz0(1:3, k, 1)), 1.0_dp)
                call w%medium%evaluate(around(z0(1:3, 1) + hs*dz0(1:3, k, 1)), q)
                up = shares_of(e + hs*de(:, k), unit(d + hs*dd(:, k)), ec_vector_y(q, w%wave) &
                    *exp(hs*(w%dscale(4, k) - w%dscale(1, k))))
                call w%medium%evaluate(around(z0(1:3, 1) - hs*dz0(1:3, k, 1)), q)
                down = shares_of(e - hs*de(:, k), unit(d - hs*dd(:, k)), ec_vector_y(q, w%wave) &
                    *exp(-hs*(w%dscale(4, k) - w%dscale(1, k))))
                dshare(k, :) = (up - down)/(2*hs)
            end do
        end subroutine split

        subroutine to_vacuum(z, dzed)
            ! Position, direction and field behind the edge for the state z = (y, N) at the edge
            real(dp), intent(in) :: z(6), dzed(:, :)
            real(dp), parameter :: h = 1.0e-6_dp
            real(dp) :: xu(3), xd(3), du(3), dn(3), hs
            complex(dp) :: eu(3), en(3)
            integer :: k
            call behind(z, 0.0_dp, out, direction, field)
            do k = 1, w%np
                hs = h/max(norm2(dzed(:, k)), 1.0_dp)
                call behind([around(z(:3) + hs*dzed(:3, k)), z(4:) + hs*dzed(4:, k)], &
                    hs*(w%dscale(4, k) - w%dscale(1, k)), xu, du, eu)
                call behind([around(z(:3) - hs*dzed(:3, k)), z(4:) - hs*dzed(4:, k)], &
                    -hs*(w%dscale(4, k) - w%dscale(1, k)), xd, dn, en)
                dout(:, k) = (xu - xd)/(2*hs); ddir(:, k) = (du - dn)/(2*hs)
                dfield(:, k) = (eu - en)/(2*hs)
            end do
        end subroutine to_vacuum

        subroutine behind(z, scale, position, way, e_mode)
            real(dp), intent(in) :: z(6), scale
            real(dp), intent(out) :: position(3), way(3)
            complex(dp), intent(out) :: e_mode(3)
            type(ec_point_t) :: q
            real(dp) :: n(3), along(3)
            call w%medium%evaluate(z(:3), q)
            n = unit(ec_solve_transposed(q%xy, [z(1), z(2), 0.0_dp]))
            along = z(4:) - n*dot_product(n, z(4:))
            way = unit(along + n*sqrt(max(1 - sum(along**2), 0.0_dp)))
            position = q%x
            e_mode = ec_polarisation(mode, way, ec_vector_y(q, w%wave)*exp(scale))
        end subroutine behind

        subroutine stop_at_edge(wave_, z, dzed)
            ! From the derivative at a fixed ray parameter to that on the edge rho = 1
            type(ec_wave_t), intent(in) :: wave_
            real(dp), intent(in) :: z(:)
            real(dp), intent(inout) :: dzed(:, :)
            real(dp) :: rate(EC_STATE), dt
            integer :: k
            call ec_rate(w%medium, wave_, z, rate)
            do k = 1, size(dzed, 2)
                dt = -dot_product(z(:2), dzed(:2, k))/dot_product(z(:2), rate(:2))
                dzed(:, k) = dzed(:, k) + dt*rate
            end do
        end subroutine stop_at_edge

        pure function around(y) result(v)
            ! Back on the edge, off which a tangential step is only to second order
            real(dp), intent(in) :: y(3)
            real(dp) :: v(3)
            v = [y(:2)/norm2(y(:2)), y(3)]
        end function around
    end subroutine follow
    function shares_of(e, d, y) result(share)
        ! Powers of the O and the X mode in a field across d, 1/2 each without polarisation
        complex(dp), intent(in) :: e(3)
        real(dp), intent(in) :: d(3), y(3)
        real(dp) :: share(2), total
        total = sum(abs(e)**2)
        share = 0.5_dp
        if (.not. total > 0) return
        share(1) = abs(dot_product(ec_polarisation(EC_O_MODE, d, y), e))**2
        share(2) = abs(dot_product(ec_polarisation(EC_X_MODE, d, y), e))**2
        share = share/sum(share)
    end function shares_of

    subroutine ec_reflect(e, d, n, zeta, reflected, power)
        !! Field and remaining power of a wave of the direction d and the field e behind a plane with
        !! the unit normal n and the surface impedance zeta over that of vacuum. The reflected field
        !! has the norm 1 and is 0 for a wave without polarisation, e = 0.
        complex(dp), intent(in) :: e(3), zeta
        real(dp), intent(in) :: d(3), n(3)
        complex(dp), intent(out) :: reflected(3)
        real(dp), intent(out) :: power
        real(dp) :: m(3), r(3), i(3)
        ! towards the wave
        m = -sign(1.0_dp, dot_product(d, n))*n
        if (.not. norm2(abs(e)) > 0) then
            reflected = 0
            call ec_reflection_mean(-dot_product(d, m), real(zeta), aimag(zeta), power)
            return
        end if
        call ec_reflection(real(e(1)), real(e(2)), real(e(3)), aimag(e(1)), aimag(e(2)), aimag(e(3)), &
            d(1), d(2), d(3), m(1), m(2), m(3), real(zeta), aimag(zeta), r(1), r(2), r(3), i(1), i(2), &
            i(3), power)
        reflected = cmplx(r, i, dp)
    end subroutine ec_reflect

    subroutine reflect_change(e, d, n, zeta, de, dd, dzeta, dpower)
        ! Derivatives of ec_reflect at a fixed plane, d n < 0. de: of the field before, then behind it
        complex(dp), intent(in) :: e(3), zeta, dzeta
        real(dp), intent(in) :: d(3), n(3), dd(3)
        complex(dp), intent(inout) :: de(3)
        real(dp), intent(out) :: dpower
        real(dp) :: r(3), i(3)
        if (.not. norm2(abs(e)) > 0) then
            de = 0
            call ec_reflection_mean_jvp(-dot_product(d, n), real(zeta), aimag(zeta), &
                -dot_product(dd, n), real(dzeta), aimag(dzeta), dpower)
            return
        end if
        call ec_reflection_jvp(real(e(1)), real(e(2)), real(e(3)), aimag(e(1)), aimag(e(2)), &
            aimag(e(3)), d(1), d(2), d(3), n(1), n(2), n(3), real(zeta), aimag(zeta), real(de(1)), &
            real(de(2)), real(de(3)), aimag(de(1)), aimag(de(2)), aimag(de(3)), dd(1), dd(2), dd(3), &
            0.0_dp, 0.0_dp, 0.0_dp, real(dzeta), aimag(dzeta), r(1), r(2), r(3), i(1), i(2), i(3), dpower)
        de = cmplx(r, i, dp)
    end subroutine reflect_change

    real(dp) function ec_wall_absorption(wall, frequency) result(mean)
        !! Absorbed fraction of isotropic waves without polarisation: 2 int c dc of the absorption at
        !! the cosine c of incidence. A good conductor has 16 Re(zeta)/3.
        type(ec_wall_t), intent(in) :: wall
        real(dp), intent(in) :: frequency
        integer, parameter :: n = 20000
        real(dp) :: c, power, r
        integer :: i
        call ec_impedance(frequency, wall%resistivity, mu0, light, r)
        mean = 0
        do i = 1, n
            c = ((i - 0.5_dp)/n)**2
            call ec_reflection_mean(c, r, -r, power)
            mean = mean + 2*c*(1 - power*(1 - wall%loss))*2*((i - 0.5_dp)/n)/n
        end do
    end function ec_wall_absorption

    subroutine ec_background(medium, wave, wall, edges, rays, result)
        !! Isotropic waves of both modes around the plasma: the plasma, its upper hybrid layer and the
        !! wall take the shares area times absorbed fraction. The rays start on the plasma by the cosine law.
        type(ec_flux_medium_t), intent(in) :: medium
        type(ec_wave_t), intent(in) :: wave
        type(ec_wall_t), intent(in) :: wall
        real(dp), intent(in) :: edges(:)
        integer, intent(in) :: rays
        type(ec_background_t), intent(out) :: result
        real(dp), parameter :: root = 1.1673039782614187_dp ! of x^5 = x + 1, for 4 dimensions
        type(flux_point_t) :: p
        type(ec_point_t) :: point
        type(ec_wave_t) :: mine
        type(ec_ray_t) :: ray
        real(dp) :: u(4), n(3), d(3), area, y(3), n_in(3), taken, hybrid, lengths
        real(dp) :: share(size(edges) - 1), total(7), power(size(edges) - 1)
        integer :: i, mode, status, last
        total = 0; power = 0
        !$omp parallel do default(none) schedule(dynamic) reduction(+:total, power) &
        !$omp shared(medium, wave, edges, rays) private(i, u, p, n, d, area, y, point, mine, mode, &
        !$omp n_in, status, ray, last, share, taken, hybrid, lengths)
        do i = 1, rays
            u = [(modulo(0.5_dp + i/root**mode, 1.0_dp), mode=1, 4)]
            call medium%chart%evaluate(1.0_dp, 2*pi*u(1), 2*pi*u(2)/medium%nfp, p)
            n = cross(p%xu(:, 2), p%xu(:, 3))
            area = norm2(n)
            n = -sign(1.0_dp, dot_product(n, p%xu(:, 1)))*n/area
            d = about(n, sqrt(u(3)), 2*pi*u(4))
            y = [cos(2*pi*u(1)), sin(2*pi*u(1)), 2*pi*u(2)/medium%nfp]
            call medium%evaluate(y, point)
            taken = 0; hybrid = 0; lengths = 0
            do mode = 1, 2
                mine = wave; mine%mode = mode
                call ec_refract(mine, point, n, d, n_in, status)
                if (status /= EC_OK) cycle
                call ec_trace(medium, mine, y, n_in, ray)
                last = size(ray%t)
                call ec_deposit(ray, edges, share)
                power = power + area*share/2
                taken = taken + (1 - exp(-ray%z(7, last)))/2
                lengths = lengths + ray%t(last) ! half the length, for two modes
                if (ray%status == EC_RESONANCE) hybrid = hybrid + exp(-ray%z(7, last))/2
            end do
            total = total + area*[1.0_dp, taken, lengths, area, area*taken, area*taken**2, hybrid]
        end do
        !$omp end parallel do
        result%plasma_area = (2*pi)**2*total(1)/rays
        result%crossing = total(2)/total(1); result%path = total(3)/total(1)
        associate (a => result%crossing)
            result%crossing_error = sqrt(max(total(6) - 2*a*total(5) + a**2*total(4), 0.0_dp)) &
                /total(1)
        end associate
        result%wall_area = sum(wall%mesh%area)
        result%wall = ec_wall_absorption(wall, wave%frequency)
        associate (taken_ => result%plasma_area*[result%crossing, total(7)/total(1)])
            result%plasma = taken_(1)/max(sum(taken_) + result%wall_area*result%wall, tiny(1.0_dp))
            result%hybrid = taken_(2)/max(sum(taken_) + result%wall_area*result%wall, tiny(1.0_dp))
        end associate
        result%power = 0*power
        if (total(2) > 0) result%power = result%plasma*power/total(2)
    end subroutine ec_background

    pure function unit(a) result(b)
        real(dp), intent(in) :: a(3)
        real(dp) :: b(3)
        b = a/norm2(a)
    end function unit

    pure function about(n, c, angle) result(d)
        ! Unit vector at the cosine c to n
        real(dp), intent(in) :: n(3), c, angle
        real(dp) :: d(3), e(3)
        e = ec_across(n)
        d = unit(c*n + sqrt(max(1 - c**2, 0.0_dp))*(cos(angle)*e + sin(angle)*cross(n, e)))
    end function about

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_ec_passes
