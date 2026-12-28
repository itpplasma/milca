!> Monte Carlo of ions and electrons on resolved drift orbits around a magnetic island, against
!! milca_dk_island for the same potential (docs/island-kinetics.md#independent-calculation).
!! Reads &island and &orbits from the standard input.
!!
!! A marker carries its deviation w from the Maxwellian with the far gradient, f = F (1 + A x + w).
!! Between two instants the bounce motion in eta keeps lambda exactly, the canonical momentum p
!! changes only by the island and the potential, and collisions scatter the pitch at a fixed place.
!! Nothing is averaged over the orbit and there is no grid in p, xi or lambda. The flows that
!! collisions restore come from the markers themselves.
program island_orbits
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_quadrature, only: gauss_gen_laguerre
    use fortnum_rng, only: rng_t, rng_uniform
    use milca_dk_collop, only: collop_deflection
    use milca_dk_island, only: island_field_t, island_plasma_t, island_grid_t, island_response_t, &
        island_response, wide_island
    use milca_edge_impurity_mc, only: marker_rng
    use omp_lib, only: omp_get_wtime
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: speeds = 4, flows = 3, waves = 5 !! 1, cos, sin, cos 2, sin 2
    type :: marker_t
        real(dp) :: p = 0, xi = 0, eta = 0, zeta = 0, w = 0
        integer :: speed = 1
        type(rng_t) :: rng
    end type marker_t
    real(dp) :: eps, collisionality, gyroradius, half, diffusion, reach, speed
    integer :: m
    logical :: potential
    type(island_grid_t) :: grid
    namelist /island/ eps, collisionality, gyroradius, half, diffusion, m, potential, reach, &
        speed, grid
    integer :: markers, seed, steps, exchange, bins
    real(dp) :: settle, measure !! times in 1/(m |L|)
    namelist /orbits/ markers, seed, steps, exchange, bins, settle, measure
    type(island_field_t) :: field
    type(island_plasma_t) :: plasma
    type(island_response_t) :: dk
    type(marker_t), allocatable :: z(:)
    real(dp) :: v(speeds), share(speeds), volume, mean_b, poly(flows, flows), angle, b, start
    real(dp), allocatable :: ion_flow(:, :, :), restored(:, :, :), profile(:, :, :, :)
    integer, parameter :: batches = 10 !! of the time of the measurement, for its error
    real(dp) :: lost(2), far(2), error(2)
    integer :: i, k, status
    eps = 0.1_dp; collisionality = 1e-3_dp; gyroradius = 3e-3_dp; half = 3e-3_dp
    diffusion = 1e-2_dp
    m = 2; potential = .true.; reach = 6; speed = 60.7_dp; grid = island_grid_t()
    markers = 1000; seed = 1; steps = 40; exchange = 200; bins = 60; settle = 100; measure = 100
    read (*, nml=island)
    read (*, nml=orbits)
    allocate (field%cosine(0:12), field%sine(0:12), field%slope_cosine(0:12), &
        field%slope_sine(0:12), source=0.0_dp)
    do i = 1, 200
        angle = 2*pi*i/200; b = 1/(1 + eps*cos(angle))
        do k = 0, 12
            field%cosine(k) = field%cosine(k) + merge(1, 2, k == 0)*cos(k*angle)/200*b
        end do
    end do
    plasma = island_plasma_t(shear=-half, m=m, ion_radius=gyroradius/half, density=-half, &
        ion_temperature=-half, electron_temperature=-half, speed=speed)
    plasma%electron_radius = -plasma%ion_radius/plasma%speed
    plasma%ii = collisionality*eps**1.5_dp; plasma%ee = plasma%ii; plasma%ei = plasma%ii
    plasma%diffusion = diffusion*m*half
    start = omp_get_wtime()
    call island_response(field, plasma, grid, dk, status)
    print '(a, i3, es9.1, 4f9.4, f8.1)', 'solver', status, dk%residual, &
        sum(inside(dk%current(:, 2, :)))/(wide_island*sum(dk%far)), &
        inside(dk%current(:, 2, :))/(wide_island*sum(dk%far)), dk%far(1)/sum(dk%far), &
        omp_get_wtime() - start
    if (.not. potential) dk%potential = 0
    call gauss_gen_laguerre(speeds, 0.5_dp, v, share)
    v = sqrt(v); share = share*2/sqrt(pi)
    call flow_basis()
    allocate (ion_flow(bins, flows, waves), restored(bins, flows, waves), source=0.0_dp)
    allocate (profile(bins, waves, 2, 2), source=0.0_dp)
    call follow(1)
    call follow(2)
    print '(a, 8f9.4)', 'markers', sum(lost)/(wide_island*sum(dk%far)), &
        lost/(wide_island*sum(dk%far)), error/abs(wide_island*sum(dk%far)), far/sum(dk%far)
    print '(a)', '# x, density and current of ions and electrons: 1, cos xi of markers, solver'
    do i = 1, bins
        angle = reach*((2*i - 1)/real(bins, dp) - 1)
        print '(a, f8.3, 16es12.4)', 'x', angle, ([profile(i, 1:2, k, 1)/half, &
            at(dk%density(:, 1:2, k)), profile(i, 1:2, k, 2)/sum(dk%far), &
            at(dk%current(:, 1:2, k))*half/sum(dk%far)], k=1, 2)
    end do
contains
    function inside(f)
        ! Integral over the inner half of the box and mean over xi with cos xi
        real(dp), intent(in) :: f(lbound(dk%x, 1):, :)
        real(dp) :: inside(2)
        integer, parameter :: n = 2000
        integer :: j
        inside = 0
        do j = 1, n
            angle = reach/2*((2*j - 1)/real(n, dp) - 1)
            inside = inside + at(f)*half*reach/n/2
        end do
    end function inside

    function at(f)
        ! Solver at x = angle, per half-width of the gradient
        real(dp), intent(in) :: f(lbound(dk%x, 1):, :)
        real(dp) :: at(2), h
        integer :: j
        j = lbound(dk%x, 1)
        do while (dk%x(j + 1) < angle .and. j < ubound(dk%x, 1) - 1)
            j = j + 1
        end do
        h = (angle - dk%x(j))/(dk%x(j + 1) - dk%x(j))
        at = ((1 - h)*f(j, :) + h*f(j + 1, :))/half
    end function at

    pure subroutine strength(eta, b, slope)
        real(dp), intent(in) :: eta
        real(dp), intent(out) :: b, slope
        b = 1/(1 + eps*cos(eta))
        slope = eps*sin(eta)*b**2
    end subroutine strength

    subroutine flow_basis()
        ! Polynomials in b/mean - 1, orthonormal in the mean of d eta/b^2
        integer, parameter :: n = 400
        real(dp) :: f(n, flows), b(n), s
        integer :: j, a, c
        do j = 1, n
            call strength(2*pi*j/n, b(j), s)
        end do
        mean_b = sum(b)/n; volume = sum(1/b**2)/n; poly = 0
        do a = 1, flows
            poly(a, a) = 1
            do c = 1, a - 1
                f(:, a) = (b/mean_b - 1)**(a - 1)
                poly(:, a) = poly(:, a) - sum(f(:, a)*f(:, c)/b**2)/n*poly(:, c)
            end do
            f(:, a) = matmul(spread(b/mean_b - 1, 2, flows)**spread([0, 1, 2], 1, n), poly(:, a))
            s = sqrt(sum(f(:, a)**2/b**2)/n)
            f(:, a) = f(:, a)/s; poly(:, a) = poly(:, a)/s
        end do
    end subroutine flow_basis

    pure function basis(b) result(f)
        real(dp), intent(in) :: b
        real(dp) :: f(flows), y
        y = b/mean_b - 1
        f = poly(1, :) + y*(poly(2, :) + y*poly(3, :))
    end function basis

    pure function wave(xi) result(e)
        real(dp), intent(in) :: xi
        real(dp) :: e(waves)
        e(1) = 1; e(2) = cos(xi); e(3) = sin(xi); e(4) = 2*e(2)**2 - 1; e(5) = 2*e(2)*e(3)
    end function wave

    subroutine field_of_potential(x, xi, factor, phi_x, phi_xi)
        ! Slopes of the piecewise linear potential in the units of the species
        real(dp), intent(in) :: x, xi, factor
        real(dp), intent(out) :: phi_x, phi_xi
        real(dp) :: h, c, s, cc, ss, t, f0, f1, g0, g1
        integer :: j, k, low, high
        phi_x = 0; phi_xi = 0
        if (.not. potential) return
        low = lbound(dk%x, 1); high = ubound(dk%x, 1)
        if (x <= dk%x(low) .or. x >= dk%x(high)) return
        do while (high - low > 1)
            j = (low + high)/2
            if (dk%x(j) <= x) then
                low = j
            else
                high = j
            end if
        end do
        h = dk%x(low + 1) - dk%x(low)
        t = (x - dk%x(low))/h
        phi_x = (dk%potential(low + 1, 1) - dk%potential(low, 1))/h
        cc = cos(xi); ss = sin(xi); c = 1; s = 0
        do k = 1, (size(dk%potential, 2) - 1)/2
            f0 = c; c = c*cc - s*ss; s = s*cc + f0*ss
            f0 = dk%potential(low, 2*k); f1 = dk%potential(low + 1, 2*k)
            g0 = dk%potential(low, 2*k + 1); g1 = dk%potential(low + 1, 2*k + 1)
            phi_x = phi_x + ((f1 - f0)*c + (g1 - g0)*s)/h
            phi_xi = phi_xi + k*(((1 - t)*g0 + t*g1)*c - ((1 - t)*f0 + t*f1)*s)
        end do
        phi_x = factor*phi_x; phi_xi = factor*phi_xi
    end subroutine field_of_potential

    subroutine follow(kind)
        integer, intent(in) :: kind
        real(dp) :: radius, factor, d, self(speeds), rate(speeds), gradient(speeds), dt(speeds)
        real(dp) :: strengthened, edge(speeds), norm
        real(dp) :: sums(bins, flows, waves), tally(bins, waves, 2)
        real(dp) :: ends(speeds, 2), y, w, span, project, part
        real(dp) :: moment(bins, flows, waves), sign, x, s, b, slope
        real(dp) :: batch(0:batches - 1), e(waves), f(flows), clock, scale
        real(dp) :: averaged(bins, flows, waves)
        integer :: n, i, j, k, c, block, blocks, settled, iv
        n = markers
        sign = merge(1.0_dp, -plasma%speed, kind == 1)
        radius = merge(plasma%ion_radius, plasma%electron_radius, kind == 1)
        factor = merge(1.0_dp, -1.0_dp, kind == 1)
        d = plasma%diffusion/merge(1.0_dp, plasma%speed, kind == 1)
        self = merge(plasma%ii, plasma%ee, kind == 1)*collop_deflection(v)/v**3
        rate = self
        if (kind == 2) rate = self + plasma%ei/v**3
        gradient = plasma%density + (v**2 - 1.5_dp)*plasma%ion_temperature
        norm = 2*sum(share*self*v**2)/3
        ! One exchange takes the same time for every speed
        dt = 2*pi/(steps*v)
        span = exchange*2*pi/steps
        strengthened = plasma%m*plasma%shear
        blocks = max(1, nint((settle + measure)/(abs(strengthened)*span)))
        settled = nint(settle/(abs(strengthened)*span))
        if (allocated(z)) deallocate (z)
        allocate (z(n))
        do i = 1, n
            call marker_rng(int(seed, int64), i + kind*markers, z(i)%rng)
            z(i)%speed = 1 + mod(i, speeds)
            z(i)%p = reach*(2*draw(z(i)) - 1); z(i)%xi = 2*pi*draw(z(i))
            do
                z(i)%eta = 2*pi*draw(z(i))
                call strength(z(i)%eta, b, slope)
                if (draw(z(i)) < 1/((1 + eps)*b)**2) exit
            end do
            z(i)%zeta = 2*draw(z(i)) - 1
            ! Flat inside of half a half-width at the start, given gradient outside
            x = z(i)%p + radius*v(z(i)%speed)*z(i)%zeta/b
            z(i)%w = -gradient(z(i)%speed)*max(-0.5_dp, min(0.5_dp, x))
        end do
        restored = 0; edge = -gradient/2; tally = 0; batch = 0; averaged = 0
        clock = omp_get_wtime()
        do block = 1, blocks
            sums = 0; ends = 0; project = 0; moment = 0
            !$omp parallel do default(shared) private(i, iv, x, y, w, s, b, slope, e, f, j, &
            !$omp k, c, part) &
            !$omp reduction(+:sums, ends, project, moment, tally) schedule(static)
            do i = 1, n
                iv = z(i)%speed
                call advance(z(i), v(iv), radius, factor, strengthened, d, self(iv), rate(iv), &
                    gradient(iv), dt(iv), max(1, nint(span/dt(iv))), kind, edge(iv))
                call strength(z(i)%eta, b, slope)
                x = z(i)%p + radius*v(iv)*z(i)%zeta/b
                y = x - 2*reach*anint(x/(2*reach))
                w = z(i)%w - 2*edge(iv)*anint(x/(2*reach))
                j = cell(y)
                e = wave(z(i)%xi); f = basis(b)
                part = share(iv)*speeds*w
                do k = 1, waves
                    do c = 1, flows
                        sums(j, c, k) = sums(j, c, k) + part*self(iv)*v(iv)*z(i)%zeta*f(c)*e(k)
                        moment(j, c, k) = moment(j, c, k) + part*v(iv)*z(i)%zeta*f(c)*e(k)
                    end do
                    if (block > settled) then
                        tally(j, k, 1) = tally(j, k, 1) + part*e(k)
                        tally(j, k, 2) = tally(j, k, 2) + part*b*v(iv)*z(i)%zeta*e(k)
                    end if
                end do
                ! The outer halves of the box are too noisy for a sum over x
                if (abs(y) < reach/2) project = project + part*b*v(iv)*z(i)%zeta*e(2)
                ! Offset and slope of the outer halves. The offset without the slope is what the
                ! solution repeats with, so that the gradient far away stays the given one
                if (y < 0) w = -w
                y = abs(y)/reach - 0.75_dp
                if (y > -0.25_dp) ends(iv, :) = ends(iv, :) + w*[1.0_dp, 48*y]
            end do
            !$omp end parallel do
            ! Markers expected per bin. The flow is a running mean over a fifth of the time so far
            scale = volume*bins/real(n, dp)
            part = max(1.0_dp/block, min(1.0_dp, 5.0_dp/block))
            sums = sums*scale/norm; moment = moment*scale
            sums(:, :, 2:) = 2*sums(:, :, 2:); moment(:, :, 2:) = 2*moment(:, :, 2:)
            restored = restored + part*(sums - restored)
            edge = edge + part*((ends(:, 1) - 0.75_dp*ends(:, 2))*2*speeds/n - edge)
            if (block > settled) then
                k = (block - settled - 1)*batches/(blocks - settled)
                batch(k) = batch(k) + project
                averaged = averaged + moment
            end if
            if (mod(block, max(1, blocks/10)) == 0) &
                print '(a, i2, f7.3, 2f9.4, f8.1)', 'time', kind, &
                block/real(blocks, dp), sum(edge*share)/half, sign*2*reach*volume*sum(batch)/n &
                /max(1, block - settled)/(wide_island*sum(dk%far)), omp_get_wtime() - clock
        end do
        batch = sign*2*reach*volume*batch/n/(blocks - settled)*batches
        lost(kind) = sum(batch)/batches
        error(kind) = sqrt(sum((batch - lost(kind))**2)/(batches*(batches - 1)))
        tally(:, 2:, :) = 2*tally(:, 2:, :)
        profile(:, :, kind, 1) = tally(:, :, 1)*bins/real(n, dp)/(blocks - settled)
        profile(:, :, kind, 2) = sign*volume*tally(:, :, 2)*bins/real(n, dp)/(blocks - settled)
        far(kind) = (sum(profile(:3, 1, kind, 2)) + sum(profile(bins - 2:, 1, kind, 2)))/6
        if (kind == 1) ion_flow = averaged/(blocks - settled)/plasma%speed
    end subroutine follow

    pure integer function cell(x)
        real(dp), intent(in) :: x
        cell = min(bins, max(1, 1 + int((x/reach + 1)/2*bins)))
    end function cell

    real(dp) function draw(o)
        type(marker_t), intent(inout) :: o
        call rng_uniform(o%rng, draw)
    end function draw

    subroutine advance(o, v, radius, factor, slow, d, self, rate, gradient, dt, count, kind, edge)
        type(marker_t), intent(inout) :: o
        real(dp), intent(in) :: v, radius, factor, slow, d, self, rate, gradient, dt, edge
        integer, intent(in) :: count, kind
        real(dp) :: b, slope, s, s1, lambda, u, k(4), l(4), kick, u_self, u_other
        real(dp) :: e(waves), f(flows)
        real(dp) :: x, h, root, phi_x, phi_xi, change
        integer :: i, j, c
        h = dt/2
        call strength(o%eta, b, slope)
        s = radius*v*o%zeta/b
        ! Flows of the background change little over the steps between two exchanges
        do i = 1, count
            ! Bounce motion, d eta/dt = b v zeta, at fixed lambda
            lambda = (1 - o%zeta**2)/b
            u = b*v*o%zeta
            k(1) = u; l(1) = force(o%eta, v, lambda)
            k(2) = u + h*l(1); l(2) = force(o%eta + h*k(1), v, lambda)
            k(3) = u + h*l(2); l(3) = force(o%eta + h*k(2), v, lambda)
            k(4) = u + dt*l(3); l(4) = force(o%eta + dt*k(3), v, lambda)
            o%eta = o%eta + dt/6*(k(1) + 2*k(2) + 2*k(3) + k(4))
            u = u + dt/6*(l(1) + 2*l(2) + 2*l(3) + l(4))
            call strength(o%eta, b, slope)
            o%zeta = sign(sqrt(max(1 - lambda*b, 0.0_dp)), u)
            s1 = radius*v*o%zeta/b
            o%w = o%w - gradient*(s1 - s)
            s = s1
            ! One step of Hamilton's equations in (xi, p), symplectic for the field of the island
            call field_of_potential(o%p + s, o%xi, factor, phi_x, phi_xi)
            change = -dt*(slow*u*sin(o%xi)/4 + plasma%m*radius/2*phi_xi)
            o%p = o%p + change
            o%w = o%w - gradient*change
            o%xi = o%xi + dt*(slow*u*(o%p + s) + plasma%m*radius/2*phi_x)
            ! Collisions at a fixed place, and the flow that they restore
            x = o%p + s
            j = cell(x - 2*reach*anint(x/(2*reach)))
            e = wave(o%xi); f = basis(b); u_self = 0; u_other = 0
            do c = 1, waves
                u_self = u_self + e(c)*sum(f*restored(j, :, c))
            end do
            if (kind == 2) then
                do c = 1, waves
                    u_other = u_other + e(c)*sum(f*ion_flow(j, :, c))
                end do
            end if
            o%w = o%w + 2*dt*v*o%zeta*(self*u_self + (rate - self)*u_other)
            root = sqrt((1 - o%zeta**2)*rate*dt)
            o%zeta = o%zeta*(1 - rate*dt) + merge(root, -root, draw(o) < 0.5_dp)
            if (abs(o%zeta) > 1) o%zeta = sign(2.0_dp, o%zeta) - o%zeta
            s1 = radius*v*o%zeta/b
            kick = merge(1, -1, draw(o) < 0.5_dp)*sqrt(2*d*dt)
            o%p = o%p - (s1 - s) + kick
            s = s1
            ! Far away the solution repeats with an offset
            if (abs(o%p) > reach) then
                o%w = o%w - sign(2*edge, o%p)
                o%p = o%p - sign(2*reach, o%p)
            end if
        end do
        o%eta = modulo(o%eta, 2*pi); o%xi = modulo(o%xi, 2*pi)
    end subroutine advance

    pure real(dp) function force(eta, v, lambda)
        ! d^2 eta/dt^2
        real(dp), intent(in) :: eta, v, lambda
        real(dp) :: b, slope
        call strength(eta, b, slope)
        force = v**2*slope*b*(1 - 1.5_dp*lambda*b)
    end function force
end program island_orbits
