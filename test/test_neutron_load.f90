module neutron_load_cases
    ! Uncollided neutron load of a wall (docs/neutron-load.md) against closed forms, an independent
    ! quadrature with an independent line-of-sight test, conservation and differences.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_profile_geometry, only: volumes
    use milca_fusion_reactivity, only: maxwellian_reactivity
    use milca_fusion_reactivity_leaves, only: bosch_hale_s, dt_reactivity
    use milca_neutron_load
    use milca_edge_solovev, only: edge_solovev_t
    use milca_edge_orbit, only: orbit_space_t
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_result_t, &
        mc_point_source_t, mc_run, MC_OK, TRI_COUNT
    implicit none
    !> R = major + minor rho (cos t + helix cos(t - nfp z)), Z = minor rho (elongation sin t
    !> - helix sin(t - nfp z)), phi = z
    type, extends(flux_equilibrium_t) :: shaped_t
        real(dp) :: major = 3, minor = 1, elongation = 1, helix = 0
        integer :: nfp = 1
    contains
        procedure :: evaluate => shaped
    end type shaped_t
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), save :: ring_a, ring_theta
    public
contains
    subroutine shaped(self, rho, theta, zeta, point)
        class(shaped_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r, z, rt, zt, rr, zr, rz, zz, u, er(3), ep(3), ez(3)
        u = theta - self%nfp*zeta
        er = [cos(zeta), sin(zeta), 0.0_dp]; ep = [-sin(zeta), cos(zeta), 0.0_dp]
        ez = [0.0_dp, 0.0_dp, 1.0_dp]
        rr = self%minor*(cos(theta) + self%helix*cos(u)); r = self%major + rho*rr
        zr = self%minor*(self%elongation*sin(theta) - self%helix*sin(u)); z = rho*zr
        rt = self%minor*rho*(-sin(theta) - self%helix*sin(u))
        zt = self%minor*rho*(self%elongation*cos(theta) - self%helix*cos(u))
        rz = self%minor*rho*self%helix*self%nfp*sin(u)
        zz = self%minor*rho*self%helix*self%nfp*cos(u)
        point%x = r*er + z*ez
        point%xu(:, 1) = rr*er + zr*ez
        point%xu(:, 2) = rt*er + zt*ez
        point%xu(:, 3) = rz*er + zz*ez + r*ep
    end subroutine shaped

    subroutine check(value, limit, what)
        real(dp), intent(in) :: value, limit
        character(*), intent(in) :: what
        print '(a, es10.2, a, es10.2)', what//': ', value, ', limit', limit
        if (.not. abs(value) <= limit) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine check

    subroutine points_source(x, source)
        !! Points of equal strength, one neutron per second together
        real(dp), intent(in) :: x(:, :)
        type(neutron_source_t), intent(out) :: source
        source%rho = [1.0_dp]; source%weight = [1.0_dp]
        source%x = reshape(x, [3, size(x, 2), 1, 1])
        allocate (source%volume(size(x, 2), 1, 1), source=1.0_dp/size(x, 2))
    end subroutine points_source

    subroutine sphere()
        !! A point at the distance e from the centre of a sphere of radius a loads it with
        !! (a - e cos t)/(4 pi (a^2 + e^2 - 2 a e cos t)^(3/2)), a shell with 1/(4 pi a^2)
        real(dp), parameter :: a = 2, e = 0.8_dp
        integer, parameter :: n = 40
        type(neutron_wall_t) :: wall
        type(neutron_source_t) :: source
        type(neutron_load_t) :: load
        real(dp) :: x(3, 24*48), z(24), w(24), exact, worst, cosine
        integer :: io, i, j, st
        open (newunit=io, file='sphere.obj', status='replace', action='write')
        do i = 0, n
            do j = 0, 2*n - 1
                write (io, '(a, 3f20.15)') 'v', a*sin(pi*i/n)*[cos(pi*j/n), sin(pi*j/n)], &
                    a*cos(pi*i/n)
            end do
        end do
        do i = 0, n - 1
            do j = 0, 2*n - 1
                if (i > 0) write (io, '(a, 3i6)') 'f', at(i, j), at(i + 1, j), at(i, j + 1)
                if (i < n - 1) &
                    write (io, '(a, 3i6)') 'f', at(i, j + 1), at(i + 1, j), at(i + 1, j + 1)
            end do
        end do
        close (io)
        call neutron_wall_obj('sphere.obj', 10.0_dp, wall, st)
        if (st /= 0) error stop 'sphere.obj'
        call points_source(reshape([0.0_dp, 0.0_dp, e], [3, 1]), source)
        call neutron_load(source, wall, load)
        worst = 0
        do i = 1, size(load%area)
            cosine = wall%centre(3, i)/norm2(wall%centre(:, i))
            exact = (a - e*cosine)/(4*pi*(a**2 + e**2 - 2*a*e*cosine)**1.5_dp)
            worst = max(worst, abs(load%matrix(i, 1)/exact - 1))
        end do
        ! The triangles lie inside of the sphere by up to (pi/n)^2 a/2 = 0.006 a
        call check(worst, 0.02_dp, 'point source in a sphere')
        call check(sum(load%matrix(:, 1)*load%area) - 1, 3.0e-3_dp, 'point source, sum of the wall')
        call gauss_legendre(24, z, w)
        do i = 1, 24
            do j = 1, 48
                x(:, j + 48*(i - 1)) = e*[sqrt(1 - z(i)**2)*[cos(2*pi*j/48), sin(2*pi*j/48)], z(i)]
            end do
        end do
        call points_source(x, source)
        source%volume(:, 1, 1) = [(spread(w(i)/96, 1, 48), i=1, 24)]
        call neutron_load(source, wall, load)
        call check(maxval(abs(load%matrix(:, 1)*4*pi*a**2 - 1)), 0.02_dp, 'shell in a sphere')
    contains
        integer function at(i, j)
            integer, intent(in) :: i, j
            at = 1 + i*2*n + mod(j, 2*n)
        end function at
    end subroutine sphere

    subroutine cylinder()
        !! A long cylinder, a torus of large aspect ratio: 1/(2 pi a) per neutron and length for a
        !! line and for a uniform source, with a correction that falls with a/R
        real(dp), parameter :: plasma(2) = [1.0e-3_dp, 0.7_dp], major(2) = [25.0_dp, 50.0_dp]
        type(shaped_t) :: eq
        type(neutron_wall_t) :: wall
        type(neutron_source_t) :: source
        type(neutron_load_t) :: load
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), q(:)
        real(dp) :: deviation(2, 2), balance(2, 2)
        integer :: i, k, stations
        do k = 1, 2
            do i = 1, 2
                eq%major = major(k); eq%minor = plasma(i)
                ! Distance of the planes a quarter of the radius
                stations = nint(2*pi*major(k)*4)
                call neutron_source(eq, stations, 4, 16, 1, source)
                call neutron_wall_offset(eq, stations, 1 - plasma(i), 64, 1, points, shift)
                call neutron_wall_grid(points, stations, wall, shift)
                call neutron_load(source, wall, load)
                q = sum(load%matrix, dim=2)/sum(matmul(sum(sum(source%volume, dim=1), dim=1), &
                    reshape(source%weight, [4, 1])))*2*pi*major(k)
                deviation(i, k) = maxval(abs(q*2*pi - 1))
                balance(i, k) = sum(q*load%area)*load%copies/(2*pi*major(k)) - 1
            end do
        end do
        print '(a, 4f9.5)', 'largest deviation, line and uniform, R/a = 25 and 50: ', deviation
        call check(maxval(abs(balance)), 0.01_dp, 'cylinder, sum of the wall')
        call check(maxval(deviation(:, 2)), 0.03_dp, 'cylinder at R/a = 50')
        ! as (a/R) log(R/a), the far part of the ring that the bend hides
        call check(maxval(deviation(:, 2)/deviation(:, 1)) - log(50.0_dp)/log(25.0_dp)/2, 0.06_dp, &
            'fall with a/R')
        call check(maxval(abs(deviation(1, :) - deviation(2, :))), 0.01_dp, 'line against uniform')
    end subroutine cylinder

    subroutine ring()
        !! Thin ring in a circular torus: quadrature over the visible arc, whose end is the root
        !! of the clearance between the line of sight and the analytic wall. At the outboard
        !! midplane the end is acos((R-a)/(R+a)) + acos((R-a)/R).
        real(dp), parameter :: r0 = 3
        integer, parameter :: nt = 48, stations = 96
        type(shaped_t) :: eq
        type(neutron_wall_t) :: wall
        type(neutron_source_t) :: source
        type(neutron_load_t) :: load, open_load
        real(dp), allocatable :: points(:, :, :), shift(:, :, :)
        real(dp) :: node(64), weight(64), exact, angle, phi, c(3), n(3), x(3), d(3), worst, total, &
            closed
        integer :: i, j
        ring_a = 1
        call gauss_legendre(64, node, weight)
        eq%major = r0; eq%minor = 1.0e-3_dp
        call neutron_source(eq, stations, 2, 8, 1, source)
        call neutron_wall_offset(eq, stations, 1 - eq%minor, nt, 1, points, shift)
        call neutron_wall_grid(points, stations, wall, shift)
        call neutron_load(source, wall, load)
        call neutron_load(source, wall, open_load, shadow=.false.)
        total = sum(sum(sum(source%volume, dim=1), dim=1)*source%weight)
        worst = 0
        do i = 1, nt
            ring_theta = 2*pi*(i - 0.5_dp)/nt
            angle = visible(r0)
            c = [r0 + cos(ring_theta), 0.0_dp, sin(ring_theta)]
            n = [cos(ring_theta), 0.0_dp, sin(ring_theta)]
            exact = 0
            do j = 1, 64
                phi = angle*(1 + node(j))/2
                x = r0*[cos(phi), sin(phi), 0.0_dp]
                d = c - x
                exact = exact + angle*weight(j)/2*max(0.0_dp, dot_product(d, n)) &
                    /(4*pi*norm2(d)**3)/pi
            end do
            if (i <= nt/2) print '(f8.1, 2es14.5, 2f9.4)', ring_theta*180/pi, exact, &
                sum(load%matrix(i, :))/total, sum(load%matrix(i, :))/total/exact, &
                sum(open_load%matrix(i, :))/total/exact
            worst = max(worst, abs(sum(load%matrix(i, :))/total/exact - 1))
        end do
        ring_theta = 0
        closed = acos((r0 - 1)/(r0 + 1)) + acos((r0 - 1)/r0)
        call check(visible(r0)/closed - 1, 1.0e-6_dp, 'visible arc at the outboard midplane')
        call check(worst, 0.01_dp, 'thin ring in a torus')
    end subroutine ring

    real(dp) function visible(r0) result(angle)
        !! Largest angle at which the ring is seen from the wall at ring_theta
        real(dp), intent(in) :: r0
        real(dp) :: low, high
        integer :: k
        low = 1.0e-3_dp; high = pi
        do k = 1, 50
            angle = (low + high)/2
            if (clearance(r0, angle) > 0) then
                low = angle
            else
                high = angle
            end if
        end do
    end function visible

    real(dp) function clearance(r0, phi) result(least)
        !! Smallest a^2 - (R - R0)^2 - Z^2 on the line, over the distance to the wall point
        real(dp), intent(in) :: r0, phi
        real(dp) :: t, c(3), x(3)
        integer :: k
        integer, parameter :: steps = 4000
        c = [r0 + cos(ring_theta), 0.0_dp, sin(ring_theta)]
        least = huge(least)
        do k = 1, steps
            t = real(k, dp)/steps
            x = c + t*(r0*[cos(phi), sin(phi), 0.0_dp] - c)
            least = min(least, (ring_a**2 - (hypot(x(1), x(2)) - r0)**2 - x(3)**2)/t)
        end do
    end function clearance

    subroutine helical(eq, distance, nrho, nt, nz, source, wall, points, shift)
        !! Elongated helical torus with a concave wall
        type(shaped_t), intent(out) :: eq
        real(dp), intent(in) :: distance
        integer, intent(in) :: nrho, nt, nz
        type(neutron_source_t), intent(out) :: source
        type(neutron_wall_t), intent(out) :: wall
        real(dp), allocatable, intent(out) :: points(:, :, :), shift(:, :, :)
        eq%major = 5; eq%helix = 0.35_dp; eq%nfp = 3; eq%elongation = 1.4_dp
        call neutron_source(eq, 3, nrho, nt, nz, source)
        call neutron_wall_offset(eq, 3, distance, nt, nz, points, shift)
        call neutron_wall_grid(points, 3, wall, shift)
    end subroutine helical

    subroutine balance()
        !! The load over the closed wall equals the source, on a tokamak and on a helical torus.
        !! Without blocking the inner wall would hand on neutrons and the sum would be too large.
        type(shaped_t) :: eq
        type(neutron_source_t) :: source
        type(neutron_wall_t) :: wall
        type(neutron_load_t) :: load, open_load
        real(dp), allocatable :: points(:, :, :), shift(:, :, :)
        real(dp) :: total(2, 3), born, area
        integer :: k
        do k = 1, 2
            eq%elongation = 1.7_dp
            call neutron_source(eq, 48*k, 6, 24*k, 1, source)
            call neutron_wall_offset(eq, 48*k, 0.2_dp, 24*k, 1, points, shift)
            call neutron_wall_grid(points, 48*k, wall, shift)
            call sums(1)
            call helical(eq, 0.2_dp, 6, 16*k, 16*k, source, wall, points, shift)
            call sums(2)
        end do
        call check(maxval(abs(total(2, 1:2))), 6.0e-3_dp, 'sum of the wall over the source - 1')
        call check(min(0.0_dp, total(2, 3) - 0.05_dp), 0.0_dp, 'surplus without blocking')
    contains
        subroutine sums(device)
            integer, intent(in) :: device
            call neutron_load(source, wall, load)
            call neutron_load(source, wall, open_load, shadow=.false.)
            born = sum(sum(sum(source%volume, dim=1), dim=1)*source%weight)
            area = load%copies*sum(load%area)
            total(k, device) = load%copies*sum(sum(load%matrix, dim=2)*load%area)/born - 1
            total(k, 3) = load%copies*sum(sum(open_load%matrix, dim=2)*load%area)/born - 1
            print '(a, 2i3, 2f10.5)', 'device, resolution, defect with and without blocking', &
                device, k, total(k, device), total(k, 3)
        end subroutine sums
    end subroutine balance

    subroutine flights(markers)
        !! Straight flights to the first hit from births drawn at random against the quadrature
        !! with lines of sight from the wall, on a helical torus with a concave wall
        integer, intent(in) :: markers
        integer, parameter :: periods = 3
        type(shaped_t) :: eq
        type(neutron_source_t) :: source, births
        type(neutron_wall_t), target :: wall
        type(neutron_load_t) :: load
        type(edge_solovev_t), target :: unused
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: drawn
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), q(:), hits(:)
        real(dp) :: total, chi, noise
        integer :: i, j, k, n, cells
        call helical(eq, 0.2_dp, 10, 32, 24, source, wall, points, shift)
        call neutron_wall_grid(points, periods, wall, shift, reduce=.false.)
        call neutron_load(source, wall, load)
        cells = size(load%area)
        ! Neutrons per cell and second, parabolic emission squared
        q = matmul(load%matrix, (1 - source%rho**2)**2)*load%area
        call neutron_source(eq, periods, 12, 48, 48, births)
        n = size(births%volume)
        allocate (drawn%x(3, n), drawn%cdf(n))
        total = 0; n = 0
        do k = 1, size(births%rho)
            do j = 1, size(births%x, 3)
                do i = 1, size(births%x, 2)
                    n = n + 1
                    total = total + births%weight(k)*births%volume(i, j, k)* &
                        (1 - births%rho(k)**2)**2
                    drawn%x(:, n) = births%x(:, i, j, k); drawn%cdf(n) = total
                end do
            end do
        end do
        drawn%cdf = drawn%cdf/total; drawn%rate = total; drawn%energy = 2.25e-12_dp
        particle%mass = 1.67492750e-27_dp
        space%field => unused; space%mesh => wall%mesh
        control%markers = markers; control%dt_factor = 1; control%step_length = 10
        call mc_run(space, plasma, particle, drawn, control, res)
        if (res%status /= MC_OK) error stop 'run'
        allocate (hits(cells), source=0.0_dp)
        do k = 1, size(res%tri, 2)
            i = 1 + mod((k - 1)/4, cells)
            hits(i) = hits(i) + res%tri(TRI_COUNT, k)/wall%copies
        end do
        ! Variance of the hits over their mean, each marker counts for one of the periods
        noise = total/(real(markers, dp)*wall%copies)
        chi = sum((hits - q)**2/(q*noise))/cells
        print '(a, 2f8.4)', 'rms deviation of the cells and its statistical part', &
            norm2(hits/q - 1)/sqrt(real(cells, dp)), sqrt(sum(noise/q)/cells)
        call check(chi - 1, 3*sqrt(2.0_dp/cells), 'chi^2 per cell - 1')
        call check(sum(hits)*wall%copies/total - 1, 1.0e-10_dp, 'sum of the hits')
        call check(sum(hits)/sum(q) - 1, 6.0e-3_dp, 'sum of the wall')
    end subroutine flights

    subroutine symmetry()
        !! One plane of a tokamak and half a period of a helical torus against the whole torus
        type(shaped_t) :: eq
        type(neutron_source_t) :: source, whole
        type(neutron_wall_t) :: wall, all
        type(neutron_load_t) :: load, full
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), q(:), p(:)
        integer :: cells
        eq%elongation = 1.7_dp
        call neutron_source(eq, 48, 4, 24, 1, source)
        call neutron_source(eq, 1, 4, 24, 48, whole)
        call neutron_wall_offset(eq, 48, 0.2_dp, 24, 1, points, shift)
        call neutron_wall_grid(points, 48, wall, shift)
        call neutron_wall_offset(eq, 1, 0.2_dp, 24, 48, points, shift)
        call neutron_wall_grid(points, 1, all, shift, reduce=.false.)
        call compare('tokamak', 48)
        call helical(eq, 0.2_dp, 4, 16, 16, source, wall, points, shift)
        call neutron_source(eq, 1, 4, 16, 48, whole)
        call neutron_wall_offset(eq, 1, 0.2_dp, 16, 48, points, shift)
        call neutron_wall_grid(points, 1, all, shift, reduce=.false.)
        call compare('helical torus', 6)
    contains
        subroutine compare(name, copies)
            character(*), intent(in) :: name
            integer, intent(in) :: copies
            if (wall%copies /= copies) error stop 'symmetry not used'
            call neutron_load(source, wall, load)
            call neutron_load(whole, all, full)
            cells = size(load%area)
            q = sum(load%matrix, dim=2); p = sum(full%matrix, dim=2)
            ! Lines of sight that touch a triangle fall on either side of it by rounding
            call check(maxval(abs(q/p(:cells) - 1)), 1.0e-6_dp, name//', reduced against whole')
            call check(copies*sum(q*load%area)/sum(p*full%area) - 1, 1.0e-6_dp, name//', sum')
        end subroutine compare
    end subroutine symmetry

    subroutine distance()
        !! Derivative of the load in the distance of the wall against differences, with the motion
        !! of the shadows, and zero derivative of the total load
        real(dp), parameter :: d = 0.2_dp, step(2) = [1.0e-7_dp, 1.0e-3_dp]
        type(shaped_t) :: eq
        type(neutron_source_t) :: source
        type(neutron_wall_t) :: wall
        type(neutron_load_t) :: load, up, down
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), q(:), dq(:), error(:)
        real(dp) :: mean, dmean, unused, high, low, change, h
        integer :: k
        call helical(eq, d, 4, 24, 16, source, wall, points, shift)
        call neutron_load(source, wall, load)
        q = sum(load%matrix, dim=2); dq = sum(load%dmatrix, dim=2)
        print '(a, 2es12.4)', 'largest derivative and mean load', maxval(abs(dq)), sum(q)/size(q)
        do k = 1, 2
            h = step(k)
            call helical(eq, d + h, 4, 24, 16, source, wall, points, shift)
            call neutron_load(source, wall, up)
            call helical(eq, d - h, 4, 24, 16, source, wall, points, shift)
            call neutron_load(source, wall, down)
            error = abs(sum(up%matrix - down%matrix, dim=2)/(2*h) - dq)/maxval(abs(dq))
            ! Where the shadow moves from one edge of the triangulation to the next the load has a
            ! kink or a jump of the order of the quadrature error, seen by the larger step
            if (k == 1) call check(count(error > 1.0e-6_dp)/real(size(error), dp), 0.03_dp, &
                'share of cells with a kink inside the step of 1e-7 m')
            if (k == 2) call check(norm2(error)/sqrt(real(size(error), dp)), 0.01_dp, &
                'derivative of the load, step of 1 mm')
        end do
        call neutron_mean(load, q, dq, mean, dmean)
        call neutron_mean(up, sum(up%matrix, dim=2), dq, high, unused)
        call neutron_mean(down, sum(down%matrix, dim=2), dq, low, unused)
        call check(dmean*2*h/(high - low) - 1, 0.01_dp, 'derivative of the mean load')
        dq = sum(load%dmatrix, dim=2)
        call helical(eq, d, 6, 32, 32, source, wall, points, shift)
        call neutron_load(source, wall, load)
        q = matmul(load%matrix, (1 - source%rho**2)**2)
        dq = matmul(load%dmatrix, (1 - source%rho**2)**2)
        call neutron_mean(load, q, dq, mean, dmean)
        change = (dot_product(dq, load%area) + dot_product(q, load%darea))/(mean*sum(load%darea))
        call check(change, 0.02_dp, 'derivative of the sum of the wall')
    end subroutine distance

    subroutine power()
        !! Neutrons on the wall against the volume average of the profile transport and the
        !! reactivity integrated over the Maxwellian, and the derivative of the reactivity
        real(dp), parameter :: t0 = 20, n0 = 1.0e20_dp, light_cut = 0.05_dp
        type(shaped_t) :: eq
        type(neutron_source_t) :: source
        type(neutron_wall_t) :: wall
        type(neutron_load_t) :: load
        real(dp), allocatable :: points(:, :, :), shift(:, :, :), slope(:), grad(:)
        real(dp) :: emission(8), born, t, rate, up, down, dt, none(0)
        integer :: k
        call helical(eq, 0.2_dp, 8, 24, 16, source, wall, points, shift)
        call neutron_load(source, wall, load)
        call volumes(eq, 3, source%rho, slope, grad)
        born = 0
        do k = 1, 8
            t = t0*(1 - source%rho(k)**2)
            call dt_reactivity(t, rate, dt)
            emission(k) = n0**2/4*rate
            born = born + source%weight(k)*slope(k)*n0**2/4*1.0e-6_dp*maxwellian_reactivity(t, &
                34.3827_dp, 1124656.0_dp, s_factor, 550.0_dp, none, light_cut)
            call dt_reactivity(t*1.0001_dp, up, dt)
            call dt_reactivity(t*0.9999_dp, down, dt)
            call dt_reactivity(t, rate, dt)
            call check(dt*2.0e-4_dp*t/(up - down) - 1, 1.0e-6_dp, 'derivative of the reactivity')
        end do
        call check(load%copies*dot_product(load%area, matmul(load%matrix, emission))/born - 1, &
            0.01_dp, 'neutrons on the wall and fusion reactions')
    end subroutine power

    real(dp) function s_factor(e) result(s)
        real(dp), intent(in) :: e
        call bosch_hale_s(e, 6.927e4_dp, 7.454e8_dp, 2.050e6_dp, 5.2002e4_dp, 0.0_dp, 63.8_dp, &
            -0.995_dp, 6.981e-5_dp, 1.728e-4_dp, s)
        s = s*1.0e-3_dp
    end function s_factor
end module neutron_load_cases

program test_neutron_load
    use neutron_load_cases
    implicit none
    character(32) :: case
    call get_command_argument(1, case)
    select case (case)
    case ('sphere'); call sphere()
    case ('cylinder'); call cylinder()
    case ('ring'); call ring()
    case ('balance'); call balance()
    case ('symmetry'); call symmetry()
    case ('flights'); call flights(1000000)
    case ('distance'); call distance()
    case ('power'); call power()
    case default; error stop 'unknown case'
    end select
end program test_neutron_load
