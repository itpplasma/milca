!> Checks of the particle orbits and collisions of docs/wall-loads.md.
program test_plasma_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use milca_dk_moment, only: moment_collisions_t
    use milca_edge_background, only: b1_t
    use milca_edge_background_3d, only: BG_NF, BG_N, BG_T, BG_U, edge_bg3d_t, bg3d_build, bg3d_core, &
        bg3d_eval, bg3d_given
    use milca_edge_cells, only: edge_cells_t, cells_build, cell_volume, cell_centre, cell_of
    use milca_edge_field, only: FIELD_OK
    use milca_edge_impurity_mc, only: marker_rng, RATES_CONSTANT
    use milca_edge_orbit, only: orbit_t, orbit_space_t, orbit_move, orbit_centre, &
        orbit_particle, MOVE_CENTRE
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_jet, solovev_q, SOLOVEV_SN
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize, &
        mesh_segment_hit, mesh_inside
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_volume_source_t, &
        mc_result_t, mc_run, mc_collide, mc_volume_source, MC_OK, TRI_COUNT, TRI_DEPOSIT, &
        TRI_ENERGY, MC_TIME, CELL_NUMBER, mc_recycling_source_t, mc_point_source_t, &
        MC_IONISED, CELL_IONISED, CELL_MOMENTUM, CELL_POWER, CELL_ENERGY, CELL_BORN, CELL_ELECTRON, &
        CELL_MOLECULES, CELL_ENERGY_MOLECULES, mc_wall_source_t, TRI_YIELD, TRI_BOUND
    use milca_edge_impurity_surface, only: WALL_DATA_CONSTANT
    use milca_edge_test_collisions, only: coulomb_encounter, landau_rates
    use milca_dk_mono, only: mono_coefficients, mono_coefficients_t, MONO_OK
    use milca_impurity_transport, only: impurity_surface_t, impurity_surface, impurity_pair, &
        impurity_coefficients, IMPURITY_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        alpha_mass = 6.6446573450e-27_dp, alpha_energy = 3.52e6_dp*qe, &
        deuteron = 3.3435837768e-27_dp, triton = 5.0073567512e-27_dp, electron = 9.1093837015e-31_dp
    type(edge_solovev_t), target :: field
    type(edge_mesh_t), target :: mesh
    type(orbit_space_t) :: space
    character(16) :: which

    call get_command_argument(1, which)
    select case (which)
    case ('invariants'); call invariants()
    case ('contours'); call contours()
    case ('slowing'); call slowing()
    case ('logarithm'); call logarithm()
    case ('ledger'); call ledger()
    case ('rays'); call rays()
    case ('core'); call core()
    case ('parallel'); call parallel()
    case ('sphere'); call sphere()
    case ('bounce'); call bounce()
    case ('states'); call states()
    case ('penetration'); call penetration()
    case ('molecules'); call molecules()
    case ('beam'); call beam()
    case ('release'); call release()
    case ('impact'); call impact()
    case ('banana'); call mono(0.02_dp, 5000)
    case ('plateau'); call mono(0.2_dp, 10000)
    case ('carbon'); call impurity(1e3_dp, 5000)
    case ('hot_carbon'); call impurity(4e3_dp, 5000)
    case ('collisional'); call mono(2.0_dp, 5000)
    case default; error stop 'unknown check'
    end select
contains

    !> A tokamak of 2 m and 5 T with a wall 5 to 10 cm from the plasma, so
    !> that many alpha particles are lost on their first orbit.
    subroutine tokamak()
        real(dp), parameter :: eps = 0.32_dp, kappa = 1.7_dp, delta = 0.33_dp
        real(dp) :: q, wall(2, 65), t
        integer :: k, st
        field%r0 = 2; field%b0 = 5; field%psi0 = 1
        call solovev_fit(field, SOLOVEV_SN, eps, kappa, delta, [1 - 1.1_dp*delta*eps, &
            -1.1_dp*kappa*eps], [1.0_dp, 1.0_dp], 0.0_dp, st)
        call require(st == 0, 'equilibrium')
        call solovev_q(field, 0.95_dp, 256, q, st)
        field%psi0 = field%psi0*q/4
        do k = 0, 64
            t = 2*pi*k/64
            wall(:, k + 1) = [2 + 0.72_dp*cos(t + 0.33_dp*sin(t)), 1.32_dp*sin(t) - 0.05_dp]
        end do
        call mesh_add_revolution(mesh, 1, wall, 0.0_dp, 2*pi, 720)
        call mesh_finalize(mesh, 48)
        space%field => field
        space%mesh => mesh
    end subroutine tokamak

    subroutine alpha(g, o)
        type(rng_t), intent(inout) :: g
        type(orbit_t), intent(out) :: o
        real(dp) :: u(5), v, x(3), phi
        integer :: k, status
        o%mass = alpha_mass; o%charge = 2
        do
            do k = 1, 5
                call rng_uniform(g, u(k))
            end do
            phi = 2*pi*u(3)
            x = [(1.4_dp + 1.2_dp*u(1))*[cos(phi), sin(phi)], -1 + 2*u(2)]
            if (psi(x) < field%psi_x*field%psi0 .neqv. field%psi0 > 0) cycle
            if (mesh_inside(mesh, x)) exit
        end do
        v = sqrt(2*alpha_energy/alpha_mass)
        o%x = x
        o%v = v*[sqrt(1 - (2*u(4) - 1)**2)*[cos(2*pi*u(5)), sin(2*pi*u(5))], 2*u(4) - 1]
        call orbit_centre(space, o, status)
        call require(status == FIELD_OK, 'launch')
    end subroutine alpha

    real(dp) function psi(x)
        real(dp), intent(in) :: x(3)
        real(dp) :: jet(6)
        call solovev_jet(field, [hypot(x(1), x(2)), x(3)]/field%r0, jet)
        psi = field%psi0*jet(1)
    end function psi

    !> Energy and canonical momentum Z e Psi + m R v_phi of the particle, and
    !> Z e Psi + m u R b_phi of the guiding centre. Neither is used by the
    !> orbit.
    subroutine constants(o, energy, momentum, mu)
        type(orbit_t), intent(in) :: o
        real(dp), intent(out) :: energy, momentum, mu
        real(dp) :: b(3), bmod
        integer :: status
        call field%eval(o%x, b, status)
        bmod = norm2(b)
        if (o%motion == MOVE_CENTRE) then
            mu = o%w*o%charge*qe
            energy = o%mass*o%u**2/2 + mu*bmod
            momentum = o%charge*qe*psi(o%x) + o%mass*o%u*(o%x(1)*b(2) - o%x(2)*b(1))/bmod
        else
            energy = o%mass*dot_product(o%v, o%v)/2
            momentum = o%charge*qe*psi(o%x) + o%mass*(o%x(1)*o%v(2) - o%x(2)*o%v(1))
            mu = energy - o%mass*dot_product(o%v, b/bmod)**2/2
            mu = mu/bmod
        end if
    end subroutine constants

    !> Constants of the motion on each part of an orbit, as guiding centre
    !> and as particle at the wall, and the momentum of a particle against
    !> that of its guiding centre, which is of second order in the Larmor
    !> radius and falls with the square of the field.
    subroutine invariants()
        type(orbit_t) :: o, p
        type(rng_t) :: g
        real(dp) :: c0(3), c1(3), worst(2, 2), scale, used, u, t, step(2), jump(2)
        integer :: m, k, tri, status, hits(2), before
        call tokamak()
        worst = 0; hits = 0
        scale = 2*qe*abs((field%psi_axis - field%psi_x)*field%psi0)
        do k = 1, 2
            space%gyro = k == 2
            do m = 1, 150
                call marker_rng(5_int64, m, g)
                call alpha(g, o)
                call constants(o, c0(1), c0(2), c0(3))
                t = 0; tri = 0
                do while (t < 5e-5_dp .and. tri == 0)
                    call rng_uniform(g, u)
                    before = o%motion
                    call orbit_move(space, o, 0.03_dp/1.3e7_dp, u, used, tri, status)
                    if (status /= FIELD_OK) exit
                    t = t + used
                    call constants(o, c1(1), c1(2), c1(3))
                    if (o%motion /= before) c0 = c1
                    step = [abs(c1(1)/c0(1) - 1), abs(c1(2) - c0(2))/scale]
                    worst(:, k) = max(worst(:, k), step)
                end do
                if (tri > 0) hits(k) = hits(k) + 1
            end do
        end do
        print '(a,2i5,a,2es10.2,a,2es10.2)', 'lost', hits, '  energy', worst(1, :), &
            '  momentum', worst(2, :)
        call require(all(hits > 15), 'losses')
        ! 1/64 of a gyration and 3 cm of a guiding centre per step
        call require(all(worst(1, :) < 1e-4_dp) .and. all(worst(2, :) < 1e-3_dp), 'constants')
        jump = 0
        do k = 1, 2
            do m = 1, 200
                call marker_rng(6_int64, m, g)
                call alpha(g, o)
                p = o
                call orbit_particle(space, p, m/200.0_dp, status)
                call constants(o, c0(1), c0(2), c0(3))
                call constants(p, c1(1), c1(2), c1(3))
                jump(k) = jump(k) + (c1(2) - c0(2))**2/scale**2/200
            end do
            field%b0 = 3*field%b0; field%psi0 = 3*field%psi0; scale = 3*scale
        end do
        jump = sqrt(jump)
        print '(a,3es10.2)', 'momentum of particle and guiding centre at B, 3 B, ratio', jump, &
            jump(1)/jump(2)
        call require(abs(jump(1)/jump(2)/9 - 1) < 0.1_dp, 'second order in the Larmor radius')
    end subroutine invariants

    !> With E, mu and the momentum given, the guiding centre stays on a curve
    !> in (R, Z). A particle is lost if the curve through its birth meets the
    !> wall. The curve is traced as the level line of the energy, without
    !> time, drifts or the mirror force.
    subroutine contours()
        type(orbit_t) :: o, birth
        type(rng_t) :: g
        real(dp) :: used, t, ends(2, 2), hit(2), distance
        integer :: m, tri, status, lost, wrong
        logical :: reaches
        integer, parameter :: n = 300
        call tokamak()
        lost = 0; wrong = 0; distance = 0
        do m = 1, n
            call marker_rng(9_int64, m, g)
            call alpha(g, birth)
            o = birth
            t = 0; tri = 0
            do while (t < 5e-5_dp .and. tri == 0)
                call orbit_move(space, o, 0.03_dp/1.3e7_dp, 0.0_dp, used, tri, status)
                if (status /= FIELD_OK) exit
                t = t + used
            end do
            call level_line(birth, reaches, ends)
            if (tri > 0) lost = lost + 1
            if (reaches .neqv. tri > 0) then
                wrong = wrong + 1
            else if (tri > 0) then
                hit = [hypot(o%x(1), o%x(2)), o%x(3)]
                distance = max(distance, min(norm2(hit - ends(:, 1)), norm2(hit - ends(:, 2))))
            end if
        end do
        print '(3(a,i4),a,es10.2)', 'born', n, '  lost', lost, '  not as the curve', wrong, &
            '  distance of the impacts [m]', distance
        call require(lost > 30 .and. lost < n - 30, 'losses')
        ! an orbit that touches the wall may go either way
        call require(wrong <= 1, 'loss of every particle')
        call require(distance < 3e-3_dp, 'place of the impact')
    end subroutine contours

    subroutine level_line(o, reaches, ends)
        type(orbit_t), intent(in) :: o
        logical, intent(out) :: reaches
        real(dp), intent(out) :: ends(2, 2)
        real(dp), parameter :: h = 2e-3_dp
        real(dp) :: c(3), y(2), y0(2), grad(2), tangent(2), f, fr, y1(2)
        integer :: k, side, it, tri
        call constants(o, c(1), c(2), c(3))
        y0 = [hypot(o%x(1), o%x(2)), o%x(3)]
        reaches = .false.
        ends = 0
        do side = 1, 2
            y = y0
            do k = 1, 20000
                call slope(o, c, y, f, grad)
                tangent = merge(1.0_dp, -1.0_dp, side == 1)*[-grad(2), grad(1)]/norm2(grad)
                y1 = y + h*tangent
                do it = 1, 4
                    call slope(o, c, y1, f, grad)
                    y1 = y1 - f*grad/dot_product(grad, grad)
                end do
                call mesh_segment_hit(mesh, [y(1), 0.0_dp, y(2)], [y1(1), 0.0_dp, y1(2)], fr, tri)
                if (tri > 0) then
                    reaches = .true.
                    ends(:, side) = y + fr*(y1 - y)
                    exit
                end if
                y = y1
                if (k > 10 .and. norm2(y - y0) < 0.8_dp*h) return
            end do
        end do
    end subroutine level_line

    !> Energy at the point z = (R, Z) for the energy, momentum and mu c of
    !> the birth, over that of the birth, minus one, by its definition.
    real(dp) function excess(o, c, z)
        type(orbit_t), intent(in) :: o
        real(dp), intent(in) :: c(3), z(2)
        real(dp) :: b(3), bmod, u
        integer :: status
        call field%eval([z(1), 0.0_dp, z(2)], b, status)
        bmod = norm2(b)
        u = (c(2) - o%charge*qe*psi([z(1), 0.0_dp, z(2)]))*bmod/(o%mass*z(1)*b(2))
        excess = (o%mass*u**2/2 + c(3)*bmod)/c(1) - 1
    end function excess

    subroutine slope(o, c, z, f, d)
        type(orbit_t), intent(in) :: o
        real(dp), intent(in) :: c(3), z(2)
        real(dp), intent(out) :: f, d(2)
        real(dp), parameter :: s = 1e-5_dp
        f = excess(o, c, z)
        d = [excess(o, c, z + [s, 0.0_dp]) - excess(o, c, z - [s, 0.0_dp]), &
            excess(o, c, z + [0.0_dp, s]) - excess(o, c, z - [0.0_dp, s])]/(2*s)
    end subroutine slope

    !> Coulomb logarithms against compute_collision_coeffs of SIMPLE 2.1.1
    !> (collis_alphas.f90) and zero flux of a Maxwellian, which needs the
    !> derivative of the logarithm.
    subroutine logarithm()
        real(dp), parameter :: proton = 1.67262192369e-27_dp, &
            n(4) = [1e20_dp, 1e20_dp, 4e20_dp, 2e19_dp], &
            t(4) = [1e4_dp, 1e4_dp, 6.5e3_dp, 50.0_dp], &
            energy(4) = [3.52e6_dp, 1e5_dp, 1e6_dp, 75.0_dp], ma(4) = proton*[4, 4, 4, 184], &
            z(4) = qe*[2, 2, 2, 10], mb(3) = [2*proton, 3*proton, electron], &
            simple(3, 4) = reshape([ &
            24.088810_dp, 24.339182_dp, 17.825184_dp, 21.101839_dp, 21.295995_dp, 17.802457_dp, &
            22.326480_dp, 22.573508_dp, 16.688212_dp, 10.968712_dp, 10.971339_dp, 10.963351_dp], &
            [3, 4])
        real(dp) :: v, vt, k, value, slope, drag, par, perp, up, down, flux, worst(2), ds, share
        integer :: i, j, l
        worst = 0
        do i = 1, 4
            k = sqrt(2*qe*n(i)/(8.8541878128e-12_dp*t(i)))
            do j = 1, 3
                vt = sqrt(2*t(i)*qe/mb(j))
                call coulomb_encounter(z(i), qe, ma(i), mb(j), sqrt(2*energy(i)*qe/ma(i)), vt, k, &
                    value, slope)
                worst(1) = max(worst(1), abs(value - simple(j, i)))
                do l = 1, 8
                    v = l*0.5_dp*sqrt(2*t(i)*qe/ma(i))
                    ds = 1e-4_dp*v
                    call rates(z(i), ma(i), mb(j), v + ds, vt, k, up, perp, drag, share)
                    call rates(z(i), ma(i), mb(j), v - ds, vt, k, down, perp, drag, share)
                    call rates(z(i), ma(i), mb(j), v, vt, k, par, perp, drag, share)
                    flux = drag - (up - down)/(4*ds) - (par - perp)/v + par*ma(i)*v/(2*t(i)*qe)
                    worst(2) = max(worst(2), abs(flux)/share)
                end do
            end do
        end do
        print '(a,es9.2,a,es9.2)', 'logarithm, largest difference', worst(1), &
            '  flux of a Maxwellian over the part of the derivative', worst(2)
        call require(worst(1) < 1e-5_dp, 'logarithm of SIMPLE')
        call require(worst(2) < 1e-2_dp, 'zero flux')
    end subroutine logarithm

    !> Rates of landau_rates with the logarithm of the speed.
    subroutine rates(qa, ma, mb, speed, vt, k, par, perp, drag, share)
        real(dp), intent(in) :: qa, ma, mb, speed, vt, k
        real(dp), intent(out) :: par, perp, drag, share
        real(dp) :: value, slope
        call coulomb_encounter(qa, qe, ma, mb, speed, vt, k, value, slope)
        call landau_rates(speed, vt, ma/mb, value, drag, par, perp, slope/value)
        share = par*slope/value
    end subroutine rates

    !> Mean speed of slowing down alpha particles against
    !> v^3 = (v_0^3 + v_c^3) exp(-3 t/tau) - v_c^3, and the energy 3/2 T of
    !> tungsten in equilibrium with deuterium.
    subroutine slowing()
        integer, parameter :: n = 400, steps = 400
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(rng_t) :: g
        real(dp) :: f(BG_NF), df(3, BG_NF), v(3), b(3), nu, tau, vc3, vte, t, h, mean, v0, exact, &
            energy, error
        integer :: m, k
        plasma%mass = [deuteron, triton]
        plasma%charge = [1.0_dp, 1.0_dp]
        plasma%share = [0.5_dp, 0.5_dp]
        plasma%coulomb_log = 17
        f = 0; df = 0
        f(BG_N) = 1e20_dp; f(BG_T) = 1e4_dp*qe
        b = [0.0_dp, 3.0_dp, 4.0_dp]
        particle%mass = alpha_mass
        vte = sqrt(2*f(BG_T)/electron)
        tau = 3*(2*pi)**1.5_dp*8.8541878128e-12_dp**2*alpha_mass*f(BG_T)**1.5_dp/ &
            (sqrt(electron)*4*qe**4*f(BG_N)*17)
        vc3 = 3*sqrt(pi)/4*electron*(0.5_dp/deuteron + 0.5_dp/triton)*vte**3
        v0 = sqrt(2*alpha_energy/alpha_mass)
        t = 0.4_dp*tau
        h = t/steps
        mean = 0
        do m = 1, n
            call marker_rng(3_int64, m, g)
            v = [v0, 0.0_dp, 0.0_dp]
            do k = 1, steps
                call mc_collide(plasma, particle, 2.0_dp, f, df, b, h, g, v, nu)
            end do
            mean = mean + norm2(v)/n
        end do
        exact = ((v0**3 + vc3)*exp(-3*t/tau) - vc3)**(1/3.0_dp)
        print '(a,3f9.5)', 'speed of alpha particles after 0.4 tau, exact, ratio', mean/v0, &
            exact/v0, mean/exact
        ! electrons are not infinitely fast: 1 - (3/5)(v/v_te)^2 of the drag
        call require(abs(mean/exact - 1 - 0.4_dp*0.6_dp*(0.85_dp*v0/vte)**2) < 5e-3_dp, &
            'slowing down')
        particle%mass = 183.84_dp*1.66053906660e-27_dp
        plasma%mass = [deuteron]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        f(BG_T) = 20*qe
        energy = 0
        v = 0
        call marker_rng(4_int64, 1, g)
        call mc_collide(plasma, particle, 5.0_dp, f, df, b, 0.0_dp, g, v, nu)
        h = 0.02_dp/nu
        do k = 1, 400000
            call mc_collide(plasma, particle, 5.0_dp, f, df, b, h, g, v, nu)
            if (k > 1000) energy = energy + particle%mass*dot_product(v, v)/2/399000/f(BG_T)
        end do
        ! 3/2 +- sqrt(3/2) over the root of the number of correlation times
        error = 3*sqrt(1.5_dp/(399000*0.02_dp/5))
        print '(a,f8.4,a,f7.4)', 'energy of tungsten over T', energy, ' +-', error/3
        call require(abs(energy - 1.5_dp) < error, 'equilibrium')
    end subroutine slowing

    !> Volumes of the cells, and every particle ends once.
    subroutine ledger()
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_volume_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp) :: volume, x(3), s
        integer :: k
        call tokamak()
        space%gyro = .true.
        call cells_build(source%cells, [1.3_dp, 2.7_dp], [-1.1_dp, 1.1_dp], 14, 22, 3)
        volume = sum([(cell_volume(source%cells, k), k=1, source%cells%n)])
        call require(abs(volume/(pi*(2.7_dp**2 - 1.3_dp**2)*2.2_dp) - 1) < 1e-12_dp, 'volume')
        allocate (source%cdf(source%cells%n))
        s = 0
        do k = 1, source%cells%n
            x = cell_centre(source%cells, k)
            call require(cell_of(source%cells, x) == k, 'index of a cell')
            if (norm2([hypot(x(1), x(2)) - 2, x(3)]) < 0.4_dp) s = s + cell_volume(source%cells, k)
            source%cdf(k) = s
        end do
        source%cdf = source%cdf/s
        source%energy = alpha_energy; source%charge = 2; source%rate = 1e18_dp
        particle%mass = alpha_mass
        control%markers = 400; control%t_max = 2e-5_dp; control%dt_factor = 0.05_dp
        call mc_run(space, plasma, particle, source, control, res)
        call require(res%status == MC_OK, 'run')
        print '(a,2f9.5)', 'share lost, sum of all ends', sum(res%tri(TRI_COUNT, :))/source%rate, &
            (sum(res%tri(TRI_DEPOSIT, :)) + sum(res%ends(1, :)))/source%rate
        call require(abs((sum(res%tri(TRI_DEPOSIT, :)) + sum(res%ends(1, :)))/source%rate - 1) &
            < 1e-12_dp, 'ledger')
        call require(sum(res%tri(TRI_COUNT, :)) > 0.02_dp*source%rate, 'losses')
    end subroutine ledger

    !> Straight flights from a point at the distance e from the centre of a
    !> sphere of radius a: (a - e cos t)/(4 pi (a^2 + e^2 - 2 a e cos t)^(3/2)).
    subroutine rays()
        integer, parameter :: n = 24
        real(dp), parameter :: a = 2, e = 0.8_dp
        type(edge_solovev_t), target :: unused
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_volume_source_t) :: source
        type(edge_cells_t) :: cells
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp) :: arc(2, 0:n), hits(n), exact, c, chi, worst, t
        integer :: k, i
        do k = 0, n
            arc(:, k) = a*[sin(pi*k/n), -cos(pi*k/n)]
        end do
        call mesh_add_revolution(mesh, 1, arc, 0.0_dp, 2*pi, 180)
        call mesh_finalize(mesh, 32)
        space%field => unused
        space%mesh => mesh
        call cells_build(cells, [0.0_dp, 1e-4_dp], [e, e + 1e-4_dp], 1, 1, 1)
        call mc_volume_source(source, cells, [1.0_dp], 1e6_dp*qe, 0.0_dp)
        particle%mass = deuteron
        control%markers = 400000; control%dt_factor = 1; control%step_length = 10
        call mc_run(space, plasma, particle, source, control, res)
        call require(res%status == MC_OK, 'run')
        hits = 0
        do k = 1, mesh%ntri
            hits(mesh%strip(k)) = hits(mesh%strip(k)) + res%tri(TRI_COUNT, k)/source%rate
        end do
        chi = 0; worst = 0
        do k = 1, n
            exact = 0
            do i = 1, 200
                t = pi*(k - 1 + (i - 0.5_dp)/200)/n
                c = -cos(t)
                exact = exact + 2*pi*a**2*sin(t)*pi/n/200*(a - e*c)/ &
                    (4*pi*(a**2 + e**2 - 2*a*e*c)**1.5_dp)
            end do
            chi = chi + (hits(k) - exact)**2/(exact/control%markers)/n
            worst = max(worst, abs(hits(k)/exact - 1))
        end do
        print '(a,f7.3,a,f7.4,a,f9.6)', 'point in a sphere: chi^2 per strip', chi, &
            '  largest deviation', worst, '  sum', sum(hits)
        call require(chi < 1 + 4*sqrt(2.0_dp/n) .and. worst < 0.05_dp, 'point in a sphere')
        call require(abs(sum(hits) - 1) < 1e-12_dp, 'closed wall')
    end subroutine rays

    !> Label of the core from field lines: one number per flux surface, and
    !> the profiles on it.
    subroutine core()
        type(edge_bg3d_t) :: bg
        real(dp) :: r(48), z(72), f(BG_NF), x(3), value(2, 5), p, phi
        real(dp) :: theta, limit, t0
        integer :: k, i, st
        call tokamak()
        r = [(1.24_dp + 1.5_dp*(k - 1)/47, k=1, 48)]
        z = [(-1.4_dp + 2.7_dp*(k - 1)/71, k=1, 72)]
        call bg3d_build(bg, field, mesh, b1_t(n_sep=1e19_dp, q_sep=1e8_dp, lambda_n=0.02_dp, &
            lambda_q=0.02_dp), r, z, 4, 2*pi/180, 60.0_dp, 30.0_dp, st)
        call require(st == 0, 'background')
        ! ln T linear in x: ln T = ln T_0 - 2 x, continuous at the boundary
        t0 = maxval(bg%values(BG_T, :, :, :), bg%inside)*exp(2.0_dp)
        call bg3d_core(bg, field, [(0.05_dp*k, k=0, 20)], [(1e20_dp, k=0, 20)], &
            [(t0*exp(-0.1_dp*k), k=0, 20)], 20, st)
        call require(st == 0, 'core')
        ! the plasma ends at the first surface that touches the wall
        limit = 1
        do k = 1, mesh%ntri
            limit = min(limit, (psi(mesh%v(:, 1, k))/field%psi0 - field%psi_axis)/ &
                (field%psi_x - field%psi_axis))
        end do
        do i = 1, 5
            p = limit*(0.2_dp*i - 0.1_dp)
            value(:, i) = [1.0_dp, 0.0_dp]
            do k = 1, 16
                theta = 2*pi*k/16
                x = surface(p, theta)
                phi = 0.3_dp*k
                call bg3d_eval(bg, [x(1)*cos(phi), x(1)*sin(phi), x(3)], f)
                value(:, i) = [min(value(1, i), log(t0/f(BG_T))/2), &
                    max(value(2, i), log(t0/f(BG_T))/2)]
            end do
        end do
        print '(a,f6.3,a,5(2f7.3,2x))', 'limit', limit, '  label on five surfaces', value
        call require(all(value(2, :) - value(1, :) < 0.01_dp), 'one label per surface')
        call require(all(value(1, 2:) > value(2, :4)), 'order of the labels')
    end subroutine core

    !> Point of the surface of the normalised flux p at the angle theta.
    function surface(p, theta) result(x)
        real(dp), intent(in) :: p, theta
        real(dp) :: x(3), lo, hi, mid
        integer :: it
        lo = 0; hi = 1.5_dp
        do it = 1, 50
            mid = (lo + hi)/2
            x = [field%axis(1) + mid*cos(theta), 0.0_dp, field%axis(2) + mid*sin(theta)]
            if ((psi(x)/field%psi0 - field%psi_axis)/(field%psi_x - field%psi_axis) < p .and. &
                mesh_inside(mesh, x)) then
                lo = mid
            else
                hi = mid
            end if
        end do
    end function surface

    !> Charge states of ions in a uniform plasma with hydrogen atoms: the time
    !> in each state against the rate equations dN_z/dt = S N - R N, and its
    !> late values against the balance N_z S_z = N_(z+1) R_(z+1).
    subroutine states()
        integer, parameter :: nz = 4, steps = 20000
        real(dp), parameter :: ne = 1e20_dp, atoms = 2e18_dp, life = 2e-4_dp
        ! the time constants are 1 to 50 us
        real(dp), parameter :: s(0:nz) = [4e-14_dp, 1e-14_dp, 3e-15_dp, 5e-16_dp, 0.0_dp], &
            a(nz) = [2e-16_dp, 4e-16_dp, 6e-16_dp, 8e-16_dp], &
            c(nz) = [1e-14_dp, 2e-14_dp, 4e-14_dp, 6e-14_dp]
        type(edge_bg3d_t), target :: bg
        type(edge_cells_t) :: cells
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: early, late
        real(dp) :: n(0:nz), k(0:nz, 4), time(0:nz, 2), mc(0:nz, 2), h, balance(0:nz), worst(2), &
            rate(0:nz, 0:nz)
        integer :: i
        call tokamak()
        call cells_build(cells, [1.25_dp, 2.75_dp], [-1.45_dp, 1.45_dp], 4, 4, 1)
        call uniform_plasma(bg, ne, 100*qe)
        plasma%bg => bg
        allocate (plasma%atoms(cells%n), source=atoms)
        particle%mass = 12*deuteron/2; particle%nuclear = nz
        particle%rates%kind = RATES_CONSTANT
        allocate (particle%rates%ionisation(0:nz), source=s)
        allocate (particle%rates%recombination(0:nz), source=[0.0_dp, a])
        particle%capture = c
        source%x = reshape([2.0_dp, 0.0_dp, 0.0_dp], [3, 1]); source%cdf = [1.0_dp]
        source%energy = qe; source%charge = 1; source%rate = 1
        control%markers = 4000; control%charge_states = .true.
        control%dt_factor = 0.5_dp
        control%t_max = life/2
        call mc_run(space, plasma, particle, source, control, early, cells)
        control%t_max = life
        call mc_run(space, plasma, particle, source, control, late, cells)
        call require(late%status == MC_OK .and. abs(late%ends(1, MC_TIME) - 1) < 1e-12_dp, 'run')
        ! births of the source are singly charged
        rate = 0
        do i = 0, nz - 1
            rate(i:i + 1, i) = rate(i:i + 1, i) + ne*s(i)*[-1, 1]
            rate(i:i + 1, i + 1) = rate(i:i + 1, i + 1) + (ne*a(i + 1) + atoms*c(i + 1))*[1, -1]
        end do
        n = 0; n(1) = 1; time = 0; h = life/steps
        do i = 1, steps
            k(:, 1) = matmul(rate, n)
            k(:, 2) = matmul(rate, n + h/2*k(:, 1))
            k(:, 3) = matmul(rate, n + h/2*k(:, 2))
            k(:, 4) = matmul(rate, n + h*k(:, 3))
            if (i <= steps/2) time(:, 1) = time(:, 1) + h*(n + h/2*k(:, 1))
            time(:, 2) = time(:, 2) + h*(n + h/2*k(:, 1))
            n = n + h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
        end do
        mc(:, 1) = sum(early%state, 2); mc(:, 2) = sum(late%state, 2)
        balance(0) = 1
        do i = 1, nz
            balance(i) = balance(i - 1)*ne*s(i - 1)/(ne*a(i) + atoms*c(i))
        end do
        balance = balance/sum(balance)
        print '(a,5f9.5)', 'share of the time, orbits   ', mc(:, 2)/life
        print '(a,5f9.5)', '               rate equation', time(:, 2)/life
        print '(a,5f9.5)', 'later half, orbits          ', (mc(:, 2) - mc(:, 1))/(life/2)
        print '(a,5f9.5)', '            balance         ', balance
        worst = [maxval(abs(mc(:, 2) - time(:, 2)))/life, &
            maxval(abs(mc(:, 2) - mc(:, 1) - balance*life/2))/(life/2)]
        ! a state holds for up to 20 us, so 5 independent times in the half
        call require(all(worst < 3.5_dp*0.5_dp/sqrt(5.0_dp*control%markers)), 'charge states')
    end subroutine states

    !> Atoms of one speed v from a flat wall with cosine directions that are
    !> ionised at the rate nu have the density 2 Gamma/v E_2(x nu/v), x from the edge of the plasma.
    subroutine penetration()
        integer, parameter :: strips = 2880, n = 10
        real(dp), parameter :: r0 = 5, half = 0.4_dp, depth = 0.01_dp ! v/nu
        type(edge_solovev_t), target :: unused
        type(edge_bg3d_t), target :: bg
        type(edge_cells_t) :: cells
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_recycling_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp) :: v, flux, x, mu, exact, found, worst, first, wall(2, 5)
        integer :: k, i, j, gap
        wall = reshape([r0 - 2*half, -half, r0, -half, r0, half, r0 - 2*half, half, &
            r0 - 2*half, -half], [2, 5])
        call mesh_add_revolution(mesh, 1, wall, 0.0_dp, 2*pi, strips)
        call mesh_finalize(mesh, 48)
        space%field => unused
        space%mesh => mesh
        call uniform_plasma(bg, 1e20_dp, 10*qe)
        plasma%bg => bg
        v = sqrt(2*3*qe/deuteron)
        particle%mass = deuteron
        particle%rates%kind = RATES_CONSTANT
        allocate (particle%rates%ionisation(0:1), source=[v/depth/1e20_dp, 0.0_dp])
        allocate (particle%rates%recombination(0:1), source=0.0_dp)
        allocate (source%cdf(mesh%ntri), source%side(mesh%ntri), source%fast(mesh%ntri), &
            source%e_fast(mesh%ntri), source=0.0_dp)
        do k = 1, mesh%ntri
            ! the middle of the outer wall
            x = 0
            if (all(abs(hypot(mesh%v(1, :, k), mesh%v(2, :, k)) - r0) < 1e-9_dp)) x = 1
            source%cdf(k) = x
            if (k > 1) source%cdf(k) = source%cdf(k - 1) + x
            source%side(k) = -sign(1.0_dp, mesh%normal(1, k)*mesh%v(1, 1, k) + &
                mesh%normal(2, k)*mesh%v(2, 1, k))
        end do
        source%cdf = source%cdf/source%cdf(mesh%ntri)
        source%rate = 1; source%e_slow = 3
        flux = source%rate/(2*pi*r0*2*half)
        ! cells of a fifth of the depth in the middle of the height
        call cells_build(cells, [r0 - n*depth/5, r0], [-half/2, half/2], n, 1, 1)
        control%markers = 400000; control%until_ionised = .true.; control%dt_factor = 0.02_dp
        control%step_length = depth
        ! The second time the plasma ends two cells before the wall, where its density jumps. Atoms
        ! cross the vacuum freely.
        do gap = 0, 2, 2
            if (gap > 0) cells%empty = [(k > n - gap, k=1, n)]
            call mc_run(space, plasma, particle, source, control, res, cells)
            call require(res%status == MC_OK .and. &
                abs(sum(res%ends(1, :)) + sum(res%tri(TRI_DEPOSIT, :)) - 1) < 1e-10_dp, 'run')
            worst = 0; first = 0
            do k = 1, n - gap
                exact = 0
                do i = 1, 40
                    x = (n - gap - k + (i - 0.5_dp)/40)/5
                    do j = 1, 400
                        mu = (j - 0.5_dp)/400
                        exact = exact + 2*flux/v*exp(-x/mu)/400/40
                    end do
                end do
                found = res%cell(CELL_NUMBER, k)/cell_volume(cells, k)
                if (k == n - gap) first = found/exact
                worst = max(worst, abs(found/exact - 1))
            end do
            print '(a,f7.4,a,f7.4)', 'density at the wall over 2 Gamma/v E_2', first, &
                '  largest deviation within two depths', worst
            call require(worst < 0.02_dp, 'density of the atoms')
        end do
    end subroutine penetration

    !> Molecules from the outer wall of a ring in a uniform plasma. Their density falls as
    !> 2 Gamma/v int_0^inf exp(-u^2 - x nu/(u v)) du, v^2 = T_w/m, for a Maxwellian at the wall.
    !> Nuclei and energy are kept, the products follow the rates, an isotropic collision with an
    !> ion of half the mass takes 4/9 of the difference between 3 T/2 and the energy of the
    !> molecule, and an exchange takes the momentum of an ion from the plasma.
    subroutine molecules()
        real(dp), parameter :: r0 = 5, half = 0.4_dp, width = 0.8_dp, depth = 0.01_dp, n0 = 1e20_dp, &
            t0 = 10, hot = 0.1_dp, k0 = 1e-15_dp
        integer, parameter :: n = 10
        type(edge_solovev_t), target :: unused
        type(edge_bg3d_t), target :: bg, electrons
        type(edge_cells_t) :: cells
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_recycling_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp) :: v, x, u, exact, found, worst, wall(2, 5), broken, want(3), got(3), total, ions, &
            pay, values(BG_NF, 6, 4, 6), flow
        integer :: k, i, j
        wall = reshape([r0 - width, -half, r0, -half, r0, half, r0 - width, half, &
            r0 - width, -half], [2, 5])
        call mesh_add_revolution(mesh, 1, wall, 0.0_dp, 2*pi, 720)
        call mesh_finalize(mesh, 48)
        space%field => unused; space%mesh => mesh
        call uniform_plasma(bg, n0, t0*qe)
        plasma%bg => bg
        plasma%mass = [deuteron]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        particle%mass = deuteron; particle%rates%kind = RATES_CONSTANT
        allocate (particle%rates%ionisation(0:1), particle%rates%recombination(0:1), &
            source=0.0_dp)
        allocate (particle%molecules)
        associate (mol => particle%molecules)
        mol%wall_ev = hot
        allocate (source%cdf(mesh%ntri), source%side(mesh%ntri), source%fast(mesh%ntri), &
            source%e_fast(mesh%ntri), source=0.0_dp)
        do k = 1, mesh%ntri
            x = 0
            if (all(abs(hypot(mesh%v(1, :, k), mesh%v(2, :, k)) - r0) < 1e-9_dp)) x = 1
            source%cdf(k) = x
            if (k > 1) source%cdf(k) = source%cdf(k - 1) + x
            source%side(k) = -sign(1.0_dp, mesh%normal(1, k)*mesh%v(1, 1, k) + &
                mesh%normal(2, k)*mesh%v(2, 1, k))
        end do
        source%cdf = source%cdf/source%cdf(mesh%ntri)
        source%rate = 1; source%wall_ev = hot
        ! Molecules that only break into atoms, which are ionised within a mm.
        particle%rates%ionisation(0) = 2e-13_dp
        v = sqrt(hot*qe/deuteron)
        ! With an impurity there are more electrons than ions of the fuel.
        call uniform_plasma(electrons, 2*n0, t0*qe)
        plasma%electrons => electrons
        call constant_rate(mol%electron(2), v/depth/(2*n0))
        call constant_rate(mol%broken(3), k0)
        call cells_build(cells, [r0 - n*depth/5, r0], [-half/2, half/2], n, 1, 1)
        control%markers = 200000; control%until_ionised = .true.; control%dt_factor = 0.05_dp
        control%step_length = depth
        call mc_run(space, plasma, particle, source, control, res, cells)
        call require(res%status == MC_OK .and. abs(sum(res%ends(1, :)) + &
            sum(res%tri(TRI_DEPOSIT, :)) - 1) < 1e-10_dp, 'beam of molecules')
        worst = 0
        do k = 1, n
            exact = 0
            do i = 1, 10
                x = (n - k + (i - 0.5_dp)/10)/5
                do j = 1, 2000
                    u = (j - 0.5_dp)/400
                    exact = exact + 2*exp(-u**2 - x/u)/400/10/v*0.5_dp/(2*pi*r0*2*half)
                end do
            end do
            found = res%cell(CELL_MOLECULES, k)/cell_volume(cells, k)
            worst = max(worst, abs(found/exact - 1))
        end do
        print '(a,f7.4)', 'decay of the molecules, largest deviation', worst
        call require(worst < 0.02_dp, 'decay of the molecules')
        nullify (plasma%electrons)
        ! Everything at once in a closed box.
        call constant_rate(mol%electron(1), 2*k0); call constant_rate(mol%electron(2), 3*k0)
        call constant_rate(mol%electron(3), k0); call constant_rate(mol%exchange, 4*k0)
        call constant_rate(mol%elastic, 5*k0)
        call constant_rate(mol%broken(1), 3*k0); call constant_rate(mol%broken(2), k0)
        call constant_rate(mol%broken(3), 4*k0)
        particle%rates%ionisation(0) = 2*k0; particle%exchange = 3*k0; particle%recycling = 0.9_dp
        call cells_build(cells, [r0 - width, r0], [-half, half], 1, 1, 1)
        control%markers = 100000; control%dt_factor = 1; control%step_length = 1
        source%fast = 0.3_dp; source%e_fast = 20
        call mc_run(space, plasma, particle, source, control, res, cells)
        call require(res%status == MC_OK, 'all processes')
        total = sum(res%ends(1, :)) + sum(res%tri(TRI_DEPOSIT, :)) - res%roulette
        found = sum(res%tri(TRI_ENERGY, :)) + res%cell(CELL_POWER, 1) + sum(res%ends(2, :)) - &
            res%ends(2, MC_IONISED)
        ions = res%cell(CELL_IONISED, 1) + res%cell(CELL_BORN, 1)
        print '(a,3es10.2)', 'nuclei, ions, energy', total - 1, ions/res%ends(1, MC_IONISED) - 1, &
            found/(res%supplied + res%fragments) - 1
        call require(abs(total - 1) < 1e-10_dp .and. abs(ions/res%ends(1, MC_IONISED) - 1) < &
            1e-10_dp, 'nuclei')
        call require(abs(found/(res%supplied + res%fragments) - 1) < 1e-10_dp, 'energy')
        ! Per molecule broken: D2+ 6 of 10, breaking up into 5/8 ions, 4 exchanges, 1 ion direct.
        broken = res%cell(CELL_MOLECULES, 1)*n0*10*k0
        pay = (3*mol%cost_ion(1) + mol%cost_ion(2) + 4*mol%caught*t0)/8
        want = [(6*(5.0_dp/8) - 4 + 1)/10, (2*mol%cost(1) + 3*mol%cost(2) + mol%cost(3) + 6*pay)/10, &
            2*(3*mol%gain(2) + mol%gain(3) + 6*(3*mol%gain_ion(1) + mol%gain_ion(2) + &
            2*mol%caught*t0)/8)/10]
        got = [res%cell(CELL_BORN, 1), res%cell(CELL_ELECTRON, 1)/qe, res%fragments/qe]/broken
        print '(a,3f9.4,a,3f9.4)', 'ions, energy paid, energy of the fragments per molecule', &
            got, '  expected', want
        call require(abs(got(1) - want(1)) < 0.015_dp .and. all(abs(got(2:)/want(2:) - 1) < &
            0.01_dp), 'products')
        ! Elastic collisions of molecules whose fragments reach the wall at once.
        call constant_rate(mol%electron(2), k0/10)
        mol%electron([1, 3])%form = 0; mol%exchange%form = 0
        particle%rates%ionisation = 0; particle%exchange = 0; particle%recycling = 0
        source%fast = 0
        call mc_run(space, plasma, particle, source, control, res, cells)
        want(1) = -4.0_dp/9*5*k0*n0*(1.5_dp*t0*qe*res%cell(CELL_MOLECULES, 1) - &
            res%cell(CELL_ENERGY_MOLECULES, 1))
        print '(a,f9.4)', 'heat of elastic collisions', res%cell(CELL_POWER, 1)/want(1)
        call require(abs(res%cell(CELL_POWER, 1)/want(1) - 1) < 0.02_dp, 'elastic collisions')
        ! Exchange in a plasma that flows along the field.
        flow = 2*sqrt(t0*qe/deuteron)
        values = 0; values(BG_N, :, :, :) = n0; values(BG_T, :, :, :) = t0*qe
        values(BG_U, :, :, :) = flow
        call bg3d_given(bg, 2*pi, [(r0 - 1 + 0.3_dp*i, i=0, 5)], [(-0.5_dp + 0.2_dp*i, i=0, 5)], &
            values, k)
        call require(k == 0, 'plasma with a flow')
        mol%elastic%form = 0
        call constant_rate(mol%exchange, k0)
        call mc_run(space, plasma, particle, source, control, res, cells)
        want(1) = -deuteron*flow*res%cell(CELL_MOLECULES, 1)*n0*k0
        print '(a,f9.4)', 'momentum of the exchange', res%cell(CELL_MOMENTUM, 1)/want(1)
        call require(abs(res%cell(CELL_MOMENTUM, 1)/want(1) - 1) < 0.02_dp, 'momentum')
        end associate
    end subroutine molecules

    !> Atoms of one energy and all directions in a cold plasma that flows along the field. They
    !> exchange their charge at a rate that grows with the energy in the frame of the plasma and
    !> with its temperature, and then move with it until they are ionised.
    subroutine beam()
        use milca_edge_atomic_data, only: atomic_provenance_t, atomic_log_poly, ATOMIC_RATE, &
            ATOMIC_OK
        real(dp), parameter :: n0 = 1e20_dp, s = 1e-12_dp, t0 = 0.02_dp, e0 = 30, proton = &
            1.67262192369e-27_dp
        type(edge_solovev_t), target :: unused
        type(edge_bg3d_t), target :: bg
        type(edge_cells_t) :: cells
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        type(atomic_provenance_t) :: p
        real(dp) :: wall(2, 5), values(BG_NF, 6, 4, 6), flow, v, c, k, want
        integer :: i
        wall = reshape([1.5_dp, -0.5_dp, 2.5_dp, -0.5_dp, 2.5_dp, 0.5_dp, 1.5_dp, 0.5_dp, 1.5_dp, &
            -0.5_dp], [2, 5])
        call mesh_add_revolution(mesh, 1, wall, 0.0_dp, 2*pi, 90)
        call mesh_finalize(mesh, 24)
        space%field => unused; space%mesh => mesh
        v = sqrt(2*e0*qe/deuteron); flow = 0.8_dp*v
        values = 0; values(BG_N, :, :, :) = n0; values(BG_T, :, :, :) = t0*qe
        values(BG_U, :, :, :) = flow
        call bg3d_given(bg, 2*pi, [(1.2_dp + 0.3_dp*i, i=0, 5)], [(-0.75_dp + 0.3_dp*i, i=0, 5)], &
            values, i)
        call require(i == 0, 'plasma with a flow')
        plasma%bg => bg
        plasma%mass = [deuteron]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        particle%mass = deuteron; particle%rates%kind = RATES_CONSTANT
        allocate (particle%rates%ionisation(0:1), source=[s, 0.0_dp])
        allocate (particle%rates%recombination(0:1), source=0.0_dp)
        ! s (T m_H/m)/t0 (E/e0) with E that of hydrogen of this velocity.
        p%x_range = [1e-3_dp, 1e3_dp]; p%second_range = [1e-4_dp, 1e4_dp]; p%second_unit = 'eV'
        allocate (particle%exchange_data)
        call atomic_log_poly(particle%exchange_data, ATOMIC_RATE, reshape([0.0_dp, 1.0_dp, &
            1.0_dp, 0.0_dp], [2, 2]), s/t0, 1/e0, p, i)
        call require(i == ATOMIC_OK, 'rate of a beam')
        source%x = reshape([2.0_dp, 0.0_dp, 0.0_dp], [3, 1]); source%cdf = [1.0_dp]
        source%energy = e0*qe; source%rate = 1
        call cells_build(cells, [1.5_dp, 2.5_dp], [-0.5_dp, 0.5_dp], 1, 1, 1)
        control%markers = 400000; control%until_ionised = .true.; control%t_max = 1
        control%dt_factor = 1; control%step_length = 1
        call mc_run(space, plasma, particle, source, control, res, cells)
        call require(res%status == MC_OK .and. abs(res%ends(1, MC_IONISED) - 1) < 1e-10_dp, 'run')
        ! Energy times life: e0/(s + k) and then that of the flow over s for the share k/(s + k).
        want = 0
        do i = 1, 2000
            c = (i - 0.5_dp)/1000 - 1
            k = s*(proton/deuteron)**2*(1 + 0.64_dp - 1.6_dp*c)
            want = want + (e0 + 0.64_dp*e0*k/s)/(s + k)*qe/n0/2000
        end do
        print '(a,f9.5)', 'energy of atoms with a rate by energy', res%cell(CELL_ENERGY, 1)/want
        ! 400000 exponential lives scatter by 0.2 %. Thermal motion at 0.02 eV adds less than 0.1 %.
        call require(abs(res%cell(CELL_ENERGY, 1)/want - 1) < 0.01_dp, 'rate by energy')
    end subroutine beam
    !> Atoms from a wall of carbon, released at its temperature by one half and sputtered by
    !> the other: mean energy 2 T of the flux of a gas and that of the cut Thompson distribution.
    !> They have the mass of deuterium, cross to the other wall and sputter there. The share
    !> part (1 - part) of their energy less the bond is the largest of what they sputter.
    subroutine release()
        real(dp), parameter :: bond = 7.4_dp, top = 400, hot = 0.05_dp
        integer, parameter :: n = 200000, steps = 100000
        type(edge_solovev_t), target :: unused
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_wall_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp), parameter :: wall_mass = 1.99447e-26_dp
        real(dp) :: e, f, mean(2), found(2), bound, part
        integer :: k, i
        call mesh_add_revolution(mesh, 1, reshape([4.0_dp, -0.5_dp, 5.0_dp, -0.5_dp, 5.0_dp, 0.5_dp, &
            4.0_dp, 0.5_dp, 4.0_dp, -0.5_dp], [2, 5]), 0.0_dp, 2*pi, 360)
        call mesh_finalize(mesh, 48)
        space%field => unused; space%mesh => mesh
        particle%mass = deuteron
        allocate (particle%wall(1))
        particle%wall%yield = WALL_DATA_CONSTANT; particle%wall%y = 0.1_dp; particle%wall%self = .false.
        particle%wall%m_wall = 12.011_dp; particle%wall%e_bind = bond
        allocate (source%cdf(2*mesh%ntri), source%side(2*mesh%ntri), source%emax(2*mesh%ntri))
        source%cdf = [(real(k, dp)/(2*mesh%ntri), k=1, 2*mesh%ntri)]
        do k = 1, mesh%ntri
            source%side(k::mesh%ntri) = merge(1, -1, mesh_inside(mesh, sum(mesh%v(:, :, k), 2)/3 + &
                1e-4_dp*mesh%normal(:, k)))
        end do
        source%emax(:mesh%ntri) = 0; source%emax(mesh%ntri + 1:) = top
        source%rate = 1; source%wall_ev = hot; source%e_bind = bond
        control%markers = n; control%until_ionised = .true.; control%step_length = 1
        control%dt_factor = 1
        call mc_run(space, plasma, particle, source, control, res)
        call require(res%status == MC_OK .and. abs(sum(res%tri(TRI_DEPOSIT, :)) - 1) < 1e-10_dp, &
            'atoms of the wall')
        mean = 0; bound = 0
        part = 4*particle%mass*wall_mass/(particle%mass + wall_mass)**2
        do i = 1, steps
            e = (i - 0.5_dp)*top/steps
            f = e/(e + bond)**3
            mean = mean + [f, f*e]
            bound = bound + f*max(part*(1 - part)*e - bond, 0.0_dp)
        end do
        mean(2) = (2*hot + mean(2)/mean(1))/2
        bound = 0.1_dp*bound/mean(1)/2
        found = [sum(res%tri(TRI_ENERGY, :))/qe, sum(res%tri(TRI_BOUND, :))]
        print '(a, 4f9.4)', 'mean energy of released and sputtered atoms, exact, largest energy', &
            found(1), mean(2), found(2), bound
        ! Four deviations of the means, whose spread is below 60 and 0.1 x 15 eV.
        call require(abs(found(1) - mean(2)) < 4*60/sqrt(real(n, dp)), 'energies')
        call require(abs(found(2) - bound) < 4*1.5_dp/sqrt(real(n, dp)), 'largest energies')
        call require(abs(sum(res%tri(TRI_YIELD, :)) - 0.1_dp) < 1e-9_dp, 'yield')
    end subroutine release

    !> Ions of a Maxwellian that drifts into the wall and along it. Their mean energy is T times
    !> 2 + V_s^2 + V_n^2 + (1 - 1/g)/2, g = 1 + pi^(1/2) V_n (1 + erf(V_n)) exp(V_n^2), with the
    !> speeds over (2 T/m)^(1/2) [EIRENE manual, Eq. (1.78)], and the part of the motion along the
    !> wall is T (1 + V_s^2). Then the source: a wall that reflects all ions with a third of their
    !> energy where the returning share is 0.8, all others as molecules, off points into the
    !> direction given.
    subroutine impact()
        use milca_plasma_mc, only: ion_impact
        integer, parameter :: n = 200000
        real(dp), parameter :: t = 7, drop = 20, speeds(2, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp, 1.1_dp, 0.0_dp, 0.4_dp, 0.9_dp], [2, 4])
        type(mc_recycling_source_t) :: source
        type(rng_t) :: g
        type(orbit_t) :: o
        real(dp) :: v, w(3), mean(2), want(2), part, found(3), weight, square(2)
        integer :: i, k
        call marker_rng(3_int64, 1, g)
        v = sqrt(2*t*qe/deuteron)
        do k = 1, size(speeds, 2)
            mean = 0; square = 0
            do i = 1, n
                call ion_impact(g, deuteron, t, [v*speeds(:, k), 0.0_dp], &
                    merge(drop, 0.0_dp, k == 4), w)
                want = deuteron*[sum(w**2), sum(w(2:3)**2)]/(2*qe)
                mean = mean + want/n; square = square + want**2/n
            end do
            associate (a => speeds(1, k), b => speeds(2, k))
                part = 1 + sqrt(pi)*a*(1 + erf(a))*exp(a**2)
                want = t*[2 + b**2 + a**2 + (1 - 1/part)/2, 1 + b**2]
                if (k == 4) want(1) = want(1) + drop
            end associate
            square = sqrt((square - mean**2)/n)
            print '(a, 2f6.2, 4f9.4)', 'drift, energy and that along the wall, exact', speeds(:, k), &
                mean, want
            call require(all(abs(mean - want) < 4*square), 'impact of the ions')
        end do
        source%x = reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], [3, 2])
        source%inward = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, -1.0_dp], [3, 2])
        source%cdf = [0.3_dp, 1.0_dp]; source%wall_ev = 0.1_dp
        allocate (source%impact)
        source%impact%t = [5.0_dp, 10.0_dp]; source%impact%sheath = [0.0_dp, 0.0_dp]
        source%impact%drift = reshape([(0.0_dp, i=1, 6)], [3, 2])
        source%impact%recycling = 0.8_dp
        source%impact%wall%reflection = WALL_DATA_CONSTANT
        source%impact%wall%r_n = 0.4_dp; source%impact%wall%r_e = 0.4_dp/3
        found = 0
        do i = 1, n
            o%mass = deuteron
            call source%launch(g, space, o, weight)
            k = merge(1, 2, o%x(1) < 2)
            call require(dot_product(o%v, source%inward(:, k)) > 0, 'direction of the atom')
            if (o%mass > 1.5_dp*deuteron) cycle
            found = found + [1.0_dp, merge(1.0_dp, 0.0_dp, k == 1), &
                deuteron*sum(o%v**2)/(2*qe)]/n
        end do
        print '(a, 3f9.4)', 'atoms, part of the first place, mean energy', found(1), &
            found(2)/found(1), found(3)/found(1)
        ! Mean of 2 T/3, with a spread of the energy of 2^(1/2) T/3 below 6 eV.
        call require(abs(found(1) - 0.5_dp) < 4*0.5_dp/sqrt(real(n, dp)), 'share of the atoms')
        call require(abs(found(2)/found(1) - 0.3_dp) < 4*0.5_dp/sqrt(n/2.0_dp), 'places')
        call require(abs(found(3)/found(1) - 2*(0.3_dp*5 + 0.7_dp*10)/3) < 4*6/sqrt(n/2.0_dp), &
            'energy of the atoms')
        ! Ions that drift with 3 v about the axis at (1, 2, 3), along the wall with the normal
        ! (1, 0, 0) with the part 1/5^(1/2) and into it with 2/5^(1/2). A mirror keeps the motion
        ! along the wall but for the speed, which falls by (r_e/r_n)^(1/2), here 1/3^(1/2).
        source%impact%drift(2, :) = 3*v; source%cdf = [1.0_dp, 1.0_dp]
        do k = 0, 2
            source%impact%wall%mirror = 0.5_dp*k
            found = 0; square = 0
            do i = 1, n
                o%mass = deuteron
                call source%launch(g, space, o, weight)
                if (o%mass > 1.5_dp*deuteron) cycle
                found = found + [1.0_dp, o%v(2), o%v(3)]/n
                square = square + o%v(2:3)**2/n
            end do
            want = [3*v/sqrt(15.0_dp)*source%impact%wall%mirror, 0.0_dp]
            square = sqrt(square/found(1)/(found(1)*n))
            print '(a, f4.1, 3es12.4)', 'mirror, speed of the atoms along the wall, exact', &
                source%impact%wall%mirror, found(2:3)/found(1), want(1)
            call require(all(abs(found(2:3)/found(1) - want) < 4*square), 'direction of the ions')
        end do
    end subroutine impact

    subroutine constant_rate(data, value)
        use milca_edge_atomic_data, only: atomic_data_t, atomic_provenance_t, atomic_log_poly, &
            ATOMIC_RATE, ATOMIC_OK
        type(atomic_data_t), intent(out) :: data
        real(dp), intent(in) :: value
        type(atomic_provenance_t) :: p
        integer :: status
        p%x_range = [1e-3_dp, 1e5_dp]
        call atomic_log_poly(data, ATOMIC_RATE, reshape([0.0_dp], [1, 1]), value, 1.0_dp, p, status)
        call require(status == ATOMIC_OK, 'constant rate')
    end subroutine constant_rate

    !> Fluid particles that diffuse along the field keep a uniform density
    !> uniform, although the field is stronger on the inner side: the mean of a
    !> function that vanishes at the boundary of the closed surfaces stays.
    subroutine parallel()
        integer, parameter :: n = 40000
        real(dp), parameter :: width = 12 ! [m], poloidal turns are 20 to 50 m
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_volume_source_t) :: source
        type(edge_cells_t) :: cells
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp) :: mean, square, d
        integer :: k, m
        call tokamak()
        call cells_build(cells, [1.3_dp, 2.7_dp], [-1.1_dp, 1.1_dp], 14, 22, 1)
        call mc_volume_source(source, cells, [(1.0_dp, k=1, cells%n)], 1e-9_dp*qe, 1.0_dp)
        particle%mass = deuteron
        particle%d_parallel = width**2/2
        control%markers = n; control%places = .true.; control%t_max = 1; control%dt_factor = 1
        control%step_length = 0.35_dp
        call mc_run(space, plasma, particle, source, control, res)
        call require(res%status == MC_OK, 'run')
        mean = 0; square = 0
        do m = 1, n
            if (norm2(res%place(:, 2, m)) < 1) cycle
            d = side(res%place(:, 2, m)) - side(res%place(:, 1, m))
            mean = mean + d/n
            square = square + d**2/n
        end do
        print '(a,es10.2,a,es9.2)', 'outward shift of a uniform density [m]', mean, ' +-', &
            sqrt(square/n)
        call require(abs(mean) < 3.5_dp*sqrt(square/n), 'uniform density')
        call require(square > 0.02_dp**2, 'motion')
    end subroutine parallel

    real(dp) function side(x)
        real(dp), intent(in) :: x(3)
        side = 0
        if (mesh_inside(mesh, x) .and. x(3) > field%xpoint(2)) side = (hypot(x(1), x(2)) - 2)* &
            max(1 - (psi(x)/field%psi0 - field%psi_axis)/(field%psi_x - field%psi_axis), 0.0_dp)
    end function side

    !> Particles born at the distance e from the centre of a sphere of radius
    !> a in a purely toroidal field. Diffusion across this field acts on the
    !> axisymmetric part of the density as diffusion in all directions, so
    !> that sum 2 (-1)^(k+1) sinc(k pi e/a) exp(-(k pi/a)^2 D t) are left.
    subroutine sphere()
        integer, parameter :: n = 64, markers = 40000, steps = 400
        real(dp), parameter :: a = 2, e = 1, time(3) = [0.05_dp, 0.12_dp, 0.25_dp]
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp) :: arc(2, 0:n), left, exact, wide, c, h
        integer :: k, i
        do k = 0, n
            arc(:, k) = a*[sin(pi*k/n), -cos(pi*k/n)]
        end do
        call mesh_add_revolution(mesh, 1, arc, 0.0_dp, 2*pi, 180)
        call mesh_finalize(mesh, 32)
        field%psi0 = 1e-9_dp
        space%field => field
        space%mesh => mesh
        source%x = reshape([e, 0.0_dp, 0.0_dp], [3, 1]); source%cdf = [1.0_dp]
        source%energy = 1e-6_dp*qe; source%charge = 1; source%rate = 1
        particle%mass = deuteron
        particle%d_perp = a**2; particle%d_parallel = 1e-12_dp
        control%markers = markers; control%dt_factor = 1
        do i = 1, size(time)
            control%t_max = time(i)
            h = time(i)/steps
            control%step_length = sqrt(2*source%energy/deuteron)*h
            call mc_run(space, plasma, particle, source, control, res)
            left = res%ends(1, MC_TIME)
            ! steps of the width s see an absorbing wall 0.5826 s farther out
            wide = a + 0.5826_dp*sqrt(2*particle%d_perp*h)
            exact = 0
            do k = 1, 40
                c = k*pi*e/wide
                exact = exact - 2*(-1)**k*sin(c)/c*exp(-(k*pi/wide)**2*particle%d_perp*time(i))
            end do
            print '(a,f6.3,a,2f9.5,a,f8.5)', 'D t/a^2', time(i), '  share left, exact', left, &
                exact, ' +-', sqrt(exact*(1 - exact)/markers)
            call require(abs(left - exact) < 3.5_dp*sqrt(exact*(1 - exact)/markers), 'sphere')
        end do
    end subroutine sphere

    !> Atoms from the centre of a sphere that reflects the share 0.2 + 0.6 cos^2
    !> of them with half of their energy. The first impact is normal, 0.8.
    !> Atoms that leave a sphere with a cosine distribution meet it again with
    !> one, 0.2 + 0.6/2, so 1 + 0.8/(1 - 0.5) impacts bring the energy
    !> 1 + 0.4/(1 - 0.25) of the first one.
    subroutine bounce()
        use milca_edge_atomic_data, only: atomic_table, atomic_provenance_t, &
            ATOMIC_REFLECTION_N, ATOMIC_REFLECTION_E, ATOMIC_OK
        use milca_edge_impurity_surface, only: WALL_DATA_SET
        integer, parameter :: n = 64, markers = 40000
        real(dp), parameter :: exact(2) = [2.6_dp, 1 + 0.4_dp/0.75_dp]
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        type(atomic_provenance_t) :: p
        real(dp) :: arc(2, 0:n), angle(31), share(4, 31), found(2)
        integer :: k, st(2)
        do k = 0, n
            arc(:, k) = 2*[sin(pi*k/n), -cos(pi*k/n)]
        end do
        call mesh_add_revolution(mesh, 1, arc, 0.0_dp, 2*pi, 180)
        call mesh_finalize(mesh, 32)
        field%psi0 = 1e-9_dp
        space%field => field
        space%mesh => mesh
        ! the field ends on the axis
        source%x = reshape([1e-3_dp, 0.0_dp, 0.0_dp], [3, 1]); source%cdf = [1.0_dp]
        source%energy = 100*qe; source%rate = 1
        angle = [(min(3.0_dp*k, 89.5_dp), k=0, 30)]
        share = spread(0.2_dp + 0.6_dp*cos(angle*pi/180)**2, 1, 4)
        allocate (particle%wall(1))
        p%second_unit = 'deg'
        associate (wall => particle%wall(1))
            wall%reflection = WALL_DATA_SET
            call atomic_table(wall%r_n_data, ATOMIC_REFLECTION_N, [1.0_dp, 1e1_dp, 1e2_dp, 1e3_dp], angle, &
                share, p, st(1))
            call atomic_table(wall%r_e_data, ATOMIC_REFLECTION_E, [1.0_dp, 1e1_dp, 1e2_dp, 1e3_dp], angle, &
                share/2, p, st(2))
        end associate
        call require(all(st == ATOMIC_OK), 'tables')
        particle%mass = deuteron
        control%markers = markers; control%dt_factor = 1; control%step_length = 5
        call mc_run(space, plasma, particle, source, control, res)
        found = [sum(res%tri(TRI_COUNT, :)), sum(res%tri(TRI_ENERGY, :))/source%energy]
        print '(a,4f8.4)', 'impacts and energy, exact', found, exact
        ! the numbers spread by 1.5 and 0.4 per atom
        call require(all(abs(found - exact) < 4*[1.5_dp, 0.4_dp]/sqrt(real(markers, dp))), &
            'reflection')
        ! A wall that keeps a tenth of all atoms is hit ten times, whatever it reflects.
        particle%recycling = 0.9_dp; particle%recycling_of_all = .true.
        call mc_run(space, plasma, particle, source, control, res)
        found(1) = sum(res%tri(TRI_COUNT, :))
        print '(a,f8.4)', 'impacts with a tenth kept, exact 10', found(1)
        call require(abs(found(1) - 10) < 4*sqrt(90.0_dp/markers), 'share of all atoms kept')
    end subroutine bounce

    !> Radial diffusion of ions of one energy that scatter in pitch alone, on
    !> infinitely heavy ions with nu_D q R/v = collisionality, against the
    !> drift kinetic equation on the same surface.
    subroutine mono(collisionality, markers)
        real(dp), intent(in) :: collisionality
        integer, intent(in) :: markers
        integer, parameter :: nt = 65
        type(mc_point_source_t) :: source
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(edge_bg3d_t), target :: bg
        type(mono_coefficients_t) :: c
        real(dp) :: b(nt), kappa, way, v, nu, exact, mean, error, i_pol, q, time(2), &
            classical
        integer :: st
        call tokamak()
        call flux_surface(0.5_dp, source, b, kappa, way, q)
        source%energy = 100*qe; source%charge = 1; source%rate = 1
        v = sqrt(2*source%energy/deuteron)
        i_pol = field%r0*field%b0
        nu = collisionality/(q*field%r0) ! [1/m]
        call mono_coefficients(b, kappa, nu, 120, c, st)
        call require(st == MONO_OK, 'drift kinetics')
        exact = (i_pol*deuteron*v/qe)**2*v*c%d11
        ! classical diffusion of a centre when the pitch changes: the velocity in
        ! one direction spreads as <dv^2> = 2/3 nu v^2 dt, the centre by dv/Omega
        classical = nu*v/3*(deuteron*v/qe)**2*gradient_over_field(source)
        exact = exact + classical
        ! deflection on heavy ions Z^2 n e^4 L/(4 pi eps0^2 m^2 v^3), Z = 100, so
        ! that the electrons do nothing
        plasma%mass = [1e6_dp*deuteron]; plasma%charge = [100.0_dp]; plasma%share = [1.0_dp]
        plasma%coulomb_log = 15
        call uniform_plasma(bg, 1e-4_dp*nu*v*4*pi*(8.8541878128e-12_dp*deuteron)**2*v**3/ &
            (qe**4*plasma%coulomb_log), source%energy)
        plasma%bg => bg
        particle%mass = deuteron
        ! until the pitch is forgotten and, with many collisions, the density has
        ! spread along the field line
        time = [1, 2]*(4 + 12*collisionality**2)/(nu*v)
        call spread_of_flux(source, plasma, particle, time, markers, mean, error)
        print '(a,f7.3,a,f6.2,4(a,f8.4))', 'nu q R/v', collisionality, '  q', q, &
            '  classical', classical/exact, '  D over drift kinetics', mean/exact, ' +-', &
            error/exact
        call require(abs(mean/exact - 1) < 3*error/exact, 'radial diffusion')
    end subroutine mono

    !> Fully ionised carbon, a trace in thermal deuterium of the temperature t
    !> [eV], with drag, diffusion in energy and pitch and classical diffusion:
    !> its radial diffusion against the kinetic equation with the linearised
    !> collision operator.
    subroutine impurity(t, markers)
        real(dp), intent(in) :: t
        integer, intent(in) :: markers
        integer, parameter :: nt = 33
        real(dp), parameter :: z = 6, dalton = 1.66053906892e-27_dp, carbon = 12*dalton, &
            density = 1e20_dp, logarithm = 15, eps0 = 8.8541878128e-12_dp
        type(mc_point_source_t) :: source
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(edge_bg3d_t), target :: bg
        type(impurity_surface_t) :: kinetic
        type(moment_collisions_t) :: pair
        real(dp) :: b(nt), kappa, way, q, nu, c, exact, speed, mean, error, classical
        integer :: st
        call tokamak()
        call flux_surface(0.5_dp, source, b, kappa, way, q)
        classical = gradient_over_field(source)/(field%r0*field%b0)**2
        ! |B| in tesla and the toroidal flux as radius, the full operator needs a
        ! surface with toroidal angles
        call impurity_surface(spread(b, 2, 3), 1, 1/(kappa*field%r0*field%b0), 0.0_dp, kappa, &
            1.0_dp, classical, 60, kinetic, st)
        call require(st == IMPURITY_OK, 'surface')
        call impurity_pair(deuteron/dalton, carbon/dalton, pair, st)
        call require(st == IMPURITY_OK, 'collisions')
        ! the electrons, which the kinetic equation leaves out, rub a slow ion as
        ! much as sqrt(m_e/m_D) times the deuterium
        call impurity_coefficients(kinetic, pair, 1.0_dp, density*(1 + sqrt(electron/deuteron)), &
            t, 0.0_dp, 0.0_dp, 0.0_dp, z, 1e-8_dp*density, exact, speed, st, logarithm)
        call require(st == IMPURITY_OK, 'drift kinetics')
        exact = exact*(kappa*field%r0*field%b0)**2 ! of the poloidal flux
        call uniform_plasma(bg, density, t*qe)
        plasma%bg => bg
        space%bg => bg
        plasma%mass = [deuteron]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        plasma%coulomb_log = logarithm
        source%energy = 0; source%charge = z; source%rate = 1
        particle%mass = carbon
        ! drag of a slow heavy ion
        nu = 4*sqrt(2*pi*deuteron)*density*z**2*qe**4*logarithm/ &
            (3*(4*pi*eps0)**2*carbon*(t*qe)**1.5_dp)
        c = nu/(kappa*field%r0*field%b0/field%r0*sqrt(2*t*qe/carbon))
        call spread_of_flux(source, plasma, particle, [1, 2]*(4 + 12*c**2)/nu, markers, mean, &
            error)
        print '(a,f7.3,3(a,f8.4))', 'nu q R/v', c, '  D of carbon over drift kinetics', &
            mean/exact, ' +-', error/exact
        call require(abs(mean/exact - 1) < 3*error/exact, 'radial diffusion')
    end subroutine impurity

    !> Diffusion coefficient of the flux and its error from the variance
    !> between two times.
    subroutine spread_of_flux(source, plasma, particle, time, markers, mean, error)
        type(mc_point_source_t), intent(in) :: source
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: time(2)
        integer, intent(in) :: markers
        real(dp), intent(out) :: mean, error
        integer, parameter :: batches = 20
        type(mc_control_t) :: control
        type(mc_result_t) :: early, late
        real(dp) :: d(batches)
        integer :: k, m
        control%markers = markers; control%places = .true.
        control%step_length = 8; control%dt_factor = 0.05_dp
        control%t_max = time(1)
        call mc_run(space, plasma, particle, source, control, early)
        control%t_max = time(2)
        call mc_run(space, plasma, particle, source, control, late)
        call require(abs(late%ends(1, MC_TIME) - 1) < 1e-10_dp, 'no losses')
        d = 0
        do m = 1, markers
            k = mod(m, batches) + 1
            d(k) = d(k) + (psi(late%place(:, 2, m)) - psi(late%place(:, 1, m)))**2 - &
                (psi(early%place(:, 2, m)) - psi(early%place(:, 1, m)))**2
        end do
        d = d*batches/markers/(2*(time(2) - time(1)))
        mean = sum(d)/batches
        error = sqrt(sum((d - mean)**2)/(batches*(batches - 1)))
    end subroutine spread_of_flux

    !> Plasma of one density and temperature at rest in the box of the wall.
    subroutine uniform_plasma(bg, n, t)
        type(edge_bg3d_t), intent(out) :: bg
        real(dp), intent(in) :: n, t
        real(dp) :: r(8), z(8), values(BG_NF, 8, 4, 8)
        integer :: k, st
        r = [(1.2_dp + 1.6_dp*(k - 1)/7, k=1, 8)]
        z = [(-1.5_dp + 3.0_dp*(k - 1)/7, k=1, 8)]
        values = 0
        values(BG_N, :, :, :) = n
        values(BG_T, :, :, :) = t
        call bg3d_given(bg, 2*pi, r, z, values, st)
        call require(st == 0, 'plasma')
    end subroutine uniform_plasma

    !> Points of the surface of the normalised flux p, |B| at the uniform
    !> Boozer angles of the drift kinetic equation, kappa = b.grad theta/|B|,
    !> the length of a poloidal turn and the safety factor.
    subroutine flux_surface(p, source, b, kappa, way, q)
        real(dp), intent(in) :: p
        type(mc_point_source_t), intent(inout) :: source
        real(dp), intent(out) :: b(:), kappa, way, q
        real(dp), parameter :: h = 2e-3_dp
        real(dp), allocatable :: x(:, :), bl(:), bm(:)
        real(dp) :: y(3), k1(3), k2(3), k3(3), k4(3), f, s, old
        integer :: k, n, i
        allocate (x(3, 100000), bl(100000), bm(100000))
        y = surface(p, 0.0_dp)
        n = 0
        q = 0; way = 0
        do k = 1, 100000
            call direction(y, k1, bm(k))
            x(:, k) = [hypot(y(1), y(2)), 0.0_dp, y(3)]
            bl(k) = 0
            if (k > 1) bl(k) = bl(k - 1) + h*(bm(k) + bm(k - 1))/2
            if (k > 100 .and. (x(3, k) - field%axis(2))*(x(3, max(k - 1, 1)) - field%axis(2)) &
                <= 0 .and. x(1, k) > field%axis(1)) exit
            old = atan2(y(2), y(1))
            call direction(y + h/2*k1, k2, f)
            call direction(y + h/2*k2, k3, f)
            call direction(y + h*k3, k4, f)
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            q = q + abs(modulo(atan2(y(2), y(1)) - old + pi, 2*pi) - pi)/(2*pi)
            n = k
        end do
        call require(n < 99999, 'surface')
        ! the last step ends on the surface at the start
        f = (x(3, n) - field%axis(2))/(x(3, n) - x(3, n + 1))
        way = (n - 1 + f)*h
        s = bl(n) + f*(bl(n + 1) - bl(n))
        kappa = 2*pi/s
        i = 1
        do k = 1, size(b)
            f = s*(k - 1)/size(b)
            do while (bl(i + 1) < f)
                i = i + 1
            end do
            b(k) = bm(i) + (f - bl(i))/(bl(i + 1) - bl(i))*(bm(i + 1) - bm(i))
        end do
        source%x = x(:, :n)
        if (allocated(source%cdf)) deallocate (source%cdf)
        allocate (source%cdf(n))
        f = 0
        do k = 1, n
            f = f + 1/bm(k)
            source%cdf(k) = f
        end do
        source%cdf = source%cdf/f
    end subroutine flux_surface

    !> Mean of |grad psi|^2/B^2 on the surface. grad psi = R B_poloidal.
    real(dp) function gradient_over_field(source) result(mean)
        type(mc_point_source_t), intent(in) :: source
        real(dp) :: d(3), bmod
        integer :: k
        mean = 0
        do k = 1, size(source%cdf)
            call direction(source%x(:, k), d, bmod)
            mean = mean + (source%cdf(k) - merge(source%cdf(max(k - 1, 1)), 0.0_dp, k > 1))* &
                source%x(1, k)**2*(d(1)**2 + d(3)**2)
        end do
    end function gradient_over_field

    subroutine direction(x, d, bmod)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: d(3), bmod
        integer :: status
        call field%eval(x, d, status)
        bmod = norm2(d)
        d = d/bmod
    end subroutine direction

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAILED: '//what
        error stop 1
    end subroutine require
end program test_plasma_mc
