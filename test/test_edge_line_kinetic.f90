module line_case_field
    ! Straight helical lines between two horizontal plates.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, FIELD_OK
    implicit none
    type, extends(edge_field_t) :: helical_field_t
        real(dp) :: f = 30, up = 0.3_dp
    contains
        procedure :: eval => helical_eval
    end type
contains
    subroutine helical_eval(self, x, b, status, jac)
        class(helical_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: r2
        r2 = x(1)**2 + x(2)**2
        b = [-self%f*x(2)/r2, self%f*x(1)/r2, self%up]
        status = FIELD_OK
        if (.not. present(jac)) return
        jac = 0
        jac(1, 1) = 2*self%f*x(1)*x(2)/r2**2
        jac(1, 2) = self%f*(x(2)**2 - x(1)**2)/r2**2
        jac(2, 1) = self%f*(x(2)**2 - x(1)**2)/r2**2
        jac(2, 2) = -jac(1, 1)
    end subroutine helical_eval
end module line_case_field

!> Checks of the drift kinetics along a field line, docs/edge-line-kinetics.md.
program test_edge_line_kinetic
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth, COLLOP_FULL, &
        COLLOP_TEST_PARTICLE
    use milca_edge_line_kinetic
    use milca_line_heat, only: mesh_line, LINE_OK
    use milca_edge_fieldline, only: fieldline_follow
    use milca_transport_profiles, only: free_path_length
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_grid_t, fa_build, FA_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_heat_3d, only: heat_model_t, heat_state_t, heat_coulomb, heat_solve, HEAT_OK
    use line_case_field, only: helical_field_t
    use milca_edge_wall_mc, only: wall_mc_t, wall_mc_slab
    use milca_edge_wall_slab, only: wall_slab_t, wall_slab_solve
    use milca_species, only: qe => elementary_charge_si, m_e => electron_mass_si
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), deuteron = 3.3435837768e-27_dp, &
        edges(0:6) = [0.0_dp, 0.8_dp, 1.8_dp, 2.6_dp, 3.5_dp, 4.6_dp, 6.0_dp], &
        logarithm = 15, eps0 = 8.8541878128e-12_dp, &
        density = 1e19_dp, temperature = 100*qe
    character(32) :: check
    call get_command_argument(1, check)
    select case (check)
    case ('conduction'); call conduction()
    case ('streaming'); call free_streaming()
    case ('cone'); call cone_edge()
    case ('losses'); call losses()
    case ('limit'); call limit()
    case ('mirror'); call mirror()
    case ('mesh'); call mesh()
    case default; error stop 'unknown check'
    end select
contains
    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAILED: '//what
        error stop 1
    end subroutine require

    !> Uniform line of the length l with ns cells.
    subroutine uniform(c, l, ns, dt)
        type(line_case_t), intent(out) :: c
        real(dp), intent(in) :: l, dt
        integer, intent(in) :: ns
        integer :: i
        c%s = [(l*i/ns, i=0, ns)]
        allocate (c%b(ns + 1), c%n(ns + 1), source=1.0_dp)
        c%n = density
        c%t = temperature*(1 + dt*(c%s/l - 0.5_dp))
    end subroutine uniform

    subroutine electrons(op, lmax, model)
        type(line_operator_t), intent(out) :: op
        integer, intent(in) :: lmax, model
        integer :: st
        call line_operator_build(op, [collop_species_t(m_e, -1.0_dp, density, temperature), &
            collop_species_t(deuteron, 1.0_dp, density, temperature)], &
            reshape([logarithm, logarithm, logarithm, logarithm], [2, 2]), edges, 6, lmax, &
            model, st)
        call require(st == LINE_KINETIC_OK, 'operator')
    end subroutine electrons

    real(dp) function braginskii_time(n, t)
        real(dp), intent(in) :: n, t
        braginskii_time = 6*sqrt(2.0_dp)*pi**1.5_dp*eps0**2*sqrt(m_e)*t**1.5_dp/ &
            (n*qe**4*logarithm)
    end function braginskii_time

    !> 3.2 n T tau_e/m_e of the NRL formulary, given to two digits.
    subroutine conduction()
        type(line_operator_t) :: op
        type(line_case_t) :: c
        type(line_result_t) :: r
        real(dp) :: tau, ratio
        integer :: st
        call electrons(op, 5, COLLOP_FULL)
        tau = braginskii_time(density, temperature)
        call uniform(c, 1e4_dp*tau*sqrt(2*temperature/m_e), 40, 1e-3_dp)
        c%closure = .true.; c%phi = 50
        call line_solve(op, c, r, st)
        call require(st == LINE_KINETIC_OK, 'solution')
        ratio = -r%q(20)/(density*temperature*tau/m_e*1e-3_dp*temperature/c%s(41))
        print '(a, f8.4, es10.2)', 'conductivity', ratio, r%flux(20)/density/sqrt(temperature/m_e)
        call require(abs(ratio/3.2_dp - 1) < 0.016_dp, 'conductivity')
        call require(abs(r%flux(20)) < 1e-9_dp*density*sqrt(temperature/m_e), 'no current')
    end subroutine conduction

    !> Walls that return Maxwellians of two temperatures, no collisions: n v_t dT/sqrt(pi).
    subroutine free_streaming()
        real(dp) :: q
        q = between_walls(1e-6_dp, 1.0_dp, 15, 10)
        print '(a, f9.5)', 'streaming', q
        call require(abs(q - 1) < 1e-3_dp, 'heat of free electrons')
    end subroutine free_streaming

    !> The field in the middle is higher by the factor 2, and the share 1/2 of the flux passes.
    !> The solution jumps at the cone of the trapped electrons. The error is of second order in
    !> the number of Legendre degrees.
    subroutine mirror()
        real(dp) :: q(2), limit
        q = [between_walls(1e-3_dp, 2.0_dp, 15, 20), between_walls(1e-3_dp, 2.0_dp, 23, 20)]
        limit = (24**2*q(2) - 16**2*q(1))/(24**2 - 16**2)
        print '(a, 3f9.5)', 'mirror', q, limit
        call require(abs(limit - 0.5_dp) < 0.015_dp, 'passing electrons')
    end subroutine mirror

    !> Heat flux at the wall over n v_t dT/sqrt(pi), l in v_t/nuhat.
    real(dp) function between_walls(l, ratio, lmax, ns) result(q)
        real(dp), intent(in) :: l, ratio
        integer, intent(in) :: lmax, ns
        type(line_operator_t) :: op
        type(line_case_t) :: c
        type(line_result_t) :: r
        type(collop_species_t) :: e
        real(dp) :: vt
        integer :: st
        e = collop_species_t(m_e, -1.0_dp, density, temperature)
        vt = collop_vth(e)
        call electrons(op, lmax, COLLOP_FULL)
        call uniform(c, l*vt/collop_nuhat(e, e, logarithm), ns, 0.0_dp)
        c%b = 1 + (ratio - 1)*sin(pi*c%s/c%s(ns + 1))**2
        c%phi = -1; c%wall_t = [-0.5_dp, 0.5_dp]
        call line_solve(op, c, r, st)
        call require(st == LINE_KINETIC_OK, 'solution')
        ! per area at B = 1
        q = -r%q(ns/2)*2/(c%b(ns/2) + c%b(ns/2 + 1))/(density*vt*temperature/sqrt(pi))
    end function between_walls

    !> Ions of a uniform Maxwellian source among ions at rest, walls behind a sheath that
    !> returns slow ones, against the Monte Carlo and, without a sheath, the ordinates.
    subroutine losses()
        ! An edge of the elements lies at the slowest ion that passes the sheath. Behind a sheath f
        ! jumps at the loss cone, and the Legendre degrees converge as 1/lmax: two of them are
        ! extrapolated. long: time and energy of the Monte Carlo with 0.4 to 4 million markers at each
        ! of four to six time steps, docs/edge-line-kinetics.md, within 0.1 and 0.05 %.
        real(dp), parameter :: long(2, 2) = reshape([4.516_dp, 2.2753_dp, 16.079_dp, 2.6954_dp], &
            [2, 2])
        integer, parameter :: degrees(2) = [23, 47]
        real(dp), parameter :: nustar(2) = [0.3_dp, 3.0_dp], phi(2) = [0.0_dp, 1.0_dp], &
            fine(0:7) = [0.0_dp, 0.5_dp, 1.0_dp, 1.4_dp, 1.8_dp, 2.4_dp, 3.4_dp, 5.0_dp], &
            cone(0:18) = [0.0_dp, 0.25_dp, 0.5_dp, 0.65_dp, 0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp, &
            1.35_dp, 1.5_dp, 1.7_dp, 1.9_dp, 2.2_dp, 2.5_dp, 3.0_dp, 3.5_dp, 4.25_dp, 5.0_dp]
        type(line_operator_t) :: op, sheath(2)
        type(line_case_t) :: c, graded
        type(line_result_t) :: r
        type(wall_mc_t) :: m(2)
        type(wall_slab_t) :: slab
        type(collop_species_t) :: d
        real(dp) :: l, nuhat, vt, tau, energy, balance, mc(2), error(2), two(2, 2), x
        integer :: i, j, k, st
        d = collop_species_t(deuteron, 1.0_dp, density, temperature)
        nuhat = collop_nuhat(d, d, logarithm); vt = collop_vth(d)
        call line_operator_build(op, [d], reshape([logarithm], [1, 1]), fine, 6, 23, &
            COLLOP_TEST_PARTICLE, st)
        call require(st == LINE_KINETIC_OK, 'operator')
        do j = 1, 2
            call line_operator_build(sheath(j), [d], reshape([logarithm], [1, 1]), cone, 6, &
                degrees(j), COLLOP_TEST_PARTICLE, st)
            call require(st == LINE_KINETIC_OK, 'operator behind a sheath')
        end do
        do i = 1, size(nustar)
            l = nustar(i)/2*vt/nuhat
            call uniform(c, 2*l, 40, 0.0_dp)
            c%particles = c%n*nuhat ! one per ion and collision time
            graded = c
            do j = 0, 40
                x = j/20.0_dp - 1
                graded%s(j + 1) = l*(1 + sign(1 - (1 - abs(x))**3, x))
            end do
            do k = 1, size(phi)
                if (k == 1) then
                    c%phi = phi(k)
                    call line_solve(op, c, r, st)
                    call require(st == LINE_KINETIC_OK, 'solution')
                    call outcome(c, r, tau, energy, balance)
                else
                    graded%phi = phi(k)
                    do j = 1, 2
                        call line_solve(sheath(j), graded, r, st)
                        call require(st == LINE_KINETIC_OK, 'solution behind a sheath')
                        call outcome(graded, r, tau, energy, balance)
                        two(:, j) = [tau, energy]
                    end do
                    two(:, 1) = two(:, 2) + (two(:, 2) - two(:, 1))*(degrees(1) + 1)/ &
                        real(degrees(2) - degrees(1), dp)
                    tau = two(1, 1); energy = two(2, 1)
                    print '(a, f5.1, 4f9.4)', 'sheath', nustar(i), two(:, 1), long(:, i)
                    call require(abs(tau/long(1, i) - 1) < 0.005_dp, 'time behind a sheath')
                    call require(abs(energy/long(2, i) - 1) < 0.003_dp, 'energy behind a sheath')
                end if
                call wall_mc_slab(nustar(i)/2, 1.0_dp, 20000, 0.04_dp, 11_int64, m(1), st, phi(k))
                call wall_mc_slab(nustar(i)/2, 1.0_dp, 40000, 0.02_dp, 12_int64, m(2), st, phi(k))
                mc = [2*m(2)%tau - m(1)%tau, 2*m(2)%energy - m(1)%energy]
                error = [hypot(2*m(2)%tau_se, m(1)%tau_se), &
                    hypot(2*m(2)%energy_se, m(1)%energy_se)]
                print '(a, 2f5.1, 2(3x, 2f9.4, a, f7.4), es10.2)', 'losses', nustar(i), phi(k), &
                    tau, mc(1), ' +-', error(1), energy, mc(2), ' +-', error(2), balance
                call require(abs(balance) < 1e-9_dp, 'particles')
                call require(abs(tau - mc(1)) < 3*error(1) + 0.01_dp*mc(1), 'time to the wall')
                call require(abs(energy - mc(2)) < 3*error(2) + 0.005_dp*mc(2), 'energy')
                if (k > 1) cycle
                call wall_slab_solve(d, logarithm, l, edges, 6, 16, slab, st)
                print '(a, 2f9.4)', 'ordinates', slab%tau*nuhat, slab%energy
                call require(abs(tau/(slab%tau*nuhat) - 1) < 0.01_dp, 'ordinates')
            end do
        end do
    end subroutine losses

    !> Ions behind a sheath with twice as many degrees on a velocity grid so coarse that it has
    !> converged in them, 2e-6. With 24 points the integral over the loss cone is off by 1e-3 then.
    subroutine cone_edge()
        integer, parameter :: degrees(2) = [95, 191]
        type(line_operator_t) :: op
        type(line_case_t) :: c
        type(line_result_t) :: r
        type(collop_species_t) :: d
        real(dp) :: nuhat, tau(2), energy, balance
        integer :: j, st
        d = collop_species_t(deuteron, 1.0_dp, density, temperature)
        nuhat = collop_nuhat(d, d, logarithm)
        call uniform(c, 0.3_dp*collop_vth(d)/nuhat, 4, 0.0_dp)
        c%particles = c%n*nuhat; c%phi = 1
        do j = 1, 2
            call line_operator_build(op, [d], reshape([logarithm], [1, 1]), &
                [0.0_dp, 1.0_dp, 2.4_dp, 5.0_dp], 6, degrees(j), COLLOP_TEST_PARTICLE, st)
            call require(st == LINE_KINETIC_OK, 'operator')
            call line_solve(op, c, r, st)
            call require(st == LINE_KINETIC_OK, 'solution')
            call outcome(c, r, tau(j), energy, balance)
        end do
        print '(a, 2f10.6)', 'degrees 95 and 191', tau
        call require(abs(tau(2)/tau(1) - 1) < 1e-4_dp, 'integral over the loss cone')
    end subroutine cone_edge

    !> Time to the wall times the rate of one per ion, energy of a lost ion over T, and the error
    !> of the particle balance.
    pure subroutine outcome(c, r, tau, energy, balance)
        type(line_case_t), intent(in) :: c
        type(line_result_t), intent(in) :: r
        real(dp), intent(out) :: tau, energy, balance
        integer :: n
        real(dp) :: length
        n = size(c%s); length = c%s(n) - c%s(1)
        tau = sum((r%n1(:n - 2) + r%n1(1:))/2*(c%s(2:) - c%s(:n - 1)))/length
        energy = sum(r%gamma)/2
        balance = sum(r%wall)/(length*c%particles(1)) - 1
    end subroutine outcome

    !> Heat flux of T (1 + d cos(pi s/l)) between reflecting ends. Without collisions f1 is
    !> given by the drive and the heat source, 1.8/sqrt(pi) n v_t d T, in terms of
    !> L_c = q/(n sqrt(T/m) dT/ds) the length 1.8 sqrt(2/pi) l/pi. Electrons with v_par = 0
    !> approach it as (l/lambda)^(1/3).
    subroutine limit()
        real(dp), parameter :: d = 1e-3_dp, path(2) = [10.0_dp, 31.6_dp]
        type(line_operator_t) :: op
        type(line_case_t) :: c
        type(line_result_t) :: r
        real(dp) :: l, length(2), exact, ratio
        integer :: st, i, ns
        ns = 20
        exact = 1.8_dp*sqrt(2/pi)/pi
        call electrons(op, 31, COLLOP_FULL)
        do i = 1, 2
            l = braginskii_time(density, temperature)*sqrt(2*temperature/m_e)/path(i)
            call uniform(c, l, ns, 0.0_dp)
            c%t = temperature*(1 + d*cos(pi*c%s/l))
            c%closure = .true.; c%phi = 50
            call line_solve(op, c, r, st)
            call require(st == LINE_KINETIC_OK, 'solution')
            length(i) = (r%q(ns/2) + r%q(ns/2 + 1))/(pi*d*temperature*density* &
                sqrt(temperature/m_e))/2
        end do
        ratio = (path(1)/path(2))**(1/3.0_dp)
        print '(a, 4f9.4)', 'free length', length, (length(2) - ratio*length(1))/(1 - ratio), exact
        call require(abs((length(2) - ratio*length(1))/(1 - ratio)/exact - 1) < 0.03_dp, &
            'collisionless limit')
    end subroutine limit

    !> Fluid between two plates: its heat flux where the mean free path is short, and with
    !> the length that edge_transport takes for the line and no other limit where it is long.
    subroutine mesh()
        real(dp), parameter :: n0(4) = [5e19_dp, 2e19_dp, 1e19_dp, 5e18_dp], &
            power(4) = [2e5_dp, 1e6_dp, 2e6_dp, 4e6_dp]
        type(helical_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(fa_grid_t) :: grid
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(line_operator_t) :: op
        type(line_case_t) :: c
        type(line_result_t) :: r
        real(dp), allocatable :: q(:)
        real(dp) :: ions(2), t_max, reach(2), x(3), x1(3)
        integer :: side, tri
        real(dp), allocatable :: ratio(:)
        integer :: st, i, k
        call mesh_add_revolution(wall, 1, reshape([9.5_dp, -4.0_dp, 10.5_dp, -4.0_dp, 10.5_dp, &
            4.0_dp, 9.5_dp, 4.0_dp, 9.5_dp, -4.0_dp], [2, 5]), 0.0_dp, 2*pi, 720)
        call mesh_finalize(wall, 64)
        field%periods = 0
        grid%r = reshape([(10 + 0.05_dp*(i - 2.5_dp), i=1, 4)], [4, 1])
        grid%z = reshape([(-4 + 0.1_dp*(i - 0.5_dp), i=1, 80)], [80, 1])
        grid%planes = 32; grid%order = 4
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'mesh')
        call heat_coulomb(model, logarithm)
        allocate (model%chi(2, m%n), source=0.0_dp)
        call electrons(op, 7, COLLOP_FULL)
        model%limit = 1e6_dp
        do k = 1, 2
            model%length = 1e8_dp
            if (k == 2) then
                allocate (model%free(m%n))
                do i = 1, m%n
                    x = [m%x(1, i)*cos(m%x(2, i)), m%x(1, i)*sin(m%x(2, i)), m%x(3, i)]
                    do side = 1, 2
                        call fieldline_follow(field, wall, x, 2*side - 3, 2*pi/360, 1e3_dp, &
                            reach(side), x1, tri, st)
                        call require(tri > 0, 'open line')
                    end do
                    model%free(i) = free_path_length(reach(1), reach(2), .true., model%length)
                end do
            end if
            do i = 1, size(n0)
                model%ln_n = spread(log(n0(i)), 1, m%n)
                model%heat = spread(power(i)*m%vol, 1, 2)
                state%y = 0*model%heat + log(50.0_dp)
                call heat_solve(m, model, state, st)
                call require(st == HEAT_OK, 'fluid')
                call mesh_line(m, field, wall, model, state%y, m%id(2, 40, 1), 100, c, ions, q, st)
                call require(st == LINE_OK, 'line')
                call line_float(op, c, ions, r, st)
                call require(st == LINE_KINETIC_OK, 'solution')
                t_max = maxval(c%t)
                ratio = pack(r%q/q, abs(c%s(:size(q)) - c%s(size(c%s))/2) > 8 .and. &
                    c%s(:size(q)) > 5 .and. c%s(:size(q)) < 74)
                print '(a, es9.1, f7.1, f8.3, 4f8.4)', 'mesh', model%over(m%id(2, 40, 1)), t_max/qe, &
                    braginskii_time(n0(i), t_max)*sqrt(2*t_max/m_e)/80.6_dp, minval(ratio), &
                    maxval(ratio), r%gamma
                if (k == 1 .and. i == 1) call require(all(abs(ratio - 1) < 0.01_dp), 'fluid limit')
                if (k == 2) call require(all(abs(ratio - 1) < 0.4_dp), 'long mean free path')
            end do
        end do
    end subroutine mesh
end program test_edge_line_kinetic
