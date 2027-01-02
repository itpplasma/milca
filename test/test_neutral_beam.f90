program test_neutral_beam
    ! Limits, conservation laws, derivatives and internal benchmark of the neutral beam
    ! (docs/neutral-beams.md, equation numbers from there).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fast_ion_life, only: over_life
    use ideal_flux_charts, only: circle_t, torus_t
    use milca_beam_stopping, only: beam_stopping_t, beam_stopping_build, beam_cross_section
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_add, fast_ion_write, &
        fast_ion_read, LOSS_SHINE
    use milca_fusion_reactivity, only: beam_target_reactivity
    use milca_fusion_reactivity_leaves, only: bosch_hale_s
    use fortnum_quadrature, only: gauss_legendre
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_beam_fusion, only: fast_rule
    use milca_fusion_channels, only: channels, DEUTERIUM, TRITIUM
    use milca_neutral_beam
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: inputs, node_power, profile_beam_t, profile_input_t, profile_model_t
    use milca_neutral_beam_leaves, only: beam_shield
    use milca_bootstrap_leaves, only: bootstrap_l31
    use milca_rosenbluth_reference, only: homma_pair_t, homma_coeff_t, homma_point
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), unit_energy = 0.01602176634_dp
    integer, parameter :: shells = 20
    type(circle_t), target, save :: torus, slab
    torus = circle_t(major=3.0_dp, tilt=-0.2_dp, iota=0.7_dp)
    slab = circle_t(major=100.0_dp, iota=1.0_dp)
    call test_stopping
    call test_slowing
    call test_slab
    call test_two_passages
    call test_shielding
    call test_conservation
    call test_profiles
    call test_reactions
    call test_transport
    call test_thermal
    call test_symmetry
    call test_stellarator
    call test_derivatives
    call test_fokker_planck
    print '(a)', 'neutral beam: passed'
contains
    type(beam_plasma_t) function plasma_of(density, temperature, zeff, charge) result(p)
        real(dp), intent(in) :: density(:), temperature(:), zeff
        integer, intent(in) :: charge
        integer :: i, status
        p%rho = [(i/real(size(density) - 1, dp), i=0, size(density) - 1)]
        p%density = density; p%temperature = temperature; p%zeff = zeff
        call beam_stopping_build(2.0_dp, charge, p%stopping, status)
        call check(status == 0, 'coefficients')
    end function plasma_of

    subroutine test_stopping
        ! Values of an evaluation of (24), (26) and (28) of the paper in another program from the
        ! printed tables (benchmarks/neutral-beams/README.md)
        type(beam_stopping_t) :: one, two
        real(dp) :: s, d(4), low, high, unused(4), x(4), h, away
        real(dp), parameter :: at(4, 6) = reshape([50.0_dp, 0.5_dp, 2.0_dp, 1.5_dp, &
            103.0_dp, 0.5_dp, 2.0_dp, 1.5_dp, 300.0_dp, 0.3_dp, 5.0_dp, 2.5_dp, &
            30.0_dp, 0.004_dp, 2.0_dp, 1.5_dp, 30.0_dp, 0.5_dp, 0.01_dp, 1.5_dp, &
            30.0_dp, 0.5_dp, 40.0_dp, 1.5_dp], [4, 6])
        integer :: i, k, status
        call beam_stopping_build(1.0_dp, 6, one, status)
        call beam_stopping_build(2.0_dp, 6, two, status)
        call beam_cross_section(one, 50.0_dp, 0.5_dp, 2.0_dp, 1.0_dp, s, d)
        call close(s, 3.775669682348915_dp, 1.0e-12_dp, 'hydrogen, 50 keV')
        call beam_cross_section(two, 40.0_dp, 0.5_dp, 2.0_dp, 2.0_dp, s, d)
        call close(s, 4.917192365916743_dp, 1.0e-12_dp, 'deuterium with carbon, 40 keV')
        call beam_cross_section(one, 350.0_dp, 0.2_dp, 4.0_dp, 2.0_dp, s, d)
        call close(s, 1.266220619089799_dp, 1.0e-12_dp, 'hydrogen with carbon, 350 keV')
        call beam_cross_section(two, 175.0_dp, 1.0_dp, 10.0_dp, 1.0_dp, s, d)
        call close(s, 1.4513915029371736_dp, 1.0e-12_dp, 'deuterium, 175 keV')
        do i = 1, size(at, 2)
            call beam_cross_section(two, at(1, i), at(2, i), at(3, i), at(4, i), s, d)
            do k = 1, 4
                h = 1.0e-5_dp; x = at(:, i)
                away = merge(h, x(k)*h, k == 4)
                x(k) = at(k, i) + away
                call beam_cross_section(two, x(1), x(2), x(3), x(4), high, unused)
                x(k) = at(k, i) - away
                call beam_cross_section(two, x(1), x(2), x(3), x(4), low, unused)
                call check(abs((high - low)/(2*h) - d(k)) < 1.0e-8_dp*s, 'slope of the fit')
            end do
        end do
        call beam_stopping_build(2.0_dp, 3, one, status)
        call check(status /= 0, 'no fit for lithium')
    end subroutine test_stopping

    subroutine test_slowing
        ! (10) to (12) against the motion of one ion integrated over y = v/v0,
        ! dv/dt = -(v^3 + vc^3)/(tau v^2) and dP_l/dt = -kappa l (l + 1)/2 vc^3/(tau v^3) P_l
        type(beam_plasma_t) :: p
        type(beam_slowing_t) :: o
        real(dp) :: y, h, state(5), k1(5), k2(5), k3(5), k4(5), a, energy(4)
        integer, parameter :: steps = 20000
        integer :: i, k
        energy = [5.0_dp, 60.0_dp, 400.0_dp, 5000.0_dp]
        p = plasma_of([0.5_dp, 0.5_dp], [2.0_dp, 2.0_dp], 1.8_dp, 6)
        do k = 1, 4
            call beam_slow(p, energy(k), 2.014_dp, 0.5_dp, 2.0_dp, o)
            a = 1/o%x**3; y = 1; h = -1.0_dp/steps
            state = [1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
            do i = 1, steps - 5
                k1 = slope(y, state, a, o%kappa); k2 = slope(y + h/2, state + h/2*k1, a, o%kappa)
                k3 = slope(y + h/2, state + h/2*k2, a, o%kappa)
                k4 = slope(y + h, state + h*k3, a, o%kappa)
                state = state + h/6*(k1 + 2*k2 + 2*k3 + k4)
                y = y + h
            end do
            call close(o%flow, state(3), 1.0e-6_dp, 'current of one ion')
            call close(o%skew, state(4), 1.0e-6_dp, 'anisotropy of one ion')
            call close(1 - o%share, state(5), 1.0e-6_dp, 'energy to the electrons')
            call close(o%rest, log(1 + 1/a)/3, 1.0e-12_dp, 'time to rest')
        end do
        call close(o%share, partition(o%x), 1.0e-7_dp, 'integral of the partition')
        p%zeff = 1
        call beam_slow(p, 100.0_dp, 2.014_dp, 0.5_dp, 2.0_dp, o)
        call check(o%kappa > 0.99_dp .and. o%kappa < 1.01_dp, 'scattering for equal masses')
    end subroutine test_slowing

    pure function slope(y, s, a, kappa) result(f)
        !! Derivatives in y of the pitches and of the integrals over the time
        real(dp), intent(in) :: y, s(5), a, kappa
        real(dp) :: f(5), dt
        dt = -y**2/(y**3 + a)
        f = dt*[-kappa*a/y**3*s(1), -3*kappa*a/y**3*s(2), y*s(1), y**2*s(2), 2*y**2]
    end function slope

    real(dp) function partition(x) result(g)
        !! (10) by the midpoint rule
        real(dp), intent(in) :: x
        integer, parameter :: n = 20000
        integer :: i
        real(dp) :: y
        g = 0
        do i = 1, n
            y = (i - 0.5_dp)*x/n
            g = g + 2/x**2*y/(1 + y**3)*x/n
        end do
    end function partition

    subroutine inject(eq, nfp, beam, plasma, points, result, space, axisymmetric, field)
        class(flux_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: nfp, points
        type(beam_t), intent(in) :: beam
        type(beam_plasma_t), intent(in) :: plasma
        type(beam_result_t), intent(out) :: result
        type(beam_space_t), intent(out) :: space
        logical, intent(in) :: axisymmetric
        real(dp), intent(in), optional :: field !! [T], 2 if absent
        real(dp) :: unit
        type(beam_line_t), allocatable :: lines(:)
        integer :: status
        unit = 2
        if (present(field)) unit = field
        call beam_space_build(eq, nfp, unit, shells, space, status, axisymmetric)
        call check(status == 0, 'shells')
        call beam_lines(space, beam, points, lines)
        call beam_heat(space, lines, beam, plasma, result)
    end subroutine inject

    type(beam_t) function radial_beam(energy, mass, major) result(b)
        real(dp), intent(in) :: energy, mass, major
        b%energy = energy; b%mass = mass; b%power = 1.0_dp
        b%position = [major + 2, 0.0_dp, 0.0_dp]; b%direction = [-1.0_dp, 0.0_dp, 0.0_dp]
    end function radial_beam

    subroutine test_slab
        ! A chord of the length 2 through a uniform plasma: exp(-n sigma l). The ends of the
        ! chord have the tolerance 1e-9 of the size of the torus, 100 m.
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        real(dp) :: s(3), d(4), n, k, expected
        integer :: j
        n = 0.4_dp
        p = plasma_of([n, n], [2.0_dp, 2.0_dp], 1.5_dp, 6)
        beam = radial_beam(80.0_dp, 2.014_dp, 100.0_dp)
        beam%share = [0.6_dp, 0.3_dp, 0.1_dp]
        call inject(slab, 1, beam, p, 60, o, space, .true.)
        do j = 1, 3
            call beam_cross_section(p%stopping, 80.0_dp/j/2.014_dp, n, 2.0_dp, 1.5_dp, s(j), d)
        end do
        call close(o%shine, sum(beam%share*exp(-2*n*s)), 1.0e-6_dp, 'exponential attenuation')
        ! Births between rho = 0.5 and 0.55 on both sides
        expected = 0
        do j = 1, 3
            k = n*s(j)
            expected = expected + j*beam%share(j)/(80.0_dp*unit_energy) &
                *(exp(-k*0.45_dp) - exp(-k*0.5_dp) + exp(-k*1.5_dp) - exp(-k*1.55_dp))
        end do
        call close(o%shell(BEAM_BIRTH, 11), expected, 1.0e-4_dp, 'births in a slab')
        call check(abs(sum(o%shell(BEAM_TORQUE, :))) < 1.0e-12_dp, 'no torque of a radial beam')
        call check(o%missed <= 0, 'the line meets the plasma')
    end subroutine test_slab

    subroutine test_two_passages
        ! A horizontal line through the hole of the torus, 1.6 from its axis, in a uniform plasma
        ! between R = 2 and 4: both passages have the length l = (16 - 1.6^2)^(1/2) - (4 - 1.6^2)^(1/2).
        ! With a wall at R = 1.9 the line ends after the first one.
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        type(beam_line_t), allocatable :: lines(:)
        type(edge_mesh_t) :: mesh
        real(dp), allocatable :: x(:, :), v(:, :), weight(:)
        real(dp) :: s, d(4), one, second
        integer :: j, status
        p = plasma_of([0.3_dp, 0.3_dp], [2.0_dp, 2.0_dp], 1.5_dp, 6)
        beam = radial_beam(80.0_dp, 2.014_dp, 3.0_dp)
        beam%position = [6.0_dp, 1.6_dp, 0.0_dp]
        call beam_cross_section(p%stopping, 80.0_dp/2.014_dp, 0.3_dp, 2.0_dp, 1.5_dp, s, d)
        one = exp(-0.3_dp*s*(sqrt(16 - 1.6_dp**2) - sqrt(4 - 1.6_dp**2)))
        call beam_space_build(torus, 1, 2.0_dp, shells, space, status, .true.)
        do j = 1, 2
            mesh = edge_mesh_t()
            call mesh_add_revolution(mesh, 1, reshape([merge(1.5_dp, 1.9_dp, j == 1), -1.5_dp, 4.5_dp, &
                -1.5_dp, 4.5_dp, 1.5_dp, merge(1.5_dp, 1.9_dp, j == 1), 1.5_dp, merge(1.5_dp, &
                1.9_dp, j == 1), -1.5_dp], [2, 5]), 0.0_dp, 2*pi, 360)
            call mesh_finalize(mesh, 64)
            call beam_lines(space, beam, 60, lines)
            call beam_walls(space, mesh, -1.0_dp, lines, status)
            call check(status == 0, 'wall around the torus')
            call beam_heat(space, lines, beam, p, o)
            call close(o%shine, one**(3 - j), 1.0e-6_dp, 'attenuation on two passages')
            call close(sum(o%shell(BEAM_BIRTH, :))*80*unit_energy, 1 - one**(3 - j), 1.0e-9_dp, &
                'births on two passages')
            call close(o%dshine(5), log(one**(3 - j))*one**(3 - j), 1.0e-6_dp, 'slope on two passages')
            call beam_births(space, lines, beam, p, 4000, x, v, weight, status)
            second = sum(weight, x(1, :) < 0)*80*unit_energy/1.0e20_dp
            call check(abs(second - merge(one*(1 - one), 0.0_dp, j == 1)) < 1.0e-3_dp, &
                'births on the second passage')
            call check(all(norm2(x(:2, :), 1) > 2 - 1.0e-6_dp), 'no births in the hole')
        end do
    end subroutine test_two_passages

    subroutine test_shielding
        ! A thin torus with a uniform field: current of the fast ions int q v xi f dA, cancelled by
        ! the electrons for Zeff = 1 without trapped electrons and 1 - Z/Zeff of it otherwise
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        type(beam_slowing_t) :: slow
        real(dp) :: expected, rate, xi, left, l31
        p = plasma_of([0.04_dp, 0.04_dp], [2.0_dp, 2.0_dp], 1.0_dp, 6)
        beam = radial_beam(80.0_dp, 2.014_dp, 100.0_dp)
        beam%direction = [-0.8_dp, 0.6_dp, 0.0_dp]
        call inject(slab, 1, beam, p, 60, o, space, .true.)
        xi = 0.6_dp*102/100.0_dp ! along phi at the middle of the short path
        rate = 1/(80.0_dp*unit_energy)*(1 - o%shine)
        call beam_slow(p, 80.0_dp, 2.014_dp, 0.04_dp, 2.0_dp, slow)
        expected = 16.02176634_dp*rate*beam_speed(80.0_dp, 2.014_dp)*slow%tau*slow%flow*xi &
            /(2*pi*100)
        call close(sum(o%shell(BEAM_UNSHIELDED, :)), expected, 2.0e-3_dp, 'unshielded current')
        ! The pitch varies by 1 % on the line. p_par - p_perp = 2 W_2/V and p_par/2 + p_perp = W_0/V
        associate (e => rate*80.0_dp*unit_energy*slow%tau, a => sum(o%shell(BEAM_PARALLEL, :)), &
            b => sum(o%shell(BEAM_PERPENDICULAR, :)))
            call close(a - b, e*slow%skew*(3*o%pitch**2 - 1), 2.0e-3_dp, 'anisotropy')
            call close(a/2 + b, e*(1 - slow%share)/2, 1.0e-12_dp, 'energy of the fast ions')
        end associate
        associate (j => o%shell(BEAM_CURRENT, :)/o%shell(BEAM_UNSHIELDED, :))
            call check(maxval(abs(j)) < 1.0e-9_dp, 'full shielding')
        end associate
        p%zeff = 2
        call inject(slab, 1, beam, p, 60, o, space, .true.)
        associate (j => o%shell(BEAM_CURRENT, :)/o%shell(BEAM_UNSHIELDED, :))
            call check(maxval(abs(j - 0.5_dp)) < 1.0e-9_dp, 'half of the shielding')
        end associate
        beam%direction = [-0.8_dp, -0.6_dp, 0.0_dp]
        expected = sum(o%shell(BEAM_CURRENT, :))
        call inject(slab, 1, beam, p, 60, o, space, .true.)
        call close(sum(o%shell(BEAM_CURRENT, :)), -expected, 1.0e-9_dp, 'reversed current')
        ! The direction of the field does not change the current of the beam
        call inject(slab, 1, beam, p, 60, o, space, .true., -2.0_dp)
        call close(sum(o%shell(BEAM_CURRENT, :)), -expected, 1.0e-9_dp, 'reversed field')
        ! Without collisions and passing electrons L31 = 1 and nothing is shielded
        call bootstrap_l31(1.0_dp, 0.0_dp, 1.7_dp, sqrt(0.7_dp), l31)
        call beam_shield(1.0_dp, 1.7_dp, l31, left)
        call close(left, 1.0_dp, 1.0e-12_dp, 'no shielding')
        p = peaked(1.8_dp)
        call inject(torus, 1, tangential(), p, 40, o, space, .true.)
        associate (j => o%shell(BEAM_CURRENT, :)/o%shell(BEAM_UNSHIELDED, :))
            call check(all(j > 1 - 1/1.8_dp .and. j < 1), 'partial shielding')
        end associate
    end subroutine test_shielding

    type(beam_t) function tangential() result(b)
        b%energy = 90; b%mass = 2.014_dp; b%power = 3
        b%share = [0.7_dp, 0.2_dp, 0.1_dp]
        b%position = [4.0_dp, -4.0_dp, 0.2_dp]
        b%direction = [-0.35_dp, 1.0_dp, -0.05_dp]
        b%radius = 0.3_dp; b%focus = 5; b%rings = 2; b%spokes = 6
    end function tangential

    type(beam_plasma_t) function peaked(zeff) result(p)
        real(dp), intent(in) :: zeff
        p = plasma_of([0.6_dp, 0.55_dp, 0.4_dp, 0.1_dp], [3.0_dp, 2.2_dp, 1.0_dp, 0.1_dp], zeff, 6)
    end function peaked

    subroutine test_conservation
        type(beam_t) :: beam, narrow
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        real(dp) :: atoms, momentum, lever
        p = peaked(1.8_dp); beam = tangential()
        call inject(torus, 1, beam, p, 40, o, space, .true.)
        associate (s => o%shell)
            call close(sum(s(BEAM_ELECTRONS, :) + s(BEAM_IONS, :)), beam%power*(1 - o%shine), &
                1.0e-12_dp, 'power')
            call check(all(s(BEAM_PARALLEL, :) > 0 .and. s(BEAM_PERPENDICULAR, :) > 0), 'pressure')
        end associate
        narrow = beam; narrow%radius = 0; narrow%share = [1.0_dp, 0.0_dp, 0.0_dp]
        call inject(torus, 1, narrow, p, 40, o, space, .true.)
        atoms = narrow%power/(narrow%energy*unit_energy)*(1 - o%shine)
        call close(sum(o%shell(BEAM_BIRTH, :)), atoms, 1.0e-12_dp, 'atoms')
        associate (x => narrow%position, d => narrow%direction/norm2(narrow%direction))
            lever = x(1)*d(2) - x(2)*d(1)
        end associate
        momentum = 2.014_dp*1.66053906892e-7_dp*beam_speed(narrow%energy, 2.014_dp)
        call close(sum(o%shell(BEAM_TORQUE, :)), atoms*momentum*lever, 1.0e-12_dp, 'torque')
        narrow%position = [4.0_dp, -4.0_dp, 1.5_dp]; narrow%direction = [-0.35_dp, 1.0_dp, 0.0_dp]
        call inject(torus, 1, narrow, p, 40, o, space, .true.)
        call close(o%missed, 1.0_dp, 1.0e-14_dp, 'a line above the plasma')
    end subroutine test_conservation

    subroutine test_profiles
        ! The profiles for the transport: balances, and in the thin torus the current through the
        ! plane, int j . dA, and the energy of the distribution S tau/(4 pi (v^3 + vc^3))
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        type(fast_ion_profiles_t) :: f, double
        real(dp) :: area, rate(3), source
        integer :: k, status
        p = peaked(1.8_dp); beam = tangential()
        call inject(torus, 1, beam, p, 40, o, space, .true.)
        f = beam_profiles(space, beam, p, o)
        call check(abs(f%energy_defect()) < 1.0e-12_dp*f%power, 'balance of energy')
        call check(abs(f%particle_defect()) < 1.0e-12_dp*f%source, 'balance of particles')
        rate = beam%share*[1, 2, 3]
        source = 3.0e6_dp/(90.0e3_dp*1.602176634e-19_dp)*sum(rate)
        call close(f%source, source, 1.0e-9_dp, 'atoms of three energies')
        call check(f%escaped(LOSS_SHINE)/f%source > f%lost(LOSS_SHINE)/f%power*0.5_dp .and. &
            f%lost(LOSS_SHINE) > 0, 'shine-through')
        ! dV/drho at the edge of a torus with circles, 4 pi^2 R a^2 rho, by the shells inside
        call close(sum(f%slope()*(f%rho(1:) - f%rho(:shells - 1))), sum(f%volume), 1.0e-12_dp, &
            'volume')
        double = f
        call fast_ion_add(double, f, status)
        call close(sum(double%electrons), 2*sum(f%electrons), 1.0e-12_dp, 'sum of two beams')
        call check(abs(double%energy_defect()) < 1.0e-12_dp*double%power, 'balance of two beams')
        call columns(f)
        ! Births at the axis of the thin torus with B along phi
        p = plasma_of([0.04_dp, 0.04_dp], [2.0_dp, 2.0_dp], 2.0_dp, 6)
        beam = radial_beam(80.0_dp, 2.014_dp, 100.0_dp); beam%direction = [-0.8_dp, 0.6_dp, 0.0_dp]
        call inject(slab, 1, beam, p, 60, o, space, .true.)
        f = beam_profiles(space, beam, p, o)
        area = 0
        do k = 1, shells
            area = area + f%current(k)*f%volume(k)/(2*pi*100)
        end do
        call close(area, sum(o%shell(BEAM_CURRENT, :)), 2.0e-3_dp, 'current through the plane')
        call close(sum((f%parallel/2 + f%perpendicular)*f%volume), &
            1.0e6_dp*sum(o%shell(BEAM_PARALLEL, :)/2 + o%shell(BEAM_PERPENDICULAR, :)), &
            1.0e-12_dp, 'energy of the fast ions')
    end subroutine test_profiles

    subroutine test_reactions
        ! Deuterons at two energies that slow down in tritium, against the integral over the energy of the
        ! reactivity of a beam from the S factor in the centre of mass
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        type(fast_ion_profiles_t) :: f
        type(beam_slowing_t) :: slow
        real(dp), parameter :: unit = 931494.1_dp, md = 2.0141_dp*unit, mt = 3.0160_dp*unit, t = 2.0_dp
        real(dp) :: x(40), w(40), e, one, born, energy, sought, fast
        integer :: i, j
        call gauss_legendre(40, x, w)
        p = plasma_of([0.5_dp, 0.5_dp], [t, t], 1.5_dp, 6)
        p%ion = 3.016_dp
        beam = radial_beam(100.0_dp, 2.0141_dp, 3.0_dp); beam%share = [0.7_dp, 0.3_dp, 0.0_dp]
        call inject(torus, 1, beam, p, 60, o, space, .true.)
        f = beam_profiles(space, beam, p, o)
        call check(all(f%reactions(2:, :) == 0.0_dp) .and. all(f%reactions(1, :) > 0), 'channels')
        ! Each energy alone gives the births of its part
        sought = 0
        do j = 1, 2
            energy = beam%energy/j
            beam%share = [merge(0.7_dp, 0.0_dp, j == 1), merge(0.3_dp, 0.0_dp, j == 2), 0.0_dp]
            call inject(torus, 1, beam, p, 60, o, space, .true.)
            born = o%shell(BEAM_BIRTH, 1)*1.0e20_dp
            call beam_slow(p, energy, beam%mass, 0.5_dp, t, slow)
            one = 0
            do i = 1, 40
                e = 1.5_dp*t + (energy - 1.5_dp*t)*(1 + x(i))/2
                one = one + w(i)/2*(energy - 1.5_dp*t)*beam_target_reactivity(e, md, mt, t, 34.3827_dp, &
                    dt_s, 200)*1.0e-6_dp*slow%tau/(2*e*(1 + (energy/(slow%x**2*e))**1.5_dp))
            end do
            sought = sought + born*one
        end do
        fast = f%density(1)
        sought = sought/f%volume(1)*(0.5e20_dp*(6 - 1.5_dp)/5 - fast)
        call close(f%reactions(1, 1), sought, 1.0e-3_dp, 'reactions while slowing down')
        p%ion = 2.5_dp
        call inject(torus, 1, beam, p, 60, o, space, .true.)
        call check(all(o%yield == 0.0_dp), 'a mixture without its shares')
    end subroutine test_reactions

    subroutine test_transport
        ! The table of neutral_beam, which heats the plasma of nested_equilibrium, against the beams of
        ! profile_transport with the same births in each shell of a plasma of tritium. The latter takes one
        ! Coulomb logarithm for all ions, neutral_beam one for the 5 % of the friction on carbon, where the
        ! larger charge makes it smaller by a sixth. The amounts of profile_transport hold
        ! the fast ions, here left out, so its tritium is the whole density.
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        type(fast_ion_profiles_t) :: f
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input, empty
        real(dp), parameter :: none(inputs) = 0, zeff(2) = [1.0_dp, 1.8_dp], bound(2) = [1.0e-4_dp, 1.3e-2_dp]
        real(dp) :: n, t, s(3), d(2), unused(4), with(2), without(2), rate(channels), worst(3), part(3), left
        integer :: i, j, k
        model%alpha_confined = 0; model%amount(TRITIUM) = 1
        g%n = shells - 1
        allocate (empty%heat_e(0:g%n), empty%heat_i(0:g%n), empty%loss(0:g%n), source=0.0_dp)
        empty%rule = fast_rule()
        do i = 1, 2
            p = peaked(zeff(i)); p%ion = 3.016_dp; model%zeff = zeff(i)
            beam = tangential(); part = beam%share
            input = empty
            allocate (input%beam(3))
            do j = 1, 3
                beam%share = 0; beam%share(j) = part(j)
                call inject(torus, 1, beam, p, 40, o, space, .true.)
                input%beam(j)%isotope = DEUTERIUM; input%beam(j)%energy = beam%energy/j
                allocate (input%beam(j)%births(0:g%n))
                input%beam(j)%births(:) = o%shell(BEAM_BIRTH, :)*1.0e20_dp/space%volume
            end do
            beam%share = part
            call inject(torus, 1, beam, p, 40, o, space, .true.)
            f = beam_profiles(space, beam, p, o)
            worst = 0
            do k = 1, shells
                call p%at((k - 0.5_dp)/shells, n, t)
                s = [t*1.0e3_dp, t*1.0e3_dp, n*1.0e20_dp]
                call node_power(g, model, empty, k - 1, s, 0*s, none, without, d, unused(1), unused(2), &
                    unused(3), unused(4))
                call node_power(g, model, input, k - 1, s, 0*s, none, with, d, unused(1), unused(2), &
                    unused(3), unused(4), beamed=rate)
                with = with - without
                left = 1 - f%density(k)/(s(3)*(6 - zeff(i))/5)
                worst = max(worst, abs([with(1)/f%electrons(k), with(2)/(f%ions(k) + f%thermal(k)), &
                    left*rate(1)/f%reactions(1, k)] - 1))
            end do
            print '(a, f4.1, 3es9.1)', 'table against profile_transport, Z_eff, electrons, ions, reactions', &
                zeff(i), worst
            call check(all(worst < bound(i)), 'beam of profile_transport')
        end do
    end subroutine test_transport

    real(dp) function dt_s(e)
        !! S factor [b keV] of H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992), table IV
        real(dp), intent(in) :: e
        call bosch_hale_s(e, 6.927e4_dp, 7.454e8_dp, 2.050e6_dp, 5.2002e4_dp, 0.0_dp, 63.8_dp, &
            -0.995_dp, 6.981e-5_dp, 1.728e-4_dp, dt_s)
        dt_s = dt_s*1.0e-3_dp
    end function dt_s

    subroutine test_thermal
        ! Heat of electrons and ions in a uniform plasma at an energy of 12 to 150 T, against one ion
        ! with the diffusion of its energy until it has 3 T/2
        use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast
        type(beam_t) :: beam
        type(beam_plasma_t) :: p
        type(beam_result_t) :: o
        type(beam_space_t) :: space
        type(fast_ion_profiles_t) :: f
        real(dp), parameter :: energy(3) = [36.0_dp, 75.0_dp, 75.0_dp], t(3) = [3.0_dp, 3.0_dp, &
            0.5_dp], elementary = 1.602176634e-19_dp
        real(dp) :: mean(5), l(2)
        integer :: k
        do k = 1, 3
            p = plasma_of([0.5_dp, 0.5_dp], [t(k), t(k)], 1.0_dp, 6)
            beam = radial_beam(energy(k), 2.014_dp, 3.0_dp)
            call inject(torus, 1, beam, p, 40, o, space, .true.)
            f = beam_profiles(space, beam, p, o)
            call coulomb_electron(0.5e20_dp, t(k)*1.0e3_dp, l(1))
            call coulomb_fast(0.5e20_dp, t(k)*1.0e3_dp, energy(k)*1.0e3_dp, 2.014_dp, 1.0_dp, &
                2.0_dp, l(2))
            mean = over_life(energy(k)*1.0e3_dp*elementary, 2.014_dp, 0.5e20_dp, t(k)*1.0e3_dp, &
                2.0_dp, l)
            mean(3:4) = mean(3:4)*sum(f%particles*f%volume)
            print '(a, 2f6.1, 4f9.4)', 'E, T [keV], heat of electrons and ions, model over exact', &
                energy(k), t(k), mean(3:4)/(f%power - f%lost(LOSS_SHINE)), &
                sum(f%electrons*f%volume)/mean(3), sum(f%ions*f%volume)/mean(4)
            call check(all(abs([sum(f%electrons*f%volume), sum(f%ions*f%volume)] - mean(3:4)) &
                < 3.0e-3_dp*f%power), 'heat of electrons and ions')
        end do
    end subroutine test_thermal

    subroutine columns(f)
        ! The table has as many names as numbers in a line, and keeps the last one
        type(fast_ion_profiles_t), intent(in) :: f
        type(fast_ion_profiles_t) :: g, h
        character(1000) :: line(2)
        character(20) :: name(16)
        real(dp) :: number(16)
        integer :: io, k, m, status, commas(2)
        g = f; g%reactions(size(g%reactions, 1), :) = 7
        call fast_ion_write(g, 'fast_ion_columns.csv', status)
        call check(status == 0, 'table written')
        g%lost = [1, 2, 3, 4, 5]; g%escaped = [6, 7, 8, 9, 10]; g%stored = 11; g%growth = 12
        call fast_ion_write(g, 'fast_ion_columns.csv', status)
        call fast_ion_read('fast_ion_columns.csv', h, status)
        call check(status == 0, 'table read')
        call check(maxval(abs(h%volume/g%volume - 1)) < 1e-14_dp .and. maxval(abs(h%rho - g%rho)) < 1e-14_dp, &
            'shells of the table')
        call check(all(abs(h%ions - g%ions) <= 1e-14_dp*abs(g%ions)) .and. &
            all(abs(h%thermal - g%thermal) <= 1e-14_dp*abs(g%thermal)) .and. &
            all(abs(h%electrons - g%electrons) <= 1e-14_dp*abs(g%electrons)) .and. &
            all(abs(h%particles - g%particles) <= 1e-14_dp*abs(g%particles)) .and. &
            all(abs(h%density - g%density) <= 1e-14_dp*abs(g%density)) .and. &
            all(abs(h%parallel - g%parallel) <= 1e-14_dp*abs(g%parallel)) .and. &
            all(abs(h%perpendicular - g%perpendicular) <= 1e-14_dp*abs(g%perpendicular)) .and. &
            all(abs(h%unshielded - g%unshielded) <= 1e-14_dp*abs(g%unshielded)) .and. &
            all(abs(h%current - g%current) <= 1e-14_dp*abs(g%current)), 'columns that are read')
        call check(all(nint(h%lost) == [1, 2, 3, 4, 5]) .and. all(nint(h%escaped) == [6, 7, 8, 9, 10]) .and. &
            nint(h%stored) == 11 .and. nint(h%growth) == 12 .and. abs(h%power/g%power - 1) < 1e-14_dp, &
            'totals that are read')
        ! Half of the middle shell in rho^2
        k = size(g%volume)/2
        call check(abs(h%inside(g%ions, sqrt((g%rho(k - 1)**2 + g%rho(k)**2)/2))/(sum(g%ions(:k - 1)*g%volume(:k - 1)) &
            + g%ions(k)*g%volume(k)/2) - 1) < 1e-12_dp, 'power inside of a radius')
        open (newunit=io, file='fast_ion_columns.csv', status='old', action='read')
        do
            read (io, '(a)') line(1)
            if (line(1)(1:1) /= '#') exit
        end do
        read (io, '(a)') line(2)
        close (io, status='delete')
        do m = 1, 2
            commas(m) = count([(line(m)(k:k) == ',', k=1, len_trim(line(m)))])
        end do
        call check(commas(1) == commas(2), 'names and numbers of the table')
        read (line(1), *) name
        read (line(2), *) number
        call check(name(16) == 'He3_D_p_m3_s' .and. nint(number(16)) == 7, 'last column')
    end subroutine columns

    subroutine test_symmetry
        ! One plane of the tokamak against three dimensions, and a right-handed against a
        ! left-handed chart of the same field
        type(circle_t), target, save :: mirrored
        type(beam_result_t) :: plane, full, other
        type(beam_space_t) :: space
        type(beam_plasma_t) :: p
        p = peaked(1.8_dp)
        call inject(torus, 1, tangential(), p, 40, plane, space, .true.)
        call inject(torus, 1, tangential(), p, 40, full, space, .false.)
        call check(all(abs(plane%shell - full%shell) &
            <= 1.0e-7_dp*spread(maxval(abs(full%shell), 2), 2, shells)), 'one plane')
        mirrored = torus; mirrored%side = -1
        call inject(mirrored, 1, tangential(), p, 40, other, space, .true.)
        call check(all(abs(other%shell - plane%shell) &
            <= 1.0e-7_dp*spread(maxval(abs(plane%shell), 2), 2, shells)), 'handedness')
    end subroutine test_symmetry

    subroutine test_stellarator
        ! Five field periods against one, the same beam a field period further, resolution
        type(torus_t), target, save :: helical
        type(beam_t) :: beam, turned
        type(beam_result_t) :: one, two, fine
        type(beam_space_t) :: space
        real(dp) :: c, s
        type(beam_plasma_t) :: p
        p = peaked(1.8_dp); beam = tangential(); turned = beam
        helical = torus_t(r0=3.0_dp, helix=0.2_dp, nper=5)
        call inject(helical, 5, beam, p, 40, one, space, .false.)
        c = cos(2*pi/5); s = sin(2*pi/5)
        turned%position(:2) = [c*beam%position(1) - s*beam%position(2), &
            s*beam%position(1) + c*beam%position(2)]
        turned%direction(:2) = [c*beam%direction(1) - s*beam%direction(2), &
            s*beam%direction(1) + c*beam%direction(2)]
        turned%radius = 0; beam%radius = 0
        call inject(helical, 5, beam, p, 40, one, space, .false.)
        call inject(helical, 5, turned, p, 40, two, space, .false.)
        call close(two%shine, one%shine, 1.0e-9_dp, 'shine-through a period further')
        call check(all(abs(two%shell - one%shell) &
            <= 1.0e-7_dp*spread(maxval(abs(one%shell), 2), 2, shells)), 'a period further')
        call inject(helical, 5, beam, p, 160, fine, space, .false.)
        call close(one%shine, fine%shine, 3.0e-3_dp, 'shine-through and resolution')
        call close(sum(one%shell(BEAM_CURRENT, :)), sum(fine%shell(BEAM_CURRENT, :)), &
            2.0e-2_dp, 'current and resolution')
        call close(sum(one%shell(BEAM_ELECTRONS:BEAM_IONS, :)), beam%power*(1 - one%shine), &
            1.0e-12_dp, 'power in the stellarator')
    end subroutine test_stellarator

    subroutine test_derivatives
        type(beam_result_t) :: o, up, down
        type(beam_space_t) :: space
        type(beam_line_t), allocatable :: lines(:)
        integer :: i, m, status
        real(dp), parameter :: h = 1.0e-5_dp
        call beam_space_build(torus, 1, 2.0_dp, shells, space, status, .true.)
        call beam_lines(space, tangential(), 40, lines)
        call varied(space, lines, 0, 0.0_dp, o)
        do i = 1, beam_inputs
            call varied(space, lines, i, h, up); call varied(space, lines, i, -h, down)
            call close(o%dshine(i), (up%shine - down%shine)/(2*h), 1.0e-6_dp, 'd shine')
            do m = 1, BEAM_QUANTITIES
                call check(maxval(abs((up%shell(m, :) - down%shell(m, :))/(2*h) &
                    - o%derivative(m, :, i))) < 1.0e-6_dp*maxval(abs(o%shell(m, :))), &
                    'derivative of an output')
            end do
        end do
    end subroutine test_derivatives

    subroutine varied(space, lines, i, change, result)
        type(beam_space_t), intent(in) :: space
        type(beam_line_t), intent(in) :: lines(:)
        integer, intent(in) :: i
        real(dp), intent(in) :: change
        type(beam_result_t), intent(out) :: result
        type(beam_plasma_t) :: p
        type(beam_t) :: b
        p = peaked(1.8_dp); b = tangential()
        if (i == 1) p%density = p%density*exp(change)
        if (i == 2) p%temperature = p%temperature*exp(change)
        if (i == 3) p%zeff = p%zeff + change
        if (i == 4) b%energy = b%energy*exp(change)
        ! A1 scales the whole cross section
        if (i == 5) p%stopping%hydrogen(1, :) = p%stopping%hydrogen(1, :)*exp(change)
        call beam_heat(space, lines, b, p, result)
    end subroutine varied

    subroutine test_fokker_planck
        ! Loss of energy of one ion by the exact Fokker-Planck coefficients of Maxwellian electrons
        ! and ions against 2 E (1 + vc^3/v^3)/tau: friction m v . A less the diffusion m tr D
        use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast
        type(homma_pair_t) :: pair
        type(homma_coeff_t) :: a
        type(beam_plasma_t) :: p
        type(beam_slowing_t) :: o
        real(dp), parameter :: charge = 1.602176634e-19_dp, dalton = 1.66053906892e-27_dp
        real(dp), parameter :: energies(3) = [50.0_dp, 100.0_dp, 200.0_dp]
        real(dp) :: v, lost(2), model(2), le, li, heat(2)
        integer :: k
        p = plasma_of([0.5_dp, 0.5_dp], [3.0_dp, 3.0_dp], 1.0_dp, 6)
        do k = 1, 3
            call beam_slow(p, energies(k), 2.014_dp, 0.5_dp, 3.0_dp, o)
            v = beam_speed(energies(k), 2.014_dp)
            call coulomb_electron(0.5e20_dp, 3.0e3_dp, le)
            call coulomb_fast(0.5e20_dp, 3.0e3_dp, energies(k)*1.0e3_dp, 2.014_dp, 1.0_dp, &
                2.014_dp, li)
            pair = homma_pair_t(n_b=0.5e20_dp, t_b=3.0e3_dp*charge, m_b=9.1093837015e-31_dp, &
                q_b=-charge, m_a=2.014_dp*dalton, q_a=charge, lnlambda=le)
            call homma_point(pair, [v, 0.0_dp, 0.0_dp], 8.0_dp, 8.0_dp, a)
            lost(1) = -pair%m_a*v*a%a_m(1)
            heat(1) = pair%m_a*(a%d_m(1, 1) + a%d_m(2, 2) + a%d_m(3, 3))
            pair%m_b = 2.014_dp*dalton; pair%q_b = charge; pair%lnlambda = li
            call homma_point(pair, [v, 0.0_dp, 0.0_dp], 8.0_dp, 8.0_dp, a)
            lost(2) = -pair%m_a*v*a%a_m(1)
            heat(2) = pair%m_a*(a%d_m(1, 1) + a%d_m(2, 2) + a%d_m(3, 3))
            model = 2*energies(k)*1.0e3_dp*charge/o%tau*[1.0_dp, 1/o%x**3]
            print '(a, f7.1, 4f9.4)', 'E [keV], friction and net loss over the model, e and i', &
                energies(k), lost/model, (lost - heat)/model
            ! The electrons: 1 - 3 v^2/(5 vte^2), the ions: 1 up to exp(-v^2/vti^2)
            ! after the deflection. The electrons return 3 T/2 of the energy.
            call check(abs(lost(1)/model(1) - 1 + 0.3_dp*9.1093837015e-31_dp*v**2 &
                /(3.0e3_dp*charge)) < 2.0e-3_dp, 'electrons')
            call check(abs((lost(2) - heat(2))/model(2) - 1) < 2.0e-3_dp, 'ions')
            call check(abs(heat(1)/model(1) - 1.5_dp*3/energies(k)) < 2.0e-3_dp, 'heating')
        end do
    end subroutine test_fokker_planck

    subroutine close(value, expected, tolerance, name)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: name
        if (abs(value - expected) <= tolerance*abs(expected)) return
        print '(a, 2es24.16)', name, value, expected
        error stop 1
    end subroutine close

    subroutine check(ok, name)
        logical, intent(in) :: ok
        character(*), intent(in) :: name
        if (ok) return
        print '(a)', name
        error stop 1
    end subroutine check
end program test_neutral_beam
