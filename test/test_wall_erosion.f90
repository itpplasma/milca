!> Checks of the return of sputtered atoms to a plane wall
!> (docs/wall-loads.md).
module wall_erosion_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_orbit, only: orbit_t, orbit_space_t, MOVE_FREE, MOVE_FULL
    use milca_plasma_mc, only: mc_source_t
    implicit none
    type, extends(edge_field_t) :: straight_t
        real(dp) :: b(3) = 0
    contains
        procedure :: eval => straight_eval
    end type
    !> Particles of one velocity at one point.
    type, extends(mc_source_t) :: beam_t
        real(dp) :: x(3) = 0, v(3) = 0, charge = 0
    contains
        procedure :: launch => beam_launch
    end type
contains
    subroutine straight_eval(self, x, b, status, jac)
        class(straight_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        b = self%b
        status = merge(FIELD_OK, 1, all(abs(x) < 1e3_dp))
        if (present(jac)) jac = 0
    end subroutine straight_eval

    subroutine beam_launch(self, g, space, o, weight)
        class(beam_t), intent(in) :: self
        type(rng_t), intent(inout) :: g
        type(orbit_space_t), intent(in) :: space
        type(orbit_t), intent(inout) :: o
        real(dp), intent(out) :: weight
        weight = 1
        o%x = self%x
        o%v = self%v
        o%charge = self%charge
        o%motion = merge(MOVE_FULL, MOVE_FREE, self%charge > 0)
    end subroutine beam_launch
end module wall_erosion_case

program test_wall_erosion
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data, only: ATOMIC_OK
    use milca_edge_atomic_readers, only: atomic_read_adf11
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_given, BG_NF, BG_N, BG_T, BG_U, BG_RHO, &
        BG_L, BG3D_OK
    use milca_edge_impurity_mc, only: RATES_CONSTANT, RATES_DATA
    use milca_edge_orbit, only: orbit_space_t
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_wall_source_t, &
        mc_result_t, mc_run, MC_OK, TRI_COUNT, TRI_ENERGY, TRI_COS, TRI_DEPOSIT, TRI_N
    use milca_edge_impurity_surface, only: emission_energy_max
    use wall_erosion_case, only: straight_t, beam_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        amu = 1.66053906660e-27_dp, tungsten = 183.84_dp*amu, deuteron = 3.3435837768e-27_dp, &
        centre = 1.5_dp
    type(straight_t), target :: field
    type(edge_mesh_t), target :: mesh
    type(edge_bg3d_t), target :: bg
    type(orbit_space_t) :: space
    type(mc_plasma_t) :: plasma
    type(mc_particle_t) :: atom
    type(mc_control_t) :: control
    character(16) :: which

    call get_command_argument(1, which)
    select case (which)
    case ('prompt'); call prompt()
    case ('sheath'); call sheath()
    case ('samples'); call samples()
    case default; error stop 'unknown check'
    end select
contains

    !> Discs of the radii 0.5 mm (tag 1), 5 mm (tag 2) and 10 cm (tag 3) on
    !> z = 0 about (1.5 m, 0), closed by a cylinder of the given height, in
    !> a uniform plasma. The field meets the wall at the angle alpha.
    subroutine plate(b, alpha, n, te, height)
        real(dp), intent(in) :: b, alpha, n, te, height
        real(dp), allocatable :: values(:, :, :, :)
        integer :: status
        call mesh_add_revolution(mesh, 1, reshape([0.0_dp, 0.0_dp, 5e-4_dp, 0.0_dp], [2, 2]), &
            0.0_dp, 2*pi, 48)
        call mesh_add_revolution(mesh, 2, reshape([5e-4_dp, 0.0_dp, 5e-3_dp, 0.0_dp], [2, 2]), &
            0.0_dp, 2*pi, 48)
        call mesh_add_revolution(mesh, 3, reshape([5e-3_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.1_dp, &
            height, 0.0_dp, height], [2, 4]), 0.0_dp, 2*pi, 48)
        mesh%v(1, :, :) = mesh%v(1, :, :) + centre
        call mesh_finalize(mesh, 48)
        field%periods = 0
        field%b = b*[0.0_dp, cos(alpha), -sin(alpha)]
        allocate (values(BG_NF, 4, 4, 4), source=0.0_dp)
        values(BG_N, :, :, :) = n
        values(BG_T, :, :, :) = te*qe
        values(BG_U, :, :, :) = sqrt(2*te*qe/deuteron)
        values(BG_RHO, :, :, :) = 1
        values(BG_L, :, :, :) = 1
        call bg3d_given(bg, 2*pi, [1.0_dp, 1.3_dp, 1.6_dp, 2.0_dp], [-0.1_dp, 0.0_dp, 0.1_dp, &
            0.2_dp], values, status)
        call require(status == BG3D_OK, 'background')
        space%field => field
        space%mesh => mesh
        space%gyro = .true.
        space%bg => bg
        plasma%bg => bg
        atom%mass = tungsten
        atom%nuclear = 74
    end subroutine plate

    !> Atoms that leave a wall parallel to the field with one speed along its
    !> normal are ionised at the height h with the density exp(-h nu/v)
    !> nu/v. The ion turns about a centre at the height h with the radius
    !> v/omega and returns for h < v/omega: 1 - exp(-nu/omega).
    subroutine prompt()
        type(beam_t) :: beam
        type(mc_result_t) :: res
        real(dp) :: omega, share, exact, error
        real(dp), parameter :: ratio(3) = [0.3_dp, 1.0_dp, 3.0_dp]
        integer :: k
        call plate(2.0_dp, 0.0_dp, 1e19_dp, 20.0_dp, 0.05_dp)
        omega = qe*norm2(field%b)/tungsten
        beam%rate = 1
        beam%x = [centre + 1e-4_dp, 2e-4_dp, 1e-9_dp]
        beam%v = [0.0_dp, 0.0_dp, 3e3_dp]
        atom%rates%kind = RATES_CONSTANT
        allocate (atom%rates%ionisation(0:74), atom%rates%recombination(0:74), source=0.0_dp)
        ! two gyrations as an ion without collisions
        control%markers = 40000; control%step_length = 1; control%dt_factor = 1
        control%t_max = 30/omega
        do k = 1, 3
            atom%rates%ionisation(0) = ratio(k)*omega/1e19_dp
            call mc_run(space, plasma, atom, beam, control, res)
            call require(res%status == MC_OK, 'run')
            share = res%prompt
            exact = 1 - exp(-ratio(k))
            error = sqrt(exact*(1 - exact)/control%markers)
            print '(a,f5.2,2(a,f8.5),a,f8.5)', 'rate over gyrofrequency', ratio(k), '  returned', &
                share, '  exact', exact, '  error', error
            call require(abs(share - exact) < 4*error, 'prompt return')
        end do
    end subroutine prompt

    !> An ion gains the whole drop on its way through the sheath, whatever
    !> its orbit in it. At 5 deg the magnetic pre-sheath takes 2.44 of 2.84
    !> T_e and the Debye sheath the rest, at 1.5 deg the pre-sheath all.
    subroutine sheath()
        type(beam_t) :: beam
        type(mc_result_t) :: res
        real(dp), parameter :: te = 30, drop = 2.84_dp, energy = 60, angle(2) = [5.0_dp, 1.5_dp]
        real(dp) :: gain, v
        integer :: k
        do k = 1, 2
            mesh = edge_mesh_t()
            call plate(2.0_dp, angle(k)*pi/180, 1e19_dp, te, 0.05_dp)
            space%sheath_drop = drop; space%ion_mass = deuteron
            atom%mass = deuteron
            v = sqrt(2*energy*qe/deuteron)
            beam%rate = 1; beam%charge = 1
            beam%x = [centre, -0.09_dp, 4.2e-3_dp]
            ! a small gyration, so that every ion meets the wall in the same way
            beam%v = v*field%b/norm2(field%b)
            control%markers = 2; control%dt_factor = 1; control%t_max = 1e-3_dp
            call mc_run(space, plasma, atom, beam, control, res)
            call require(res%status == MC_OK, 'run')
            gain = sum(res%tri(TRI_ENERGY, :))/sum(res%tri(TRI_COUNT, :))/qe - energy
            print '(a,f5.1,2(a,f9.4))', 'angle', angle(k), '  gain over T_e', gain/te, &
                '  drop', drop
            call require(abs(gain/(drop*te) - 1) < 0.01_dp, 'gain in the sheath')
        end do
    end subroutine sheath

    !> Tungsten samples of 1 mm and 1 cm in DIII-D: share of the sputtered
    !> atoms that comes back to the sample, against the codes ERO (Ding et
    !> al., OSTI 1238648: 2.25 T, 1.5 deg, 1 m^2/s, plasma of their sheath
    !> calculation) and REDEP/WBC (Brooks et al., OSTI 1184989, with the
    !> field and diffusion of the former). Carbon 3+ sputters. The user
    !> supplies the ionisation rates of tungsten (ADF11 scd50, acd50).
    subroutine samples()
        real(dp), parameter :: drop = 2.84_dp, density(2) = [1.5e19_dp, 4.5e19_dp], &
            temperature(2) = [31.0_dp, 20.0_dp], published(2, 2) = reshape([0.09_dp, 0.65_dp, &
            0.193_dp, 0.742_dp], [2, 2])
        type(mc_wall_source_t) :: source
        type(mc_result_t) :: res
        character(512) :: dir
        integer :: k, status, t, m
        real(dp) :: share, s, back(TRI_N)
        call get_environment_variable('MILCA_ATOMIC_DATA_USER', dir, status=status)
        if (status /= 0 .or. len_trim(dir) == 0) stop 77
        atom%rates%kind = RATES_DATA
        allocate (atom%rates%ionisation_data(0:73), atom%rates%recombination_data(1:74))
        do k = 1, 74
            call atomic_read_adf11(trim(dir)//'/scd50_w.dat', k, &
                atom%rates%ionisation_data(k - 1), status)
            if (status /= ATOMIC_OK) stop 77
            call atomic_read_adf11(trim(dir)//'/acd50_w.dat', k, &
                atom%rates%recombination_data(k), status)
            if (status /= ATOMIC_OK) stop 77
        end do
        plasma%mass = [deuteron]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        atom%d_perp = 1
        control%markers = 20000; control%step_length = 0.02_dp; control%dt_factor = 0.05_dp
        control%t_max = 1e-3_dp
        do m = 1, 2
            mesh = edge_mesh_t()
            call plate(2.25_dp, 1.5_dp*pi/180, density(m), temperature(m), 0.05_dp)
            space%sheath_drop = drop; space%ion_mass = deuteron
            source%rate = 1
            source%cdf = 0*mesh%area
            source%side = sign(1.0_dp, mesh%normal(3, :))
            source%emax = 0*mesh%area + emission_energy_max(12.011_dp, 183.84_dp, 8.68_dp, &
                (2 + 3*drop)*temperature(m), .false.)
            do k = 1, 2
                s = 0
                do t = 1, mesh%ntri
                    if (mesh%tag(t) <= k) s = s + mesh%area(t)
                    source%cdf(t) = s
                end do
                source%cdf = source%cdf/s
                call mc_run(space, plasma, atom, source, control, res)
                call require(res%status == MC_OK, 'run')
                back = sum(res%tri, 2, mask=spread(mesh%tag <= k, 1, TRI_N))
                share = back(TRI_DEPOSIT)
                print '(a,es8.1,3(a,f6.1),2(a,f7.4),2(a,f6.1))', 'density', density(m), &
                    '  temperature [eV]', temperature(m), '  diameter [mm]', &
                    merge(1.0_dp, 10.0_dp, k == 1), '  back [%]', 100*share, '  published', &
                    published(k, m), '  error', sqrt(share*(1 - share)/control%markers), &
                    '  energy [eV]', back(TRI_ENERGY)/share/qe, '  angle [deg]', &
                    acos(abs(back(TRI_COS))/share)*180/pi
                call require(abs(share - published(k, m)) < 0.1_dp, 'share of the return')
            end do
        end do
    end subroutine samples

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAILED: '//what
        error stop 1
    end subroutine require
end program test_wall_erosion
