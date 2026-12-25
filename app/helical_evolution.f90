!> Mode of one helicity in a straight cylinder in visco-resistive full MHD, from its linear phase to
!! the saturated state, and the growth rates of both (docs/vrmhd-cylinder.md, "Program").
!! Usage: helical_evolution INPUT, with INPUT a namelist &helix (doc/user/mhd/nonlinear.md,
!! examples/stability/helical_tearing.nml). Units: minor radius, axial field at the wall, mu0 and
!! mass density are 1, so times count in Alfven times.
program helical_evolution
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_vrmhd_cylinder
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    use milca_vrmhd_section, only: vrmhd_section_t, vrmhd_section_build
    use milca_vrmhd_stationary, only: vrmhd_stationary_t, vrmhd_stationary_build
    use milca_vrmhd_drive, only: vrmhd_drive_build, VRMHD_LOOP_VOLTAGE_SOURCE
    use milca_vrmhd_steady, only: vrmhd_steady_solve, vrmhd_steady_options_t, vrmhd_steady_report_t, &
        vrmhd_steady_spectrum
    use milca_vrmhd_evolve, only: vrmhd_evolve_t, vrmhd_evolve_build, vrmhd_evolve_consistent, &
        vrmhd_evolve_expand
    use milca_vrmhd_rotation, only: vrmhd_rotation, vrmhd_rotation_reduction
    use fortfem_meridian_curved_mesh, only: meridian_mesh_t
    use fortsparse, only: csc_t, csc_matvec
    use fortnum_ode_bdf, only: bdf_options_t, bdf_state_t, bdf_report_t, bdf_init, bdf_integrate_to
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    implicit none
    type(vrmhd_cylinder_case_t) :: c
    integer :: m = 1, n = 1
    real(dp) :: r0 = 10, q0 = 0.9_dp, q_width = 0, q_power = 1, beta_poloidal = 1, edge_temperature = 0.05_dp
    real(dp) :: heat_centre = 0.3_dp, heat_width = 0.1_dp, lundquist = 1.0e6_dp, prandtl = 10
    real(dp) :: chi_perpendicular = 2.4e-5_dp, chi_ratio = 1.0e6_dp, density_diffusion = 1.0e-6_dp
    ! isothermal: both temperatures keep their profile
    logical :: isothermal = .false.
    ! packing: strength of the clustering of the rings at the resonance, 0 for equal rings
    integer :: rings = 16, degree = 2
    real(dp) :: packing = 3
    ! growth: eigenvalues are sought next to it. seed: largest velocity of the mode at the start
    real(dp) :: growth = 1.0e-3_dp, seed = 1.0e-6_dp, duration = 0, output_step = 10, tolerance = 1.0e-4_dp
    ! eigenvalues: number of modes about the final state, held fixed, next to each rate near
    integer :: eigenvalues = 0, i
    real(dp) :: near(8) = [1.0e-5_dp, (huge(1.0_dp), i=2, 8)]
    namelist /helix/ m, n, r0, q0, q_width, q_power, beta_poloidal, edge_temperature, heat_centre, heat_width, &
        lundquist, prandtl, chi_perpendicular, chi_ratio, density_diffusion, isothermal, rings, degree, &
        packing, growth, seed, duration, output_step, tolerance, eigenvalues, near
    integer, parameter :: linear_modes = 8
    type(vrmhd_cylinder_profile_t) :: prof
    type(meridian_mesh_t) :: mesh
    type(vrmhd_section_t), target :: op
    type(vrmhd_stationary_t) :: steady
    type(vrmhd_parameters_t) :: p
    type(csc_t) :: rotation
    real(dp), allocatable :: radii(:), start(:), u(:), mode(:), source(:, :, :), load(:), harmonic(:)
    logical, allocatable :: frozen(:)
    character(1024) :: arg, reason
    integer :: io, st
    if (command_argument_count() /= 1) call fail('usage: helical_evolution INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=helix, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist helix: '//trim(reason))
    close (io)
    if (m < 1 .or. n < 1) call fail('m and n have to be positive')
    if (rings < 2 .or. degree < 1) call fail('rings has to be at least 2 and degree at least 1')
    c = vrmhd_cylinder_case_t(r0=r0, q0=q0, q_width=q_width, q_power=q_power, mode=[m, n], beta_poloidal=beta_poloidal, &
        edge_temperature=edge_temperature, heat_centre=heat_centre, heat_width=heat_width, &
        lundquist=lundquist, prandtl=prandtl, chi_perpendicular=chi_perpendicular, chi_ratio=chi_ratio, &
        density_diffusion=density_diffusion)
    call discretize()
    call stationary()
    call spectrum(growth, linear_modes, mode)
    if (.not. allocated(mode)) call fail('no mode of the helicity next to growth')
    if (duration > 0) then
        call evolve()
        do i = 1, size(near)
            if (eigenvalues > 0 .and. near(i) < huge(near)) call spectrum(near(i), eigenvalues)
        end do
    end if
contains
    subroutine discretize()
        integer :: inner
        call vrmhd_cylinder_profiles(c, prof, st)
        if (st /= 0) call fail('profiles: r0, q0 and lundquist have to be positive')
        if (packing > 0) then
            radii = vrmhd_cylinder_radii(rings, resonance(), packing, 0.3_dp)
        else
            radii = [(real(i, dp)/rings, i=1, rings)]
        end if
        ! The mesh has to repeat after a rotation by 2 pi/m.
        inner = m*((7 + m)/m)
        call vrmhd_cylinder_mesh(radii, inner, 3.0_dp, mesh, st)
        if (st /= 0) call fail('mesh')
        call vrmhd_section_build(mesh, vrmhd_cylinder_symmetry(c), degree + 1, 1, op, st, &
            scalar_degree=degree, velocity_degree=degree + 1, coordinate_coframe=.true.)
        if (st /= 0) call fail('section')
        call vrmhd_stationary_build(op, steady, st)
        if (st /= 0) call fail('gauge')
        call vrmhd_rotation(op, m, rotation, st)
        if (st /= 0) call fail('rotation of the mesh')
        call vrmhd_cylinder_parameters(c, prof, p)
        allocate (source(6, op%fs%nq, op%fs%mm%topology%n_triangles), load(op%ndof), &
            harmonic(op%fs%sp(1)%ndof), start(op%ndof), u(steady%ndof), frozen(op%ndof))
        call vrmhd_cylinder_sources(op, c, prof, source, st)
        if (st == 0) call vrmhd_drive_build(op, VRMHD_LOOP_VOLTAGE_SOURCE, prof%axial_period, &
            prof%electric_field*prof%axial_period, source(:3, :, :), harmonic, source, load, st)
        if (st /= 0) call fail('sources')
        call vrmhd_cylinder_state(op, prof, start, st)
        if (st /= 0) call fail('start')
        frozen = .false.
        if (isothermal) then
            frozen(op%offset(5) + 1:op%offset(7)) = .true.
            op%fixed = op%fixed .or. frozen
        end if
        u = 0; u(:op%ndof) = start
        print '(a, i0, a, i0, a, i0)', 'triangles ', mesh%topology%n_triangles, ', unknowns ', op%ndof
    end subroutine

    real(dp) function resonance() result(r)
        real(dp) :: lower, upper
        lower = 0.01_dp; upper = 1
        do i = 1, 60
            r = (lower + upper)/2
            if (vrmhd_cylinder_q(prof, c, r)*n < m) then
                lower = r
            else
                upper = r
            end if
        end do
        print '(a, f8.5)', 'resonance at r = ', r
    end function

    subroutine stationary()
        ! Replaces u by the stationary state next to it. A state with an island has none that
        ! Newton's method finds, since every turn of it about the axis is another one.
        type(vrmhd_steady_options_t) :: options
        type(vrmhd_steady_report_t) :: report
        real(dp) :: energy(2)
        options%dtau = 10; options%growth = 4; options%rtol = 1.0e-12_dp
        call vrmhd_steady_solve(op, steady, p, start, source, load, u, options, report)
        if (report%status /= 0) call fail('no stationary axisymmetric state')
        energy = energies(u(:op%ndof))
        print '(a, i0, a, 2es14.6)', 'axisymmetric state: Newton steps ', report%iterations, &
            ', energy of the mode in B and v', energy
    end subroutine

    function energies(state) result(energy)
        real(dp), intent(in) :: state(:)
        real(dp) :: energy(2), q(2, 1)
        call vrmhd_cylinder_diagnostics(op, c%r0, state, [0.0_dp, 0.5_dp], q, energy, st, m)
        if (st /= 0) call fail('diagnostics')
    end function

    subroutine spectrum(sigma, count, fastest)
        ! Eigenvalues about u. A mode that does not repeat after a rotation by 2 pi/m belongs to
        ! a cylinder m times as long.
        real(dp), intent(in) :: sigma
        integer, intent(in) :: count
        real(dp), allocatable, intent(out), optional :: fastest(:)
        complex(dp) :: values(count), vectors(steady%ndof, count)
        real(dp) :: residuals(count), part(op%ndof, 2), change, best
        integer :: k, l
        call vrmhd_steady_spectrum(op, steady, p, u, start, source, frozen, sigma, values, vectors, &
            residuals, st)
        if (st /= 0) call fail('eigenvalues did not converge')
        print '(a, es10.2, a)', '# rates next to', sigma, ': growth rate, frequency, residual, period of the cylinder'
        best = -huge(best)
        do k = 1, count
            part(:, 1) = real(vectors(:op%ndof, k)); part(:, 2) = aimag(vectors(:op%ndof, k))
            change = 0
            do l = 1, 2
                change = change + sum((csc_matvec(rotation, part(:, l)) - part(:, l))**2)
            end do
            change = sqrt(change/sum(part**2))
            print '(2es16.8, es10.2, 2x, a)', values(k), residuals(k), &
                merge('1 ', 'm ', change < 1.0e-3_dp)
            if (.not. present(fastest) .or. change > 1.0e-3_dp .or. real(values(k)) <= best) cycle
            best = real(values(k))
            fastest = merge(part(:, 1), part(:, 2), norm2(part(:, 1)) > norm2(part(:, 2)))
        end do
    end subroutine

    subroutine evolve()
        ! Replaces u by the state at the time duration.
        type(vrmhd_evolve_t) :: problem
        type(bdf_options_t) :: options
        type(bdf_state_t) :: state
        type(bdf_report_t) :: report
        type(fortnum_status_t) :: info
        type(csc_t) :: reduction
        real(dp), allocatable :: y(:), derivative(:), lift(:)
        integer, allocatable :: representative(:)
        real(dp) :: energy(2)
        integer :: steps
        call vrmhd_rotation_reduction(op, m, .not. op%fixed, reduction, representative, st)
        if (st /= 0) call fail('fields with the symmetry of the mode')
        lift = merge(start, 0.0_dp, op%fixed)
        y = u(representative) + seed/maxval(abs(mode(op%offset(2) + 1:op%offset(5))))*mode(representative)
        call vrmhd_evolve_build(problem, op, p, source, lift, reduction, st, load=load, lag=8)
        if (st /= 0) call fail('evolution')
        problem%shift_tolerance = 0.5_dp
        allocate (derivative(size(y)))
        call vrmhd_evolve_consistent(problem, 0.0_dp, y, derivative, st)
        if (st /= 0) call fail('start of the evolution')
        options%adaptive = .true.; options%initial_step = 1
        options%rtol = tolerance; options%atol = tolerance*seed
        options%max_step = output_step
        call bdf_init(state, 0.0_dp, y, options, info, derivative=derivative)
        if (info%code /= FORTNUM_OK) call fail('start of the time steps')
        print '(a)', '# time, energy of the mode in B and v, steps, factorizations'
        steps = 0
        do
            call vrmhd_evolve_expand(problem, state%y, u(:op%ndof))
            energy = energies(u(:op%ndof))
            print '(f12.2, 2es16.8, 2i8)', state%t, energy, steps, problem%factorizations
            if (state%t >= duration) exit
            call bdf_integrate_to(problem, state, min(state%t + output_step, duration), options, report, info)
            if (info%code /= FORTNUM_OK) call fail('time step')
            steps = steps + report%accepted
        end do
    end subroutine

    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'helical_evolution: '//text
        error stop 1
    end subroutine
end program helical_evolution
