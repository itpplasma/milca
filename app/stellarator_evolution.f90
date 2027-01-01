!> Tearing and pressure-driven modes of a stellarator in visco-resistive full MHD up to saturation
!! (docs/vrmhd-torus.md, "Mapped torus"). Usage: stellarator_evolution INPUT, with INPUT a namelist
!! &evolution (doc/user/mhd/nonlinear.md, examples/stability/stellarator_evolution.nml). SI units.
program stellarator_evolution
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_ode_bdf, only: bdf_options_t, bdf_state_t, bdf_report_t, bdf_init, bdf_integrate_to
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_nested_disc, only: nested_disc_rings
    use milca_vrmhd_fourier, only: vrmhd_fourier_t
    use milca_vrmhd_fourier_evolve, only: vrmhd_fourier_evolve_t, vrmhd_fourier_evolve_build, &
        vrmhd_fourier_evolve_expand, vrmhd_fourier_evolve_spectrum, vrmhd_fourier_mapped_energies, &
        vrmhd_fourier_evolve_amplitudes
    use milca_vrmhd_fourier_nonlinear, only: vrmhd_fourier_nonlinear_residual, VRMHD_NEGATIVE
    use milca_vrmhd_nested, only: vrmhd_nested_state
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    implicit none
    real(dp), parameter :: mu0 = 4.0e-7_dp*acos(-1.0_dp)
    character(1024) :: equilibrium = ''
    ! kg/m^3, Ohm m, m^2/s, Pa. chi_parallel, chi_perp and diffusion in m^2/s, 0 for none
    real(dp) :: mass_density = 0, resistivity = 0, viscosity = 0, pressure = 0
    real(dp) :: chi_parallel = 0, chi_perp = 0, diffusion = 0
    logical :: isothermal = .false.
    ! Toroidal mode numbers 0, period, 2 period, ... up to modes. Rings are packed at the safety factor q and
    ! have at most sectors edges, 8, 16, 32, ...
    integer :: rings = 8, sectors = 32, degree = 3, modes = 2, period = 1
    real(dp) :: q = 0
    ! Start: the mode with the rate next to growth [1/s], with the largest velocity seed in Alfven speeds
    real(dp) :: growth = 0, seed = 1.0e-6_dp
    ! Time in s, printed outputs, relative error of a time step
    real(dp) :: duration = 0, tolerance = 1.0e-4_dp
    integer :: outputs = 40
    namelist /evolution/ equilibrium, mass_density, resistivity, viscosity, pressure, chi_parallel, chi_perp, &
        diffusion, isothermal, rings, sectors, degree, modes, period, q, growth, seed, duration, tolerance, &
        outputs
    integer, parameter :: linear_modes = 1
    type(vmec_flux_t), target :: eq
    type(vrmhd_fourier_t), target :: op
    type(vrmhd_parameters_t) :: p
    type(vrmhd_fourier_evolve_t), target :: problem
    real(dp), allocatable :: u(:), load(:), unused(:), zero(:), source(:, :, :, :), mode(:, :)
    complex(dp) :: rate
    character(1024) :: arg, reason
    real(dp) :: unit
    integer :: io, st, k, b, c, at
    if (command_argument_count() /= 1) call fail('usage: stellarator_evolution INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=evolution, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist evolution: '//trim(reason))
    close (io)
    if (.not. (mass_density > 0 .and. resistivity > 0 .and. viscosity > 0)) &
        call fail('mass_density, resistivity and viscosity have to be positive')
    if (rings < 2 .or. degree < 1 .or. period < 1 .or. modes < period) &
        call fail('rings has to be at least 2, degree and period at least 1 and modes at least period')
    call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
    if (st /= 0) call fail(trim(reason))
    ! Straight field lines keep the harmonics of the field apart, on which the solves rely.
    eq%straight = .true.
    call vrmhd_nested_state(eq, eq%b0, nested_disc_rings(rings, resonance()), sectors, degree, modes, period, &
        mu0*pressure, op, u, st, reason)
    if (st /= 0) call fail(trim(reason))
    ! In a shaped torus a flow with n = 2 period is nearly incompressible only together with those that the shape couples
    ! to it, n = periods - 2 period and periods + 2 period. Without them it stays small and the mode does not saturate.
    if (duration > 0 .and. op%periods > 0 .and. modes < op%periods + 2*period) &
        call fail('an evolution needs modes >= number of field periods + 2 period')
    ! Lengths in m, fields in T, mass density 1 and mu0 = 1: times are in units of 1/unit seconds.
    unit = sqrt(mu0*mass_density)
    p%mi = 1; p%mu0 = 1
    p%eta0 = resistivity/mu0*unit; p%nu0 = viscosity*unit
    p%eta_exponent = 0; p%nu_exponent = 0; p%chi_parallel_exponent = 0
    p%chi_parallel0 = chi_parallel*unit; p%chi_perpendicular = chi_perp*unit
    p%d_parallel = diffusion*unit; p%d_perpendicular = diffusion*unit
    allocate (source(6, size(op%frame, 1), op%section%fs%nq, op%section%fs%mm%topology%n_triangles), source=0.0_dp)
    allocate (zero(op%ndof), source=0.0_dp)
    allocate (load(op%ndof), unused(op%ndof))
    if (isothermal) op%section%fixed(op%section%offset(5) + 1:op%section%offset(7)) = .true.
    ! The residual is the loop voltage, the heating and the force of the discretization that hold the state.
    call vrmhd_fourier_nonlinear_residual(op, p, u, zero, zero, zero, source, load, unused, st)
    if (st /= 0) call fail('assembly')
    print '(a, i0, a, i0, a, i0, a, i0)', 'triangles ', op%section%fs%mm%topology%n_triangles, &
        ', angles ', size(op%frame, 1), ', unknowns ', &
        op%section%ndof, ' in each of the harmonics, all ', op%ndof
    call vrmhd_fourier_evolve_build(problem, op, p, source(:, 1, :, :), load, u, size(op%frame, 1), st)
    if (st /= 0) call fail('evolution')
    call spectrum()
    if (duration > 0) call evolve()
contains
    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'stellarator_evolution: '//trim(text)
        error stop 1
    end subroutine

    real(dp) function resonance() result(rho)
        type(flux_point_t) :: point
        real(dp) :: miss, before
        integer, parameter :: n = 800
        integer :: j
        rho = 0.5_dp
        if (.not. q > 0) return
        before = 0
        do j = 1, n
            call eq%evaluate(j/real(n, dp), 0.0_dp, 0.0_dp, point)
            miss = abs(point%iota)*q - 1
            rho = (j - miss/(miss - before))/n
            if (j > 1 .and. miss*before <= 0) return
            before = miss
        end do
        call fail('the safety factor does not reach q')
    end function

    subroutine spectrum()
        complex(dp) :: values(linear_modes)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(linear_modes)
        allocate (vectors(count(problem%free), linear_modes))
        call vrmhd_fourier_evolve_spectrum(problem, pack(u, problem%free), growth*unit, values, vectors, residuals, st)
        if (st /= 0) call fail('no mode found next to growth')
        print '(a)', '# modes: growth rate [1/s], frequency [rad/s], residual'
        do k = 1, linear_modes
            print '(2es16.8, es10.2)', values(k)/unit, residuals(k)
        end do
        k = maxloc(real(values), 1)
        rate = values(k)
        mode = reshape([unpack(real(vectors(:, k)), problem%free, zero), &
            unpack(aimag(vectors(:, k)), problem%free, zero)], [op%ndof, 2])
    end subroutine

    subroutine evolve()
        type(bdf_options_t) :: options
        type(bdf_state_t) :: state
        type(bdf_report_t) :: report
        type(fortnum_status_t) :: info
        real(dp), allocatable :: all(:), slope(:)
        type(flux_point_t) :: axis
        real(dp) :: magnetic(2), start, kinetic(size(op%harmonic)), step, size_of
        integer :: steps
        size_of = 0
        do b = 1, size(op%harmonic)
            do c = 1, op%copies(b)
                at = op%offset(b) + (c - 1)*op%section%ndof
                size_of = max(size_of, maxval(abs(mode(at + op%section%offset(2) + 1:at + op%section%offset(5), 1))))
            end do
        end do
        ! b0 is the field at 1 m.
        call eq%evaluate(0.0_dp, 0.0_dp, 0.0_dp, axis)
        size_of = seed*eq%b0/hypot(axis%x(1), axis%x(2))/size_of
        all = u + size_of*mode(:, 1)
        slope = size_of*(real(rate)*mode(:, 1) - aimag(rate)*mode(:, 2))
        step = duration/unit/outputs
        options%initial_step = min(step, 0.01_dp/abs(rate)); options%max_step = step
        options%rtol = tolerance
        options%atol_each = tolerance*vrmhd_fourier_evolve_amplitudes(problem, all - u)
        ! A solve that needs more has a poor factor, which the next attempt replaces.
        options%max_krylov = options%restart
        call bdf_init(state, 0.0_dp, pack(all, problem%free), options, info, derivative=pack(slope, problem%free))
        if (info%code /= FORTNUM_OK) call fail('start of the time steps')
        print '(a)', '# time [s], steps, factorizations, magnetic energy [J]: '// &
            'change in the harmonics of the equilibrium, all other'// &
            ' harmonics, kinetic energy [J] of each toroidal mode number'
        steps = 0; start = 0
        do k = 0, outputs
            if (k > 0) then
                call bdf_integrate_to(problem, state, k*step, options, report, info)
                if (info%code /= FORTNUM_OK .and. report%callback_status == VRMHD_NEGATIVE) &
                    call fail('time step: the density or a temperature falls below zero')
                if (info%code /= FORTNUM_OK) call fail('time step')
                steps = steps + report%accepted
            end if
            call vrmhd_fourier_evolve_expand(problem, state%y, all)
            call vrmhd_fourier_mapped_energies(op, p%mu0, all, magnetic, kinetic, st)
            if (k == 0) start = magnetic(1)
            print '(es13.6, 2i7, *(es14.6))', state%t*unit, steps, problem%factorizations, (magnetic(1) - start)/mu0, &
                magnetic(2)/mu0, kinetic/mu0
        end do
    end subroutine
end program stellarator_evolution
