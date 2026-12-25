!> Tearing mode of a tokamak or stellarator from its linear phase to saturation, in reduced MHD on
!! the mesh for islands (docs/reduced-mhd-nn2.md, "Evolution"), with pressure and bootstrap current.
!! Usage: reduced_tearing INPUT, with INPUT a namelist &evolution in SI units
!! (doc/user/mhd/nonlinear.md, examples/stability/tearing_evolution.nml).
!! The solver works in m, T and the time sqrt(mu0 rho) m/T.
program reduced_tearing
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_equilibrium_nonnested, only: free_b_field_t
    use milca_nonnested_mapped, only: nn_map_t
    use milca_reduced_state, only: rm_nested_state
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_tabulate
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_field_t, bootstrap_field_build
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual, rm_jacobian, rm_pencil, rm_motion_t
    use milca_reduced_mhd_evolution, only: rm_evolution_t, rm_evolution_init, rm_evolve
    use milca_shift_invert, only: shift_invert_spectrum
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes
    use fortsparse, only: csc_t
    implicit none
    ! Internal procedures are passed as arguments. With static host variables
    ! they need no trampoline.
    save
    real(dp), parameter :: twopi = 2*acos(-1.0_dp), mu0 = 2*twopi*1.0e-7_dp
    character(1024) :: equilibrium = ''
    real(dp) :: mass_density = 0, resistivity = 0, viscosity = 0, growth = 0, duration = 0
    ! Largest flux of the perturbation over that of the equilibrium, error of a step
    real(dp) :: amplitude = 1.0e-4_dp, tolerance = 1.0e-2_dp
    real(dp) :: q = 2 ! rings are packed where the safety factor has this value
    ! Heat diffusivities [m^2/s] of a plasma with pressure
    real(dp) :: chi_parallel = 0, chi_perp = 0
    ! Coefficients in s of n_e [m^-3], T_e and T_i [eV] and the ion charge for the bootstrap current
    real(dp) :: density(10) = 0, electron_temperature(10) = 0, ion_temperature(10) = 0
    real(dp) :: effective_charge = 1
    ! eigenvalues: number of modes about the final state, those nearest to the rate near [1/s]
    integer :: rings = 12, degree = 2, modes = 2, outputs = 40, eigenvalues = 0
    real(dp) :: near = 0
    namelist /evolution/ equilibrium, mass_density, resistivity, viscosity, growth, duration, &
        amplitude, tolerance, q, rings, degree, modes, outputs, &
        chi_parallel, chi_perp, density, electron_temperature, ion_temperature, effective_charge, &
        eigenvalues, near
    type(nn_map_t), target :: map
    type(vmec_flux_t), target :: eq
    type(bootstrap_field_t) :: drive
    type(free_b_field_t), target :: field
    type(nc_problem_t), target :: problem
    type(nc_report_t) :: report
    type(rm_layout_t) :: lay
    type(rm_motion_t) :: motion
    type(rm_evolution_t) :: flow
    type(csc_t) :: ampere, shifted, mass
    real(dp), allocatable :: nodes(:, :), x(:), load(:)
    logical, allocatable :: massless(:)
    character(1024) :: arg, reason
    type(flux_point_t) :: centre
    real(dp) :: residuals(2), flux, pressure, dt, unit
    integer :: i, st, steps, io
    if (command_argument_count() /= 1) call fail('usage: reduced_tearing INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=evolution, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist evolution: '//trim(reason))
    close (io)
    if (.not. (mass_density > 0 .and. resistivity > 0 .and. duration > 0)) &
        call fail('mass_density, resistivity and duration have to be positive')
    unit = sqrt(mu0*mass_density)
    call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
    if (st /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    call eq%evaluate(1.0e-6_dp, 0.0_dp, 0.0_dp, centre)
    pressure = centre%p*eq%b0**2
    if (density(1) > 0) call bootstrap_profile()
    call rm_nested_state(eq, eq%b0, packed(rings, resonance()), degree, modes, field, problem, map, x, &
        st, reason)
    if (st /= 0) call fail(trim(reason))
    lay = rm_layout(field)
    flux = poloidal_flux()/field%f_vac
    problem%g_par = mu0/(resistivity*unit); problem%g_perp = 1.0e-9_dp
    problem%source => nothing
    problem%closure%drive = 'V'
    if (pressure > 0) then
        if (.not. (chi_perp > 0 .and. chi_parallel >= chi_perp)) &
            call fail('a plasma with pressure needs chi_parallel >= chi_perp > 0')
        problem%chi_par = chi_parallel*unit; problem%chi_perp = chi_perp*unit
    end if
    if (density(1) > 0) then
        call nc_tabulate(field, problem, bootstrap, problem%bootstrap, st)
        if (st /= 0) call fail('bootstrap current')
    end if
    ! The residual of the equilibrium is the loop voltage and the heating that hold it.
    call rm_residual(field, problem, x, load, st)
    if (st == 0) call rm_jacobian(field, problem, x, ampere, st)
    if (st /= 0) call fail('assembly')
    motion%vorticity = .true.; motion%viscosity = viscosity*unit
    motion%shift = growth*unit
    lay = rm_layout(field, motion)
    x = [x, [(0.0_dp, i=size(x) + 1, lay%n)]]
    load = [load, [(0.0_dp, i=size(load) + 1, lay%n)]]
    if (growth > 0) then
        call linear_mode()
    else
        call seed()
    end if
    ! A field that is zero has no scale for the convergence test of Newton's method.
    if (.not. pressure > 0) x(lay%ip + 1:lay%ip + lay%n0) = 1.0e-24_dp
    motion%shift = 0
    call rm_evolution_init(flow, field, problem, motion, st, load)
    if (st /= 0) call fail('assembly')
    print '(a)', '# time [s], energy of the poloidal field [J] for n = 0, 1, ..., phase of n = 1, steps'
    dt = duration/unit/(10*outputs); steps = 0
    call energies(0.0_dp)
    do i = 1, outputs
        call rm_evolve(flow, x, duration/unit/outputs, dt, tolerance, report, steps, st)
        if (st /= 0) call fail(trim(report%message))
        call energies(i*duration/outputs)
    end do
    if (eigenvalues > 0) call final_modes()
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'reduced_tearing: '//message
        error stop 1
    end subroutine

    subroutine linear_mode()
        ! Adds the mode with the growth rate next to growth.
        complex(dp) :: values(2)
        complex(dp), allocatable :: vectors(:, :)
        allocate (vectors(lay%n, 2))
        call rm_pencil(field, problem, x, motion, shifted, mass, massless, st)
        if (st == 0) call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, &
            vectors, residuals, st)
        if (st /= 0) call fail('no mode found next to growth')
        print '(a, i0, a, f8.4, a, es13.6, a, es9.2, a)', 'unknowns ', lay%n, ', axis at ', norm2(centre%x(1:2)), &
            ' m, growth rate ', real(values(1))/unit, ' 1/s, frequency ', aimag(values(1))/unit, ' 1/s'
        if (.not. real(values(1)) > 0) call fail('the mode next to growth is stable')
        vectors(:, 1) = amplitude*flux*vectors(:, 1)/maxval(abs(vectors(lay%iu + 1:lay%iu + lay%nv, 1)))
        x = x + real(vectors(:, 1))
    end subroutine

    subroutine final_modes()
        ! Growth rates about the final state, an island if the evolution has saturated. In a
        ! tokamak one of them is zero, the rotation of the island.
        complex(dp) :: values(eigenvalues)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: errors(eigenvalues)
        allocate (vectors(lay%n, eigenvalues))
        motion%shift = near*unit
        call rm_pencil(field, problem, x, motion, shifted, mass, massless, st)
        if (st == 0) call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, &
            vectors, errors, st)
        if (st /= 0) call fail('no modes of the final state found next to near')
        print '(a)', '# modes of the final state: growth rate [1/s], frequency [rad/s], residual'
        do i = 1, eigenvalues
            print '(a, 2es14.6, es10.1)', 'mode', real(values(i))/unit, aimag(values(i))/unit, errors(i)
        end do
    end subroutine

    subroutine seed()
        ! Adds the helical flux of an island with the poloidal mode number q at n = 1. The
        ! peak of rho^m (1 - rho^2) is moved to the resonance by a power of rho.
        real(dp) :: angle, m, k, peak, rho, sense
        m = q; peak = resonance()
        k = log(m/(m + 2))/(2*log(peak))
        ! The field lines turn by theta = sense iota phi in the plane (R, Z).
        sense = sign(1.0_dp, -centre%iota*dot_product(centre%xu(:, 1), cross(centre%xu(:, 2), centre%xu(:, 3))))
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            if (field%fs%sp(0)%bnd(i)) cycle
            rho = norm2(nodes(:, i) - field%centre)/maxval(norm2(nodes - spread(field%centre, 2, lay%n0), 1))
            angle = m*atan2(nodes(2, i) - field%centre(2), nodes(1, i) - field%centre(1))
            rho = amplitude*flux*rho**(k*m)*(1 - rho**(2*k))/(peak**(k*m)*(1 - peak**(2*k)))
            x(lay%iu + lay%n0 + i) = x(lay%iu + lay%n0 + i) + rho*cos(angle)
            x(lay%iu + 2*lay%n0 + i) = x(lay%iu + 2*lay%n0 + i) + sense*rho*sin(angle)
        end do
    end subroutine

    real(dp) function poloidal_flux()
        ! Over 2 pi, between the axis and the edge
        type(flux_point_t) :: p
        integer, parameter :: n = 200
        integer :: j
        poloidal_flux = 0
        do j = 1, n
            call eq%evaluate((j - 0.5_dp)/n, 0.0_dp, 0.0_dp, p)
            poloidal_flux = poloidal_flux + abs(p%iota*p%psi1)*eq%b0/n
        end do
    end function

    subroutine bootstrap_profile()
        type(flux_point_t) :: p
        real(dp) :: s, expected
        integer :: j
        integer, parameter :: checks = 8
        real(dp), parameter :: elementary = 1.602176634e-19_dp
        do j = 0, checks
            s = (j/real(checks, dp))**2
            call eq%evaluate(max(sqrt(s), 1.0e-6_dp), 0.0_dp, 0.0_dp, p)
            expected = mu0*elementary*series(density, s)*(series(electron_temperature, s) &
                + series(ion_temperature, s)/effective_charge)
            if (abs(expected - p%p*eq%b0**2) > 1.0e-2_dp*pressure) &
                call fail('density and temperatures do not give the pressure of the equilibrium')
        end do
        call bootstrap_field_build(eq, 1, eq%b0, bootstrap_plasma_t(density, electron_temperature, &
            ion_temperature, effective_charge, 0), drive, st)
        if (st /= 0) call fail('bootstrap current')
    end subroutine

    pure real(dp) function series(c, s)
        real(dp), intent(in) :: c(:), s
        integer :: k
        series = 0
        do k = size(c), 1, -1
            series = c(k) + s*series
        end do
    end function

    subroutine bootstrap(x, v)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: v(3)
        v = drive%at(x)
    end subroutine

    real(dp) function resonance()
        type(flux_point_t) :: p
        integer, parameter :: n = 800
        real(dp) :: iota
        integer :: j
        do j = 1, n
            resonance = j/real(n, dp)
            iota = abs(p%iota)
            call eq%evaluate(resonance, 0.0_dp, 0.0_dp, p)
            if (j > 1 .and. (iota*q - 1)*(abs(p%iota)*q - 1) <= 0) return
        end do
        call fail('the safety factor does not reach q')
    end function

    function packed(count, centre) result(u)
        ! Rings, five times as dense at centre as far from it
        integer, intent(in) :: count
        real(dp), intent(in) :: centre
        integer, parameter :: n = 2000
        real(dp) :: u(count), c(0:n)
        integer :: k
        c(0) = 0
        do k = 1, n
            c(k) = c(k - 1) + 1 + 4*exp(-(((k - 0.5_dp)/n - centre)/0.12_dp)**2)
        end do
        do k = 1, count
            u(k) = real(minloc(abs(c - k*c(n)/count), 1) - 1, dp)/n
        end do
    end function

    real(dp) function nothing(x)
        real(dp), intent(in) :: x(2)
        nothing = 0*x(1)
    end function

    subroutine energies(time)
        ! int |grad psi|^2/(2 mu0 R^2) dV of each harmonic from the rows of Ampere's law
        real(dp), intent(in) :: time
        real(dp) :: e(0:modes), product(lay%nv)
        integer :: col, p, row, block, i_max
        product = 0
        do col = 1, lay%nv
            do p = ampere%col_ptr(lay%iu + col), ampere%col_ptr(lay%iu + col + 1) - 1
                row = ampere%row_idx(p) - lay%ij
                if (row < 1 .or. row > lay%nv) cycle
                product(row) = product(row) + ampere%val(p)*x(lay%iu + col)
            end do
        end do
        e = 0
        do block = 0, 2*modes
            associate (first => block*lay%n0 + 1, last => (block + 1)*lay%n0, n => (block + 1)/2)
                e(n) = e(n) + twopi/(2*mu0)*dot_product(product(first:last), x(lay%iu + first:lay%iu + last))
            end associate
        end do
        i_max = maxloc(x(lay%iu + lay%n0 + 1:lay%iu + 2*lay%n0)**2 &
            + x(lay%iu + 2*lay%n0 + 1:lay%iu + 3*lay%n0)**2, 1)
        print '(es13.6, *(es14.6))', time, e, atan2(x(lay%iu + 2*lay%n0 + i_max), &
            x(lay%iu + lay%n0 + i_max)), real(steps, dp)
    end subroutine

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end program reduced_tearing
