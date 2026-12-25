!> Tearing mode of a tokamak from its linear phase to saturation, in reduced MHD on the mesh for
!! islands (docs/reduced-mhd-nn2.md, "Evolution"), with pressure and bootstrap current.
!! Usage: reduced_tearing INPUT, with INPUT a namelist &evolution in SI units
!! (doc/user/mhd/nonlinear.md, examples/stability/tearing_evolution.nml).
!! The solver works in m, T and the time sqrt(mu0 rho) m/T.
program reduced_tearing
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_tabulate
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, bootstrap_ratio, &
        bootstrap_chart_surfaces, bootstrap_vector
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual, rm_jacobian, rm_pencil, &
        rm_motion_t
    use milca_reduced_mhd_evolution, only: rm_evolution_t, rm_evolution_init, rm_evolve
    use milca_shift_invert, only: shift_invert_spectrum
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes
    use fortsparse, only: csc_t
    implicit none
    real(dp), parameter :: twopi = 2*acos(-1.0_dp), mu0 = 2*twopi*1.0e-7_dp
    integer, parameter :: fine = 800 ! points of the profiles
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
    integer :: rings = 12, degree = 2, modes = 2, outputs = 40
    namelist /evolution/ equilibrium, mass_density, resistivity, viscosity, growth, duration, &
        amplitude, tolerance, q, rings, degree, modes, outputs, &
        chi_parallel, chi_perp, density, electron_temperature, ion_temperature, effective_charge
    type(flux_mesh_t) :: mesh
    type(vmec_flux_t) :: eq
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
    real(dp) :: psi(0:fine), ff(0:fine), pp(0:fine), pressure(0:fine), ratio(0:fine)
    real(dp) :: residuals(2), f_vac, axis(2), dt, unit, rho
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
    call profiles()
    if (density(1) > 0) call bootstrap_profile()
    call flux_mesh_build(packed(rings, resonance()), 8, 4096, degree, surface, mesh, st)
    if (st /= 0) call fail('the mesh on the flux surfaces is not valid')
    call nn_build(mesh, degree, modes, axis, 1.0_dp, f_vac, 1.0_dp, field, st)
    if (st /= 0) call fail('the finite elements could not be built')
    problem%g_par = mu0/(resistivity*unit); problem%g_perp = 1.0e-9_dp
    problem%source => nothing
    problem%closure%drive = 'V'
    if (pressure(0) > 0) then
        if (.not. (chi_perp > 0 .and. chi_parallel >= chi_perp)) &
            call fail('a plasma with pressure needs chi_parallel >= chi_perp > 0')
        problem%chi_par = chi_parallel*unit; problem%chi_perp = chi_perp*unit
    end if
    if (density(1) > 0) then
        call nc_tabulate(field, problem, bootstrap, problem%bootstrap, st)
        if (st /= 0) call fail('bootstrap current')
    end if
    ! Axisymmetric state. Its residual is the loop voltage and the heating that hold it.
    lay = rm_layout(field)
    allocate (x(lay%n), source=0.0_dp)
    call meridian_lagrange_nodes(field%fs, nodes)
    rho = 0.5_dp
    do i = 1, lay%n0
        rho = label(nodes(:, i))
        x(lay%iu + i) = (table(psi, rho) - psi(fine))/f_vac
        x(lay%ij + i) = (table(ff, rho) - nodes(1, i)**2*table(pp, rho))/f_vac
        x(lay%ip + i) = table(pressure, rho)
    end do
    where (field%fs%sp(0)%bnd) x(lay%iu + 1:lay%iu + lay%n0) = 0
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
    if (.not. pressure(0) > 0) x(lay%ip + 1:lay%ip + lay%n0) = 1.0e-24_dp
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
        print '(a, i0, a, f8.4, a, es13.6, a, es9.2, a)', 'unknowns ', lay%n, ', axis at ', axis(1), &
            ' m, growth rate ', real(values(1))/unit, ' 1/s, frequency ', aimag(values(1))/unit, ' 1/s'
        if (.not. real(values(1)) > 0) call fail('the mode next to growth is stable')
        vectors(:, 1) = amplitude*vectors(:, 1)/maxval(abs(vectors(lay%iu + 1:lay%iu + lay%nv, 1))) &
            *maxval(abs(x(lay%iu + 1:lay%iu + lay%n0)))
        x = x + real(vectors(:, 1))
    end subroutine

    subroutine seed()
        ! Adds the helical flux of an island with the poloidal mode number q at n = 1. The
        ! peak of rho^m (1 - rho^2) is moved to the resonance by a power of rho.
        real(dp) :: angle, m, k, centre
        type(flux_point_t) :: p
        m = q; centre = resonance()
        k = log(m/(m + 2))/(2*log(centre))
        do i = 1, lay%n0
            rho = label(nodes(:, i), p)
            angle = m*atan2(nodes(2, i) - axis(2), nodes(1, i) - axis(1))
            if (field%fs%sp(0)%bnd(i)) cycle
            rho = amplitude*psi(fine)/f_vac*rho**(k*m)*(1 - rho**(2*k)) &
                /(centre**(k*m)*(1 - centre**(2*k)))
            x(lay%iu + lay%n0 + i) = rho*cos(angle)
            x(lay%iu + 2*lay%n0 + i) = rho*sin(angle)
        end do
    end subroutine

    subroutine profiles()
        ! On rho = i/fine: poloidal flux psi over 2 pi, mu0 p, and the two parts of Ampere's law
        !     Delta* psi = ff - R^2 pp,  ff = -F dF/dpsi, pp = mu0 dp/dpsi, F = R B_phi.
        ! The reduced model has F of the edge everywhere, so its j is Delta* psi/F(edge). I, the
        ! poloidal circulation of B over 2 pi, gives ff: dI/drho = ff <J/R^2> - pp <J> with the
        ! Jacobian J and means over theta.
        type(flux_point_t) :: p
        real(dp) :: current(0:fine), jacobian(fine), weight(fine), b(3), jac, slope
        integer :: j, l
        integer, parameter :: turns = 32
        psi = 0; current = 0; jacobian = 0; weight = 0; f_vac = 0; axis = 0; ff = 0; pp = 0
        do j = 1, fine
            do l = 1, turns
                call eq%evaluate(j/real(fine, dp), twopi*l/turns, 0.0_dp, p)
                jac = dot_product(p%xu(:, 1), cross(p%xu(:, 2), p%xu(:, 3)))
                b = eq%b0*p%psi1/jac*((p%iota - p%lam(2))*p%xu(:, 2) + (1 + p%lam(1))*p%xu(:, 3))
                current(j) = current(j) + dot_product(b, p%xu(:, 2))/turns
                if (j == fine) f_vac = f_vac + abs(dot_product(b, p%xu(:, 3)))/turns
                jacobian(j) = jacobian(j) + abs(jac)/turns
                weight(j) = weight(j) + abs(jac)/dot_product(p%xu(:, 3), p%xu(:, 3))/turns
            end do
            current(j) = abs(current(j))
            pressure(j) = p%p*eq%b0**2
            pp(j) = p%pp*eq%b0/abs(p%iota*p%psi1)
        end do
        do j = 1, fine
            call eq%evaluate((j - 0.5_dp)/fine, 0.0_dp, 0.0_dp, p)
            psi(j) = psi(j - 1) + abs(p%iota*p%psi1)*eq%b0/fine
        end do
        do l = 1, turns
            call eq%evaluate(1.0e-6_dp, twopi*l/turns, 0.0_dp, p)
            axis = axis + [norm2(p%x(1:2)), p%x(3)]/turns
        end do
        pressure(0) = p%p*eq%b0**2
        do j = 2, fine - 2
            slope = (8*(current(j + 1) - current(j - 1)) - (current(j + 2) - current(j - 2)))*fine/12
            ff(j) = (slope + pp(j)*jacobian(j))/weight(j)
        end do
        ff(0:1) = ff(2); pp(0) = pp(1)
        ff(fine - 1) = 2*ff(fine - 2) - ff(fine - 3); ff(fine) = 2*ff(fine - 1) - ff(fine - 2)
    end subroutine

    subroutine bootstrap_profile()
        ! ratio = c of k = c grad s/|grad s|^2. The solver has the plasma current against B, so c
        ! is positive for a bootstrap current along the plasma current.
        type(bootstrap_plasma_t) :: plasma
        type(bootstrap_surface_t), allocatable :: surfaces(:)
        real(dp) :: rho(fine), s, p
        integer :: j
        real(dp), parameter :: elementary = 1.602176634e-19_dp
        plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, effective_charge, 0)
        rho = [(j/real(fine, dp), j=1, fine)]
        do j = 0, fine, fine/8
            s = (j/real(fine, dp))**2
            p = mu0*elementary*series(density, s)*(series(electron_temperature, s) &
                + series(ion_temperature, s)/effective_charge)
            if (abs(p - pressure(j)) > 1.0e-2_dp*pressure(0)) &
                call fail('density and temperatures do not give the pressure of the equilibrium')
        end do
        call bootstrap_chart_surfaces(eq, 1, eq%b0, rho, 64, 1, surfaces, st)
        if (st /= 0) call fail('bootstrap current')
        ratio(1:) = -bootstrap_ratio(surfaces, plasma, 1)*sign(1.0_dp, surfaces(fine)%i/surfaces(fine)%psi_s)
        ratio(0) = ratio(1)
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
        type(flux_point_t) :: p
        real(dp) :: rho
        rho = label(x(1:2), p)
        v = bootstrap_vector(table(ratio, rho), rho, p%xu)
    end subroutine

    real(dp) function resonance()
        type(flux_point_t) :: p
        integer :: j
        do j = 1, fine
            resonance = j/real(fine, dp)
            call eq%evaluate(resonance, 0.0_dp, 0.0_dp, p)
            if (abs(p%iota)*q < 1) return
        end do
        call fail('the safety factor does not reach q')
    end function

    real(dp) function label(point, chart)
        ! rho of a point (R, Z) by Newton's method in (rho cos theta, rho sin theta), which
        ! is regular on the axis. The first guess is an ellipse around the axis.
        real(dp), intent(in) :: point(2)
        type(flux_point_t), intent(out), optional :: chart
        type(flux_point_t) :: p, right, top
        real(dp) :: y(2), theta, d(2), a(2, 2)
        integer :: it
        call eq%evaluate(1.0_dp, 0.0_dp, 0.0_dp, right)
        call eq%evaluate(1.0_dp, twopi/4, 0.0_dp, top)
        y = (point - axis)/[norm2(right%x(1:2)) - axis(1), top%x(3) - axis(2)]
        if (norm2(y) > 1) y = y/norm2(y)
        do it = 1, 40
            label = max(1.0e-6_dp, norm2(y)); theta = atan2(y(2), y(1))
            call eq%evaluate(min(label, 1.0_dp), theta, 0.0_dp, p)
            d = point - [norm2(p%x(1:2)), p%x(3)]
            if (norm2(d) < 1.0e-11_dp) exit
            a(:, 1) = cos(theta)*p%xu([1, 3], 1) - sin(theta)*p%xu([1, 3], 2)/label
            a(:, 2) = sin(theta)*p%xu([1, 3], 1) + cos(theta)*p%xu([1, 3], 2)/label
            y = y + [a(2, 2)*d(1) - a(1, 2)*d(2), a(1, 1)*d(2) - a(2, 1)*d(1)] &
                /(a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1))
            if (norm2(y) > 1) y = y/norm2(y)
        end do
        ! Edges of the mesh are curves of the element order and cut the last surface.
        if (norm2(d) > 1.0e-3_dp*norm2(right%x(1:2))) call fail('a node lies outside the surfaces')
        label = min(label, 1.0_dp)
        if (present(chart)) chart = p
    end function

    pure real(dp) function table(f, rho)
        ! Cubic interpolation
        real(dp), intent(in) :: f(0:), rho
        integer :: j
        real(dp) :: s
        j = min(max(int(rho*fine) - 1, 0), fine - 3); s = rho*fine - j
        table = -f(j)*(s - 1)*(s - 2)*(s - 3)/6 + f(j + 1)*s*(s - 2)*(s - 3)/2 &
            - f(j + 2)*s*(s - 1)*(s - 3)/2 + f(j + 3)*s*(s - 1)*(s - 2)/6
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

    subroutine surface(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        type(flux_point_t) :: p
        call eq%evaluate(max(u, 1.0e-6_dp), theta, 0.0_dp, p)
        x = [norm2(p%x(1:2)), p%x(3)]
    end subroutine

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
