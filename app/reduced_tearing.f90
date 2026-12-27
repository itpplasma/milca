!> Tearing mode of a tokamak or stellarator from its linear phase to saturation, in reduced MHD on
!! the mesh for islands (docs/reduced-mhd-nn2.md, "Evolution"), with pressure and bootstrap current.
!! Usage: reduced_tearing INPUT, with INPUT a namelist &evolution in SI units
!! (doc/user/mhd/nonlinear.md, examples/stability/tearing_evolution.nml).
!! The solver works in m, T and the time sqrt(mu0 rho) m/T.
program reduced_tearing
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_locate
    use milca_nonnested_mapped, only: nn_map_t
    use milca_reduced_state, only: rm_nested_state
    use milca_nested_disc, only: nested_disc_rings
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_tabulate, nc_trig, &
        point_frame, reduced_system
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_field_t, bootstrap_field_build
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual, rm_jacobian, rm_pencil, rm_motion_t, rm_fixed
    use milca_reduced_mhd_evolution, only: rm_evolution_t, rm_evolution_init, rm_evolve
    use milca_shift_invert, only: shift_invert_spectrum
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes, meridian_point_basis, meridian_qgrad
    use fortsparse, only: csc_t, sparse_solver_t, sparse_factor, sparse_solve, fortsparse_status_t, &
        status_ok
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
    ! Coefficients in s of the rotation dPhi/dpsi [rad/s], Phi the electric potential and psi the toroidal
    ! flux over 2 pi. error_field: normal field [T] on the wall of poloidal mode number q at n = 1 at the end
    ! of the run, which grows in time from 0.
    real(dp) :: rotation(10) = 0, error_field = 0
    character(1024) :: field_file = '' ! magnetic field at the last output
    namelist /evolution/ equilibrium, mass_density, resistivity, viscosity, growth, duration, &
        amplitude, tolerance, q, rings, degree, modes, outputs, &
        chi_parallel, chi_perp, density, electron_temperature, ion_temperature, effective_charge, &
        eigenvalues, near, rotation, error_field, field_file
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
    real(dp) :: radius_at_q
    real(dp) :: residuals(2), flux, pressure, dt, unit, field_to_flux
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
    radius_at_q = resonance()
    call rm_nested_state(eq, eq%b0, nested_disc_rings(rings, radius_at_q), degree, modes, field, problem, map, x, &
        st, reason)
    if (st /= 0) call fail(trim(reason))
    lay = rm_layout(field)
    flux = poloidal_flux()/field%f_vac
    ! From the amplitude of a normal field m psi/a at the edge to that of u
    field_to_flux = radius()*field%centre(1)/(q*field%f_vac)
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
    call rm_jacobian(field, problem, x, ampere, st)
    if (st /= 0) call fail('assembly')
    motion%vorticity = .true.; motion%viscosity = viscosity*unit
    motion%shift = growth*unit
    lay = rm_layout(field, motion)
    x = [x, [(0.0_dp, i=size(x) + 1, lay%n)]]
    if (any(abs(rotation) > 0)) call rotate()
    ! The residual is the loop voltage, the heating and the torque that hold the equilibrium.
    call rm_residual(field, problem, x, load, st, motion=motion)
    if (st /= 0) call fail('assembly')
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
    if (abs(error_field) > 0) then
        allocate (flow%wall_rate(lay%n), source=0.0_dp)
        call helical_flux(error_field*field_to_flux*unit/duration, 1.0_dp, .true., flow%wall_rate)
        flow%least = norm2(flow%wall_rate)*duration/unit
    end if
    print '(a)', '# time [s], energy of the poloidal field [J] for n = 0, 1, ..., phase of n = 1, steps,', &
        '# at the resonance: flux m psi/a [T], its phase, rotation [rad/s]'
    dt = duration/unit/(10*outputs); steps = 0
    call energies(0.0_dp)
    do i = 1, outputs
        call rm_evolve(flow, x, duration/unit/outputs, dt, tolerance, report, steps, st)
        if (st /= 0) call fail(trim(report%message))
        call energies(i*duration/outputs)
        if (field_file /= '') call write_field(i*duration/outputs)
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
        real(dp) :: k, peak
        peak = radius_at_q
        k = log(q/(q + 2))/(2*log(peak))
        call helical_flux(amplitude*flux/(peak**(k*q)*(1 - peak**(2*k))), k, .false., x)
    end subroutine

    subroutine helical_flux(size_of, k, wall, y)
        ! Adds to u in y the part n = 1 size_of rho^(k m) (1 - rho^(2 k)) cos(m theta - phi), m = q,
        ! on the wall size_of cos(m theta - phi)
        real(dp), intent(in) :: size_of, k
        logical, intent(in) :: wall
        real(dp), intent(inout) :: y(:)
        real(dp) :: angle, rho
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            if (field%fs%sp(0)%bnd(i) .neqv. wall) cycle
            rho = norm2(nodes(:, i) - field%centre)/radius()
            angle = q*atan2(nodes(2, i) - field%centre(2), nodes(1, i) - field%centre(1))
            if (.not. wall) rho = rho**(k*q)*(1 - rho**(2*k))
            y(lay%iu + lay%n0 + i) = y(lay%iu + lay%n0 + i) + size_of*rho*cos(angle)
            y(lay%iu + 2*lay%n0 + i) = y(lay%iu + 2*lay%n0 + i) + sense()*size_of*rho*sin(angle)
        end do
    end subroutine

    real(dp) function sense()
        ! The field lines turn by theta = sense iota phi in the plane (R, Z).
        sense = sign(1.0_dp, -centre%iota*dot_product(centre%xu(:, 1), cross(centre%xu(:, 2), centre%xu(:, 3))))
    end function

    real(dp) function radius()
        ! Of the reference disc
        call meridian_lagrange_nodes(field%fs, nodes)
        radius = maxval(norm2(nodes - spread(field%centre, 2, lay%n0), 1))
    end function

    subroutine rotate()
        ! Potential Phi = -int_rho^1 rotation dpsi of the flow, psi the toroidal flux over 2 pi, and its
        ! vorticity
        type(flux_point_t) :: p
        type(csc_t) :: jac, definition
        type(sparse_solver_t) :: solver
        type(fortsparse_status_t) :: info
        integer, parameter :: n = 2000
        real(dp) :: phi(0:n), rho
        real(dp), allocatable :: r(:), w(:)
        logical, allocatable :: known(:)
        integer :: j
        ! The wall holds Phi = W = 0, and a flow along it would be braked by the error field in a thin layer.
        if (abs(sum(rotation)) + abs(dot_product(rotation, [(real(j - 1, dp), j=1, size(rotation))])) &
            > 1.0e-6_dp*maxval(abs(rotation))) &
            call fail('rotation and its derivative in s have to vanish at the edge')
        phi(n) = 0
        do j = n, 1, -1
            rho = (j - 0.5_dp)/n
            call eq%evaluate(rho, 0.0_dp, 0.0_dp, p)
            phi(j - 1) = phi(j) - series(rotation, rho**2)*unit*p%psi1*eq%b0/n
        end do
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            rho = min(norm2(nodes(:, i) - field%centre)/radius(), 1.0_dp)*n
            j = min(int(rho), n - 1)
            x(lay%iphi + i) = phi(j) + (rho - j)*(phi(j + 1) - phi(j))
        end do
        ! The rows of W are linear in it.
        call rm_residual(field, problem, x, r, st, motion=motion)
        if (st == 0) call rm_jacobian(field, problem, x, jac, st, motion)
        if (st /= 0) call fail('assembly')
        known = rm_fixed(field, motion)
        known(:lay%iw) = .true.
        call reduced_system(jac, known, [(i, i=1, lay%n)], definition, st)
        if (st /= 0) call fail('assembly')
        r = merge(0.0_dp, -r, known)
        allocate (w(lay%n))
        call sparse_factor(solver, definition, info)
        if (status_ok(info)) call sparse_solve(solver, r, w, info)
        if (.not. status_ok(info)) call fail('vorticity of the rotation')
        x = x + w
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
        real(dp) :: miss, before
        integer :: j
        before = 0
        do j = 1, n
            call eq%evaluate(j/real(n, dp), 0.0_dp, 0.0_dp, p)
            miss = abs(p%iota)*q - 1
            resonance = (j - miss/(miss - before))/n
            if (j > 1 .and. miss*before <= 0) return
            before = miss
        end do
        call fail('the safety factor does not reach q')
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
            x(lay%iu + lay%n0 + i_max)), real(steps, dp), at_resonance()
    end subroutine

    subroutine write_field(time)
        ! B = B_v + grad u x B_v = sum over n of c_n cos(n phi) + s_n sin(n phi) at the points of the
        ! elements, in a torus whose section does not depend on phi
        real(dp), intent(in) :: time
        real(dp) :: value(field%fs%nl0), grad(2, field%fs%nl0), pb(3, 3), pg(3, 3), position(2), first(2), &
            weight, volume, phi, at(2), trig(2*modes + 1), slope(2*modes + 1), vacuum(3), u(3), &
            b(3, 2, 0:modes)
        real(dp), dimension(2*modes + 1) :: u_r, u_z, u_value
        integer :: t, point, j, k, block, angles
        angles = 4*modes + 1
        open (newunit=io, file=trim(field_file), status='replace', action='write', iostat=st)
        if (st /= 0) call fail('cannot write '//trim(field_file))
        write (io, '(a, es16.8, a, *(i4))') '# time', time, ', n =', [(k, k=0, modes)]
        write (io, '(a)') '# R, Z, weight of the point in a section, then for each n B_R, B_phi, B_Z of c_n and of s_n'
        do t = 1, field%fs%mm%topology%n_triangles
            do point = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, point, at, weight, value, grad, st)
                if (st /= 0) call fail('field at a point')
                associate (dof => field%fs%sp(0)%dof(:, t))
                    do block = 0, 2*modes
                        associate (part => x(lay%iu + block*lay%n0 + dof))
                            u_value(block + 1) = dot_product(value, part)
                            u_r(block + 1) = dot_product(grad(1, :), part)
                            u_z(block + 1) = dot_product(grad(2, :), part)
                        end associate
                    end do
                end associate
                b = 0
                do j = 1, angles
                    phi = twopi*(j - 1)/angles
                    call point_frame(field, problem, t, value, grad, at, phi, pb, pg, volume, position, st)
                    if (st /= 0) call fail('field at a point')
                    if (j == 1) first = position
                    if (norm2(position - first) > 1.0e-6_dp*radius()) &
                        call fail('field_file needs a section that does not depend on phi')
                    vacuum = [0.0_dp, field%f_vac/position(1), 0.0_dp]
                    if (allocated(problem%background)) vacuum = vacuum + problem%background(:, j, point, t)
                    call nc_trig(modes, phi, trig, slope)
                    u = matmul(pg, [dot_product(trig, u_r), dot_product(slope, u_value)/at(1), dot_product(trig, u_z)])
                    u = vacuum + cross(u, vacuum)
                    do k = 0, modes
                        b(:, 1, k) = b(:, 1, k) + u*cos(k*phi)*merge(1, 2, k == 0)/angles
                        b(:, 2, k) = b(:, 2, k) + u*sin(k*phi)*merge(1, 2, k == 0)/angles
                    end do
                end do
                write (io, '(*(es17.9))') position, weight*volume, b
            end do
        end do
        close (io)
    end subroutine

    function at_resonance() result(values)
        ! Amplitude and phase of the part cos(m theta - phi) of the flux as the normal field m psi/a [T]
        ! of a wall there, and the rotation dPhi/dpsi [rad/s]
        real(dp) :: values(3)
        integer, parameter :: points = 64
        type(flux_point_t) :: p
        complex(dp) :: part
        real(dp) :: angle, xy(2), xi, eta, slope, direction(2)
        real(dp), allocatable :: value(:, :), gradient(:, :)
        integer :: j, t
        allocate (value(3, field%fs%nl0), gradient(2, field%fs%nl0))
        part = 0; slope = 0
        do j = 1, points
            angle = twopi*(j - 0.5_dp)/points
            direction = [cos(angle), sin(angle)]
            call nn_locate(field, field%centre + radius_at_q*radius()*direction, t, xi, eta, st)
            if (st == 0) call meridian_point_basis(field%fs, field%pb, 0, t, xi, eta, xy, value, st, grad=gradient)
            if (st /= 0) call fail('point on the resonance')
            associate (dof => field%fs%sp(0)%dof(:, t))
                part = part + exp(cmplx(0, -q*angle, dp))/points*cmplx( &
                    dot_product(value(1, :), x(lay%iu + lay%n0 + dof)), &
                    sense()*dot_product(value(1, :), x(lay%iu + 2*lay%n0 + dof)), dp)
                slope = slope + dot_product(matmul(direction, gradient), x(lay%iphi + dof))/points
            end associate
        end do
        call eq%evaluate(radius_at_q, 0.0_dp, 0.0_dp, p)
        values = [abs(part)/field_to_flux, atan2(aimag(part), real(part)), slope*radius()/(p%psi1*eq%b0*unit)]
    end function

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end program reduced_tearing
