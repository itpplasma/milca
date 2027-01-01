!> Modes of a circular torus in visco-resistive full MHD (docs/vrmhd-torus.md, "Program").
!! Usage: toroidal_evolution INPUT, with INPUT a namelist &torus (doc/user/mhd/nonlinear.md,
!! examples/stability/toroidal_tearing.nml). Units: minor radius, toroidal field at the major radius,
!! mu0 and mass density are 1, so times count in Alfven times.
program toroidal_evolution
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
    use milca_vrmhd_cylinder
    use milca_vrmhd_torus
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    use milca_vrmhd_stationary, only: vrmhd_stationary_t, vrmhd_stationary_build
    use milca_vrmhd_drive, only: vrmhd_drive_build, VRMHD_LOOP_VOLTAGE_SOURCE
    use milca_vrmhd_steady, only: vrmhd_steady_solve, vrmhd_steady_options_t, vrmhd_steady_report_t
    use milca_vrmhd_fourier, only: vrmhd_fourier_t, vrmhd_fourier_build, vrmhd_fourier_spectrum, vrmhd_fourier_angles, &
        vrmhd_fourier_data, vrmhd_fourier_wavenumber
    use milca_vrmhd_fourier_nonlinear, only: VRMHD_NEGATIVE
    use milca_vrmhd_fourier_evolve, only: vrmhd_fourier_evolve_t, vrmhd_fourier_evolve_build, &
        vrmhd_fourier_evolve_expand, vrmhd_fourier_energies, vrmhd_fourier_evolve_amplitudes
    use fortnum_ode_bdf, only: bdf_options_t, bdf_state_t, bdf_report_t, bdf_init, bdf_integrate_to
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_gs_profile_law, only: gs_profile_law_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_vmec_state, only: vmec_state_jet
    use milca_grad_shafranov, only: gs_state_t
    use fortfem_meridian_curved_mesh, only: meridian_mesh_t
    implicit none
    interface
        integer(c_int) function rename_file(from, to) bind(c, name='rename')
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: from(*), to(*)
        end function rename_file
    end interface
    type(vrmhd_cylinder_case_t) :: c
    ! The first harmonic of the resonance m/n sets the clustering of the rings.
    integer :: m = 2, n = 1
    real(dp) :: r0 = 10, q0 = 1.5_dp, q_width = 0, q_power = 1, beta_poloidal = 1, edge_temperature = 0.05_dp
    real(dp) :: heat_centre = 0.3_dp, heat_width = 0.1_dp, lundquist = 1.0e6_dp, prandtl = 10
    real(dp) :: chi_perpendicular = 2.4e-5_dp, chi_ratio = 1.0e6_dp, density_diffusion = 1.0e-6_dp
    logical :: isothermal = .false.
    integer :: rings = 16, degree = 2, i
    real(dp) :: packing = 3, equilibrium_edge = 0.1_dp
    real(dp) :: growth = 1.0e-3_dp
    ! The evolution keeps the toroidal mode numbers 0, n, ..., harmonics n. seed: largest velocity of
    ! the mode at the start
    integer :: harmonics = 2
    real(dp) :: seed = 1.0e-6_dp, duration = 0, output_step = 10, tolerance = 1.0e-4_dp
    ! VMEC file of a circular torus, in place of r0, q0, q_width, q_power, beta_poloidal and the heated region
    character(1024) :: equilibrium = ''
    ! Text file of the last magnetic field printed, none if empty
    character(1024) :: field_file = ''
    namelist /torus/ m, n, r0, q0, q_width, q_power, beta_poloidal, edge_temperature, heat_centre, heat_width, &
        lundquist, prandtl, chi_perpendicular, chi_ratio, density_diffusion, isothermal, equilibrium, rings, degree, &
        packing, equilibrium_edge, growth, harmonics, seed, duration, output_step, tolerance, field_file
    integer, parameter :: linear_modes = 2
    type(vrmhd_cylinder_profile_t) :: prof
    type(meridian_mesh_t) :: mesh
    type(gs_profile_law_t) :: law
    type(gs_state_t) :: gs
    type(vrmhd_torus_axis_t) :: axis
    type(vrmhd_fourier_t), target :: op, coupled
    type(vrmhd_stationary_t) :: steady
    type(vrmhd_parameters_t) :: p
    real(dp), allocatable :: start(:), u(:), source(:, :, :), load(:), mode(:, :)
    complex(dp) :: rate
    logical, allocatable :: frozen(:)
    character(1024) :: arg, reason
    integer :: io, st
    if (command_argument_count() /= 1) call fail('usage: toroidal_evolution INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=torus, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist torus: '//trim(reason))
    close (io)
    if (m < 1 .or. n < 1) call fail('m and n have to be positive')
    if (rings < 2 .or. degree < 1) call fail('rings has to be at least 2 and degree at least 1')
    c = vrmhd_cylinder_case_t(r0=r0, q0=q0, q_width=q_width, q_power=q_power, mode=[m, n], beta_poloidal=beta_poloidal, &
        edge_temperature=edge_temperature, heat_centre=heat_centre, heat_width=heat_width, &
        lundquist=lundquist, prandtl=prandtl, chi_perpendicular=chi_perpendicular, chi_ratio=chi_ratio, &
        density_diffusion=density_diffusion)
    if (len_trim(equilibrium) > 0) call vmec_law()
    call discretize()
    call stationary()
    call spectrum(growth)
    if (duration > 0) call evolve()
contains
    subroutine vmec_law()
        ! p' and FF' of the file over the normalised poloidal flux. Units: minor radius, toroidal field at r0
        integer, parameter :: knots = 129
        type(vmec_flux_t) :: eq
        real(dp) :: right(10), left(10), top(10), z(10), height(10), lambda(10), minor, major, x, w
        real(dp), allocatable :: psi(:), slope(:), p_s(:), f(:), f_s(:), pp(:), ff(:)
        integer :: ns, j, k
        call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
        if (st /= 0) call fail(trim(reason))
        call vmec_state_jet(eq%state, 1.0_dp, 0.0_dp, 0.0_dp, right, z, lambda)
        call vmec_state_jet(eq%state, 1.0_dp, acos(-1.0_dp), 0.0_dp, left, z, lambda)
        call vmec_state_jet(eq%state, 1.0_dp, acos(-1.0_dp)/2, 0.0_dp, top, height, lambda)
        major = (right(1) + left(1))/2; minor = abs(right(1) - left(1))/2
        if (norm2([top(1) - major, abs(height(1)) - minor]) > 1.0e-3_dp*minor) &
            call fail('equilibrium: the section has to be a circle')
        ns = eq%state%ns
        allocate (psi(ns), slope(ns), p_s(ns), f(ns), f_s(ns), pp(knots), ff(knots))
        slope = abs(eq%iota(1, :)*eq%phis)*major/minor**2
        psi(1) = 0
        do j = 2, ns
            psi(j) = psi(j - 1) + (slope(j - 1) + slope(j))/2/(ns - 1)
        end do
        associate (p => eq%pres(1, :)*major**2, g => eq%poloidal_current*major/minor)
            p_s(2:ns - 1) = (p(3:) - p(:ns - 2))*(ns - 1)/2
            f(2:ns - 1) = (g(2:ns - 1) + g(3:))/2; f_s(2:ns - 1) = (g(3:) - g(2:ns - 1))*(ns - 1)
            law%p_edge = p(ns) + edge_temperature*p(1)
        end associate
        p_s([1, ns]) = 2*p_s([2, ns - 1]) - p_s([3, ns - 2])
        f([1, ns]) = 2*f([2, ns - 1]) - f([3, ns - 2]); f_s([1, ns]) = 2*f_s([2, ns - 1]) - f_s([3, ns - 2])
        j = 1
        do k = 1, knots
            x = psi(ns)*(k - 1)/(knots - 1)
            do while (j < ns - 1 .and. psi(j + 1) < x)
                j = j + 1
            end do
            w = (x - psi(j))/(psi(j + 1) - psi(j))
            pp(k) = (1 - w)*p_s(j)/slope(j) + w*p_s(j + 1)/slope(j + 1)
            ff(k) = (1 - w)*f(j)*f_s(j)/slope(j) + w*f(j + 1)*f_s(j + 1)/slope(j + 1)
        end do
        law%knots = [(real(k - 1, dp)/(knots - 1), k=1, knots)]
        allocate (law%pp(4, knots - 1), law%ff(4, knots - 1), source=0.0_dp)
        law%pp(1, :) = pp(:knots - 1); law%pp(2, :) = (pp(2:) - pp(:knots - 1))*(knots - 1)
        law%ff(1, :) = ff(:knots - 1); law%ff(2, :) = (ff(2:) - ff(:knots - 1))*(knots - 1)
        law%normalized = .true.; law%f_edge = major/minor; law%axis = -psi(ns)
        r0 = major/minor
        c%r0 = r0
        ! The cylinder only starts the Grad-Shafranov solve.
        c%q0 = 1/abs(eq%iota(1, 1)); c%q_power = 1
        c%q_width = 1/sqrt(max(abs(eq%iota(1, 1)/eq%iota(1, ns)) - 1, 0.01_dp))
    end subroutine

    subroutine discretize()
        real(dp), allocatable :: radii(:), harmonic(:), js(:, :, :)
        real(dp) :: voltage
        call vrmhd_cylinder_profiles(c, prof, st)
        if (st /= 0) call fail('profiles: r0, q0 and lundquist have to be positive')
        if (len_trim(equilibrium) == 0) call vrmhd_torus_law(c, prof, 129, law, st)
        if (st == 0) call vrmhd_torus_equilibrium(c, prof, equilibrium_edge, law, gs, axis, st)
        if (st /= 0) call fail('axisymmetric equilibrium')
        print '(a, f9.6, a, f9.6)', 'shift of the axis ', axis%shift, ', q on the axis ', axis%q
        if (packing > 0) then
            radii = vrmhd_cylinder_radii(rings, resonance(), packing, 0.3_dp)
        else
            radii = [(real(i, dp)/rings, i=1, rings)]
        end if
        call vrmhd_torus_rings(r0, axis%shift, radii, 8, 3.0_dp, mesh, st)
        if (st /= 0) call fail('mesh')
        call vrmhd_fourier_build(mesh, gs%symmetry, degree + 1, [n], 1.0_dp, op, st, scalar_degree=degree, &
            velocity_degree=degree + 1)
        if (st /= 0) call fail('section')
        associate (section => op%section)
            call vrmhd_stationary_build(section, steady, st)
            if (st /= 0) call fail('gauge')
            call vrmhd_torus_parameters(c, prof, law, axis, p, st)
            if (st /= 0) call fail('parameters')
            allocate (source(6, section%fs%nq, section%fs%mm%topology%n_triangles), load(section%ndof), &
                harmonic(section%fs%sp(1)%ndof), start(section%ndof), u(steady%ndof), frozen(section%ndof))
            call vrmhd_torus_sources(section, c, prof, gs, law, source, voltage, st)
            js = source(:3, :, :)
            if (st == 0) call vrmhd_drive_build(section, VRMHD_LOOP_VOLTAGE_SOURCE, 1.0_dp, voltage, js, &
                harmonic, source, load, st)
            if (st /= 0) call fail('sources')
            call vrmhd_torus_state(section, gs, law, start, st)
            if (st /= 0) call fail('start')
            frozen = .false.
            if (isothermal) then
                frozen(section%offset(5) + 1:section%offset(7)) = .true.
                section%fixed = section%fixed .or. frozen
            end if
            u = 0; u(:section%ndof) = start
            print '(a, i0, a, i0, a)', 'triangles ', mesh%topology%n_triangles, ', unknowns ', section%ndof, &
                ' in each harmonic'
        end associate
    end subroutine

    real(dp) function resonance() result(r)
        ! Mean radius of the surface q = m/n
        integer, parameter :: surfaces = 40
        real(dp) :: levels(surfaces), q(surfaces), radius(surfaces), flux(surfaces), pressure(surfaces)
        integer :: k
        levels = min([((real(k, dp)/surfaces)**2, k=1, surfaces)], 1 - 1.0e-6_dp)
        call vrmhd_torus_q(gs, law, axis, levels, q, radius, pressure, st)
        if (st /= 0) call fail('safety factor of the equilibrium')
        flux(1) = levels(1)*(axis%q + q(1))/2
        do k = 2, surfaces
            flux(k) = flux(k - 1) + (levels(k) - levels(k - 1))*(q(k) + q(k - 1))/2
        end do
        print '(a, f10.7, a)', '# fluxes/2 pi from the axis in units of ', abs(axis%flux), &
            ': poloidal, toroidal, q, mean radius, pressure'
        print '(4f12.8, es14.6)', (levels(k), flux(k), q(k), radius(k), pressure(k), k=1, surfaces)
        k = minloc(abs(q - real(m, dp)/n), 1)
        r = radius(k)
        print '(a, f8.5)', 'resonance near r = ', r
    end function

    subroutine stationary()
        ! Replaces u by the stationary axisymmetric state next to it.
        type(vrmhd_steady_options_t) :: options
        type(vrmhd_steady_report_t) :: report
        options%dtau = 10; options%growth = 4; options%rtol = 1.0e-12_dp
        call vrmhd_steady_solve(op%section, steady, p, start, source, load, u, options, report)
        if (report%status /= 0) call fail('no stationary axisymmetric state')
        associate (o => op%section%offset)
            print '(a, i0, a, es10.2, a, es10.2)', 'axisymmetric state: Newton steps ', report%iterations, &
                ', change of the flux ', maxval(abs(u(o(7) + 1:o(8)) - start(o(7) + 1:o(8)))), &
                ', velocity ', maxval(abs(u(o(2) + 1:o(5))))
        end associate
    end subroutine

    subroutine spectrum(sigma)
        real(dp), intent(in) :: sigma
        complex(dp) :: values(linear_modes)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(linear_modes)
        integer :: k
        allocate (vectors(op%ndof + 2*steady%ngauge, linear_modes))
        call vrmhd_fourier_spectrum(op, p, u(:op%section%ndof), source, frozen, sigma, values, vectors, residuals, st)
        if (st /= 0) call fail('eigenvalues did not converge')
        print '(a, i0, a, es10.2, a)', '# rates of n = ', n, ' next to', sigma, ': growth rate, frequency, residual'
        do k = 1, linear_modes
            print '(2es16.8, es10.2)', values(k), residuals(k)
        end do
        k = maxloc(real(values), 1)
        rate = values(k)
        mode = reshape([real(vectors(:op%ndof, k)), aimag(vectors(:op%ndof, k))], [op%ndof, 2])
    end subroutine

    subroutine evolve()
        ! From the axisymmetric state and the fastest mode found
        type(vrmhd_fourier_evolve_t) :: problem
        type(bdf_options_t) :: options
        type(bdf_state_t) :: state
        type(bdf_report_t) :: report
        type(fortnum_status_t) :: info
        real(dp), allocatable :: all(:), slope(:)
        real(dp), dimension(harmonics + 1) :: magnetic, kinetic
        real(dp) :: size_of
        integer :: steps, k, ns
        call vrmhd_fourier_build(mesh, gs%symmetry, degree + 1, [(k*n, k=0, harmonics)], 1.0_dp, &
            coupled, st, scalar_degree=degree, velocity_degree=degree + 1)
        if (st /= 0) call fail('harmonics')
        coupled%section%fixed = op%section%fixed
        ns = op%section%ndof
        allocate (all(coupled%ndof), slope(coupled%ndof), source=0.0_dp)
        associate (o => op%section%offset)
            size_of = max(maxval(abs(mode(o(2) + 1:o(5), 1))), maxval(abs(mode(ns + o(2) + 1:ns + o(5), 1))))
        end associate
        all(:ns) = u(:ns)
        all(ns + 1:3*ns) = seed/size_of*mode(:, 1)
        slope(ns + 1:3*ns) = seed/size_of*(real(rate)*mode(:, 1) - aimag(rate)*mode(:, 2))
        call vrmhd_fourier_evolve_build(problem, coupled, p, source, load, all, vrmhd_fourier_angles(coupled), st)
        if (st /= 0) call fail('evolution')
        options%initial_step = 1
        options%rtol = tolerance
        options%atol_each = tolerance*vrmhd_fourier_evolve_amplitudes(problem, [0*u(:ns), all(ns + 1:)])
        options%max_step = output_step
        ! A solve that needs more has a poor factor, which the next attempt replaces.
        options%max_krylov = options%restart
        call bdf_init(state, 0.0_dp, pack(all, problem%free), options, info, derivative=pack(slope, problem%free))
        if (info%code /= FORTNUM_OK) call fail('start of the time steps')
        print '(a)', '# time, steps, factorizations, Krylov steps, energies in B and v of each toroidal mode number'
        steps = 0
        do
            call vrmhd_fourier_evolve_expand(problem, state%y, all)
            call vrmhd_fourier_energies(coupled, p%mu0, all, magnetic, kinetic, st)
            print '(f12.2, 3i8, 20es16.8)', state%t, steps, problem%factorizations, report%krylov_iterations, &
                (magnetic(k), kinetic(k), k=1, harmonics + 1)
            if (field_file /= '') call write_field(coupled, all, state%t)
            if (state%t >= duration) exit
            call bdf_integrate_to(problem, state, min(state%t + output_step, duration), options, report, info)
            if (info%code /= FORTNUM_OK .and. report%callback_status == VRMHD_NEGATIVE) &
                call fail('time step: the density or a temperature falls below zero')
            if (info%code /= FORTNUM_OK) call fail('time step')
            steps = steps + report%accepted
        end do
    end subroutine

    subroutine write_field(op, u, t)
        ! B = sum over n of c_n cos(n phi) + s_n sin(n phi) at the points of the elements
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: u(:), t
        integer, parameter :: field(3) = [25, 26, 27] ! B in the data of a point
        real(dp), dimension(36, op%section%nlocal) :: basis, orbit
        real(dp) :: x(2), weight, values(36), b(3, 2, size(op%harmonic))
        integer :: triangle, q, k, c, io
        ! Renamed when complete, so that a reader never sees a part
        open (newunit=io, file=trim(field_file)//'.part', status='replace', action='write', iostat=st)
        if (st /= 0) call fail('cannot write '//trim(field_file))
        write (io, '(a, es16.8, a, *(i4))') '# time', t, ', n =', op%harmonic
        write (io, '(a)') '# R, Z, weight of the point in a section, then for each n B_R, B_phi, B_Z of c_n and of s_n'
        do triangle = 1, op%section%fs%mm%topology%n_triangles
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, triangle, q, x, weight, basis, orbit, st)
                if (st /= 0) call fail('field at a point')
                b = 0
                associate (map => op%section%map(:, triangle), size_of => op%section%ndof)
                    do k = 1, size(op%harmonic)
                        do c = 1, op%copies(k)
                            values = matmul(basis, u(op%offset(k) + (c - 1)*size_of + map))
                            if (op%copies(k) == 2) values = values + (3 - 2*c)*vrmhd_fourier_wavenumber(op, k) &
                                *matmul(orbit, u(op%offset(k) + (2 - c)*size_of + map))
                            b(:, c, k) = values(field)
                        end do
                    end do
                end associate
                write (io, '(*(es17.9))') x, weight, b
            end do
        end do
        close (io)
        if (rename_file(trim(field_file)//'.part'//c_null_char, trim(field_file)//c_null_char) /= 0) &
            call fail('cannot write '//trim(field_file))
    end subroutine

    subroutine fail(text)
        character(*), intent(in) :: text
        write (error_unit, '(a)') 'toroidal_evolution: '//text
        error stop 1
    end subroutine
end program toroidal_evolution
