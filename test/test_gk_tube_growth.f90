!> Growth rate and frequency of the ion modes of the Cyclone case in the nonlinear flux tube without
!! its bracket, against the roots of the integral equation on the line (milca_gk_line), which follows
!! the orbits in energy and pitch and has no time step, no Hermite or Laguerre functions and no
!! condition at the end of a chain. Both with Boltzmann electrons.
!! At k_y = 0.3 also the quasilinear weight of the heat flux, and the derivatives of frequency and weight in both
!! gradients, for the tube from milca_gk_tube_modes, for the line from its own adjoint equations.
!! usage: test_gk_tube_growth CBC32_EIK [NV NMU LINKS T_END]
program test_gk_tube_growth
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_line, only: gk_line_t, gk_species_t, gk_line_setup, gk_line_root
    use milca_gk_line_gradient, only: gk_gradient_t, gk_line_root_gradient, gk_line_flux_gradient, LINE_F => GK_FPRIM, LINE_T => GK_TPRIM
    use milca_gk_tube_gradient, only: GK_FPRIM, GK_TPRIM
    use milca_gk_tube_modes, only: gk_nl_mode_t, gk_nl_mode, gk_nl_mode_gradient
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_fields, &
        gk_nl_step
    implicit none
    real(dp), parameter :: ky(4) = [0.2_dp, 0.3_dp, 0.4_dp, 0.5_dp]
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    complex(dp) :: w, coarse, fine
    real(dp) :: t_end = 60, band, change
    integer :: n, st, nv = 32, nmu = 24, links = 3
    complex(dp) :: on_line(2), in_tube(2)
    real(dp) :: weight_line(3), weight_tube(3)
    logical :: bad = .false.
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, 33, 32, g)
    if (command_argument_count() > 1) then
        call get_command_argument(2, path); read (path, *) nv
        call get_command_argument(3, path); read (path, *) nmu
        call get_command_argument(4, path); read (path, *) links
        call get_command_argument(5, path); read (path, *) t_end
    end if
    coarse = (0.1_dp, 0.1_dp); fine = coarse
    do n = 1, size(ky)
        coarse = root(ky(n), 32, 24, 12, 16, coarse)
        fine = root(ky(n), 96, 48, 24, 24, coarse)
        w = chain(ky(n), n == 2)
        if (n == 2) call compare_derivatives()
        band = abs(fine - coarse)/abs(fine)
        change = abs(w - fine)/abs(fine)
        print '(a, f4.1, 2(a, 2f9.5), 3(a, f8.5))', 'k_y', ky(n), '  line', fine, '  tube', w, &
            '  omega', real(w - fine)/abs(fine), '  gamma', aimag(w - fine)/abs(fine), '  band of the line', band
        if (change > 0.01_dp) bad = .true.
    end do
    if (bad) error stop 'FAIL: tube and line differ by more than 1 % of the frequency or 3 % of its derivatives'
    print '(a)', 'All tests passed!'
contains
    complex(dp) function root(k, points, trapped, passing, energies, start) result(w)
        real(dp), intent(in) :: k
        integer, intent(in) :: points, trapped, passing, energies
        complex(dp), intent(in) :: start
        type(gk_line_t) :: t
        type(gk_species_t) :: s(2)
        type(gk_gradient_t) :: slopes
        real(dp), allocatable :: f(:, :)
        complex(dp), allocatable :: phi(:)
        real(dp) :: unit
        integer :: nl
        nl = links*points + 1
        allocate (f(8, nl), phi(nl))
        ! both ends included, in the units of the file (test_gk_miller)
        call gk_miller_line(gk_miller_t(r=0.5_dp, major=2.77778_dp, q=1.4_dp, shear=0.8_dp), &
            links*real(nl, dp)/(nl - 1), nl, t%dl, f, unit)
        t%bmag = f(1, :)*unit; t%wave2 = f(3, :)/f(1, :)**2; t%curvature = f(5, :); t%gradb = f(6, :)
        call gk_line_setup(t, trapped, passing, energies)
        s%fprim = 0.8_dp; s%tprim = 2.49_dp
        s(2)%charge = -1; s(2)%boltzmann = .true.
        w = start; phi = 0
        call gk_line_root(t, s, k, 1e-8_dp, w, phi, st)
        if (st /= 0) error stop 'root'
        call gk_line_root_gradient(t, s, k, w, phi, slopes, st)
        if (st /= 0) error stop 'root gradient'
        on_line = [slopes%species(LINE_F, 1), slopes%species(LINE_T, 1)]
        call gk_line_flux_gradient(t, s, k, w, phi, reshape([0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], [2, 2]), weight_line(1), slopes, st)
        if (st /= 0) error stop 'flux gradient'
        weight_line(2:) = real([slopes%species(LINE_F, 1), slopes%species(LINE_T, 1)], dp)
    end function root

    !> i d ln(phi)/dt at the middle of the chain through k_x = 0, over the last third of the run.
    complex(dp) function chain(k, derivative) result(w)
        real(dp), intent(in) :: k
        logical, intent(in) :: derivative
        type(gk_nl_t) :: s
        type(gk_nl_mode_t) :: mode
        complex(dp) :: a, b, sum_log
        real(dp) :: dt
        integer :: i, j, n, steps, first
        s%ny = 4; s%nv = nv; s%nmu = nmu; s%y0 = 1/k; s%nx = 3*5*(links/2) + 1
        s%fprim = 0.8_dp; s%tprim = 2.49_dp; s%nonlinear = .false.
        s%par_fourier = .true.
        call gk_nl_init(s, g, st)
        if (st /= 0) error stop 'init'
        if (maxval(s%ch_n(:s%nchain)) /= links) error stop 'links'
        ! the chain through k_x = 0 alone
        i = 1
        do while (s%left(i, 2) /= 0)
            i = s%left(i, 2)
        end do
        do while (i /= 0)
            do j = 1, s%nz
                s%q(:, :, j, i, 2) = s%sf(:, :, j)*exp(-((s%kx(i)/k)**2*0.1_dp))
            end do
            i = s%right(i, 2)
        end do
        dt = 2/s%rate_lin; steps = ceiling(t_end/dt); first = 2*steps/3
        sum_log = 0; a = 0
        do n = 1, steps
            call gk_nl_step(s, dt)
            if (n < first) cycle
            call gk_nl_fields(s, s%q)
            b = s%phi(s%nz/2 + 1, 1, 2)
            if (n > first) sum_log = sum_log + log(b/a)
            a = b
        end do
        w = (0, 1)*sum_log/((steps - first)*dt)
        if (.not. derivative) return
        call gk_nl_mode(s, dt, steps/4, mode)
        call gk_nl_mode_gradient(s, dt, steps, mode)
        print '(a, 3es9.1)', '   residuals of the mode, of its left vector and of the adjoint of the weight', mode%residual
        in_tube = mode%domega([GK_FPRIM, GK_TPRIM])
        weight_tube = [mode%weight, mode%dweight([GK_FPRIM, GK_TPRIM])]
    end function chain

    subroutine compare_derivatives()
        print '(a, 2(2f9.5, 2x))', '   d omega, d gamma by the density and by the temperature gradient, line', on_line
        print '(a, 2(2f9.5, 2x))', '                                                                    tube', in_tube
        ! 0.03: the tube changes by 3.3 % from 32 x 16 to 32 x 24 velocities, since the derivative contains both
        ! eigenvectors. Its exactness for given velocities is the matter of test_gk_tube_gradient
        if (maxval(abs(in_tube - on_line))/maxval(abs(on_line)) > 0.03_dp) bad = .true.
        print '(a, 3f9.5)', '   weight of the heat flux and its derivatives in both gradients, line', weight_line
        print '(a, 3f9.5)', '                                                                  tube', weight_tube
        if (any(abs(weight_tube - weight_line) > [0.01_dp, 0.03_dp, 0.03_dp]* &
            [weight_line(1), maxval(abs(weight_line(2:)))*[1, 1]])) bad = .true.
    end subroutine compare_derivatives
end program test_gk_tube_growth
