!> Perturbative growth rate of a shear-Alfven eigenmode from the resonant
!! power of Maxwellian fast ions (docs/alfven.md, stage A2 at omega_A): the
!! mode of milca_alfven_global and either thin orbits on each surface
!! (milca_orbit_spectrum, Z e v_d.grad(phi)/(i omega), the resonant torque in
!! the frame rotating with omega/N, P = (omega/N) T) or finite-width orbits
!! (milca_fow_drive), and gamma = -P/(2 W).
!! Usage: tae_drive INPUT, with INPUT
!!   equilibrium .bc path
!!   mass density [kg/m^3] ntheta nphi
!!   elements order s_in s_out
!!   number of harmonics, then per harmonic: m n (file chart, e^{i(m theta - n phi)})
!!   target frequency [kHz]; its sign selects the propagation of the eigenvector,
!!     phi ~ e^{-i omega t} with omega of that sign
!!   A Z T[keV] n0[m^-3] c0 c1 c2 c3 Omega_tE[rad/s]
!!     (fast-ion density n0 c3 exp(-(c2/c1) tanh((sqrt(s) - c0)/c2)), flat T)
!!   number of surfaces, s_lo, s_hi (Gauss-Legendre), n_cheb
!!   mb_min mb_max u_max tol
!!   optionally a line "table PATH": the mode from a table of phi_m(s) of
!!     ideal_alfven_vmec (full ideal MHD) instead of milca_alfven_global, at
!!     its frequency with the sign of the target
!!   optionally: n_lambda n_u [local [flr [n_gyro [label]]]], for finite orbit
!!     width (milca_fow_drive), local = 1 dropping the energy dependence of the
!!     radial label of F, flr = 0 (none), 1 (J0 factor) or 2 (ring average on
!!     n_gyro points, default 16) for the finite Larmor radius, label = 0 (the
!!     crossing s0, default), 1 (the time average of s on the orbit) or 2 (F0 of
!!     the guiding-centre position, its relaxation term dropped) for F:
!!     surfaces are then the crossings s0 at the minimum of B, sqrt(1 - lambda0) on
!!     n_lambda Gauss-Legendre points, resonances bracketed on n_u speeds up to
!!     u_max v_th for the harmonics l = mb_min..mb_max (Omega_tE = 0)
!!   optionally a line "points n_points n_shifts" with the orbit-width line: the
!!     power from orbits through scattered points of phase space with s_lo < s < s_hi
!!     (fow_power_points) instead of surfaces, label 2, its standard error from
!!     n_shifts shifts, and the share of promptly lost ions
!!   optionally a line "mc n_particles [periods [steps [seed]]]": the power
!!     from markers pushed for that many wave periods (milca_alfven_mc, default
!!     10 periods, 20 steps per fastest phase) instead of a resonance sum, F0 of
!!     the guiding-centre position, no finite Larmor radius (Omega_tE = 0).
!!     Prints its standard error and the share of promptly lost ions as well
!! Prints f [kHz], omega [rad/s] and the mode energy W [J] of the potential
!! normalised as returned by the eigensolver, then per surface s and dP/ds [W]
!! of the co-passing, counter-passing and trapped orbits, and the total power
!! P [W] to the fast ions and gamma [1/s].
module tae_drive_adapters
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_alfven_global, only: alfven_global_t, alfven_global_eval
    use milca_fow_drive, only: fow_species_t
    use milca_alfven_mc, only: alfven_mc_mode_t
    implicit none
    !> The eigenmode of milca_alfven_global as the mode of milca_fow_drive and
    !> milca_alfven_mc.
    type, extends(alfven_mc_mode_t) :: global_mode_t
        type(alfven_global_t) :: sys
        complex(dp), allocatable :: x(:)
    contains
        procedure :: eval => global_eval
        procedure :: eval_deriv => global_eval_deriv
    end type
    !> Fast ions with the ITPA-EP density profile and a flat temperature.
    type, extends(fow_species_t) :: itpa_species_t
        real(dp) :: n0 = 0, c(0:3) = 0, temperature = 0
    contains
        procedure :: profile => itpa_profile
    end type
contains
    subroutine global_eval(self, s, f)
        class(global_mode_t), intent(in) :: self
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(:)
        complex(dp) :: f_s(size(f))
        call alfven_global_eval(self%sys, self%x, s, f, f_s)
    end subroutine global_eval

    subroutine global_eval_deriv(self, s, f, f_s)
        class(global_mode_t), intent(in) :: self
        real(dp), intent(in) :: s
        complex(dp), intent(out) :: f(:), f_s(:)
        call alfven_global_eval(self%sys, self%x, s, f, f_s)
    end subroutine global_eval_deriv

    subroutine itpa_profile(self, s, n, n_s, t, t_s)
        class(itpa_species_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: n, n_s, t, t_s
        real(dp) :: x0
        x0 = tanh((sqrt(s) - self%c(0))/self%c(2))
        n = self%n0*self%c(3)*exp(-self%c(2)/self%c(1)*x0)
        n_s = -n*(1 - x0*x0)/(2*self%c(1)*sqrt(s))
        t = self%temperature
        t_s = 0
    end subroutine itpa_profile
end module tae_drive_adapters

program tae_drive
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use tae_drive_adapters
    use milca_fow_drive, only: fow_power_surface, fow_power_points, FOW_OK, FOW_FLR_NONE, &
        FOW_LABEL_CROSSING
    use milca_alfven_mc, only: alfven_mc_options_t, alfven_mc_result_t, alfven_mc_power, &
        ALFVEN_MC_OK
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, BOOZER_OK
    use milca_alfven_continuum, only: ALFVEN_OK, mu0
    use milca_alfven_global
    use milca_orbit_spectrum
    use fortnum_quadrature, only: gauss_legendre_ab
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), e = 1.602176634e-19_dp, &
        amu = 1.66053906660e-27_dp
    type(boozer_file_t), target :: bf
    type(alfven_global_t) :: sys
    character(1024) :: path, bc_path
    real(dp) :: rho, s_in, s_out, f_target, a_mass, z, t_kev, n0, c(0:3), omega_te, s_lo, &
        s_hi, u_max, tol, omega, w_mode, p_total, x0, dn
    real(dp), allocatable :: omega2(:), residual(:), sg(:), wg(:), dpds(:, :)
    complex(dp), allocatable :: x(:, :), f(:), f_s(:)
    integer, allocatable :: m(:), n(:), mb(:)
    integer :: unit, ntheta, nphi, nel, order, nh, j, k, st, ns, n_cheb, mb_min, mb_max, &
        n_tor, nfail, n_lambda, n_u, ios, local, opt(6)
    character(1024) :: line, table
    logical :: fow, mc, points
    integer :: n_points(2)
    real(dp) :: mc_opt(4), p_points(3), p_error, confined
    type(alfven_mc_options_t) :: mc_run
    type(alfven_mc_result_t) :: mc_res
    type(global_mode_t), target :: gmode
    type(itpa_species_t) :: fast

    if (command_argument_count() /= 1) error stop 'usage: tae_drive INPUT'
    call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status='old', action='read')
    read (unit, '(a)') bc_path
    read (unit, *) rho, ntheta, nphi
    read (unit, *) nel, order, s_in, s_out
    read (unit, *) nh
    allocate (m(nh), n(nh))
    read (unit, *) (m(j), n(j), j=1, nh)
    read (unit, *) f_target
    read (unit, *) a_mass, z, t_kev, n0, c, omega_te
    read (unit, *) ns, s_lo, s_hi, n_cheb
    read (unit, *) mb_min, mb_max, u_max, tol
    fow = .false.
    mc = .false.
    points = .false.
    mc_opt = [0.0_dp, 10.0_dp, 20.0_dp, 1.0_dp]
    table = ''
    ! n_lambda n_u local flr n_gyro label; the slash keeps the defaults of absent ones.
    opt = [-1, -1, 0, FOW_FLR_NONE, 16, FOW_LABEL_CROSSING]
    do
        read (unit, '(a)', iostat=ios) line
        if (ios /= 0) exit
        if (line(1:6) == 'table ') then
            table = adjustl(line(7:))
            cycle
        end if
        if (line(1:3) == 'mc ') then
            line = trim(line(4:))//' /'
            read (line, *, iostat=ios) mc_opt
            mc = ios == 0 .and. mc_opt(1) > 0
            if (.not. mc) error stop 'mc needs the number of particles'
            cycle
        end if
        if (line(1:7) == 'points ') then
            read (line(8:), *, iostat=ios) n_points
            if (ios /= 0) error stop 'points needs the numbers of points and shifts'
            points = .true.
            cycle
        end if
        read (line, *, iostat=ios) opt(1:2)
        line = trim(line)//' /'
        if (ios == 0) read (line, *, iostat=ios) opt
        fow = ios == 0
    end do
    n_lambda = opt(1)
    n_u = opt(2)
    local = opt(3)
    close (unit)
    if (points .and. .not. fow) error stop 'points needs the line of the orbit width'
    if ((fow .or. mc) .and. omega_te /= 0) error stop 'finite orbit width needs Omega_tE = 0'

    call load_boozer_file(trim(adjustl(bc_path)), bf, st)
    if (st /= BOOZER_OK) error stop 'cannot read the equilibrium file'
    call alfven_global_assemble(bf, m, n, rho, s_in, s_out, nel, order, ntheta, nphi, sys, st)
    if (st /= ALFVEN_OK) error stop 'mode assembly failed'
    if (len_trim(table) > 0) then
        call read_table(omega)
    else
        call alfven_global_target(sys, (2*pi*1e3_dp*f_target)**2, 1, 1e-10_dp, omega2, x, &
            residual, st)
        if (st /= ALFVEN_OK .or. omega2(1) <= 0) error stop 'no shear-Alfven mode near the target'
        omega = sqrt(omega2(1))
    end if
    omega = sign(omega, f_target)
    w_mode = (2*pi)**2*alfven_global_norm(sys, x(:, 1))/(2*mu0)
    ! The mode e^{i(m theta - n_c phi)} in the right-handed chart of bf is the
    ! spectrum's e^{i(m theta + n_tor phi)}.
    n_tor = -nint(bf%chart)*n(1)
    print '(a, es24.16, a, es24.16, a, es24.16)', 'f_kHz ', omega/(2*pi*1e3_dp), &
        ' omega ', omega, ' W_J ', w_mode

    allocate (sg(ns), wg(ns))
    call gauss_legendre_ab(ns, s_lo, s_hi, sg, wg)
    mb = [(k, k=mb_min, mb_max)]
    allocate (dpds(3, ns))
    dpds = 0
    nfail = 0
    if (fow .or. mc) then
        gmode%sys = sys
        gmode%x = x(:, 1)
        gmode%m = m
        gmode%n_tor = n_tor
        gmode%omega = omega
        gmode%s_lo = s_in
        gmode%s_hi = s_out
        fast%mass = a_mass*amu
        fast%charge = z*e
        fast%n0 = n0
        fast%c = c
        fast%temperature = t_kev*1e3_dp*e
    end if
    if (mc) then
        call monte_carlo()
        stop
    else if (points) then
        call fow_power_points(bf, gmode, fast, [s_lo, s_hi], n_points(1), n_points(2), mb, n_u, &
            u_max, p_points, p_error, st, confined, flr=opt(4), n_gyro=opt(5))
        if (st /= FOW_OK) error stop 'sum over scattered orbits failed'
        p_total = sum(p_points)
        print '(a, es24.16, a, es24.16, a, es24.16, a, f9.5)', 'P_W ', p_total, ' gamma ', &
            -p_total/(2*w_mode), ' +- ', p_error/(2*w_mode), ' lost ', 1 - confined
        stop
    else if (fow) then
        !$omp parallel do schedule(dynamic, 1) private(j, st) reduction(+:nfail)
        do j = 1, ns
            call fow_power_surface(bf, gmode, fast, sg(j), n_lambda, mb, n_u, u_max, &
                dpds(:, j), st, local=local == 1, flr=opt(4), n_gyro=opt(5), &
                label=opt(6))
            if (st /= FOW_OK) nfail = nfail + 1
        end do
        !$omp end parallel do
        if (nfail > 0) error stop 'finite-orbit-width surface failed'
    else
        !$omp parallel do schedule(dynamic) private(j, f, f_s, st, x0, dn) reduction(+:nfail)
        do j = 1, ns
            block
                type(spectrum_surface_t), target :: surf
                type(spectrum_species_t) :: sp
                real(dp) :: torque(3, size(mb))
                allocate (f(nh), f_s(nh))
                call alfven_global_eval(sys, x(:, 1), sg(j), f, f_s)
                call spectrum_surface_mode(bf, m, n_tor, f, f_s, omega, sg(j), n_cheb, surf, st)
                if (st /= SPECTRUM_OK) then
                    nfail = nfail + 1
                else
                    x0 = tanh((sqrt(sg(j)) - c(0))/c(2))
                    dn = n0*c(3)*exp(-c(2)/c(1)*x0)
                    sp%mass = a_mass*amu
                    sp%charge = z*e
                    sp%density = dn
                    sp%density_s = -dn*(1 - x0*x0)/(2*c(1)*sqrt(sg(j)))
                    sp%temperature = t_kev*1e3_dp*e
                    sp%temperature_s = 0
                    ! Frame rotating with the mode: the plasma rotates at Omega_tE - omega/n.
                    sp%omega_e = omega_te - omega/n_tor
                    call spectrum_torque(surf, sp, mb, u_max, tol, torque, st)
                    if (st /= SPECTRUM_OK) then
                        nfail = nfail + 1
                    else
                        dpds(:, j) = omega/n_tor*sum(torque, 2)
                    end if
                end if
                deallocate (f, f_s)
            end block
        end do
        !$omp end parallel do
        if (nfail > 0) error stop 'surface or torque failed'
    end if
    do j = 1, ns
        print '(a, f12.8, 3es24.16)', 's ', sg(j), dpds(:, j)
    end do
    p_total = sum(wg*sum(dpds, 1))
    print '(a, es24.16, a, es24.16)', 'P_W ', p_total, ' gamma ', -p_total/(2*w_mode)
contains
    subroutine monte_carlo()
        mc_run%n_particles = nint(mc_opt(1))
        mc_run%t_end = mc_opt(2)*2*pi/abs(omega)
        mc_run%steps_per_cycle = nint(mc_opt(3))
        mc_run%seed = nint(mc_opt(4))
        mc_run%nonlinear = .false.
        mc_run%u_max = u_max
        mc_run%s_max = bf%d%s(size(bf%d%s))
        call alfven_mc_power(bf, gmode, fast, mc_run, mc_res, st)
        if (st /= ALFVEN_MC_OK) error stop 'Monte Carlo run failed'
        print '(a, es24.16, a, es24.16, a, es24.16, a, f9.5)', 'P_W ', mc_res%power, ' gamma ', &
            -mc_res%power/(2*w_mode), ' +- ', mc_res%power_se/(2*w_mode), ' lost ', &
            mc_res%lost_fraction
    end subroutine monte_carlo

    !> Frequency [rad/s] and the potential at the nodes of sys from a table of
    !> phi_m(s) (ideal_alfven_vmec), linear in s between its rows.
    subroutine read_table(om)
        real(dp), intent(out) :: om
        real(dp), allocatable :: rows(:, :)
        integer, allocatable :: mt(:)
        real(dp) :: f_tab, w
        integer :: tu, nt, nr, i, a, k, r, io
        open (newunit=tu, file=trim(table), status='old', action='read')
        read (tu, *) f_tab
        read (tu, *) nt
        allocate (mt(nt))
        read (tu, *) mt
        allocate (rows(1 + 2*nt, 0))
        do
            block
                real(dp) :: v(1 + 2*nt)
                read (tu, *, iostat=io) v
                if (io /= 0) exit
                rows = reshape([rows, v], [1 + 2*nt, size(rows, 2) + 1])
            end block
        end do
        close (tu)
        nr = size(rows, 2)
        om = 2*pi*1e3_dp*f_tab
        allocate (x(sys%ndof, 1))
        x = 0
        do a = 1, nh
            k = findloc(mt, m(a), 1)
            if (k == 0) error stop 'harmonic missing in the mode table'
            do i = 1, sys%nnode
                if (sys%free(i, a) == 0) cycle
                r = max(1, min(nr - 1, count(rows(1, :) <= sys%node_s(i))))
                w = (sys%node_s(i) - rows(1, r))/(rows(1, r + 1) - rows(1, r))
                x(sys%free(i, a), 1) = cmplx((1 - w)*rows(2*k, r) + w*rows(2*k, r + 1), &
                    (1 - w)*rows(2*k + 1, r) + w*rows(2*k + 1, r + 1), dp)
            end do
        end do
    end subroutine read_table
end program tae_drive
