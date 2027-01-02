program test_edge_impurity
    ! Trace-impurity transport (docs/edge-impurities.md). Named checks, one
    ! ctest each; reference values are the published ones with the cited
    ! location, recomputed values from the cited formula where the print is
    ! rounded, and analytic limits derived in the check.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_species, only: elementary_charge_si, electron_mass_si
    use milca_edge_background_leaves, only: sheath_floating
    use milca_edge_impurity_leaves
    use milca_edge_atomic_data
    use milca_edge_atomic_fits
    use milca_edge_atomic_readers, only: atomic_read_milca
    use milca_edge_impurity_background
    use milca_edge_impurity_surface
    use milca_edge_impurity_balance
    use milca_edge_impurity_mc
    use fortnum_rng, only: rng_t, rng_seed, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t
    implicit none
    real(dp), parameter :: qe = elementary_charge_si, pi = 4*atan(1.0_dp)
    ! masses (amu) as stated with the cases
    ! sound speed coefficient for D+ with T_e = T_i (Stangeby 2000, p. 315),
    ! m/s per eV^(1/2); masses of the problems of its chapter 6: C 12, D 2
    real(dp), parameter :: c_st_hat = 9788, m_c12 = 12, m_d2 = 2
    real(dp), parameter :: m_c = 12.011_dp, m_d = 2.014_dp, m_h = 1.008_dp, m_o = 15.999_dp, &
        m_fe = 55.845_dp, m_w = 183.84_dp, m_be = 9.012_dp
    character(32) :: name
    integer :: failures = 0

    if (command_argument_count() < 1) error stop 'usage: test_edge_impurity NAME'
    call get_command_argument(1, name)
    select case (trim(name))
    case ('coefficients'); call coefficients()
    case ('sputtering'); call sputtering()
    case ('parallel'); call parallel()
    case ('kinetic'); call kinetic()
    case ('retention'); call retention()
    case ('perp'); call perp()
    case ('return'); call limiter_return()
    case ('charge'); call charge()
    case ('wall'); call wall()
    case ('prompt'); call prompt()
    case ('leakage'); call leakage()
    case default; error stop 'unknown check'
    end select
    if (failures > 0) then
        print '(a,i0,a)', 'FAIL ', failures, ' comparisons'
        error stop 1
    end if
    print '(a)', 'PASS '//trim(name)

contains

    subroutine check(what, value, ref, tol)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, ref, tol
        logical :: ok
        ok = abs(value - ref) <= tol*abs(ref)
        print '(a,1x,a,es14.6,a,es14.6,a,es9.2,a)', merge('ok  ', 'FAIL', ok), what//': ', value, &
            ' ref ', ref, ' rel ', abs(value - ref)/max(abs(ref), tiny(1.0_dp)), ''
        if (.not. ok) failures = failures + 1
    end subroutine

    ! Within tol plus k standard errors.
    subroutine check_mc(what, value, se, ref, tol, k)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, se, ref, tol, k
        logical :: ok
        ok = abs(value - ref) <= tol*abs(ref) + k*se
        print '(a,1x,a,es14.6,a,es10.3,a,es14.6,a,es9.2)', merge('ok  ', 'FAIL', ok), what//': ', &
            value, ' +- ', se, ' ref ', ref, ' rel ', abs(value - ref)/max(abs(ref), tiny(1.0_dp))
        if (.not. ok) failures = failures + 1
    end subroutine

    ! launched + sputtered + roulette = deposited + leaked + in flight
    subroutine check_ledger(what, r)
        character(*), intent(in) :: what
        type(imp_result_t), intent(in) :: r
        real(dp) :: lhs, rhs
        lhs = r%launched + r%sputtered + r%roulette
        rhs = r%deposited + sum(r%leaked) + r%in_flight
        ! to rounding of sums over up to ~1e8 weighted events
        call check('ledger closure '//what, rhs, lhs, 1e-10_dp)
    end subroutine

    ! Uniform background for single-particle motion: a long line with
    ! reflecting ends, carbon in deuterium.
    subroutine uniform_line(bg, cfg, n, t, v_i, e_par, z)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        real(dp), intent(in) :: n, t, v_i, e_par, z
        bg%length = 1.0e6_dp
        bg%two_targets = .false.
        bg%density = n
        bg%ti%value = t
        bg%v0 = v_i
        bg%e0 = e_par
        cfg%z_nuclear = 6
        cfg%m_z = m_c; cfg%m_i = m_d
        cfg%low_end = END_REFLECT; cfg%high_end = END_REFLECT
        cfg%nbins = 1
        cfg%t_max = 1
        if (z < 0) error stop 'charge'
    end subroutine

    ! Mean motion under friction and a uniform field (Stangeby 2000,
    ! Problem 6.15, p. 344), thermalisation, and velocity diffusion.
    subroutine parallel()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: tau, tp, tt, mz, zeta0, v0, vi, ef, t, ds, vz, tz, tref, d, d_se, t1, t2, &
            dvar, dvar_se, x, law
        integer :: k
        real(dp), parameter :: fac(4) = [0.5_dp, 1.0_dp, 2.0_dp, 4.0_dp]

        ! C4+ in D+, n = 1e19, T = 50 eV; flow -1e4 m/s, field -300 V/m along s
        mz = m_c*amu_si
        vi = -1.0e4_dp; ef = -300.0_dp; v0 = 2.0e4_dp
        call impurity_collision_times(m_c, m_d, 50.0_dp, 50.0_dp, 1.0e19_dp, 4.0_dp, 15.0_dp, tau, tp, tt)
        call uniform_line(bg, cfg, 1.0e19_dp, 50.0_dp, vi, ef, 4.0_dp)
        zeta0 = bg%length/2
        src(1)%kind = SOURCE_ION; src(1)%charge = 4; src(1)%zeta = zeta0
        src(1)%energy = ENERGY_VELOCITY; src(1)%velocity = v0
        cfg%snapshot_times = fac*tau
        cfg%t_max = 5*tau
        do k = 1, 2
            cfg%diffusion = k == 2
            call imp_run(cfg, bg, src, merge(64, 20000, k == 1), r)
            if (r%status /= IMP_OK) error stop 'run failed'
            block
                integer :: j
                do j = 1, size(fac)
                    t = fac(j)*tau
                    ds = (4*qe*tau/mz)*ef*(t - tau*(1 - exp(-t/tau))) + vi*t + &
                        tau*(v0 - vi)*(1 - exp(-t/tau))
                    vz = (4*qe*tau/mz)*ef*(1 - exp(-t/tau)) + vi + (v0 - vi)*exp(-t/tau)
                    if (k == 1) then
                        call check('deterministic mean displacement', r%snapshot(j, 2) - zeta0, ds, 1e-6_dp)
                        call check('deterministic mean velocity', r%snapshot(j, 4), vz, 1e-6_dp)
                    else
                        call check_mc('ensemble mean displacement', r%snapshot(j, 2) - zeta0, &
                            r%snapshot_se(j, 2), ds, 0.0_dp, 3.0_dp)
                        call check_mc('ensemble mean velocity', r%snapshot(j, 4), r%snapshot_se(j, 4), &
                            vz, 0.0_dp, 3.0_dp)
                    end if
                end do
            end block
            call check_ledger('mean motion', r)
        end do

        ! Thermalisation: C3+ born at 5 eV in T_i = 100 eV, n = 1e19
        ! (Problem 6.13(c)). The velocity relaxation relaxes the parallel
        ! temperature as T_i - (T_i - T_z0) exp(-2 t/tau_s) (derived); the
        ! fluid law of Eq. 6.98 with tau_T is reported beside it.
        call impurity_collision_times(m_c, m_d, 100.0_dp, 100.0_dp, 1.0e19_dp, 3.0_dp, 15.0_dp, tau, tp, tt)
        call uniform_line(bg, cfg, 1.0e19_dp, 100.0_dp, 0.0_dp, 0.0_dp, 3.0_dp)
        src(1)%charge = 3; src(1)%zeta = bg%length/2
        src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = 5
        cfg%snapshot_times = [1.0_dp, 2.0_dp, 3.0_dp]*tt
        cfg%t_max = 4*tt
        call imp_run(cfg, bg, src, 100000, r)
        print '(a,es12.4,a,es12.4)', 'tau_s/2 = ', tau/2, ' s, tau_T = ', tt
        do k = 1, 3
            tz = mz*r%snapshot(k, 5)/qe
            law = 100 - 95*exp(-2*k*tt/tau)
            call check_mc('T_z(k tau_T), relaxation with tau_s/2', tz, mz*r%snapshot_se(k, 5)/qe, law, &
                0.0_dp, 3.0_dp)
            print '(a,i0,a,f8.3,a,f8.3)', 'report T_z(', k, ' tau_T) = ', tz, ' eV; Eq. 6.98: ', &
                100 - 95*exp(-real(k, dp))
        end do
        call check_ledger('thermalisation', r)

        ! Fluctuation-dissipation: C4+ in D+, T_i = 50 eV, n = 1e19. From
        ! 5 eV the parallel temperature reaches T_i; from a Maxwellian at T_i
        ! the variance grows as 2 D [t - tau (1 - exp(-t/tau))] (stationary
        ! velocity relaxation), D = kT_i tau_s/m_z = 6.3e3 m^2/s (derived).
        call impurity_collision_times(m_c, m_d, 50.0_dp, 50.0_dp, 1.0e19_dp, 4.0_dp, 15.0_dp, tau, tp, tt)
        call uniform_line(bg, cfg, 1.0e19_dp, 50.0_dp, 0.0_dp, 0.0_dp, 4.0_dp)
        src(1)%charge = 4; src(1)%zeta = bg%length/2
        src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = 5
        cfg%snapshot_times = [10*tau]
        cfg%t_max = 11*tau
        call imp_run(cfg, bg, src, 100000, r)
        call check_mc('T_z -> T_i', mz*r%snapshot(1, 5)/qe, mz*r%snapshot_se(1, 5)/qe, 50.0_dp, 0.01_dp, 3.0_dp)
        src(1)%temperature = 50
        t1 = 20*tau; t2 = 60*tau
        cfg%snapshot_times = [t1, t2]
        cfg%t_max = 61*tau
        call imp_run(cfg, bg, src, 200000, r)
        dvar = r%snapshot(2, 3) - r%snapshot(1, 3)
        dvar_se = r%snapshot_se(2, 3) + r%snapshot_se(1, 3)
        x = 2*((t2 - t1) - tau*(exp(-t1/tau) - exp(-t2/tau)))
        d = dvar/x; d_se = dvar_se/x
        call check_mc('D_par = kT_i tau_s/m_z', d, d_se, 6.3e3_dp, 0.02_dp, 3.0_dp)
        call check_ledger('diffusion', r)
        call profile_moments()
    end subroutine parallel

    ! Flux, mean velocity and parallel temperature profiles: C4+ from a
    ! point at s = 0.25 m on a 1 m line between absorbing targets, uniform
    ! stagnant D+ at 50 eV and 1e20 m^-3 (mean free path v_th tau_s =
    ! 0.03 m). In steady state the flux density is constant on either side
    ! of the source and equals the deposition on the target it runs to
    ! (continuity, derived); away from targets and source the temperature
    ! is T_i and the flux obeys Fick's law with D_par = kT_i tau_s/m_z.
    subroutine profile_moments()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: tau, tp, tt, d, dz, grad, grad_se, n1, n2, s1, s2, f, f_se
        integer :: i
        bg%length = 1; bg%two_targets = .true.; bg%density = 1e20_dp; bg%ti%value = 50
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%nbins = 20; cfg%t_max = 1
        src(1)%kind = SOURCE_ION; src(1)%charge = 4; src(1)%zeta = 0.25_dp
        src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = 50
        call imp_run(cfg, bg, src, 20000, r)
        if (r%status /= IMP_OK) error stop 'profile moments run'
        call check('all markers absorbed', r%deposited, r%launched, 1e-12_dp)
        do i = 1, 20
            if (i == 5 .or. i == 6) cycle
            if (i < 5) then
                call check_mc('flux below the source = -deposition at the low target', &
                    r%flux(i, 1, 4), r%flux_se(i, 1, 4), -r%deposition(1, WALL_LOW), 0.0_dp, 3.0_dp)
            else
                call check_mc('flux above the source = deposition at the high target', &
                    r%flux(i, 1, 4), r%flux_se(i, 1, 4), r%deposition(1, WALL_HIGH), 0.0_dp, 3.0_dp)
            end if
        end do
        call check('mean velocity = flux/density', r%velocity(10, 1, 4), &
            r%flux(10, 1, 4)/r%density(10, 1, 4), 1e-12_dp)
        do i = 9, 17
            call check_mc('T_z = T_i away from targets and source', r%temperature(i, 1, 4), &
                r%temperature_se(i, 1, 4), 50.0_dp, 0.01_dp, 3.0_dp)
        end do
        ! Fick: the flux against -D dn/ds from the mean densities of bins
        ! 9-11 and 15-17 (centres 6 bins apart)
        call impurity_collision_times(m_c, m_d, 50.0_dp, 50.0_dp, 1.0e20_dp, 4.0_dp, 15.0_dp, tau, tp, tt)
        d = qe*50*tau/(m_c*amu_si)
        dz = bg%length/cfg%nbins
        n1 = sum(r%density(9:11, 1, 4))/3; n2 = sum(r%density(15:17, 1, 4))/3
        s1 = norm2(r%density_se(9:11, 1, 4))/3; s2 = norm2(r%density_se(15:17, 1, 4))/3
        grad = (n2 - n1)/(6*dz); grad_se = sqrt(s1**2 + s2**2)/(6*dz)
        f = sum(r%flux(9:17, 1, 4))/9; f_se = norm2(r%flux_se(9:17, 1, 4))/9
        call check_mc('Fick: -D dn/ds = flux', -d*grad, sqrt((d*grad_se)**2 + f_se**2), f, 0.02_dp, 3.0_dp)
        call check_ledger('profile moments', r)
    end subroutine profile_moments

    ! Kinetic friction and thermal force (Homma and Hatayama 2012, Eqs. 5-6;
    ! Tables 1-4, pp. 3219-3224): W3+ in H+, n_b = 1e20, T_b = 50 eV,
    ! ln Lambda = 15, v_a = 8.84e3 m/s (Table 1) or |v~| = 1.8 in units of
    ! (kT_b/m_b)^(1/2) (Case 3, Table 2), grad T along v.
    subroutine kinetic()
        real(dp), parameter :: m_p = 1.007276467_dp
        character(4), parameter :: names(7) = ['ref ', '1-1 ', '1-2 ', '3-1 ', '3-2 ', '4-1 ', '4-2 ']
        real(dp), parameter :: grad(7) = [0.0_dp, 3.0_dp, 5.0_dp, 0.0_dp, 10.0_dp, 5.0_dp, 5.0_dp]
        real(dp), parameter :: dens(7) = [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.85_dp, 2.0_dp]*1e20_dp
        logical, parameter :: fast(7) = [.false., .false., .false., .true., .true., .false., .false.]
        ! Table 3 theoretical F_Z and Table 4 theoretical F_gradT (1e-17 N)
        real(dp), parameter :: f_ref(7) = [-3.83_dp, -2.70_dp, -1.95_dp, -22.5_dp, -24.2_dp, -1.38_dp, -5.78_dp]
        real(dp), parameter :: f_sim(7) = [-3.72_dp, -2.58_dp, -1.855_dp, -22.3_dp, -23.9_dp, -1.33_dp, -5.61_dp]
        real(dp), parameter :: ft_ref(7) = [0.0_dp, 1.125_dp, 1.875_dp, 0.0_dp, -1.7_dp, 1.875_dp, 1.875_dp]
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: vtb, va, x, f0c, ftc, f0, ft, mb, ma, h, mu, ae, bi, tau, tp, tt, mz
        integer :: k

        mb = m_p*amu_si; ma = m_w*amu_si
        vtb = sqrt(2*qe*50/mb)
        do k = 1, 7
            va = merge(1.8_dp*sqrt(qe*50/mb), 8.84e3_dp, fast(k))
            x = va/vtb
            call impurity_kinetic_force(x, dens(k), qe*50, mb, ma, 3*qe, qe, 15.0_dp, epsilon0_si, f0c, ftc)
            f0 = -f0c*x
            ft = ftc*(1 - 2*x**2)*qe*grad(k)
            call check('kinetic F_Z '//names(k), (f0 + ft)*1e17_dp, f_ref(k), 0.01_dp)
            if (grad(k) /= 0) call check('thermal force '//names(k), ft*1e17_dp, ft_ref(k), &
                merge(0.03_dp, 0.01_dp, k == 5))
        end do
        ! grad T perpendicular to v (Cases 2-1, 2-2: 1.14, 1.91), reported;
        ! the perpendicular gradient is outside the field-line model
        x = 8.84e3_dp/vtb
        call impurity_kinetic_force(x, 1e20_dp, qe*50, mb, ma, 3*qe, qe, 15.0_dp, epsilon0_si, f0c, ftc)
        print '(a,2f8.4)', 'report thermal force, grad T normal to v (3, 5 eV/m): ', &
            ftc*qe*3*1e17_dp, ftc*qe*5*1e17_dp

        ! The Monte Carlo realization: mean velocity change over one step of
        ! the scheme (0.2 tau_s), whose mean is F(v_a) h/m_a
        cfg%z_nuclear = 74; cfg%m_z = m_w; cfg%m_i = m_p
        cfg%force_model = FORCE_KINETIC
        cfg%low_end = END_REFLECT; cfg%high_end = END_REFLECT
        cfg%nbins = 1
        bg%length = 10; bg%two_targets = .false.
        bg%ti%kind = PROFILE_LINEAR; bg%ti%s0 = 0; bg%ti%s1 = 10
        ! the cases have no electrons: uniform T_e, no electron thermal force
        bg%te_equals_ti = .false.; bg%te%value = 50
        src(1)%kind = SOURCE_ION; src(1)%charge = 3; src(1)%zeta = 5
        src(1)%energy = ENERGY_VELOCITY
        do k = 1, 7
            bg%density = dens(k)
            bg%ti%gradient = grad(k)
            bg%ti%value = 50 - grad(k)*5
            va = merge(1.8_dp*sqrt(qe*50/mb), 8.84e3_dp, fast(k))
            src(1)%velocity = va
            call impurity_collision_times(m_w, m_p, 50.0_dp, 50.0_dp, dens(k), 3.0_dp, 15.0_dp, tau, tp, tt)
            h = 0.2_dp*tau
            cfg%dt_max = h; cfg%dt_factor = 1
            cfg%snapshot_times = [h]
            cfg%t_max = 2*h
            call imp_run(cfg, bg, src, 2000000, r)
            call check_mc('sampled mean force '//names(k), ma*(r%snapshot(1, 4) - va)/h*1e17_dp, &
                ma*r%snapshot_se(1, 4)/h*1e17_dp, f_ref(k), 0.01_dp, 3.0_dp)
            ! the binary-collision Monte Carlo of the publication (Table 3)
            print '(a,f8.3,a,f8.3)', 'report published simulated F_Z ', f_sim(k), &
                ', MILCA sampled minus published ', ma*(r%snapshot(1, 4) - va)/h*1e17_dp - f_sim(k)
        end do

        ! Relaxation of the kinetic model to the Maxwellian at T_i: C4+ in
        ! D+ at 50 eV from 5 eV (Euler-Maruyama, step 0.005 tau_s)
        mz = m_c*amu_si
        call impurity_collision_times(m_c, m_d, 50.0_dp, 50.0_dp, 1.0e19_dp, 4.0_dp, 15.0_dp, tau, tp, tt)
        call uniform_line(bg, cfg, 1.0e19_dp, 50.0_dp, 0.0_dp, 0.0_dp, 4.0_dp)
        cfg%force_model = FORCE_KINETIC
        cfg%dt_factor = 0.005_dp
        src(1)%charge = 4; src(1)%zeta = bg%length/2
        src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = 5
        cfg%snapshot_times = [20*tau, 40*tau]
        cfg%t_max = 41*tau
        call imp_run(cfg, bg, src, 60000, r)
        call check_mc('kinetic T_z -> T_i', mz*r%snapshot(1, 5)/qe, mz*r%snapshot_se(1, 5)/qe, 50.0_dp, &
            0.01_dp, 3.0_dp)
        print '(a,es12.4,a)', 'report kinetic D_par ~ ', (r%snapshot(2, 3) - r%snapshot(1, 3))/(40*tau), ' m^2/s'
        call check_ledger('kinetic relaxation', r)

        ! Slow-ion limit of the thermal force against the fluid coefficient
        call impurity_force_coefficients(3.0_dp, m_w, m_p, mu, ae, bi)
        call impurity_kinetic_force(1e-6_dp, 1e20_dp, qe*50, mb, ma, 3*qe, qe, 15.0_dp, epsilon0_si, f0c, ftc)
        print '(a,f9.4,a,f9.4)', 'report W3+ in H+: kinetic F_gradT/grad kT at v -> 0 = ', ftc, &
            ', fluid beta_i = ', bi
    end subroutine kinetic

    ! One target at zeta = 0, reflecting symmetry plane at 1.5 m; injection
    ! at s_inj = 0.205 m, end of the flow region s_v = 1.205 m (bin centres
    ! of 0.01 m bins). C4+ in D+, frozen charge.
    subroutine retention_line(bg, cfg, src)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        bg%length = 1.5_dp
        bg%two_targets = .false.
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%low_end = END_TARGET; cfg%high_end = END_REFLECT
        cfg%nbins = 150
        cfg%t_max = 10
        src(1)%kind = SOURCE_ION; src(1)%charge = 4; src(1)%zeta = 0.205_dp
        src(1)%energy = ENERGY_MAXWELL
    end subroutine

    ! Shallow-injection background of Stangeby (2000), Eqs. 6.71-6.76:
    ! v_i = -M c_st over 0 <= s <= s_v (M = 1), c_st = 9788 T_t^(1/2) m/s
    ! (p. 315, D+, T_e = T_i), T_i rising linearly from T_t at s_inj with
    ! the target gradient of Eq. 6.72, f_cond q_t/(kappa_0 T_t^(5/2)), q_t =
    ! gamma n_t c_st kT_t (Eq. 6.73), gamma = 7, kappa_0 = 2000, f_cond = 1;
    ! FF against FiG only (uniform T_e, no field).
    subroutine shallow_background(bg, tt, nt)
        type(imp_background_t), intent(inout) :: bg
        real(dp), intent(in) :: tt, nt
        real(dp) :: cst
        cst = c_st_hat*sqrt(tt)
        bg%density = nt
        bg%v0 = -cst; bg%s_v = 1.205_dp
        bg%ti%kind = PROFILE_LINEAR; bg%ti%value = tt; bg%ti%s0 = 0.205_dp; bg%ti%s1 = 1.205_dp
        bg%ti%gradient = 7*nt*cst*qe*tt/(2000*tt**2.5_dp)
        bg%te_equals_ti = .false.; bg%te%value = tt
    end subroutine

    subroutine retention()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: lnq, parts(4), err, mu, ae, bi, ff, fe, feg, fig, tau, tp, tt, d, np, lo, hi, tm, &
            vth, lmc(2), smc(2), lam
        real(dp), parameter :: t_case(3) = [50.0_dp, 25.0_dp, 100.0_dp]
        integer :: k, i

        ! Force balance in a stagnant region (Eqs. 6.54-6.58): C4+, n = 1e20,
        ! T_i = 20 + 2 (s - s_inj) eV, T_e = 20 + 4 (s - s_inj) eV, v_i = -400
        ! m/s, E = -5 V/m over s < s_v; lambda_mfp/(s_v - s_inj) = 0.005.
        call retention_line(bg, cfg, src)
        bg%density = 1e20_dp
        bg%ti%kind = PROFILE_LINEAR; bg%ti%value = 20; bg%ti%gradient = 2
        bg%ti%s0 = 0.205_dp; bg%ti%s1 = 1.205_dp
        bg%te_equals_ti = .false.
        bg%te%kind = PROFILE_LINEAR; bg%te%value = 20; bg%te%gradient = 4
        bg%te%s0 = 0.205_dp; bg%te%s1 = 1.205_dp
        bg%v0 = -400; bg%s_v = 1.205_dp; bg%e0 = -5; bg%s_e = 1.205_dp
        ! Closed forms for these linear profiles (derived): with T = 20 + 2u,
        ! FFf = m v/(e tau_s(20) 20) int (T/20)^(-5/2) du, FEf = Z E int du/T,
        ! FeGf = 4 alpha_e int du/T, FiGf = (beta_i - 1) ln(22/20).
        call impurity_collision_times(m_c, m_d, 20.0_dp, 20.0_dp, 1e20_dp, 4.0_dp, 15.0_dp, tau, tp, tt)
        call impurity_force_coefficients(4.0_dp, m_c, m_d, mu, ae, bi)
        ff = m_c*amu_si*(-400)/(qe*20*tau)*(20.0_dp/3)*(1 - (22.0_dp/20)**(-1.5_dp))
        fe = 4*(-5)*0.5_dp*log(22.0_dp/20)
        feg = ae*4*0.5_dp*log(22.0_dp/20)
        fig = (bi - 1)*log(22.0_dp/20)
        call imp_balance_ln_ratio(bg, 4.0_dp, m_c, m_d, 15.0_dp, 0.205_dp, 1.205_dp, 16, lnq, parts, err)
        call check('force balance quadrature against closed form', lnq, ff + fe + feg + fig, 1e-10_dp)
        src(1)%temperature = 20
        ! step 0.5 tau_s: the bias against 0.05 tau_s is below 0.01 in ln
        cfg%dt_factor = 0.5_dp
        call imp_run(cfg, bg, src, 100000, r)
        call check_ln_ratio('force-balance profile', r, 21, 121, lnq, 0.05_dp)
        call check_ledger('force balance', r)

        ! Shallow injection (Stangeby 2000, Eqs. 6.54-6.57 and 6.67-6.80,
        ! Problems 6.9-6.10): C4+ in D+ (12 and 2 amu), n_t = 1e19, T_t = 25,
        ! 50, 100 eV, Delta s = 1 m, FF against FiG. Reference: Eq. 6.54
        ! with FFf + FiGf for this background in closed form (derived; T_i =
        ! T_t + T'_t u over 0 <= u <= Delta s, constant v_i, tau_s ~ T^(3/2)):
        ! FFf = m_z v_i/(e T_t tau_s(T_t)) (2 T_t/(3 T'_t)) [1 - (T_v/
        ! T_t)^(-3/2)], FiGf = (beta_i - 1) ln(T_v/T_t). The force-balance
        ! quadrature is checked against it at 1e-3 at all temperatures. The
        ! converged Monte Carlo is compared within 10 % plus three standard
        ! errors where lambda_mfp/Delta s <= 0.1 over the region (25 eV);
        ! the fluid balance neglects inertia, an error O(lambda_mfp/Delta s).
        ! At 50 and 100 eV (0.31, 1.26) it is outside validity and reported:
        ! the fluid model overestimates the leakage there (Fig. 6.18, p.
        ! 321). Eq. 6.80 with lambda_t of Eqs. 6.70 and 6.35 (constant
        ! integrand, beta_i ~ 2.6 Z^2) is reported. Weight windows from the
        ! force-balance profile carry the markers across the decay region;
        ! the path per step is at most a quarter bin, and a run with half the
        ! step and half the path checks the step error (at most a third of
        ! the tolerance plus three standard errors).
        do k = 1, 3
            tt = t_case(k)
            call retention_line(bg, cfg, src)
            cfg%m_z = m_c12; cfg%m_i = m_d2
            call shallow_background(bg, tt, 1e19_dp)
            src(1)%temperature = tt
            call imp_balance_ln_ratio(bg, 4.0_dp, m_c12, m_d2, 15.0_dp, 0.205_dp, 1.205_dp, 16, lnq, parts, err)
            call impurity_collision_times(m_c12, m_d2, tt, tt, 1e19_dp, 4.0_dp, 15.0_dp, tau, tp, d)
            call impurity_force_coefficients(4.0_dp, m_c12, m_d2, mu, ae, bi)
            tp = tt + bg%ti%gradient
            ff = m_c12*amu_si*bg%v0/(qe*tt*tau)*(2*tt/(3*bg%ti%gradient))*(1 - (tp/tt)**(-1.5_dp))
            fig = (bi - 1)*log(tp/tt)
            ! Eq. 6.80, M_i = f_cond = 1, lambda_t = kT_t tau_s/(m_z c_st)
            lam = qe*tt*tau/(m_c12*amu_si*c_st_hat*sqrt(tt))
            ! lambda_mfp = v_th tau_s (Eqs. 6.32, 6.43), largest at T_v
            call impurity_collision_times(m_c12, m_d2, tp, tp, 1e19_dp, 4.0_dp, 15.0_dp, d, mu, ae)
            vth = sqrt(qe*tp/(m_c12*amu_si))
            print '(a,f6.1,a,f7.4,a,f9.3,a,f9.3)', 'T_t = ', tt, ' eV: lambda_mfp/Delta s = ', vth*d, &
                ', reference ln ratio (Eq. 6.54) = ', ff + fig, '; Eq. 6.80 = ', -(1/lam)*(1 - 0.1_dp)
            call check('shallow-injection force-balance quadrature against Eq. 6.54', lnq, ff + fig, 1e-3_dp)
            allocate (cfg%ln_importance(cfg%nbins + 1))
            call imp_balance_profile(bg, 4.0_dp, m_c12, m_d2, 15.0_dp, &
                [(bg%length*i/cfg%nbins, i = 0, cfg%nbins)], 4, cfg%ln_importance)
            cfg%ln_importance = -cfg%ln_importance
            cfg%ds_max = 0.25_dp*bg%length/cfg%nbins
            call imp_run(cfg, bg, src, 200000, r)
            call check_ledger('retention', r)
            lmc(1) = log(r%density(121, 1, 4)/r%density(21, 1, 4))
            smc(1) = sqrt((r%density_se(121, 1, 4)/r%density(121, 1, 4))**2 + &
                (r%density_se(21, 1, 4)/r%density(21, 1, 4))**2)
            if (vth*d <= 0.1_dp) then
                call check_ln_ratio('shallow-injection retention, Monte Carlo against Eq. 6.54', r, 21, 121, &
                    ff + fig, 0.10_dp)
            else
                print '(a,f9.3,a,f7.3,a,f9.3,a)', 'report (outside validity: lambda_mfp/Delta s > 0.1) &
                    &Monte Carlo ln ratio ', lmc(1), ' +- ', smc(1), ' against ', ff + fig, ' of Eq. 6.54'
            end if
            cfg%dt_factor = cfg%dt_factor/2; cfg%ds_max = cfg%ds_max/2
            call imp_run(cfg, bg, src, 200000, r)
            lmc(2) = log(r%density(121, 1, 4)/r%density(21, 1, 4))
            smc(2) = sqrt((r%density_se(121, 1, 4)/r%density(121, 1, 4))**2 + &
                (r%density_se(21, 1, 4)/r%density(21, 1, 4))**2)
            call check_mc('shallow-injection retention, step halved', lmc(2), norm2(smc), lmc(1), &
                0.10_dp/3*abs(ff + fig)/abs(lmc(1)), 3.0_dp)
        end do

        ! Plateau (Eq. 6.41): no forces, n = 1e20, T = 20 eV, lambda_mfp/s_inj
        ! = 0.024 (<= 0.05): n_p = s_inj Gamma/D_par with D_par = kT tau_s/m_z,
        ! 10 % for the neglected n_z(0)/n_p ~ lambda_mfp/s_inj (Problem 6.6,
        ! Eqs. 6.42-6.43)
        call retention_line(bg, cfg, src)
        bg%density = 1e20_dp; bg%ti%value = 20
        src(1)%temperature = 20
        cfg%dt_factor = 0.5_dp
        call impurity_collision_times(m_c, m_d, 20.0_dp, 20.0_dp, 1e20_dp, 4.0_dp, 15.0_dp, tau, tp, tt)
        d = qe*20*tau/(m_c*amu_si)
        vth = sqrt(qe*20/(m_c*amu_si))
        call check('plateau precondition lambda_mfp/s_inj <= 0.05', merge(1.0_dp, 0.0_dp, &
            vth*tau/0.205_dp <= 0.05_dp), 1.0_dp, 0.0_dp)
        call imp_run(cfg, bg, src, 20000, r)
        call check_mc('plateau density s_inj Gamma/D', r%density(21, 1, 4), r%density_se(21, 1, 4), &
            0.205_dp*src(1)%rate/d, 0.10_dp, 3.0_dp)
        call check_ledger('plateau', r)
        ! Collisionless limit: with an absorbing target and a reflecting end,
        ! every ion passes each point below s_inj once and ions with v > 0
        ! pass each point above it twice, so a birth distribution symmetric
        ! in v gives the uniform density Gamma <1/|v|>; the flux-weighted
        ! Maxwellian g(v) ~ |v| exp(-v^2/(2 v_th^2)) gives n_p = (pi/2)^(1/2)
        ! Gamma/v_th (derived), v_th = (kT/m_z)^(1/2) (Eq. 6.32). Preconditions:
        ! 2L/lambda_mfp <= 0.01 and a change below 1 % when n_i is halved;
        ! 2 % plus three standard errors. Slow ions are the last to become
        ! collisionless: velocity diffusion turns ions slower than about
        ! (v_th^2 L/tau_s)^(1/3) within their transit, so the residual excess
        ! of n_p falls only as n_i^(1/3) and is about 6 % at n_i = 1e15
        ! (2L/lambda_mfp = 0.006, reported). The check uses n_i = 1e11. The
        ! density is tallied at step midpoints, so the step is limited to
        ! 0.1 us (about a tenth of a bin at v_th) and a run with half the
        ! step checks the step error. The published n_p ~ Gamma/v_th (Eq.
        ! 6.45) is an order-of-magnitude estimate (reported).
        src(1)%energy = ENERGY_FLUX_MAXWELL
        cfg%dt_factor = 0.05_dp; cfg%dt_max = 1e-7_dp
        cfg%t_max = 10
        do i = 1, 2
            bg%density = merge(1e11_dp, 5e10_dp, i == 1)
            call impurity_collision_times(m_c, m_d, 20.0_dp, 20.0_dp, bg%density, 4.0_dp, 15.0_dp, tau, tp, tt)
            call check('collisionless precondition 2L/lambda_mfp <= 0.01', merge(1.0_dp, 0.0_dp, &
                2*bg%length/(vth*tau) <= 0.01_dp), 1.0_dp, 0.0_dp)
            call imp_run(cfg, bg, src, 400000, r)
            call check_ledger('collisionless', r)
            lmc(i) = r%density(21, 1, 4); smc(i) = r%density_se(21, 1, 4)
        end do
        call check_mc('collisionless n_p changes below 1 % when n_i is halved', lmc(2), norm2(smc), lmc(1), &
            0.01_dp, 3.0_dp)
        call check_mc('collisionless n_p = (pi/2)^(1/2) Gamma/v_th', lmc(1), smc(1), &
            sqrt(pi/2)*src(1)%rate/vth, 0.02_dp, 3.0_dp)
        print '(a,f8.4,a)', 'report collisionless n_p v_th/Gamma = ', lmc(1)*vth/src(1)%rate, &
            ', published estimate ~ 1 (Eq. 6.45)'
        bg%density = 1e11_dp; cfg%dt_max = 0.5e-7_dp
        call imp_run(cfg, bg, src, 400000, r)
        call check_mc('collisionless n_p, step halved', r%density(21, 1, 4), &
            norm2([r%density_se(21, 1, 4), smc(1)]), lmc(1), 0.02_dp/3, 3.0_dp)
        bg%density = 1e15_dp; cfg%dt_max = 1e-7_dp
        call imp_run(cfg, bg, src, 400000, r)
        print '(a,f8.4,a,f7.4)', 'report n_i = 1e15: n_p v_th/Gamma = ', r%density(21, 1, 4)*vth/src(1)%rate, &
            ' +- ', r%density_se(21, 1, 4)*vth/src(1)%rate

        ! Leakage temperature of near-target sources (Eqs. 6.84-6.88, p. 317),
        ! friction only as in the source: uniform T = T_t, E = 0, v_i = -c_st
        ! (c_st = 9788 T_t^(1/2)) over Delta s = 1 m, C4+ in D+ (12, 2 amu),
        ! M_i = 1. T_t^leak is where Delta s/lambda_t = 10 (Eq. 6.85) with
        ! lambda_t of Eq. 6.70 and tau_s of Eq. 6.35: 165.3 eV (n_t = 1e20)
        ! and 52.28 eV (1e19) recomputed; the force-balance root of ln n(s_v)/
        ! n_p = -10 is compared at 1e-3. The printed 150 and 50 eV use m_i/m_z
        ! -> 0 (Eq. 6.86; factor (1 + m_i/m_z)^(1/2) = 1.08) and are reported.
        ! At the root lambda_mfp/Delta s = (2 m_z/m_i)^(1/2)/10 = 0.35: the
        ! Monte Carlo root is outside validity and reported, estimated from a
        ! run at the fluid root with ln ~ T_t^-2.
        do k = 1, 2
            np = merge(1e20_dp, 1e19_dp, k == 1)
            lo = 10; hi = 1000
            do i = 1, 80
                tm = sqrt(lo*hi)
                call friction_line(bg, cfg, src, tm, np)
                call imp_balance_ln_ratio(bg, 4.0_dp, m_c12, m_d2, 15.0_dp, 0.205_dp, 1.205_dp, 16, lnq, &
                    parts, err)
                if (lnq < -10) then
                    lo = tm
                else
                    hi = tm
                end if
            end do
            call check('leakage temperature, force-balance root of Delta s/lambda_t = 10', tm, &
                merge(165.3_dp, 52.28_dp, k == 1), 1e-3_dp)
            call friction_line(bg, cfg, src, tm, np)
            allocate (cfg%ln_importance(cfg%nbins + 1))
            call imp_balance_profile(bg, 4.0_dp, m_c12, m_d2, 15.0_dp, &
                [(bg%length*i/cfg%nbins, i = 0, cfg%nbins)], 4, cfg%ln_importance)
            cfg%ln_importance = -cfg%ln_importance
            cfg%ds_max = 0.25_dp*bg%length/cfg%nbins
            call imp_run(cfg, bg, src, 100000, r)
            call check_ledger('leakage temperature', r)
            lmc(1) = log(r%density(121, 1, 4)/r%density(21, 1, 4))
            print '(a,f8.2,a,f8.3,a,f8.2,a,f6.1,a)', 'report (outside validity) leakage temperature: &
                &force balance ', tm, ' eV, Monte Carlo ln ratio there ', lmc(1), ', Monte Carlo root ~', &
                tm*sqrt(lmc(1)/(-10)), ' eV; printed ', merge(150.0_dp, 50.0_dp, k == 1), ' eV'
        end do
    end subroutine retention

    ! Retention line with uniform T = T_t, n = n_t and v_i = -c_st over the
    ! flow region (friction only), C4+ in D+ with 12 and 2 amu
    subroutine friction_line(bg, cfg, src, t_t, n_t)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        real(dp), intent(in) :: t_t, n_t
        call retention_line(bg, cfg, src)
        cfg%m_z = m_c12; cfg%m_i = m_d2
        bg%density = n_t; bg%ti%value = t_t
        bg%v0 = -c_st_hat*sqrt(t_t); bg%s_v = 1.205_dp
        src(1)%temperature = t_t
    end subroutine

    ! Leakage against target temperature, strongly collisional shallow
    ! injection (Stangeby 2000, Fig. 6.17, p. 320, and text pp. 319-320):
    ! n_e = 1e20, s_inj = 0.15 m, s_v = 1.2 m, v_i = -0.1 c_st(T_t) for s <
    ! s_v, f_cond = 1, C4+ in D+, T(s) conduction limited (Eq. 6.91) with
    ! q_t = gamma n_t c_st kT_t (Eq. 6.73). Inputs the publication does not
    ! give are assumed here: gamma = 7 and kappa_0 = 2000 as in Eq. 6.79,
    ! T_e = T_i, uniform density, no electric field, a frozen charge state
    ! and Maxwellian injection at T_i(s_inj). Gamma_leak/Gamma_in is the
    ! fraction of injected ions that reach s_v, where the line is open.
    ! The published line has the slope -2.6e4 eV^2 in ln(Gamma_leak/
    ! Gamma_in) against T_t^-2 (read from the figure). The comparison is
    ! disputed and not asserted: the caption names Eq. 6.80, but with M_i =
    ! 0.1 and f_cond = 1 Eq. 6.79 gives FiGf/FFf = -0.1 f_cond/M_i = -1,
    ! so the exponent of Eq. 6.80 vanishes; the line follows from friction
    ! alone (FiG neglected as in Eq. 6.84), and the publication gives no
    ! background that settles which is meant. The Monte Carlo slope and the
    ! force-balance slopes with all forces and with friction alone are
    ! reported against the line.
    subroutine leakage()
        integer, parameter :: nt = 6
        real(dp), parameter :: slope_ref = -2.6e4_dp
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: x(nt), y(nt), sy(nt), fb(nt), ff(nt), tt, cst, lnq, parts(4), err, slope, se
        integer :: k
        do k = 1, nt
            x(k) = 0.5e-4_dp*k
            tt = 1/sqrt(x(k))
            cst = sqrt(2*qe*tt/(m_d*amu_si))
            bg%length = 1.2_dp
            bg%two_targets = .false.
            bg%density = 1e20_dp
            bg%ti%kind = PROFILE_CONDUCTION; bg%ti%value = tt; bg%ti%s0 = 0
            bg%ti%q = 7*bg%density*cst*qe*tt; bg%ti%kappa0 = 2000; bg%ti%fcond = 1
            bg%te_equals_ti = .true.
            bg%v0 = -0.1_dp*cst; bg%s_v = huge(1.0_dp)
            cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
            cfg%low_end = END_TARGET; cfg%high_end = END_OPEN
            cfg%nbins = 120
            cfg%t_max = 1
            src(1)%kind = SOURCE_ION; src(1)%charge = 4; src(1)%zeta = 0.15_dp
            src(1)%energy = ENERGY_MAXWELL
            call imp_balance_ln_ratio(bg, 4.0_dp, m_c, m_d, 15.0_dp, 0.15_dp, 1.2_dp, 16, lnq, parts, err)
            call imp_profile_eval(bg%ti, 0.15_dp, src(1)%temperature, err)
            ! one-way flux through s_v: the open end, with batch errors
            cfg%zeta_ref = bg%length
            call imp_run(cfg, bg, src, 100000, r)
            if (r%status /= IMP_OK) then
                print '(a,i0)', 'FAIL leakage run status ', r%status
                failures = failures + 1
                return
            end if
            call check_ledger('leakage', r)
            call check('one-way flux at the open end equals its leakage', r%leak, r%leaked(LEAK_HIGH), &
                1e-12_dp)
            y(k) = log(r%leak/r%launched)
            sy(k) = r%leak_se/r%leak
            fb(k) = lnq; ff(k) = parts(1)
            print '(a,f7.2,a,es11.4,a,f8.4,a,f8.4,a,f8.4)', 'T_t = ', tt, ' eV: Gamma_leak/Gamma_in = ', &
                exp(y(k)), ' ln ', y(k), ' +- ', sy(k), '; force balance ln n(s_v)/n_p ', lnq
        end do
        call fit_slope(x, y, sy, slope, se)
        print '(a,es11.3,a,es10.2)', 'Monte Carlo slope d ln(Gamma_leak/Gamma_in)/d T_t^-2 = ', slope, &
            ' +- ', se
        print '(a,es11.3)', 'report force-balance slope, all forces: ', ls_slope(x, fb)
        print '(a,es11.3,a,f7.3)', 'report force-balance slope, friction alone: ', ls_slope(x, ff), &
            ', ratio to the published line ', ls_slope(x, ff)/slope_ref
        print '(a,es11.3,a,f7.3,a)', 'report (disputed, not asserted) published slope ', slope_ref, &
            ' eV^2; Monte Carlo/published ', slope/slope_ref, ' (thermal force offsets friction at M_i = 0.1)'
    end subroutine leakage

    ! Weighted least-squares slope of y(x) and its standard error.
    subroutine fit_slope(x, y, sy, slope, se)
        real(dp), intent(in) :: x(:), y(:), sy(:)
        real(dp), intent(out) :: slope, se
        real(dp) :: w(size(x)), sw, sx, sxx, sxy, syy, det
        w = 1/max(sy, 1e-12_dp)**2
        sw = sum(w); sx = sum(w*x); sxx = sum(w*x*x); sxy = sum(w*x*y); syy = sum(w*y)
        det = sw*sxx - sx**2
        slope = (sw*sxy - sx*syy)/det
        se = sqrt(sw/det)
    end subroutine

    real(dp) function ls_slope(x, y) result(slope)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my
        mx = sum(x)/size(x); my = sum(y)/size(y)
        slope = sum((x - mx)*(y - my))/sum((x - mx)**2)
    end function

    ! ln[n(i2)/n(i1)] of charge state 4 with its standard error, against
    ! ref within tol plus three standard errors.
    subroutine check_ln_ratio(what, r, i1, i2, ref, tol)
        character(*), intent(in) :: what
        type(imp_result_t), intent(in) :: r
        integer, intent(in) :: i1, i2
        real(dp), intent(in) :: ref, tol
        real(dp) :: l, se
        l = log(r%density(i2, 1, 4)/r%density(i1, 1, 4))
        se = sqrt((r%density_se(i2, 1, 4)/r%density(i2, 1, 4))**2 + &
            (r%density_se(i1, 1, 4)/r%density(i1, 1, 4))**2)
        call check_mc(what//' ln ratio', l, se, ref, tol, 3.0_dp)
    end subroutine

    ! Slab with a cross-field coordinate; uniform carbon background on a
    ! 1 m line with reflecting ends.
    subroutine slab(bg, cfg, x_low, x_high, nx)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        real(dp), intent(in) :: x_low, x_high
        integer, intent(in) :: nx
        bg%length = 1; bg%two_targets = .false.
        bg%density = 1e19_dp; bg%ti%value = 10
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%low_end = END_REFLECT; cfg%high_end = END_REFLECT
        cfg%cross_field = .true.
        cfg%x_low = x_low; cfg%x_high = x_high; cfg%nx_bins = nx
        cfg%x_low_side = SIDE_REFLECT; cfg%x_high_side = SIDE_REFLECT
        cfg%nbins = 1
        cfg%dt_factor = 1
    end subroutine

    ! Cross-field diffusion: the Engelhardt model (Stangeby 2000, Eqs.
    ! 6.4-6.7, Problems 6.3-6.4), the spread 2 D t (Problem 6.13(f)) and
    ! the Fick form for a varying D_perp.
    subroutine perp()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1), uni(1)
        type(imp_result_t) :: r
        real(dp) :: nh(4), nh_se(4), ratio, ratio_se, mean, chi, x
        real(dp), parameter :: lam = 0.02_dp, dperp = 0.5_dp, gamma_wall = 1e21_dp/200
        real(dp), parameter :: depth(4) = [1.0_dp, -1.0_dp, 2.0_dp, -2.0_dp]*lam
        integer :: k

        ! x < 0 is the scrape-off layer with the parallel loss time
        ! lambda_SOL^2/D_perp, x = 0 the separatrix, 0 < x < 0.1 m a core
        ! with reflecting centre; ions born at depth lambda_iz (x = lambda_iz)
        ! from a wall flux of 1e21/200 m^-2 s^-1 per unit line length. The
        ! central density is the flat part beyond the deepest source.
        do k = 1, 4
            call slab(bg, cfg, -0.2_dp, 0.1_dp, 30)
            cfg%x_low_side = SIDE_OPEN
            cfg%d_perp = dperp
            cfg%x_loss = 0; cfg%loss_time = lam**2/dperp
            ! steps of 8, 2 and 0.5 us give the same central density within
            ! 0.4 % (one standard error)
            cfg%dt_max = 8e-6_dp
            cfg%t_max = 1
            src(1)%kind = SOURCE_ION; src(1)%charge = 1; src(1)%zeta = 0.5_dp
            src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = 10
            src(1)%x = depth(k)
            src(1)%rate = gamma_wall*bg%length
            call imp_run(cfg, bg, src, 20000, r)
            ! mean over the five bins 0.05 < x < 0.1 m
            nh(k) = sum(r%density(1, 26:30, 1))/5
            nh_se(k) = sqrt(sum(r%density_se(1, 26:30, 1)**2))/5
            call check_ledger('radial diffusion', r)
        end do
        call check_mc('central density (lambda_iz = lambda_SOL)', nh(1), nh_se(1), 4e17_dp, 0.02_dp, 3.0_dp)
        ratio = nh(1)/nh(2)
        ratio_se = ratio*sqrt((nh_se(1)/nh(1))**2 + (nh_se(2)/nh(2))**2)
        call check_mc('central density ratio lambda_iz = +-lambda_SOL', ratio, ratio_se, 5.44_dp, &
            0.02_dp, 3.0_dp)
        ratio = nh(3)/nh(4)
        ratio_se = ratio*sqrt((nh_se(3)/nh(3))**2 + (nh_se(4)/nh(4))**2)
        call check_mc('central density ratio lambda_iz = +-2 lambda_SOL', ratio, ratio_se, 22.2_dp, &
            0.02_dp, 3.0_dp)

        ! Spread during the lifetime: variance 2 D_perp t, D = 0.5 m^2/s,
        ! tau_iz = 330 us (s_perp = 0.018 m)
        call slab(bg, cfg, -1.0_dp, 1.0_dp, 1)
        cfg%d_perp = dperp
        cfg%dt_max = 2e-6_dp
        cfg%snapshot_times = [1e-4_dp, 330e-6_dp]
        cfg%t_max = 331e-6_dp
        src(1)%kind = SOURCE_ION; src(1)%charge = 1; src(1)%zeta = 0.5_dp; src(1)%x = 0
        src(1)%rate = 1
        call imp_run(cfg, bg, src, 100000, r)
        call check_mc('cross-field variance at 100 us', r%snapshot(1, 7), r%snapshot_se(1, 7), &
            2*dperp*1e-4_dp, 0.0_dp, 3.0_dp)
        call check_mc('cross-field variance at 330 us', r%snapshot(2, 7), r%snapshot_se(2, 7), &
            2*dperp*330e-6_dp, 0.0_dp, 3.0_dp)
        print '(a,f8.4,a)', 'report s_perp = ', sqrt(r%snapshot(2, 7)), ' m'

        ! Fick form: D(x) = 0.5 + 0.4 (x - 0.5) m^2/s on a closed 0 < x < 1;
        ! a uniform density stays uniform (time-integrated over 0.05 s, in
        ! which a drift D' would move markers by 2 cm against 10 cm bins)
        call slab(bg, cfg, 0.0_dp, 1.0_dp, 10)
        cfg%d_perp = 0.5_dp; cfg%d_perp_slope = 0.4_dp; cfg%x_ref = 0.5_dp
        cfg%dt_max = 1e-5_dp
        cfg%t_max = 0.05_dp
        uni(1)%kind = SOURCE_ION; uni(1)%charge = 1; uni(1)%zeta = 0.5_dp
        uni(1)%x = 0; uni(1)%x_width = 1
        call imp_run(cfg, bg, uni, 20000, r)
        mean = sum(r%density(1, :, 1))/10
        chi = 0
        do k = 1, 10
            x = (r%density(1, k, 1) - mean)/r%density_se(1, k, 1)
            chi = chi + x**2
        end do
        print '(a,f8.2,a)', 'uniform density with varying D: chi^2 = ', chi, ' for 9 degrees of freedom'
        call check('uniform density with varying D (chi^2/9 < 3)', min(chi/9, 3.0_dp), chi/9, 0.0_dp)
        call check_mc('uniform density with varying D, first bin', r%density(1, 1, 1), &
            r%density_se(1, 1, 1), mean, 0.0_dp, 4.0_dp)
        call check_mc('uniform density with varying D, last bin', r%density(1, 10, 1), &
            r%density_se(1, 10, 1), mean, 0.0_dp, 4.0_dp)
        call check_ledger('varying D', r)
    end subroutine perp

    ! Ions born in the scrape-off layer near a limiter, convected back to it
    ! (Stangeby 2000, Problem 6.18(c), p. 345): L = 10 m, L_iz = 0.1 m,
    ! D_perp = 0.5 m^2/s, T = 25 eV, D+, ionisation lambda_iz = 5 mm outside
    ! the separatrix. The dwell time L_iz/c_s in Eq. 6.7 gives lambda_eff =
    ! (L_iz D_perp/c_s)^(1/2) and, against n_ref of Eqs. 6.19-6.20 (lambda_SOL
    ! = (L D_perp/c_s)^(1/2)), f_rdn = (L_iz/L)^(1/2) exp(lambda_iz/lambda_eff)
    ! = 7.106e-4 with c_s = 9788 T^(1/2) m/s (p. 315, D+, T_e = T_i;
    ! lambda_eff = 1.0108 mm); the printed 6.7e-4 is exp(-5)/10, i.e.
    ! lambda_eff rounded to 1 mm.
    subroutine limiter_return()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r, r2
        real(dp), parameter :: dperp = 0.5_dp, gamma_wall = 1e21_dp/200, l = 10, l_iz = 0.1_dp, &
            t = 25, x_iz = -5e-3_dp
        real(dp) :: cs, lam_eff, lam_sol, n_ref, f_exact, f_mc, f_se, f2, f2_se, p, p_se, &
            p_conv
        integer, parameter :: markers = 200000

        cs = c_st_hat*sqrt(t)
        lam_eff = sqrt(l_iz*dperp/cs)
        lam_sol = sqrt(l*dperp/cs)
        n_ref = gamma_wall*lam_sol/dperp
        f_exact = sqrt(l_iz/l)*exp(x_iz/lam_eff)
        call check('f_rdn of Problem 6.18(c), recomputed 7.106e-4', f_exact, 7.106e-4_dp, 1e-3_dp)
        print '(a,es10.3,a,es10.3,a)', 'report lambda_eff = ', lam_eff, ' m; printed f_rdn 6.7e-4 = ', &
            sqrt(l_iz/l)*exp(-5.0_dp), ' with lambda_eff = 1 mm'

        ! The radial model of Eq. 6.7 run by the Monte Carlo: x < 0 the
        ! scrape-off layer with loss time L_iz/c_s, 0 < x < 2 mm the confined
        ! region with a reflecting centre (flat density); the open boundary
        ! at -10 lambda_eff changes n by exp(-10) relative. Steps of 20 and
        ! 10 ns (spread 0.14 and 0.1 lambda_eff) agree within the tolerance
        ! over three.
        call slab(bg, cfg, -0.01_dp, 0.002_dp, 12)
        cfg%x_low_side = SIDE_OPEN
        cfg%d_perp = dperp
        cfg%x_loss = 0; cfg%loss_time = l_iz/cs
        cfg%dt_max = 2e-8_dp
        cfg%t_max = 1
        src(1)%kind = SOURCE_ION; src(1)%charge = 1; src(1)%zeta = 0.5_dp
        src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = t
        src(1)%x = x_iz
        src(1)%rate = gamma_wall*bg%length
        call imp_run(cfg, bg, src, markers, r)
        call check_ledger('limiter return, radial model', r)
        f_mc = sum(r%density(1, 11:12, 1))/2/n_ref
        f_se = sqrt(sum(r%density_se(1, 11:12, 1)**2))/2/n_ref
        call check_mc('f_rdn from the radial Monte Carlo against Eq. 6.7', f_mc, f_se, f_exact, &
            0.02_dp, 3.0_dp)
        cfg%dt_max = 1e-8_dp
        call imp_run(cfg, bg, src, markers, r2)
        f2 = sum(r2%density(1, 11:12, 1))/2/n_ref
        f2_se = sqrt(sum(r2%density_se(1, 11:12, 1)**2))/2/n_ref
        call check_mc('f_rdn with half the step', f2, sqrt(f_se**2 + f2_se**2), f_mc, &
            0.02_dp/3, 3.0_dp)

        ! Resolved convection (report): the model assumes ions convected at
        ! c_s from L_iz to the limiter. Here C+ in D+ at n = 1e22 m^-3
        ! (assumed; tau_s = 0.1 us, mean free path 1 mm against L_iz)
        ! flows with v_i = -c_s to a target at s = 0 and diffuses across B; a
        ! separatrix at x = 0 is open. The fraction crossing it is compared
        ! with erfc(|lambda_iz|/(2 lambda_eff)) of ions convected exactly at
        ! c_s (derived): a crossing probability, not the density ratio
        ! f_rdn, which also carries the dwell factor (L_iz/L)^(1/2) and the
        ! residence in the confined region.
        call slab(bg, cfg, 0.0_dp, 0.03_dp, 1)
        bg%length = l; bg%density = 1e22_dp; bg%ti%value = t
        bg%v0 = -cs
        cfg%low_end = END_TARGET; cfg%high_end = END_REFLECT
        cfg%x_low_side = SIDE_OPEN
        cfg%d_perp = dperp
        cfg%dt_factor = 0.05_dp
        cfg%t_max = 1e-3_dp
        src(1)%zeta = l_iz; src(1)%x = -x_iz; src(1)%rate = 1
        call imp_run(cfg, bg, src, markers, r)
        call check_ledger('limiter return, resolved convection', r)
        p = r%leaked(WALL_X_LOW)/r%launched
        p_se = sqrt(p*(1 - p)/markers)
        p_conv = erfc(abs(x_iz)/(2*lam_eff))
        print '(a,es10.3,a,es9.2,a,es10.3)', 'report fraction crossing the separatrix ', p, ' +- ', &
            p_se, '; convected at c_s ', p_conv
    end subroutine limiter_return

    ! Ionisation of atoms in flight and the charge-state chain.
    subroutine charge()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: v, lam, pop(0:6), t, h, f5, f6, se5, se6, rr, rr_se
        real(dp), dimension(0:6) :: k1, k2, k3, k4
        character(64) :: label
        real(dp), allocatable :: times(:)
        integer :: k, j, nsteps

        ! Atoms of 5 eV launched along the target normal into n_e = 1e19 with
        ! S_0 = 1e-13 m^3/s: exponential depth, mean v/(n_e S_0)
        call uniform_line(bg, cfg, 1.0e19_dp, 50.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        bg%length = 1
        cfg%low_end = END_TARGET; cfg%high_end = END_REFLECT
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:6), cfg%rates%recombination(0:6))
        cfg%rates%ionisation = 0; cfg%rates%recombination = 0
        cfg%rates%ionisation(0) = 1e-13_dp
        v = sqrt(2*qe*5/(m_c*amu_si))
        lam = v/(1e19_dp*1e-13_dp)
        cfg%t_max = 30*lam/v
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = WALL_LOW
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 5; src(1)%direction = DIRECTION_NORMAL
        call imp_run(cfg, bg, src, 1000000, r)
        call check_mc('mean ionisation depth v/(n_e S_0)', r%ionisation_zeta, r%ionisation_zeta_se, lam, &
            0.01_dp, 3.0_dp)
        call check_ledger('ionisation depth', r)

        ! Linear chain of carbon (Stangeby 2000, Problem 3.15): n_e = 1e19,
        ! S_j = 1e-14 (j = 0..5), alpha_j = 1e-17 m^3/s (j = 1..6), all atoms
        ! start as C0. Oracle: the chain equations integrated by RK4 with
        ! 1e-9 s steps (independent of the event sampling).
        call uniform_line(bg, cfg, 1.0e19_dp, 50.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:6), cfg%rates%recombination(0:6))
        cfg%rates%ionisation = [1e-14_dp, 1e-14_dp, 1e-14_dp, 1e-14_dp, 1e-14_dp, 1e-14_dp, 0.0_dp]
        cfg%rates%recombination = [0.0_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp]
        cfg%dt_factor = 100; cfg%dt_max = 1e-3_dp
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = 0; src(1)%zeta = bg%length/2
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 0
        cfg%snapshot_times = [1e-5_dp, 3e-5_dp, 1e-4_dp, 3e-4_dp]
        cfg%t_max = 3.1e-4_dp
        call imp_run(cfg, bg, src, 1000000, r)
        do k = 1, 4
            pop = 0; pop(0) = 1
            nsteps = nint(cfg%snapshot_times(k)/1e-9_dp)
            h = cfg%snapshot_times(k)/nsteps
            t = 0
            do j = 1, nsteps
                k1 = chain_rhs(pop, cfg%rates); k2 = chain_rhs(pop + h/2*k1, cfg%rates)
                k3 = chain_rhs(pop + h/2*k2, cfg%rates); k4 = chain_rhs(pop + h*k3, cfg%rates)
                pop = pop + h/6*(k1 + 2*k2 + 2*k3 + k4)
            end do
            ! standard error at least the binomial one of the expectation,
            ! so states too rare to be sampled compare correctly
            do j = 0, 6
                write (label, '(a,i0,a,es8.1,a)') 'population of C', j, '+ at ', &
                    cfg%snapshot_times(k), ' s'
                call check_mc(trim(label), r%charge_fraction(k, j), max(r%charge_fraction_se(k, j), &
                    sqrt(pop(j)*(1 - pop(j))/r%markers)), pop(j), 0.0_dp, 3.0_dp)
            end do
        end do
        call check_ledger('charge chain', r)
        ! steady ratio n_5/n_6 = alpha_6/S_5 = 1e-3 from 400 snapshots
        ! between 1 and 41 ms (correlation time ~1e-5 s)
        times = [(1e-3_dp + 1e-4_dp*k, k = 0, 399)]
        cfg%snapshot_times = times
        cfg%t_max = times(400) + 1e-4_dp
        call imp_run(cfg, bg, src, 100000, r)
        f5 = sum(r%charge_fraction(:, 5))/400; f6 = sum(r%charge_fraction(:, 6))/400
        se5 = sqrt(sum(r%charge_fraction_se(:, 5)**2))/400
        se6 = sqrt(sum(r%charge_fraction_se(:, 6)**2))/400
        rr = f5/f6
        rr_se = rr*sqrt((se5/f5)**2 + (se6/f6)**2)
        call check_mc('steady ratio n_5/n_6 = alpha_6/S_5', rr, rr_se, 1e-3_dp, 0.01_dp, 3.0_dp)

        call charge_from_datasets()
    end subroutine charge

    ! The same checks with rate coefficients read through the atomic-data
    ! interface as tables K(T_e, n_e) instead of constants.
    subroutine charge_from_datasets()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: v, k0, lam, pop(0:6), h
        real(dp), dimension(0:6) :: s_j, a_j, k1, k2, k3, k4
        type(imp_rates_t) :: chain, pl
        real(dp) :: s_rate, a_rate
        integer :: rate_status(2)
        character(64) :: label
        integer :: j, k, nsteps

        ! Ionisation depth with S_0 = 1e-13 (T_e/50)^0.7 (n_e/1e19)^0.1 m^3/s
        ! tabulated, at T_e = 30 eV, T_i = 50 eV, n_e = 2e19: the engine must
        ! query the table at (T_e, n_e)
        call uniform_line(bg, cfg, 2.0e19_dp, 50.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        bg%te_equals_ti = .false.; bg%te%value = 30
        bg%length = 1
        cfg%low_end = END_TARGET; cfg%high_end = END_REFLECT
        call data_rates(cfg%rates, [1e-13_dp, (1e-30_dp, j = 1, 6)], [(1e-30_dp, j = 0, 6)], &
            [1.0_dp, 1.0e4_dp])
        k0 = 1e-13_dp*(30.0_dp/50)**0.7_dp*2.0_dp**0.1_dp
        v = sqrt(2*qe*5/(m_c*amu_si))
        lam = v/(2.0e19_dp*k0)
        cfg%t_max = 30*lam/v
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = WALL_LOW
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 5; src(1)%direction = DIRECTION_NORMAL
        call imp_run(cfg, bg, src, 400000, r)
        call check('dataset rates: run status ok', real(r%status, dp) + 1, real(IMP_OK, dp) + 1, 0.0_dp)
        call check_mc('dataset rates: mean ionisation depth v/(n_e S_0(T_e, n_e))', r%ionisation_zeta, &
            r%ionisation_zeta_se, lam, 0.01_dp, 3.0_dp)
        call check_ledger('dataset ionisation depth', r)

        ! The same depth with the analytic power-law provider S_0 = 1e-13
        ! (T_e/50)^0.7 m^3/s at n_e = 1e19 (no density dependence); the
        ! oracle evaluates the law with the power operator
        allocate (pl%ionisation(0:6), pl%recombination(0:6), pl%ionisation_exponent(0:6))
        pl%kind = RATES_CONSTANT
        pl%ionisation = 0; pl%recombination = 0; pl%ionisation_exponent = 0
        pl%ionisation(0) = 1e-13_dp; pl%ionisation_exponent(0) = 0.7_dp; pl%t_ref = 50
        call imp_rate_eval(pl, 0, 6, imp_state_t(n=1e19_dp, te=30.0_dp, ti=50.0_dp), s_rate, a_rate, &
            rate_status)
        call check('power-law rate n_e S_0 (T_e/T_ref)^a at 30 eV', s_rate, &
            1e19_dp*1e-13_dp*(30.0_dp/50)**0.7_dp, 1e-13_dp)
        call imp_rate_eval(pl, 0, 6, imp_state_t(n=1e19_dp, te=50.0_dp, ti=50.0_dp), s_rate, a_rate, &
            rate_status)
        call check('power-law rate at T_ref equals n_e k_ref', s_rate, 1e19_dp*1e-13_dp, 1e-15_dp)
        cfg%rates = pl
        bg%density = 1e19_dp
        k0 = 1e-13_dp*(30.0_dp/50)**0.7_dp
        lam = v/(1e19_dp*k0)
        cfg%t_max = 30*lam/v
        call imp_run(cfg, bg, src, 400000, r)
        call check_mc('power-law rates: mean ionisation depth v/(n_e S_0(T_e))', r%ionisation_zeta, &
            r%ionisation_zeta_se, lam, 0.01_dp, 3.0_dp)
        call check_ledger('power-law ionisation depth', r)
        cfg%rates%t_ref = 0
        call imp_run(cfg, bg, src, 2000, r)
        call check('power-law rates with T_ref = 0 rejected', real(r%status, dp), &
            real(IMP_BAD_INPUT, dp), 0.0_dp)
        bg%density = 2e19_dp

        ! A table that ends below T_e is not extrapolated: no ionisation, the
        ! queries are counted and the run reports the data range
        call data_rates(cfg%rates, [1e-13_dp, (1e-30_dp, j = 1, 6)], [(1e-30_dp, j = 0, 6)], &
            [1.0_dp, 20.0_dp])
        call imp_run(cfg, bg, src, 2000, r)
        call check('out-of-range rate: run status data range', real(r%status, dp), &
            real(IMP_DATA_RANGE, dp), 0.0_dp)
        call check('out-of-range rate: queries reported (> 0)', min(real(r%out_of_range, dp), 1.0_dp), &
            1.0_dp, 0.0_dp)
        call check('out-of-range rate: all counted at the ionisation of the atom', &
            real(r%rate_out_of_range(0, 1), dp), real(r%out_of_range, dp), 0.0_dp)
        call check('out-of-range rate: no other rate and no surface query counted', &
            real(sum(r%rate_out_of_range) - r%rate_out_of_range(0, 1) + r%surface_out_of_range, dp) &
            + 1, 1.0_dp, 0.0_dp)
        call check('out-of-range rate: no atom ionised', r%ionised + 1, 1.0_dp, 0.0_dp)
        call check_ledger('out-of-range rate', r)

        ! Linear carbon chain of the constant-rate check, rates as tables:
        ! populations against the RK4 integration at two snapshot times
        call uniform_line(bg, cfg, 1.0e19_dp, 50.0_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        s_j = [(1e-14_dp, j = 0, 5), 1e-30_dp]
        a_j = [1e-30_dp, (1e-17_dp, j = 1, 6)]
        call data_rates(cfg%rates, s_j, a_j, [1.0_dp, 1.0e4_dp], flat=.true.)
        chain%kind = RATES_CONSTANT
        allocate (chain%ionisation(0:6), chain%recombination(0:6))
        chain%ionisation(:) = merge(s_j, 0.0_dp, s_j > 1e-20_dp)
        chain%recombination(:) = merge(a_j, 0.0_dp, a_j > 1e-20_dp)
        cfg%dt_factor = 100; cfg%dt_max = 1e-3_dp
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = 0; src(1)%zeta = bg%length/2
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 0; src(1)%direction = DIRECTION_ISOTROPIC
        cfg%snapshot_times = [3e-5_dp, 3e-4_dp]
        cfg%t_max = 3.1e-4_dp
        call imp_run(cfg, bg, src, 400000, r)
        call check('dataset chain: run status ok', real(r%status, dp) + 1, real(IMP_OK, dp) + 1, 0.0_dp)
        do k = 1, 2
            pop = 0; pop(0) = 1
            nsteps = nint(cfg%snapshot_times(k)/1e-9_dp)
            h = cfg%snapshot_times(k)/nsteps
            do j = 1, nsteps
                k1 = chain_rhs(pop, chain); k2 = chain_rhs(pop + h/2*k1, chain)
                k3 = chain_rhs(pop + h/2*k2, chain); k4 = chain_rhs(pop + h*k3, chain)
                pop = pop + h/6*(k1 + 2*k2 + 2*k3 + k4)
            end do
            do j = 0, 6
                write (label, '(a,i0,a,es8.1,a)') 'dataset chain: population of C', j, '+ at ', &
                    cfg%snapshot_times(k), ' s'
                call check_mc(trim(label), r%charge_fraction(k, j), max(r%charge_fraction_se(k, j), &
                    sqrt(pop(j)*(1 - pop(j))/r%markers)), pop(j), 0.0_dp, 3.0_dp)
            end do
        end do
        call check_ledger('dataset chain', r)

        ! rate arrays not indexed by the charge state from 0 are rejected
        deallocate (chain%ionisation, chain%recombination)
        allocate (chain%ionisation(1:7), chain%recombination(1:7))
        chain%ionisation = 1e-14_dp; chain%recombination = 1e-17_dp
        cfg%rates = chain
        call imp_run(cfg, bg, src, 1000, r)
        call check('rates indexed from charge 1: bad input', real(r%status, dp), &
            real(IMP_BAD_INPUT, dp), 0.0_dp)
    end subroutine charge_from_datasets

    ! Tables of k_j (T_e/50)^0.7 (n_e/1e19)^0.1 (or k_j when flat) on
    ! 1e17..1e21 m^-3 and the temperature range t_range, as an atomic-data
    ! reader would deliver them.
    subroutine data_rates(rates, s_j, a_j, t_range, flat)
        type(imp_rates_t), intent(out) :: rates
        real(dp), intent(in) :: s_j(0:), a_j(0:), t_range(2)
        logical, intent(in), optional :: flat
        type(atomic_provenance_t) :: p
        real(dp) :: tt(33), nn(5), y(33, 5), pt, pn
        integer :: i, j, status
        pt = 0.7_dp; pn = 0.1_dp
        if (present(flat)) then
            if (flat) then
                pt = 0; pn = 0
            end if
        end if
        tt = [(t_range(1)*(t_range(2)/t_range(1))**((i - 1)/32.0_dp), i = 1, 33)]
        nn = [(1.0e17_dp*10.0_dp**(i - 1), i = 1, 5)]
        p%process = 'test rate'; p%y_unit = 'm3/s'; p%second_unit = 'm-3'
        rates%kind = RATES_DATA
        allocate (rates%ionisation_data(0:size(s_j) - 1), rates%recombination_data(0:size(a_j) - 1))
        do j = 0, size(s_j) - 1
            do i = 1, 5
                y(:, i) = s_j(j)*(tt/50)**pt*(nn(i)/1e19_dp)**pn
            end do
            call atomic_table(rates%ionisation_data(j), ATOMIC_RATE, tt, nn, y, p, status)
            if (status /= ATOMIC_OK) error stop 'ionisation table'
            do i = 1, 5
                y(:, i) = a_j(j)*(tt/50)**pt*(nn(i)/1e19_dp)**pn
            end do
            call atomic_table(rates%recombination_data(j), ATOMIC_RATE, tt, nn, y, p, status)
            if (status /= ATOMIC_OK) error stop 'recombination table'
        end do
    end subroutine

    ! Right-hand side of the linear charge-state chain at n_e = 1e19.
    pure function chain_rhs(n, rates) result(d)
        real(dp), intent(in) :: n(0:6)
        type(imp_rates_t), intent(in) :: rates
        real(dp) :: d(0:6)
        real(dp), parameter :: ne = 1e19_dp
        integer :: i
        do i = 0, 6
            d(i) = -ne*(rates%ionisation(i) + rates%recombination(i))*n(i)
            if (i > 0) d(i) = d(i) + ne*rates%ionisation(i - 1)*n(i - 1)
            if (i < 6) d(i) = d(i) + ne*rates%recombination(i + 1)*n(i + 1)
        end do
    end function

    ! Prompt return of ions born from atoms near a wall, followed in the
    ! transport run: the field-free limit with B parallel to the wall, and
    ! the magnetic pre-sheath layer (Stangeby 2000, Eqs. 2.106-2.111,
    ! pp. 101-102) at a target inclined at psi = 80 degrees.
    subroutine prompt()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r, r_low
        real(dp), parameter :: pvals(3) = [0.1_dp, 1.0_dp, 10.0_dp]
        real(dp) :: omega, v0, f, se, phi, ge, gi, g, v_mps, width, field, v_ds, psi, e_mean, &
            e_lo, e_hi, se_e, e_line
        integer :: k, mode, i

        ! (1) B parallel to a side wall, no field: W atoms of 5 eV leave the
        ! wall along its normal, n_e S_0 = p e B/m_W, B = 2 T, and the W+ ion
        ! returns iff it is born within one gyro-diameter's reach v0/omega:
        ! f_prompt = 1 - exp(-p) (derived). Side walls carry no sheath, so
        ! the pre-sheath setting gives the same result; off gives none.
        v0 = sqrt(2*qe*5/(m_w*amu_si))
        omega = qe*2/(m_w*amu_si)
        do k = 1, 3
            do mode = PROMPT_OFF, PROMPT_PRESHEATH
                if (k /= 2 .and. mode /= PROMPT_FIELD_FREE) cycle
                call side_wall_slab(bg, cfg, src, pvals(k)*omega, v0)
                cfg%prompt = mode
                cfg%b_field = 2
                call imp_run(cfg, bg, src, 200000, r)
                if (r%status /= IMP_OK) error stop 'side-wall prompt run'
                f = r%deposited_prompt/r%launched
                if (mode == PROMPT_OFF) then
                    call check('no prompt return when not followed', f + 1, 1.0_dp, 0.0_dp)
                else
                    se = f*r%deposition_prompt_se(1, WALL_X_LOW)/max(r%deposition_prompt(1, WALL_X_LOW), &
                        tiny(1.0_dp))
                    call check_mc('engine prompt-return fraction, B parallel to the wall', f, se, &
                        1 - exp(-pvals(k)), 0.0_dp, 3.0_dp)
                end if
                call check_ledger('side-wall prompt return', r)
            end do
        end do

        ! (2) Energy along orbits in the pre-sheath layer: the field is
        ! conservative with potential energy m a0 min(y, L), so an ion born
        ! at height h with speed v reaches the wall with (1/2) m u^2 =
        ! (1/2) m v^2 + m a0 min(h, L), whatever its path (energy theorem;
        ! independent of the orbit formula). The field-free orbit agrees with
        ! the circle criterion of prompt_return.
        block
            type(rng_t) :: gr
            type(fortnum_status_t) :: rs
            real(dp) :: h, v(3), u(3), d(3), t_ret, a0, wl, om, n1, n3, worst, t2, d2(3), u2(3)
            logical :: back, back2
            integer :: nret, nagree
            call rng_seed(gr, 11_int64, rs)
            om = qe*2/(m_c*amu_si)
            wl = 4.6e-4_dp
            a0 = 0.5_dp*wl*om**2
            psi = 80*pi/180
            n1 = sin(psi); n3 = cos(psi)
            worst = 0; nret = 0
            do i = 1, 400
                call uniform_draw(gr, h); h = 2*wl*h
                call normal3(gr, v); v = v*sqrt(qe*5/(m_c*amu_si))
                call prompt_orbit(h, v, n1, n3, om, a0, wl, back, t_ret, u, d)
                if (.not. back) cycle
                nret = nret + 1
                worst = max(worst, abs(sum(u**2)/2 - (sum(v**2)/2 + a0*min(h, wl)))/(sum(v**2)/2 + a0*min(h, wl)))
            end do
            call check('orbits that return in the layer (some)', real(min(nret, 1), dp), 1.0_dp, 0.0_dp)
            call check('energy theorem on returned orbits', 1 + worst, 1.0_dp, 1e-9_dp)
            nagree = 0
            do i = 1, 400
                call uniform_draw(gr, h); h = 3*sqrt(qe*5/(m_c*amu_si))/om*h
                call normal3(gr, v); v = v*sqrt(qe*5/(m_c*amu_si))
                ! B parallel to the wall: normal e_y of prompt_return is e_1
                ! here, and e_2 = e_3 x e_1 = -e_x
                call prompt_return(h, v, om, back, t_ret)
                call prompt_orbit(h, [v(2), -v(1), v(3)], 1.0_dp, 0.0_dp, om, 0.0_dp, 0.0_dp, back2, t2, &
                    u2, d2)
                if ((back .eqv. back2) .and. abs(t2 - t_ret) <= 1e-9_dp*2*pi/om) nagree = nagree + 1
            end do
            call check('field-free orbit agrees with the circle criterion', real(nagree, dp), 400.0_dp, 0.0_dp)
        end block

        ! (3) Pre-sheath layer at a target inclined at psi = 80 degrees: C
        ! atoms at rest, uniform in height over the layer [0, L_MPS], are
        ! ionised to C+ in place. Every ion is accelerated into the wall
        ! within half a gyration (2 a0 sin^2 psi/omega^2 = 10 L_MPS for these
        ! inputs, derived from the orbit at rest), so all return promptly
        ! with energy e E h + e|V_DS|: uniform on [|V_DS|, |V_DS| + T_e
        ! |ln cos psi|], mean T_e (|ln cos psi|/2 + |drop| + ln cos psi), a
        ! standard error of T_e |ln cos psi|/sqrt(12 N) (uniform law), and
        ! a quarter of the impacts in each quarter of the range. Without the
        ! field an ion at rest stays on its point orbit: none returns.
        ! The high target with the mirrored population gives the same law.
        psi = 80*pi/180
        call sheath_floating(electron_mass_si/(m_d*amu_si), 1.0_dp, phi, ge, gi, g)
        call presheath_layer(20.0_dp, 20.0_dp, m_d*amu_si, 2.0_dp, qe, cos(psi), abs(phi), v_mps, width, &
            field, v_ds)
        call check('pre-sheath drop T_e ln cos psi at 80 degrees (Eq. 2.109)', v_mps/20, -1.751_dp, 1e-3_dp)
        call check('pre-sheath width c_s/omega_ci (Eq. 2.111)', width, &
            sqrt(qe*40/(m_d*amu_si))/(qe*2/(m_d*amu_si)), 1e-12_dp)
        e_mean = 20*(abs(log(cos(psi)))/2 + abs(phi) + log(cos(psi)))
        e_lo = 20*(abs(phi) + log(cos(psi))); e_hi = e_lo + 20*abs(log(cos(psi)))
        do mode = 1, 3
            call layer_line(bg, cfg, src, psi, abs(phi), width, mode == 3)
            cfg%prompt = merge(PROMPT_FIELD_FREE, PROMPT_PRESHEATH, mode == 1)
            cfg%impact_energy_edges = e_lo + (e_hi - e_lo)*[0.0_dp, 0.25_dp, 0.5_dp, 0.75_dp, 1.0_dp + 1e-9_dp]
            call imp_run(cfg, bg, src, 100000, r)
            if (r%status /= IMP_OK) error stop 'pre-sheath prompt run'
            call check_ledger('pre-sheath prompt return', r)
            if (mode == 1) then
                call check('ions at rest without field: none returns', r%deposited_prompt + 1, 1.0_dp, 0.0_dp)
                cycle
            end if
            k = merge(WALL_HIGH, WALL_LOW, mode == 3)
            call check('every ion in the layer returns promptly', r%deposited_prompt, r%launched, 1e-12_dp)
            se_e = 20*abs(log(cos(psi)))/sqrt(12*100000.0_dp)
            e_line = r%energy_flux(1, k)/(qe*r%impacts(1, k))
            call check_mc('mean prompt impact energy T_e(|ln cos psi|/2 + |drop| + ln cos psi)', &
                e_line, se_e, e_mean, 0.0_dp, 3.0_dp)
            do i = 1, 4
                call check_mc('quarter of the prompt impact-energy range', r%impact_energy_dist(i, 1, k), &
                    r%impact_energy_dist_se(i, 1, k), r%impacts(1, k)/4, 0.0_dp, 3.0_dp)
            end do
            if (mode == 2) r_low = r
            ! the same random numbers give the mirrored heights L_MPS - h at
            ! the high target, so the two means average to the exact mean
            if (mode == 3) call check('mirror: mean of high- and low-target energies', &
                (e_line + r_low%energy_flux(1, WALL_LOW)/(qe*r_low%impacts(1, WALL_LOW)))/2, e_mean, 1e-9_dp)
        end do
        ! Sputtered C atoms (Thompson spectrum with E_B = 7.4 eV, E_max = 100
        ! eV, cosine emission) from the same target, ionised at 1e7 /s (mean
        ! free path ~ 1 mm, a few L_MPS and C+ gyroradii): the prompt fraction
        ! with and without the layer, for both collision models (reported;
        ! the layer adds the ions it turns back within L_MPS)
        do mode = 1, 4
            call layer_line(bg, cfg, src, psi, abs(phi), width, .false.)
            cfg%rates%ionisation(0) = 1e7_dp/bg%density
            cfg%prompt = merge(PROMPT_FIELD_FREE, PROMPT_PRESHEATH, mod(mode, 2) == 1)
            cfg%force_model = merge(FORCE_FLUID, FORCE_KINETIC, mode <= 2)
            cfg%target_wall%e_bind = 7.4_dp; cfg%target_wall%self = .true.
            src(1)%wall = WALL_LOW; src(1)%zeta_width = 0
            src(1)%energy = ENERGY_THOMPSON; src(1)%e0 = 100; src(1)%direction = DIRECTION_COSINE
            call imp_run(cfg, bg, src, 20000, r)
            if (r%status /= IMP_OK) error stop 'sputtered prompt run'
            print '(a,a,a,f8.4,a,f8.4)', 'report prompt fraction of sputtered C, ', &
                trim(merge('fluid  ', 'kinetic', mode <= 2)), merge(' field-free ', ' pre-sheath ', &
                mod(mode, 2) == 1), r%deposited_prompt/r%launched, ' of deposited ', r%deposited/r%launched
            call check_ledger('sputtered prompt return', r)
        end do
        ! a pre-sheath drop larger than the floating drop leaves no Debye
        ! layer (Eq. 2.106): rejected (|ln cos 88 deg| = 3.35 > 2.84)
        call layer_line(bg, cfg, src, 88*pi/180, abs(phi), width, .false.)
        cfg%prompt = PROMPT_PRESHEATH
        call imp_run(cfg, bg, src, 1000, r)
        call check('pre-sheath drop beyond the floating drop rejected', real(r%status, dp), &
            real(IMP_BAD_INPUT, dp), 0.0_dp)

        ! (4) Ions that do not return continue from their guiding centre:
        ! W atoms of 5 eV from a point at x = 0.5 m in the middle of a 10 m
        ! line, isotropic, ionised at once (1e10 /s) to W+ only, B = 2 T, no
        ! cross-field transport. The guiding centre lies (v_y, -v_x)/omega
        ! from the birth point, so the ions' x has the mean 0.5 m and the
        ! variance <v_y^2>/omega^2 = v0^2/(3 omega^2) (derived), against
        ! none without prompt treatment. Both targets lie 5 m away: the
        ! largest Larmor radius over the distance to the farther wall is
        ! v0/(5 m omega) for a perpendicular birth velocity.
        do mode = PROMPT_OFF, PROMPT_FIELD_FREE
            call side_wall_slab(bg, cfg, src, 1e10_dp, v0)
            cfg%low_end = END_TARGET; cfg%high_end = END_TARGET
            cfg%x_low_side = SIDE_REFLECT
            cfg%prompt = mode; cfg%b_field = 2
            cfg%t_max = 2e-5_dp
            cfg%snapshot_times = [1e-5_dp]
            src(1)%wall = 0; src(1)%zeta = 5; src(1)%x = 0.5_dp
            src(1)%direction = DIRECTION_ISOTROPIC
            call imp_run(cfg, bg, src, 100000, r)
            if (r%status /= IMP_OK) error stop 'guiding-centre run'
            if (mode == PROMPT_OFF) then
                call check('birth x variance without prompt treatment', r%snapshot(1, 7) + 1, 1.0_dp, 1e-9_dp)
            else
                call check_mc('guiding centre: mean x', r%snapshot(1, 6), r%snapshot_se(1, 6), 0.5_dp, &
                    0.0_dp, 3.0_dp)
                call check_mc('guiding centre: x variance v0^2/(3 omega^2)', r%snapshot(1, 7), &
                    r%snapshot_se(1, 7), v0**2/(3*omega**2), 0.0_dp, 3.0_dp)
                call check('largest rho/d to the other wall', r%prompt_rho_ratio, v0/(5*omega), 1e-3_dp)
            end if
            call check_ledger('guiding-centre restart', r)
        end do
    end subroutine prompt

    ! Slab with a wall at x = 0 parallel to B (reflecting far side), W atoms
    ! of speed v0 launched along its normal, ionised at the rate s_rate (1/s)
    ! to W+ only; no reflection or sputtering.
    subroutine side_wall_slab(bg, cfg, src, s_rate, v0)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        real(dp), intent(in) :: s_rate, v0
        bg%length = 10; bg%two_targets = .false.; bg%density = 1e19_dp; bg%ti%value = 10
        cfg%z_nuclear = 74; cfg%m_z = m_w; cfg%m_i = m_d
        cfg%low_end = END_REFLECT; cfg%high_end = END_REFLECT
        cfg%cross_field = .true.; cfg%x_low = 0; cfg%x_high = 1
        cfg%x_low_side = SIDE_WALL; cfg%x_high_side = SIDE_REFLECT
        cfg%nbins = 1; cfg%nx_bins = 1
        cfg%t_max = 2e-4_dp
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:74), cfg%rates%recombination(0:74))
        cfg%rates%ionisation = 0; cfg%rates%recombination = 0
        cfg%rates%ionisation(0) = s_rate/bg%density
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = WALL_X_LOW; src(1)%zeta = 0
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 0.5_dp*m_w*amu_si*v0**2/qe
        src(1)%direction = DIRECTION_NORMAL
    end subroutine

    ! Line of 1 m with one target inclined at psi (the high one if high),
    ! T_e = T_i = 20 eV, n = 1e19, D+, B = 2 T, floating drop |drop| T_e; C
    ! atoms at rest, uniform over the pre-sheath layer of normal width
    ! width, ionised at 1e6 /s to C+ only; no reflection or sputtering.
    subroutine layer_line(bg, cfg, src, psi, drop, width, high)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        real(dp), intent(in) :: psi, drop, width
        logical, intent(in) :: high
        bg%length = 1; bg%two_targets = .false.; bg%density = 1e19_dp; bg%ti%value = 20
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%psi = psi
        cfg%low_end = merge(END_REFLECT, END_TARGET, high)
        cfg%high_end = merge(END_TARGET, END_REFLECT, high)
        cfg%sheath_drop = drop
        cfg%b_field = 2
        cfg%nbins = 10
        cfg%t_max = 1e-3_dp
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:6), cfg%rates%recombination(0:6))
        cfg%rates%ionisation = 0; cfg%rates%recombination = 0
        cfg%rates%ionisation(0) = 1e6_dp/bg%density
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = 0
        src(1)%zeta_width = width/cos(psi)
        src(1)%zeta = merge(bg%length - src(1)%zeta_width, 0.0_dp, high)
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 0
    end subroutine

    subroutine uniform_draw(gr, u)
        type(rng_t), intent(inout) :: gr
        real(dp), intent(out) :: u
        call rng_uniform(gr, u)
    end subroutine

    subroutine normal3(gr, v)
        type(rng_t), intent(inout) :: gr
        real(dp), intent(out) :: v(3)
        integer :: j
        do j = 1, 3
            call rng_normal(gr, v(j))
        end do
    end subroutine

    ! Wall interaction: prompt return, self-sputtering amplification, and
    ! the ledger and erosion balances of a slab with all wall processes.
    subroutine wall()
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src(1)
        type(imp_result_t) :: r
        real(dp) :: f, se, omega, v0, total, total_se, area_sum
        real(dp), parameter :: pvals(3) = [0.1_dp, 1.0_dp, 10.0_dp], ys(2) = [0.5_dp, 0.9_dp]
        integer :: k, st

        ! Prompt return with B parallel to the wall, no field: W+ from W0
        ! (5 eV, along the normal), B = 2 T; n_e S_0 = p Z e B/m_z gives
        ! f_prompt = 1 - exp(-p) (derived)
        v0 = sqrt(2*qe*5/(m_w*amu_si))
        omega = qe*2/(m_w*amu_si)
        do k = 1, 3
            call imp_prompt_fraction(1.0_dp, m_w, 2.0_dp, v0, pvals(k)*omega, 1000000, 7_int64, f, se)
            call check_mc('prompt-return fraction', f, se, 1 - exp(-pvals(k)), 0.0_dp, 3.0_dp)
        end do

        ! Self-sputtering amplification: every atom is ionised next to the
        ! target and swept back by the flow (R_N = 0, constant yield Y_s):
        ! the gross source is Y_p Gamma/(1 - Y_s) for a primary rate Y_p Gamma = 1
        do k = 1, 2
            call self_sputtering_line(bg, cfg, src, ys(k))
            call imp_run(cfg, bg, src, 20000, r)
            total = r%launched + r%gross_impurity(1, WALL_LOW)
            total_se = r%gross_impurity_se(1, WALL_LOW)
            call check_mc('gross source Y_p Gamma/(1 - Y_s)', total, total_se, 1/(1 - ys(k)), 0.0_dp, 3.0_dp)
            call check('no leakage', r%leaked(LEAK_HIGH) + 1, 1.0_dp, 0.0_dp)
            ! everything returns and sticks: deposition per m^2 of target
            ! (1/cos psi = 1 per unit flux-tube cross-section) = gross source
            call check_mc('deposition = gross source', r%deposition(1, WALL_LOW), &
                r%deposition_se(1, WALL_LOW), 1/(1 - ys(k)), 0.0_dp, 3.0_dp)
            call check_ledger('self-sputtering', r)
            st = r%status
            call check('steady state found', real(st, dp), real(IMP_OK, dp), 0.0_dp)
        end do
        do k = 1, 2
            call self_sputtering_line(bg, cfg, src, merge(1.0_dp, 1.2_dp, k == 1))
            cfg%max_generation = 40
            call imp_run(cfg, bg, src, 200, r)
            call check('no steady state for Y_s >= 1', real(r%status, dp), real(IMP_NO_STEADY_STATE, dp), 0.0_dp)
            call check_ledger('runaway', r)
        end do
        ! with reflection every impact continues the parent and adds a child,
        ! so a runaway cascade is a tree that grows by 1 + R_N per
        ! generation; it is reported at the generation limit, not explored
        call self_sputtering_line(bg, cfg, src, 1.2_dp)
        cfg%target_wall%reflection = WALL_DATA_CONSTANT
        cfg%target_wall%r_n = 0.5_dp; cfg%target_wall%r_e = 0.3_dp
        call imp_run(cfg, bg, src, 2000, r)
        call check('no steady state for Y_s >= 1 with reflection', real(r%status, dp), &
            real(IMP_NO_STEADY_STATE, dp), 0.0_dp)
        call check_ledger('runaway with reflection', r)

        ! Gross erosion by background ions through the target source: D+,
        ! T_e = 30 eV, T_i = 25 eV, n_se = n_e/2 = 0.5e19, floating sheath,
        ! constant Y = 0.01: 2.6e21 m^-2 s^-1 (Stangeby 2000, solution 3.7)
        block
            type(atomic_provenance_t) :: pv
            real(dp) :: phi, ge, gi, g, cs
            integer :: st2
            call self_sputtering_line(bg, cfg, src, 0.0_dp)
            cfg%target_wall%yield = WALL_DATA_NONE
            bg%ti%value = 25; bg%te_equals_ti = .false.; bg%te%value = 30
            call sheath_floating(electron_mass_si/(m_d*amu_si), 25.0_dp/30.0_dp, phi, ge, gi, g)
            cfg%sheath_drop = phi
            pv%process = 'constant yield'; pv%y_unit = '1'
            src(1)%kind = SOURCE_TARGET_SPUTTER
            call atomic_table(src(1)%yield, ATOMIC_YIELD, [1.0_dp, 10.0_dp, 1.0e2_dp, 1.0e3_dp, 1.0e4_dp], &
                [1.0_dp], reshape([0.01_dp, 0.01_dp, 0.01_dp, 0.01_dp, 0.01_dp], [5, 1]), pv, st2)
            if (st2 /= ATOMIC_OK) error stop 'constant yield table'
            cs = sqrt(qe*55/(m_d*amu_si))
            src(1)%flux = 0.5e19_dp*cs
            call imp_run(cfg, bg, src, 1000, r)
            if (r%status /= IMP_OK) error stop 'target source run'
            call check('gross removal by D+ at the floating target', r%gross_background(1, WALL_LOW), &
                2.6e21_dp, 0.02_dp)
            call check_ledger('target source', r)
        end block

        ! Impact distributions: atoms of 5 eV leave the low target with the
        ! cosine distribution (Stangeby 2000, p. 124) and, without
        ! ionisation, hit the high target of a line with B along the normal
        ! at the same angle, so the fraction of impacts with cos theta in
        ! [a, b] is b^2 - a^2 and every impact lies in the 5 eV bin.
        block
            type(imp_background_t) :: bl
            type(imp_config_t) :: cl
            type(imp_source_t) :: sl(1)
            type(imp_result_t) :: rl
            integer :: i
            bl%length = 1; bl%two_targets = .true.; bl%ti%value = 10
            cl%z_nuclear = 6; cl%m_z = m_c; cl%m_i = m_d
            cl%nbins = 4
            cl%impact_energy_edges = [0.0_dp, 4.0_dp, 6.0_dp, 100.0_dp]
            cl%impact_cos_bins = 5
            sl(1)%kind = SOURCE_NEUTRAL; sl(1)%wall = WALL_LOW
            sl(1)%energy = ENERGY_MONO; sl(1)%e0 = 5; sl(1)%direction = DIRECTION_COSINE
            call imp_run(cl, bl, sl, 40000, rl)
            if (rl%status /= IMP_OK) error stop 'impact distribution run'
            call check('all impacts in the 5 eV bin', rl%impact_energy_dist(2, 1, WALL_HIGH), &
                rl%impacts(1, WALL_HIGH), 1e-12_dp)
            do i = 1, 5
                call check_mc('cos theta bin of the cosine emission', rl%impact_cos_dist(i, 1, WALL_HIGH), &
                    rl%impact_cos_dist_se(i, 1, WALL_HIGH), rl%impacts(1, WALL_HIGH)*(i**2 - (i - 1)**2)/25.0_dp, &
                    0.0_dp, 3.0_dp)
            end do
            call check_ledger('impact distributions', rl)
        end block

        ! Flux-weighted Maxwellian impact energy (x e^-x in x = E/T_i, mean
        ! 2 kT_i, shifted by e|dphi|; Stangeby 2000, p. 97): D+ on carbon at
        ! T_i = T_e = 5 eV, where the mean impact energy 2T_i + 2.84 T_e = 24.2
        ! eV lies below E_th = 30 eV (Table 3.2) and the tail alone sputters
        ! (p. 118, item (a)). The Gauss-Laguerre average is compared with a
        ! composite Simpson integral of x e^-x Y over 0 <= x <= 60; sampled
        ! tail energies with the conditional mean (x0^2 + 2 x0 + 2)/(1 + x0)
        ! (derived from the antiderivative in the generator); the Monte Carlo
        ! with its gross erosion and its launched weight.
        block
            type(atomic_data_t) :: ydc
            type(rng_t) :: gr
            type(fortnum_status_t) :: rs
            real(dp) :: phi, ge, gi, g, shift, yeff, x0, tail, ysim, xx, y, d1, d2, sw, sw2, sx, sx2, &
                hx, ymean, e0
            integer :: st2, i, n
            call self_sputtering_line(bg, cfg, src, 0.0_dp)
            cfg%target_wall%yield = WALL_DATA_NONE
            bg%ti%value = 5
            call sheath_floating(electron_mass_si/(m_d*amu_si), 1.0_dp, phi, ge, gi, g)
            cfg%sheath_drop = phi
            cfg%impact_energy = IMPACT_FLUX_MAXWELL
            shift = abs(phi)*5
            call bohdansky(ydc, 'D', 'C', st2)
            call flux_maxwell_yield(ydc, 5.0_dp, shift, yeff, x0, tail, st2)
            call check('flux Maxwellian yield status', real(st2, dp) + 1, 1.0_dp, 0.0_dp)
            n = 200000
            hx = 60.0_dp/n
            ysim = 0
            do i = 0, n
                xx = i*hx
                call atomic_eval(ydc, 5*xx + shift, 0.0_dp, y, d1, d2, st2)
                ysim = ysim + merge(1.0_dp, merge(4.0_dp, 2.0_dp, mod(i, 2) == 1), i == 0 .or. i == n)* &
                    xx*exp(-xx)*y
            end do
            ysim = ysim*hx/3
            call check('flux-Maxwellian yield against Simpson', yeff, ysim, 1e-6_dp)
            call impact_energy(5.0_dp, 5.0_dp, -abs(phi), 1.0_dp, e0)
            call atomic_eval(ydc, e0, 0.0_dp, ymean, d1, d2, st2)
            call check('no yield at the mean impact energy', ymean + 1, 1.0_dp, 0.0_dp)
            print '(a,es12.4,a,es12.4)', 'report flux-Maxwellian yield ', yeff, ', tail fraction ', tail
            if (.not. yeff > 0) call check('tail yield positive', yeff, 1.0_dp, 0.0_dp)
            ! sampled tail: conditional mean and mean launch weight Y S/Y_eff
            call rng_seed(gr, 7_int64, rs)
            n = 100000
            sw = 0; sw2 = 0; sx = 0; sx2 = 0
            do i = 1, n
                call sample_flux_maxwell_tail(gr, x0, xx)
                sx = sx + xx; sx2 = sx2 + xx**2
                call atomic_eval(ydc, 5*xx + shift, 0.0_dp, y, d1, d2, st2)
                sw = sw + y*tail/yeff; sw2 = sw2 + (y*tail/yeff)**2
            end do
            call check_mc('sampled tail mean', sx/n, sqrt((sx2/n - (sx/n)**2)/n), &
                (x0**2 + 2*x0 + 2)/(1 + x0), 0.0_dp, 3.0_dp)
            call check_mc('mean launch weight', sw/n, sqrt((sw2/n - (sw/n)**2)/n), 1.0_dp, 0.0_dp, 3.0_dp)
            src(1)%kind = SOURCE_TARGET_SPUTTER
            src(1)%yield = ydc
            src(1)%flux = 1e22_dp
            call imp_run(cfg, bg, src, 20000, r)
            if (r%status /= IMP_OK) error stop 'flux-Maxwellian target source run'
            call check('option echoed', real(r%impact_energy, dp), real(IMPACT_FLUX_MAXWELL, dp), 0.0_dp)
            call check('gross removal with the flux-Maxwellian yield', r%gross_background(1, WALL_LOW), &
                1e22_dp*yeff, 1e-12_dp)
            call check_mc('launched with sampled impact energies', r%launched, &
                1e22_dp*yeff*sqrt((sw2/n - (sw/n)**2)/20000), 1e22_dp*yeff, 0.0_dp, 3.0_dp)
            call check_ledger('flux-Maxwellian target source', r)
        end block

        ! Mirror symmetry: a two-target line with flow to both targets and a
        ! temperature rising upstream; a source at s = 3 m from either target
        ! gives mirrored profiles and swapped target loads
        block
            type(imp_result_t) :: r1, r2
            real(dp) :: dmax
            integer :: i, n
            call mirror_line(bg, cfg, src)
            src(1)%zeta = 3
            call imp_run(cfg, bg, src, 20000, r1)
            src(1)%zeta = bg%length - 3
            call imp_run(cfg, bg, src, 20000, r2)
            n = cfg%nbins
            dmax = 0
            do i = 1, n
                dmax = max(dmax, abs(r1%density(i, 1, 4) - r2%density(n + 1 - i, 1, 4))/ &
                    sqrt(r1%density_se(i, 1, 4)**2 + r2%density_se(n + 1 - i, 1, 4)**2 + tiny(1.0_dp)))
            end do
            print '(a,f6.2,a)', 'mirror symmetry: largest profile difference ', dmax, ' standard errors'
            call check('mirror symmetry of the profile (< 4.5 s.e. over 40 bins)', min(dmax, 4.5_dp), dmax, 0.0_dp)
            call check('mirror symmetry of the target load', r1%deposition(1, WALL_LOW), &
                r2%deposition(1, WALL_HIGH), 1e-12_dp)
        end block

        ! Slab with every wall process: D+ sputters a carbon target (three-
        ! parameter fit, Table 3.2), atoms ionise and recombine, ions diffuse
        ! across B to a side wall and an open boundary, impacts reflect
        ! (R_N = 0.2) and self-sputter (C -> C fit); the ledger and the
        ! per-element balances close to rounding.
        call slab_all_processes(bg, cfg, src)
        call imp_run(cfg, bg, src, 20000, r)
        call check_ledger('slab with all wall processes', r)
        ! Effect of data uncertainty: the three-parameter yields carry the
        ! factor 2 of Stangeby (2000), p. 119; the constant reflection none.
        ! Gross erosion by background ions and the launched rate scale with
        ! the yield exactly; runs with unit factors repeat the nominal run.
        block
            type(imp_data_effect_t) :: eff
            call imp_data_effect(cfg, bg, src, 20000, eff)
            call check('yield uncertainty factor', eff%yield_factor, 2.0_dp, 0.0_dp)
            call check('reflection uncertainty factor', eff%reflection_factor, 1.0_dp, 0.0_dp)
            call check('gross erosion by D+, yield x 2', sum(eff%yield_high%gross_background), &
                2*sum(r%gross_background), 1e-12_dp)
            call check('gross erosion by D+, yield / 2', sum(eff%yield_low%gross_background), &
                sum(r%gross_background)/2, 1e-12_dp)
            call check('launched, yield x 2', eff%yield_high%launched, 2*r%launched, 1e-12_dp)
            call check('unit factor repeats the run: deposition', sum(eff%reflection_high%deposition), &
                sum(r%deposition), 0.0_dp)
            call check('unit factor repeats the run: leakage', sum(eff%reflection_low%leaked), &
                sum(r%leaked), 0.0_dp)
            print '(a,3es11.3)', 'report gross erosion by impurities, yield / 2, 1, x 2: ', &
                sum(eff%yield_low%gross_impurity), sum(r%gross_impurity), sum(eff%yield_high%gross_impurity)
            print '(a,3es11.3)', 'report leaked at x low, yield / 2, 1, x 2: ', &
                eff%yield_low%leaked(LEAK_X_LOW), r%leaked(LEAK_X_LOW), eff%yield_high%leaked(LEAK_X_LOW)
            call check_ledger('data effect, yield x 2', eff%yield_high)
        end block
        area_sum = sum(r%deposition(:, WALL_LOW:WALL_HIGH))*(cfg%x_high - cfg%x_low)/cfg%nx_bins/cos(cfg%psi) &
            + sum(r%deposition(1, WALL_X_LOW:WALL_X_HIGH))*bg%length
        call check('deposition per element sums to the ledger', area_sum, r%deposited, 1e-12_dp)
        call check('net erosion = gross - deposition', sum(r%net_erosion), &
            sum(r%gross_background + r%gross_impurity - r%deposition), 1e-12_dp)
        print '(a,es11.3,a,es11.3,a,es11.3)', 'report low target: gross by D+ ', &
            r%gross_background(1, WALL_LOW), ', by C ', sum(r%gross_impurity(:, WALL_LOW))/cfg%nx_bins, &
            ', deposition ', sum(r%deposition(:, WALL_LOW))/cfg%nx_bins
        print '(a,5es11.3)', 'report leaked (low, high, x low, x high, volume): ', r%leaked
        print '(a,es11.3,a,es11.3)', 'report reflections ', r%reflections, ', sputtered ', r%sputtered
    end subroutine wall

    subroutine self_sputtering_line(bg, cfg, src, ys)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        real(dp), intent(in) :: ys
        bg%length = 2; bg%two_targets = .false.
        bg%density = 1e19_dp; bg%ti%value = 20
        bg%v0 = -5e4_dp
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%low_end = END_TARGET; cfg%high_end = END_TARGET
        cfg%nbins = 10
        cfg%t_max = 1
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:6), cfg%rates%recombination(0:6))
        cfg%rates%ionisation = 0; cfg%rates%recombination = 0
        cfg%rates%ionisation(0) = 1e-11_dp
        cfg%target_wall%yield = WALL_DATA_CONSTANT
        cfg%target_wall%y = ys
        cfg%target_wall%e_bind = 7.4_dp
        cfg%target_wall%m_impurity = m_c; cfg%target_wall%m_wall = m_c
        cfg%weight_floor = 1e-4_dp
        src(1)%kind = SOURCE_NEUTRAL; src(1)%wall = WALL_LOW
        src(1)%energy = ENERGY_MONO; src(1)%e0 = 5; src(1)%direction = DIRECTION_NORMAL
        src(1)%rate = 1
    end subroutine

    subroutine mirror_line(bg, cfg, src)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        bg%length = 20; bg%two_targets = .true.
        bg%density = 1e19_dp
        bg%ti%kind = PROFILE_LINEAR; bg%ti%value = 20; bg%ti%gradient = 2; bg%ti%s0 = 1; bg%ti%s1 = 10
        bg%v0 = -1e4_dp; bg%s_v = 5; bg%e0 = -20; bg%s_e = 5
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%nbins = 40
        cfg%t_max = 1
        src(1)%kind = SOURCE_ION; src(1)%charge = 4
        src(1)%energy = ENERGY_MAXWELL; src(1)%temperature = 20
    end subroutine

    subroutine slab_all_processes(bg, cfg, src)
        type(imp_background_t), intent(out) :: bg
        type(imp_config_t), intent(out) :: cfg
        type(imp_source_t), intent(out) :: src(1)
        real(dp) :: phi, ge, gi, g
        integer :: st
        bg%length = 20; bg%two_targets = .true.
        bg%density = 1e19_dp
        bg%ti%kind = PROFILE_CONDUCTION; bg%ti%value = 20; bg%ti%q = 5e7_dp
        bg%v0 = -3e4_dp; bg%s_v = 2
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%psi = 80*pi/180
        cfg%cross_field = .true.
        cfg%x_low = 0; cfg%x_high = 0.05_dp; cfg%nx_bins = 5
        cfg%x_low_side = SIDE_OPEN; cfg%x_high_side = SIDE_WALL
        cfg%d_perp = 1
        cfg%nbins = 40
        cfg%t_max = 1
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:6), cfg%rates%recombination(0:6))
        cfg%rates%ionisation = [1e-13_dp, 3e-14_dp, 1e-14_dp, 3e-15_dp, 1e-16_dp, 1e-17_dp, 0.0_dp]
        cfg%rates%recombination = [0.0_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp]
        call sheath_floating(electron_mass_si/(m_d*amu_si), 1.0_dp, phi, ge, gi, g)
        cfg%sheath_drop = phi
        cfg%target_wall%reflection = WALL_DATA_CONSTANT
        cfg%target_wall%r_n = 0.2_dp; cfg%target_wall%r_e = 0.1_dp
        cfg%target_wall%yield = WALL_DATA_SET
        call bohdansky(cfg%target_wall%y_data, 'C', 'C', st)
        cfg%target_wall%e_bind = 7.4_dp
        cfg%target_wall%m_impurity = m_c; cfg%target_wall%m_wall = m_c
        cfg%side_wall = cfg%target_wall
        src(1)%kind = SOURCE_TARGET_SPUTTER; src(1)%wall = WALL_LOW
        src(1)%x = 0; src(1)%x_width = 0.05_dp
        src(1)%flux = 1e23_dp*cos(cfg%psi)
        src(1)%m_projectile = m_d
        call bohdansky(src(1)%yield, 'D', 'C', st)
    end subroutine



    ! Fluid force coefficients, collision times, thresholds, sheath and
    ! pre-sheath drops, retention estimates.
    subroutine coefficients()
        real(dp) :: mu, ae, bi, ts, tp, tt, gam, eth, emax, phi, ge, gi, g, e0, cs, drop, width
        real(dp) :: lam, gl, nt, coef, tl, tz(3), tbar, tau_t, tau_iz
        real(dp), parameter :: t10(6, 2) = reshape([22.5_dp, 5.63_dp, 2.50_dp, 1.41_dp, 0.90_dp, &
            0.63_dp, 12.7_dp, 3.18_dp, 1.41_dp, 0.79_dp, 0.51_dp, 0.35_dp], [6, 2])
        integer :: z, k

        ! Stangeby (2000), Eqs. 6.27-6.29: C4+ in D+; beta_i = 32.8 printed
        ! p. 315, 32.76 recomputed; mu -> 1 limit 15 sqrt(2)/8 Z^2.
        call impurity_force_coefficients(4.0_dp, m_c, m_d, mu, ae, bi)
        call check('beta_i C4+ in D+', bi, 32.76_dp, 1e-3_dp)
        call check('alpha_e C4+', ae, 11.36_dp, 1e-3_dp)
        call impurity_force_coefficients(4.0_dp, 12.0_dp, 2.0_dp, mu, ae, bi)
        call check('beta_i (m 12, 2)', bi, 32.82_dp, 1e-3_dp)
        call impurity_force_coefficients(1.0_dp, 1.0e12_dp, 1.0_dp, mu, ae, bi)
        call check('beta_i/Z^2 for mu -> 1', bi, 15*sqrt(2.0_dp)/8, 1e-3_dp)

        ! Eq. 6.35: C4+, D+, n = 1e19, T = 50 eV: 15.75 us (16 printed, p. 316).
        ! The recomputed values of this block reproduce with m_z = 12 and
        ! m_i = 2 amu, the masses of the book's examples.
        call impurity_collision_times(12.0_dp, 2.0_dp, 50.0_dp, 50.0_dp, 1.0e19_dp, 4.0_dp, 15.0_dp, ts, tp, tt)
        call check('tau_s', ts, 15.75e-6_dp, 1e-3_dp)
        ! Friction of a Maxwellian on another one of the same temperature: the slowing down of ions
        ! of the speed v falls as (erf(x) - 2 x exp(-x^2)/sqrt(pi))/x^3, x = v/v_th of the field,
        ! and counts with v^2.
        do k = 1, 3
            lam = 12/6.0_dp**(k - 1)
            call impurity_collision_times(lam, 2.0_dp, 50.0_dp, 50.0_dp, 1.0e19_dp, 4.0_dp, 15.0_dp, ts, tp, tt)
            call impurity_friction_time(lam, 2.0_dp, 50.0_dp, 1.0e19_dp, 4.0_dp, 15.0_dp, tp)
            gl = 0; nt = 0
            do z = 1, 4000
                e0 = (z - 0.5_dp)*2e-3_dp
                cs = e0*sqrt(2/lam)
                coef = e0**4*exp(-e0**2)
                nt = nt + coef
                gl = gl + coef*0.75_dp*sqrt(pi)*(erf(cs) - 2*cs*exp(-cs**2)/sqrt(pi))/cs**3
            end do
            call check('tau_s over the friction time of a Maxwellian', ts/tp, gl/nt, 1e-5_dp)
        end do
        ! Eqs. 6.35, 6.97 for C1+..C6+ at 10 eV, n = 1e19 (recomputed values
        ! to three digits; tolerance half a unit of the last digit)
        do z = 1, 6
            call impurity_collision_times(12.0_dp, 2.0_dp, 10.0_dp, 10.0_dp, 1.0e19_dp, real(z, dp), 15.0_dp, &
                ts, tp, tt)
            ! listed to one decimal above 10 us and two decimals below
            call check('tau_s(10 eV)', ts*1e6_dp, t10(z, 1), &
                max(1e-3_dp, 0.5_dp*merge(0.1_dp, 0.01_dp, t10(z, 1) >= 10)/t10(z, 1)))
            call check('tau_T(10 eV)', tt*1e6_dp, t10(z, 2), &
                max(1e-3_dp, 0.5_dp*merge(0.1_dp, 0.01_dp, t10(z, 2) >= 10)/t10(z, 2)))
        end do
        call impurity_collision_times(12.0_dp, 2.0_dp, 100.0_dp, 100.0_dp, 1.0e19_dp, 1.0_dp, 15.0_dp, ts, tp, tt)
        call check('tau_s(C+, 100 eV)', ts*1e6_dp, 713.0_dp, 0.5_dp/713)
        call check('tau_T(C+, 100 eV)', tt*1e6_dp, 402.0_dp, 0.5_dp/402)

        ! Eq. 6.98 (Problem 6.13(c)): C3+, T_z0 = 5 eV, T_i = 100 eV, tau_T =
        ! 45 us (printed), tau_iz = 330 us. The formula values 65.1, 87.1,
        ! 95.3 and the lifetime mean 87.1 eV.
        tau_t = 45e-6_dp; tau_iz = 330e-6_dp
        tz = [(100 - 95*exp(-real(k, dp)), k = 1, 3)]
        call check('T_z(tau_T)', tz(1), 65.1_dp, 0.5_dp/65.1_dp)
        call check('T_z(2 tau_T)', tz(2), 87.1_dp, 0.5_dp/87.1_dp)
        call check('T_z(3 tau_T)', tz(3), 95.3_dp, 0.5_dp/95.3_dp)
        tbar = 100 + 95*(tau_t/tau_iz)*(exp(-tau_iz/tau_t) - 1)
        call check('lifetime mean T_z', tbar, 87.1_dp, 0.5_dp/87.1_dp)
        call impurity_collision_times(m_c, m_d, 100.0_dp, 100.0_dp, 1.0e19_dp, 3.0_dp, 15.0_dp, ts, tp, tt)
        call check('tau_T (45 us printed)', tt*1e6_dp, 45.0_dp, 0.5_dp/45)

        ! Eqs. 3.6-3.8: thresholds printed p. 118 and in solution 3.5, p. 695
        ! (37, 418, 42; 30, 37, 216 eV), recomputed from Eq. 3.8 with the
        ! rounded E_B of p. 117: 36.3, 415, 42.3; 29.6, 37.0, 214 eV
        call sputter_kinematics(m_h, m_c, 7.4_dp, 0.0_dp, gam, eth, emax)
        call check('E_th H->C', eth, 36.3_dp, 0.02_dp)
        call sputter_kinematics(m_h, m_w, 8.8_dp, 0.0_dp, gam, eth, emax)
        call check('E_th H->W', eth, 415.0_dp, 0.02_dp)
        call sputter_kinematics(m_o, m_w, 8.8_dp, 0.0_dp, gam, eth, emax)
        call check('E_th O->W', eth, 42.3_dp, 0.02_dp)
        call sputter_kinematics(m_d, m_c, 7.4_dp, 0.0_dp, gam, eth, emax)
        call check('E_th D->C', eth, 29.6_dp, 0.02_dp)
        call sputter_kinematics(m_d, m_fe, 4.3_dp, 0.0_dp, gam, eth, emax)
        call check('E_th D->Fe', eth, 37.0_dp, 0.02_dp)
        call sputter_kinematics(m_d, m_w, 8.8_dp, 0.0_dp, gam, eth, emax)
        call check('E_th D->W', eth, 214.0_dp, 0.02_dp)
        call check('E_th D->W against the print', eth, 216.0_dp, 0.02_dp)

        ! Eq. 2.60 and p. 97 (solution 3.7, p. 695): D+, T_e = 30 eV, T_i =
        ! 25 eV: V_sf = -86.5 V, E_0 = 136.5 eV, n_se = n_e/2, carbon removal
        ! at Y = 0.01: 2.6e21 m^-2 s^-1.
        ! sheath_floating returns the magnitude e|dphi|/T_e of the drop
        call sheath_floating(electron_mass_si/(m_d*amu_si), 25.0_dp/30.0_dp, phi, ge, gi, g)
        call check('V_sf (V)', -phi*30, -86.5_dp, 0.02_dp)
        call impact_energy(25.0_dp, 30.0_dp, -phi, 1.0_dp, e0)
        call check('E_0 (eV)', e0, 136.5_dp, 0.02_dp)
        cs = sqrt(qe*55/(m_d*amu_si))
        call check('Gamma_se', 0.5e19_dp*cs, 2.57e23_dp, 0.02_dp)
        call check('gross removal', 0.01_dp*0.5e19_dp*cs, 2.6e21_dp, 0.02_dp)

        ! Eq. 2.109: psi = 80 deg, -1.75 printed, -1.751 recomputed
        call magnetic_presheath(cos(80*pi/180), 1.0_dp, 1.0_dp, drop, width)
        call check('eV_MPS/kT_e', drop, -1.751_dp, 1e-3_dp)

        ! Problem 6.11 chain (Eqs. 6.65, 6.84): T_u/T_t = 10, beta = 32.8,
        ! L = 50 m, ds = 1 m, ds/lambda_t = 10, n_t = 1e19, T_t = 50 eV,
        ! Y = 0.03, tau_perp = 1e-2 s; recomputed 2.69e-3, 2.08e22, 5.6e19, 1.1e16
        call leakage_estimate(32.8_dp, 10.0_dp, 0.1_dp, 50.0_dp, 1.0_dp, gl)
        call check('normalised leakage', gl, 2.69e-3_dp, 0.02_dp)
        cs = sqrt(2*qe*50/(m_d*amu_si))
        call check('Gamma_in = Y n_t c_st', 0.03_dp*1e19_dp*cs, 2.08e22_dp, 0.02_dp)
        call check('Gamma_leak', gl*0.03_dp*1e19_dp*cs, 5.6e19_dp, 0.02_dp)
        call trapped_density(gl*0.03_dp*1e19_dp*cs, 1e-2_dp, 50.0_dp, nt)
        call check('n_trap', nt, 1.1e16_dp, 0.02_dp)
        call roth_fussmann_length(50.0_dp, 15.75e-6_dp, m_c*amu_si, cs, qe, lam)
        call check('lambda_t (Eq. 6.70)', lam, 0.0915_dp, 0.5e-4_dp/0.0915_dp + 1e-3_dp)
        call leakage_temperature(1.0_dp, 1.0e20_dp, 4.0_dp, coef, tl)
        call check('T_t^leak (Eqs. 6.85-6.86), n_t = 1e20', tl, 153.0_dp, 0.5_dp/153)
    end subroutine coefficients

    ! Yield and reflection fits, the sputtered-atom distributions and
    ! read-back of tabulated data.
    subroutine sputtering()
        type(atomic_data_t) :: d
        real(dp) :: y, d1, d2, norm, mean, e, s, s2, c, c2, rn, re, eps
        real(dp), parameter :: energies(3) = [100.0_dp, 300.0_dp, 1000.0_dp]
        type(rng_t) :: g
        type(fortnum_status_t) :: fst
        integer :: k, st, n
        character(2), parameter :: proj(5) = ['D ', 'W ', 'D ', 'C ', 'D '], targ(5) = ['W ', 'W ', &
            'C ', 'C ', 'Be']
        ! Stangeby (2000) Eq. 3.9 with Table 3.2, recomputed values to four
        ! digits (W -> W at 100 eV: 1.4246e-2), 1e-3 on the evaluation
        real(dp), parameter :: ybo(3, 5) = reshape([0.0_dp, 7.306e-5_dp, 2.713e-3_dp, &
            1.4246e-2_dp, 0.3069_dp, 0.9886_dp, 1.091e-2_dp, 2.472e-2_dp, 2.357e-2_dp, &
            5.564e-2_dp, 0.2661_dp, 0.4793_dp, 8.109e-2_dp, 9.060e-2_dp, 6.339e-2_dp], [3, 5])
        ! Yamamura and Tawara (1996) Eq. 15 with Table I (Eq. 21 coefficient
        ! 84.78 eV A^2 as in the worked example, p. 156), recomputed values
        ! to four digits, 1e-3 on the evaluation
        real(dp), parameter :: yyt(3, 5) = reshape([0.0_dp, 8.850e-5_dp, 3.330e-3_dp, &
            1.242e-2_dp, 0.2513_dp, 1.033_dp, 1.024e-2_dp, 2.445e-2_dp, 2.409e-2_dp, &
            4.008e-2_dp, 5.264e-2_dp, 3.774e-2_dp, 0.1001_dp, 0.2665_dp, 0.4066_dp], [3, 5])
        real(dp), parameter :: zp(5) = [1.0_dp, 74.0_dp, 1.0_dp, 4.0_dp, 4.0_dp], &
            mp(5) = [m_d, m_w, m_d, m_d, m_be]
        character(2), parameter :: yproj(5) = ['D ', 'W ', 'D ', 'D ', 'Be'], &
            ytarg(5) = ['W ', 'W ', 'C ', 'Be', 'Be']
        real(dp), parameter :: ym2(5) = [m_w, m_w, m_c, m_be, m_be], yz1(5) = [1.0_dp, 74.0_dp, &
            1.0_dp, 1.0_dp, 4.0_dp]

        do k = 1, 5
            call bohdansky(d, proj(k), targ(k), st)
            if (st /= ATOMIC_OK) error stop 'Table 3.2 pair missing'
            do n = 1, 3
                call atomic_eval(d, energies(n), 0.0_dp, y, d1, d2, st)
                if (ybo(n, k) == 0) then
                    call check('Y = 0 below threshold '//proj(k)//'->'//targ(k), y + 1, 1.0_dp, 0.0_dp)
                else
                    call check('Y '//proj(k)//'->'//targ(k), y, ybo(n, k), 1e-3_dp)
                end if
            end do
        end do
        ! Below the threshold the fits define Y = 0, also below their stated
        ! energy range (sub-eV atoms returning to a wall)
        call bohdansky(d, 'C', 'C', st)
        call atomic_eval(d, 0.5_dp, 0.0_dp, y, d1, d2, st)
        call check('Y = 0 and status ok at 0.5 eV, C->C', y + st + 1, 1.0_dp, 0.0_dp)
        call atomic_eval(d, 2.0e5_dp, 0.0_dp, y, d1, d2, st)
        call check('above the range reported, C->C', real(st, dp), real(ATOMIC_OUT_OF_RANGE, dp), 0.0_dp)
        ! Yamamura and Tawara (1996), worked example p. 156: He -> Au, 1 keV
        ! with masses 4 and 197: alpha* = 3.42, E_th = 54.5 eV to the printed
        ! digits. Eq. 15 evaluated without rounding gives Y = 0.139 (to three
        ! digits); the printed 0.140 follows from the rounded intermediate
        ! values of the example (reported).
        call yamamura_tawara(d, 'He', 2.0_dp, 4.0_dp, 'Au', 197.0_dp, st, &
            target_parameters=[79.0_dp, 3.81_dp, 1.08_dp, 1.64_dp, 2.8_dp])
        call atomic_eval(d, 1000.0_dp, 0.0_dp, y, d1, d2, st)
        call check('alpha* He->Au', d%yt%alpha_star, 3.42_dp, 0.005_dp/3.42_dp)
        call check('E_th He->Au', d%yt%eth, 54.5_dp, 0.05_dp/54.5_dp)
        call check('Y He->Au 1 keV, Eq. 15 to three digits', y, 0.139_dp, 0.0005_dp/0.139_dp)
        print '(a,es14.6,a)', 'report Y He->Au 1 keV: ', y, ', recomputed 0.1391, printed in the example 0.140'
        call yamamura_tawara(d, 'He', 2.0_dp, 4.0026_dp, 'Au', 196.97_dp, st, &
            target_parameters=[79.0_dp, 3.81_dp, 1.08_dp, 1.64_dp, 2.8_dp])
        call atomic_eval(d, 1000.0_dp, 0.0_dp, y, d1, d2, st)
        print '(a,es14.6,a)', 'report Y He->Au 1 keV with 4.0026/196.97 amu: ', y, ', recomputed 0.1392'
        do k = 1, 5
            call yamamura_tawara(d, yproj(k), yz1(k), mp(k), ytarg(k), ym2(k), st)
            do n = 1, 3
                call atomic_eval(d, energies(n), 0.0_dp, y, d1, d2, st)
                if (yyt(n, k) == 0) then
                    call check('Y = 0 below threshold', y + 1, 1.0_dp, 0.0_dp)
                else
                    call check('Y '//yproj(k)//'->'//ytarg(k), y, yyt(n, k), 1e-3_dp)
                end if
            end do
        end do

        ! Thompson distribution (Stangeby 2000, Eqs. 3.12-3.13; Problems
        ! 3.11-3.14): (a) no cut-off: normalisation 2 E_B; (b) 300 eV D -> W:
        ! E_max 3.51 eV, normalisation 216 eV, mean 2.14 eV; (c) 100 eV C -> C
        ! (self, E_max = E_0): normalisation 17.1 eV, mean 22.4 eV; (d) 100
        ! eV D -> C: E_max 17.6 eV, mean 7.9 eV.
        call thompson_moments(1.0e12_dp, 8.8_dp, norm, mean)
        call check('normalisation -> 2 E_B', norm, 2*8.8_dp, 1e-3_dp)
        e = emission_energy_max(m_d, m_w, 8.8_dp, 300.0_dp, .false.)
        call check('E_max', e, 3.51_dp, 0.005_dp/3.51_dp)
        call thompson_moments(e, 8.8_dp, norm, mean)
        call check('normalisation', norm, 216.0_dp, 0.5_dp/216)
        call check('mean', mean, 2.14_dp, 0.005_dp/2.14_dp)
        e = emission_energy_max(m_c, m_c, 7.4_dp, 100.0_dp, .true.)
        call thompson_moments(e, 7.4_dp, norm, mean)
        call check('normalisation', norm, 17.1_dp, 0.05_dp/17.1_dp)
        call check('mean', mean, 22.4_dp, 0.05_dp/22.4_dp)
        e = emission_energy_max(m_d, m_c, 7.4_dp, 100.0_dp, .false.)
        call check('E_max', e, 17.6_dp, 0.05_dp/17.6_dp)
        call thompson_moments(e, 7.4_dp, norm, mean)
        call check('mean', mean, 7.9_dp, 0.05_dp/7.9_dp)
        ! sampled launch energies (c) and the cosine law
        call rng_seed(g, 20261213_int64, fst)
        n = 1000000
        s = 0; s2 = 0; c = 0; c2 = 0
        e = emission_energy_max(m_c, m_c, 7.4_dp, 100.0_dp, .true.)
        call thompson_moments(e, 7.4_dp, norm, mean)
        block
            real(dp) :: ei, dir(3), cmax, frac
            integer :: i
            frac = 0
            cmax = cos(60*pi/180)
            do i = 1, n
                call sample_thompson(g, e, 7.4_dp, ei)
                s = s + ei; s2 = s2 + ei**2
                call sample_cosine(g, dir)
                c = c + dir(3); c2 = c2 + dir(3)**2
                if (dir(3) >= cmax) frac = frac + 1
            end do
            call check_mc('sampled mean energy', s/n, sqrt((s2/n - (s/n)**2)/n), mean, 0.0_dp, 3.0_dp)
            call check_mc('<cos theta>', c/n, sqrt((c2/n - (c/n)**2)/n), 2.0_dp/3, 0.0_dp, 3.0_dp)
            call check_mc('fraction within 60 deg = sin^2', frac/n, sqrt(frac/n*(1 - frac/n)/n), &
                sin(60*pi/180)**2, 0.0_dp, 3.0_dp)
        end block

        ! Krasheninnikov et al. (2020), Eqs. 3.1-3.3, Table 3.1 (M_t/M_p > 20):
        ! R_N -> A_1 = 0.825 at low energy; D -> W recomputed R_N/R_E 0.754/0.592
        ! (10 eV), 0.613/0.426 (100 eV), 0.437/0.254 (1 keV)
        block
            type(atomic_data_t) :: dn, de
            real(dp), parameter :: ee(3) = [10.0_dp, 100.0_dp, 1000.0_dp], &
                rnr(3) = [0.754_dp, 0.613_dp, 0.437_dp], rer(3) = [0.592_dp, 0.426_dp, 0.254_dp]
            call reflection_kra20(dn, ATOMIC_REFLECTION_N, 'D', 1.0_dp, m_d, 'W', 74.0_dp, m_w, st)
            call reflection_kra20(de, ATOMIC_REFLECTION_E, 'D', 1.0_dp, m_d, 'W', 74.0_dp, m_w, st)
            call reflection_fit(1e-9_dp, m_d, m_w, 1.0_dp, 74.0_dp, dn%reflection%a(1), dn%reflection%a(2), &
                dn%reflection%a(3), dn%reflection%a(4), dn%reflection%a(5), dn%reflection%a(6), eps, rn)
            call check('R_N low-energy limit', rn, 0.825_dp, 1e-3_dp)
            do k = 1, 3
                call atomic_eval(dn, ee(k), 0.0_dp, rn, d1, d2, st)
                call atomic_eval(de, ee(k), 0.0_dp, re, d1, d2, st)
                call check('R_N D->W', rn, rnr(k), 0.5e-3_dp/rnr(k) + 1e-3_dp)
                call check('R_E D->W', re, rer(k), 0.5e-3_dp/rer(k) + 1e-3_dp)
                call check('<E_R> = E R_E/R_N', ee(k)*re/rn, ee(k)*rer(k)/rnr(k), &
                    1e-3_dp/rer(k) + 1e-3_dp/rnr(k))
            end do
        end block

        call eckstein_readback()
    end subroutine sputtering

    ! Eckstein (1998), IPP 9/117: angle-resolved tables (flat surface)
    ! written as MILCA tables and read back through the data interface; the
    ! nodes are reproduced exactly (to the printed five decimals). Rows
    ! with a zero entry are omitted (the interface interpolates ln y).
    subroutine eckstein_readback()
        real(dp), parameter :: ang(9) = [0.0_dp, 15.0_dp, 30.0_dp, 45.0_dp, 55.0_dp, 65.0_dp, &
            75.0_dp, 80.0_dp, 85.0_dp]
        ! W -> W sputtering yield, PDF p. 117, E_0 = 35 ... 1000 eV
        real(dp), parameter :: ww_e(11) = [35.0_dp, 40.0_dp, 50.0_dp, 60.0_dp, 70.0_dp, 80.0_dp, &
            100.0_dp, 120.0_dp, 140.0_dp, 200.0_dp, 300.0_dp]
        real(dp), parameter :: ww(9, 11) = reshape([ &
            .00002_dp, .00011_dp, .00062_dp, .00193_dp, .00371_dp, .00634_dp, .00831_dp, .00901_dp, .00926_dp, &
            .00006_dp, .00024_dp, .00115_dp, .00402_dp, .00770_dp, .01246_dp, .01539_dp, .01542_dp, .01646_dp, &
            .00019_dp, .00070_dp, .00364_dp, .01230_dp, .02158_dp, .03078_dp, .03404_dp, .03345_dp, .03229_dp, &
            .00059_dp, .00185_dp, .00848_dp, .02638_dp, .04290_dp, .05592_dp, .05463_dp, .05364_dp, .05041_dp, &
            .00151_dp, .00416_dp, .01705_dp, .04711_dp, .07076_dp, .08550_dp, .08156_dp, .07489_dp, .06947_dp, &
            .00315_dp, .00797_dp, .02831_dp, .07250_dp, .10170_dp, .11820_dp, .10880_dp, .09683_dp, .08850_dp, &
            .00954_dp, .02041_dp, .06027_dp, .13090_dp, .17140_dp, .18650_dp, .16110_dp, .13820_dp, .11940_dp, &
            .02037_dp, .03921_dp, .10010_dp, .19570_dp, .24510_dp, .25430_dp, .20900_dp, .17360_dp, .14470_dp, &
            .03578_dp, .06196_dp, .14330_dp, .26440_dp, .32020_dp, .32660_dp, .25260_dp, .20160_dp, .16360_dp, &
            .09684_dp, .14370_dp, .28020_dp, .45610_dp, .52890_dp, .51950_dp, .37290_dp, .27720_dp, .19990_dp, &
            .22810_dp, .29930_dp, .50050_dp, .73810_dp, .84190_dp, .79410_dp, .55160_dp, .38520_dp, .23900_dp], &
            [9, 11])
        real(dp), parameter :: ww_hi(9, 2) = reshape([ &
            .49720_dp, .60360_dp, .88540_dp, 1.22200_dp, 1.36400_dp, 1.28200_dp, .88060_dp, .57180_dp, .29890_dp, &
            1.06500_dp, 1.21000_dp, 1.62300_dp, 2.13700_dp, 2.38000_dp, 2.29000_dp, 1.62200_dp, 1.02900_dp, &
            .42970_dp], [9, 2])
        ! W -> W particle reflection, PDF p. 119, E_0 = 70 ... 1000 eV
        real(dp), parameter :: rw_e(9) = [70.0_dp, 80.0_dp, 100.0_dp, 120.0_dp, 140.0_dp, 200.0_dp, &
            300.0_dp, 500.0_dp, 1000.0_dp]
        real(dp), parameter :: rw(9, 9) = reshape([ &
            .00008_dp, .00066_dp, .00657_dp, .03861_dp, .09295_dp, .17628_dp, .28635_dp, .33975_dp, .38067_dp, &
            .00019_dp, .00126_dp, .01067_dp, .05455_dp, .12266_dp, .22743_dp, .36199_dp, .42999_dp, .47876_dp, &
            .00069_dp, .00290_dp, .01906_dp, .08324_dp, .17427_dp, .31136_dp, .49115_dp, .57583_dp, .63273_dp, &
            .00139_dp, .00488_dp, .02728_dp, .10751_dp, .21560_dp, .37789_dp, .58268_dp, .67083_dp, .73391_dp, &
            .00225_dp, .00720_dp, .03495_dp, .12488_dp, .24720_dp, .42520_dp, .64313_dp, .73621_dp, .79898_dp, &
            .00540_dp, .01325_dp, .05118_dp, .15970_dp, .29832_dp, .49483_dp, .72462_dp, .82590_dp, .89358_dp, &
            .01090_dp, .02120_dp, .06471_dp, .17733_dp, .31845_dp, .51738_dp, .76020_dp, .86817_dp, .93929_dp, &
            .01763_dp, .02971_dp, .07410_dp, .18283_dp, .31498_dp, .50696_dp, .76322_dp, .88538_dp, .96376_dp, &
            .02462_dp, .03712_dp, .07744_dp, .17010_dp, .28546_dp, .45764_dp, .72728_dp, .87364_dp, .97612_dp], &
            [9, 9])
        ! D -> W (PDF p. 87), D -> C (p. 47), C -> C (p. 62) at normal incidence
        real(dp), parameter :: dw_e(4) = [500.0_dp, 600.0_dp, 700.0_dp, 1000.0_dp], &
            dw(4) = [.00220_dp, .00339_dp, .00422_dp, .00655_dp]
        real(dp), parameter :: dc_e(5) = [50.0_dp, 70.0_dp, 100.0_dp, 140.0_dp, 200.0_dp], &
            dc(5) = [.00196_dp, .00479_dp, .00818_dp, .01102_dp, .01320_dp]
        real(dp), parameter :: cc_e(5) = [50.0_dp, 70.0_dp, 100.0_dp, 140.0_dp, 200.0_dp], &
            cc(5) = [.00052_dp, .00257_dp, .00884_dp, .02132_dp, .04137_dp]
        real(dp) :: all_e(13), all_y(9, 13)

        all_e(:11) = ww_e; all_e(12:) = [500.0_dp, 1000.0_dp]
        all_y(:, :11) = ww; all_y(:, 12:) = ww_hi
        call readback('W -> W sputtering yield', 'sputtering_yield', ang, all_e, all_y, &
            [100.0_dp, 300.0_dp, 1000.0_dp, 1000.0_dp], [0.0_dp, 0.0_dp, 0.0_dp, 55.0_dp], &
            [0.00954_dp, 0.2281_dp, 1.065_dp, 2.380_dp])
        call readback('W -> W particle reflection', 'particle_reflection', ang, rw_e, rw, &
            [100.0_dp, 100.0_dp], [0.0_dp, 75.0_dp], [0.00069_dp, 0.49115_dp])
        call readback('D -> W sputtering yield', 'sputtering_yield', ang, dw_e, reshape(dw, [1, 4]), &
            [500.0_dp, 1000.0_dp], [0.0_dp, 0.0_dp], [0.00220_dp, 0.00655_dp])
        call readback('D -> C sputtering yield', 'sputtering_yield', ang, dc_e, reshape(dc, [1, 5]), &
            [100.0_dp], [0.0_dp], [0.00818_dp])
        call readback('C -> C sputtering yield', 'sputtering_yield', ang, cc_e, reshape(cc, [1, 5]), &
            [100.0_dp], [0.0_dp], [0.00884_dp])
    end subroutine eckstein_readback

    subroutine readback(what, quantity, ang, e, y, qe_, qa, ref)
        character(*), intent(in) :: what, quantity
        real(dp), intent(in) :: ang(:), e(:), y(:, :), qe_(:), qa(:), ref(:)
        type(atomic_data_t) :: d
        character(256) :: path
        real(dp) :: v, d1, d2
        integer :: u, i, st
        path = 'edge_impurity_eckstein.dat'
        open (newunit=u, file=path, status='replace', action='write')
        write (u, '(a)') '# quantity: '//quantity
        write (u, '(a)') '# process: '//what
        write (u, '(a)') '# x: eV'
        write (u, '(a)') '# y: 1'
        if (size(y, 1) > 1) then
            write (u, '(a)') '# second: deg'
            write (u, '(a,9(1x,f4.1))') '# second_values:', ang
        end if
        write (u, '(a)') '# source: W. Eckstein, report IPP 9/117 (1998)'
        do i = 1, size(e)
            write (u, '(f8.1,9(1x,f8.5))') e(i), y(:, i)
        end do
        close (u)
        call atomic_read_milca(path, d, st)
        if (st /= ATOMIC_OK) then
            print '(a,i0)', 'FAIL read '//what//' status ', st
            failures = failures + 1
            return
        end if
        do i = 1, size(ref)
            call atomic_eval(d, qe_(i), qa(i), v, d1, d2, st)
            call check(''//what, v, ref(i), 1e-12_dp)
        end do
        open (newunit=u, file=path, status='old')
        close (u, status='delete')
    end subroutine
end program test_edge_impurity
