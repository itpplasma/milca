module milca_stability_driver
    ! Linear stability of a VMEC equilibrium: ideal and resistive modes of one mode
    ! family and the local ballooning limit, controlled by the settings below. Lengths
    ! in m, B in units of B0 = F/r0. The program mhd_stability takes them in SI units.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_point_t, &
        flux_energy_terms
    use milca_ideal_dw, only: DW_SOUND
    use milca_ideal_families, only: family_harmonics, family_table, family_mode_t, &
        family_lowest, family_near, family_identify
    use milca_family_bounds, only: family_lower_bound
    use milca_resistive_families, only: resistive_modes
    use milca_resistive_wall, only: wall_growth, feedback_growth
    use milca_resistive_gradient, only: resistive_growth_gradient
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient, &
        flux_point_scaled
    use milca_ideal_flux_vmec, only: vmec_force_error, vmec_flux_t, vmec_flux_read
    use milca_terpsichore_files, only: terpsichore_equilibrium_read
    use milca_gvec_state, only: gvec_equilibrium_read, is_gvec_state
    use milca_local_ballooning, only: ballooning_t, surface_ballooning, &
        resistive_ballooning
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_vacuum_family, only: vacuum_matrix, wall_points
    use milca_wall_surface, only: wall_surface_read
    use milca_coil_circuits, only: coil_circuits_t, feedback_loop_t
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER, SFL_HAMADA
    implicit none
    public
    ! Family settings: family n0, radial cells uniform in s outside a rigid
    ! core at s = core, extra poloidal numbers mpad on each side of the
    ! resonant window, sidebands |k| <= ksides shifted by k mstep (mstep =
    ! 999: resonant sideband windows), |m| <= mabs, angle grid per field
    ! period, adiabatic index, threshold delta of
    ! the inertia count
    ! in units of omega_A^2 and the expected count (-1: not checked).
    integer :: n0 = 2, cells = 48, mpad = 3, ksides = 1, mstep = 2, mabs = 60, &
        ntheta = 96, nzeta = 16, expect_below = -1
    real(dp) :: core = 0.03_dp, gam = 5.0_dp/3, delta = 1e-4_dp
    ! Unknowns (B^2 D^rho, mu, eta) instead of the densities (Boozer angles).
    logical :: aligned = .false.
    ! Expected lowest Lambda with relative tolerance (0: not checked).
    real(dp) :: expect_lambda = 0, tol = 0.02_dp
    ! The nmodes eigenvalues Lambda nearest to target instead of the lowest one
    ! (0: lowest).
    real(dp) :: target = 0
    ! Resistivity over mu0 v_A r0, v_A = B0/sqrt(mu0 rho) (0: ideal), and the
    ! number of growth rates Gamma = gamma r0/v_A searched next to growth. The
    ! kinematic viscosity over v_A r0 enters with eta > 0 only.
    real(dp) :: eta = 0, viscosity = 0, growth = 0.01_dp
    ! With eta > 0: viscosity along the field over v_A r0, angular velocity of a flow
    ! along zeta over v_A/r0 (coefficients in s), ion inertial length [m] times the
    ! share of the ions in the pressure and imaginary part of the start value.
    ! mhd_stability takes them in m^2/s and 1/s, the ion drift as ion_pressure and
    ! ion_mass, share of the pressure and mass over charge in atomic units.
    real(dp) :: parallel_viscosity = 0, rotation(0:8) = 0, ion_drift = 0, frequency = 0
    real(dp) :: ion_pressure = 0, ion_mass = 2.0141_dp
    integer :: nmodes = 1
    ! Mass density relative to that of Lambda, power series in s.
    real(dp) :: density(0:8) = [1, 0, 0, 0, 0, 0, 0, 0, 0]
    ! Conductivity over 1/eta, power series in s.
    real(dp) :: conductivity(0:8) = [1, 0, 0, 0, 0, 0, 0, 0, 0]
    ! Reference radius of B0 and of Lambda = lambda r0^2 (0: that of the magnetic axis).
    real(dp) :: r0 = 3.9_dp
    ! Chart of the Fourier set: 'vmec', 'pest' (angle theta + lambda of straight
    ! field lines at the angle zeta of VMEC), 'boozer' or 'hamada' over the VMEC angle, nu on bns surfaces with m <= bm, |n| <=
    ! bk nfp from bnt x bnz points per period. Radial cells packed around
    ! the surfaces iota = pack_iota (0: none) with density 1 + sum of pack
    ! exp(-((s - s0)/pack_w)^2) + axis/sqrt(s) in s (both 0: uniform in s).
    character(8) :: chart = 'vmec'
    integer :: bns = 101, bm = 24, bk = 4, bnt = 64, bnz = 24
    real(dp) :: pack = 0, pack_iota(4) = [2.0_dp/3, 0.0_dp, 0.0_dp, 0.0_dp]
    real(dp) :: pack_w = 0.04_dp, axis = 0
    ! Explicit Fourier set instead of the windows: rows (n, mlo, mhi), up to
    ! 24, a row of zeros ends the list.
    integer :: rows(3, 24) = 0
    ! Local ballooning: surfaces in s (0 ends the list), field lines per 2 pi,
    ! zeta0 per field period, toroidal turns (half length over pi) and coarse
    ! elements of a line or, with wells > 0, half length pi (wells - 1/2)/(nfp |iota|) of
    ! about that many helical wells to a side, toroidal mode numbers with eta > 0
    ! (0 ends the list).
    real(dp) :: surfaces(64) = 0
    integer :: nalpha = 16, nzeta0 = 8, points = 1000, wells = 0
    real(dp) :: turns = 10
    integer :: ntor(32) = 0
    ! Free plasma edge on nvt x nvz points per period, with vacuum to infinity or, for
    ! wall > 1, to an ideal wall: the edge with its harmonics m > 0 times wall.
    logical :: free = .false.
    integer :: nvt = 48, nvz = 24
    real(dp) :: wall = 0
    ! Wall from a file of harmonics (milca_wall_surface) in place of wall.
    character(1024) :: wall_file = ''
    ! Conductivity times thickness of a thin wall, times mu0 v_A (0: ideal wall).
    ! mhd_stability takes it in S.
    real(dp) :: wall_conductance = 0
    ! Openings of the wall in every field period, in degrees: poloidal and toroidal
    ! angle of the centre, poloidal and toroidal width. The angles are those of the
    ! equilibrium for wall and those of the file for wall_file.
    real(dp) :: wall_openings(4, 20) = 0
    ! Shorted coils of a MAKEGRID file, each a closed round wire of this radius [m] with
    ! this resistance per length over mu0 v_A (0: ideal). mhd_stability takes it in Ohm/m.
    character(1024) :: coil_file = ''
    real(dp) :: coil_radius = 0, coil_resistance = 0
    ! Flux loops of a MAKEGRID file. Each drives one coil with the voltage -gain
    ! exp(i phase) times its flux, for every pair of a gain over v_A/r0 and a phase in
    ! degrees. mhd_stability takes the gain in 1/s.
    character(1024) :: sensor_file = ''
    real(dp) :: feedback_gain(40) = 0, feedback_phase(36) = 0
    ! Complete the table rows by (-m, -n) in the families n0 = 0 and nfp/2, which are
    ! their own complex conjugates.
    logical :: conjugates = .false.
    ! Resonant and shifted windows together (family_table)
    logical :: search = .false.
    ! v_A/r0 [1/s]: growth rates are also printed in 1/s (0: not).
    real(dp) :: unit_rate = 0
    ! Input of the programs in SI units: VMEC wout file, GVEC state or TERPSICHORE
    ! equilibrium, mass density on the axis [kg/m^3], resistivity [Ohm m].
    character(1024) :: equilibrium_file = ''
    ! The same equilibrium with a finer resolution: its change of the growth rate adds to
    ! the uncertainty.
    character(1024) :: equilibrium_fine = ''
    character(16) :: problem = 'ideal'
    real(dp) :: mass_density = 0, resistivity = 0
    ! Error of the force balance above which mhd_stability warns.
    real(dp), parameter :: force_limit = 0.05_dp
    ! Relative accuracy of the growth rate under refinement of the settings (0: one run).
    real(dp) :: accuracy = 0
    ! Relative distance in Lambda at which a lower bound for every radial shape of the harmonics
    ! is tried first (0: none).
    real(dp) :: bound = 0
    ! Growth rate over v_A/r0 of the last search, the fastest of its modes, 0 if stable.
    real(dp) :: found_growth = 0
    ! Eigenvalue of the last ideal search and number of eigenvalues below the threshold. Of a
    ! resistive search 1: found, 0: no growing mode up to twice the setting growth, -1: not converged.
    real(dp) :: found_lambda = 0
    integer :: found_below = 0
    ! Equilibrium in place of the file, and the mode of the last ideal search with its space.
    type(vmec_flux_t), allocatable :: given
    type(flux_space_t) :: found_space
    type(family_mode_t) :: found_mode
    ! Complex growth rate over v_A/r0 of the mode in found_mode%x if it is resistive, and what
    ! the last search took from its settings.
    complex(dp) :: found_rate = 0
    class(flux_equilibrium_t), allocatable :: found_chart
    real(dp), allocatable :: found_surface(:, :), found_conductance
    logical, allocatable :: found_kept(:, :)
    type(coil_circuits_t), allocatable :: found_circuits
    ! Most unstable field line of the last ballooning search, its s and half length
    type(ballooning_t) :: found_line
    real(dp) :: found_s = 0, found_half = 0
    ! A search near target that does not converge returns found_below = 1 instead of stopping.
    logical :: near_may_fail = .false.
    ! family_study needed a larger matrix than the solver can index. It then stops, or
    ! returns if size_may_fail.
    logical :: too_large = .false., size_may_fail = .false.
contains
    subroutine load(path, eq)
        character(*), intent(in) :: path
        type(vmec_flux_t), intent(out) :: eq
        character(256) :: reason
        integer :: ok
        ok = 0
        if (allocated(given)) then
            eq = given
        else if (is_gvec_state(path)) then
            call gvec_equilibrium_read(path, r0, eq, ok, reason)
        else if (is_text(path)) then
            call terpsichore_equilibrium_read(path, r0, eq, ok, reason)
        else
            if (.not. r0 > 0) then
                call vmec_flux_read(path, 1.0_dp, eq, ok, reason, anisotropic=.true.)
                if (ok == 0) r0 = axis_radius(eq)
            end if
            call vmec_flux_read(path, r0, eq, ok, reason, anisotropic=.true.)
        end if
        if (ok /= 0) call fail(trim(reason))
        if (.not. allocated(given)) r0 = eq%r0
        eq%straight = chart == 'pest'
        eq%density_s = density; eq%conductivity_s = conductivity
        if (r0 > 0) eq%rotation_s = rotation/r0
        if (.not. allocated(eq%hot)) return
        if (problem == 'ballooning' .or. chart == 'boozer' .or. chart == 'hamada') call fail( &
            "hot_pressure of the equilibrium excludes problem = 'ballooning' and the charts boozer and hamada")
        if (free .and. abs(eq%hot%at(1.0_dp)) > 1e-10_dp*abs(eq%hot%at(0.0_dp))) &
            call fail('a free edge needs hot_pressure = 0 there')
    end subroutine load

    subroutine force_balance(eq)
        type(vmec_flux_t), intent(in) :: eq
        real(dp) :: worst
        worst = vmec_force_error(eq)
        if (.not. worst > 0) return
        print '(a,es9.1)', 'force balance error relative to the pressure gradient', worst
        if (worst > force_limit) print '(a)', 'warning: equilibrium not converged, refine '// &
            'or smooth it before trusting a growth rate'
    end subroutine force_balance

    subroutine select_chart(eq, ch)
        type(vmec_flux_t), intent(in) :: eq
        class(flux_equilibrium_t), allocatable, intent(out) :: ch
        type(sfl_flux_t) :: sfl
        integer :: ok
        select case (trim(chart))
        case ('vmec', 'pest')
            allocate(ch, source=eq)
        case ('boozer', 'hamada')
            call sfl_flux_init(sfl, eq, merge(SFL_BOOZER, SFL_HAMADA, chart == 'boozer'), &
                eq%state%nfp, bns, bm, bk, bnt, bnz, ok)
            if (ok /= 0) error stop 'Boozer or Hamada transform'
            if (sfl%nres > 0) print '(a,i6,es10.2)', &
                'Hamada resonant harmonics dropped, largest source', sfl%nres, sfl%fres
            allocate(ch, source=sfl)
        case default
            error stop 'chart'
        end select
    end subroutine select_chart

    subroutine ballooning(path)
        ! Largest gamma^2 mu0 rho r0^2/B0^2 of the local ballooning limit on the
        ! surfaces s = surfaces(:), with the field line where it is found.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        class(flux_equilibrium_t), allocatable :: ch
        type(ballooning_t) :: r
        type(flux_point_t) :: pt
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: gamma, error, best(3), half
        integer :: k, i, j, ok
        call load(path, eq)
        call select_chart(eq, ch)
        found_line = ballooning_t()
        print '(a,2es16.8)', 'ballooning: B0, r0', eq%b0, r0
        do k = 1, size(surfaces)
            if (surfaces(k) <= 0) exit
            call ch%evaluate(sqrt(surfaces(k)), 0.0_dp, 0.0_dp, pt)
            half = turns*pi
            if (wells > 0) half = pi*(wells - 0.5_dp)/(eq%state%nfp*abs(pt%iota))
            call surface_ballooning(ch, sqrt(surfaces(k)), eq%state%nfp, nalpha, nzeta0, &
                half, points, 1.0_dp, r, ok)
            if (ok /= 0) error stop 'surface_ballooning'
            if (r%gamma2 > found_line%gamma2) then
                found_line = r; found_s = surfaces(k); found_half = half
            end if
            print '(a,f7.4,2es16.8,es10.2,2f9.4)', 'ballooning: s, gamma^2, balance, '// &
                'error, alpha, zeta0', surfaces(k), r%gamma2*r0**2, r%balance*r0**2, &
                r%error*r0**2, r%alpha, r%zeta0
            if (unit_rate > 0) then
                if (r%gamma2 > 0) then
                    print '(a,f7.4,a,es11.4,a)', 's', surfaces(k), ': unstable, growth rate', &
                        sqrt(r%gamma2)*r0*unit_rate, ' 1/s'
                else
                    print '(a,f7.4,a)', 's', surfaces(k), ': stable'
                end if
            end if
            if (abs(expect_lambda) > 0) then
                if (abs(-r%gamma2*r0**2/expect_lambda - 1) > tol) &
                    error stop 'gamma^2 differs from the expected value'
            end if
            if (.not. eta > 0) cycle
            ! Growth rate at the toroidal mode numbers ntor on the same lines.
            do i = 1, size(ntor)
                if (ntor(i) <= 0) exit
                best = 0
                do j = 0, nalpha*nzeta0 - 1
                    call resistive_ballooning(ch, sqrt(surfaces(k)), &
                        2*pi*mod(j, nalpha)/nalpha, &
                        2*pi*(j/nalpha)/(eq%state%nfp*nzeta0), half, points, 1.0_dp, &
                        ntor(i)/pt%iota, eta*r0/pt%conductivity, viscosity*r0, gamma, error, ok)
                    if (ok /= 0) error stop 'resistive_ballooning'
                    if (gamma > best(1)) best = [gamma*r0, error*r0, real(j, dp)]
                end do
                print '(a,f7.4,i4,es14.6,es10.2,i6)', &
                    'resistive ballooning: s, n, gamma, error, line', surfaces(k), &
                    ntor(i), best(1:2), nint(best(3))
            end do
        end do
        call move_alloc(ch, found_chart)
    end subroutine ballooning

    subroutine family_study(path)
        ! Lambda = omega^2 rho mu0 R0^2/B0^2 (Nakamura et al. 1995, Sec. II)
        ! is lambda R0^2 of milca_ideal_flux_vmec.
        character(*), intent(in) :: path
        type(vmec_flux_t) :: eq
        type(flux_point_t) :: pt
        type(flux_space_t) :: space
        type(family_mode_t) :: fam, near(1)
        class(flux_equilibrium_t), allocatable :: ch
        integer, allocatable :: m(:), n(:)
        real(dp), allocatable :: edges(:), share(:)
        complex(dp), allocatable :: vacuum(:, :), coupling(:, :)
        real(dp), allocatable :: decay(:), factor, conductance, surface(:, :)
        logical, allocatable :: kept(:, :)
        type(coil_circuits_t), allocatable :: circuits
        type(feedback_loop_t), allocatable :: loop
        character(:), allocatable :: reason
        real(dp) :: ia, ib, skew, lower
        integer :: ok, j, h, nt, nz
        found_growth = 0; too_large = .false.; found_mode = family_mode_t(); found_rate = 0
        call load(path, eq)
        call select_chart(eq, ch)
        print '(a)', 'family: chart '//trim(chart)
        call eq%evaluate(1e-3_dp, 0.0_dp, 0.0_dp, pt); ia = pt%iota
        call eq%evaluate(1.0_dp, 0.0_dp, 0.0_dp, pt); ib = pt%iota
        if (any(rows(:, 1) /= 0)) then
            allocate(m(0), n(0))
            do h = 1, size(rows, 2)
                if (all(rows(:, h) == 0)) exit
                m = [m, (j, j = rows(2, h), rows(3, h))]
                n = [n, (rows(1, h), j = rows(2, h), rows(3, h))]
            end do
            ok = 0
        else if (search) then
            call family_table(eq%state%nfp, n0, ksides, min(ia, ib), max(ia, ib), &
                mpad, mabs, mstep, m, n, ok)
        else if (mstep == 999) then
            call family_harmonics(eq%state%nfp, n0, ksides, min(ia, ib), max(ia, ib), &
                mpad, mabs, m, n, ok)
        else
            call family_harmonics(eq%state%nfp, n0, ksides, min(ia, ib), max(ia, ib), &
                mpad, mabs, m, n, ok, mstep)
        end if
        if (ok /= 0) error stop 'harmonics'
        call shorten_period(eq, n)
        if (conjugates .and. modulo(2*n(1), eq%state%nfp) == 0) call add_conjugates(m, n)
        ! Products of two harmonics must not alias on the angle grid.
        nt = max(ntheta, maxval(m) - minval(m) + bm/2)
        nz = max(nzeta, (maxval(n) - minval(n))/eq%state%nfp + bk/2)
        edges = packed_edges(eq)
        if (wall > 0 .and. len_trim(wall_file) > 0) call fail('wall and wall_file are both set')
        if (len_trim(wall_file) > 0 .and. .not. free) call fail('wall_file needs free = T')
        if (wall_conductance > 0 .and. .not. (free .and. (wall > 1 .or. &
            len_trim(wall_file) > 0))) &
            call fail('wall_conductance needs free = T and wall > 1 or wall_file')
        if (free) then
            ! an optional argument is absent while its variable is not allocated
            if (wall > 0) factor = wall
            if (wall_conductance > 0) conductance = wall_conductance
            if (len_trim(wall_file) > 0) then
                call wall_surface_read(trim(wall_file), eq%state%nfp, nvt, nvz, surface, reason)
                if (len(reason) > 0) call fail(reason)
            end if
            if (any(wall_openings(3:, :) > 0)) then
                if (.not. (wall > 1 .or. len_trim(wall_file) > 0)) &
                    call fail('wall_openings needs wall > 1 or wall_file')
                kept = metal_cells(eq%state%nfp)
                print '(a,f6.3)', 'family: open part of the wall', &
                    1 - count(kept)/real(size(kept), dp)
            end if
            if (len_trim(coil_file) > 0) then
                allocate (circuits)
                call read_coils(circuits)
            end if
            if (len_trim(sensor_file) > 0) then
                if (.not. (allocated(circuits) .and. coil_resistance > 0)) &
                    call fail('sensor_file needs coil_file and coil_resistance')
                if (eta > 0) call fail("sensor_file needs problem = 'ideal'")
                allocate (loop)
            end if
            call vacuum_matrix(ch, eq%state%nfp, m, n, nvt, nvz, 1.0_dp, aligned, vacuum, &
                skew, ok, factor, eta > 0, conductance, coupling, decay, surface, kept, circuits, &
                loop)
            if (ok /= 0) call fail('vacuum: grid too coarse, wall too close or not '// &
                'around the plasma')
            print '(a,es10.2)', 'family: free edge, asymmetry of the vacuum matrix', skew
            if (allocated(decay)) print '(a,i5,a,2es11.3)', 'family: wall currents', &
                size(decay), ', decay rates over v_A/r0', minval(decay)*r0, maxval(decay)*r0
            call flux_space_init(space, edges, 3, m, n, eq%state%nfp, nt, nz, ok, &
                aligned, eta > 0, viscosity > 0, vacuum, coupling, decay)
        else
            call flux_space_init(space, edges, 3, m, n, eq%state%nfp, nt, nz, ok, &
                aligned, eta > 0, viscosity > 0)
        end if
        if (ok /= 0) error stop 'space'
        print '(a,2f9.4,a,i4,a,i7)', 'family: iota axis, edge', ia, ib, &
            ', harmonics', size(m), ', unknowns', space%ndof
        ! A cell couples all its unknowns, 10/9 of ndof/cells with the shared nodes. The real
        ! form of the complex matrix of an ideal plasma has four times its entries without stellarator symmetry.
        too_large = merge(1, 4, eta > 0 .or. all(eq%state%odd == 0))*(10/9.0_dp*space%ndof)**2/cells > huge(1)
        if (too_large) then
            if (.not. size_may_fail) call fail('too many entries in the matrix, use '// &
                'fewer harmonics or cells')
            return
        end if
        if (allocated(found_chart)) deallocate (found_chart)
        allocate (found_chart, source=ch)
        ! assignment from an unallocated array is not defined
        if (allocated(found_surface)) deallocate (found_surface)
        if (allocated(found_conductance)) deallocate (found_conductance)
        if (allocated(found_kept)) deallocate (found_kept)
        if (allocated(found_circuits)) deallocate (found_circuits)
        if (allocated(surface)) found_surface = surface
        if (allocated(factor)) found_surface = scaled_edge(ch, eq%state%nfp, factor)
        if (allocated(conductance)) found_conductance = conductance
        if (allocated(kept)) found_kept = kept
        if (allocated(circuits)) found_circuits = circuits
        if (eta > 0) then
            call resistive_study(space, ch)
            return
        end if
        if (allocated(loop)) then
            call feedback_study(space, ch, loop)
            return
        end if
        if (allocated(decay)) then
            call wall_study(space, ch)
            return
        end if
        if (target < 0) then
            call near_study(space, ch)
            return
        end if
        call family_lowest(space, ch, gam, 1.0_dp, delta/r0**2, fam, unit_rate > 0)
        if (fam%status == 2) then
            ! Lanczos without a shift fails next to the cluster at zero. Below the eigenvalue that
            ! bisection has found, the search converges to its mode.
            call family_near(space, ch, gam, 1.0_dp, 1.05_dp*fam%lambda, near)
            if (near(1)%status == 0 .and. abs(near(1)%lambda/fam%lambda - 1) < 0.05_dp) then
                near(1)%below = fam%below
                fam = near(1)
            end if
        end if
        found_space = space; found_mode = fam
        if (unit_rate > 0 .and. fam%below == 0) then
            print '(a)', 'stable: no eigenvalue below -delta'
            return
        end if
        print '(a,i3,a,i5)', 'family: n0', n0, ', eigenvalues below -delta', fam%below
        found_below = fam%below; found_lambda = fam%lambda*r0**2
        found_growth = sqrt(max(-found_lambda, 0.0_dp))
        if (expect_below >= 0 .and. fam%below /= expect_below) &
            error stop 'unexpected inertia count'
        if (abs(expect_lambda) > 0) then
            if (fam%status == 1) error stop 'lowest eigenvalue not found'
            if (abs(fam%lambda*r0**2/expect_lambda - 1) > tol) &
                error stop 'unexpected lowest eigenvalue'
        end if
        if (fam%status == 2) print '(a,es12.4)', &
            'family: lowest Lambda by inertia bisection', fam%lambda*r0**2
        if (fam%status /= 0) then
            ! Lanczos does not converge on a cluster near zero; the inertia
            ! count above still holds.
            if (fam%status /= 2) print '(a)', 'family: lowest eigenvalue not found'
            if (fam%below < 0) error stop 'family'
            return
        end if
        allocate(share(size(m)))
        call family_identify(space, ch, fam, share)
        found_mode = fam
        print '(a,es12.4,a,2i4,a,f6.3,a,f7.4)', 'family: lowest Lambda', &
            fam%lambda*r0**2, ', dominant (m, n)', fam%m_dom, fam%n_dom, &
            ', share', fam%share, ', resonant rho', fam%rho_res
        print '(a,es9.1)', 'family: solver error of Lambda', fam%error*r0**2
        call print_rate(sqrt(max(-fam%lambda, 0.0_dp))*r0, fam%m_dom, fam%n_dom)
        if (bound > 0 .and. .not. accuracy > 0) then
            call family_lower_bound(space, ch, gam, 1.0_dp, fam%lambda, lower, ok, bound)
            if (ok == 0) then
                print '(a,es12.4,a,es12.4)', 'upper bound for any radial shape of these harmonics: Gamma', &
                    sqrt(-lower)*r0, ', growth rate in 1/s', sqrt(-lower)*r0*unit_rate
            else
                print '(a)', 'no bound of the growth rate found'
            end if
        end if
        do h = 1, size(m)
            if (share(h) > 0.05_dp) print '(a,2i4,f8.4)', '  (m, n), share', m(h), &
                n(h), share(h)
        end do
        ! K(gamma) = K(0) + gamma K_p with K_p >= 0 (the sound term), so the
        ! Rayleigh quotient of this mode at gamma' bounds the lowest
        ! eigenvalue there from above: Lambda + (gamma' - gamma) S.
        block
            real(dp) :: terms(5), total
            call flux_energy_terms(space, ch, 1.0_dp, 1.0_dp, fam%x, terms, total, ok)
            if (ok == 0) print '(a,es12.4)', &
                'family: sound term S = int p |div xi|^2 per unit gamma, in Lambda units', &
                terms(DW_SOUND)*r0**2
        end block
    end subroutine family_study

    subroutine read_coils(circuits)
        type(coil_circuits_t), intent(out) :: circuits
        integer, allocatable :: circuit(:)
        real(dp), allocatable :: turns(:)
        character(256) :: message
        integer :: count, ok
        if (.not. coil_radius > 0) call fail('coil_file needs coil_radius')
        if ((wall > 1 .or. len_trim(wall_file) > 0) .and. &
            (wall_conductance > 0 .neqv. coil_resistance > 0)) &
            call fail('wall and coils must both be ideal or both have a resistance')
        call makegrid_circuits_read(trim(coil_file), circuits%coils, circuit, turns, count, ok)
        if (ok /= 0) call fail('cannot read coils from '//trim(coil_file))
        circuits%radius = coil_radius; circuits%resistance = coil_resistance
        print '(a,i5)', 'family: coils', circuits%coils%ncoil
        if (len_trim(sensor_file) == 0) return
        deallocate (circuit, turns); allocate (circuits%sensors)
        call makegrid_circuits_read(trim(sensor_file), circuits%sensors, circuit, turns, &
            count, ok)
        if (ok /= 0) call fail('cannot read flux loops from '//trim(sensor_file))
    end subroutine read_coils

    function metal_cells(nfp) result(kept)
        ! Cells of the wall grid whose centre is not in an opening
        integer, intent(in) :: nfp
        logical, allocatable :: kept(:, :)
        real(dp) :: theta, phi, period
        integer :: i, j, k
        period = 360.0_dp/nfp
        allocate (kept(nvt, nvz), source=.true.)
        do k = 1, size(wall_openings, 2)
            do j = 1, nvz
                do i = 1, nvt
                    theta = 360*(i - 0.5_dp)/nvt - wall_openings(1, k)
                    phi = period*(j - 0.5_dp)/nvz - wall_openings(2, k)
                    if (abs(theta - 360*anint(theta/360)) < wall_openings(3, k)/2 .and. &
                        abs(phi - period*anint(phi/period)) < wall_openings(4, k)/2) &
                        kept(i, j) = .false.
                end do
            end do
        end do
    end function metal_cells

    subroutine wall_study(space, ch)
        ! Fastest mode of the ideal plasma inside a resistive wall.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: ch
        type(family_mode_t) :: fam
        real(dp) :: share(space%nh), rate, change
        integer :: h
        call wall_growth(space, ch, gam, 1.0_dp, delta/r0**2, fam, rate, change)
        if (fam%status /= 0) call fail('growth rate with the resistive wall not found')
        found_growth = rate*r0; found_lambda = -found_growth**2; found_below = 0
        if (.not. rate > 0) then
            print '(a)', 'stable without a wall'
            return
        end if
        found_below = 1
        print '(a,i5)', 'family: eigenvalues below -delta with the wall made ideal', fam%below
        call family_identify(space, ch, fam, share)
        found_space = space; found_mode = fam
        call print_rate(found_growth, fam%m_dom, fam%n_dom)
        do h = 1, space%nh
            if (share(h) > 0.05_dp) print '(a,2i4,f8.4)', '  (m, n), share', space%m(h), &
                space%n(h), share(h)
        end do
    end subroutine wall_study

    subroutine feedback_study(space, ch, loop)
        ! Rate of the slowest decaying or fastest growing mode without voltage and for every
        ! gain and phase. found_growth is that without voltage.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: ch
        type(feedback_loop_t), intent(in) :: loop
        real(dp), parameter :: degree = acos(-1.0_dp)/180
        complex(dp), allocatable :: rate(:)
        real(dp), allocatable :: gain(:), phase(:), change(:)
        real(dp) :: unit
        integer :: below, k, i, last
        last = findloc(feedback_phase /= 0, .true., 1, back=.true.)
        gain = [0.0_dp]; phase = [0.0_dp]
        do k = 1, findloc(feedback_gain /= 0, .true., 1, back=.true.)
            gain = [gain, (feedback_gain(k), i=1, max(last, 1))]
            phase = [phase, feedback_phase(:max(last, 1))]
        end do
        allocate (rate(size(gain)), change(size(gain)))
        call feedback_growth(space, ch, gam, 1.0_dp, delta/r0**2, loop, &
            gain*exp(cmplx(0, phase*degree, dp))/r0, below, rate, change)
        if (below > 0) call fail('the plasma is unstable with ideal wall and coils')
        if (below < 0) call fail('stability with ideal wall and coils not found')
        unit = merge(unit_rate, 1.0_dp, unit_rate > 0)
        print '(a)', 'feedback: gain, phase [degrees], growth rate, frequency'
        do k = 1, size(gain)
            print '(es12.4,f8.1,2es12.4,a)', gain(k)*unit, phase(k), rate(k)*r0*unit, &
                trim(merge(' not converged', repeat(' ', 14), change(k) > 1e-6_dp))
        end do
        if (change(1) > 1e-6_dp) call fail('growth rate without voltage not found')
        found_growth = max(real(rate(1))*r0, 0.0_dp); found_lambda = -found_growth**2
        found_below = merge(1, 0, found_growth > 0)
    end subroutine feedback_study

    subroutine near_study(space, ch)
        ! The nmodes eigenvalues nearest to target with the joint share of the
        ! dominant harmonic and its complex conjugate.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: ch
        type(family_mode_t) :: modes(nmodes)
        real(dp) :: share(space%nh), both
        integer :: k
        call family_near(space, ch, gam, 1.0_dp, target/r0**2, modes)
        if (any(modes%status /= 0)) then
            if (.not. near_may_fail) error stop 'eigenvalues near target not found'
            found_below = 1
            return
        end if
        print '(a,i5)', 'family: eigenvalues below target', modes(1)%below
        found_below = modes(1)%below; found_lambda = modes(1)%lambda*r0**2
        found_growth = sqrt(max(-minval(modes%lambda), 0.0_dp))*r0
        do k = 1, nmodes
            call family_identify(space, ch, modes(k), share)
            both = sum(share, mask=abs(space%m) == abs(modes(k)%m_dom) .and. &
                abs(space%n) == abs(modes(k)%n_dom) .and. &
                space%m*space%n*modes(k)%m_dom*modes(k)%n_dom >= 0)
            print '(a,es12.4,a,2i4,a,f6.3)', 'family: Lambda', modes(k)%lambda*r0**2, &
                ', dominant (m, n)', modes(k)%m_dom, modes(k)%n_dom, ', share', both
            call print_rate(sqrt(max(-modes(k)%lambda, 0.0_dp))*r0, modes(k)%m_dom, modes(k)%n_dom)
        end do
    end subroutine near_study

    subroutine resistive_study(space, ch)
        ! gamma r0/v_A of the growth rates nearest to growth, and the harmonics
        ! of their radial displacement.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: ch
        type(family_mode_t) :: fam
        complex(dp) :: rates(nmodes)
        complex(dp), allocatable :: x(:, :)
        real(dp) :: residual(nmodes), share(space%nh)
        integer :: ok, k, h
        allocate(x(space%ndof, nmodes))
        call resistive_modes(space, ch, gam, 1.0_dp, eta*r0, cmplx(growth/r0, frequency/r0, dp), &
            rates, x, residual, ok, viscosity*r0, ion_drift, parallel_viscosity*r0)
        if (ok /= 0) error stop 'resistive growth rate not found'
        found_below = -1
        do k = 1, nmodes
            fam%x = x(:, k)
            call family_identify(space, ch, fam, share)
            print '(a,2es13.5,a,es8.1,a,2i4,a,f6.3,a,f7.4)', 'family: Gamma', rates(k)*r0, &
                ', residual', residual(k), ', dominant (m, n)', fam%m_dom, fam%n_dom, &
                ', share', fam%share, ', resonant rho', fam%rho_res
            if (residual(k) < 1e-2_dp) then
                call print_rate(real(rates(k))*r0, fam%m_dom, fam%n_dom)
                if (unit_rate > 0 .and. abs(aimag(rates(k))) > 1e-3_dp*abs(rates(k))) &
                    print '(a,es11.4,a)', 'frequency  ', aimag(rates(k))*r0*unit_rate, ' 1/s'
                if (real(rates(k))*r0 > found_growth) then
                    found_space = space; found_mode = fam; found_rate = rates(k)*r0
                end if
                found_growth = max(found_growth, real(rates(k))*r0)
                found_below = merge(1, max(found_below, 0), real(rates(k)) > 0)
            else if (abs(rates(k)) < 1e-2_dp*growth/r0) then
                ! Gradients a = grad chi do not change the field. They are modes with
                ! gamma = 0, at the distance growth from the start value.
                print '(a)', 'no mode between 0 and twice growth: lower growth'
                found_below = max(found_below, 0)
            else
                print '(a)', 'not converged: this pair is no mode, change growth'
            end if
            do h = 1, space%nh
                if (share(h) > 0.05_dp) print '(a,2i4,f8.4)', '  (m, n), share', &
                    space%m(h), space%n(h), share(h)
            end do
        end do
    end subroutine resistive_study

    function scaled_edge(ch, nfp, factor) result(points)
        ! Points of the wall that vacuum_matrix makes of the edge
        class(flux_equilibrium_t), intent(in) :: ch
        integer, intent(in) :: nfp
        real(dp), intent(in) :: factor
        real(dp) :: points(3, nvt*nvz), edge(3, nvt*nvz)
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(flux_point_t) :: at
        integer :: i, j
        do j = 1, nvz
            do i = 1, nvt
                call ch%evaluate(1.0_dp, twopi*(i - 1)/nvt, twopi*(j - 1)/(nfp*nvz), at)
                edge(:, i + (j - 1)*nvt) = at%x
            end do
        end do
        points = wall_points(edge, nvt, nvz, factor)
    end function scaled_edge

    subroutine found_gradient(gradient, status)
        ! Derivatives of found_growth of the last ideal, wall or resistive search in the data of its
        ! equilibrium, and in the logarithms of resistivity and conductance, for walls and coils at rest.
        type(flux_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        integer, allocatable :: grid(:)
        status = 1
        if (aligned .or. .not. found_growth > 0 .or. .not. allocated(found_mode%x)) return
        if (free) grid = [nvt, nvz]
        if (eta > 0) then
            call resistive_growth_gradient(found_space, found_chart, gam, 1.0_dp, eta*r0, &
                found_rate/r0, found_mode%x, gradient, status, viscosity*r0, vacuum_grid=grid, &
                surface=found_surface, conductance=found_conductance, kept=found_kept, &
                circuits=found_circuits, drift=ion_drift, parallel_viscosity=parallel_viscosity*r0)
            if (status == 0) call scale_gradient(gradient, r0)
        else
            call flux_eigenvalue_gradient(found_space, found_chart, gam, 1.0_dp, &
                found_mode%lambda, found_mode%x, gradient, status, vacuum_grid=grid, &
                surface=found_surface, conductance=found_conductance, kept=found_kept, &
                circuits=found_circuits)
            ! growth = sqrt(-lambda) r0
            if (status == 0) call scale_gradient(gradient, -r0**2/(2*found_growth))
        end if
    end subroutine found_gradient

    subroutine scale_gradient(gradient, factor)
        type(flux_gradient_t), intent(inout) :: gradient
        real(dp), intent(in) :: factor
        integer :: k
        do k = 1, size(gradient%point)
            gradient%point(k) = flux_point_scaled(gradient%point(k), factor)
        end do
        gradient%conductance = factor*gradient%conductance
        gradient%resistivity = factor*gradient%resistivity
        if (allocated(gradient%wall)) gradient%wall = factor*gradient%wall
        if (allocated(gradient%coils)) gradient%coils = factor*gradient%coils
    end subroutine scale_gradient

    subroutine shorten_period(eq, n)
        ! One toroidal number n of an axisymmetric plasma has the period 2 pi/n. With 3 n
        ! periods it is not its own complex conjugate, which would double the unknowns.
        type(vmec_flux_t), intent(inout) :: eq
        integer, intent(in) :: n(:)
        if (any(abs(eq%state%xn) > 0.5_dp) .or. n(1) == 0 .or. any(n /= n(1))) return
        if (len_trim(wall_file) > 0 .or. len_trim(coil_file) > 0 .or. &
            any(wall_openings(3:, :) > 0)) return
        eq%state%nfp = 3*abs(n(1))
    end subroutine shorten_period

    function packed_edges(eq) result(edges)
        ! Cell edges in rho: equal shares of int (1 + pack sum exp(-((s - s0)/
        ! pack_w)^2) + axis/sqrt(s)) ds on [core, 1], s0 where iota = pack_iota
        ! (bisection).
        type(vmec_flux_t), intent(in) :: eq
        real(dp), allocatable :: edges(:)
        integer, parameter :: nf = 20000
        real(dp) :: sf(0:nf), cum(0:nf), density(nf), s0, lo, hi, target, fl
        type(flux_point_t) :: pt
        integer :: j, i, k
        sf = [(core + (1 - core)*real(i, dp)/nf, i = 0, nf)]
        density = 1 + axis/sqrt((sf(1:) + sf(:nf - 1))/2)
        do k = 1, size(pack_iota)
            if (.not. (pack > 0 .and. abs(pack_iota(k)) > 0)) cycle
            lo = core; hi = 1
            call eq%evaluate(sqrt(lo), 0.0_dp, 0.0_dp, pt); fl = pt%iota - pack_iota(k)
            do j = 1, 60
                s0 = (lo + hi)/2
                call eq%evaluate(sqrt(s0), 0.0_dp, 0.0_dp, pt)
                if ((pt%iota - pack_iota(k))*fl > 0) then
                    lo = s0
                else
                    hi = s0
                end if
            end do
            print '(a,f8.5)', 'family: cells packed at s', s0
            density = density + pack*exp(-(((sf(1:) + sf(:nf - 1))/2 - s0)/pack_w)**2)
        end do
        cum(0) = 0
        do i = 1, nf
            cum(i) = cum(i - 1) + (sf(i) - sf(i - 1))*density(i)
        end do
        allocate(edges(0:cells))
        i = 1
        do j = 0, cells
            target = cum(nf)*j/cells
            do while (i < nf .and. cum(i) < target)
                i = i + 1
            end do
            edges(j) = sqrt(sf(i - 1) + (sf(i) - sf(i - 1))*(target - cum(i - 1)) &
                /(cum(i) - cum(i - 1)))
        end do
        edges(0) = sqrt(core); edges(cells) = 1
    end function packed_edges

    subroutine program_defaults()
        ! Every entry of the namelist, since one run can read several inputs.
        ! A larger core holds a mode that shifts the axis: s = 1e-3 lowers its growth rate by 1 %.
        chart = 'boozer'; aligned = .true.; conjugates = .true.; r0 = 0; core = 1e-6_dp
        bns = 101; bm = 24; bk = 8; bnt = 96; bnz = 64; ntheta = 64; nzeta = 24; growth = 0
        n0 = 2; rows = 0; ksides = 2; mstep = 2; mpad = 3; mabs = 60; cells = 48; search = .true.
        pack = 0; pack_iota = [2.0_dp/3, 0.0_dp, 0.0_dp, 0.0_dp]; pack_w = 0.04_dp; axis = 0
        gam = 5.0_dp/3; delta = 1e-4_dp; target = 0; nmodes = 1
        density = 0; density(0) = 1; conductivity = 0; conductivity(0) = 1
        eta = 0; viscosity = 0; parallel_viscosity = 0; rotation = 0; frequency = 0
        ion_drift = 0; ion_pressure = 0; ion_mass = 2.0141_dp
        free = .false.; nvt = 48; nvz = 24; wall = 0; wall_file = ''; wall_conductance = 0
        wall_openings = 0; coil_file = ''; coil_radius = 0; coil_resistance = 0
        sensor_file = ''; feedback_gain = 0; feedback_phase = 0
        surfaces = 0; nalpha = 16; nzeta0 = 8; points = 1000; turns = 10; wells = 0; ntor = 0
        problem = 'ideal'; mass_density = 0; resistivity = 0; accuracy = 0; bound = 0
        equilibrium_fine = ''
    end subroutine program_defaults

    subroutine device_units(b0)
        ! Settings of the namelist in units of mu0 v_A r0, v_A r0 and v_A/r0
        real(dp), intent(in) :: b0
        real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp), atomic_mass = 1.66053906892e-27_dp, &
            charge = 1.602176634e-19_dp
        unit_rate = b0/sqrt(mu0*mass_density)/r0
        eta = resistivity/(mu0*unit_rate*r0**2)
        viscosity = viscosity/(unit_rate*r0**2)
        parallel_viscosity = parallel_viscosity/(unit_rate*r0**2)
        rotation = rotation/unit_rate; frequency = frequency/unit_rate
        ! Ion inertial length v_A/Omega_i
        ion_drift = ion_pressure*ion_mass*atomic_mass*unit_rate*r0/(charge*b0)
        growth = growth/unit_rate
        wall_conductance = wall_conductance*mu0*unit_rate*r0
        coil_resistance = coil_resistance/(mu0*unit_rate*r0)
        feedback_gain = feedback_gain/unit_rate
        if (problem == 'ideal') then
            eta = 0; viscosity = 0
        end if
    end subroutine device_units

    subroutine read_program_input(path)
        ! Namelist &stability of mhd_stability, in SI units.
        character(*), intent(in) :: path
        character(1024) :: equilibrium, message
        integer :: unit, ios
        namelist /stability/ equilibrium, problem, mass_density, resistivity, n0, rows, &
            ksides, mstep, mpad, mabs, cells, core, pack, pack_iota, pack_w, axis, &
            ntheta, nzeta, chart, aligned, conjugates, bns, bm, bk, bnt, bnz, gam, delta, &
            target, growth, nmodes, density, conductivity, viscosity, r0, free, wall, &
            parallel_viscosity, rotation, frequency, ion_pressure, ion_mass, &
            wall_file, wall_conductance, wall_openings, coil_file, coil_radius, &
            coil_resistance, sensor_file, feedback_gain, feedback_phase, nvt, nvz, &
            surfaces, nalpha, nzeta0, points, turns, wells, ntor, accuracy, bound, equilibrium_fine
        call program_defaults()
        equilibrium = ''
        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call fail('cannot read '//path)
        read(unit, nml=stability, iostat=ios, iomsg=message)
        if (ios /= 0) call fail('&stability: '//trim(message))
        close(unit)
        equilibrium_file = equilibrium
    end subroutine read_program_input

    logical function is_text(path)
        ! netCDF files start with CDF or, as HDF5 files, with byte 137.
        character(*), intent(in) :: path
        character(1) :: first
        integer :: unit, ios
        open(newunit=unit, file=path, status='old', action='read', access='stream', iostat=ios)
        if (ios /= 0) call fail('cannot read '//path)
        read(unit, iostat=ios) first
        close(unit)
        is_text = ios == 0 .and. first /= 'C' .and. iachar(first) < 128
    end function is_text

    subroutine fail(text)
        character(*), intent(in) :: text
        write(error_unit, '(a)') 'error: '//text
        error stop 1
    end subroutine fail

    subroutine print_rate(gamma, md, nd)
        real(dp), intent(in) :: gamma
        integer, intent(in) :: md, nd
        if (unit_rate > 0) print '(a,es11.4,a,2i4)', 'growth rate', gamma*unit_rate, &
            ' 1/s, dominant (m, n)', md, nd
    end subroutine print_rate

    function axis_radius(eq) result(r)
        ! Mean of R over 64 points of the magnetic axis in one period.
        type(vmec_flux_t), intent(in) :: eq
        type(flux_point_t) :: pt
        real(dp) :: r
        integer :: k
        r = 0
        do k = 0, 63
            call eq%evaluate(1e-3_dp, 0.0_dp, 2*acos(-1.0_dp)*k/(64*eq%state%nfp), pt)
            r = r + norm2(pt%x(1:2))/64
        end do
    end function axis_radius

    subroutine add_conjugates(m, n)
        integer, allocatable, intent(inout) :: m(:), n(:)
        integer :: k
        do k = 1, size(m)
            if (any(m == -m(k) .and. n == -n(k))) cycle
            m = [m, -m(k)]; n = [n, -n(k)]
        end do
    end subroutine add_conjugates
end module milca_stability_driver
