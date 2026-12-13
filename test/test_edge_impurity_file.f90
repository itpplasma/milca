program test_edge_impurity_file
    ! Trace impurities on a background read from a B1 slab file
    ! (docs/edge-impurities.md). Arguments: the files written from
    ! test/edge_background_slab_33.nml and test/edge_background_slab_129.nml;
    ! the B1 parameters below are those of these namelists.
    ! - Read-back: at the nodes the tabulated n, T and u_par equal B1.
    ! - Parallel derivatives: dT/ds and E_par = -dphi/ds from the splines
    !   converge to the derivatives of B1 (central differences of the B1
    !   profile) with order above two as the z nodes are refined by four.
    ! - Target strips carry the triangles' area and ion flux; the side wall
    !   receives no background ions.
    ! - Monte Carlo on the file background: ledger closure and gross erosion
    !   by background ions per strip, Gamma_w Y(2T_i + e|dphi|).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: elementary_charge_si
    use milca_edge_background, only: b1_t, b1_state_t, b1_setup, b1_chart_point, B1_SLAB, B1_OK
    use milca_edge_atomic_data, only: atomic_eval
    use milca_edge_atomic_fits, only: bohdansky
    use milca_edge_impurity_leaves, only: impact_energy
    use milca_edge_impurity_background
    use milca_edge_impurity_surface, only: WALL_DATA_CONSTANT, WALL_DATA_SET
    use milca_edge_impurity_mc
    use milca_edge_impurity_file, only: imp_file_t, imp_file_read
    implicit none
    real(dp), parameter :: m_c = 12.011_dp, m_d = 2.014_dp
    type(imp_file_t) :: coarse, fine
    type(b1_t) :: b
    character(len=512) :: path
    character(len=:), allocatable :: message
    integer :: status, failures = 0
    real(dp) :: err_coarse(2), err_fine(2)

    if (command_argument_count() /= 2) error stop 'usage: test_edge_impurity_file COARSE FINE'
    b%geometry = B1_SLAB; b%half_length = 10; b%r_wall = 0.6_dp; b%rho_lcfs = 0.5_dp; b%height = 1
    call b1_setup(b, status)
    if (status /= B1_OK) error stop 'B1 setup'
    call get_command_argument(1, path)
    call imp_file_read(trim(path), coarse, status, message)
    if (status /= 0) error stop 'read coarse: '//message
    call get_command_argument(2, path)
    call imp_file_read(trim(path), fine, status, message)
    if (status /= 0) error stop 'read fine: '//message

    call nodes(fine)
    call derivative_errors(coarse, err_coarse)
    call derivative_errors(fine, err_fine)
    print '(a,2es11.3,a,2es11.3)', 'max error dT/ds, dphi/ds: 33 nodes ', err_coarse, &
        ', 129 nodes ', err_fine
    call expect('order of dT/ds above two', log(err_coarse(1)/err_fine(1))/log(4.0_dp) > 2)
    call expect('order of E_par above two', log(err_coarse(2)/err_fine(2))/log(4.0_dp) > 2)
    call strips(fine)
    call transport(fine)
    if (failures > 0) then
        print '(a,i0,a)', 'FAIL ', failures, ' comparisons'
        error stop 1
    end if
    print '(a)', 'PASS edge_impurity_file'

contains

    subroutine expect(what, ok)
        character(*), intent(in) :: what
        logical, intent(in) :: ok
        print '(a,1x,a)', merge('ok  ', 'FAIL', ok), what
        if (.not. ok) failures = failures + 1
    end subroutine

    subroutine close_to(what, value, ref, tol)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, ref, tol
        logical :: ok
        ok = abs(value - ref) <= tol*abs(ref)
        if (.not. ok) print '(a,1x,a,2es16.8)', 'FAIL', what, value, ref
        if (.not. ok) failures = failures + 1
    end subroutine

    ! B1 at chart (x, z), with T in eV.
    subroutine b1_at(x, z, st)
        real(dp), intent(in) :: x, z
        type(b1_state_t), intent(out) :: st
        integer :: s
        call b1_chart_point(b, [x, 0.0_dp, z], st, s)
        if (s /= B1_OK) error stop 'B1 point'
        st%t = st%t/elementary_charge_si
    end subroutine

    ! Values at every node, s and sigma.
    subroutine nodes(f)
        type(imp_file_t), intent(in) :: f
        type(imp_state_t) :: st
        type(b1_state_t) :: ref
        integer :: i, k, n3
        real(dp) :: x, z
        n3 = 129
        do i = 1, 13
            x = 0.05_dp*(i - 1)
            do k = 1, n3
                z = -10 + 20.0_dp*(k - 1)/(n3 - 1)
                call imp_background_eval(f%background, z + 10, st, x)
                call b1_at(x, z, ref)
                call close_to('density at a node', st%n, ref%n, 1e-12_dp)
                call close_to('T_i at a node', st%ti, ref%t, 1e-12_dp)
                call close_to('T_e at a node', st%te, ref%t, 1e-12_dp)
                ! the flow vanishes at the midpoint: absolute, 1e-9 m/s
                if (abs(st%v_b - ref%u_par) > 1e-9_dp) call close_to('flow along b at a node', &
                    st%v_b, ref%u_par, 0.0_dp)
                call close_to('distance to the target', st%s, ref%s_target, 1e-12_dp)
            end do
        end do
        call expect('node values, s and sigma read back', failures == 0)
    end subroutine

    ! Largest error of dT/ds and dphi/ds (along b) between the nodes of the
    ! coarse file, relative to the largest |dT/ds| and |dphi/ds|.
    subroutine derivative_errors(f, err)
        type(imp_file_t), intent(in) :: f
        real(dp), intent(out) :: err(2)
        type(imp_state_t) :: st
        type(b1_state_t) :: p, m
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: x, z, dt, dphi, scale(2), e(2)
        integer :: i, k
        e = 0; scale = 0
        do i = 9, 13
            x = 0.05_dp*(i - 1)
            do k = 1, 32
                ! midpoints of the 33-node grid, away from both targets by h
                z = -10 + 20.0_dp*(k - 0.5_dp)/32
                call b1_at(x, z + h, p)
                call b1_at(x, z - h, m)
                dt = (p%t - m%t)/(2*h)
                dphi = (p%phi - m%phi)/(2*h)
                call imp_background_eval(f%background, z + 10, st, x)
                e = max(e, abs([st%dti - dt, -st%e_b - dphi]))
                scale = max(scale, abs([dt, dphi]))
            end do
        end do
        err = e/scale
    end subroutine

    subroutine strips(f)
        type(imp_file_t), intent(in) :: f
        integer :: e
        call expect('twelve strips per target', size(f%strip_end) == 24)
        do e = 1, 2
            call close_to('strip area per target', sum(f%strip_area, mask=f%strip_end == e), &
                0.6_dp*1.0_dp, 1e-12_dp)
        end do
        call expect('no background ions on the side wall', f%side_ion_rate == 0)
        call expect('mirror symmetric target fluxes', all(abs(pack(f%strip_flux, f%strip_end == 1) - &
            pack(f%strip_flux, f%strip_end == 2)) <= 1e-12_dp*maxval(f%strip_flux)))
        call expect('sheath drop stored', f%sheath_drop /= 0)
    end subroutine

    ! Carbon sputtered by D+ from the strips of the low target, ionised,
    ! diffusing across B to the open boundary at x = 0 and the side wall.
    subroutine transport(f)
        type(imp_file_t), intent(in) :: f
        type(imp_config_t) :: cfg
        type(imp_source_t), allocatable :: src(:)
        type(imp_result_t) :: r
        type(imp_state_t) :: st
        real(dp) :: e0, y, d1, d2, lhs, rhs
        integer :: k, n, s1, status
        n = count(f%strip_end == 1)
        allocate (src(n))
        cfg%z_nuclear = 6; cfg%m_z = m_c; cfg%m_i = m_d
        cfg%cross_field = .true.
        cfg%x_low = f%x_low; cfg%x_high = f%x_high; cfg%nx_bins = n
        cfg%x_low_side = SIDE_OPEN; cfg%x_high_side = SIDE_WALL
        cfg%d_perp = 1
        cfg%nbins = 40
        cfg%t_max = 1
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:6), cfg%rates%recombination(0:6))
        cfg%rates%ionisation = [1e-13_dp, 3e-14_dp, 1e-14_dp, 3e-15_dp, 1e-16_dp, 1e-17_dp, 0.0_dp]
        cfg%rates%recombination = [0.0_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp, 1e-17_dp]
        cfg%sheath_drop = f%sheath_drop
        cfg%target_wall%reflection = WALL_DATA_CONSTANT
        cfg%target_wall%r_n = 0.2_dp; cfg%target_wall%r_e = 0.1_dp
        cfg%target_wall%yield = WALL_DATA_SET
        call bohdansky(cfg%target_wall%y_data, 'C', 'C', s1)
        cfg%target_wall%e_bind = 7.4_dp
        cfg%target_wall%m_impurity = m_c; cfg%target_wall%m_wall = m_c
        cfg%side_wall = cfg%target_wall
        k = 0
        do s1 = 1, size(f%strip_end)
            if (f%strip_end(s1) /= 1) cycle
            k = k + 1
            src(k)%kind = SOURCE_TARGET_SPUTTER; src(k)%wall = WALL_LOW
            src(k)%x = f%strip_x0(s1); src(k)%x_width = f%strip_x1(s1) - f%strip_x0(s1)
            src(k)%flux = f%strip_flux(s1)
            src(k)%m_projectile = m_d
            call bohdansky(src(k)%yield, 'D', 'C', status)
            if (status /= 0) error stop 'yield fit'
        end do
        call imp_run(cfg, f%background, src, 20000, r)
        if (r%status /= IMP_OK) print '(a,i0,a,i0)', 'status ', r%status, ' out of range ', r%out_of_range
        call expect('run status', r%status == IMP_OK)
        lhs = r%launched + r%sputtered + r%roulette
        rhs = r%deposited + sum(r%leaked) + r%in_flight
        call close_to('ledger closure', rhs, lhs, 1e-10_dp)
        do k = 1, n
            call imp_background_eval(f%background, 0.0_dp, st, src(k)%x + src(k)%x_width/2)
            call impact_energy(st%ti, st%te, -abs(f%sheath_drop), 1.0_dp, e0)
            call atomic_eval(src(k)%yield, e0, 0.0_dp, y, d1, d2, s1)
            call close_to('gross erosion by D+ per strip', r%gross_background(k, WALL_LOW), &
                src(k)%flux*y, 1e-12_dp)
        end do
        call expect('ledger and gross erosion per strip', failures == 0)
        print '(a,es11.3,a,es11.3)', 'report deposited ', r%deposited, ', leaked at x = 0 ', &
            r%leaked(LEAK_X_LOW)
    end subroutine
end program test_edge_impurity_file
