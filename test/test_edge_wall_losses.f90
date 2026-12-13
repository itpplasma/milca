program test_edge_wall_losses
    ! Thermal test ions between absorbing walls: the continuum solution against
    ! its exact particle balance, the collisionless energy per lost particle
    ! 3T/2, the diffusive limit tau = l^2/(3 D) with a first-order Milne
    ! correction, and the Monte Carlo extrapolated in the time step; the
    ! sheath sample against the floating-sheath transmission.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_collop, only: collop_species_t, collop_qe, collop_nuhat, collop_vth
    use milca_edge_wall_slab
    use milca_edge_wall_mc
    use milca_species, only: electron_mass_si
    use milca_edge_background_leaves, only: sheath_floating
    implicit none
    real(dp), parameter :: edges(0:8) = [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp, &
        3.0_dp, 4.0_dp, 5.0_dp], lnl = 15
    type(collop_species_t) :: sp
    type(wall_slab_t) :: c, c2
    real(dp) :: lam, dev3, dev4, phi, g_e, g_i, g, f, f_se, e, e_se
    integer :: status

    sp = collop_species_t(m=3.3435837768e-27_dp, z=1, n=1e19_dp, t=20*collop_qe)
    lam = collop_vth(sp)/collop_nuhat(sp, sp, lnl)
    call solve(1.0_dp, 16, c)
    call require(abs(c%balance) < 1e-10_dp, 'outflow equals the source')
    call solve(1.0_dp, 32, c2)
    call close(c%energy, c2%energy, 1e-3_dp, 'pitch resolution 16 -> 32')
    call close(c%tau, c2%tau, 3e-3_dp, 'pitch resolution 16 -> 32 (tau)')

    ! Collisionless limit: every particle leaves with its birth energy.
    call solve(0.01_dp, 32, c)
    call close(c%energy, 1.5_dp, 7e-3_dp, 'collisionless energy 3/2 T')
    ! Diffusive limit with the extrapolation length: (tau 3 D/l^2 - 1) nu*
    ! is constant to first order in 1/nu*.
    call solve(1e3_dp, 16, c)
    dev3 = c%tau*3*c%d_eff/(5e2_dp*lam)**2 - 1
    call solve(1e4_dp, 16, c)
    dev4 = c%tau*3*c%d_eff/(5e3_dp*lam)**2 - 1
    call require(dev4 < 3e-3_dp, 'diffusive limit tau = l^2/(3 D)')
    call close(10*dev4, dev3, 0.02_dp, 'first-order Milne correction')

    call compare(0.3_dp)
    call compare(3.0_dp)

    ! Floating sheath of deuterium at T_i = T_e: e^-phi transmitted, 2 + phi
    ! per electron at the entrance (gamma_e).
    call sheath_floating(electron_mass_si/sp%m, 1.0_dp, phi, g_e, g_i, g)
    call wall_mc_sheath(phi, 4000000, 3_int64, f, f_se, e, e_se)
    call require(abs(f - exp(-phi)) < 4*f_se, 'transmitted fraction exp(-phi)')
    call require(abs(e - g_e) < 4*e_se, 'energy per electron gamma_e = 2 + phi')
    print '(a)', 'thermal test-ion wall losses: continuum, limits, Monte Carlo, sheath'

contains

    subroutine solve(nustar, nxi, res)
        real(dp), intent(in) :: nustar
        integer, intent(in) :: nxi
        type(wall_slab_t), intent(out) :: res
        call wall_slab_solve(sp, lnl, nustar*lam/2, edges, 5, nxi, res, status)
        call require(status == WALL_SLAB_OK, 'continuum solve')
    end subroutine solve

    ! Monte Carlo at dt and dt/2 with independent seeds, extrapolated
    ! linearly to dt = 0, against the continuum with 32 ordinates.
    subroutine compare(nustar)
        real(dp), intent(in) :: nustar
        type(wall_mc_t) :: m1, m2
        type(wall_slab_t) :: r
        real(dp) :: tau, tau_se, en, en_se
        call solve(nustar, 32, r)
        call wall_mc_slab(nustar/2, 1.0_dp, 40000, 0.04_dp, 11_int64, m1, status)
        call wall_mc_slab(nustar/2, 1.0_dp, 40000, 0.02_dp, 12_int64, m2, status)
        call require(m1%stuck + m2%stuck == 0, 'every marker reaches a wall')
        tau = 2*m2%tau - m1%tau
        tau_se = sqrt(4*m2%tau_se**2 + m1%tau_se**2)
        en = 2*m2%energy - m1%energy
        en_se = sqrt(4*m2%energy_se**2 + m1%energy_se**2)
        call require(abs(tau - r%tau*r%nuhat) < 4*tau_se + 2e-3_dp*tau, &
            'Monte Carlo loss time against the continuum')
        call require(abs(en - r%energy) < 4*en_se + 2e-3_dp*en, &
            'Monte Carlo energy per lost particle against the continuum')
    end subroutine compare

    subroutine close(a, b, rel, what)
        real(dp), intent(in) :: a, b, rel
        character(*), intent(in) :: what
        if (abs(a - b) > rel*abs(b)) then
            print '(a,2es24.16)', 'FAILED: '//what, a, b
            error stop 1
        end if
    end subroutine close

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require
end program test_edge_wall_losses
