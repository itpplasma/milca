program test_radial_current
    !! J^s of an equilibrium whose lambda has too few modes (docs/stability-flux-coordinates.md,
    !! "Radial current").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_set, vmec_flux_free_lambda, &
        vmec_flux_complete_lambda
    use milca_flux_residual, only: flux_residual
    implicit none
    integer, parameter :: ns = 60, nfp = 5
    ! drift of the state with lambda = 0 at rho = 0.7, from derivatives by sympy of
    ! R = 5 + rho cos t + rho^2/20 cos 2t - 0.3 rho cos(t - 5 z),
    ! Z = rho sin t + 0.3 rho sin(t - 5 z),
    ! iota = 0.6 + 0.2 rho^2
    real(dp), parameter :: reference = 1.6934391455448126_dp
    type(vmec_flux_t) :: eq, full, more
    real(dp) :: drift(2), force(2), radial, helical, d, xm(6), xn(6), change
    integer :: status, k, l
    call shape_only(eq)
    call flux_residual(eq, nfp, 0.7_dp, [96, 96], d, radial, helical)
    call require(abs(d - reference) < 1e-6_dp*reference, 'drift without lambda')
    ! The normal equations by transforms against the pointwise curl of B
    full = eq
    call vmec_flux_free_lambda(full, 10, 10, status)
    call require(status == 0, 'lambda')
    call flux_residual(full, nfp, sqrt(20.5_dp/(ns - 1)), [96, 96], d, radial, helical)
    call require(d < 1e-4_dp, 'J^s = 0')
    ! lambda with the modes of R and Z alone, as VMEC has it
    call vmec_flux_free_lambda(eq, 0, 0, status)
    call flux_residual(eq, nfp, 0.7_dp, [96, 96], d, radial, helical)
    call require(d > 0.01_dp, 'too few modes unseen')
    more = eq
    call vmec_flux_complete_lambda(more, drift, force)
    print '(a, 2f9.4, a, 2es10.2)', 'drift', drift, '  radial force', force
    call require(drift(2) < 0.2_dp*drift(1), 'twice the modes of lambda')
    call require((more%state%mnmax > eq%state%mnmax) .eqv. force(2) < force(1), &
        'lambda taken against the force error')
    call vmec_flux_free_lambda(eq, 5, 5, status)
    change = 0
    do k = 1, eq%state%mnmax
        do l = 1, full%state%mnmax
            if (eq%state%m(k) == full%state%m(l) .and. &
                nint(eq%state%xn(k)) == nint(full%state%xn(l))) &
                change = max(change, abs(eq%state%hl(k, 21) - full%state%hl(l, 21)))
        end do
    end do
    call require(change < 1e-3_dp*maxval(abs(full%state%hl(:, 21))), &
        'lambda changes with its modes')
    call vmec_flux_complete_lambda(full, drift, force)
    call require(all(abs(force - force(1)) <= 0) .and. drift(1) < 0.01_dp, &
        'complete lambda replaced')
    print '(a)', 'PASS'
contains
    subroutine shape_only(eq)
        type(vmec_flux_t), intent(out) :: eq
        real(dp) :: c(6, ns, 3), s(ns)
        integer :: j
        s = [((j - 1.0_dp)/(ns - 1), j=1, ns)]
        xm = [0, 1, 2, 1, 0, 2]; xn = [0, 0, 0, 1, 1, 1]*nfp
        c = 0
        c(1, :, 1) = 5; c(2, :, 1) = sqrt(s); c(3, :, 1) = s/20; c(4, :, 1) = -0.3_dp*sqrt(s)
        c(2, :, 2) = sqrt(s); c(4, :, 2) = 0.3_dp*sqrt(s)
        call vmec_flux_set(eq, nfp, xm, xn, c, 0.6_dp + 0.2_dp*s, 0*s, 1.0_dp)
    end subroutine shape_only

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(2a)', 'FAIL: ', what
        error stop 1
    end subroutine require
end program test_radial_current
