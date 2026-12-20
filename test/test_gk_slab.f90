!> GK0, slab ITG (docs/gyrokinetics.md): the most unstable eigenvalue of the
!! Hermite-Laguerre operator of milca_gk_slab converges to the root of the
!! dispersion relation built on the plasma dispersion function.
program test_gk_slab
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_slab, only: gk_slab_t, gk_slab_eigen, gk_slab_root, gk_slab_response
    implicit none
    type(gk_slab_t) :: p
    complex(dp), allocatable :: w(:)
    complex(dp) :: root, best
    real(dp) :: dev(3), worst_ia
    integer, parameter :: npar(3) = [32, 64, 128]
    integer :: k, st
    p = gk_slab_t(k_par=0.01_dp, b=0.1_dp, omega_star=0.1_dp, eta=5.0_dp, tau=1.0_dp)
    do k = 1, size(npar)
        call gk_slab_eigen(p, npar(k), 16, w, st)
        if (st /= 0) error stop 'eigen'
        best = w(maxloc(aimag(w), 1))
        if (k == 1) then
            root = best
            call gk_slab_root(p, root, st)
            if (st /= 0) error stop 'root'
        end if
        dev(k) = abs(best - root)/abs(root)
        print '(a, i5, 2es22.13, es10.2)', 'n_par, omega, gamma, deviation', npar(k), best, dev(k)
    end do
    print '(a, 2es22.13)', 'dispersion root', root
    if (aimag(root) <= 0) error stop 'FAIL: ITG not unstable'
    if (dev(3) > 1e-6_dp) error stop 'FAIL: eigenvalue off the dispersion root'
    call ion_acoustic()
    print '(a)', 'All tests passed!'
contains
    !> Ion-acoustic Landau damping (omega_star = 0, b = 0): the discrete
    !> spectrum is real, so the damped root is read off the initial-value
    !> response after the ballistic transient and before the Hermite
    !> recurrence. A symmetric initial value excites the pair -conj(omega),
    !> omega; linear prediction on four samples t + j dt,
    !> phi_(j+2) = a1 phi_(j+1) + a0 phi_j, gives both, z^2 = a1 z + a0,
    !> omega = i log(z)/dt.
    subroutine ion_acoustic()
        type(gk_slab_t) :: q
        complex(dp) :: root, phi(4), a0, a1, det, z, local
        real(dp) :: t0, dt
        integer :: m, st2
        q = gk_slab_t(k_par=1.0_dp, b=0.0_dp, omega_star=0.0_dp, eta=0.0_dp, tau=10.0_dp)
        root = cmplx(sqrt(q%tau + 3), -0.05_dp, dp)
        call gk_slab_root(q, root, st2)
        if (st2 /= 0) error stop 'ion-acoustic root'
        dt = 0.2_dp
        do m = 0, 4
            t0 = 6 + 2*m
            call gk_slab_response(q, 256, 1, [(t0 + st2*dt, st2=0, 3)], phi, st2)
            if (st2 /= 0) error stop 'response'
            det = phi(2)*phi(2) - phi(1)*phi(3)
            a1 = (phi(3)*phi(2) - phi(1)*phi(4))/det
            a0 = (phi(2)*phi(4) - phi(3)*phi(3))/det
            z = (a1 + sqrt(a1*a1 + 4*a0))/2
            local = (0, 1)*log(z)/dt
            if (real(local) < 0) local = (0, 1)*log((a1 - sqrt(a1*a1 + 4*a0))/2)/dt
            print '(a, f6.1, 2es22.13, es10.2)', 'ion acoustic t, omega, deviation', t0, &
                local, abs(local - root)/abs(root)
            worst_ia = abs(local - root)/abs(root)
        end do
        print '(a, 2es22.13)', 'ion-acoustic root', root
        if (worst_ia > 1e-6_dp) error stop 'FAIL: ion-acoustic response off the Landau root'
    end subroutine ion_acoustic
end program test_gk_slab
