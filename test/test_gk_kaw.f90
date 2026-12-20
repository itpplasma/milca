!> GK0, kinetic Alfven wave (docs/gyrokinetics.md): kinetic ions and electrons,
!! A_par from Ampere's law. The discrete spectrum is real, so the damped root
!! is read off the exact initial-value response by linear prediction on four
!! samples, after the ion ballistic transient and before the Hermite
!! recurrence of the electrons, and compared with the root of the 2 x 2
!! dispersion relation in (phi, A). m_e/m_i = 0.01 keeps the electron
!! recurrence 2 pi/(k_par dv_e) beyond the samples; beta_i = 0.1 >> m_e/m_i
!! keeps the kinetic regime.
program test_gk_kaw
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_slab_em, only: gk_em_t, gk_em_response, gk_em_root
    use fortnum_lapack_lu, only: fortnum_zgesv
    use fortnum_lapack_geev, only: fortnum_zgeev
    implicit none
    type(gk_em_t) :: p
    integer, parameter :: q = 4
    complex(dp) :: root, all(3*2*q), local
    real(dp) :: t0, dt, dev
    integer :: m, st
    p%k_par = 0.1_dp; p%k_perp = 0.5_dp; p%beta_i = 0.1_dp
    p%s(2)%m = 0.01_dp
    root = cmplx(p%k_par*sqrt(2/p%beta_i)*sqrt(1 + p%k_perp**2*1.75_dp), -1e-2_dp, dp)
    call gk_em_root(p, root, st)
    if (st /= 0) error stop 'KAW root'
    print '(a, 2es22.13)', 'KAW dispersion root', root
    ! Linear prediction with q exponentials on 2q samples t0 + j dt:
    ! phi_(j+q) = sum_l c_l phi_(j+l); the roots z of z^q - sum c_l z^l give
    ! omega = i log(z)/dt; the one nearest the KAW is compared.
    dt = 0.5_dp
    call gk_em_response(p, [128, 1024], 4, [((40 + 6*m + st*dt, st=0, 2*q - 1), m=0, 2)], &
        all, st)
    if (st /= 0) error stop 'response'
    do m = 0, 2
        t0 = 40 + 6*m
        local = prony(all(2*q*m + 1:2*q*m + 2*q))
        dev = abs(local - root)/abs(root)
        print '(a, f6.1, 2es22.13, es10.2)', 'KAW t, omega, deviation', t0, local, dev
    end do
    if (dev > 1e-6_dp) error stop 'FAIL: KAW response off the dispersion root'
    print '(a)', 'All tests passed!'
contains
    complex(dp) function prony(y) result(best)
        complex(dp), intent(in) :: y(2*q)
        complex(dp) :: h(q, q), c(q, 1), comp(q, q), z(q), work(4*q), dummy(1, 1)
        real(dp) :: rwork(2*q)
        integer :: ipiv(q), i, info
        do i = 1, q
            h(i, :) = y(i:i + q - 1)
            c(i, 1) = y(i + q)
        end do
        call fortnum_zgesv(q, 1, h, q, ipiv, c, q, info)
        comp = 0
        do i = 1, q - 1
            comp(i + 1, i) = 1
        end do
        comp(:, q) = c(:, 1)
        call fortnum_zgeev('N', 'N', q, comp, q, z, dummy, 1, dummy, 1, work, 4*q, rwork, info)
        best = (0, 1)*log(z(1))/dt
        do i = 2, q
            if (abs((0, 1)*log(z(i))/dt - root) < abs(best - root)) best = (0, 1)*log(z(i))/dt
        end do
    end function prony
end program test_gk_kaw
