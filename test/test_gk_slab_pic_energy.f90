!> GK0 energy (6): without drive the delta-f markers conserve W exactly in
!! time, so the RK4 defect after a fixed time falls as dt^5 (the amplitude
!! factor of RK4 is 1 - (lambda dt)^6/144 per step).
program test_gk_slab_pic_energy
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_gk_slab, only: gk_slab_t
    use milca_gk_slab_pic, only: gk_slab_pic_energy
    implicit none
    type(gk_slab_t) :: p
    real(dp) :: w0, w1, dt, defect(4), order
    integer :: k
    p = gk_slab_t(k_par=1.0_dp, b=0.1_dp, omega_star=0.0_dp, eta=0.0_dp, tau=1.0_dp)
    dt = 0.2_dp
    do k = 1, 4
        call gk_slab_pic_energy(p, 20000, 1_int64, dt, 20.0_dp, w0, w1)
        defect(k) = abs(w1 - w0)/w0
        print '(a, f7.4, a, es12.4)', 'dt ', dt, '  |dW|/W ', defect(k)
        dt = dt/2
    end do
    order = log(defect(3)/defect(4))/log(2.0_dp)
    print '(a, f7.3)', 'observed order ', order
    if (abs(order - 5) > 0.1_dp) error stop 'FAIL: energy defect not O(dt^5)'
    if (defect(4) > 1e-6_dp) error stop 'FAIL: energy defect at dt = 0.025'
    print '(a)', 'All tests passed!'
end program test_gk_slab_pic_energy
