!> GK0 in the particle representation: the slab ITG growth rate and
!! frequency from delta-f markers equal the dispersion root within three
!! standard errors of the mean over eight seeds.
program test_gk_slab_pic
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_gk_slab, only: gk_slab_t, gk_slab_root
    use milca_gk_slab_pic, only: gk_slab_pic_frequency
    implicit none
    integer, parameter :: nseed = 8, n = 200000
    type(gk_slab_t) :: p
    complex(dp) :: root, w(nseed), mean
    real(dp) :: sre, sim
    integer :: k, st, ok
    p = gk_slab_t(k_par=0.01_dp, b=0.1_dp, omega_star=0.1_dp, eta=5.0_dp, tau=1.0_dp)
    root = (0.008_dp, 0.018_dp)
    call gk_slab_root(p, root, st)
    if (st /= 0) error stop 'root'
    ok = 0
    !$omp parallel do schedule(static) private(st) reduction(+:ok)
    do k = 1, nseed
        call gk_slab_pic_frequency(p, n, int(k, int64), 0.1_dp, 600.0_dp, w(k), st)
        ok = ok + st
    end do
    !$omp end parallel do
    if (ok /= 0) error stop 'pic'
    mean = sum(w)/nseed
    sre = sqrt(sum((real(w) - real(mean))**2)/(nseed - 1)/nseed)
    sim = sqrt(sum((aimag(w) - aimag(mean))**2)/(nseed - 1)/nseed)
    print '(a, 2es16.8)', 'dispersion root      ', root
    print '(a, 2es16.8)', 'PIC mean             ', mean
    print '(a, 2es16.8)', 'standard error (r, i)', sre, sim
    if (abs(real(mean) - real(root)) > 3*sre .or. abs(aimag(mean) - aimag(root)) > 3*sim) &
        error stop 'FAIL: PIC frequency off the root by more than 3 standard errors'
    if (sim > 1e-2_dp*aimag(root)) error stop 'FAIL: statistical error above 1 %'
    print '(a)', 'All tests passed!'
end program test_gk_slab_pic
