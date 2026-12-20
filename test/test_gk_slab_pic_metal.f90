!> GK0 particle representation, Metal (float32) against the CPU (float64) on
!! the slab ITG of test_gk_slab_pic: eight seeds of 2e5 markers. Both use the
!! same markers, so the per-seed difference is float32 rounding. Only the
!! n_w = 1200 steps of the fit window and the two phi readings enter
!! omega = i log(phi_b/phi_a)/T_w; earlier errors scale phi_a and phi_b
!! alike. One step rounds at most K = 4 (25 + m) + 4 times along its longest
!! path (per stage 19 + m for the two-pass sum of phi, m = ceil(N/256^2), and
!! 6 for the marker update; 4 for the RK4 combination), so to first order,
!! with unit condition of the dominant mode and no cancellation in the sum,
!!   |omega_Metal - omega_CPU| <= (n_w + 2) gamma_K / T_w,  gamma_K = K u/(1 - K u),
!! u = 2^-24. The means agree with each other within the standard error and
!! with the dispersion root within three. Skipped (exit 77) without Metal.
program test_gk_slab_pic_metal
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_metal, only: metal_context_t, metal_finalize, metal_init
    use fortnum_status, only: fortnum_status_t, FORTNUM_NOT_IMPLEMENTED, FORTNUM_OK
    use milca_gk_slab, only: gk_slab_t, gk_slab_root
    use milca_gk_slab_pic, only: gk_slab_pic_frequency
    use milca_gk_slab_pic_metal, only: gk_slab_pic_metal_frequency
    implicit none
    integer, parameter :: nseed = 8, n = 200000
    real(dp), parameter :: dt = 0.1_dp, t_end = 600.0_dp
    type(gk_slab_t) :: p
    type(metal_context_t) :: ctx
    type(fortnum_status_t) :: status
    complex(dp) :: root, w_cpu(nseed), w_gpu(nseed), m_cpu, m_gpu
    real(dp) :: sre, sim, t_cpu, t_gpu, t0, bound, gamma_k
    integer :: k, st, ok, n_w, kr
    call metal_init(ctx, status)
    if (status%code == FORTNUM_NOT_IMPLEMENTED) then
        print '(a)', 'SKIP: '//trim(status%msg)
        stop 77
    end if
    if (status%code /= FORTNUM_OK) error stop 'metal_init'
    p = gk_slab_t(k_par=0.01_dp, b=0.1_dp, omega_star=0.1_dp, eta=5.0_dp, tau=1.0_dp)
    root = (0.008_dp, 0.018_dp)
    call gk_slab_root(p, root, st)
    if (st /= 0) error stop 'root'

    t0 = wall()
    ok = 0
    !$omp parallel do schedule(static) private(st) reduction(+:ok)
    do k = 1, nseed
        call gk_slab_pic_frequency(p, n, int(k, int64), dt, t_end, w_cpu(k), st)
        ok = ok + st
    end do
    !$omp end parallel do
    t_cpu = wall() - t0
    if (ok /= 0) error stop 'cpu'

    t0 = wall()
    do k = 1, nseed
        call gk_slab_pic_metal_frequency(ctx, p, n, int(k, int64), dt, t_end, w_gpu(k), &
            status)
        if (status%code /= FORTNUM_OK) then
            print '(a)', trim(status%msg)
            error stop 'metal'
        end if
    end do
    t_gpu = wall() - t0
    call metal_finalize(ctx)

    m_cpu = sum(w_cpu)/nseed
    m_gpu = sum(w_gpu)/nseed
    sre = sqrt(sum((real(w_cpu) - real(m_cpu))**2)/(nseed - 1)/nseed)
    sim = sqrt(sum((aimag(w_cpu) - aimag(m_cpu))**2)/(nseed - 1)/nseed)
    print '(a, 2es16.8)', 'dispersion root           ', root
    print '(a, 2es16.8)', 'CPU float64 mean          ', m_cpu
    print '(a, 2es16.8)', 'Metal float32 mean        ', m_gpu
    print '(a, 2es16.8)', 'standard error (r, i)     ', sre, sim
    do k = 1, nseed
        print '(a, i0, a, 2es11.3)', 'seed ', k, ' Metal - CPU ', w_gpu(k) - w_cpu(k)
    end do
    n_w = nint(t_end/dt)/5
    kr = 4*(25 + ceiling(real(n, dp)/256.0_dp**2)) + 4
    gamma_k = kr*2.0_dp**(-24)/(1 - kr*2.0_dp**(-24))
    bound = (n_w + 2)*gamma_k/(n_w*dt)
    print '(a, es11.3)', 'per-seed rounding bound   ', bound
    print '(a, 2f9.3)', 'wall clock CPU, Metal (s) ', t_cpu, t_gpu
    if (maxval(abs(real(w_gpu - w_cpu))) > bound .or. &
        maxval(abs(aimag(w_gpu - w_cpu))) > bound) &
        error stop 'FAIL: per-seed Metal - CPU difference above the float32 bound'
    if (abs(real(m_gpu - m_cpu)) > sre .or. abs(aimag(m_gpu - m_cpu)) > sim) &
        error stop 'FAIL: Metal mean off the CPU mean by more than one standard error'
    if (abs(real(m_gpu) - real(root)) > 3*sre .or. abs(aimag(m_gpu) - aimag(root)) > 3*sim) &
        error stop 'FAIL: Metal frequency off the root by more than 3 standard errors'
    print '(a)', 'All tests passed!'
contains
    real(dp) function wall()
        integer(int64) :: count, rate
        call system_clock(count, rate)
        wall = real(count, dp)/rate
    end function wall
end program test_gk_slab_pic_metal
