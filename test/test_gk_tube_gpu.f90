!> The flux tube on the GPU against the CPU on a random state of the Cyclone segment: right-hand side,
!! tangent, adjoint, steps and sums, on twist-and-shift chains and with periodic modes and collisions. In double precision the two agree to rounding, which checks every
!! loop of the card; in single precision the difference is that of its rounding, a few 1e-7.
!! usage: test_gk_tube_gpu CBC32_EIK
program test_gk_tube_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_rhs, gk_nl_step, gk_nl_dt, &
        gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra
    use milca_gk_tube_gradient, only: gk_nl_product, gk_nl_rhs_jvp, gk_nl_rhs_vjp, GK_PARAMETERS
    use milca_gk_tube_gpu, only: gk_gpu_t, gk_gpu_init, gk_gpu_free, gk_gpu_put, gk_gpu_get, gk_gpu_rhs, gk_gpu_jvp, &
        gk_gpu_vjp, gk_gpu_advance, gk_gpu_diagnose, gk_gpu_sums_t
    implicit none
    integer, parameter :: nz = 32
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: geo
    type(gk_nl_t) :: s
    type(gk_gpu_t) :: g
    type(gk_gpu_sums_t) :: r
    character(512) :: path
    complex(dp), allocatable :: q(:, :, :, :, :), dq(:, :, :, :, :), l(:, :, :, :, :), a(:, :, :, :, :), b(:, :, :, :, :)
    real(dp) :: dpar(GK_PARAMETERS), ap(GK_PARAMETERS), ag(GK_PARAMETERS), bound, t, dt, wg, wp, qi
    real(dp), allocatable :: p2y(:), p2x(:)
    integer :: st, i, steps, m, seeds, case
    logical :: single
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, nz + 1, nz, geo)
    call random_seed(size=seeds)
    call random_seed(put=[(17 + 3*m, m=1, seeds)])
    do case = 1, 2
    block
        type(gk_nl_t) :: fresh
        s = fresh
    end block
    if (case == 2) print '(a)', 'every mode periodic, collisions'
    if (case == 2) then
        s%periodic = .true.; s%x0 = 7; s%nu = 0.3_dp
    end if
    s%nx = 48; s%ny = 24; s%nv = 6; s%nmu = 3; s%y0 = 10; s%fprim = 0.8_dp; s%tprim = 2.49_dp; s%par_fourier = .true.
    s%d_perp = 0.05_dp; s%nu_v = 1; s%nu_v_kpar = .true.; s%damp_ends = 0.1_dp; s%dt_step = 0.02_dp
    call gk_nl_init(s, geo, st)
    if (st /= 0) error stop 'init'
    call random_state(q, 30.0_dp); call random_state(dq, 30.0_dp); call random_state(l, 1.0_dp)
    dpar = [0.3_dp, -0.7_dp, 0.02_dp, 0.4_dp]
    a = q; b = q; p2y = s%ky; p2x = s%kx
    do i = 1, 2
        single = i == 2
        ! 2e-6: ten times the rounding 1.2e-7 of single precision for the transforms of 48 x 24 points
        bound = merge(2e-6_dp, 1e-13_dp, single)
        call gk_gpu_init(g, s, single, .true., st)
        if (st /= 0) error stop 'gk_gpu_init'
        print '(a, l2)', 'single precision', single
        call gk_gpu_put(g, 4, q, st); call gk_gpu_put(g, 5, dq, st); call gk_gpu_put(g, 6, l, st)
        call gk_nl_rhs(s, q, a)
        call gk_gpu_rhs(g, 4, 7, s%dt_step, st); call fetch()
        call check('right-hand side', distance(a, b))
        call gk_nl_rhs_jvp(s, q, dq, dpar, a)
        call gk_gpu_jvp(g, 4, 5, 7, s%dt_step, dpar, st); call fetch()
        call check('tangent', distance(a, b))
        call gk_nl_rhs_vjp(s, q, l, a, ap)
        call gk_gpu_vjp(g, 4, 6, 7, s%dt_step, ag, st); call fetch()
        call check('adjoint', distance(a, b))
        call check('adjoint of the parameters', maxval(abs(ap - ag)/abs(ap)))
        ! Ten adaptive steps, whose lengths follow from the state, and one cut short by the end of the run, which
        ! keeps the end damping of the full step
        call gk_gpu_put(g, 0, q, st)
        s%q = q; s%t = 0
        do steps = 1, 10
            dt = gk_nl_dt(s)
            call gk_nl_step(s, dt)
        end do
        dt = gk_nl_dt(s)
        call gk_nl_step(s, 0.3_dp*dt, dt)
        t = 0
        call gk_gpu_advance(g, t, s%t, steps, dt, st)
        if (st /= 0) error stop 'gk_gpu_advance'
        if (steps /= 11) error stop 'FAIL: number of steps'
        call gk_gpu_get(g, 0, b, st)
        call check('eleven steps', distance(s%q, b)/11)
        call gk_gpu_put(g, 0, s%q, st)
        call gk_gpu_diagnose(g, s, r, st)
        if (st /= 0) error stop 'gk_gpu_diagnose'
        qi = gk_nl_heat_flux(s); call gk_nl_energy(s, s%q, wg, wp); call gk_nl_spectra(s, p2y, p2x)
        call check('heat flux', abs(r%q - qi)/abs(qi)/100)
        call check('heat flux per k_y', abs(sum(r%q_ky) - qi)/abs(qi)/100)
        call check('free energy', max(abs(r%w_g - wg)/wg, abs(r%w_phi - wp)/wp))
        call check('spectra', max(maxval(abs(r%phi2_ky - p2y))/maxval(p2y), maxval(abs(r%phi2_kx - p2x))/maxval(p2x)))
        ! dW/dt against its parts: streaming, mirror force, drift and bracket add nothing
        print '(a, 6es13.5)', 'dW/dt, drive, filter, viscosity, ends, collisions', r%total, r%drive, r%filter, &
            r%viscosity, r%ends, r%collisions
        call check('free-energy balance', abs(r%total - r%drive - r%filter - r%viscosity - r%ends - r%collisions) &
            /(abs(r%drive) + abs(r%filter) + abs(r%viscosity) + abs(r%ends) + abs(r%collisions))/10)
        if (r%filter >= 0 .or. r%viscosity >= 0 .or. r%ends > 0 .or. r%collisions > 0) error stop 'FAIL: dissipation gives energy'
        call gk_gpu_free(g)
    end do
    end do
    print '(a)', 'All tests passed!'
contains
    subroutine fetch()
        if (st /= 0) error stop 'card'
        call gk_gpu_get(g, 7, b, st)
        if (st /= 0) error stop 'gk_gpu_get'
    end subroutine fetch

    real(dp) function distance(x, y)
        complex(dp), intent(in) :: x(:, :, :, :, :), y(:, :, :, :, :)
        distance = sqrt(gk_nl_product(s, x - y, x - y)/gk_nl_product(s, x, x))
    end function distance

    subroutine check(what, d)
        character(*), intent(in) :: what
        real(dp), intent(in) :: d
        print '(2x, a, es10.2)', what, d
        if (.not. d <= bound) error stop 'FAIL'
    end subroutine check

    subroutine random_state(x, amplitude)
        complex(dp), allocatable, intent(out) :: x(:, :, :, :, :)
        real(dp), intent(in) :: amplitude
        real(dp), allocatable :: re(:, :, :, :, :), im(:, :, :, :, :)
        integer :: m
        allocate (re(s%nv, s%nmu, s%nz, s%nkx, s%nky)); allocate (im, mold=re)
        call random_number(re); call random_number(im)
        x = amplitude*cmplx(re - 0.5_dp, im - 0.5_dp, dp)
        do m = 1, s%nkx
            x(:, :, :, m, :) = x(:, :, :, m, :)*spread(s%sf, 4, s%nky)
        end do
        x(:, :, :, 1, 1) = 0
        do m = 1, s%nkx
            if (s%ikx(m) < 0) x(:, :, :, m, 1) = conjg(x(:, :, :, s%conj_kx(m), 1))
        end do
    end subroutine random_state
end program test_gk_tube_gpu
