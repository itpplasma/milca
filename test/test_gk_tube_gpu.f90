!> The flux tube on the GPU against the CPU on a random state of the Cyclone segment: right-hand side,
!! tangent, adjoint, steps and sums, on twist-and-shift chains and with periodic modes and collisions. In double precision the two agree to rounding, which checks every
!! loop of the card; in single precision the difference is that of its rounding, a few 1e-7.
!! usage: test_gk_tube_gpu CBC32_EIK
program test_gk_tube_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_rhs, gk_nl_step, gk_nl_dt, &
        gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra, gk_nl_random_state
    use milca_gk_tube_gradient, only: gk_nl_product, gk_nl_rhs_jvp, gk_nl_rhs_vjp, GK_PARAMETERS
    use milca_gk_tube_gpu, only: gk_gpu_t, gk_gpu_init, gk_gpu_free, gk_gpu_put, gk_gpu_get, gk_gpu_rhs, gk_gpu_jvp, &
        gk_gpu_vjp, gk_gpu_advance, gk_gpu_diagnose, gk_gpu_sums_t, gk_gpu_group_t, gk_gpu_join, gk_gpu_part, &
        gk_gpu_group_rhs, gk_gpu_group_jvp, gk_gpu_group_vjp, gk_gpu_group_advance, gk_gpu_group_diagnose
    use milca_gk_tube_species, only: gk_plasma_t, gk_state_t, gk_plasma_init, gk_plasma_rhs, gk_plasma_step, gk_plasma_dt, &
        gk_plasma_jvp, gk_plasma_vjp, gk_plasma_energy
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
        s%periodic = .true.; s%x0 = 7; s%nu = 0.3_dp; s%v2_hermite = .true.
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
    call many_velocities()
    call plasma()
    print '(a)', 'All tests passed!'
contains
    !> A column of 96 x 34 velocities, which does not fit into the 48 kB of shared memory of a block.
    subroutine many_velocities()
        type(gk_nl_t) :: fresh
        print '(a)', '96 x 34 velocities'
        s = fresh
        s%nx = 8; s%ny = 4; s%nv = 96; s%nmu = 34; s%y0 = 10; s%fprim = 0.8_dp; s%tprim = 2.49_dp; s%par_fourier = .true.
        s%d_perp = 0.05_dp; s%nu_v = 1; s%nu_v_kpar = .true.; s%damp_ends = 0.1_dp; s%dt_step = 0.02_dp; s%nu = 0.3_dp
        call gk_nl_init(s, geo, st)
        if (st /= 0) error stop 'init'
        call random_state(q, 1.0_dp); call random_state(l, 1.0_dp)
        a = q; b = q; bound = 1e-12_dp
        call gk_gpu_init(g, s, .false., .true., st)
        if (st /= 0) error stop 'gk_gpu_init'
        call gk_gpu_put(g, 4, q, st); call gk_gpu_put(g, 6, l, st)
        call gk_nl_rhs(s, q, a)
        call gk_gpu_rhs(g, 4, 7, s%dt_step, st); call fetch()
        call check('right-hand side', distance(a, b))
        call gk_nl_rhs_vjp(s, q, l, a, ap)
        call gk_gpu_vjp(g, 4, 6, 7, s%dt_step, ag, st); call fetch()
        call check('adjoint', distance(a, b))
        call gk_gpu_free(g)
        ! exp(-v^2/4 - mu B/2) of the largest velocities is zero in single precision
        call gk_nl_random_state(s, 1.0_dp, 1); q = s%q
        call gk_nl_random_state(s, 1.0_dp, 2); l = s%q
        bound = 4e-6_dp    ! the sums over 96 velocities add rounding to that of the transforms
        call gk_gpu_init(g, s, .true., .true., st)
        if (st /= 0) error stop 'gk_gpu_init'
        call gk_gpu_put(g, 4, q, st); call gk_gpu_put(g, 6, l, st); call gk_gpu_put(g, 0, q, st)
        call gk_nl_rhs_vjp(s, q, l, a, ap)
        call gk_gpu_vjp(g, 4, 6, 7, s%dt_step, ag, st); call fetch()
        call check('adjoint in single precision', distance(a, b))
        call gk_gpu_diagnose(g, s, r, st)
        if (st /= 0) error stop 'gk_gpu_diagnose'
        call gk_nl_energy(s, q, wg, wp)
        call check('free energy in single precision', max(abs(r%w_g - wg)/wg, abs(r%w_phi - wp)/wp))
        call gk_gpu_free(g)
    end subroutine many_velocities

    !> Ions and electrons with fluctuations of phi and A, sharing both fields.
    subroutine plasma()
        type(gk_plasma_t) :: p
        type(gk_gpu_group_t) :: c
        type(gk_gpu_sums_t), allocatable :: sums(:)
        type(gk_state_t), dimension(2) :: x, dx, y, u, h
        real(dp) :: dp_(GK_PARAMETERS, 2), one(GK_PARAMETERS, 2), two(GK_PARAMETERS, 2), heat(2), energy, gamma, parts
        integer :: n
        print '(a)', 'ions and electrons, phi and A'
        allocate (p%s(2)); p%beta = 0.01_dp
        p%s%nx = 24; p%s%ny = 12; p%s%nv = 6; p%s%nmu = 3; p%s%y0 = 10; p%s%fprim = 0.8_dp; p%s%tprim = [2.49_dp, 1.5_dp]
        p%s%par_fourier = .true.; p%s%d_perp = 0.05_dp; p%s%nu_v = 1; p%s%nu_v_kpar = .true.; p%s%damp_ends = 0.1_dp
        p%s%nu = [0.1_dp, 0.3_dp]; p%s%dt_step = 0.01_dp; p%s%ends_step = 0.01_dp
        p%s(1)%temperature = 1.3_dp; p%s(2)%charge = -1; p%s(2)%mass = 0.01_dp
        call gk_plasma_init(p, geo, st)
        if (st /= 0) error stop 'gk_plasma_init'
        s = p%s(1)
        do n = 1, 2
            call random_state(x(n)%q, 1.0_dp); call random_state(dx(n)%q, 1.0_dp); call random_state(u(n)%q, 1.0_dp)
            y(n)%q = x(n)%q
        end do
        dp_(:, 1) = dpar; dp_(:, 2) = -dpar
        do i = 1, 2
            single = i == 2
            bound = merge(4e-6_dp, 2e-13_dp, single); p%s%dt_step = 0.01_dp
            call gk_gpu_join(c, p, single, .true., st)
            if (st /= 0) error stop 'gk_gpu_join'
            print '(a, l2)', 'single precision', single
            do n = 1, 2
                call gk_gpu_put(c%g(n), 4, x(n)%q, st); call gk_gpu_put(c%g(n), 5, dx(n)%q, st); call gk_gpu_put(c%g(n), 6, u(n)%q, st)
            end do
            call gk_plasma_rhs(p, x, y)
            call gk_gpu_group_rhs(c, 4, 7, 0.01_dp, st); call compare(c, y, 'right-hand side', 7)
            call gk_plasma_jvp(p, x, dx, dp_, y)
            call gk_gpu_group_jvp(c, 4, 5, 7, 0.01_dp, dp_, st); call compare(c, y, 'tangent', 7)
            call gk_plasma_vjp(p, x, u, y, one)
            call gk_gpu_group_vjp(c, p, 4, 6, 7, 0.01_dp, two, st); call compare(c, y, 'adjoint', 7)
            call check('adjoint of the parameters', maxval(abs(one - two))/maxval(abs(one)))
            y = x
            do steps = 1, 10
                dt = gk_plasma_dt(p, y)
                call gk_plasma_step(p, y, dt)
                if (steps == 1) t = 0
                t = t + dt
            end do
            do n = 1, 2
                call gk_gpu_put(c%g(n), 0, x(n)%q, st)
            end do
            wg = 0
            call gk_gpu_group_advance(c, wg, t, steps, dt, st)
            if (steps < 10 .or. steps > 11) error stop 'FAIL: number of steps'
            call compare(c, y, 'ten steps', 0, 10)
            do n = 1, 2
                call gk_gpu_put(c%g(n), 0, y(n)%q, st)
            end do
            call gk_plasma_energy(p, y, h, energy, heat)
            call gk_gpu_group_diagnose(c, p, dt, sums, st)
            if (st /= 0) error stop 'gk_gpu_group_diagnose'
            call check('free energy', abs(sum(sums%w) - energy)/energy)
            call check('heat fluxes', maxval(abs(sums%q - heat))/maxval(abs(heat))/10)
            qi = gk_nl_heat_flux(p%s(2), gamma)
            call check('particle fluxes', max(abs(sums(2)%gamma - gamma), abs(sums(1)%gamma - gamma))/maxval(abs(heat)))
            parts = sum(sums%drive + sums%filter + sums%viscosity + sums%ends + sums%collisions)
            print '(a, 6es13.5)', 'dW/dt, drive, filter, viscosity, ends, collisions', sum(sums%total), sum(sums%drive), &
                sum(sums%filter), sum(sums%viscosity), sum(sums%ends), sum(sums%collisions)
            call check('free-energy balance', abs(sum(sums%total) - parts)/sum(abs(sums%drive) + abs(sums%filter) &
                + abs(sums%viscosity) + abs(sums%ends) + abs(sums%collisions))/10)
            call gk_gpu_part(c)
        end do
    end subroutine plasma

    subroutine compare(c, y, what, place, steps)
        type(gk_gpu_group_t), intent(in) :: c
        type(gk_state_t), intent(in) :: y(2)
        character(*), intent(in) :: what
        integer, intent(in) :: place
        integer, intent(in), optional :: steps !! the error is that per step
        complex(dp), allocatable :: z(:, :, :, :, :)
        real(dp) :: far
        integer :: m
        if (st /= 0) error stop 'card'
        far = 0
        do m = 1, 2
            allocate (z, mold=y(m)%q)
            call gk_gpu_get(c%g(m), place, z, st)
            if (st /= 0) error stop 'gk_gpu_get'
            far = max(far, distance(y(m)%q, z))
            deallocate (z)
        end do
        if (present(steps)) far = far/steps
        call check(what, far)
    end subroutine compare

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
