!> Free-energy balance and derivatives of the nonlinear flux tube on a random state of the Cyclone segment.
!! (1) Streaming on the periodic chain, mirror force, drift and bracket keep the free energy W = W_g + W_phi:
!!     dW/dt = (h, dq/dt) = tprim Q' - dissipation, with the drive from the heat flux of gk_nl_heat_flux.
!! (2) JVP of right-hand side and step against central differences in state and parameters, whose
!!     error falls with the second power of the step for the quadratic right-hand side: here to rounding.
!! (3) VJP against JVP by (l, J dq) = (J^T l, dq), with filters, end damping and collisions.
!! (4) Frequency and quasilinear weight of the dominant mode: the derivatives of milca_gk_tube_modes against central
!!     differences of modes found anew.
!! usage: test_gk_tube_gradient CBC32_EIK
program test_gk_tube_gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_segment, gk_nl_rhs, gk_nl_step, &
        gk_nl_fields, gk_nl_heat_flux, gk_nl_energy
    use milca_gk_tube_gradient, only: gk_nl_product, gk_nl_adjoint_total, gk_nl_rhs_jvp, gk_nl_rhs_vjp, gk_nl_step_jvp, gk_nl_step_vjp, &
        GK_PARAMETERS
    use milca_gk_tube_modes, only: gk_nl_mode_t, gk_nl_mode, gk_nl_mode_gradient
    implicit none
    integer, parameter :: nz = 32
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    integer :: st, variant, m, seeds
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, nz + 1, nz, g)
    call random_seed(size=seeds)
    call random_seed(put=[(17 + 3*m, m=1, seeds)])
    call balance()
    do variant = 1, 3
        call derivatives(variant)
    end do
    call mode_derivatives()
    print '(a)', 'All tests passed!'
contains
    subroutine setup(s, variant)
        type(gk_nl_t), intent(out) :: s
        integer, intent(in) :: variant
        s%nx = 24; s%ny = 12; s%nv = 6; s%nmu = 3; s%y0 = 10
        s%fprim = 0.8_dp; s%tprim = 2.49_dp; s%par_fourier = .true.
        s%d_perp = 0.05_dp; s%nu_v = 1; s%nu_v_kpar = variant /= 2; s%damp_ends = 0.1_dp; s%dt_step = 0.05_dp
        if (variant == 2) s%nu_mu = 0.3_dp
        if (variant == 3) then
            s%nu = 0.1_dp; s%v2_hermite = .true.
            s%ends_step = 0.02_dp  ! another rate at the ends than that of the step
        end if
        call gk_nl_init(s, g, st)
        if (st /= 0) error stop 'init'
    end subroutine setup

    subroutine random_state(s, q, amplitude)
        type(gk_nl_t), intent(in) :: s
        complex(dp), allocatable, intent(out) :: q(:, :, :, :, :)
        real(dp), intent(in) :: amplitude
        real(dp), allocatable :: re(:, :, :, :, :), im(:, :, :, :, :)
        integer :: i
        allocate (re(s%nv, s%nmu, s%nz, s%nkx, s%nky)); allocate (im, mold=re)
        call random_number(re); call random_number(im)
        q = amplitude*cmplx(re - 0.5_dp, im - 0.5_dp, dp)
        do i = 1, s%nkx
            q(:, :, :, i, :) = q(:, :, :, i, :)*spread(s%sf, 4, s%nky)
        end do
        q(:, :, :, 1, 1) = 0
        do i = 1, s%nkx
            if (s%ikx(i) < 0) q(:, :, :, i, 1) = conjg(q(:, :, :, s%conj_kx(i), 1))
        end do
    end subroutine random_state

    subroutine balance()
        type(gk_nl_t) :: s
        complex(dp), allocatable :: q(:, :, :, :, :), dq(:, :, :, :, :), h(:, :, :, :, :)
        real(dp) :: rate, flux, size_w, wg(2), wp(2), eps
        integer :: i, j, k
        call setup(s, 1)
        s%d_perp = 0; s%hyp = 0; s%nu_v = 0; s%damp_ends = 0
        ! Pressure a quarter period off the density gives every mode a flux of one sign
        call random_state(s, q, 0.01_dp)
        do i = 2, s%nkx*s%nky
            j = 1 + (i - 1)/s%nkx; m = i - (j - 1)*s%nkx
            do k = 1, s%nz
                q(:, :, k, m, j) = q(1, 1, k, m, j)*(1 + merge(0, 1, j == 1)*(0, 1)*(s%en(:, :, k) - 1.5_dp))*s%sf(:, :, k)
            end do
        end do
        s%q = q
        allocate (dq, mold=q)
        call gk_nl_rhs(s, q, dq)
        h = q
        call gk_nl_adjoint_total(s, h)
        rate = gk_nl_product(s, h, dq)
        size_w = sqrt(gk_nl_product(s, h, h)*gk_nl_product(s, dq, dq))
        ! The flux divides by <|grad x|>, the free energy does not
        flux = gk_nl_heat_flux(s)*s%fluxfac(1)**(-1)*s%wz(1)
        print '(a, 2es20.12, a, es9.2)', 'dW/dt, tprim Q', rate, s%tprim*flux, '  difference over size', &
            abs(rate - s%tprim*flux)/size_w
        ! Rounding of 2e6 terms, far below the drive
        if (abs(rate - s%tprim*flux) > 1e-15_dp*size_w) error stop 'FAIL: free-energy balance'
        if (abs(rate) < 1e-4_dp*size_w) error stop 'FAIL: balance without content'
        ! Exact at any size for a quadratic form
        eps = sqrt(gk_nl_product(s, q, q)/gk_nl_product(s, dq, dq))
        call gk_nl_energy(s, q + eps*dq, wg(1), wp(1)); call gk_nl_energy(s, q - eps*dq, wg(2), wp(2))
        print '(a, es9.2)', 'dW/dt of gk_nl_energy, relative', abs((wg(1) + wp(1) - wg(2) - wp(2))/(2*eps) - rate)/abs(rate)
        if (abs((wg(1) + wp(1) - wg(2) - wp(2))/(2*eps) - rate) > 1e-9_dp*abs(rate)) error stop 'FAIL: energy of the balance'
    end subroutine balance

    subroutine derivatives(variant)
        integer, intent(in) :: variant
        type(gk_nl_t) :: s, sp
        complex(dp), allocatable :: q(:, :, :, :, :), dq(:, :, :, :, :), l(:, :, :, :, :), jq(:, :, :, :, :), jl(:, :, :, :, :), &
            rp(:, :, :, :, :), rm(:, :, :, :, :)
        real(dp) :: dpar(GK_PARAMETERS), apar(GK_PARAMETERS), eps, err, a, b
        real(dp), parameter :: dt = 0.05_dp
        call setup(s, variant)
        ! Of a size at which bracket and linear terms are alike
        call random_state(s, q, 30.0_dp); call random_state(s, dq, 30.0_dp); call random_state(s, l, 1.0_dp)
        dpar = [0.3_dp, -0.7_dp, 0.02_dp, 0.4_dp]
        allocate (jq, jl, rp, rm, mold=q)
        eps = 1e-3_dp
        call perturbed(sp, variant, eps*dpar); call gk_nl_rhs(sp, q + eps*dq, rp)
        call perturbed(sp, variant, -eps*dpar); call gk_nl_rhs(sp, q - eps*dq, rm)
        rp = (rp - rm)/(2*eps)
        call gk_nl_rhs_jvp(s, q, dq, dpar, jq)
        err = sqrt(gk_nl_product(s, jq - rp, jq - rp)/gk_nl_product(s, jq, jq))
        call gk_nl_rhs_vjp(s, q, l, jl, apar)
        a = gk_nl_product(s, l, jq); b = gk_nl_product(s, jl, dq) + sum(apar*dpar)
        print '(a, i2, a, es9.2, a, es9.2)', 'variant', variant, '  rhs: JVP against differences', err, '   pairing', abs(a - b)/abs(a)
        if (err > 1e-10_dp) error stop 'FAIL: JVP of the right-hand side'
        if (abs(a - b) > 1e-11_dp*abs(a)) error stop 'FAIL: VJP of the right-hand side'
        jq = dq
        call gk_nl_step_jvp(s, q, dt, jq, dpar)
        eps = 1e-4_dp
        call perturbed(sp, variant, eps*dpar); sp%q = q + eps*dq; call gk_nl_step(sp, dt); rp = sp%q
        call perturbed(sp, variant, -eps*dpar); sp%q = q - eps*dq; call gk_nl_step(sp, dt); rm = sp%q
        rp = (rp - rm)/(2*eps)
        err = sqrt(gk_nl_product(s, jq - rp, jq - rp)/gk_nl_product(s, jq, jq))
        jl = l; apar = 0
        call gk_nl_step_vjp(s, q, dt, jl, apar)
        a = gk_nl_product(s, l, jq); b = gk_nl_product(s, jl, dq) + sum(apar*dpar)
        print '(a, es9.2, a, es9.2)', '            step: JVP against differences', err, '   pairing', abs(a - b)/abs(a)
        if (err > 1e-6_dp) error stop 'FAIL: JVP of the step'
        if (abs(a - b) > 1e-11_dp*abs(a)) error stop 'FAIL: VJP of the step'
    end subroutine derivatives

    subroutine perturbed(s, variant, d)
        type(gk_nl_t), intent(out) :: s
        integer, intent(in) :: variant
        real(dp), intent(in) :: d(GK_PARAMETERS)
        type(gk_nl_t) :: base
        call setup(base, variant)
        s%nx = base%nx; s%ny = base%ny; s%nv = base%nv; s%nmu = base%nmu; s%y0 = base%y0
        s%par_fourier = .true.; s%nu_v_kpar = base%nu_v_kpar; s%damp_ends = base%damp_ends; s%dt_step = base%dt_step
        s%nu_mu = base%nu_mu; s%nu = base%nu; s%v2_hermite = base%v2_hermite; s%ends_step = base%ends_step
        s%fprim = base%fprim + d(1); s%tprim = base%tprim + d(2); s%d_perp = base%d_perp + d(3); s%nu_v = base%nu_v + d(4)
        call gk_nl_init(s, g, st)
        if (st /= 0) error stop 'init'
    end subroutine perturbed

    subroutine mode_derivatives()
        type(gk_nl_t) :: s
        type(gk_nl_mode_t) :: r, up, low
        real(dp), parameter :: eps(GK_PARAMETERS) = [1e-3_dp, 1e-3_dp, 1e-3_dp, 1e-3_dp]
        real(dp) :: d(GK_PARAMETERS), error(2), size_d(2)
        complex(dp), allocatable :: first(:, :, :, :, :)
        integer :: n
        call mode(s, 0*eps, r)
        first = s%q
        call gk_nl_mode_gradient(s, 2/s%rate_lin, 3100, r)
        print '(a, 2f10.6, a, f10.6, a, 3es9.1)', 'mode: omega', r%omega, '  weight', r%weight, '  residuals', r%residual
        error = 0
        size_d = [maxval(abs(r%domega)), maxval(abs(r%dweight))]
        do n = 1, GK_PARAMETERS
            d = 0; d(n) = eps(n)
            call mode(s, d, up, first); call mode(s, -d, low, first)
            print '(a, i2, 2(a, 2es14.6), 2(a, es14.6))', 'parameter', n, '  d omega', r%domega(n), '  differences', &
                (up%omega - low%omega)/(2*eps(n)), '  d weight', r%dweight(n), '  differences', (up%weight - low%weight)/(2*eps(n))
            error(1) = max(error(1), abs(r%domega(n) - (up%omega - low%omega)/(2*eps(n))))
            error(2) = max(error(2), abs(r%dweight(n) - (up%weight - low%weight)/(2*eps(n))))
        end do
        ! The iteration leaves 1e-8 in a mode, over eps = 1e-3
        if (any(error > 1e-4_dp*size_d)) error stop 'FAIL: derivatives of the mode'
    end subroutine mode_derivatives

    !> The ion mode at k_y = 0.3 on three turns, from a mode of nearby parameters if given
    subroutine mode(s, d, r, first)
        type(gk_nl_t), intent(out) :: s
        real(dp), intent(in) :: d(GK_PARAMETERS)
        type(gk_nl_mode_t), intent(out) :: r
        complex(dp), intent(in), optional :: first(:, :, :, :, :)
        s%nx = 16; s%ny = 4; s%nv = 8; s%nmu = 4; s%y0 = 1/0.3_dp; s%nonlinear = .false.; s%par_fourier = .true.
        s%nu_v_kpar = .true.; s%damp_ends = 0.1_dp; s%dt_step = 0.05_dp
        s%fprim = 0.8_dp + d(1); s%tprim = 2.49_dp + d(2); s%d_perp = 0.05_dp + d(3); s%nu_v = 1 + d(4)
        call gk_nl_init(s, g, st)
        if (st /= 0) error stop 'init'
        do m = 1, s%nkx
            s%q(:, :, :, m, 2) = s%sf*exp(-(s%kx(m)*s%y0)**2*0.1_dp)
        end do
        if (present(first)) s%q = first
        call gk_nl_mode(s, 2/s%rate_lin, merge(1600, 3100, present(first)), r)
    end subroutine mode
end program test_gk_tube_gradient
