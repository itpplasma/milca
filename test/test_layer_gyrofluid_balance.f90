!> Static state of the gyrofluid layer with the rotation as an unknown
!> (stage LG6 of docs/layer-gyrofluid.md): the frequency wt follows the
!> force of the field on the layer current, wt = wt0 + k F.
program test_layer_gyrofluid_balance
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear
    use milca_layer_gyrofluid_shielding
    use milca_layer_gyrofluid_steady
    implicit none
    real(dp), parameter :: half = 0.02_dp
    integer :: failures

    failures = 0
    call rotation_tangent()
    call no_coupling()
    call balanced_state()
    call statuses()
    if (failures > 0) error stop 'test_layer_gyrofluid_balance failed'
    write (*, '(a)') 'test_layer_gyrofluid_balance passed'
contains
    function surface() result(s)
        type(lg_surface_t) :: s
        s%n0 = 2.5e19_dp; s%te = 750*qe; s%ti = 750*qe
        s%b0 = 1.8_dp; s%nu = 2.5e5_dp; s%ks = -12; s%dkpar = -5
        s%dn = -s%n0/0.15_dp; s%dte = -s%te/0.08_dp; s%dti = -s%ti/0.30_dp
    end function

    real(dp) function drift_n(s)
        type(lg_surface_t), intent(in) :: s
        drift_n = s%ks*s%ti*s%dn/(qe*s%n0*s%b0)
    end function

    function options(s) result(o)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t) :: o
        o%n = 32; o%harmonics = 2; o%half = half
        o%tr%d_classical = lg_classical_diffusivity(s)
        o%d_mean = 1; o%d_mean_parallel = 1
    end function

    real(dp) function force(s, o, state, bs)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        complex(dp), intent(in) :: bs
        force = real(conjg(bs)*lg_steady_current(s, o, state, half/2), dp)/2
    end function

    !> Derivative of the residual with respect to wt, with and without the
    !> absorbing region, against central differences.
    subroutine rotation_tangent()
        complex(dp), parameter :: bs = (3e-5_dp, -2e-5_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: a, zero, rp, rm, ja
        real(dp) :: w, dw, a1, a2, scale
        integer :: status, l, h, f, pass

        s = surface(); w = 0.95_dp*drift_n(s); dw = 0.3_dp*w
        do pass = 1, 2
            o = options(s)
            if (pass == 2) then
                o%absorber_rate = 1e5_dp; o%absorber_start = 0.01_dp
            end if
            call lg_steady_zero(o, a, status); call lg_steady_zero(o, zero, status)
            do f = 1, 7
                do h = 0, o%harmonics
                    do l = lbound(a%c, 1), ubound(a%c, 1)
                        call random_number(a1); call random_number(a2)
                        a%c(l, h, f) = 1e-3_dp*cmplx(a1 - 0.5_dp, a2 - 0.5_dp, dp)*exp(-abs(l)/6.0_dp)
                    end do
                end do
                do l = 1, ubound(a%c, 1)
                    a%c(-l, 0, f) = conjg(a%c(l, 0, f))
                end do
                a%c(0, 0, f) = real(a%c(0, 0, f), dp)
            end do
            a%c(:, :, [1, 6]) = a%c(:, :, [1, 6])*s%n0
            a%c(:, :, [3, 5, 7]) = a%c(:, :, [3, 5, 7])*s%te
            a%c(:, :, 2) = a%c(:, :, 2)*sqrt(s%te/s%me)
            a%c(:, :, 4) = a%c(:, :, 4)*s%n0*s%te*sqrt(s%te/s%me)
            call lg_steady_tangent(s, w, bs, o, a, zero, ja, status, dwt=dw)
            call check_status('tangent in wt', status, LG_OK)
            call lg_steady_residual(s, w + dw, bs, o, a, rp, status)
            call lg_steady_residual(s, w - dw, bs, o, a, rm, status)
            do f = 1, 7
                scale = maxval(abs(ja%c(:, :, f)))
                call check('tangent in wt is there', 1e-300_dp/scale, 1.0_dp)
                call check('tangent in wt against differences', &
                           maxval(abs((rp%c(:, :, f) - rm%c(:, :, f))/2 - ja%c(:, :, f)))/scale, 1e-10_dp)
            end do
        end do
    end subroutine

    subroutine no_coupling()
        complex(dp), parameter :: bs = (2e-6_dp, 0.0_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: fixed, free
        real(dp) :: w, wt, res
        integer :: status, steps

        s = surface(); w = 0.8_dp*drift_n(s)
        o = options(s)
        call lg_steady_zero(o, fixed, status); call lg_steady_zero(o, free, status)
        call lg_steady_solve(s, w, bs, o, fixed, status, steps, res)
        wt = w
        call lg_steady_solve_balanced(s, w, bs, 0.0_dp, o, free, wt, status, steps, res)
        call check_status('no coupling: solve', status, LG_OK)
        call check('no coupling: rotation unchanged', abs(wt - w)/abs(w), 1e-14_dp)
        call check('no coupling: same state', maxval(abs(free%c(:, :, 2) - fixed%c(:, :, 2))) &
                   /maxval(abs(fixed%c(:, :, 2))), 1e-9_dp)
    end subroutine

    !> Coupling chosen so that the force of the state at fixed rotation
    !> would change wt by 10 %.
    subroutine balanced_state()
        complex(dp), parameter :: bs = (2e-6_dp, 1e-6_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state, r, zero, r0
        real(dp) :: w, wt, res, k, f0
        integer :: status, steps, pass

        s = surface(); w = 0.8_dp*drift_n(s)
        do pass = 1, 2
            o = options(s)
            if (pass == 2) then
                o%absorber_rate = 1e5_dp; o%absorber_start = 0.01_dp
            end if
            call lg_steady_zero(o, state, status); call lg_steady_zero(o, zero, status)
            call lg_steady_solve(s, w, bs, o, state, status, steps, res)
            f0 = force(s, o, state, bs)
            k = 0.1_dp*w/f0
            wt = w
            call lg_steady_solve_balanced(s, w, bs, k, o, state, wt, status, steps, res)
            call check_status('balanced: solve', status, LG_OK)
            call check('balanced: rotation changes', 0.02_dp/(abs(wt - w)/abs(w) + 1e-300_dp), 1.0_dp)
            call check('balanced: wt = wt0 + k F', abs(wt - w - k*force(s, o, state, bs))/abs(w), 1e-12_dp)
            call lg_steady_residual(s, wt, bs, o, state, r, status)
            call lg_steady_residual(s, wt, bs, o, zero, r0, status)
            call check('balanced: residual at the new rotation', maxval(abs(r%c(:, :, 2)))/maxval(abs(r0%c(:, :, 2))), 1e-9_dp)
        end do
    end subroutine

    subroutine statuses()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state
        real(dp) :: wt, res
        integer :: status, steps

        s = surface()
        o = options(s); o%n = 30
        call lg_steady_zero(o, state, status)
        wt = 0.8_dp*drift_n(s)
        call lg_steady_solve_balanced(s, 0.8_dp*drift_n(s), (1e-6_dp, 0.0_dp), 1.0_dp, o, state, wt, status, steps, res)
        call check_status('n not a multiple of 4', status, LG_BAD_INPUT)
    end subroutine

    subroutine check(label, value, bound)
        character(*), intent(in) :: label
        real(dp), intent(in) :: value, bound
        if (value <= bound) return
        failures = failures + 1
        write (*, '(a,a,a,es10.3,a,es10.3)') 'FAIL ', label, ': ', value, ' > ', bound
    end subroutine

    subroutine check_status(label, status, expected)
        character(*), intent(in) :: label
        integer, intent(in) :: status, expected
        if (status == expected) return
        failures = failures + 1
        write (*, '(a,a,a,i0,a,i0)') 'FAIL ', label, ': status ', status, ', expected ', expected
    end subroutine
end program test_layer_gyrofluid_balance
