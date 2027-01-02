!> The dominant linear mode of a flux tube (milca_gk_tube_nonlinear) with its quasilinear weight of the heat flux, and
!! the derivatives of both in the parameters of milca_gk_tube_gradient from adjoint equations. With dq/dt = A q,
!! A q = -i omega q and the heat-flux operator D = dA/d(a/L_T), the weight per k_y <|phi|^2> of gk_line_flux is
!!   W = (q, D q)/(2 k_y N),   N = sum_(k, z) wz |phi|^2,                                                 (1)
!! since (q, D q) is the work of the temperature gradient. With the left vector l, <l, q> = 1, and r = dW/dq,
!!   d omega = i <l, dA q>,   dW = -(u, dA q),   (A + i omega)^+ u = r,   <u, q> = 0.                     (2)
!! <a, b> = (a, b) + i (i a, b) in the product of milca_gk_tube_gradient. Every vector is the steady state of a
!! time step with the shifted operator, in which all other modes decay. Boltzmann electrons, modes of one k_y > 0.
module milca_gk_tube_modes
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_tube_nonlinear, only: gk_nl_t, gk_nl_rhs, gk_nl_fields, gk_nl_combine
    use milca_gk_tube_gradient, only: gk_nl_product, gk_nl_rhs_vjp, gk_nl_parameter_terms, gk_nl_adjoint_total, &
        gk_nl_differentiable, GK_TPRIM, GK_PARAMETERS
    implicit none
    private
    public :: gk_nl_mode_t, gk_nl_mode, gk_nl_mode_gradient

    type :: gk_nl_mode_t
        complex(dp) :: omega = 0, domega(GK_PARAMETERS) = 0
        real(dp) :: weight = 0, dweight(GK_PARAMETERS) = 0
        !> Residuals of the equations of q, l and u over |omega| times the vector, that of u over |r|. They bound the
        !> error of the iteration only after division by the distance to the next mode, and say nothing of the grid
        real(dp) :: residual(3) = 0
    end type
contains
    !> q, omega and W from the state s%q after steps time steps of length dt. s%q becomes the mode, its largest value 1.
    subroutine gk_nl_mode(s, dt, steps, r)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(in) :: dt
        integer, intent(in) :: steps
        type(gk_nl_mode_t), intent(inout) :: r
        complex(dp), allocatable :: q(:, :, :, :, :), d(:, :, :, :, :)
        integer :: n
        if (.not. gk_nl_differentiable(s) .or. s%nonlinear .or. s%coupled) error stop 'gk_nl_mode: needs a linear tube of one species'
        q = s%q
        q(:, :, :, :, 1) = 0
        allocate (d, mold=q)
        do n = 1, steps
            if (mod(n, 20) == 1) then
                q = q/maxval(abs(q))
                r%omega = rayleigh(s, q)
            end if
            call advance(s, q, dt, r%omega, .false.)
        end do
        q = q/maxval(abs(q))
        r%omega = rayleigh(s, q)
        call apply(s, q, r%omega, .false., d)
        r%residual(1) = size_of(s, d)/(abs(r%omega)*size_of(s, q))
        r%weight = weight(s, q)
        s%q = q
    end subroutine gk_nl_mode

    !> The derivatives (2) of the mode s%q of gk_nl_mode.
    subroutine gk_nl_mode_gradient(s, dt, steps, r)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(in) :: dt
        integer, intent(in) :: steps
        type(gk_nl_mode_t), intent(inout) :: r
        complex(dp), allocatable, dimension(:, :, :, :, :) :: l, u, slope, d
        real(dp), dimension(GK_PARAMETERS) :: part, other
        integer :: n
        allocate (d, mold=s%q)
        l = s%q
        do n = 1, steps
            call advance(s, l, dt, r%omega, .true.)
            if (mod(n, 20) == 0) l = l/maxval(abs(l))
        end do
        l = l/conjg(pair(s, l, s%q))
        call apply(s, l, r%omega, .true., d)
        r%residual(2) = size_of(s, d)/(abs(r%omega)*size_of(s, l))
        call gk_nl_rhs_vjp(s, s%q, l, d, part)
        call gk_nl_rhs_vjp(s, s%q, (0, 1)*l, d, other)
        r%domega = (0, 1)*cmplx(part, other, dp)

        call weight_slope(s, slope)
        allocate (u, mold=s%q)
        u = 0
        do n = 1, steps
            call advance(s, u, dt, r%omega, .true., slope)
            u = u - conjg(pair(s, u, s%q))*l
        end do
        call apply(s, u, r%omega, .true., d, slope)
        r%residual(3) = size_of(s, d)/size_of(s, slope)
        call gk_nl_rhs_vjp(s, s%q, u, d, part)
        r%dweight = -part
    end subroutine gk_nl_mode_gradient

    !> d = (A + i omega) q, or its adjoint, less source.
    subroutine apply(s, q, omega, adjoint, d, source)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        complex(dp), intent(in) :: omega
        logical, intent(in) :: adjoint
        complex(dp), intent(out), contiguous :: d(:, :, :, :, :)
        complex(dp), intent(in), contiguous, optional :: source(:, :, :, :, :)
        complex(dp) :: shift
        real(dp) :: none(GK_PARAMETERS)
        integer :: i, j
        shift = (0, 1)*omega
        if (adjoint) then
            shift = conjg(shift)
            call gk_nl_rhs_vjp(s, q, q, d, none)
        else
            call gk_nl_rhs(s, q, d)
        end if
        !$omp parallel do collapse(2) schedule(static)
        do j = 1, size(q, 5)
            do i = 1, size(q, 4)
                d(:, :, :, i, j) = d(:, :, :, i, j) + shift*q(:, :, :, i, j)
                if (present(source)) d(:, :, :, i, j) = d(:, :, :, i, j) - source(:, :, :, i, j)
            end do
        end do
        !$omp end parallel do
    end subroutine apply

    !> One RK4 step of dq/dt = apply.
    subroutine advance(s, q, dt, omega, adjoint, source)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(inout), contiguous :: q(:, :, :, :, :)
        real(dp), intent(in) :: dt
        complex(dp), intent(in) :: omega
        logical, intent(in) :: adjoint
        complex(dp), intent(in), contiguous, optional :: source(:, :, :, :, :)
        real(dp), parameter :: a(3) = [0.5_dp, 0.5_dp, 1.0_dp], b(4) = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp]/6
        complex(dp), allocatable, dimension(:, :, :, :, :) :: k, next, old
        integer :: n
        allocate (k, mold=q)
        old = q; next = q
        do n = 1, 4
            call apply(s, next, omega, adjoint, k, source)
            call gk_nl_combine(q, b(n)*dt, k)
            if (n < 4) call gk_nl_combine(next, a(n)*dt, k, old)
        end do
    end subroutine advance

    !> i <q, A q>/<q, q>.
    complex(dp) function rayleigh(s, q) result(omega)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        complex(dp), allocatable :: d(:, :, :, :, :)
        allocate (d, mold=q)
        call gk_nl_rhs(s, q, d)
        omega = (0, 1)*pair(s, q, d)/gk_nl_product(s, q, q)
    end function rayleigh

    complex(dp) function pair(s, a, b)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(in), contiguous :: a(:, :, :, :, :), b(:, :, :, :, :)
        pair = cmplx(gk_nl_product(s, a, b), gk_nl_product(s, (0, 1)*a, b), dp)
    end function pair

    real(dp) function size_of(s, a)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(in), contiguous :: a(:, :, :, :, :)
        size_of = sqrt(gk_nl_product(s, a, a))
    end function size_of

    !> The work of the temperature gradient over 2 k_y N, k_y from the modes that q fills.
    real(dp) function weight(s, q, work, square, wave) result(w)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        complex(dp), allocatable, intent(out), optional :: work(:, :, :, :, :)
        real(dp), intent(out), optional :: square, wave
        complex(dp), allocatable :: d(:, :, :, :, :)
        real(dp) :: unit_t(GK_PARAMETERS), n, n_j, k
        integer :: i, j
        allocate (d, mold=q)
        unit_t = 0; unit_t(GK_TPRIM) = 1
        call gk_nl_parameter_terms(s, q, unit_t, d)
        n = 0; k = 0
        do j = 2, s%nky
            n_j = 0
            do i = 1, s%nkx
                n_j = n_j + sum(s%wz*abs(s%phi(:, i, j))**2)
            end do
            n = n + n_j; k = k + s%ky(j)*n_j
        end do
        k = k/n
        w = gk_nl_product(s, q, d)/(2*k*n)
        if (present(square)) square = n
        if (present(wave)) wave = k
        if (present(work)) call move_alloc(d, work)
    end function weight

    !> dW/dq in the product: (D + D^T) q/(2 k_y N) - W/N dN/dq.
    subroutine weight_slope(s, slope)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), allocatable, intent(out) :: slope(:, :, :, :, :)
        complex(dp), allocatable, dimension(:, :, :, :, :) :: d, low, high
        real(dp) :: none(GK_PARAMETERS), w, n, k, tprim
        allocate (low, high, mold=s%q)
        w = weight(s, s%q, d, n, k)
        ! A is linear in the gradient, so that a difference gives D^T q without an error of its own
        tprim = s%tprim
        s%tprim = 1; call gk_nl_rhs_vjp(s, s%q, s%q, high, none)
        s%tprim = -1; call gk_nl_rhs_vjp(s, s%q, s%q, low, none)
        s%tprim = tprim
        slope = (d + (high - low)/2)/(2*k*n)
        call gk_nl_fields(s, s%q)
        s%phi = s%phi/s%den; s%phi(:, :, 1) = 0
        d = 0
        call gk_nl_adjoint_total(s, d)
        slope = slope - w/n*d
    end subroutine weight_slope
end module milca_gk_tube_modes
