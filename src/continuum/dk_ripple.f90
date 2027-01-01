!> Effective ripple from the drift-kinetic equation and its derivatives (docs/drift-kinetics.md,
!! "Effective ripple").
!!
!! With the monoenergetic radial coefficient e(nu) = <s h> at the collisionality nu [1/m] and
!! without electric drift, the 1/nu regime is
!!     nu e(nu) = L - c_1 nu^(1/2) - c_2 nu - ...,
!! L from the polynomial in nu^(1/2) through the given collisionalities. Then
!!     eps_eff^(3/2) = 9 pi/2^(3/2) (R0 G/(iota <|grad psi|>))^2 L.
!! One solution of the transposed equation per collisionality gives the derivatives of L.
module milca_dk_ripple
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_weights
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_dk_mono, only: mono_factor_t, mono_surface_point, mono_surface_operators, &
        mono_factor_rates, mono_drives, mono_solve, mono_solve_transpose, MONO_OK
    use milca_dk_surface_adjoint, only: surface_gradient_t, point_adjoint_t, operator_adjoint, &
        surface_adjoint, clear, ADJOINT_OK
    implicit none
    private
    public :: ripple_limit, ripple_factor
    integer, parameter, public :: RIPPLE_OK = 0, RIPPLE_BAD_INPUT = 1, RIPPLE_SINGULAR = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    pure real(dp) function ripple_factor(r0, g, iota, grad_psi) result(factor)
        !! eps_eff^(3/2)/L for the major radius r0 [m], the covariant component G [T m] of the field and
        !! the surface average <|grad psi|> [T m]. kappa of ripple_limit then belongs to b = B/B0
        real(dp), intent(in) :: r0, g, iota, grad_psi
        factor = 9*pi/2**1.5_dp*(r0*g/(iota*grad_psi))**2
    end function ripple_factor

    subroutine ripple_limit(s, nu, products, limit, status, gradient)
        !! products: nu e(nu) at every nu, limit: L. s: b, nper, q, i_over_g, kappa and n_leg. gradient:
        !! derivatives of L in b, q, i_over_g and kappa
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: nu(:)
        real(dp), intent(out) :: products(:), limit
        integer, intent(out) :: status
        type(surface_gradient_t), intent(out), optional :: gradient
        type(mono_factor_t) :: point
        type(point_adjoint_t) :: a
        real(dp), allocatable :: dtheta(:, :), dzeta(:, :), both(:, :), along(:), across(:), &
            h(:, :, :), lambda(:, :, :), rhs(:, :, :), drive(:, :, :)
        real(dp) :: weight(size(nu)), mean(1), c
        integer :: k, l, st
        limit = 0; products = 0
        status = RIPPLE_BAD_INPUT
        if (size(nu) < 1 .or. size(products) /= size(nu) .or. any(nu <= 0)) return
        call mono_surface_point(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%n_leg, point, st)
        if (st /= MONO_OK) return
        call mono_surface_operators(s%b, s%nper, 0.0_dp, -1.0_dp, dtheta, along, across, st, both)
        if (st /= MONO_OK) return
        dzeta = both - dtheta
        call lagrange_weights(size(nu), 0.0_dp, sqrt(nu), weight)
        call clear(a, point%n)
        allocate (drive(point%n, 0:point%lmax, 2), rhs(point%n, 0:point%lmax, 1))
        drive = mono_drives(point)
        status = RIPPLE_SINGULAR
        associate (p => point%p)
            do k = 1, size(nu)
                if (k > 1) deallocate (point%s_lu, point%s_piv, point%y, point%border_lu, &
                    point%border_piv)
                call mono_factor_rates(point, [(nu(k)*l*(l + 1)/2, l=0, point%lmax)], st)
                if (st /= MONO_OK) return
                call mono_solve(point, drive(:, :, :1), [0.0_dp], h, mean, st)
                if (st /= MONO_OK) return
                products(k) = nu(k)*sum(p%weight*(p%drift0*h(:, 0, 1) + p%drift2*h(:, 2, 1)/5))
                if (.not. present(gradient)) cycle
                c = weight(k)*nu(k)
                rhs = 0
                rhs(:, 0, 1) = c*p%weight*p%drift0; rhs(:, 2, 1) = c*p%weight*p%drift2/5
                call mono_solve_transpose(point, rhs, [0.0_dp], lambda, mean, st)
                if (st /= MONO_OK) return
                a%drift0 = a%drift0 + c*p%weight*h(:, 0, 1) + lambda(:, 0, 1)
                a%drift2 = a%drift2 + c*p%weight*h(:, 2, 1)/5 + lambda(:, 2, 1)
                a%weight = a%weight + c*(p%drift0*h(:, 0, 1) + p%drift2*h(:, 2, 1)/5) &
                    - mean(1)*h(:, 0, 1)
                call operator_adjoint(point, s%q, s%i_over_g, dtheta, dzeta, 1.0_dp, 0.0_dp, &
                    lambda(:, :, 1), h(:, :, 1), a)
            end do
        end associate
        limit = sum(weight*products)
        if (present(gradient)) then
            call surface_adjoint(s, dtheta, dzeta, a, gradient, st)
            if (st /= ADJOINT_OK) return
        end if
        status = RIPPLE_OK
    end subroutine ripple_limit
end module milca_dk_ripple
