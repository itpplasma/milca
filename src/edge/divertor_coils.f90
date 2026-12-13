!> Divertor coil currents for alternative divertors on a Solov'ev tokamak
!> (docs/edge-divertor.md, Divertor coils).
!>
!> Circular coils at fixed positions add mu0 I r0 g to Psi. Their currents
!> w = mu0 I r0/psi0 minimise sum_i (weight_i (L_i psi - target_i))^2 +
!> lambda |w|^2 over linear conditions L_i on the dimensionless jet: a
!> combination of jet components at a point, or the flux difference
!> psi(p) - psi(q).
module milca_edge_divertor_coils
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_linalg, only: dense_solve
    use milca_edge_solovev, only: edge_solovev_t, solovev_jet, solovev_null, SOLOVEV_OK, &
        SOLOVEV_NO_ROOT, SOLOVEV_SINGULAR
    implicit none
    private
    public :: coil_condition_t, coil_fit, divertor_conditions, null_condition, flux_condition

    !> coef . (psi, psi_x, psi_y, psi_xx, psi_xy, psi_yy) at p, minus psi(q)
    !> with diff. Points in units of r0.
    type :: coil_condition_t
        real(dp) :: p(2) = 0, q(2) = 0, coef(6) = 0, target = 0, weight = 1
        logical :: diff = .false.
    end type
contains

    pure function null_condition(p, comp, weight) result(c)
        real(dp), intent(in) :: p(2), weight
        integer, intent(in) :: comp
        type(coil_condition_t) :: c
        c%p = p
        c%coef(comp) = 1
        c%weight = weight
    end function null_condition

    pure function flux_condition(p, q, target, weight) result(c)
        real(dp), intent(in) :: p(2), q(2), target, weight
        type(coil_condition_t) :: c
        c%p = p
        c%q = q
        c%coef(1) = 1
        c%target = target
        c%weight = weight
        c%diff = .true.
    end function flux_condition

    !> Conditions of a divertor shape with the primary null xs: the
    !> separatrix keeps the outer, inner and upper shape points (eps, kappa,
    !> delta) with weight 1; 'snowflake' adds psi_xx = psi_xy = 0 at xs,
    !> 'split' a second null at p2, 'xdivertor' a second null at p2 on the
    !> flux psi(xs) + dpsi, 'superx' the separatrix through the points
    !> legs(:, k), all with weight wn. The primary null is kept in all.
    subroutine divertor_conditions(shape, eps, kappa, delta, xs, p2, dpsi, legs, wn, cond)
        character(*), intent(in) :: shape
        real(dp), intent(in) :: eps, kappa, delta, xs(2), p2(2), dpsi, legs(:, :), wn
        type(coil_condition_t), allocatable, intent(out) :: cond(:)
        type(coil_condition_t) :: base(5)
        integer :: k
        base(1) = flux_condition([1 + eps, 0.0_dp], xs, 0.0_dp, 1.0_dp)
        base(2) = flux_condition([1 - eps, 0.0_dp], xs, 0.0_dp, 1.0_dp)
        base(3) = flux_condition([1 - delta*eps, kappa*eps], xs, 0.0_dp, 1.0_dp)
        base(4) = null_condition(xs, 2, wn)
        base(5) = null_condition(xs, 3, wn)
        select case (shape)
        case ('snowflake')
            cond = [base, null_condition(xs, 4, wn), null_condition(xs, 5, wn)]
        case ('split')
            cond = [base, null_condition(p2, 2, wn), null_condition(p2, 3, wn)]
        case ('xdivertor')
            cond = [base, null_condition(p2, 2, wn), null_condition(p2, 3, wn), &
                flux_condition(p2, xs, dpsi, wn)]
        case ('superx')
            cond = base
            do k = 1, size(legs, 2)
                cond = [cond, flux_condition(legs(:, k), xs, 0.0_dp, wn)]
            end do
        case default
            cond = base
        end select
    end subroutine divertor_conditions

    !> Currents of the coils at sv%coil(1:2, :) for the conditions; then the
    !> magnetic axis (Newton from the old one) and the flux at the primary
    !> null xs (sv%psi_x, sv%xpoint).
    subroutine coil_fit(sv, cond, lambda, xs, status)
        type(edge_solovev_t), intent(inout) :: sv
        type(coil_condition_t), intent(in) :: cond(:)
        real(dp), intent(in) :: lambda, xs(2)
        integer, intent(out) :: status
        real(dp), allocatable :: a(:, :), b(:), s(:), m(:, :), rhs(:), w(:)
        real(dp) :: ax(2), jet(6), q(2), pmin
        integer :: i, k, n, st
        n = size(sv%coil, 2)
        allocate (a(size(cond), n), b(size(cond)), s(size(cond)), m(n, n), rhs(n), w(n))
        sv%coil(3, :) = 0
        do i = 1, size(cond)
            s(i) = functional(cond(i))
            b(i) = cond(i)%weight*(cond(i)%target - s(i))
        end do
        do k = 1, n
            sv%coil(3, :) = 0
            sv%coil(3, k) = 1
            do i = 1, size(cond)
                a(i, k) = cond(i)%weight*(functional(cond(i)) - s(i))
            end do
        end do
        m = matmul(transpose(a), a)
        do k = 1, n
            m(k, k) = m(k, k) + lambda
        end do
        rhs = matmul(transpose(a), b)
        status = SOLOVEV_SINGULAR
        call dense_solve(m, rhs, w, st)
        if (st /= 0) return
        sv%coil(3, :) = w
        ! the axis is the lowest psi near the old one (an O-point)
        status = SOLOVEV_NO_ROOT
        ax = sv%axis/sv%r0
        pmin = huge(1.0_dp)
        do i = -20, 20
            do k = -20, 20
                q = sv%axis/sv%r0 + 0.0125_dp*[i, k]
                call solovev_jet(sv, q, jet)
                if (jet(1) < pmin) then
                    pmin = jet(1)
                    ax = q
                end if
            end do
        end do
        call solovev_null(sv, ax, ax, st)
        if (st /= SOLOVEV_OK) return
        call solovev_jet(sv, ax, jet)
        if (.not. jet(4)*jet(6) - jet(5)**2 > 0) return
        sv%axis = ax*sv%r0
        sv%psi_axis = jet(1)
        call solovev_jet(sv, xs, jet)
        sv%psi_x = jet(1)
        sv%xpoint = xs*sv%r0
        status = SOLOVEV_OK
    contains
        real(dp) function functional(c) result(v)
            type(coil_condition_t), intent(in) :: c
            real(dp) :: jp(6), jq(6)
            call solovev_jet(sv, c%p, jp)
            v = dot_product(c%coef, jp)
            if (c%diff) then
                call solovev_jet(sv, c%q, jq)
                v = v - jq(1)
            end if
        end function functional
    end subroutine coil_fit
end module milca_edge_divertor_coils
