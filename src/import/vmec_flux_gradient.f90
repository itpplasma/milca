module milca_vmec_flux_gradient
    ! Derivatives of a stability eigenvalue in the Fourier coefficients of a VMEC
    ! state (docs/stability-flux-coordinates.md, "Derivatives of the growth
    ! rate"): the transpose of vmec_flux_t%evaluate, which is linear in the
    ! coefficients, applied to the derivatives at the quadrature points. The
    ! radial interpolation enters through its action on unit vectors, so its
    ! formulas stay in milca_vmec_state.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_vmec_state, only: vmec_state_t, vmec_state_set, vmec_state_angle, &
        spline_moments, radial_spline
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_ideal_flux, only: flux_point_t
    use milca_ideal_flux_gradient, only: flux_gradient_t
    use milca_ideal_flux_leaves, only: flux_toroidal_chart
    implicit none
    private
    public :: vmec_gradient_t, vmec_flux_pullback

    !> Derivatives in the data of vmec_flux_t: R, Z, lambda (mode, surface) in
    !> metres and radians as in the wout file, iota and mu0 p/B0^2 on the full
    !> grid and the edge flux Phi_s.
    type :: vmec_gradient_t
        real(dp), allocatable :: rmnc(:, :), zmns(:, :), lmns(:, :), iota(:), pres(:)
        real(dp) :: phis = 0
    end type vmec_gradient_t
contains
    subroutine vmec_flux_pullback(eq, points, coefficients, status)
        ! The angle of eq must be VMEC's: the straight angle moves with lambda.
        type(vmec_flux_t), intent(in) :: eq
        type(flux_gradient_t), intent(in) :: points
        type(vmec_gradient_t), intent(out) :: coefficients
        integer, intent(out) :: status
        ! Value, first and second s-derivative of (mode, 1:3) of R, Z, lambda,
        ! then the same in the spline values and moments (mode, surface).
        real(dp), allocatable :: radial(:, :, :), value(:, :, :), moment(:, :, :)
        real(dp), allocatable :: profile(:, :), curve(:, :), cut(:, :), one(:, :), none(:, :)
        integer :: ns, nm, first, last, k, f, c
        status = 1
        if (eq%straight .or. .not. allocated(points%point)) return
        ns = eq%state%ns; nm = eq%state%mnmax
        allocate (radial(nm, 3, 3), value(nm, ns, 3), moment(nm, ns, 3), source=0.0_dp)
        allocate (profile(ns, 2), curve(ns, 2), source=0.0_dp)
        allocate (cut(2*ns, 3), one(2*ns, ns), none(2*ns, ns), source=0.0_dp)
        do k = 1, ns
            one(k, k) = 1; none(ns + k, k) = 1
        end do
        ! The quadrature points of one surface are contiguous.
        first = 1
        do while (first <= size(points%point))
            last = first
            do while (last < size(points%point))
                if (points%at(1, last + 1) > points%at(1, first) .or. &
                    points%at(1, last + 1) < points%at(1, first)) exit
                last = last + 1
            end do
            radial = 0
            !$omp parallel do default(shared) reduction(+: radial)
            do k = first, last
                call add_point(eq%state, points%at(:, k), points%point(k), radial)
            end do
            !$omp end parallel do
            do f = 1, 3
                call radial_spline(merge(eq%state%sf, eq%state%sh, f < 3), one, none, &
                    points%at(1, first)**2, cut(:, 1), cut(:, 2), cut(:, 3))
                do c = 1, 3
                    do k = 1, ns
                        value(:, k, f) = value(:, k, f) + radial(:, c, f)*cut(k, c)
                        moment(:, k, f) = moment(:, k, f) + radial(:, c, f)*cut(ns + k, c)
                    end do
                end do
            end do
            call radial_spline(eq%state%sf, one, none, points%at(1, first)**2, &
                cut(:, 1), cut(:, 2), cut(:, 3))
            associate (at => points%at(1, first), e => points%point(first:last))
                profile(:, 1) = profile(:, 1) + sum(e%iota)*cut(:ns, 1) &
                    + 2*at*sum(e%iota1)*cut(:ns, 2)
                curve(:, 1) = curve(:, 1) + sum(e%iota)*cut(ns + 1:, 1) &
                    + 2*at*sum(e%iota1)*cut(ns + 1:, 2)
                profile(:, 2) = profile(:, 2) + sum(e%p)*cut(:ns, 1) &
                    + 2*at*sum(e%pp)*cut(:ns, 2)
                curve(:, 2) = curve(:, 2) + sum(e%p)*cut(ns + 1:, 1) &
                    + 2*at*sum(e%pp)*cut(ns + 1:, 2)
                coefficients%phis = coefficients%phis + 2*at*sum(e%psi1) + 2*sum(e%psi2)
            end associate
            first = last + 1
        end do
        call to_coefficients(eq%state, value, moment, coefficients)
        allocate (coefficients%iota(ns), coefficients%pres(ns))
        do k = 1, ns
            call spline_moments(eq%state%sf, one(k, :), cut(:ns, 1))
            coefficients%iota(k) = profile(k, 1) + dot_product(cut(:ns, 1), curve(:, 1))
            coefficients%pres(k) = profile(k, 2) + dot_product(cut(:ns, 1), curve(:, 2))
        end do
        status = 0
    end subroutine vmec_flux_pullback

    subroutine to_coefficients(st, value, moment, coefficients)
        ! vmec_state_set is linear: its columns are the states of unit surfaces.
        type(vmec_state_t), intent(in) :: st
        real(dp), intent(in) :: value(:, :, :), moment(:, :, :)
        type(vmec_gradient_t), intent(inout) :: coefficients
        type(vmec_state_t) :: unit_state
        real(dp), allocatable :: column(:, :)
        integer :: j
        allocate (column(st%mnmax, st%ns), source=0.0_dp)
        allocate (coefficients%rmnc, coefficients%zmns, coefficients%lmns, mold=column)
        do j = 1, st%ns
            column(:, j) = 1
            call vmec_state_set(unit_state, st%nfp, st%xm, st%xn, column, column, column, 0.0_dp)
            column(:, j) = 0
            coefficients%rmnc(:, j) = sum(value(:, :, 1)*unit_state%hr &
                + moment(:, :, 1)*unit_state%mr, 2)
            coefficients%zmns(:, j) = sum(value(:, :, 2)*unit_state%hz &
                + moment(:, :, 2)*unit_state%mz, 2)
            coefficients%lmns(:, j) = sum(value(:, :, 3)*unit_state%hl &
                + moment(:, :, 3)*unit_state%ml, 2)
        end do
    end subroutine to_coefficients

    subroutine add_point(st, at, e, radial)
        ! Transpose of the angular sums of vmec_state_jet and of the chart.
        type(vmec_state_t), intent(in) :: st
        real(dp), intent(in) :: at(3)
        type(flux_point_t), intent(in) :: e
        real(dp), intent(inout) :: radial(:, :, :)
        real(dp) :: jet(10, 3), rho
        real(dp), dimension(st%mnmax) :: angle, even, odd, g0, g1, g2, pm
        integer :: f
        rho = at(1)
        call chart_transpose(at(3), e, jet)
        ! lambda_theta, lambda_zeta; d_rho, d_theta, d_zeta of lambda_theta;
        ! d_rho, d_zeta of lambda_zeta in the order of vmec_state_jet.
        jet(:, 3) = [e%lam0(1), e%lam0(2), e%lam(1), e%lam(2), e%lam0(3), e%lam(3), e%lam(6), &
            e%lam(4), e%lam(5), e%lam(7)]
        angle = vmec_state_angle(st, at(2), at(3))
        pm = rho**st%parity
        do f = 1, 3
            ! even: the function of the angle, odd: its derivative
            if (f == 1) then
                even = cos(angle); odd = -sin(angle)
            else
                even = sin(angle); odd = cos(angle)
            end if
            associate (j => jet(:, f), xm => st%xm, xn => st%xn)
                g0 = (j(1) - j(8)*xm**2 + j(9)*xm*xn - j(10)*xn**2)*even &
                    + (j(3)*xm - j(4)*xn)*odd
                g1 = j(2)*even + (j(6)*xm - j(7)*xn)*odd
                g2 = j(5)*even
            end associate
            radial(:, 1, f) = radial(:, 1, f) + pm*g0 + st%parity*g1
            radial(:, 2, f) = radial(:, 2, f) + 2*rho*pm*g1 + (4*rho*st%parity + 2*pm)*g2
            radial(:, 3, f) = radial(:, 3, f) + 4*rho**2*pm*g2
        end do
    end subroutine add_point

    subroutine chart_transpose(zeta, e, jet)
        ! The chart is linear in the jets of R and Z: jet(i, f) is e times the
        ! chart of a unit jet. The leaf takes f_22 before f_13, and no value of Z.
        real(dp), intent(in) :: zeta
        type(flux_point_t), intent(in) :: e
        real(dp), intent(out) :: jet(10, 3)
        integer, parameter :: place(10) = [1, 2, 3, 4, 5, 6, 8, 7, 9, 10]
        real(dp) :: u(10, 2), xu(3, 3), xuu(3, 3, 3)
        integer :: i, f
        jet = 0; xuu = 0
        do f = 1, 2
            do i = f, 10
                u = 0; u(i, f) = 1
                call flux_toroidal_chart(u(1, 1), u(2, 1), u(3, 1), u(4, 1), u(5, 1), &
                    u(6, 1), u(7, 1), u(8, 1), u(9, 1), u(10, 1), u(2, 2), u(3, 2), &
                    u(4, 2), u(5, 2), u(6, 2), u(7, 2), u(8, 2), u(9, 2), u(10, 2), &
                    zeta, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                    xu(1, 1), xu(2, 1), xu(3, 1), xu(1, 2), xu(2, 2), xu(3, 2), xu(1, 3), &
                    xu(2, 3), xu(3, 3), xuu(1, 1, 1), xuu(2, 1, 1), xuu(3, 1, 1), &
                    xuu(1, 1, 2), xuu(2, 1, 2), xuu(3, 1, 2), xuu(1, 2, 2), xuu(2, 2, 2), &
                    xuu(3, 2, 2), xuu(1, 1, 3), xuu(2, 1, 3), xuu(3, 1, 3), xuu(1, 2, 3), &
                    xuu(2, 2, 3), xuu(3, 2, 3), xuu(1, 3, 3), xuu(2, 3, 3), xuu(3, 3, 3))
                jet(place(i), f) = sum(e%xu*xu) + sum(e%xuu*xuu)
            end do
        end do
        jet(1, 1) = jet(1, 1) + e%x(1)*cos(zeta) + e%x(2)*sin(zeta)
        jet(1, 2) = jet(1, 2) + e%x(3)
    end subroutine chart_transpose
end module milca_vmec_flux_gradient
