module milca_ideal_flux_gradient
    ! Derivatives of an ideal eigenvalue in the equilibrium
    ! (docs/stability-flux-coordinates.md, "Derivatives of the growth rate").
    ! For K x = lambda M x with x^H M x = 1 and K, M Hermitian,
    ! d lambda = x^H (dK - lambda dM) x. On the quadrature of flux_assemble
    ! this is a sum over points of a generated gradient times the change of the
    ! point data, so one pass serves every parameter of the equilibrium.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre_ab
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux, only: flux_space_t, density_jets
    use milca_ideal_flux_leaves, only: flux_energy_gradient_array
    implicit none
    private
    public :: flux_gradient_t, flux_eigenvalue_gradient, flux_eigenvalue_jvp, flux_point_dot

    !> Derivative of an eigenvalue in the equilibrium data at a set of points.
    type :: flux_gradient_t
        !> (rho, theta, zeta) of each point.
        real(dp), allocatable :: at(:, :)
        !> Weighted derivatives in the fields of flux_point_t. That in the
        !> symmetric xuu(:, u, v) stands at u <= v, zero below.
        type(flux_point_t), allocatable :: point(:)
        !> Eigenvalue equation in the eigenvector, zero for an eigenpair.
        real(dp) :: defect = 0
    end type flux_gradient_t
contains
    subroutine flux_eigenvalue_gradient(space, equilibrium, gam, mu, lambda, x, &
            gradient, status)
        ! Fixed wall or core only: the vacuum energy of a free edge depends on
        ! the equilibrium too, and so does the basis of an aligned space.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, lambda
        complex(dp), intent(in) :: x(:)
        type(flux_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp) :: xq(space%degree + 3), wq(space%degree + 3), wa, defect
        integer :: el, iq, i, j, k, nq, na, ok, bad
        status = 1
        if (size(x) /= space%ndof .or. space%aligned) return
        if (allocated(space%vacuum) .or. allocated(space%potential_dof)) return
        nq = size(xq); na = space%ntheta*space%nzeta
        allocate (gradient%at(3, na*nq*(size(space%edges) - 1)))
        allocate (gradient%point(size(gradient%at, 2)))
        wa = twopi/space%ntheta*(twopi/(space%nfp*space%nzeta))
        bad = 0; defect = 0
        !$omp parallel do default(shared) schedule(dynamic) reduction(+: bad, defect) &
        !$omp private(iq, i, j, k, xq, wq, ok)
        do el = 1, size(space%edges) - 1
            call gauss_legendre_ab(nq, space%edges(el - 1), space%edges(el), xq, wq)
            do iq = 1, nq
                do j = 1, space%nzeta
                    do i = 1, space%ntheta
                        k = i + space%ntheta*(j - 1) + na*(iq - 1 + nq*(el - 1))
                        gradient%at(:, k) = [xq(iq), twopi*(i - 1)/space%ntheta, &
                            twopi*(j - 1)/(space%nfp*space%nzeta)]
                        call add_point(gradient%at(:, k), wq(iq)*wa, gradient%point(k), &
                            defect, ok)
                        bad = bad + ok
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        gradient%defect = defect
        if (bad == 0 .and. ieee_is_finite(defect)) status = 0
    contains
        subroutine add_point(at, weight, slope, defect, ok)
            real(dp), intent(in) :: at(3), weight
            type(flux_point_t), intent(out) :: slope
            real(dp), intent(inout) :: defect
            integer, intent(out) :: ok
            type(flux_point_t) :: e
            complex(dp) :: jets(12)
            real(dp) :: part(12), energy, jac, dxu(3, 3), dxuu(3, 3, 3), ds(7), dlam(7), w
            integer :: half
            call density_jets(space, x, at(1), at(2), at(3), jets, ok)
            if (ok /= 0) return
            call equilibrium%evaluate(at(1), at(2), at(3), e)
            ! The form is real, so real and imaginary part of the mode add.
            do half = 1, 2
                part = real(merge(jets, (0.0_dp, -1.0_dp)*jets, half == 1), dp)
                call flux_energy_gradient_array(e%xu, e%xuu, [e%psi1, e%psi2, e%iota, &
                    e%iota1, e%pp, e%p, e%density], e%lam, gam, mu, lambda, part, energy, &
                    jac, dxu, dxuu, ds, dlam)
                w = sign(weight, jac)
                defect = defect + w*energy
                slope%xu = slope%xu + w*dxu; slope%xuu = slope%xuu + w*dxuu
                slope%lam = slope%lam + w*dlam
                slope%psi1 = slope%psi1 + w*ds(1); slope%psi2 = slope%psi2 + w*ds(2)
                slope%iota = slope%iota + w*ds(3); slope%iota1 = slope%iota1 + w*ds(4)
                slope%pp = slope%pp + w*ds(5); slope%p = slope%p + w*ds(6)
                slope%density = slope%density + w*ds(7)
            end do
        end subroutine add_point
    end subroutine flux_eigenvalue_gradient

    real(dp) function flux_eigenvalue_jvp(gradient, tangent) result(change)
        ! Change of the eigenvalue for the change of the equilibrium whose point
        ! data tangent evaluates, at fixed label rho and angles.
        type(flux_gradient_t), intent(in) :: gradient
        class(flux_equilibrium_t), intent(in) :: tangent
        type(flux_point_t) :: e
        integer :: k
        change = 0
        !$omp parallel do default(shared) private(e) reduction(+: change)
        do k = 1, size(gradient%point)
            call tangent%evaluate(gradient%at(1, k), gradient%at(2, k), gradient%at(3, k), e)
            change = change + flux_point_dot(gradient%point(k), e)
        end do
        !$omp end parallel do
    end function flux_eigenvalue_jvp

    pure real(dp) function flux_point_dot(g, e) result(product)
        ! Derivatives times a change of the equilibrium data at one point.
        type(flux_point_t), intent(in) :: g, e
        product = sum(g%xu*e%xu) + sum(g%xuu*e%xuu) + sum(g%lam*e%lam) + sum(g%lam0*e%lam0) &
            + g%psi1*e%psi1 + g%psi2*e%psi2 + g%iota*e%iota + g%iota1*e%iota1 &
            + g%pp*e%pp + g%p*e%p + g%density*e%density
    end function flux_point_dot
end module milca_ideal_flux_gradient
