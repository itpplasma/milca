module milca_resistive_gradient
    ! Derivatives of a resistive growth rate in the equilibrium
    ! (docs/stability-flux-coordinates.md, "Derivatives of the growth rate"). With
    ! P(gamma) = K + gamma N + gamma^2 M, P x = 0 and y^H P = 0,
    !   d gamma = -y^H dP x/(y^H (N + 2 gamma M) x),
    ! a sum over the points of flux_assemble of a generated gradient of the density of
    ! y^H P x, which has no symmetry, times the change of the point data.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre_ab
    use fortsparse, only: csc_z_t, csc_matvec, csc_conjugate_transpose, sparse_solver_t, &
        sparse_factor, sparse_solve, sparse_destroy, fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_GENERAL, FORTSPARSE_LU_SUPERNODAL, &
        FORTSPARSE_ORDER_AMD, native_ordering_available
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t, flux_hot_t
    use milca_ideal_flux, only: flux_space_t, flux_assemble, density_jets
    use milca_ideal_flux_leaves, only: flux_resistive_gradient_array
    use milca_coil_circuits, only: coil_circuits_t
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_hot_of, flux_hot_add
    use milca_vacuum_gradient, only: vacuum_energy_gradient
    implicit none
    private
    public :: resistive_growth_gradient
contains
    subroutine resistive_growth_gradient(space, equilibrium, gam, mu, eta, growth, x, gradient, &
            status, viscosity, part, vacuum_grid, surface, conductance, kept, circuits, drift, &
            parallel_viscosity)
        ! gradient: derivatives of Re(part growth) for the growth rate and field of
        ! resistive_modes, part = 1 by default and -i for the frequency. gradient%resistivity is
        ! the derivative in the logarithm of eta, that of the conductivity of a point is not
        ! returned. gradient%defect: relative residual of the left vector. vacuum_grid, surface,
        ! conductance, kept, circuits and gradient%wall: see flux_eigenvalue_gradient. Not for an
        ! aligned space, whose basis depends on the equilibrium. drift, parallel_viscosity: those
        ! of resistive_modes.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, eta
        complex(dp), intent(in) :: growth, x(:)
        type(flux_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        real(dp), intent(in), optional :: viscosity, drift, parallel_viscosity
        complex(dp), intent(in), optional :: part
        integer, intent(in), optional :: vacuum_grid(2)
        real(dp), intent(in), optional :: surface(:, :), conductance
        logical, intent(in), optional :: kept(:, :)
        type(coil_circuits_t), intent(in), optional :: circuits
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        type(csc_z_t) :: stiffness, mass, damping
        type(fortsparse_status_t) :: info
        complex(dp), allocatable :: y(:), turning(:)
        real(dp) :: scale
        complex(dp) :: slope, currents
        real(dp) :: xq(space%degree + 3), wq(space%degree + 3), wa, nu, slip, along, ohm, value, outside
        logical :: resistive
        integer :: el, iq, i, j, k, nq, na, ne, nv, ok, bad
        status = 1
        if (.not. allocated(space%potential_dof)) return
        if (size(x) /= space%ndof .or. space%aligned) return
        if (allocated(space%vacuum) .neqv. present(vacuum_grid)) return
        resistive = present(conductance)
        if (present(circuits)) resistive = resistive .or. circuits%resistance > 0
        if (allocated(space%wall_decay) .neqv. resistive) return
        nu = 0
        if (present(viscosity)) nu = viscosity
        slip = 0
        if (present(drift)) slip = drift
        along = 0
        if (present(parallel_viscosity)) along = parallel_viscosity
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, info, resistivity=eta, &
            viscosity=viscosity, damping=damping, drift=drift, &
            parallel_viscosity=parallel_viscosity)
        if (info%code /= FORTSPARSE_OK) return
        call left_vector(stiffness, damping, mass, growth, x, y, gradient%defect, ok)
        if (ok /= 0) return
        slope = dot_product(y, csc_matvec(damping, x) + 2*growth*csc_matvec(mass, x))
        if (.not. abs(slope) > 0) return
        ! Re(part d gamma) = Re(y^H dP x)
        slope = -1/slope
        if (present(part)) slope = slope*part
        y = conjg(slope)*y
        scale = sum(abs(y*growth*csc_matvec(damping, x)))
        ! d_zeta D of the mode, which a flow carries along
        allocate (turning(size(x)), source=(0.0_dp, 0.0_dp))
        do k = 1, space%nh
            call turn(space%radial_dof(:, k)); call turn(space%theta_dof(:, k))
            call turn(space%zeta_dof(:, k))
        end do
        nq = size(xq); na = space%ntheta*space%nzeta
        ne = na*nq*(size(space%edges) - 1); nv = 0
        if (present(vacuum_grid)) nv = product(vacuum_grid)
        allocate (gradient%at(3, ne + nv))
        allocate (gradient%point(size(gradient%at, 2)))
        wa = twopi/space%ntheta*(twopi/(space%nfp*space%nzeta))
        bad = 0; value = 0; ohm = 0
        !$omp parallel do default(shared) schedule(dynamic) reduction(+: bad, value, ohm) &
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
                            value, ohm, ok)
                        bad = bad + ok
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        gradient%resistivity = ohm
        if (nv > 0) then
            call vacuum_energy_gradient(space, equilibrium, vacuum_grid, mu, y, x, growth, &
                gradient%at(:, ne + 1:), gradient%point(ne + 1:), gradient%wall, outside, &
                currents, ok, surface, conductance, kept, circuits, gradient%coils)
            if (ok /= 0) return
            value = value + outside
            gradient%conductance = real(growth*currents, dp)
        end if
        ! The sum over the points repeats y^H P x of the matrices.
        gradient%defect = max(gradient%defect, abs(value)/scale)
        if (bad == 0 .and. ieee_is_finite(value)) status = 0
    contains
        subroutine turn(dofs)
            integer, intent(in) :: dofs(:)
            integer :: l
            do l = 1, size(dofs)
                if (dofs(l) > 0) turning(dofs(l)) = cmplx(0, space%n(k), dp)*x(dofs(l))
            end do
        end subroutine turn

        subroutine add_point(at, weight, slope, total, ohm, ok)
            real(dp), intent(in) :: at(3), weight
            type(flux_point_t), intent(out) :: slope
            real(dp), intent(inout) :: total, ohm
            integer, intent(out) :: ok
            type(flux_point_t) :: e
            type(flux_hot_t) :: hot
            logical :: anisotropic
            complex(dp) :: left(24), right(24), carried(12), phase
            real(dp) :: value, jac, dxu(3, 3), dxuu(3, 3, 3), ds(7), dlam(7), w, l(24), &
                s(24), n(24), m(3), z(12), data(7), dturn(0:2), deta
            integer :: half
            call density_jets(space, y, at(1), at(2), at(3), left, ok)
            if (ok /= 0) return
            call density_jets(space, x, at(1), at(2), at(3), right, ok)
            if (ok /= 0) return
            call equilibrium%evaluate(at(1), at(2), at(3), e)
            anisotropic = any(abs(e%hot) > 0)
            if (anisotropic) hot = flux_hot_of(e, mu)
            carried = 0
            if (any(abs(e%rotation) > 0)) call density_jets(space, turning, at(1), at(2), at(3), &
                carried, ok)
            if (ok /= 0) return
            data = [e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%p, e%density]
            do half = 1, 2
                ! Re(conj(u) v) of complex jets is the sum over their real and imaginary parts.
                phase = merge((1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp), half == 1)
                l = real(phase*left, dp); s = real(phase*right, dp)
                n = real(phase*growth*right, dp); m = real(phase*growth**2*right(1:3), dp)
                z = real(phase*carried, dp)
                call flux_resistive_gradient_array(e%xu, e%xuu, data, e%lam, e%rotation, &
                    eta/e%conductivity, gam, mu, nu, slip, along, l, s, n, m, z, value, jac, &
                    dxu, dxuu, ds, dlam, dturn, deta)
                w = sign(weight, jac)
                total = total + w*value; ohm = ohm + w*deta*eta/e%conductivity
                slope%rotation = slope%rotation + w*dturn
                slope%xu = slope%xu + w*dxu; slope%xuu = slope%xuu + w*dxuu
                slope%lam = slope%lam + w*dlam
                slope%psi1 = slope%psi1 + w*ds(1); slope%psi2 = slope%psi2 + w*ds(2)
                slope%iota = slope%iota + w*ds(3); slope%iota1 = slope%iota1 + w*ds(4)
                slope%pp = slope%pp + w*ds(5); slope%p = slope%p + w*ds(6)
                slope%density = slope%density + w*ds(7)
                if (anisotropic) call flux_hot_add(e, hot, mu, l(1:12), s(1:12), s(16:24), w, total, slope)
            end do
        end subroutine add_point
    end subroutine resistive_growth_gradient

    subroutine left_vector(stiffness, damping, mass, growth, x, y, residual, status)
        ! y^H (K + gamma N + gamma^2 M) = 0 by residual inverse iteration with one factorization
        ! next to gamma. residual: relative to the terms of the sum.
        type(csc_z_t), intent(in) :: stiffness, damping, mass
        complex(dp), intent(in) :: growth, x(:)
        complex(dp), allocatable, intent(out) :: y(:)
        real(dp), intent(out) :: residual
        integer, intent(out) :: status
        integer, parameter :: steps = 20
        real(dp), parameter :: offset = 1e-3_dp
        type(csc_z_t) :: near, at, adjoint
        type(sparse_solver_t) :: factor
        type(fortsparse_status_t) :: info
        complex(dp), allocatable :: right(:), left(:)
        real(dp), allocatable :: weight(:)
        real(dp) :: last
        integer :: i, j, k, step
        status = 1; residual = huge(1.0_dp)
        at = pencil(growth)
        near = pencil(growth*(1 + offset))
        allocate (weight(size(x)), source=1.0_dp)
        do j = 1, size(x)
            do k = near%col_ptr(j), near%col_ptr(j + 1) - 1
                if (near%row_idx(k) == j .and. abs(near%val(k)) > 0) weight(j) = 1/sqrt(abs(near%val(k)))
            end do
        end do
        do j = 1, size(x)
            do k = near%col_ptr(j), near%col_ptr(j + 1) - 1
                i = near%row_idx(k)
                near%val(k) = near%val(k)*weight(i)*weight(j)
                at%val(k) = at%val(k)*weight(i)*weight(j)
            end do
        end do
        call csc_conjugate_transpose(near, adjoint, info)
        if (info%code /= FORTSPARSE_OK) return
        factor%backend_id = FORTSPARSE_BACKEND_NATIVE
        factor%refine = .true.
        factor%options%symmetry = FORTSPARSE_SYM_GENERAL
        factor%options%lu_method = FORTSPARSE_LU_SUPERNODAL
        if (native_ordering_available(FORTSPARSE_ORDER_AMD)) &
            factor%options%ordering = FORTSPARSE_ORDER_AMD
        call sparse_factor(factor, adjoint, info)
        if (info%code /= FORTSPARSE_OK) return
        call csc_conjugate_transpose(at, adjoint, info)
        if (info%code /= FORTSPARSE_OK) return
        allocate (left(size(x)))
        right = weight*(csc_matvec(damping, x) + 2*growth*csc_matvec(mass, x))
        call sparse_solve(factor, right, left, info)
        if (info%code /= FORTSPARSE_OK) return
        y = left/norm2(abs(left))
        last = huge(1.0_dp)
        do step = 1, steps
            right = csc_matvec(adjoint, y)
            residual = norm2(abs(right))/norm2(abs(y))
            ! Rounding ends the decrease.
            if (residual > last/2) exit
            last = residual
            call sparse_solve(factor, right, left, info)
            if (info%code /= FORTSPARSE_OK) return
            y = y - left
        end do
        call sparse_destroy(factor)
        y = weight*y
        status = 0
    contains
        function pencil(gamma) result(p)
            complex(dp), intent(in) :: gamma
            type(csc_z_t) :: p
            p = stiffness
            p%val = stiffness%val + gamma*damping%val + gamma**2*mass%val
        end function pencil
    end subroutine left_vector
end module milca_resistive_gradient
