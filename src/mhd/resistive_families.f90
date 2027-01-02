module milca_resistive_families
    ! Growth rates of linear resistive modes on nested flux surfaces
    ! (docs/stability-flux-coordinates.md, resistive modes). With xi, a proportional to
    ! exp(gamma t) the space of milca_ideal_flux gives
    !   K x + gamma N x + gamma^2 M x = 0,   x = (xi, a),
    ! M the inertia of xi and N the mass a . a/eta with the viscous work and the
    ! transport of a flow and of the ion drift. The first-order form in
    ! (x, v), v = gamma xi, is searched next to a shift sigma: one sparse LU of
    ! K + sigma N + sigma^2 M and Krylov-Schur for the largest
    ! 1/(gamma - sigma).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_eigen, only: krylov_schur, eigen_options_t, eigen_stats_t, EIGEN_OK, &
        EIGEN_NOT_CONVERGED, EIGEN_LARGEST_MAGNITUDE, eigen_complex_operator_dp_t
    use fortsparse, only: csc_z_t, csc_matvec, sparse_solver_t, sparse_factor, &
        sparse_solve, sparse_destroy, fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_GENERAL, FORTSPARSE_LU_SUPERNODAL, &
        FORTSPARSE_ORDER_AMD, native_ordering_available
    use milca_ideal_flux, only: flux_space_t, flux_assemble, flux_equilibrium_t
    implicit none
    private
    public :: resistive_modes

    type, extends(eigen_complex_operator_dp_t) :: inverse_t
        type(csc_z_t) :: mass, damping
        type(sparse_solver_t) :: factor
        logical, allocatable :: potential(:)
        !> Diagonal weights of (x, v), see resistive_modes.
        real(dp), allocatable :: weight(:)
        complex(dp) :: sigma = 0
        logical :: failed = .false.
    contains
        procedure :: apply => inverse_apply
    end type inverse_t
contains
    subroutine resistive_modes(space, equilibrium, gam, mu, eta, sigma, growth, x, &
            residual, status, viscosity, drift, parallel_viscosity)
        ! The size(growth) growth rates nearest to sigma, their fields x(:, k)
        ! in the unknowns of space and the residuals of the quadratic problem
        ! relative to the sum of its terms. gamma and sigma are in units of
        ! v_A/L, eta in units of mu0 v_A L, the viscosities in units of rho v_A L and
        ! drift, the ion inertial length times the share of the ions in the pressure,
        ! in L, those of the equilibrium.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, eta
        complex(dp), intent(in) :: sigma
        complex(dp), intent(out) :: growth(:), x(:, :)
        real(dp), intent(out) :: residual(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: viscosity, drift, parallel_viscosity
        type(csc_z_t) :: stiffness, shifted
        type(fortsparse_status_t) :: info
        type(inverse_t) :: inverse
        type(eigen_options_t) :: options
        type(eigen_stats_t) :: stats
        complex(dp), allocatable :: start(:), y(:, :), kx(:), nx(:), mx(:)
        real(dp), allocatable :: bound(:)
        integer :: i, j, k, nd, attempt
        status = 1; growth = 0; x = 0; residual = huge(1.0_dp)
        nd = space%ndof
        if (.not. allocated(space%potential_dof)) return
        if (size(x, 1) /= nd .or. size(x, 2) /= size(growth)) return
        if (size(residual) /= size(growth) .or. size(growth) < 1) return
        call flux_assemble(space, equilibrium, gam, mu, stiffness, inverse%mass, info, &
            resistivity=eta, viscosity=viscosity, damping=inverse%damping, drift=drift, &
            parallel_viscosity=parallel_viscosity)
        if (info%code /= FORTSPARSE_OK) return
        allocate(inverse%potential(nd), source=.false.)
        do k = 1, size(space%potential_dof)
            j = space%potential_dof(1 + modulo(k - 1, space%nr), &
                1 + modulo((k - 1)/space%nr, space%nh), 1 + (k - 1)/(space%nr*space%nh))
            if (j > 0) inverse%potential(j) = .true.
        end do
        ! The currents of a resistive wall have no inertia either.
        if (allocated(space%wall_decay)) &
            inverse%potential(nd - size(space%wall_decay) + 1:) = .true.
        ! The unknowns differ in size by many orders, above all the aligned ones.
        ! The square roots of the diagonals of sigma^2 M, sigma N and M turn the
        ! norm of (xi, a, v) into one of energies and scale the matrix.
        allocate(inverse%weight(2*nd), source=1.0_dp)
        do j = 1, nd
            do k = inverse%mass%col_ptr(j), inverse%mass%col_ptr(j + 1) - 1
                if (inverse%mass%row_idx(k) /= j) cycle
                if (inverse%potential(j)) then
                    inverse%weight(j) = sqrt(abs(sigma)*real(inverse%damping%val(k)))
                else
                    inverse%weight(nd + j) = sqrt(real(inverse%mass%val(k)))
                    inverse%weight(j) = abs(sigma)*inverse%weight(nd + j)
                end if
            end do
        end do
        allocate(start(2*nd), y(2*nd, size(growth)), bound(size(growth)))
        do j = 1, 2*nd
            start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
        end do
        ! K exceeds gamma^2 M by 1e9 at low growth rates. Without refinement the
        ! solves then carry relative errors up to 4e-3.
        inverse%factor%backend_id = FORTSPARSE_BACKEND_NATIVE
        inverse%factor%refine = .true.
        inverse%factor%options%symmetry = FORTSPARSE_SYM_GENERAL
        inverse%factor%options%lu_method = FORTSPARSE_LU_SUPERNODAL
        if (native_ordering_available(FORTSPARSE_ORDER_AMD)) &
            inverse%factor%options%ordering = FORTSPARSE_ORDER_AMD
        options%max_basis = 24 + 2*size(growth)
        options%which = EIGEN_LARGEST_MAGNITUDE
        ! A shift on a growth rate makes the matrix singular and the solves fail. The
        ! second attempt moves it by 1 %.
        do attempt = 1, 2
            inverse%sigma = sigma*(1 + 0.01_dp*(attempt - 1))
            inverse%failed = .false.
            shifted = stiffness
            do j = 1, nd
                do k = shifted%col_ptr(j), shifted%col_ptr(j + 1) - 1
                    i = shifted%row_idx(k)
                    shifted%val(k) = (stiffness%val(k) + inverse%sigma*inverse%damping%val(k) &
                        + inverse%sigma**2*inverse%mass%val(k)) &
                        /(inverse%weight(i)*inverse%weight(j))
                end do
            end do
            call sparse_factor(inverse%factor, shifted, info)
            status = 1
            if (info%code /= FORTSPARSE_OK) cycle
            ! The refined solves carry relative errors up to 4e-5. This tolerance leaves
            ! 1e-4 |gamma - sigma|. At low growth rates and close to sigma they carry more and
            ! the search does not end. The error bound |gamma - sigma|^2 of gamma then decides,
            ! after a short search and again after the long one.
            do j = 1, 2
                options%max_restarts = merge(4, 60, j == 1)
                call krylov_schur(inverse, start, growth, y, bound, 1e-4_dp, options, status, stats)
                if (status == EIGEN_NOT_CONVERGED) then
                    if (all(bound <= 1e-3_dp*abs(inverse%sigma*growth + 1)*abs(growth))) &
                        status = EIGEN_OK
                end if
                if (status /= EIGEN_NOT_CONVERGED) exit
                ! Gradients a = grad chi, which do not change the field, all have gamma = 0 and
                ! keep a stable plasma from converging. A mode nearer to sigma would stand out by now.
                if (all(abs(inverse%sigma*growth) < 1.01_dp)) status = EIGEN_OK
                if (status == EIGEN_OK) exit
            end do
            call sparse_destroy(inverse%factor)
            if (status == EIGEN_OK .and. .not. inverse%failed) exit
            status = 1
        end do
        if (status /= EIGEN_OK) return
        do k = 1, size(growth)
            growth(k) = inverse%sigma + 1/growth(k)
            x(:, k) = y(:nd, k)/inverse%weight(:nd)
            kx = csc_matvec(stiffness, x(:, k))
            nx = growth(k)*csc_matvec(inverse%damping, x(:, k))
            mx = growth(k)**2*csc_matvec(inverse%mass, x(:, k))
            residual(k) = norm2(abs(kx + nx + mx)) &
                /(norm2(abs(kx)) + norm2(abs(nx)) + norm2(abs(mx)))
        end do
        if (.not. all(ieee_is_finite(residual))) status = 1
    end subroutine resistive_modes

    subroutine inverse_apply(self, x, y)
        ! (x, v) -> (A - sigma)^(-1) (x, v) of the first-order form: v holds
        ! gamma xi on the unknowns of xi and zero on those of a, both times weight.
        class(inverse_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        type(fortsparse_status_t) :: info
        complex(dp) :: field(size(x)/2), source(size(x)/2)
        integer :: nd
        nd = size(x)/2
        field = x(:nd)/self%weight(:nd)
        source = x(nd + 1:)/self%weight(nd + 1:) + self%sigma*field
        source = -(csc_matvec(self%damping, field) + csc_matvec(self%mass, source)) &
            /self%weight(:nd)
        call sparse_solve(self%factor, source, y(:nd), info)
        if (info%code /= FORTSPARSE_OK) self%failed = .true.
        y(nd + 1:) = merge(cmplx(0, 0, dp), (field + self%sigma*y(:nd)/self%weight(:nd)) &
            *self%weight(nd + 1:), self%potential)
    end subroutine inverse_apply
end module milca_resistive_families
