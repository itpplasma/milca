module milca_spline_fourier_sensitivity
    ! Response of a solved spline-Fourier equilibrium to its data theta, and the
    ! transpose (docs/spline-fourier-map.md, "Derivatives in the data"). The
    ! gradient of the energy W(y, theta) vanishes at the solution, so
    !     K dy = -W_ytheta dtheta,   dJ/dtheta = J_theta - lambda^T W_ytheta,
    !     K lambda = J_y,
    ! with the exact Hessian K = W_yy, factored once for any number of changes
    ! and observables J. The iteration that found y does not enter.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_hessian, sf_map_dof, radial_values, &
        point_fields, add_point_gradient, indefinite_factor_t, indefinite_factor, &
        indefinite_solve, SF_OK, SF_BAD_INPUT, SF_LAMBDA
    use milca_spline_fourier_leaves, only: sf_point_gradient, sf_point_hessian, &
        sf_point_chip_hessian
    use milca_spline_fourier_surfaces, only: sf_profile_basis
    implicit none
    private
    public :: sf_data_t, sf_linear_t

    !> A change of the data, or the derivatives of an observable in them: R and Z
    !> of the edge (mode, field), the coefficients of iota and mu0 p
    !> (sf_profile_basis) and the edge flux.
    type :: sf_data_t
        real(dp), allocatable :: edge(:, :), iota(:), pressure(:)
        real(dp) :: phiedge = 0
    end type sf_data_t

    type :: sf_linear_t
        type(sf_map_t) :: map
        type(indefinite_factor_t) :: factor
        real(dp), allocatable :: basis_iota(:, :), basis_pressure(:, :)
    contains
        procedure :: init => linear_init
        procedure :: tangent => linear_tangent
        procedure :: adjoint => linear_adjoint
    end type sf_linear_t

    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine linear_init(self, map, status)
        !! map is a converged state with the harmonic lambda and prescribed iota.
        class(sf_linear_t), intent(out) :: self
        type(sf_map_t), intent(in) :: map
        integer, intent(out) :: status
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :)
        integer :: n
        status = SF_BAD_INPUT
        if (.not. map%harmonic .or. map%annulus .or. allocated(map%current_target)) return
        self%map = map
        call sf_profile_basis(map%profile, map%rho**2, self%basis_iota, self%basis_pressure)
        n = map%nbasis*map%nband*map%nmode
        allocate (ab((map%degree + 1)*map%nband*map%nmode, n))
        allocate (border(n, map%nmode), corner(map%nmode, map%nmode))
        call sf_map_hessian(map, ab, .false., border, corner)
        call indefinite_factor(map, ab, self%factor, status, border, corner)
    end subroutine linear_init

    subroutine linear_tangent(self, change, response, status)
        !! The change of the state as a map: y, profile and edge flux hold their
        !! changes, so that every linear function of a map applies to it.
        class(sf_linear_t), intent(inout) :: self
        type(sf_data_t), intent(in) :: change
        type(sf_map_t), intent(out) :: response
        integer, intent(out) :: status
        real(dp), allocatable :: load(:, :, :), unused(:, :)
        real(dp) :: flux(3, self%map%nrad)
        associate (map => self%map)
            response = map
            response%y = 0
            response%y(map%nbasis, :, 1:2) = change%edge
            if (allocated(map%profile%iota_values)) then
                call response%profile%set_hermite_iota(map%profile%iota_knots, &
                    change%iota(:size(change%iota)/2), change%iota(size(change%iota)/2 + 1:))
            else
                response%profile%iota = change%iota
            end if
            if (allocated(map%profile%pressure_values)) then
                call response%profile%set_hermite_pressure(map%profile%pressure_knots, &
                    change%pressure(:size(change%pressure)/2), &
                    change%pressure(size(change%pressure)/2 + 1:))
            else
                response%profile%pressure = change%pressure
            end if
            response%phiedge = change%phiedge
            flux(1, :) = change%phiedge*map%rho/pi
            flux(2, :) = matmul(self%basis_iota, change%iota)*map%phip &
                + map%chip/map%phip*flux(1, :)
            flux(3, :) = matmul(self%basis_pressure, change%pressure)
            call second_variation(map, response%y, flux, load, unused)
            call solve(self, -load, response%y, status)
            response%y(map%nbasis, :, 1:2) = change%edge
        end associate
    end subroutine linear_tangent

    subroutine linear_adjoint(self, y, gradient, status)
        !! y holds the derivatives of an observable in the state, gradient its
        !! explicit derivatives in the data on entry and the total ones on exit.
        class(sf_linear_t), intent(inout) :: self
        real(dp), intent(in) :: y(:, :, :)
        type(sf_data_t), intent(inout) :: gradient
        integer, intent(out) :: status
        real(dp), allocatable :: lambda(:, :, :), product(:, :, :), slope(:, :)
        real(dp) :: flux(3, self%map%nrad)
        associate (map => self%map)
            allocate (lambda, mold=map%y)
            call solve(self, y, lambda, status)
            if (status /= SF_OK) return
            flux = 0
            call second_variation(map, lambda, flux, product, slope)
            gradient%edge = gradient%edge + y(map%nbasis, :, 1:2) - product(map%nbasis, :, 1:2)
            gradient%iota = gradient%iota - matmul(slope(2, :)*map%phip, self%basis_iota)
            gradient%pressure = gradient%pressure - matmul(slope(3, :), self%basis_pressure)
            gradient%phiedge = gradient%phiedge &
                - sum((slope(1, :) + map%chip/map%phip*slope(2, :))*map%rho)/pi
        end associate
    end subroutine linear_adjoint

    subroutine solve(self, b, x, status)
        !! K x = b on the free coefficients, x = 0 on the fixed ones.
        type(sf_linear_t), intent(inout) :: self
        real(dp), intent(in) :: b(:, :, :)
        real(dp), intent(out) :: x(:, :, :)
        integer, intent(out) :: status
        real(dp) :: rhs(self%factor%n), sol(self%factor%n), rl(self%factor%nl), xl(self%factor%nl)
        integer :: slot, k, f, g
        associate (map => self%map)
            rhs = 0
            do f = 1, 2
                do k = 1, map%nmode
                    do slot = 1, map%nbasis
                        if (.not. map%fixed(slot, k, f)) rhs(sf_map_dof(map, slot, k, f)) = &
                            b(slot, k, f)
                    end do
                end do
            end do
            rl = b(1, :, SF_LAMBDA)
            ! lambda has no constant: its unit row stays zero.
            rl(1) = 0
            call indefinite_solve(self%factor, rhs, sol, xl, status, rl)
            if (status /= SF_OK) return
            x = 0
            do f = 1, 2
                do k = 1, map%nmode
                    do slot = 1, map%nbasis
                        g = sf_map_dof(map, slot, k, f)
                        if (.not. map%fixed(slot, k, f)) x(slot, k, f) = sol(g)
                    end do
                end do
            end do
            x(1, 2:, SF_LAMBDA) = xl(2:)
        end associate
    end subroutine solve

    subroutine second_variation(map, dy, flux, product, slope)
        !! product = W_yy dy + W_yf df on every coefficient, the fixed ones
        !! included, and slope = W_fy dy for f = (Phi'/2 pi, iota Phi'/2 pi, mu0 p)
        !! at the radial points. The magnetic part of the point energy is
        !! quadratic in the two fluxes, so Euler's identity gives its derivative
        !! in the first from the one in the second. The pressure part is linear.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: dy(:, :, :), flux(:, :)
        real(dp), allocatable, intent(out) :: product(:, :, :), slope(:, :)
        real(dp) :: a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10), dv(map%ntheta, map%nphi, 10)
        real(dp) :: gp(map%ntheta, map%nphi, 10), mixed(10, 3), h(10, 10), weight
        integer :: color, ee, r, i, j
        allocate (product, mold=dy)
        allocate (slope(3, map%nrad))
        product = 0; slope = 0
        do color = 0, map%degree
            !$omp parallel do schedule(dynamic) default(shared) &
            !$omp private(ee, r, a, v, dv, gp, mixed, h, weight, i, j)
            do ee = 1, map%nelem
                if (mod(ee, map%degree + 1) /= color) cycle
                do r = (ee - 1)*map%ngauss + 1, ee*map%ngauss
                    call radial_values(map, r, map%y, a)
                    call point_fields(map, a, v)
                    call radial_values(map, r, dy, a)
                    call point_fields(map, a, dv)
                    weight = map%wrad(r)*4*pi**2/(map%ntheta*map%nphi)
                    do j = 1, map%nphi
                        do i = 1, map%ntheta
                            call point(v(i, j, :), map%phip(r), map%chip(r), map%pres(r), &
                                map%mu0, h, mixed)
                            gp(i, j, :) = matmul(h, dv(i, j, :)) + matmul(mixed, flux(:, r))
                            slope(:, r) = slope(:, r) + weight*matmul(dv(i, j, :), mixed)
                        end do
                    end do
                    call add_point_gradient(map, r, weight, gp, product)
                end do
            end do
            !$omp end parallel do
        end do
    end subroutine second_variation

    pure subroutine point(v, phip, chip, pres, mu0, h, mixed)
        real(dp), intent(in) :: v(10), phip, chip, pres, mu0
        real(dp), intent(out) :: h(10, 10), mixed(10, 3)
        real(dp) :: g(10), c(10), p(55), w, jac, gc, hcc
        integer :: i, j
        call sf_point_hessian(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, pres, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), &
            g(9), g(10), p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), p(9), p(10), p(11), &
            p(12), p(13), p(14), p(15), p(16), p(17), p(18), p(19), p(20), p(21), p(22), &
            p(23), p(24), p(25), p(26), p(27), p(28), p(29), p(30), p(31), p(32), p(33), &
            p(34), p(35), p(36), p(37), p(38), p(39), p(40), p(41), p(42), p(43), p(44), &
            p(45), p(46), p(47), p(48), p(49), p(50), p(51), p(52), p(53), p(54), p(55))
        do j = 1, 10
            do i = 1, j
                h(i, j) = p(i + j*(j - 1)/2); h(j, i) = h(i, j)
            end do
        end do
        call sf_point_chip_hessian(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, pres, mu0, gc, c(1), c(2), c(3), c(4), c(5), c(6), c(7), c(8), c(9), &
            c(10), hcc)
        mixed(:, 2) = c
        call sf_point_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, 0.0_dp, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), &
            g(9), g(10))
        mixed(:, 1) = (2*g - chip*c)/phip
        call sf_point_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            0.0_dp, 0.0_dp, 1.0_dp, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), &
            g(8), g(9), g(10))
        mixed(:, 3) = g
    end subroutine point
end module milca_spline_fourier_sensitivity
