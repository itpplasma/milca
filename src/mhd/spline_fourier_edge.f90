module milca_spline_fourier_edge
    ! Shape and field of the plasma edge of a solved spline-Fourier equilibrium, and
    ! their derivatives in its data (docs/spline-fourier-map.md, "Field on the plasma
    ! edge"). The sheet current n x B on the edge gives the field of the plasma
    ! outside, from which TIAGO computes the signals of magnetic sensors.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_angle, sf_map_radial_basis, SF_OK, &
        SF_R, SF_Z, SF_LAMBDA
    use milca_spline_fourier_leaves, only: sf_edge_point, sf_edge_point_jvp, sf_edge_point_vjp
    use milca_spline_fourier_surfaces, only: sf_profile_basis
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    implicit none
    private
    public :: sf_edge_t, sf_edge, sf_edge_tangent, sf_edge_pullback

    !> Cartesian components at the points: position [m], its derivatives in theta and
    !> phi, field [T]. Also a change of them, or the derivatives of an observable.
    type :: sf_edge_t
        real(dp), allocatable :: x(:, :), x_theta(:, :), x_phi(:, :), b(:, :)
    end type sf_edge_t

    real(dp), parameter :: pi = acos(-1.0_dp)
    ! Field, rho derivative and (theta, phi) derivatives of the variables u of the leaves
    integer, parameter :: field(10) = [SF_R, SF_R, SF_R, SF_R, SF_Z, SF_Z, SF_Z, SF_Z, &
        SF_LAMBDA, SF_LAMBDA], radial(10) = [0, 1, 0, 0, 0, 1, 0, 0, 0, 0], &
        poloidal(10) = [0, 0, 1, 0, 0, 0, 1, 0, 1, 0], &
        toroidal(10) = [0, 0, 0, 1, 0, 0, 0, 1, 0, 1]
contains
    subroutine sf_edge(map, theta, phi, edge)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: theta(:), phi(:)
        type(sf_edge_t), intent(out) :: edge
        real(dp) :: u(size(theta), 10), flux(2)
        call variables(map, map, .false., theta, phi, u, flux)
        call reserve(edge, size(theta))
        call sf_edge_point(u(:, 1), u(:, 2), u(:, 3), u(:, 4), u(:, 5), u(:, 6), u(:, 7), &
            u(:, 8), u(:, 9), u(:, 10), flux(1), flux(2), cos(phi), sin(phi), &
            edge%x(1, :), edge%x(2, :), edge%x(3, :), &
            edge%x_theta(1, :), edge%x_theta(2, :), edge%x_theta(3, :), &
            edge%x_phi(1, :), edge%x_phi(2, :), edge%x_phi(3, :), &
            edge%b(1, :), edge%b(2, :), edge%b(3, :))
    end subroutine sf_edge

    subroutine sf_edge_tangent(map, response, theta, phi, change)
        !! response: change of the state from sf_linear_t%tangent
        type(sf_map_t), intent(in) :: map, response
        real(dp), intent(in) :: theta(:), phi(:)
        type(sf_edge_t), intent(out) :: change
        real(dp) :: u(size(theta), 10), du(size(theta), 10), flux(2), dflux(2)
        call variables(map, map, .false., theta, phi, u, flux)
        call variables(map, response, .true., theta, phi, du, dflux)
        call reserve(change, size(theta))
        call sf_edge_point_jvp(u(:, 1), u(:, 2), u(:, 3), u(:, 4), u(:, 5), u(:, 6), u(:, 7), &
            u(:, 8), u(:, 9), u(:, 10), flux(1), flux(2), cos(phi), sin(phi), &
            du(:, 1), du(:, 2), du(:, 3), du(:, 4), du(:, 5), du(:, 6), du(:, 7), du(:, 8), &
            du(:, 9), du(:, 10), dflux(1), dflux(2), &
            change%x(1, :), change%x(2, :), change%x(3, :), &
            change%x_theta(1, :), change%x_theta(2, :), change%x_theta(3, :), &
            change%x_phi(1, :), change%x_phi(2, :), change%x_phi(3, :), &
            change%b(1, :), change%b(2, :), change%b(3, :))
    end subroutine sf_edge_tangent

    subroutine sf_edge_pullback(linear, theta, phi, weights, gradient, status)
        !! Derivatives in the data (sf_linear_t%adjoint) of an observable with the
        !! derivatives weights in the edge.
        type(sf_linear_t), intent(inout) :: linear
        real(dp), intent(in) :: theta(:), phi(:)
        type(sf_edge_t), intent(in) :: weights
        type(sf_data_t), intent(out) :: gradient
        integer, intent(out) :: status
        real(dp) :: u(size(theta), 10), w(size(theta), 10), flux(2), iota, unused(2)
        real(dp), dimension(size(theta)) :: gphip, gchip
        real(dp), allocatable :: y(:, :, :), basis_iota(:, :), basis_pressure(:, :), psi(:, :, :)
        integer :: e, i, k, m
        associate (map => linear%map)
            call variables(map, map, .false., theta, phi, u, flux)
            call sf_edge_point_vjp(u(:, 1), u(:, 2), u(:, 3), u(:, 4), u(:, 5), u(:, 6), &
                u(:, 7), u(:, 8), u(:, 9), u(:, 10), flux(1), flux(2), cos(phi), sin(phi), &
                weights%x(1, :), weights%x(2, :), weights%x(3, :), &
                weights%x_theta(1, :), weights%x_theta(2, :), weights%x_theta(3, :), &
                weights%x_phi(1, :), weights%x_phi(2, :), weights%x_phi(3, :), &
                weights%b(1, :), weights%b(2, :), weights%b(3, :), &
                w(:, 1), w(:, 2), w(:, 3), w(:, 4), w(:, 5), w(:, 6), w(:, 7), w(:, 8), &
                w(:, 9), w(:, 10), gphip, gchip)
            allocate (y, mold=map%y)
            y = 0
            call edge_basis(map, e, psi)
            do i = 1, 10
                do k = 1, map%nmode
                    m = map%m(k)
                    if (field(i) == SF_LAMBDA .and. map%harmonic) then
                        y(map%nregion, k, SF_LAMBDA) = y(map%nregion, k, SF_LAMBDA) &
                            + dot_product(w(:, i), wave(map, i, k, theta, phi))
                    else
                        y(e:e + map%degree, k, field(i)) = y(e:e + map%degree, k, field(i)) &
                            + psi(:, radial(i), m)*dot_product(w(:, i), wave(map, i, k, theta, phi))
                    end if
                end do
            end do
            call map%profile%evaluate(1.0_dp, iota, unused(1), unused(2))
            gradient%phiedge = (sum(gphip) + iota*sum(gchip))/pi
            call sf_profile_basis(map%profile, [1.0_dp], basis_iota, basis_pressure)
            gradient%iota = basis_iota(1, :)*sum(gchip)*flux(1)
            gradient%pressure = 0*basis_pressure(1, :)
            allocate (gradient%edge(map%nmode, 2), source=0.0_dp)
        end associate
        call linear%adjoint(y, gradient, status)
    end subroutine sf_edge_pullback

    subroutine variables(map, state, changed, theta, phi, u, flux)
        !! The variables u and flux = (phip, chip) on the edge of state, which is map or, with
        !! changed, a change of it.
        type(sf_map_t), intent(in) :: map, state
        logical, intent(in) :: changed
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp), intent(out) :: u(:, :), flux(2)
        real(dp), allocatable :: psi(:, :, :)
        real(dp) :: a, iota, change, unused(2)
        integer :: e, i, k
        call edge_basis(map, e, psi)
        u = 0
        do i = 1, 10
            do k = 1, map%nmode
                if (field(i) == SF_LAMBDA .and. map%harmonic) then
                    a = state%y(map%nregion, k, SF_LAMBDA)
                    if (.not. changed .and. allocated(map%reference)) &
                        a = a + dot_product(psi(:, 0, map%m(k)), map%reference(e:e + map%degree, k))
                else
                    a = dot_product(psi(:, radial(i), map%m(k)), &
                        state%y(e:e + map%degree, k, field(i)))
                end if
                u(:, i) = u(:, i) + a*wave(map, i, k, theta, phi)
            end do
        end do
        ! phip = phiedge/pi, chip = iota(1) phip
        call state%profile%evaluate(1.0_dp, iota, unused(1), unused(2))
        flux = state%phiedge/pi*[1.0_dp, iota]
        if (.not. changed) return
        change = iota
        call map%profile%evaluate(1.0_dp, iota, unused(1), unused(2))
        flux(2) = (iota*state%phiedge + change*map%phiedge)/pi
    end subroutine variables

    subroutine edge_basis(map, e, psi)
        type(sf_map_t), intent(in) :: map
        integer, intent(out) :: e
        real(dp), allocatable, intent(out) :: psi(:, :, :)
        integer :: status
        allocate (psi(0:map%degree, 0:1, 0:map%mpol))
        call sf_map_radial_basis(map, 1.0_dp, e, psi, status)
        if (status /= SF_OK) error stop 'edge_basis: rho = 1 has no basis'
    end subroutine edge_basis

    pure function wave(map, i, k, theta, phi) result(w)
        !! Angular part of mode k in variable i
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: i, k
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp) :: w(size(theta))
        real(dp) :: slope
        w = sf_map_angle(map, k, theta, phi)
        slope = poloidal(i)*map%m(k) - toroidal(i)*map%n(k)*map%nfp
        if (poloidal(i) + toroidal(i) == 0) then
            if (field(i) == SF_R) w = cos(w)
            if (field(i) /= SF_R) w = sin(w)
        else
            if (field(i) == SF_R) w = -slope*sin(w)
            if (field(i) /= SF_R) w = slope*cos(w)
        end if
    end function wave

    subroutine reserve(edge, n)
        type(sf_edge_t), intent(inout) :: edge
        integer, intent(in) :: n
        allocate (edge%x(3, n), edge%x_theta(3, n), edge%x_phi(3, n), edge%b(3, n))
    end subroutine reserve
end module milca_spline_fourier_edge
