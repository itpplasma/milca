module milca_tiago_magnetics
    ! Magnetic signals of a MILCA equilibrium with TIAGO's plasma source, and their
    ! derivatives in the data of the equilibrium. MILCA gives shape and field of the plasma
    ! edge. TIAGO places the sheet current n x B on it and gives each signal as a sum over
    ! the sheet, with the weights and their derivatives in the edge points.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_edge, only: sf_edge_t, sf_edge, sf_edge_tangent, sf_edge_pullback
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    use tiago_plasma_support, only: plasma_support_t
    implicit none
    private
    public :: magnetic_sensors_t, nested_magnetics_t

    !> Signal j is the sum over owner == j of A.dl in loops and of B.dl in probes.
    type :: magnetic_sensors_t
        integer :: signals = 0
        real(dp), allocatable :: loop_points(:, :), loop_steps(:, :)
        real(dp), allocatable :: probe_points(:, :), probe_axes(:, :)
        integer, allocatable :: loop_owner(:), probe_owner(:)
    end type magnetic_sensors_t

    type :: nested_magnetics_t
        type(plasma_support_t) :: source
        real(dp), allocatable :: theta(:), phi(:)
        !> Derivatives of each signal in shape and field of the edge
        type(sf_edge_t), allocatable :: weights(:)
        real(dp), allocatable :: signal(:)
        !> Derivatives of each signal in the vector potential of from_edge, (3, point, signal)
        real(dp), allocatable :: potential(:, :, :)
    contains
        procedure :: init => magnetics_init
        procedure :: from_edge => magnetics_from_edge
        procedure :: change => magnetics_change
        procedure :: tangent => magnetics_tangent
        procedure :: pullback => magnetics_pullback
    end type nested_magnetics_t

    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine magnetics_init(self, map, sensors, ntheta, nphi)
        !! ntheta x nphi points over the whole torus
        class(nested_magnetics_t), intent(out) :: self
        type(sf_map_t), intent(in) :: map
        type(magnetic_sensors_t), intent(in) :: sensors
        integer, intent(in) :: ntheta, nphi
        type(sf_edge_t) :: edge
        real(dp) :: theta(ntheta*nphi), phi(ntheta*nphi)
        integer :: i, j
        theta = [((twopi*i/ntheta, i=0, ntheta - 1), j=0, nphi - 1)]
        phi = [((twopi*j/nphi, i=0, ntheta - 1), j=0, nphi - 1)]
        call sf_edge(map, theta, phi, edge)
        call self%from_edge(edge, sensors, ntheta, nphi)
        self%theta = theta; self%phi = phi
    end subroutine magnetics_init

    subroutine magnetics_from_edge(self, edge, sensors, ntheta, nphi, potential)
        !! edge: a flux surface around all currents of the plasma, theta running first. On any
        !! other surface the flux through it counts too: with the vector potential A of b,
        !! curl(int (n x A)/r dS)/(4 pi) adds to the potential outside. The derivatives in the
        !! shape are then not available.
        class(nested_magnetics_t), intent(out) :: self
        type(sf_edge_t), intent(in) :: edge
        type(magnetic_sensors_t), intent(in) :: sensors
        integer, intent(in) :: ntheta, nphi
        real(dp), intent(in), optional :: potential(:, :)
        real(dp), allocatable, dimension(:, :, :) :: w, gx, wb, gb
        real(dp) :: bw(3), area(3), d(3), r
        integer :: i, j, k
        call self%source%init_from_surface(edge%x, edge%x_theta, edge%x_phi, edge%b, &
            twopi/ntheta, twopi/nphi)
        call self%source%potential_weights(sensors%loop_points, sensors%loop_steps, &
            sensors%loop_owner, sensors%signals, w, gx)
        call self%source%field_weights(sensors%probe_points, sensors%probe_axes, &
            sensors%probe_owner, sensors%signals, wb, gb)
        w = w + wb; gx = gx + gb
        allocate (self%weights(sensors%signals), self%signal(sensors%signals))
        associate (c => self%source%sheet_scale)
            do j = 1, sensors%signals
                self%signal(j) = sum(self%source%sheet*w(:, :, j))
                ! sheet = c (x_theta x x_phi) x b
                self%weights(j) = edge
                self%weights(j)%x = gx(:, :, j)
                do k = 1, size(edge%b, 2)
                    bw = c*cross(edge%b(:, k), w(:, k, j))
                    self%weights(j)%x_theta(:, k) = cross(edge%x_phi(:, k), bw)
                    self%weights(j)%x_phi(:, k) = cross(bw, edge%x_theta(:, k))
                    self%weights(j)%b(:, k) = &
                        c*cross(w(:, k, j), cross(edge%x_theta(:, k), edge%x_phi(:, k)))
                end do
            end do
        end associate
        if (.not. present(potential)) return
        ! Curl of the weights above: that of a loop is its field weight
        call self%source%field_weights(sensors%loop_points, sensors%loop_steps, &
            sensors%loop_owner, sensors%signals, w)
        do i = 1, size(sensors%probe_owner)
            j = sensors%probe_owner(i)
            do k = 1, size(edge%b, 2)
                d = sensors%probe_points(:, i) - edge%x(:, k)
                r = norm2(d)
                w(:, k, j) = w(:, k, j) + 3*dot_product(d, sensors%probe_axes(:, i))*d/r**5 &
                    - sensors%probe_axes(:, i)/r**3
            end do
        end do
        allocate (self%potential, mold=w)
        do j = 1, sensors%signals
            do k = 1, size(edge%b, 2)
                area = self%source%sheet_scale*cross(edge%x_theta(:, k), edge%x_phi(:, k))
                self%potential(:, k, j) = cross(w(:, k, j), area)
            end do
            self%signal(j) = self%signal(j) + sum(self%potential(:, :, j)*potential)
            self%weights(j)%x = 0; self%weights(j)%x_theta = 0; self%weights(j)%x_phi = 0
        end do
    end subroutine magnetics_from_edge

    pure function magnetics_change(self, edge) result(change)
        !! edge: change of the edge at the points of init, from any source
        class(nested_magnetics_t), intent(in) :: self
        type(sf_edge_t), intent(in) :: edge
        real(dp) :: change(size(self%signal))
        integer :: j
        do j = 1, size(change)
            associate (w => self%weights(j))
                change(j) = sum(w%x*edge%x) + sum(w%x_theta*edge%x_theta) &
                    + sum(w%x_phi*edge%x_phi) + sum(w%b*edge%b)
            end associate
        end do
    end function magnetics_change

    function magnetics_tangent(self, map, response) result(change)
        !! response: change of the state from sf_linear_t%tangent
        class(nested_magnetics_t), intent(in) :: self
        type(sf_map_t), intent(in) :: map, response
        real(dp) :: change(size(self%signal))
        type(sf_edge_t) :: edge
        call sf_edge_tangent(map, response, self%theta, self%phi, edge)
        change = self%change(edge)
    end function magnetics_tangent

    subroutine magnetics_pullback(self, linear, signal, gradient, status)
        !! signal: derivatives of an observable, such as a misfit, in the signals
        class(nested_magnetics_t), intent(in) :: self
        type(sf_linear_t), intent(inout) :: linear
        real(dp), intent(in) :: signal(:)
        type(sf_data_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(sf_edge_t) :: total
        integer :: j
        total = self%weights(1)
        total%x = 0; total%x_theta = 0; total%x_phi = 0; total%b = 0
        do j = 1, size(signal)
            total%x = total%x + signal(j)*self%weights(j)%x
            total%x_theta = total%x_theta + signal(j)*self%weights(j)%x_theta
            total%x_phi = total%x_phi + signal(j)*self%weights(j)%x_phi
            total%b = total%b + signal(j)*self%weights(j)%b
        end do
        call sf_edge_pullback(linear, self%theta, self%phi, total, gradient, status)
    end subroutine magnetics_pullback

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_tiago_magnetics
