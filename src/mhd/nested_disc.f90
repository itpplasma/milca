module milca_nested_disc
    !! A disc mapped onto the nested surfaces of an equilibrium, with their label rho and angle theta as
    !! polar coordinates: reference domain of the reduced and of the full model.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_meridian_feec_n, only: meridian_feec_t, meridian_lagrange_nodes
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_nonnested_mapped, only: nn_map_t
    use milca_nonnested_coupled, only: nc_trig
    implicit none
    private
    public :: nested_disc_rings, nested_disc_set, nested_disc_point, nested_disc_evaluate, nested_disc_position
    public :: nested_disc_deviation, nested_disc_field, nested_disc_current
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)

    ! The equilibrium on the reference disc of centre r0 and radius a. turn is the sense of theta
    ! in the plane (R, Z), sense that of the toroidal field, which is positive in the solver.
    type, public :: nested_disc_t
        class(flux_equilibrium_t), pointer :: eq => null()
        real(dp) :: unit = 1, r0 = 0, a = 0, turn = 1, sense = 1, f = 0
        real(dp) :: twist = 0 ! largest difference of zeta and the geometric angle [rad]
    end type
    !> Held here, so that the procedures passed as arguments need no host variables
    type(nested_disc_t), public, protected :: disc
contains
    subroutine nested_disc_set(eq, unit)
        !! The disc of eq, whose field is in units of unit [T], with lengths in m
        class(flux_equilibrium_t), intent(in), target :: eq
        real(dp), intent(in) :: unit
        type(nested_disc_t) :: d
        integer, parameter :: nt = 128, nz = 128
        type(flux_point_t) :: p
        real(dp) :: area, g, b(3), jac
        integer :: i, j
        d%eq => eq; d%unit = unit
        area = 0; g = 0
        do j = 1, nz
            do i = 1, nt
                call eq%evaluate(1.0_dp, twopi*i/nt, twopi*j/nz, p)
                associate (r => norm2(p%x(1:2)))
                    d%r0 = d%r0 + r/(nt*nz)
                    area = area + twopi*r*p%xu(3, 2)/(nt*nz)
                    d%twist = max(d%twist, norm2(p%x(1:2)/r - [cos(twopi*j/nz), sin(twopi*j/nz)]))
                end associate
                jac = dot_product(p%xu(:, 1), cross(p%xu(:, 2), p%xu(:, 3)))
                b = p%psi1/jac*((p%iota - p%lam(2))*p%xu(:, 2) + (1 + p%lam(1))*p%xu(:, 3))
                g = g + unit*dot_product(b, p%xu(:, 3))/(nt*nz)
            end do
        end do
        d%a = sqrt(abs(area)/(twopi/2)); d%turn = sign(1.0_dp, area)
        d%f = abs(g); d%sense = sign(1.0_dp, g)
        disc = d
    end subroutine

    pure function nested_disc_rings(count, centre) result(u)
        !! Labels of the rings of a mesh, five times as dense at centre as far from it
        integer, intent(in) :: count
        real(dp), intent(in) :: centre
        integer, parameter :: n = 2000
        real(dp) :: u(count), c(0:n)
        integer :: k
        c(0) = 0
        do k = 1, n
            c(k) = c(k - 1) + 1 + 4*exp(-(((k - 0.5_dp)/n - centre)/0.12_dp)**2)
        end do
        do k = 1, count
            u(k) = real(minloc(abs(c - k*c(n)/count), 1) - 1, dp)/n
        end do
    end function

    subroutine nested_disc_point(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [disc%r0 + disc%a*u*cos(theta), disc%a*u*sin(theta)]
    end subroutine

    subroutine nested_disc_evaluate(x, phi, p, rho)
        ! The equilibrium at the image of the point x of the disc
        real(dp), intent(in) :: x(2), phi
        type(flux_point_t), intent(out) :: p
        real(dp), intent(out) :: rho
        rho = min(1.0_dp, max(1.0e-6_dp, hypot(x(1) - disc%r0, x(2))/disc%a))
        call disc%eq%evaluate(rho, disc%turn*atan2(x(2), x(1) - disc%r0), phi, p)
    end subroutine

    subroutine nested_disc_position(x, phi, y)
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: y(2)
        type(flux_point_t) :: p
        real(dp) :: rho
        call nested_disc_evaluate(x, phi, p, rho)
        y = [norm2(p%x(1:2)), p%x(3)]
    end subroutine

    real(dp) function nested_disc_deviation(fs, map, modes) result(d)
        ! Largest distance of the mapped nodes from the surfaces between the planes of the map
        type(meridian_feec_t), intent(in) :: fs
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: modes
        real(dp), allocatable :: nodes(:, :)
        real(dp) :: tr(2*modes + 1), dtr(2*modes + 1), y(2), phi
        integer :: i, j
        call meridian_lagrange_nodes(fs, nodes)
        d = 0
        do j = 1, 7
            phi = twopi*j/7.3_dp
            call nc_trig(modes, phi, tr, dtr)
            do i = 1, fs%n0
                call nested_disc_position(nodes(:, i), phi, y)
                d = max(d, norm2(nodes(:, i) + matmul(map%d(i, :, :), tr) - y))
            end do
        end do
    end function

    pure function nested_disc_field(p, phi) result(b)
        !! Components (R, phi, Z) of the field at p [T]
        type(flux_point_t), intent(in) :: p
        real(dp), intent(in) :: phi
        real(dp) :: b(3)
        b = nested_disc_components(p%psi1/dot_product(p%xu(:, 1), cross(p%xu(:, 2), p%xu(:, 3))) &
            *((p%iota - p%lam(2))*p%xu(:, 2) + (1 + p%lam(1))*p%xu(:, 3)), phi)
    end function

    function nested_disc_current(x, phi) result(j)
        !! Components (R, phi, Z) of mu0 J at the image of the point x of the disc [T/m]
        real(dp), intent(in) :: x(2), phi
        real(dp) :: j(3)
        type(flux_point_t) :: p
        real(dp) :: rho, y(2), jac, b(3), g(3, 3), q(3), t(12, 12)
        y = x - [disc%r0, 0.0_dp]
        ! Second derivatives of a splined equilibrium are too inaccurate next to the axis.
        if (norm2(y) < 1.0e-2_dp*disc%a) y = [1.0e-2_dp*disc%a, 0.0_dp]
        call nested_disc_evaluate(y + [disc%r0, 0.0_dp], phi, p, rho)
        call flux_jets_array(p%xu, p%xuu, p%psi1, p%psi2, p%iota, p%iota1, p%pp, p%lam, jac, b, g, q, t)
        j = nested_disc_components([g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)], phi)
    end function

    pure function nested_disc_components(b, phi) result(c)
        ! Components (R, phi, Z) in T and m, with a positive toroidal field, of a Cartesian vector
        real(dp), intent(in) :: b(3), phi
        real(dp) :: c(3)
        c = disc%sense*disc%unit*[b(1)*cos(phi) + b(2)*sin(phi), b(2)*cos(phi) - b(1)*sin(phi), b(3)]
    end function

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end module milca_nested_disc
