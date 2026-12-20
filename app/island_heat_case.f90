!> Field, source and mesh map of the island benchmarks against JOREK
!! (benchmarks/island-heat-jorek and benchmarks/island-pressure-jorek):
!! B = grad(phi) x grad(psi_h) + F grad(phi),
!! psi_h = F/(2 R0 q2) log(1 + q2 r^2/q0) + eps r^2 cos(2 theta + phi),
!! S = exp(-(r/0.3)^2) on the disk r <= 1 around (R0, 0).
module island_heat_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_equilibrium_state, only: equilibrium_field_t, EQ_BR, EQ_BZ, EQ_BPHI
    use fortfem_meridian_fourier_scalar, only: meridian_fourier_source_t
    implicit none
    real(dp), parameter :: r0 = 3, ftor = 3, q0 = 1.5_dp, q2 = 1, eps = 1e-3_dp, sigma = 0.3_dp

    type, extends(equilibrium_field_t) :: island_field_t
    contains
        procedure :: sample => island_sample
    end type

    type, extends(meridian_fourier_source_t) :: gauss_source_t
    contains
        procedure :: source => gauss_source
    end type
contains
    subroutine circle_map(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r0 + u*cos(theta), u*sin(theta)]
    end subroutine

    subroutine island_b(x, b)
        ! Physical (B_R, B_phi, B_Z) at x = (R, Z, phi).
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        real(dp) :: dr, z, phi, d0, psi_r, psi_z
        dr = x(1) - r0; z = x(2); phi = x(3)
        d0 = ftor/(r0*q0)/(1 + q2*(dr*dr + z*z)/q0)
        psi_r = d0*dr + eps*(2*dr*cos(phi) - 2*z*sin(phi))
        psi_z = d0*z - eps*(2*z*cos(phi) + 2*dr*sin(phi))
        b = [psi_z/x(1), ftor/x(1), -psi_r/x(1)]
    end subroutine

    real(dp) function gauss(x) result(s)
        real(dp), intent(in) :: x(2)
        s = exp(-((x(1) - r0)**2 + x(2)**2)/sigma**2)
    end function

    subroutine island_sample(field, points, values, statuses)
        class(island_field_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        real(dp) :: b(3)
        integer :: i
        values = 0; statuses = 1
        if (size(points, 1) /= 3) return
        do i = 1, size(points, 2)
            call island_b(points(:, i), b)
            values(EQ_BR, i) = b(1)
            values(EQ_BPHI, i) = b(2)
            values(EQ_BZ, i) = b(3)
            statuses(i) = 0
        end do
    end subroutine

    subroutine gauss_source(self, t, x, f0, f, status)
        class(gauss_source_t), intent(in) :: self
        integer, intent(in) :: t
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f0(:), f(:, :)
        integer, intent(out) :: status
        integer :: q
        status = 1
        f = 0
        do q = 1, size(f0)
            f0(q) = gauss(x(:, q))
        end do
        if (t >= 1) status = 0
    end subroutine
end module
