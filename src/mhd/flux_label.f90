module milca_flux_label
    ! Flux coordinates of points inside a nested equilibrium: inverse of the chart x(rho, theta, zeta).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_weights
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: flux_label_t, flux_label_build, flux_table, flux_heat_source
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)

    type :: flux_label_t
        class(flux_equilibrium_t), pointer :: eq => null()
        real(dp), allocatable :: x(:, :), u(:, :) ! first guesses
        real(dp) :: size = 0
    contains
        procedure :: find => flux_label_find
    end type flux_label_t
contains
    subroutine flux_label_build(eq, nfp, label)
        class(flux_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: nfp
        type(flux_label_t), intent(out) :: label
        integer, parameter :: nr = 8, nt = 32, nz = 32
        type(flux_point_t) :: p
        integer :: i, j, k, l
        label%eq => eq
        allocate (label%x(3, nr*nt*nz*nfp), label%u(3, nr*nt*nz*nfp))
        !$omp parallel do default(shared) private(i, j, k, l, p) schedule(static)
        do l = 1, nz*nfp
            do k = 1, nt
                do i = 1, nr
                    j = i + nr*(k - 1 + nt*(l - 1))
                    label%u(:, j) = [i/real(nr, dp), twopi*k/nt, twopi*l/(nz*nfp)]
                    call eq%evaluate(label%u(1, j), label%u(2, j), label%u(3, j), p)
                    label%x(:, j) = p%x
                end do
            end do
        end do
        !$omp end parallel do
        label%size = maxval(norm2(label%x, dim=1))
    end subroutine flux_label_build

    subroutine flux_label_find(self, x, u, point, miss)
        !! u = (rho, theta, zeta) of the Cartesian point x and the chart there. Outside the plasma u is
        !! a point of the edge. miss: distance of x from the point u.
        ! Newton's method in (rho cos theta, rho sin theta, zeta), regular on the axis.
        class(flux_label_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: u(3), miss
        type(flux_point_t), intent(out) :: point
        real(dp) :: y(3), last(3), d(3), a(3, 3), c, s, best
        integer :: it, j, start
        best = huge(1.0_dp); start = 1
        do j = 1, size(self%x, 2)
            c = sum((self%x(:, j) - x)**2)
            if (c < best) then
                best = c; start = j
            end if
        end do
        u = self%u(:, start)
        y = [u(1)*cos(u(2)), u(1)*sin(u(2)), u(3)]
        do it = 1, 40
            u = [max(1.0e-6_dp, norm2(y(:2))), atan2(y(2), y(1)), y(3)]
            u(1) = min(u(1), 1.0_dp)
            call self%eq%evaluate(u(1), u(2), u(3), point)
            d = x - point%x
            miss = norm2(d)
            if (miss < 1.0e-12_dp*self%size) return
            c = cos(u(2)); s = sin(u(2))
            a(:, 1) = c*point%xu(:, 1) - s*point%xu(:, 2)/u(1)
            a(:, 2) = s*point%xu(:, 1) + c*point%xu(:, 2)/u(1)
            a(:, 3) = point%xu(:, 3)
            last = y
            y = y + [triple(d, a(:, 2), a(:, 3)), triple(a(:, 1), d, a(:, 3)), triple(a(:, 1), a(:, 2), d)] &
                /triple(a(:, 1), a(:, 2), a(:, 3))
            if (norm2(y(:2)) > 1) then
                y(:2) = y(:2)/norm2(y(:2))
                if (norm2(y - last) < 1.0e-9_dp) return
            end if
        end do
    end subroutine flux_label_find

    real(dp) function flux_table(values, rho)
        !! Cubic interpolation of values at rho = 0, 1/n, ..., 1
        real(dp), intent(in) :: values(0:), rho
        real(dp) :: w(4)
        integer :: n, i, j
        n = ubound(values, 1)
        j = min(max(int(rho*n) - 1, 0), n - 3)
        call lagrange_weights(4, rho*n, [(real(j + i, dp), i=0, 3)], w)
        flux_table = dot_product(w, values(j:j + 3))
    end function flux_table

    subroutine flux_heat_source(eq, nfp, source)
        !! Source S(rho) of -div(grad p) = S averaged over the surfaces, at rho = 0, 1/n, ..., 1. With fast
        !! conduction along B it holds the pressure of eq.
        ! With means over the angles: <J> S = -d/drho (<J |grad rho|^2> dp/drho).
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(out) :: source(0:)
        integer, parameter :: nt = 64, nz = 32
        real(dp), allocatable :: volume(:), flux(:)
        type(flux_point_t) :: p
        real(dp) :: jac
        integer :: n, i, j, k
        n = ubound(source, 1)
        allocate (volume(0:n), flux(0:n), source=0.0_dp)
        !$omp parallel do default(shared) private(i, j, k, p, jac) schedule(static)
        do i = 1, n
            do k = 1, nz
                do j = 1, nt
                    call eq%evaluate(i/real(n, dp), twopi*j/nt, twopi*k/(nz*nfp), p)
                    jac = abs(triple(p%xu(:, 1), p%xu(:, 2), p%xu(:, 3)))
                    volume(i) = volume(i) + jac
                    flux(i) = flux(i) + p%pp*(sum(p%xu(:, 2)**2)*sum(p%xu(:, 3)**2) &
                        - dot_product(p%xu(:, 2), p%xu(:, 3))**2)/jac
                end do
            end do
        end do
        !$omp end parallel do
        do i = 2, n - 2
            source(i) = -n*(8*(flux(i + 1) - flux(i - 1)) - (flux(i + 2) - flux(i - 2)))/(12*volume(i))
        end do
        source(:1) = source(2)
        source(n - 1) = 2*source(n - 2) - source(n - 3); source(n) = 2*source(n - 1) - source(n - 2)
    end subroutine flux_heat_source

    pure real(dp) function triple(a, b, c)
        real(dp), intent(in) :: a(3), b(3), c(3)
        triple = a(1)*(b(2)*c(3) - b(3)*c(2)) + a(2)*(b(3)*c(1) - b(1)*c(3)) + a(3)*(b(1)*c(2) - b(2)*c(1))
    end function triple
end module milca_flux_label
