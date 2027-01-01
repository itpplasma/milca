module milca_ec_warm_slab
    ! Full-wave solution for a layered plasma with the first thermal term of the dielectric tensor
    ! (docs/cyclotron-wave-conversion.md). It turns the upper hybrid resonance into the
    ! electron Bernstein wave. Spectral elements on the real axis for E, no Riccati equation and
    ! no complex path, so that the result is independent of milca_ec_slab.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_lu, only: fortnum_zgbtrf, fortnum_zgbtrs
    use fortnum_quadrature, only: gauss_lobatto_legendre
    use milca_ec_slab, only: ec_slab_t, ec_slab_point, ec_cold_tensor, ec_vacuum_modes, &
        EC_SLAB_OK, EC_SLAB_INPUT
    implicit none
    private
    public :: ec_warm_scatter, ec_warm_coefficient, ec_warm_t

    integer, parameter :: degree = 8
    complex(dp), parameter :: i1 = (0.0_dp, 1.0_dp)

    type :: ec_warm_t
        complex(dp) :: s(2, 2) = 0 !! as in milca_ec_slab
        real(dp) :: bernstein(2) = 0 !! power taken from the Bernstein wave for each incident wave
        real(dp) :: collisions(2) = 0 !! power lost to collisions
        integer :: nodes = 0
        real(dp), allocatable :: x(:)
        complex(dp), allocatable :: e(:, :, :) !! (3, node, incident wave), power 1 incident
    end type ec_warm_t
contains
    pure real(dp) function ec_warm_coefficient(x, y, mu) result(a)
        !! eps_xx = 1 - X/(1 - Y^2) + a N_x^2 for B across x, the first order in the Larmor radius
        !! of a Maxwellian, mu = m c^2/T_e. Holds for N_x^2 << mu Y^2 and away from Y = 1/2.
        real(dp), intent(in) :: x, y, mu
        a = -3*x/(mu*(1 - y**2)*(1 - 4*y**2))
    end function ec_warm_coefficient

    subroutine ec_warm_scatter(slab, ny, nz, mu, points, absorber, result, status)
        !! Scattering of the layer in front of a conductor at its dense end, where the waves must be
        !! evanescent. points is the number of nodes per radian of the shortest wave, absorber the
        !! largest relative imaginary part of the thermal term, which takes the Bernstein wave away
        !! from the resonance.
        type(ec_slab_t), intent(in) :: slab
        real(dp), intent(in) :: ny, nz, mu, points, absorber
        type(ec_warm_t), intent(out) :: result
        integer, intent(out) :: status
        real(dp) :: xi(0:degree), w(0:degree), d(0:degree, 0:degree), e(3, 4), m(4, 4), h, x, q
        real(dp) :: resonance, slope, scale
        real(dp), allocatable :: edge(:)
        complex(dp), allocatable :: ab(:, :), rhs(:, :)
        complex(dp) :: eps(3, 3), a, block(3, 3, 3), admittance(2, 2), into(2, 2), b(2, 2)
        integer, allocatable :: pivot(:)
        integer :: elements, n, i, j, k, l, c, r, el, bw, info, row, col, where(0:degree)
        status = EC_SLAB_INPUT
        if (ny**2 + nz**2 >= 1) return
        call gauss_lobatto_legendre(degree + 1, xi, w)
        call differentiation(xi, d)
        call find_resonance()
        call mesh(edge)
        elements = size(edge) - 1
        n = 3*(elements*degree + 1); bw = 3*degree + 2
        allocate (pivot(n), result%x(elements*degree + 1))
        allocate (ab(3*bw + 1, n), rhs(n, 2), source=(0.0_dp, 0.0_dp))
        do el = 1, elements
            h = (edge(el + 1) - edge(el))/2
            where = [((el - 1)*degree + k + 1, k=0, degree)]
            do k = 0, degree
                x = edge(el) + h*(1 + xi(k)); result%x(where(k)) = x
                call medium(x, eps, a)
                q = w(k)*h
                ! Galerkin form of curl curl E - eps E + d/dx (a dE_x/dx) = 0 at quadrature point
                ! k: block(:, :, 1) couples values, 2 the derivative of the test function with the
                ! value of E and 3 both derivatives
                block = 0
                block(:, :, 1) = -eps
                block(1, 1, 1) = block(1, 1, 1) + ny**2 + nz**2
                block(2, 2, 1) = block(2, 2, 1) + nz**2
                block(3, 3, 1) = block(3, 3, 1) + ny**2
                block(2, 3, 1) = block(2, 3, 1) - ny*nz; block(3, 2, 1) = block(3, 2, 1) - ny*nz
                block(2, 1, 2) = -i1*ny; block(3, 1, 2) = -i1*nz
                block(2, 2, 3) = 1; block(3, 3, 3) = 1; block(1, 1, 3) = -a
                do c = 1, 3
                    do r = 1, 3
                        call add(where(k), r, where(k), c, q*block(r, c, 1))
                        do i = 0, degree
                            ! d(i, k): derivative of basis function i at point k
                            call add(where(i), r, where(k), c, q*block(r, c, 2)*d(i, k)/h)
                            call add(where(k), r, where(i), c, q*conjg(block(c, r, 2))*d(i, k)/h)
                            if (abs(block(r, c, 3)) > 0) then
                                do j = 0, degree
                                    call add(where(i), r, where(j), c, &
                                        q*block(r, c, 3)*d(i, k)*d(j, k)/h**2)
                                end do
                            end if
                        end do
                    end do
                end do
            end do
        end do
        ! In front of the layer the fields are incident and reflected plane waves:
        ! F* x (curl E) at x = 0 with curl E = i H and H_t = P21 a + P22 b, E_t = P11 a + P12 b
        call ec_vacuum_modes(ny, nz, e, m)
        b = invert(cmplx(m(1:2, 3:4), 0, dp))
        admittance = matmul(m(3:4, 3:4), b)
        into = m(3:4, 1:2) - matmul(admittance, cmplx(m(1:2, 1:2), 0, dp))
        ! + F_y* i H_z - F_z* i H_y
        do c = 1, 2
            call add(1, 2, 1, 1 + c, i1*admittance(2, c)); call add(1, 3, 1, 1 + c, &
                -i1*admittance(1, c))
            rhs(2, c) = -i1*into(2, c); rhs(3, c) = i1*into(1, c)
        end do
        ! Conductor at the end
        do r = 2, 3
            row = n - 3 + r
            do col = max(1, row - bw), n
                ab(2*bw + 1 + row - col, col) = merge(1.0_dp, 0.0_dp, row == col)
            end do
        end do
        call fortnum_zgbtrf(n, n, bw, bw, ab, 3*bw + 1, pivot, info)
        if (info /= 0) return
        call fortnum_zgbtrs('N', n, bw, bw, 2, ab, 3*bw + 1, pivot, rhs, n, info)
        if (info /= 0) return
        result%s = matmul(b, rhs(2:3, :) - m(1:2, 1:2))
        result%nodes = elements*degree + 1
        allocate (result%e(3, result%nodes, 2))
        result%e = reshape(rhs, [3, result%nodes, 2])
        call losses()
        status = EC_SLAB_OK
    contains
        subroutine add(i, r, j, c, value)
            integer, intent(in) :: i, r, j, c
            complex(dp), intent(in) :: value
            integer :: row, col
            row = 3*(i - 1) + r; col = 3*(j - 1) + c
            ab(2*bw + 1 + row - col, col) = ab(2*bw + 1 + row - col, col) + value
        end subroutine add

        subroutine medium(x, eps, a)
            real(dp), intent(in) :: x
            complex(dp), intent(out) :: eps(3, 3), a
            complex(dp) :: density, y(3)
            real(dp) :: side
            l = max(1, count(slab%profile%x(:size(slab%profile%x) - 1) <= x))
            call ec_slab_point(slab, l, cmplx(x, 0, dp), density, y)
            eps = ec_cold_tensor(density, y, slab%damping)
            a = ec_warm_coefficient(real(density), norm2(real(y)), mu)
            ! The Bernstein wave runs where eps_xx and a have opposite signs. The absorber starts
            ! ten lengths of the Airy layer away from the resonance.
            side = (x - resonance)*sign(1.0_dp, real(a))*sign(1.0_dp, -slope)
            a = a + i1*abs(a)*absorber*min(1.0_dp, max(0.0_dp, side/(10*scale) - 1)/3)**2
        end subroutine medium

        subroutine find_resonance()
            ! Position and slope of eps_xx = 0 and the length (a/slope)^(1/3) of the Airy layer
            complex(dp) :: eps_(3, 3), a_
            real(dp) :: low, high, f0
            integer :: it
            resonance = -huge(1.0_dp); slope = -1; scale = 1
            call medium(0.0_dp, eps_, a_)
            f0 = real(eps_(1, 1)); low = 0; high = -1
            do it = 1, 2000
                call medium(slab%depth*it/2000, eps_, a_)
                if (real(eps_(1, 1))*f0 < 0) then
                    high = slab%depth*it/2000; exit
                end if
                low = slab%depth*it/2000
            end do
            if (high < 0) return
            do it = 1, 60
                call medium((low + high)/2, eps_, a_)
                if (real(eps_(1, 1))*f0 > 0) then
                    low = (low + high)/2
                else
                    high = (low + high)/2
                end if
            end do
            resonance = (low + high)/2
            call medium(resonance + 1.0e-5_dp, eps_, a_); slope = real(eps_(1, 1))
            call medium(resonance - 1.0e-5_dp, eps_, a_)
            slope = (slope - real(eps_(1, 1)))/2.0e-5_dp
            scale = (abs(real(a_)/slope))**(1/3.0_dp)
        end subroutine find_resonance

        subroutine mesh(edge)
            ! Elements with `points` nodes per radian of the local Bernstein or light wave
            real(dp), allocatable, intent(out) :: edge(:)
            complex(dp) :: eps_(3, 3), a_
            real(dp) :: at, wave, size_
            edge = [0.0_dp]; at = 0
            do
                call medium(at, eps_, a_)
                wave = 2
                if (abs(a_) > 0) wave = max(wave, sqrt(max(abs(eps_(1, 1)), &
                    abs(a_)/scale**2)/abs(a_)))
                size_ = degree/(points*min(wave, 30*sqrt(mu)))
                if (at + 1.5_dp*size_ >= slab%depth) exit
                at = at + size_
                edge = [edge, at]
            end do
            edge = [edge, slab%depth]
        end subroutine mesh

        subroutine losses()
            ! int Im(a) |dE_x/dx|^2 and int E* Im(eps) E, over the incident flux 1/2
            complex(dp) :: ex, field(3)
            integer :: wave
            do el = 1, elements
                h = (edge(el + 1) - edge(el))/2
                where = [((el - 1)*degree + k + 1, k=0, degree)]
                do k = 0, degree
                    call medium(edge(el) + h*(1 + xi(k)), eps, a)
                    do wave = 1, 2
                        ex = sum(d(:, k)*result%e(1, where, wave))/h
                        field = result%e(:, where(k), wave)
                        result%bernstein(wave) = result%bernstein(wave) &
                            + w(k)*h*aimag(a)*abs(ex)**2
                        result%collisions(wave) = result%collisions(wave) &
                            + w(k)*h*aimag(dot_product(field, matmul(eps, field)))
                    end do
                end do
            end do
        end subroutine losses
    end subroutine ec_warm_scatter

    pure subroutine differentiation(x, d)
        ! d(i, k): derivative of the Lagrange polynomial i at node k
        real(dp), intent(in) :: x(0:)
        real(dp), intent(out) :: d(0:, 0:)
        real(dp) :: c(0:ubound(x, 1))
        integer :: i, k
        do i = 0, ubound(x, 1)
            c(i) = product(x(i) - x, mask=[(k /= i, k=0, ubound(x, 1))])
        end do
        do k = 0, ubound(x, 1)
            d(k, k) = 0
            do i = 0, ubound(x, 1)
                if (i == k) cycle
                d(i, k) = c(k)/(c(i)*(x(k) - x(i)))
                d(k, k) = d(k, k) + 1/(x(k) - x(i))
            end do
        end do
    end subroutine differentiation

    pure function invert(a) result(b)
        complex(dp), intent(in) :: a(2, 2)
        complex(dp) :: b(2, 2)
        b = reshape([a(2, 2), -a(2, 1), -a(1, 2), a(1, 1)], [2, 2]) &
            /(a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1))
    end function invert
end module milca_ec_warm_slab
