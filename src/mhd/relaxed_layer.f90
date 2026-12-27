module milca_relaxed_layer
    !! Energy of a thin relaxed shell between two nested surfaces as a function of the radial
    !! displacements of its two faces (docs/resonance-range.md, shells).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre_ab
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_leaves, only: flux_jets_array
    implicit none
    private
    public :: relaxed_shell
contains
    subroutine relaxed_shell(equilibrium, mu, faces, degree, m, n, angle, pair, wave, form, status)
        !! Hermitian matrix of 2 W/(area of one angular cell) in the values of the density
        !! D^rho = sqrt(g) xi^rho on the inner face, harmonics (m, n), then on the outer one.
        !! angle(:, a), wave(a, pair(h1, h2)) = exp(i (h2 - h1).angle): angular grid.
        !! The covariant vector potential A of the perturbed field has degree `degree` in rho and
        !! takes the values (xi x B)_tangential on the faces. It minimises
        !!   int |curl A|^2 - lambda A.curl A dV / mu, lambda = <B.curl B>/<B^2> in the middle,
        !! the change of energy at conserved helicity. A_rho is constant in rho: a gauge that
        !! vanishes on the faces removes the rest.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: mu, faces(2), angle(:, :)
        integer, intent(in) :: degree, m(:), n(:), pair(:, :)
        complex(dp), intent(in) :: wave(:, :)
        complex(dp), intent(out) :: form(:, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: k(:, :), kff(:, :), kfe(:, :), x(:, :), values(:, :), &
            curl(:, :), field(:, :), metric(:, :, :), ends(:, :)
        integer, allocatable :: free(:), fixed(:)
        real(dp) :: rho(degree + 2), weight(degree + 2), lambda, orientation, basis(degree + 1), &
            slope(degree + 1), t
        integer :: nh, nb, q, h, l, u, v, h1, h2, info
        status = 1; form = 0
        nh = size(m); nb = 2*(degree + 1) + 1
        if (degree < 1 .or. .not. faces(1) > 0 .or. .not. faces(2) > faces(1)) return
        call multiplier(lambda, orientation, info)
        if (info /= 0) return
        allocate (k(nb*nh, nb*nh), source=(0.0_dp, 0.0_dp))
        allocate (values(3*nh, nb*nh), curl(3*nh, nb*nh), metric(3, 3, size(wave, 2)), &
            field(3*nh, 3*nh))
        call gauss_legendre_ab(size(rho), faces(1), faces(2), rho, weight)
        do q = 1, size(rho)
            call metric_harmonics(rho(q), metric, info)
            if (info /= 0) return
            do h2 = 1, nh
                do h1 = 1, nh
                    field(3*h1 - 2:3*h1, 3*h2 - 2:3*h2) = metric(:, :, pair(h1, h2))
                end do
            end do
            t = (rho(q) - faces(1))/(faces(2) - faces(1))
            call bernstein(t, basis, slope)
            slope = slope/(faces(2) - faces(1))
            values = 0; curl = 0
            do h = 1, nh
                u = 3*(h - 1); v = nb*(h - 1)
                ! A_theta, A_zeta, then A_rho
                do l = 1, degree + 1
                    values(u + 2, v + l) = basis(l)
                    curl(u + 1, v + l) = cmplx(0, -n(h)*basis(l), dp)
                    curl(u + 3, v + l) = slope(l)
                    values(u + 3, v + degree + 1 + l) = basis(l)
                    curl(u + 1, v + degree + 1 + l) = cmplx(0, m(h)*basis(l), dp)
                    curl(u + 2, v + degree + 1 + l) = -slope(l)
                end do
                values(u + 1, v + nb) = 1
                curl(u + 2, v + nb) = cmplx(0, n(h), dp)
                curl(u + 3, v + nb) = cmplx(0, -m(h), dp)
            end do
            k = k + weight(q)/mu*(matmul(conjg(transpose(curl)), matmul(field, curl)) &
                - lambda*orientation*size(angle, 2)*matmul(conjg(transpose(values)), curl))
        end do
        k = (k + conjg(transpose(k)))/2
        ! The potential A_rho(rho) of m = n = 0 carries no field.
        fixed = [(nb*(h - 1) + 1, nb*(h - 1) + degree + 2, h=1, nh), &
            (nb*(h - 1) + degree + 1, nb*(h - 1) + 2*degree + 2, h=1, nh)]
        free = pack([(l, l=1, nb*nh)], [((is_free(l, h), l=1, nb), h=1, nh)])
        allocate (ends(4*nh, 2*nh), source=(0.0_dp, 0.0_dp))
        call face_potential(faces(1), 0, info)
        if (info /= 0) return
        call face_potential(faces(2), 1, info)
        if (info /= 0) return
        kff = k(free, free)
        kfe = matmul(k(free, fixed), ends)
        x = -kfe
        ! Indefinite only in a shell so thick that it is itself unstable at conserved helicity
        call zposv('U', size(free), 2*nh, kff, size(free), x, size(free), info)
        if (info /= 0) return
        values = matmul(k(fixed, fixed), ends) + matmul(k(fixed, free), x)
        form = matmul(conjg(transpose(ends)), values)
        do q = 1, 2
            call interchange(faces(q), q - 1, info)
            if (info /= 0) return
        end do
        form = (form + conjg(transpose(form)))/2
        if (.not. all(ieee_is_finite(real(form))) .or. .not. all(ieee_is_finite(aimag(form)))) return
        status = 0
    contains
        pure logical function is_free(l, h)
            integer, intent(in) :: l, h
            is_free = l /= 1 .and. l /= degree + 1 .and. l /= degree + 2 .and. l /= 2*degree + 2
            if (l == nb) is_free = m(h) /= 0 .or. n(h) /= 0
        end function is_free

        subroutine jets(rho, a, e, jac, b, g, status)
            real(dp), intent(in) :: rho
            integer, intent(in) :: a
            type(flux_point_t), intent(out) :: e
            real(dp), intent(out) :: jac, b(3), g(3, 3)
            integer, intent(out) :: status
            real(dp) :: q(3), t(12, 12)
            call equilibrium%evaluate(rho, angle(1, a), angle(2, a), e)
            call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%lam, &
                jac, b, g, q, t)
            status = merge(0, 1, abs(jac) > tiny(jac) .and. ieee_is_finite(jac))
            ! The anisotropic pressure of a further species has no relaxed state here
            if (any(abs(e%hot) > 0)) status = 1
        end subroutine jets

        subroutine multiplier(lambda, orientation, status)
            real(dp), intent(out) :: lambda, orientation
            integer, intent(out) :: status
            type(flux_point_t) :: e
            real(dp) :: jac, b(3), g(3, 3), above, below
            integer :: a
            above = 0; below = 0
            do a = 1, size(angle, 2)
                call jets((faces(1) + faces(2))/2, a, e, jac, b, g, status)
                if (status /= 0) return
                above = above + abs(jac)*(b(1)*(g(3, 2) - g(2, 3)) + b(2)*(g(1, 3) - g(3, 1)) &
                    + b(3)*(g(2, 1) - g(1, 2)))
                below = below + abs(jac)*dot_product(b, b)
            end do
            lambda = above/below; orientation = sign(1.0_dp, jac)
        end subroutine multiplier

        subroutine metric_harmonics(rho, metric, status)
            ! g_uv/|sqrt(g)|, the energy density of the densities sqrt(g) B1^u times |sqrt(g)|
            real(dp), intent(in) :: rho
            complex(dp), intent(out) :: metric(:, :, :)
            integer, intent(out) :: status
            type(flux_point_t) :: e
            real(dp) :: jac, b(3), g(3, 3), local(9, size(angle, 2))
            integer :: a
            do a = 1, size(angle, 2)
                call jets(rho, a, e, jac, b, g, status)
                if (status /= 0) return
                local(:, a) = reshape(matmul(transpose(e%xu), e%xu), [9])/abs(jac)
            end do
            metric = reshape(matmul(local, wave), shape(metric))
        end subroutine metric_harmonics

        subroutine face_potential(rho, face, status)
            ! (xi x B)_theta = -sqrt(g) xi^rho B^zeta, (xi x B)_zeta = sqrt(g) xi^rho B^theta
            real(dp), intent(in) :: rho
            integer, intent(in) :: face
            integer, intent(out) :: status
            type(flux_point_t) :: e
            real(dp) :: jac, b(3), g(3, 3), up(size(angle, 2), 2)
            complex(dp) :: share(2)
            integer :: a, i, j
            do a = 1, size(angle, 2)
                call jets(rho, a, e, jac, b, g, status)
                if (status /= 0) return
                up(a, :) = e%psi1*[-(1 + e%lam(1)), e%iota - e%lam(2)]/jac/size(angle, 2)
            end do
            do j = 1, nh
                do i = 1, nh
                    share = matmul(wave(:, pair(i, j)), up)
                    ends(2*nh*face + 2*i - 1, face*nh + j) = share(1)
                    ends(2*nh*face + 2*i, face*nh + j) = share(2)
                end do
            end do
        end subroutine face_potential

        subroutine interchange(rho, face, status)
            ! -2 (xi.grad p)(xi.kappa), kappa the curvature: the pressure that the relaxed shell
            ! flattens acts on its two faces, half of it on each.
            real(dp), intent(in) :: rho
            integer, intent(in) :: face
            integer, intent(out) :: status
            type(flux_point_t) :: e
            real(dp) :: jac, b(3), g(3, 3), normal(3), drive(size(angle, 2))
            integer :: a, i, j
            do a = 1, size(angle, 2)
                call jets(rho, a, e, jac, b, g, status)
                if (status /= 0) return
                normal = [e%xu(2, 2)*e%xu(3, 3) - e%xu(3, 2)*e%xu(2, 3), &
                    e%xu(3, 2)*e%xu(1, 3) - e%xu(1, 2)*e%xu(3, 3), &
                    e%xu(1, 2)*e%xu(2, 3) - e%xu(2, 2)*e%xu(1, 3)]/jac
                drive(a) = -(faces(2) - faces(1))*e%pp*dot_product(normal, matmul(g, b)) &
                    /(dot_product(b, b)*dot_product(normal, normal)*abs(jac))
            end do
            do j = 1, nh
                do i = 1, nh
                    form(face*nh + i, face*nh + j) = form(face*nh + i, face*nh + j) &
                        + dot_product(drive, wave(:, pair(i, j)))
                end do
            end do
        end subroutine interchange
    end subroutine relaxed_shell

    pure subroutine bernstein(t, basis, slope)
        !! Bernstein polynomials of degree size(basis) - 1 on (0, 1) and their derivatives
        real(dp), intent(in) :: t
        real(dp), intent(out) :: basis(0:), slope(0:)
        real(dp) :: lower(-1:size(basis) - 1)
        integer :: p, d, j
        p = size(basis) - 1
        lower = 0; lower(0) = 1
        do d = 1, p
            if (d == p) slope = [(p*(lower(j - 1) - lower(j)), j=0, p)]
            do j = d, 0, -1
                lower(j) = (1 - t)*lower(j) + t*lower(j - 1)
            end do
        end do
        basis = lower(0:p)
    end subroutine bernstein
end module milca_relaxed_layer
