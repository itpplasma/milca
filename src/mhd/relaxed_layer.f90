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
    public :: relaxed_shell, relaxed_mesh, find_resonances
    !> Largest cell over its distance to the next resonance
    real(dp), parameter :: growth = 0.25_dp

    !> Radius where the harmonic with this number in the table of a space is resonant
    type, public :: resonance_t
        integer :: harmonic = 0
        real(dp) :: rho = 0
    end type resonance_t
contains
    subroutine relaxed_mesh(rho, width, cells, edges)
        !! Radial cells with thin shells of a width around the resonances rho, in ascending order.
        !! Shells that overlap are one, and next to axis and edge a shell takes half of the
        !! distance. The cells grow in proportion to the distance to the next resonance up to
        !! 1/cells.
        real(dp), intent(in) :: rho(:), width
        integer, intent(in) :: cells
        real(dp), allocatable, intent(out) :: edges(:)
        real(dp) :: before, after
        integer :: k
        edges = [0.0_dp]; before = -1
        do k = 1, size(rho)
            after = max(rho(k) - width/2, rho(k)/2)
            if (after > edges(size(edges))) then
                call fill(after, before, rho(k))
            else
                edges = edges(:size(edges) - 1)
            end if
            edges = [edges, min(rho(k) + width/2, (1 + rho(k))/2)]
            before = rho(k)
        end do
        call fill(1.0_dp, before, 2.0_dp)
    contains
        subroutine fill(to, before, after)
            ! Cells from the last edge to `to` between the resonances before and after
            real(dp), intent(in) :: to, before, after
            real(dp), allocatable :: right(:)
            real(dp) :: l, r, dl, dr
            l = edges(size(edges)); r = to
            allocate (right(0))
            do
                dl = min(1.0_dp/cells, growth*(l - before))
                dr = min(1.0_dp/cells, growth*(after - r))
                if (r - l <= 1.5_dp*min(dl, dr)) exit
                if (dl <= dr) then
                    l = l + dl; edges = [edges, l]
                else
                    right = [r, right]; r = r - dr
                end if
            end do
            edges = [edges, r, right]
        end subroutine fill
    end subroutine relaxed_mesh

    subroutine find_resonances(equilibrium, m, n, separation, list, status)
        !! All radii where m iota + n = 0 for one of the harmonics exp(i(m theta + n zeta)), in
        !! ascending order. Those closer than separation get the same radius. status /= 0 where
        !! iota is constant at a resonant value.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        integer, intent(in) :: m(:), n(:)
        real(dp), intent(in) :: separation
        type(resonance_t), allocatable, intent(out) :: list(:)
        integer, intent(out) :: status
        integer, parameter :: samples = 400
        real(dp) :: left, right, root, reach
        integer :: h, k, at
        allocate (list(0)); status = 1
        do h = 1, size(m)
            if (m(h) == 0) cycle
            right = phase(1.0_dp/samples)
            do k = 2, samples
                left = right; right = phase(k/real(samples, dp))
                if (max(abs(left), abs(right)) < 1e-12_dp) return
                if (left*right > 0 .or. .not. abs(right) > 0) cycle
                ! evaluate is not pure, which the root finders of fortnum need
                root = (k - 1)/real(samples, dp); reach = 1.0_dp/samples
                do while (reach > 1e-15_dp)
                    reach = reach/2
                    if (left*phase(root + reach) >= 0) root = root + reach
                end do
                at = count(list%rho < root)
                list = [list(:at), resonance_t(h, root), list(at + 1:)]
            end do
        end do
        do k = 2, size(list)
            if (list(k)%rho - list(k - 1)%rho < separation) list(k)%rho = list(k - 1)%rho
        end do
        status = 0
    contains
        real(dp) function phase(at)
            real(dp), intent(in) :: at
            type(flux_point_t) :: e
            call equilibrium%evaluate(at, 0.0_dp, 0.0_dp, e)
            phase = m(h)*e%iota + n(h)
        end function phase
    end subroutine find_resonances

    subroutine relaxed_shell(equilibrium, mu, faces, list, degree, m, n, aligned, angle, pair, &
            wave, form, status)
        !! Hermitian matrix of 2 W/(area of one angular cell) in the values of the density
        !! D^rho = sqrt(g) xi^rho, aligned: B^2 D^rho, on the inner face, harmonics (m, n), those on
        !! the outer one and the reconnected fluxes, the harmonics of sqrt(g) B1^rho in the angles theta + lambda and
        !! zeta at the resonances of the list, which ascend between the faces. Zero fluxes shield
        !! them, free ones open them.
        !! angle(:, a), wave(a, pair(h1, h2)) = exp(i (h2 - h1).angle): angular grid.
        !! The covariant vector potential A of the perturbed field has degree `degree` in rho
        !! between the resonances and takes the values (xi x B)_tangential on the faces. It
        !! minimises
        !!   int |curl A|^2 - lambda A.curl A dV / mu, lambda = <B.curl B>/<B^2> in the middle,
        !! the change of energy at conserved helicity. A_rho is constant in rho:
        !! a gauge that vanishes on the faces removes the rest.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: mu, faces(2), angle(:, :)
        type(resonance_t), intent(in) :: list(:)
        integer, intent(in) :: degree, m(:), n(:), pair(:, :)
        logical, intent(in) :: aligned
        complex(dp), intent(in) :: wave(:, :)
        complex(dp), intent(out) :: form(:, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: k(:, :), kff(:, :), x(:, :), values(:, :), curl(:, :), &
            field(:, :), metric(:, :, :), ends(:, :), flux(:, :), stiff(:, :), reduced(:, :)
        integer, allocatable :: free(:), fixed(:), place(:)
        real(dp), allocatable :: breaks(:)
        real(dp) :: rho(degree + 2), weight(degree + 2), lambda, orientation, basis(degree + 1), &
            slope(degree + 1), t
        integer :: nh, nb, np, nr, cell, q, h, j, l, u, v, h1, h2, info
        status = 1; form = 0
        nh = size(m); nr = size(list)
        if (degree < 1 .or. .not. faces(1) > 0 .or. .not. faces(2) > faces(1)) return
        if (any(list%rho <= faces(1)) .or. any(list%rho >= faces(2))) return
        allocate (place(nr)); breaks = faces(1:1)
        do j = 1, nr
            if (list(j)%rho < breaks(size(breaks))) return
            if (list(j)%rho > breaks(size(breaks))) breaks = [breaks, list(j)%rho]
            place(j) = (size(breaks) - 1)*degree + 1
        end do
        breaks = [breaks, faces(2)]
        ! Per harmonic np values of A_theta, np of A_zeta, then A_rho
        np = (size(breaks) - 1)*degree + 1; nb = 2*np + 1
        call multiplier(lambda, orientation, info)
        if (info /= 0) return
        allocate (k(nb*nh, nb*nh), source=(0.0_dp, 0.0_dp))
        allocate (metric(3, 3, size(wave, 2)), field(3*nh, 3*nh))
        do cell = 1, size(breaks) - 1
            call gauss_legendre_ab(size(rho), breaks(cell), breaks(cell + 1), rho, weight)
            do q = 1, size(rho)
                call add_surface(info)
                if (info /= 0) return
            end do
        end do
        k = (k + conjg(transpose(k)))/2
        fixed = [(nb*(h - 1) + 1, nb*(h - 1) + np + 1, h=1, nh), &
            (nb*(h - 1) + np, nb*(h - 1) + 2*np, h=1, nh)]
        ! The potential A_rho(rho) of m = n = 0 carries no field.
        free = pack([(l, l=1, nb*nh)], [((.not. any(l == [1, np, np + 1, 2*np]) .and. &
            (l < nb .or. m(h) /= 0 .or. n(h) /= 0), l=1, nb), h=1, nh)])
        allocate (ends(4*nh, 2*nh), source=(0.0_dp, 0.0_dp))
        call face_potential(faces(1), 0, info)
        if (info /= 0) return
        call face_potential(faces(2), 1, info)
        if (info /= 0) return
        allocate (flux(size(free), nr))
        do j = 1, nr
            call flux_harmonic(list(j), place(j), flux(:, j), info)
            if (info /= 0) return
        end do
        kff = k(free, free)
        ! Potentials of free fluxes for the values on the faces, then those of unit currents
        x = reshape([-matmul(k(free, fixed), ends), flux], [size(free), 2*nh + nr])
        ! Indefinite only in a shell so thick that it is itself unstable at conserved helicity
        call zposv('U', size(free), 2*nh + nr, kff, size(free), x, size(free), info)
        if (info /= 0) return
        values = matmul(k(fixed, fixed), ends) + matmul(k(fixed, free), x(:, :2*nh))
        form(:2*nh, :2*nh) = matmul(conjg(transpose(ends)), values)
        if (nr > 0) then
            ! Fluxes other than those free ones cost (psi - reduced D)^H stiff (psi - reduced D)
            reduced = matmul(conjg(transpose(flux)), x(:, :2*nh))
            allocate (stiff(nr, nr), source=(0.0_dp, 0.0_dp))
            do j = 1, nr
                stiff(j, j) = 1
            end do
            curl = matmul(conjg(transpose(flux)), x(:, 2*nh + 1:))
            call zposv('U', nr, nr, curl, nr, stiff, nr, info)
            if (info /= 0) return
            form(2*nh + 1:, 2*nh + 1:) = stiff
            form(2*nh + 1:, :2*nh) = -matmul(stiff, reduced)
            form(:2*nh, 2*nh + 1:) = conjg(transpose(form(2*nh + 1:, :2*nh)))
            form(:2*nh, :2*nh) = form(:2*nh, :2*nh) &
                - matmul(form(:2*nh, 2*nh + 1:), reduced)
        end if
        do q = 1, 2
            call interchange(faces(q), q - 1, info)
            if (info /= 0) return
        end do
        form = (form + conjg(transpose(form)))/2
        if (.not. all(ieee_is_finite([real(form), aimag(form)]))) return
        status = 0
    contains
        subroutine add_surface(status)
            integer, intent(out) :: status
            call metric_harmonics(rho(q), metric, status)
            if (status /= 0) return
            do h2 = 1, nh
                do h1 = 1, nh
                    field(3*h1 - 2:3*h1, 3*h2 - 2:3*h2) = metric(:, :, pair(h1, h2))
                end do
            end do
            t = (rho(q) - breaks(cell))/(breaks(cell + 1) - breaks(cell))
            call bernstein(t, basis, slope)
            slope = slope/(breaks(cell + 1) - breaks(cell))
            if (.not. allocated(values)) allocate (values(3*nh, nb*nh), curl(3*nh, nb*nh))
            values = 0; curl = 0
            do h = 1, nh
                u = 3*(h - 1); v = nb*(h - 1) + (cell - 1)*degree
                do l = 1, degree + 1
                    values(u + 2, v + l) = basis(l)
                    curl(u + 1, v + l) = cmplx(0, -n(h)*basis(l), dp)
                    curl(u + 3, v + l) = slope(l)
                    values(u + 3, v + np + l) = basis(l)
                    curl(u + 1, v + np + l) = cmplx(0, m(h)*basis(l), dp)
                    curl(u + 2, v + np + l) = -slope(l)
                end do
                values(u + 1, nb*h) = 1
                curl(u + 2, nb*h) = cmplx(0, n(h), dp)
                curl(u + 3, nb*h) = cmplx(0, -m(h), dp)
            end do
            k = k + weight(q)/mu*(matmul(conjg(transpose(curl)), matmul(field, curl)) &
                - lambda*orientation*size(angle, 2)*matmul(conjg(transpose(values)), curl))
        end subroutine add_surface

        subroutine flux_harmonic(resonance, node, column, status)
            ! column^H A = psi, the average of (d_theta A_zeta - d_zeta A_theta)
            ! exp(-i (m (theta + lambda) + n zeta)) at the resonance
            type(resonance_t), intent(in) :: resonance
            integer, intent(in) :: node
            complex(dp), intent(out) :: column(:)
            integer, intent(out) :: status
            type(flux_point_t) :: e
            real(dp) :: jac, b(3), g(3, 3)
            complex(dp) :: turn(size(angle, 2)), all_values(nb*nh), share
            integer :: a, i
            do a = 1, size(angle, 2)
                call jets(resonance%rho, a, e, jac, b, g, status)
                if (status /= 0) return
                turn(a) = exp(cmplx(0, -m(resonance%harmonic)*e%lam0(1), dp))/size(angle, 2)
            end do
            all_values = 0
            do i = 1, nh
                share = conjg(sum(wave(:, pair(resonance%harmonic, i))*turn))
                all_values(nb*(i - 1) + node) = cmplx(0, n(i), dp)*share
                all_values(nb*(i - 1) + np + node) = cmplx(0, -m(i), dp)*share
            end do
            column = all_values(free)
        end subroutine flux_harmonic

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
                if (aligned) up(a, :) = up(a, :)/dot_product(b, b)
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
                if (aligned) drive(a) = drive(a)/dot_product(b, b)**2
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
