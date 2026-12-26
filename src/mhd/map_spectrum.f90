module milca_map_spectrum
    ! Ideal spectrum of the field-period-preserving, stellarator-symmetric modes from the
    ! Hessian of the spline-Fourier map energy, independent of the flux-coordinate
    ! energy of milca_ideal_flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_hessian, sf_map_dof, &
        radial_values, point_fields, sf_map_border_width, lambda_column, add_lambda, SF_R, SF_Z
    use milca_spline_fourier_leaves, only: sf_point_field
    use fortnum_eigen, only: lanczos, eigen_options_t, eigen_stats_t, EIGEN_NEAREST, &
        EIGEN_OK, eigen_real_operator_dp_t, eigen_real_solve_dp_t
    implicit none
    private
    public :: map_lowest
    real(dp), parameter :: pi = acos(-1.0_dp)
    interface
        subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: info
        end subroutine dpbtrf
        subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, kd, nrhs, ldab, ldb
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dpbtrs
        subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
        end subroutine dpotrf
        subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dpotrs
    end interface
    ! Symmetric matrix in the storage of sf_map_hessian: lower band over the R, Z
    ! coefficients, border and corner of the harmonic lambda.
    type :: bordered_t
        real(dp), allocatable :: band(:, :), border(:, :), corner(:, :)
    end type bordered_t
    ! Objects instead of internal procedures, which would need heap trampolines.
    type, extends(eigen_real_operator_dp_t) :: bordered_operator_t
        type(bordered_t) :: a
    contains
        procedure :: apply => apply_bordered
    end type bordered_operator_t
    ! Factor of K - shift M: Cholesky factors of the band and of the Schur complement,
    ! border = band^{-1} coupling.
    type, extends(eigen_real_solve_dp_t) :: bordered_factor_t
        type(bordered_t) :: a
        real(dp), allocatable :: coupling(:, :)
    contains
        procedure :: solve => solve_bordered
    end type bordered_factor_t
contains
    subroutine map_lowest(map, unit, lowest, status, mode)
        !! Lowest eigenvalues omega^2 mu0 rho_m [T^2/m^2] of a solved map with fixed
        !! boundary and harmonic lambda, uniform mass density rho_m and adiabatic index
        !! 0: K x = omega^2 M x with the energy Hessian K at frozen fluxes and
        !!     x^T M x = int |xi - b (b . xi)|^2 dV,
        !!     xi = dx - x_theta dlambda/(1 + lambda_theta),
        !! the displacement of the field line label theta + lambda at fixed phi. Motion
        !! along B changes no energy at adiabatic index 0 and drops from the minimum.
        !! unit > 0 is the size of the expected eigenvalues.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: unit
        real(dp), intent(out) :: lowest(:)
        integer, intent(out) :: status
        !! mode: coefficients of the lowest one, shaped as map%y.
        real(dp), intent(out), optional :: mode(:, :, :)
        type(bordered_operator_t) :: k, m
        type(bordered_factor_t) :: factor
        type(eigen_options_t) :: options
        type(eigen_stats_t) :: stats
        real(dp), allocatable :: start(:), vectors(:, :), residuals(:)
        real(dp) :: shift
        integer :: n, nm, nl, kd, i, h, f, slot, info
        status = 1
        if (.not. map%harmonic .or. allocated(map%current_target)) return
        nm = map%nmode; nl = sf_map_border_width(map)
        n = map%nbasis*map%nband*nm
        kd = (map%degree + 1)*map%nband*nm - 1
        allocate (k%a%band(kd + 1, n), k%a%border(n, nl), k%a%corner(nl, nl))
        call sf_map_hessian(map, k%a%band, .false., k%a%border, k%a%corner)
        call mass(map, kd, m%a)
        ! K - shift M has a Cholesky factor for a shift below every eigenvalue only.
        shift = -unit/16
        do i = 1, 40
            call factorise(k%a, m%a, shift, factor, info)
            if (info == 0) exit
            shift = 2*shift
        end do
        if (info /= 0) return
        start = [(1 + 0.1_dp*sin(1.7_dp*i), i = 1, n + nl)]
        do f = SF_R, SF_Z
            do h = 1, nm
                do slot = 1, map%nbasis
                    if (map%fixed(slot, h, f)) start(sf_map_dof(map, slot, h, f)) = 0
                end do
            end do
        end do
        start(n + 1:n + nl:nm) = 0
        allocate (vectors(n + nl, size(lowest)), residuals(size(lowest)))
        options%max_basis = max(48, 4*size(lowest)); options%retain = options%max_basis/2
        options%which = EIGEN_NEAREST
        call lanczos(k, start, lowest, vectors, residuals, 1e-9_dp, options, &
            info, stats, mass=m, solve_shift=factor, sigma=shift)
        if (info == EIGEN_OK) status = 0
        if (present(mode)) then
            mode = 0
            do f = SF_R, SF_Z
                do slot = 1, map%nbasis
                    mode(slot, :, f) = vectors([(sf_map_dof(map, slot, h, f), h = 1, nm)], 1)
                end do
            end do
            call add_lambda(map, mode, vectors(n + 1:, 1))
        end if
    end subroutine map_lowest

    subroutine factorise(k, m, shift, factor, info)
        type(bordered_t), intent(in) :: k, m
        real(dp), intent(in) :: shift
        type(bordered_factor_t), intent(inout) :: factor
        integer, intent(out) :: info
        integer :: n, nm, kd
        kd = size(k%band, 1) - 1; n = size(k%band, 2); nm = size(k%corner, 1)
        factor%coupling = k%border - shift*m%border
        associate (a => factor%a)
            a%band = k%band - shift*m%band
            a%border = factor%coupling
            a%corner = k%corner - shift*m%corner
            call dpbtrf('L', n, kd, a%band, kd + 1, info)
            if (info /= 0) return
            call dpbtrs('L', n, kd, nm, a%band, kd + 1, a%border, n, info)
            a%corner = a%corner - matmul(transpose(factor%coupling), a%border)
            call dpotrf('L', nm, a%corner, nm, info)
        end associate
    end subroutine factorise

    subroutine solve_bordered(self, x, y, info)
        class(bordered_factor_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        integer, intent(out) :: info
        integer :: n, nm, kd
        kd = size(self%a%band, 1) - 1; n = size(self%a%band, 2); nm = size(self%a%corner, 1)
        y = x
        call dpbtrs('L', n, kd, 1, self%a%band, kd + 1, y, n, info)
        y(n + 1:) = y(n + 1:) - matmul(y(:n), self%coupling)
        call dpotrs('L', nm, 1, self%a%corner, nm, y(n + 1:), nm, info)
        y(:n) = y(:n) - matmul(self%a%border, y(n + 1:))
    end subroutine solve_bordered

    subroutine apply_bordered(self, x, y)
        class(bordered_operator_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        call multiply(self%a, x, y)
    end subroutine apply_bordered

    subroutine multiply(a, x, y)
        type(bordered_t), intent(in) :: a
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        integer :: n, j, last
        n = size(a%band, 2)
        y(:n) = matmul(a%border, x(n + 1:))
        y(n + 1:) = matmul(x(:n), a%border) + matmul(a%corner, x(n + 1:))
        do j = 1, n
            last = min(size(a%band, 1), n - j + 1)
            y(j:j + last - 1) = y(j:j + last - 1) + a%band(:last, j)*x(j)
            y(j) = y(j) + dot_product(a%band(2:last, j), x(j + 1:j + last - 1))
        end do
    end subroutine multiply

    subroutine mass(map, kd, m)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: kd
        type(bordered_t), intent(out) :: m
        real(dp), allocatable :: a(:, :, :), v(:, :, :), c(:, :), s(:, :), p(:, :), g(:, :, :)
        real(dp) :: b(3), jac, weight, phase, u(2), va, vb
        integer :: r, i, j, q, h, kk, aa, bb, e, nm, n, row, col, f, slot, nl, l0
        nm = map%nmode; nl = sf_map_border_width(map)
        n = map%nbasis*map%nband*nm
        allocate (m%band(kd + 1, n), m%border(n, nl), m%corner(nl, nl))
        m%band = 0; m%border = 0; m%corner = 0
        q = map%ntheta*map%nphi
        allocate (c(q, nm), s(q, nm), p(q, 6), g(nm, nm, 6))
        allocate (a(nm, 0:1, 3), v(map%ntheta, map%nphi, 10))
        do h = 1, nm
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    phase = map%m(h)*map%theta(i) - map%n(h)*map%nfp*map%phi(j)
                    c(i + (j - 1)*map%ntheta, h) = cos(phase)
                    s(i + (j - 1)*map%ntheta, h) = sin(phase)
                end do
            end do
        end do
        do r = 1, map%nrad
            call radial_values(map, r, map%y, a)
            call point_fields(map, a, v)
            weight = map%wrad(r)*4*pi**2/size(p, 1)
            ! p(:, 1:3): RR, RZ, ZZ of J (1 - b b), 4:5 times xi per dlambda, 6 twice.
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    q = i + (j - 1)*map%ntheta
                    associate (x => v(i, j, :))
                        call sf_point_field(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), &
                            x(9), x(10), map%phip(r), map%chip(r), 0.0_dp, map%mu0, &
                            b(1), b(2), b(3))
                        b = b/norm2(b)
                        jac = weight*x(1)*(x(2)*x(7) - x(3)*x(6))
                        u = -[x(3), x(7)]/(1 + x(9))
                    end associate
                    p(q, 1) = jac*(1 - b(1)**2)
                    p(q, 2) = -jac*b(1)*b(3)
                    p(q, 3) = jac*(1 - b(3)**2)
                    p(q, 4) = p(q, 1)*u(1) + p(q, 2)*u(2)
                    p(q, 5) = p(q, 2)*u(1) + p(q, 3)*u(2)
                    p(q, 6) = p(q, 4)*u(1) + p(q, 5)*u(2)
                end do
            end do
            !$omp parallel sections
            !$omp section
            g(:, :, 1) = matmul(transpose(c), scaled(p(:, 1), c))
            !$omp section
            g(:, :, 2) = matmul(transpose(c), scaled(p(:, 2), s))
            !$omp section
            g(:, :, 3) = matmul(transpose(s), scaled(p(:, 3), s))
            !$omp section
            g(:, :, 4) = matmul(transpose(c), scaled(p(:, 4), s))
            !$omp section
            g(:, :, 5) = matmul(transpose(s), scaled(p(:, 5), s))
            !$omp section
            g(:, :, 6) = matmul(transpose(s), scaled(p(:, 6), s))
            !$omp end parallel sections
            e = map%elem(r); l0 = lambda_column(map, r)
            !$omp parallel do default(shared) private(kk, bb, col, vb, aa, h, row, va)
            do kk = 1, nm
                do bb = 0, map%degree
                    col = sf_map_dof(map, e + bb, kk, SF_R)
                    vb = map%psi(bb, 0, map%m(kk), r)
                    do aa = bb, map%degree
                        do h = 1, nm
                            row = sf_map_dof(map, e + aa, h, SF_R)
                            va = vb*map%psi(aa, 0, map%m(h), r)
                            call add(m%band, row, col, va*g(h, kk, 1))
                            call add(m%band, row, col + nm, va*g(h, kk, 2))
                            call add(m%band, row + nm, col, va*g(kk, h, 2))
                            call add(m%band, row + nm, col + nm, va*g(h, kk, 3))
                        end do
                    end do
                end do
                do h = 1, nm
                    va = map%rpow(map%m(kk), r)
                    do aa = 0, map%degree
                        row = sf_map_dof(map, e + aa, h, SF_R)
                        vb = va*map%psi(aa, 0, map%m(h), r)
                        m%border(row, l0 + kk) = m%border(row, l0 + kk) + vb*g(h, kk, 4)
                        m%border(row + nm, l0 + kk) = m%border(row + nm, l0 + kk) + vb*g(h, kk, 5)
                    end do
                    m%corner(l0 + h, l0 + kk) = m%corner(l0 + h, l0 + kk) + va*map%rpow(map%m(h), r)*g(h, kk, 6)
                end do
            end do
            !$omp end parallel do
        end do
        ! The fixed coefficients have unit rows in the Hessian and no mass.
        do f = SF_R, SF_Z
            do h = 1, nm
                do slot = 1, map%nbasis
                    if (.not. map%fixed(slot, h, f)) cycle
                    row = sf_map_dof(map, slot, h, f)
                    m%band(:, row) = 0
                    do i = 1, min(kd, row - 1)
                        m%band(1 + i, row - i) = 0
                    end do
                    m%border(row, :) = 0
                end do
            end do
        end do
        m%border(:, 1:nl:nm) = 0; m%corner(:, 1:nl:nm) = 0; m%corner(1:nl:nm, :) = 0
    end subroutine mass

    pure subroutine add(band, row, col, value)
        real(dp), intent(inout) :: band(:, :)
        integer, intent(in) :: row, col
        real(dp), intent(in) :: value
        if (row >= col) band(1 + row - col, col) = band(1 + row - col, col) + value
    end subroutine add

    pure function scaled(p, f) result(pf)
        real(dp), intent(in) :: p(:), f(:, :)
        real(dp) :: pf(size(f, 1), size(f, 2))
        pf = f*spread(p, 2, size(f, 2))
    end function scaled
end module milca_map_spectrum
