module cylinder_dense_spectrum
    ! Dense generalized eigenproblem of the cylinder pencil (test support): the
    ! LAPACK reference spectrum and eigenvectors of K x = omega^2 M x.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
    use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, &
        cylinder_assemble, cylinder_equilibrium
    implicit none
    private
    public :: uniform_edges, dense_pencil_spectrum, cylinder_spectrum, &
        quad_rayleigh
    interface
        subroutine zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, &
                rwork, info)
            import :: dp
            integer, intent(in) :: itype, n, lda, ldb, lwork
            character, intent(in) :: jobz, uplo
            complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
            real(dp), intent(out) :: w(*), rwork(*)
            complex(dp), intent(inout) :: work(*)
            integer, intent(out) :: info
        end subroutine zhegv
    end interface
contains
    function uniform_edges(n, a) result(r)
        integer, intent(in) :: n
        real(dp), intent(in) :: a
        real(dp) :: r(0:n)
        integer :: i
        r = [(a*i/n, i = 0, n)]
    end function uniform_edges

    subroutine dense_pencil_spectrum(stiffness, mass, lam, vectors)
        ! Ascending eigenvalues; M-orthonormal eigenvectors when requested.
        type(csc_z_t), intent(in) :: stiffness, mass
        real(dp), allocatable, intent(out) :: lam(:)
        complex(dp), allocatable, intent(out), optional :: vectors(:, :)
        complex(dp), allocatable :: ka(:, :), ma(:, :), work(:)
        real(dp), allocatable :: rwork(:)
        integer :: n, j, k, info
        n = stiffness%ncol
        allocate(ka(n, n), ma(n, n))
        ka = 0; ma = 0
        do j = 1, n
            do k = stiffness%col_ptr(j), stiffness%col_ptr(j + 1) - 1
                ka(stiffness%row_idx(k), j) = stiffness%val(k)
            end do
            do k = mass%col_ptr(j), mass%col_ptr(j + 1) - 1
                ma(mass%row_idx(k), j) = mass%val(k)
            end do
        end do
        allocate(lam(n), work(4*n), rwork(3*n))
        call zhegv(1, merge('V', 'N', present(vectors)), 'U', n, ka, n, ma, n, &
            lam, work, size(work), rwork, info)
        if (info /= 0) error stop 'dense generalized eigensolve'
        if (present(vectors)) call move_alloc(ka, vectors)
    end subroutine dense_pencil_spectrum

    real(dp) function quad_rayleigh(stiffness, mass, x) result(lam)
        ! Eigenvalue of K x = lam M x nearest to the Rayleigh quotient of x,
        ! by two steps of inverse iteration in quadruple precision. The
        ! eigenvectors of the dense solve carry neighbour components of
        ! about eps max|lam|/(lam_j - lam); near the slow accumulation point
        ! their Rayleigh quotient alone errs by (eps max|lam|)^2 sum_j
        ! 1/|lam_j - lam|, a few 1e-12 at N = 40. Each step multiplies the
        ! neighbour components by |lam - sigma|/|lam_j - sigma|.
        use, intrinsic :: iso_fortran_env, only: qp => real128
        type(csc_z_t), intent(in) :: stiffness, mass
        complex(dp), intent(in) :: x(:)
        complex(qp), allocatable :: a(:, :), y(:), my(:), r(:)
        real(qp) :: sigma
        integer, allocatable :: order(:), pos(:)
        integer :: n, lo, hi, it, j, k, i
        n = stiffness%ncol
        ! Cuthill-McKee order: the field blocks of the radial chain
        ! interleave, so that the matrix is banded.
        allocate (order(n), pos(n))
        pos = 0; i = 0; j = 0
        do while (i < n)
            if (j == i) then
                i = i + 1; order(i) = findloc(pos, 0, 1); pos(order(i)) = i
            end if
            j = j + 1
            call visit(stiffness, order(j)); call visit(mass, order(j))
        end do
        lo = 0; hi = 0
        do j = 1, n
            do k = stiffness%col_ptr(j), stiffness%col_ptr(j + 1) - 1
                lo = max(lo, pos(stiffness%row_idx(k)) - pos(j))
                hi = max(hi, pos(j) - pos(stiffness%row_idx(k)))
            end do
            do k = mass%col_ptr(j), mass%col_ptr(j + 1) - 1
                lo = max(lo, pos(mass%row_idx(k)) - pos(j))
                hi = max(hi, pos(j) - pos(mass%row_idx(k)))
            end do
        end do
        y = cmplx(x, kind=qp)
        sigma = quad_form(stiffness, y)/quad_form(mass, y)
        allocate (a(n, n), r(n))
        do it = 1, 2
            a = 0
            do j = 1, n
                do k = stiffness%col_ptr(j), stiffness%col_ptr(j + 1) - 1
                    a(pos(stiffness%row_idx(k)), pos(j)) = a(pos(stiffness%row_idx(k)), &
                        pos(j)) + cmplx(stiffness%val(k), kind=qp)
                end do
                do k = mass%col_ptr(j), mass%col_ptr(j + 1) - 1
                    a(pos(mass%row_idx(k)), pos(j)) = a(pos(mass%row_idx(k)), pos(j)) &
                        - sigma*cmplx(mass%val(k), kind=qp)
                end do
            end do
            my = matvec(mass, y)
            r(pos) = my
            call band_solve(a, lo, hi, r)
            my = r(pos)
            y = my/sqrt(quad_form(mass, my))
            sigma = quad_form(stiffness, y)/quad_form(mass, y)
        end do
        lam = real(sigma, dp)
    contains
        subroutine visit(b, c)
            type(csc_z_t), intent(in) :: b
            integer, intent(in) :: c
            integer :: kk
            do kk = b%col_ptr(c), b%col_ptr(c + 1) - 1
                if (pos(b%row_idx(kk)) /= 0) cycle
                i = i + 1; order(i) = b%row_idx(kk); pos(order(i)) = i
            end do
        end subroutine visit

        real(qp) function quad_form(b, v) result(f)
            type(csc_z_t), intent(in) :: b
            complex(qp), intent(in) :: v(:)
            f = real(dot_product(v, matvec(b, v)), qp)
        end function quad_form

        function matvec(b, v) result(w)
            type(csc_z_t), intent(in) :: b
            complex(qp), intent(in) :: v(:)
            complex(qp) :: w(size(v))
            integer :: jj, kk
            w = 0
            do jj = 1, b%ncol
                do kk = b%col_ptr(jj), b%col_ptr(jj + 1) - 1
                    w(b%row_idx(kk)) = w(b%row_idx(kk)) + cmplx(b%val(kk), kind=qp)*v(jj)
                end do
            end do
        end function matvec

        subroutine band_solve(m, nl, nu, r)
            ! Gaussian elimination with partial pivoting of a band matrix
            ! stored dense (nl, nu sub- and superdiagonals); r is overwritten
            ! by the solution.
            complex(qp), intent(inout) :: m(:, :), r(:)
            integer, intent(in) :: nl, nu
            complex(qp) :: f, t(size(r))
            integer :: nn, i, p, c, last
            nn = size(r)
            do c = 1, nn
                last = min(nn, c + nl + nu)
                p = c - 1 + maxloc(abs(m(c:min(nn, c + nl), c)), 1)
                if (p /= c) then
                    t(c:last) = m(c, c:last); m(c, c:last) = m(p, c:last)
                    m(p, c:last) = t(c:last)
                    f = r(c); r(c) = r(p); r(p) = f
                end if
                do i = c + 1, min(nn, c + nl)
                    f = m(i, c)/m(c, c)
                    m(i, c + 1:last) = m(i, c + 1:last) - f*m(c, c + 1:last)
                    r(i) = r(i) - f*r(c)
                end do
            end do
            do c = nn, 1, -1
                last = min(nn, c + nl + nu)
                r(c) = (r(c) - sum(m(c, c + 1:last)*r(c + 1:last)))/m(c, c)
            end do
        end subroutine band_solve
    end function quad_rayleigh

    subroutine cylinder_spectrum(field, edges, degree, m, kz, gam, lam, wall, &
            space, vectors)
        ! Spectrum of one (m, kz) pair; wall present: free boundary with a
        ! vacuum out to the conducting wall (wall <= 0: no wall).
        procedure(cylinder_equilibrium) :: field
        real(dp), intent(in) :: edges(0:), kz, gam
        integer, intent(in) :: degree, m
        real(dp), allocatable, intent(out) :: lam(:)
        real(dp), intent(in), optional :: wall
        type(cylinder_space_t), intent(out), optional :: space
        complex(dp), allocatable, intent(out), optional :: vectors(:, :)
        type(cylinder_space_t) :: s
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        integer :: ok
        call cylinder_space_init(s, edges, degree, m, kz, ok, wall)
        if (ok /= 0) error stop 'cylinder space'
        call cylinder_assemble(s, field, gam, 1.0_dp, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) error stop 'cylinder assembly'
        call dense_pencil_spectrum(stiffness, mass, lam, vectors)
        if (present(space)) space = s
    end subroutine cylinder_spectrum
end module cylinder_dense_spectrum
