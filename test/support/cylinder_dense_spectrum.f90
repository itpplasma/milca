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
        ! x^H K x / x^H M x accumulated in quadruple precision. For an
        ! eigenvector computed in double precision the quotient is correct to
        ! second order in the eigenvector error, so it resolves eigenvalues
        ! far below the eps*max|omega^2| floor of the dense solve.
        use, intrinsic :: iso_fortran_env, only: qp => real128
        type(csc_z_t), intent(in) :: stiffness, mass
        complex(dp), intent(in) :: x(:)
        real(qp) :: num, den
        num = quad_form(stiffness)
        den = quad_form(mass)
        lam = real(num/den, dp)
    contains
        real(qp) function quad_form(a) result(f)
            type(csc_z_t), intent(in) :: a
            complex(qp) :: acc
            integer :: j, k
            acc = 0
            do j = 1, a%ncol
                do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                    acc = acc + conjg(cmplx(x(a%row_idx(k)), kind=qp)) &
                        *cmplx(a%val(k), kind=qp)*cmplx(x(j), kind=qp)
                end do
            end do
            f = real(acc, qp)
        end function quad_form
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
