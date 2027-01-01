!> The dense matrix routines that the scaling laws call, in plain loops for builds without the blocked
!> ones. The matrices have at most 12 rows.
module fortnum_blas3
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: fortnum_dtrsm
contains
    subroutine fortnum_dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
        ! L^-1 alpha B for side L, uplo L, no transpose, as in the only call
        character, intent(in) :: side, uplo, transa, diag
        integer, intent(in) :: m, n, lda, ldb
        real(dp), intent(in) :: alpha, a(lda, *)
        real(dp), intent(inout) :: b(ldb, *)
        integer :: i, j, k
        if (side /= 'L' .or. uplo /= 'L' .or. transa /= 'N' .or. diag /= 'N') error stop 'dtrsm: case not in the small version'
        do j = 1, n
            do i = 1, m
                b(i, j) = alpha*b(i, j)
                do k = 1, i - 1
                    b(i, j) = b(i, j) - a(i, k)*b(k, j)
                end do
                b(i, j) = b(i, j)/a(i, i)
            end do
        end do
    end subroutine fortnum_dtrsm
end module fortnum_blas3

module fortnum_lapack_chol
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: fortnum_dpotrf, fortnum_dpotrs
contains
    subroutine fortnum_dpotrf(uplo, n, a, lda, info)
        character, intent(in) :: uplo
        integer, intent(in) :: n, lda
        real(dp), intent(inout) :: a(lda, *)
        integer, intent(out) :: info
        integer :: i, j, k
        if (uplo /= 'L') error stop 'dpotrf: case not in the small version'
        info = 0
        do j = 1, n
            do k = 1, j - 1
                do i = j, n
                    a(i, j) = a(i, j) - a(i, k)*a(j, k)
                end do
            end do
            if (.not. a(j, j) > 0) then
                info = j
                return
            end if
            a(j, j) = sqrt(a(j, j))
            do i = j + 1, n
                a(i, j) = a(i, j)/a(j, j)
            end do
        end do
    end subroutine fortnum_dpotrf

    subroutine fortnum_dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
        character, intent(in) :: uplo
        integer, intent(in) :: n, nrhs, lda, ldb
        real(dp), intent(in) :: a(lda, *)
        real(dp), intent(inout) :: b(ldb, *)
        integer, intent(out) :: info
        integer :: i, j, k
        if (uplo /= 'L') error stop 'dpotrs: case not in the small version'
        info = 0
        do j = 1, nrhs
            do i = 1, n
                do k = 1, i - 1
                    b(i, j) = b(i, j) - a(i, k)*b(k, j)
                end do
                b(i, j) = b(i, j)/a(i, i)
            end do
            do i = n, 1, -1
                do k = i + 1, n
                    b(i, j) = b(i, j) - a(k, i)*b(k, j)
                end do
                b(i, j) = b(i, j)/a(i, i)
            end do
        end do
    end subroutine fortnum_dpotrs
end module fortnum_lapack_chol

subroutine dgetrf(m, n, a, lda, ipiv, info)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, intent(in) :: m, n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: ipiv(*), info
    real(dp) :: t
    integer :: i, j, k, p
    info = 0
    do k = 1, min(m, n)
        p = k
        do i = k + 1, m
            if (abs(a(i, k)) > abs(a(p, k))) p = i
        end do
        ipiv(k) = p
        if (.not. abs(a(p, k)) > 0) then
            if (info == 0) info = k
            cycle
        end if
        if (p /= k) then
            do j = 1, n
                t = a(k, j); a(k, j) = a(p, j); a(p, j) = t
            end do
        end if
        do i = k + 1, m
            a(i, k) = a(i, k)/a(k, k)
        end do
        do j = k + 1, n
            do i = k + 1, m
                a(i, j) = a(i, j) - a(i, k)*a(k, j)
            end do
        end do
    end do
end subroutine dgetrf

subroutine dgetri(n, a, lda, ipiv, work, lwork, info)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, intent(in) :: n, lda, ipiv(*), lwork
    real(dp), intent(inout) :: a(lda, *), work(*)
    integer, intent(out) :: info
    real(dp) :: f(n, n), x(n), t
    integer :: i, j, k
    info = 0; work(1) = lwork
    f = a(:n, :n)
    do j = 1, n
        x = 0; x(j) = 1
        do i = 1, n
            t = x(i); x(i) = x(ipiv(i)); x(ipiv(i)) = t
        end do
        do i = 1, n
            do k = 1, i - 1
                x(i) = x(i) - f(i, k)*x(k)
            end do
        end do
        do i = n, 1, -1
            do k = i + 1, n
                x(i) = x(i) - f(i, k)*x(k)
            end do
            x(i) = x(i)/f(i, i)
        end do
        a(:n, j) = x
    end do
end subroutine dgetri
