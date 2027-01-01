!> The two LAPACK routines that the model chain calls, for builds without a LAPACK library.
subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, intent(in) :: n, nrhs, lda, ldb
    real(dp), intent(inout) :: a(lda, *), b(ldb, *)
    integer, intent(out) :: ipiv(*), info
    real(dp) :: t
    integer :: i, j, k, p
    info = 0
    do k = 1, n
        p = k
        do i = k + 1, n
            if (abs(a(i, k)) > abs(a(p, k))) p = i
        end do
        ipiv(k) = p
        if (.not. abs(a(p, k)) > 0) then
            info = k
            return
        end if
        if (p /= k) then
            do j = 1, n
                t = a(k, j); a(k, j) = a(p, j); a(p, j) = t
            end do
            do j = 1, nrhs
                t = b(k, j); b(k, j) = b(p, j); b(p, j) = t
            end do
        end if
        do i = k + 1, n
            a(i, k) = a(i, k)/a(k, k)
        end do
        do j = k + 1, n
            do i = k + 1, n
                a(i, j) = a(i, j) - a(i, k)*a(k, j)
            end do
        end do
        do j = 1, nrhs
            do i = k + 1, n
                b(i, j) = b(i, j) - a(i, k)*b(k, j)
            end do
        end do
    end do
    do j = 1, nrhs
        do k = n, 1, -1
            b(k, j) = b(k, j)/a(k, k)
            do i = 1, k - 1
                b(i, j) = b(i, j) - a(i, k)*b(k, j)
            end do
        end do
    end do
end subroutine dgesv

subroutine dpotrf(uplo, n, a, lda, info)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    integer :: i, j, k
    info = 0
    if (uplo /= 'L' .and. uplo /= 'l') info = -1
    if (info /= 0) return
    do j = 1, n
        do k = 1, j - 1
            a(j, j) = a(j, j) - a(j, k)**2
        end do
        if (.not. a(j, j) > 0) then
            info = j
            return
        end if
        a(j, j) = sqrt(a(j, j))
        do i = j + 1, n
            do k = 1, j - 1
                a(i, j) = a(i, j) - a(i, k)*a(j, k)
            end do
            a(i, j) = a(i, j)/a(j, j)
        end do
    end do
end subroutine dpotrf
