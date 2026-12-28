!> Direct factorisation of a matrix on the field-aligned mesh (docs/transport-3d.md).
!>
!> Conduction along the field exceeds that across it by up to 1e10, which defeats
!> the usual iterations. Field lines couple each plane to its two neighbours only.
!> One plane, the axisymmetric case, is solved by sparse elimination with all fields
!> together. Several planes form a ring that is eliminated plane by plane with dense
!> blocks, one field after the other. The couplings between the fields that this leaves
!> out are local, so the factors serve as the preconditioner of a few Krylov steps.
module milca_field_aligned_solver
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_t, sparse_solver_t, sparse_factor, sparse_solve, sparse_free, &
        fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    use milca_field_aligned_mesh, only: fa_mesh_t
    implicit none
    private
    public :: fa_factor_t, factor_build, factor_apply, factor_free

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character(1), intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
        subroutine dgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character(1), intent(in) :: ta, tb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface

    !> Plane k of the ring: factors d of its reduced block, the solutions right and
    !> last for the couplings to plane k + 1 and to the last plane, and the reduced
    !> coupling border of the last plane to k.
    type :: block_t
        real(dp), allocatable :: d(:, :), right(:, :), last(:, :), border(:, :)
        integer, allocatable :: pivot(:)
    end type

    type :: fa_factor_t
        integer :: n = 0, fields = 0
        integer, allocatable :: before(:)
        type(sparse_solver_t) :: whole
        type(block_t), allocatable :: ring(:, :)     !< (plane, field)
        !> Coupling of plane k to plane k - 1 inside the ring.
        type(csc_t), allocatable :: left(:, :)
    end type
contains
    !> The unknowns of a are those of field 1 on all nodes, then of field 2 and so on.
    subroutine factor_build(c, m, a, ok)
        type(fa_factor_t), intent(inout) :: c
        type(fa_mesh_t), intent(in) :: m
        type(csc_t), intent(in) :: a
        logical, intent(out) :: ok
        type(fortsparse_status_t) :: st
        integer :: f
        call factor_free(c)
        c%n = m%n; c%fields = a%nrow/m%n
        c%before = pack(m%before, [.true., m%before(2:) > m%before(:m%stored)])
        if (size(c%before) == 2) then
            c%whole%options%lu_method = FORTSPARSE_LU_SUPERNODAL
            call sparse_factor(c%whole, a, st)
            ok = status_ok(st)
            return
        end if
        allocate (c%ring(size(c%before) - 1, c%fields), c%left(size(c%before) - 1, c%fields))
        do f = 1, c%fields
            call ring_build(c, a, f, ok)
            if (.not. ok) return
        end do
    end subroutine factor_build

    subroutine ring_build(c, a, f, ok)
        type(fa_factor_t), intent(inout) :: c
        type(csc_t), intent(in) :: a
        integer, intent(in) :: f
        logical, intent(out) :: ok
        real(dp), allocatable :: s(:, :), next(:, :)
        integer :: k, np, n, nl, info
        np = size(c%before) - 1
        nl = c%before(np + 1) - c%before(np)
        ok = .false.
        call dense(c, a, f, np, np, s)
        do k = 1, np - 1
            n = c%before(k + 1) - c%before(k)
            associate (r => c%ring(k, f))
                call dense(c, a, f, k, k, r%d)
                call dense(c, a, f, k, np, r%last)
                if (k == 1) then
                    call dense(c, a, f, np, 1, r%border)
                else
                    call sparse(c, a, f, k, k - 1, c%left(k, f))
                    call subtract(c%left(k, f), c%ring(k - 1, f)%right, r%d)
                    call subtract(c%left(k, f), c%ring(k - 1, f)%last, r%last)
                end if
                allocate (r%pivot(n))
                call dgetrf(n, n, r%d, n, r%pivot, info)
                if (info /= 0) return
                call dgetrs('N', n, nl, r%d, n, r%pivot, r%last, n, info)
                call dgemm('N', 'N', nl, nl, n, -1.0_dp, r%border, nl, r%last, n, 1.0_dp, s, nl)
                if (k == np - 1) exit
                call dense(c, a, f, k, k + 1, r%right)
                call dgetrs('N', n, size(r%right, 2), r%d, n, r%pivot, r%right, n, info)
                call dense(c, a, f, np, k + 1, next)
                call dgemm('N', 'N', nl, size(next, 2), n, -1.0_dp, r%border, nl, r%right, n, &
                    1.0_dp, next, nl)
                call move_alloc(next, c%ring(k + 1, f)%border)
            end associate
        end do
        call move_alloc(s, c%ring(np, f)%d)
        allocate (c%ring(np, f)%pivot(nl))
        call dgetrf(nl, nl, c%ring(np, f)%d, nl, c%ring(np, f)%pivot, info)
        ok = info == 0
    end subroutine ring_build

    !> x = approximate solution of a x = r, exact without coupling of the fields.
    subroutine factor_apply(c, r, x)
        type(fa_factor_t), intent(inout) :: c
        real(dp), intent(in) :: r(:)
        real(dp), intent(out) :: x(:)
        type(fortsparse_status_t) :: st
        integer :: f, k, np, n, o, info, lo
        if (.not. allocated(c%ring)) then
            call sparse_solve(c%whole, r, x, st)
            return
        end if
        x = r
        np = size(c%before) - 1
        !$omp parallel do private(o, k, n, lo, info)
        do f = 1, c%fields
            o = (f - 1)*c%n
            associate (b => c%before, y => x(o + 1:o + c%n))
                do k = 1, np
                    n = b(k + 1) - b(k); lo = b(k)
                    if (k > 1 .and. k < np) call times(c%left(k, f), y(b(k - 1) + 1:b(k)), &
                        y(lo + 1:lo + n))
                    call dgetrs('N', n, 1, c%ring(k, f)%d, n, c%ring(k, f)%pivot, y(lo + 1), n, &
                        info)
                    if (k < np) y(b(np) + 1:) = y(b(np) + 1:) &
                        - matmul(c%ring(k, f)%border, y(lo + 1:lo + n))
                end do
                do k = np - 1, 1, -1
                    n = b(k + 1) - b(k); lo = b(k)
                    y(lo + 1:lo + n) = y(lo + 1:lo + n) - matmul(c%ring(k, f)%last, y(b(np) + 1:))
                    if (k < np - 1) y(lo + 1:lo + n) = y(lo + 1:lo + n) &
                        - matmul(c%ring(k, f)%right, y(b(k + 1) + 1:b(k + 2)))
                end do
            end associate
        end do
    end subroutine factor_apply

    !> Block of plane i to plane j of field f.
    subroutine dense(c, a, f, i, j, b)
        type(fa_factor_t), intent(in) :: c
        type(csc_t), intent(in) :: a
        integer, intent(in) :: f, i, j
        real(dp), allocatable, intent(out) :: b(:, :)
        integer :: q, k, r, lo
        lo = c%before(i) + (f - 1)*c%n
        allocate (b(c%before(i + 1) - c%before(i), c%before(j + 1) - c%before(j)))
        b = 0
        do q = 1, size(b, 2)
            r = c%before(j) + (f - 1)*c%n + q
            do k = a%col_ptr(r), a%col_ptr(r + 1) - 1
                if (a%row_idx(k) <= lo .or. a%row_idx(k) > lo + size(b, 1)) cycle
                b(a%row_idx(k) - lo, q) = a%val(k)
            end do
        end do
    end subroutine dense

    subroutine sparse(c, a, f, i, j, b)
        type(fa_factor_t), intent(in) :: c
        type(csc_t), intent(in) :: a
        integer, intent(in) :: f, i, j
        type(csc_t), intent(out) :: b
        integer :: q, k, r, lo, e, pass
        lo = c%before(i) + (f - 1)*c%n
        b%nrow = c%before(i + 1) - c%before(i); b%ncol = c%before(j + 1) - c%before(j)
        allocate (b%col_ptr(b%ncol + 1))
        do pass = 1, 2
            e = 0
            do q = 1, b%ncol
                b%col_ptr(q) = e + 1
                r = c%before(j) + (f - 1)*c%n + q
                do k = a%col_ptr(r), a%col_ptr(r + 1) - 1
                    if (a%row_idx(k) <= lo .or. a%row_idx(k) > lo + b%nrow) cycle
                    e = e + 1
                    if (pass == 1) cycle
                    b%row_idx(e) = a%row_idx(k) - lo; b%val(e) = a%val(k)
                end do
            end do
            b%col_ptr(b%ncol + 1) = e + 1
            if (pass == 1) allocate (b%row_idx(e), b%val(e))
        end do
        b%nnz = e
    end subroutine sparse

    !> y = y - a x for several columns.
    subroutine subtract(a, x, y)
        type(csc_t), intent(in) :: a
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(inout) :: y(:, :)
        integer :: j
        !$omp parallel do
        do j = 1, size(y, 2)
            call times(a, x(:, j), y(:, j))
        end do
    end subroutine subtract

    pure subroutine times(a, x, y)
        type(csc_t), intent(in) :: a
        real(dp), intent(in) :: x(:)
        real(dp), intent(inout) :: y(:)
        integer :: j, k
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                y(a%row_idx(k)) = y(a%row_idx(k)) - a%val(k)*x(j)
            end do
        end do
    end subroutine times

    subroutine factor_free(c)
        type(fa_factor_t), intent(inout) :: c
        call sparse_free(c%whole)
        if (allocated(c%ring)) deallocate (c%ring, c%left)
    end subroutine factor_free
end module milca_field_aligned_solver
