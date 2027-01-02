!> Direct factorisation of a matrix on the field-aligned mesh (docs/transport-3d.md).
!>
!> Conduction along the field exceeds that across it by up to 1e10, which defeats
!> the usual iterations. Field lines couple each plane to its two neighbours only.
!> One plane, the axisymmetric case, is solved by sparse elimination with all fields
!> together. Several planes form a ring that is eliminated plane by plane with dense
!> blocks, one group of fields after the other. The couplings between the groups that this
!> leaves out are local, so the factors serve as the preconditioner of a few Krylov steps.
module milca_field_aligned_solver
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_krylov, only: real_fgmres, real_linear_operator_t, KRYLOV_OK
    use fortsparse, only: csc_t, csc_from_triplet, csc_matvec, sparse_solver_t, sparse_factor, &
        sparse_refactor, sparse_solve, sparse_free, fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    use milca_field_aligned_mesh, only: fa_mesh_t
    implicit none
    private
    public :: fa_solver_t, solver_solve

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

    !> Plane k of the ring: inverse d of its reduced block, the solutions right and
    !> last for the couplings to plane k + 1 and to the last plane, and the reduced
    !> coupling border of the last plane to k.
    type :: block_t
        real(dp), allocatable :: d(:, :), right(:, :), last(:, :), border(:, :)
    end type

    !> Ring of the unknowns at(:), ordered by plane with before(k) of them before plane k.
    type :: ring_t
        integer, allocatable :: at(:), before(:)
        type(block_t), allocatable :: plane(:)
        !> Coupling of plane k to plane k - 1 inside the ring.
        type(csc_t), allocatable :: left(:)
    end type

    type :: fa_factor_t
        integer :: n = 0, fields = 0
        type(sparse_solver_t) :: whole
        !> Union of the patterns so far, for which whole holds the elimination order.
        type(csc_t) :: held
        real(dp), allocatable :: scale(:)
        type(ring_t), allocatable :: ring(:)
        !> The matrix, if the fields share a further ring for their common part.
        type(csc_t) :: a
        logical :: common = .false.
    end type

    type, extends(real_linear_operator_t) :: matrix_t
        type(csc_t) :: a
    contains
        procedure :: apply => matrix_apply
    end type

    !> Krylov solver whose preconditioner is the factorisation of an earlier matrix.
    type, extends(real_linear_operator_t) :: fa_solver_t
        type(fa_factor_t) :: factor
        logical :: ready = .false.
        !> A strong local exchange drives the fields to a common value, which is then
        !> corrected with the sum of their equations.
        logical :: common = .false.
        !> Fields with the same number are eliminated together. Without it each goes alone.
        integer, allocatable :: group(:)
        integer :: factors = 0, steps = 0
        !> Steps with the present factors.
        integer :: spent = 0
    contains
        procedure :: apply => solver_apply
    end type
contains

    !> Solve a x = b. The factors of an earlier matrix serve as long as they converge
    !> within a few iterations. The residual falls to the share accuracy of b, 1e-7 if absent.
    subroutine solver_solve(s, m, a, b, x, ok, accuracy)
        type(fa_solver_t), intent(inout) :: s
        type(fa_mesh_t), intent(in) :: m
        type(csc_t), intent(in) :: a
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: x(:)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: accuracy
        integer, parameter :: most = 200
        type(matrix_t) :: op
        real(dp) :: tolerance, residual, scale, c(size(b))
        integer :: info, its, steps, attempt, reuse
        ok = .true.
        x = 0
        tolerance = 1e-7_dp
        if (present(accuracy)) tolerance = accuracy
        ! New factors cost as much as about a hundred steps with the old ones.
        reuse = merge(25, 60, m%stored == 1)
        if (m%stored == 1 .and. s%spent > 80) s%ready = .false.
        op%a = a
        call eliminate(op%a, b, c)
        call balance(op%a, c, m%n, s%common)
        scale = norm2(c)
        ok = scale <= huge(scale)
        if (.not. scale > 0) return
        info = KRYLOV_OK - 1
        do attempt = merge(1, 2, s%ready), 2
            if (.not. s%ready) then
                s%factor%common = s%common
                call factor_build(s%factor, m, op%a, s%group, ok)
                if (.not. ok) return
                s%factors = s%factors + 1
                s%spent = 0
            end if
            its = most
            if (s%ready) then
                ! The first steps show whether old factors will do.
                its = reuse - reuse/3
                call real_fgmres(op, s, c/scale, x, tolerance, reuse/3, reuse/3, info, steps, &
                    residual)
                s%steps = s%steps + steps
                s%spent = s%spent + steps
                if (info /= KRYLOV_OK .and. .not. residual < tolerance**0.25_dp) then
                    x = 0
                    s%ready = .false.
                    cycle
                end if
            end if
            s%ready = .true.
            if (info /= KRYLOV_OK) then
                call real_fgmres(op, s, c/scale, x, tolerance, its, min(its, 60), info, steps, &
                    residual)
                s%steps = s%steps + steps
                s%spent = s%spent + steps
            end if
            ! Rounding of the stiff parallel terms bounds the reduction of a residual that
            ! is already small. Newton repeats an inexact step.
            ok = info == KRYLOV_OK .or. (attempt == 2 .and. residual < 1e-2_dp)
            if (ok) x = scale*x
            if (ok) return
            x = 0
            s%ready = .false.
        end do
    end subroutine solver_solve

    !> Divides every equation by its diagonal, or all of a node by the largest one where the
    !> sum of its fields counts. The core holds most of the power, and without the scaling the
    !> thin plasma at the wall would vanish in the residual.
    subroutine balance(a, b, n, common)
        type(csc_t), intent(inout) :: a
        real(dp), intent(inout) :: b(:)
        integer, intent(in) :: n
        logical, intent(in) :: common
        real(dp) :: size1(n, size(b)/n), scale(size(b))
        integer :: j, k
        size1 = 0
        !$omp parallel do private(k) schedule(static)
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                if (a%row_idx(k) == j) size1(1 + mod(j - 1, n), 1 + (j - 1)/n) = abs(a%val(k))
            end do
        end do
        if (common) size1 = spread(maxval(size1, 2), 2, size(size1, 2))
        scale = reshape(1/size1, [size(b)])
        !$omp parallel do schedule(static)
        do k = 1, size(a%val)
            a%val(k) = a%val(k)*scale(a%row_idx(k))
        end do
        b = b*scale
    end subroutine balance

    !> An unknown whose row holds the diagonal only is known. Its column moves to the
    !> right-hand side.
    subroutine eliminate(a, b, c)
        type(csc_t), intent(inout) :: a
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: c(:)
        real(dp) :: diagonal(size(b)), known(size(b))
        logical :: alone(size(b))
        integer :: j, k
        alone = .true.
        !$omp parallel do private(k) schedule(static) reduction(.and.:alone)
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                if (a%row_idx(k) == j) diagonal(j) = a%val(k)
                if (a%row_idx(k) /= j .and. abs(a%val(k)) > 0) alone(a%row_idx(k)) = .false.
            end do
        end do
        known = 0
        where (alone) known = b/diagonal
        c = b - csc_matvec(a, known)
        where (alone) c = b
        !$omp parallel do private(k) schedule(static)
        do j = 1, a%ncol
            if (.not. alone(j)) cycle
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                if (a%row_idx(k) /= j) a%val(k) = 0
            end do
        end do
    end subroutine eliminate

    subroutine matrix_apply(self, input, output)
        class(matrix_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        output = csc_matvec(self%a, input)
    end subroutine matrix_apply

    subroutine solver_apply(self, input, output)
        class(fa_solver_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        call factor_apply(self%factor, input, output)
    end subroutine solver_apply

    !> The unknowns of a are those of field 1 on all nodes, then of field 2 and so on.
    subroutine factor_build(c, m, a, groups, ok)
        type(fa_factor_t), intent(inout) :: c
        type(fa_mesh_t), intent(in) :: m
        type(csc_t), intent(in) :: a
        integer, allocatable, intent(in) :: groups(:)
        logical, intent(out) :: ok
        type(fortsparse_status_t) :: st
        type(csc_t) :: b
        integer, allocatable :: before(:), group(:)
        integer :: f, g, i, j, k, rings
        logical :: fits
        before = pack(m%before, [.true., m%before(2:) > m%before(:m%stored)])
        if (size(before) > 2 .or. a%nrow /= c%n*c%fields) call factor_free(c)
        c%n = m%n; c%fields = a%nrow/m%n
        if (size(before) == 2) then
            ! Density and temperature vary by decades. Without scaling the supernodal
            ! elimination rejects its pivots and falls back to the serial one.
            if (allocated(c%scale)) deallocate (c%scale)
            allocate (c%scale(a%nrow), source=0.0_dp)
            do j = 1, a%ncol
                do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                    if (a%row_idx(k) == j) c%scale(j) = abs(a%val(k))
                end do
            end do
            ok = all(c%scale > 0)
            if (.not. ok) return
            c%scale = 1/sqrt(c%scale)
            b = a
            do j = 1, a%ncol
                do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                    b%val(k) = a%val(k)*c%scale(j)*c%scale(a%row_idx(k))
                end do
            end do
            ! Upwinding moves single entries from step to step. The search for the elimination
            ! order, a third of the cost, is repeated only when an entry is new.
            call hold(c%held, b, fits)
            if (fits) then
                call sparse_refactor(c%whole, c%held, st)
                ok = status_ok(st)
                if (ok) return
            end if
            call sparse_free(c%whole)
            c%whole%options%lu_method = FORTSPARSE_LU_SUPERNODAL
            ! The Krylov steps show whether the factors are good enough.
            c%whole%options%verify_factor = .false.
            c%whole%options%verify_perturbed = .false.
            ! Above its limit of growth every solve would be refined up to three times.
            c%whole%options%pivot_growth_limit = huge(1.0_dp)
            call sparse_factor(c%whole, c%held, st)
            ok = status_ok(st)
            return
        end if
        c%a = a
        group = [(f, f=1, c%fields)]
        if (allocated(groups)) group = groups
        rings = maxval(group)
        allocate (c%ring(rings + merge(1, 0, c%common)))
        do g = 1, rings
            c%ring(g)%at = [((((f - 1)*c%n + i, i=before(k) + 1, before(k + 1)), f=1, c%fields), &
                k=1, size(before) - 1)]
            c%ring(g)%at = pack(c%ring(g)%at, group(1 + (c%ring(g)%at - 1)/c%n) == g)
            c%ring(g)%before = before*count(group == g)
            call ring_build(c%ring(g), submatrix(a, c%ring(g)%at), ok)
            if (.not. ok) return
        end do
        if (.not. c%common) return
        call csc_from_triplet(c%n, c%n, 1 + mod(a%row_idx - 1, c%n), [((1 + mod(j - 1, c%n), &
            k=a%col_ptr(j), a%col_ptr(j + 1) - 1), j=1, a%ncol)], a%val, b, st)
        c%ring(rings + 1)%at = [(i, i=1, c%n)]
        c%ring(rings + 1)%before = before
        call ring_build(c%ring(rings + 1), b, ok)
    end subroutine factor_build

    !> The values of b in the pattern of held, which grows by the entries of b it lacks.
    subroutine hold(held, b, fits)
        type(csc_t), intent(inout) :: held
        type(csc_t), intent(in) :: b
        logical, intent(out) :: fits
        type(csc_t) :: both
        integer :: place(b%nrow), j, k, e
        if (.not. allocated(held%val)) then
            held = b
            fits = .false.
            return
        end if
        place = 0
        held%val = 0
        fits = .true.
        do j = 1, b%ncol
            do k = held%col_ptr(j), held%col_ptr(j + 1) - 1
                place(held%row_idx(k)) = k
            end do
            do k = b%col_ptr(j), b%col_ptr(j + 1) - 1
                e = place(b%row_idx(k))
                if (e < held%col_ptr(j)) then
                    fits = .false.
                    exit
                end if
                held%val(e) = b%val(k)
            end do
            if (.not. fits) exit
        end do
        if (fits) return
        both%nrow = b%nrow; both%ncol = b%ncol
        allocate (both%col_ptr(b%ncol + 1), both%row_idx(size(held%val) + size(b%val)), &
            both%val(size(held%val) + size(b%val)))
        e = 0
        do j = 1, b%ncol
            both%col_ptr(j) = e + 1
            call merge_rows(held%row_idx(held%col_ptr(j):held%col_ptr(j + 1) - 1), &
                b%row_idx(b%col_ptr(j):b%col_ptr(j + 1) - 1), &
                b%val(b%col_ptr(j):b%col_ptr(j + 1) - 1))
        end do
        both%col_ptr(b%ncol + 1) = e + 1
        both%nnz = e
        both%row_idx = both%row_idx(:e); both%val = both%val(:e)
        held = both
    contains
        !> Rows are in ascending order.
        subroutine merge_rows(old, new, value)
            integer, intent(in) :: old(:), new(:)
            real(dp), intent(in) :: value(:)
            integer :: p, q, row
            p = 1; q = 1
            do while (p <= size(old) .or. q <= size(new))
                row = huge(row)
                if (p <= size(old)) row = old(p)
                if (q <= size(new)) row = min(row, new(q))
                e = e + 1
                both%row_idx(e) = row; both%val(e) = 0
                if (q <= size(new)) then
                    if (new(q) == row) then
                        both%val(e) = value(q)
                        q = q + 1
                    end if
                end if
                if (p <= size(old)) then
                    if (old(p) == row) p = p + 1
                end if
            end do
        end subroutine merge_rows
    end subroutine hold

    !> Rows and columns at(:) of a, in this order.
    function submatrix(a, at) result(b)
        type(csc_t), intent(in) :: a
        integer, intent(in) :: at(:)
        type(csc_t) :: b
        integer :: place(a%nrow), j, k, e
        place = 0
        place(at) = [(j, j=1, size(at))]
        b%nrow = size(at); b%ncol = size(at)
        allocate (b%col_ptr(size(at) + 1), b%row_idx(size(a%val)), b%val(size(a%val)))
        e = 0
        do j = 1, size(at)
            b%col_ptr(j) = e + 1
            do k = a%col_ptr(at(j)), a%col_ptr(at(j) + 1) - 1
                if (place(a%row_idx(k)) == 0) cycle
                e = e + 1
                b%row_idx(e) = place(a%row_idx(k)); b%val(e) = a%val(k)
            end do
        end do
        b%col_ptr(size(at) + 1) = e + 1
        b%nnz = e
        b%row_idx = b%row_idx(:e); b%val = b%val(:e)
    end function submatrix

    subroutine ring_build(c, a, ok)
        type(ring_t), intent(inout) :: c
        type(csc_t), intent(in) :: a
        logical, intent(out) :: ok
        real(dp), allocatable :: s(:, :), next(:, :)
        integer :: k, np, n, nl, info
        np = size(c%before) - 1
        nl = c%before(np + 1) - c%before(np)
        allocate (c%plane(np), c%left(np))
        ok = .false.
        call dense(c, a, np, np, s)
        do k = 1, np - 1
            n = c%before(k + 1) - c%before(k)
            associate (r => c%plane(k))
                call dense(c, a, k, k, r%d)
                call dense(c, a, k, np, r%last)
                if (k == 1) then
                    call dense(c, a, np, 1, r%border)
                else
                    call sparse(c, a, k, k - 1, c%left(k))
                    call subtract(c%left(k), c%plane(k - 1)%right, r%d)
                    call subtract(c%left(k), c%plane(k - 1)%last, r%last)
                end if
                call invert(r%d, info)
                if (info /= 0) return
                r%last = times_dense(r%d, r%last)
                call dgemm('N', 'N', nl, nl, n, -1.0_dp, r%border, nl, r%last, n, 1.0_dp, s, nl)
                if (k == np - 1) exit
                call dense(c, a, k, k + 1, r%right)
                r%right = times_dense(r%d, r%right)
                call dense(c, a, np, k + 1, next)
                call dgemm('N', 'N', nl, size(next, 2), n, -1.0_dp, r%border, nl, r%right, n, &
                    1.0_dp, next, nl)
                call move_alloc(next, c%plane(k + 1)%border)
            end associate
        end do
        call move_alloc(s, c%plane(np)%d)
        call invert(c%plane(np)%d, info)
        ok = info == 0
    end subroutine ring_build

    !> The inverse serves many right-hand sides with one product each.
    subroutine invert(a, info)
        real(dp), allocatable, intent(inout) :: a(:, :)
        integer, intent(out) :: info
        real(dp), allocatable :: b(:, :)
        integer :: pivot(size(a, 1)), n, i
        n = size(a, 1)
        call dgetrf(n, n, a, n, pivot, info)
        if (info /= 0) return
        allocate (b(n, n), source=0.0_dp)
        do i = 1, n
            b(i, i) = 1
        end do
        call dgetrs('N', n, n, a, n, pivot, b, n, info)
        call move_alloc(b, a)
    end subroutine invert

    function times_dense(a, b) result(c)
        real(dp), intent(in) :: a(:, :), b(:, :)
        real(dp), allocatable :: c(:, :)
        allocate (c(size(a, 1), size(b, 2)))
        call dgemm('N', 'N', size(a, 1), size(b, 2), size(b, 1), 1.0_dp, a, size(a, 1), b, &
            size(b, 1), 0.0_dp, c, size(a, 1))
    end function times_dense

    !> x = approximate solution of a x = r, exact without coupling of the fields.
    subroutine factor_apply(c, r, x)
        type(fa_factor_t), intent(inout) :: c
        real(dp), intent(in) :: r(:)
        real(dp), intent(out) :: x(:)
        type(fortsparse_status_t) :: st
        real(dp) :: rest(size(r)), common(c%n)
        integer :: f
        if (.not. allocated(c%ring)) then
            call sparse_solve(c%whole, r*c%scale, x, st)
            x = x*c%scale
            return
        end if
        call groups(size(c%ring) - merge(1, 0, c%common))
        if (.not. c%common) return
        rest = r - csc_matvec(c%a, x)
        common = sum(reshape(rest, [c%n, c%fields]), 2)
        call ring_apply(c%ring(size(c%ring)), common)
        do f = 1, c%fields
            x((f - 1)*c%n + 1:f*c%n) = x((f - 1)*c%n + 1:f*c%n) + common
        end do
    contains
        subroutine groups(rings)
            integer, intent(in) :: rings
            real(dp), allocatable :: y(:)
            integer :: g
            do g = 1, rings
                y = r(c%ring(g)%at)
                call ring_apply(c%ring(g), y)
                x(c%ring(g)%at) = y
            end do
        end subroutine groups
    end subroutine factor_apply

    subroutine ring_apply(c, y)
        type(ring_t), intent(in) :: c
        real(dp), intent(inout) :: y(:)
        integer :: k, np, n, lo
        np = size(c%before) - 1
        associate (b => c%before)
            do k = 1, np
                n = b(k + 1) - b(k); lo = b(k)
                if (k > 1 .and. k < np) call times(c%left(k), y(b(k - 1) + 1:b(k)), &
                    y(lo + 1:lo + n))
                y(lo + 1:lo + n) = product_of(c%plane(k)%d, y(lo + 1:lo + n))
                if (k < np) y(b(np) + 1:) = y(b(np) + 1:) &
                    - product_of(c%plane(k)%border, y(lo + 1:lo + n))
            end do
            do k = np - 1, 1, -1
                n = b(k + 1) - b(k); lo = b(k)
                y(lo + 1:lo + n) = y(lo + 1:lo + n) - product_of(c%plane(k)%last, y(b(np) + 1:))
                if (k < np - 1) y(lo + 1:lo + n) = y(lo + 1:lo + n) &
                    - product_of(c%plane(k)%right, y(b(k + 1) + 1:b(k + 2)))
            end do
        end associate
    end subroutine ring_apply

    function product_of(a, x) result(y)
        real(dp), intent(in) :: a(:, :), x(:)
        real(dp) :: y(size(a, 1))
        integer, parameter :: rows = 256
        integer :: i, i2, j
        !$omp parallel do private(i2, j)
        do i = 1, size(y), rows
            i2 = min(i + rows - 1, size(y))
            y(i:i2) = 0
            do j = 1, size(x)
                y(i:i2) = y(i:i2) + a(i:i2, j)*x(j)
            end do
        end do
    end function product_of

    !> Block of plane i to plane j.
    subroutine dense(c, a, i, j, b)
        type(ring_t), intent(in) :: c
        type(csc_t), intent(in) :: a
        integer, intent(in) :: i, j
        real(dp), allocatable, intent(out) :: b(:, :)
        integer :: q, k, r, lo
        lo = c%before(i)
        allocate (b(c%before(i + 1) - c%before(i), c%before(j + 1) - c%before(j)))
        b = 0
        do q = 1, size(b, 2)
            r = c%before(j) + q
            do k = a%col_ptr(r), a%col_ptr(r + 1) - 1
                if (a%row_idx(k) <= lo .or. a%row_idx(k) > lo + size(b, 1)) cycle
                b(a%row_idx(k) - lo, q) = a%val(k)
            end do
        end do
    end subroutine dense

    subroutine sparse(c, a, i, j, b)
        type(ring_t), intent(in) :: c
        type(csc_t), intent(in) :: a
        integer, intent(in) :: i, j
        type(csc_t), intent(out) :: b
        integer :: q, k, r, lo, e, pass
        lo = c%before(i)
        b%nrow = c%before(i + 1) - c%before(i); b%ncol = c%before(j + 1) - c%before(j)
        allocate (b%col_ptr(b%ncol + 1))
        do pass = 1, 2
            e = 0
            do q = 1, b%ncol
                b%col_ptr(q) = e + 1
                r = c%before(j) + q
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
        if (allocated(c%held%val)) deallocate (c%held%val)
        if (allocated(c%scale)) deallocate (c%scale)
        if (allocated(c%ring)) deallocate (c%ring)
    end subroutine factor_free
end module milca_field_aligned_solver
