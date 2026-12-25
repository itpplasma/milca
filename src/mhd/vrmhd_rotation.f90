module milca_vrmhd_rotation
    !! Fields of an invariant section that repeat after a rotation by 2 pi/m about the
    !! axis: the rotated field in coefficients, and a basis of the fields it leaves unchanged.
    !! See docs/vrmhd-cylinder.md#rotational-symmetry.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_vrmhd_section, only: vrmhd_section_t, vrmhd_section_basis
    use fortsparse, only: csc_t, csc_from_triplet, fortsparse_status_t, status_ok
    use fortnum_linalg, only: dense_solve
    implicit none
    private
    public :: vrmhd_rotation, vrmhd_rotation_reduction
    ! Values of rho, v, A, J, Te, Ti among the rows of vrmhd_section_basis
    integer, parameter :: nvalue = 12
contains
    subroutine vrmhd_rotation(op, m, rotation, status)
        !! rotation*u are the coefficients of the field u rotated by 2 pi/m. The mesh has to
        !! map onto itself with the order of the vertices in each triangle, or status is 1.
        type(vrmhd_section_t), intent(in) :: op
        integer, intent(in) :: m
        type(csc_t), intent(out) :: rotation
        integer, intent(out) :: status
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: centre(:, :), weight(:), from(:, :), to(:, :), basis(:, :), gram(:, :), rhs(:, :), &
            local(:, :)
        real(dp), allocatable :: values(:)
        integer, allocatable :: rows(:), cols(:)
        logical, allocatable :: done(:)
        real(dp) :: x(2), y(2), w, c, s, turn(nvalue, nvalue)
        integer :: t, q, i, j, k, l, a, b, image, count, nt, nq, info
        nt = op%fs%mm%topology%n_triangles; nq = op%fs%nq
        c = cos(2*acos(-1.0_dp)/m); s = sin(2*acos(-1.0_dp)/m)
        turn = 0
        do i = 1, nvalue
            turn(i, i) = 1
        end do
        do i = 2, 8, 3
            turn(i:i + 1, i:i + 1) = reshape([c, s, -s, c], [2, 2])
        end do
        allocate (centre(2, nt), basis(36, op%nlocal), from(nvalue*nq, op%nlocal), to(nvalue*nq, op%nlocal), &
            weight(nvalue*nq), done(op%ndof), local(op%nlocal, op%nlocal))
        done = .false.
        do t = 1, nt
            call vrmhd_section_basis(op, t, 1, centre(:, t), w, basis, status)
            if (status /= 0) return
        end do
        count = 0
        allocate (rows(4*op%ndof), cols(4*op%ndof), values(4*op%ndof))
        do t = 1, nt
            if (all(done(op%map(:, t)))) cycle
            y = [c*centre(1, t) - s*centre(2, t), s*centre(1, t) + c*centre(2, t)]
            image = minloc((centre(1, :) - y(1))**2 + (centre(2, :) - y(2))**2, 1)
            do q = 1, nq
                k = nvalue*(q - 1)
                call vrmhd_section_basis(op, t, q, x, w, basis, status)
                if (status /= 0) return
                from(k + 1:k + nvalue, :) = matmul(turn, basis(:nvalue, :))
                y = [c*x(1) - s*x(2), s*x(1) + c*x(2)]
                call vrmhd_section_basis(op, image, q, x, w, basis, status)
                if (status /= 0) return
                to(k + 1:k + nvalue, :) = basis(:nvalue, :)
                weight(k + 1:k + nvalue) = w
                status = 1
                if (maxval(abs(x - y)) > 1.0e-10_dp) return
            end do
            ! Both sides hold the same polynomials, so least squares gives the exact coefficients.
            gram = matmul(transpose(to), spread(weight, 2, op%nlocal)*to)
            rhs = matmul(transpose(to), spread(weight, 2, op%nlocal)*from)
            do i = 1, op%nlocal
                w = sqrt(gram(i, i))
                gram(i, :) = gram(i, :)/w; rhs(i, :) = rhs(i, :)/w
            end do
            call dense_solve(gram, rhs, local, info)
            if (info /= 0) return
            if (maxval(abs(matmul(to, local) - from)) > 1.0e-8_dp*maxval(abs(from))) return
            do j = 1, op%nlocal
                b = op%map(j, t)
                if (done(b)) cycle
                done(b) = .true.
                do l = 1, op%nlocal
                    if (abs(local(l, j)) < 1.0e-8_dp) cycle
                    a = op%map(l, image)
                    count = count + 1
                    if (count > size(rows)) call double(rows, cols, values)
                    rows(count) = a; cols(count) = b; values(count) = local(l, j)
                end do
            end do
        end do
        call csc_from_triplet(op%ndof, op%ndof, rows(:count), cols(:count), values(:count), rotation, st)
        status = merge(0, 1, status_ok(st))
    end subroutine

    subroutine vrmhd_rotation_reduction(op, m, free, reduction, representative, status)
        !! reduction*y are the fields that repeat after a rotation by 2 pi/m and vanish outside
        !! free. y holds the coefficients representative of the field.
        type(vrmhd_section_t), intent(in) :: op
        integer, intent(in) :: m
        logical, intent(in) :: free(:)
        type(csc_t), intent(out) :: reduction
        integer, allocatable, intent(out) :: representative(:)
        integer, intent(out) :: status
        type(csc_t) :: rotation
        type(fortsparse_status_t) :: st
        real(dp), allocatable :: total(:), v(:), values(:)
        integer, allocatable :: rows(:), cols(:), touched(:), now(:)
        logical, allocatable :: done(:)
        integer :: d, k, n, count
        call vrmhd_rotation(op, m, rotation, status)
        if (status /= 0) return
        allocate (total(op%ndof), v(op%ndof), source=0.0_dp)
        allocate (rows(op%ndof), cols(op%ndof), values(op%ndof), representative(op%ndof), done(op%ndof))
        done = .not. free
        n = 0; count = 0
        do d = 1, op%ndof
            if (done(d)) cycle
            done(d) = .true.
            total(d) = 1; now = [d]; v(d) = 1; touched = [d]
            do k = 1, m - 1
                call rotate()
                total(now) = total(now) + v(now)
                touched = [touched, pack(now, now /= d)]
                done(now) = .true.
            end do
            v(now) = 0
            ! On the axis the rotated vectors cancel.
            if (abs(total(d)) > 1.0e-6_dp) then
                n = n + 1
                call unique(touched)
                k = size(touched)
                do while (count + k > size(rows))
                    call double(rows, cols, values)
                end do
                rows(count + 1:count + k) = touched
                cols(count + 1:count + k) = n
                values(count + 1:count + k) = total(touched)/total(d)
                representative(n) = d
                count = count + k
            end if
            total(touched) = 0
        end do
        representative = representative(:n)
        call csc_from_triplet(op%ndof, n, rows(:count), cols(:count), values(:count), reduction, st)
        status = merge(0, 1, status_ok(st))
    contains
        subroutine rotate()
            integer, allocatable :: next(:)
            real(dp), allocatable :: amount(:)
            integer :: i, j
            allocate (next(0), amount(0))
            do i = 1, size(now)
                do j = rotation%col_ptr(now(i)), rotation%col_ptr(now(i) + 1) - 1
                    next = [next, rotation%row_idx(j)]
                    amount = [amount, rotation%val(j)*v(now(i))]
                end do
            end do
            v(now) = 0
            do i = 1, size(next)
                v(next(i)) = v(next(i)) + amount(i)
            end do
            call unique(next)
            now = next
        end subroutine
    end subroutine

    subroutine double(rows, cols, values)
        integer, allocatable, intent(inout) :: rows(:), cols(:)
        real(dp), allocatable, intent(inout) :: values(:)
        rows = [rows, rows]; cols = [cols, cols]; values = [values, values]
    end subroutine

    subroutine unique(list)
        integer, allocatable, intent(inout) :: list(:)
        integer :: i
        list = pack(list, [(all(list(:i - 1) /= list(i)), i=1, size(list))])
    end subroutine
end module milca_vrmhd_rotation
