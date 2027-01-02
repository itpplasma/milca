!> Bounce-averaged equation of trapped particles in the wells of a 3D Boozer
!! surface with binormal drift (P1h stage A2, docs/alfven.md), at one speed:
!!   (b + e tau) d_alpha g + nu d_lambda(lambda I d_lambda g) = -d,
!! with d = <s_dot> tau, b = <alpha_dot> tau of the magnetic drift and tau
!! the bounce time, all per m v^2/(2 Z e) and per v (milca_orbit_wells), e the
!! E x B rate Phi'/psi' in the same units, I = int B^-1 sqrt(1 - lambda B) dl
!! and g = 0 at lambda_c = 1/B_max.
!! The lines are consecutive period segments of one field line, labelled by
!! the poloidal angle alpha where they cross phi_B = phi_cut; a segment owns the
!! well trees whose top well has its centre in it. Finite volumes in lambda on the well tree conserve the collisional
!! flux where wells merge; alpha derivatives are centred finite volumes along
!! the chain of each well family (family_chains).
module milca_wells_kinetic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use fortsparse, only: csc_t, csc_from_triplet, &
        sparse_solver_t, sparse_factor, sparse_solve, sparse_destroy, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_LU_SUPERNODAL, &
        fortsparse_status_t, FORTSPARSE_OK
    use milca_boozer_file, only: boozer_surface_t, boozer_frame_t, boozer_frame
    use milca_orbit_wells, only: well_t, orbit_line_t, orbit_line, orbit_wells_find, &
        orbit_well_integrals
    implicit none
    private
    public :: wells_cell_t, wells_grid_t, wells_grid_build, wells_bounce_solve, &
        wells_onu_reference
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    !> Near omnigeneity the binormal rate is alpha-independent at leading order
    !> (Calvo et al. 2017): with level_rate the advection uses its average
    !> over each level, which keeps it exactly skew.
    logical, public :: level_rate = .false.

    !> One well at one level: its centre phi_c, the integrals d, b, tau,
    !> I and the closed-form H = int_lambda^bottom d dlambda'.
    type :: wells_cell_t
        integer :: line = 0, level = 0, parent = 0
        !> neighbours along the family at fixed level towards +alpha and
        !> -alpha, and the alpha distances to them
        integer :: next_p = 0, next_m = 0
        real(dp) :: da_p = 0, da_m = 0
        real(dp) :: phi_c = 0, theta_a = 0, theta_b = 0
        real(dp) :: d = 0, b = 0, tau = 0, ri = 0, h = 0
    end type

    type :: wells_grid_t
        integer :: n_alpha = 0, n_lambda = 0
        real(dp) :: phi_cut = 0, period = 0, lambda_c = 0, lambda_max = 0
        !> alpha measure of each line: half the gaps to its neighbours on the circle
        real(dp), allocatable :: alpha(:), weight(:), lambda(:), dlambda(:)
        type(wells_cell_t), allocatable :: cell(:)
        !> links beyond the one-to-one chains, where wells merge or split
        !> along alpha: xsrc(e) -> xdst(e) towards +alpha
        integer, allocatable :: xsrc(:), xdst(:)
        !> 1/iota
        real(dp) :: q = 0
    end type
contains
    !> n_alpha consecutive period segments of the field line through
    !> (theta, phi_B) = (0, phi_cut), alpha_i = (i - 1) iota P mod 2 pi, and
    !> n_lambda cell-centred levels
    !> uniform in lambda between 1/B_max and 1/B_min of the surface.
    subroutine wells_grid_build(surf, phi_cut, n_alpha, n_lambda, n_gauss, grid, status)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi_cut
        integer, intent(in) :: n_alpha, n_lambda, n_gauss
        type(wells_grid_t), intent(out) :: grid
        integer, intent(out) :: status
        type :: line_t
            type(wells_cell_t), allocatable :: cell(:)
        end type
        type(line_t), allocatable :: lines(:)
        type(boozer_frame_t) :: fr
        real(dp) :: q, bmin, bmax, span, lo, hi, b
        integer :: i, j, n, nper, na
        status = 1
        if (n_alpha < 3 .or. n_lambda < 2 .or. surf%iota == 0) return
        q = 1/surf%iota
        nper = max(1, surf%nper)
        na = n_alpha
        grid%n_alpha = na; grid%n_lambda = n_lambda
        grid%phi_cut = phi_cut; grid%period = 2*pi/nper
        bmin = huge(1.0_dp); bmax = 0
        do j = 0, 255
            do i = 0, 255
                fr = boozer_frame(surf, 2*pi*i/256, grid%period*j/256)
                b = fr%bmod
                bmin = min(bmin, b); bmax = max(bmax, b)
            end do
        end do
        grid%lambda_c = 1/bmax; grid%lambda_max = 1/bmin
        allocate (grid%alpha(na), grid%lambda(n_lambda), grid%dlambda(n_lambda))
        ! Consecutive period segments of one field line: they partition the
        ! line, so each well has exactly one owner.
        grid%alpha = [(modulo((i - 1)*surf%iota*grid%period, 2*pi), i=1, na)]
        allocate (grid%weight(na))
        do i = 1, na
            lo = 2*pi; hi = 2*pi
            do j = 1, na
                if (j == i) cycle
                b = modulo(grid%alpha(j) - grid%alpha(i), 2*pi)
                hi = min(hi, b); lo = min(lo, 2*pi - b)
            end do
            grid%weight(i) = (lo + hi)/2
        end do
        ! A line that closes within the segments (rational iota) samples the
        ! surface twice; the surface then needs more than one line.
        if (minval(grid%weight) < 1e-3_dp*pi/na) return
        grid%dlambda = (grid%lambda_max - grid%lambda_c)/n_lambda
        grid%lambda = [(grid%lambda_c + (j - 0.5_dp)*grid%dlambda(1), j=1, n_lambda)]
        ! A well inside a well of the level above joins that well's tree, or
        ! is left to the segment that owns it; a well without one starts a
        ! tree, with g = 0 above it as for passing particles, and belongs to
        ! this segment if its centre lies in the cut period. Five periods of
        ! line hold the trees.
        span = abs(grid%period*surf%iota)
        allocate (lines(na))
        !$omp parallel do schedule(dynamic)
        do i = 1, na
            call line_cells(i, lines(i)%cell)
        end do
        !$omp end parallel do
        n = sum([(size(lines(i)%cell), i=1, na)])
        allocate (grid%cell(n))
        n = 0
        do i = 1, na
            associate (c => lines(i)%cell)
                where (c%parent > 0) c%parent = c%parent + n
                grid%cell(n + 1:n + size(c)) = c
                n = n + size(c)
            end associate
        end do
        grid%q = q
        call family_chains(grid)
        status = 0
    contains
        !> The wells of line i on all levels, parents counted within the line.
        subroutine line_cells(i, cell)
            integer, intent(in) :: i
            type(wells_cell_t), allocatable, intent(out) :: cell(:)
            type(wells_cell_t), allocatable :: tmp(:)
            type(wells_cell_t) :: c
            type(well_t), allocatable :: wells(:)
            type(orbit_line_t) :: line
            integer, allocatable :: owner(:), prev_cell(:)
            real(dp), allocatable :: prev_a(:), prev_b(:)
            real(dp) :: phi0, lo, hi
            integer :: j, k, j2, n, nprev, cap
            logical :: inside
            cap = 64
            allocate (tmp(cap))
            n = 0
            phi0 = phi_cut - q*grid%alpha(i)
            lo = grid%alpha(i) - 2*span; hi = grid%alpha(i) + 3*span
            call orbit_line(surf, phi0, lo, hi, 512, line)
            nprev = 0
            do j = 1, n_lambda
                call orbit_wells_find(line, grid%lambda(j), wells)
                allocate (owner(size(wells)))
                owner = 0
                do k = 1, size(wells)
                    c = wells_cell_t()
                    c%phi_c = phi0 + q*(wells(k)%theta_a + wells(k)%theta_b)/2
                    ! Wells longer than two periods count as passing: every
                    ! well kept is then seen whole from the segment of its
                    ! children, so all segments agree on the trees.
                    if (abs(q)*(wells(k)%theta_b - wells(k)%theta_a) > 2*grid%period) cycle
                    ! the well above that contains this one decides the tree
                    inside = .false.
                    do j2 = 1, nprev
                        if (wells(k)%theta_a >= prev_a(j2) - 1e-12_dp .and. &
                            wells(k)%theta_b <= prev_b(j2) + 1e-12_dp) then
                            inside = .true.; c%parent = prev_cell(j2)
                        end if
                    end do
                    if (inside .and. c%parent == 0) cycle
                    ! Symmetric wells centre on the cut: the tolerance gives
                    ! them to the segment that starts there, despite rounding.
                    if (.not. inside .and. (c%phi_c < phi_cut - 1e-9_dp*grid%period .or. &
                        c%phi_c >= phi_cut + grid%period - 1e-9_dp*grid%period)) cycle
                    call orbit_well_integrals(surf, line, grid%lambda(j), n_gauss, wells(k))
                    c%line = i; c%level = j
                    c%theta_a = wells(k)%theta_a; c%theta_b = wells(k)%theta_b
                    c%tau = wells(k)%tau_hat; c%d = wells(k)%drift_hat
                    ! shear term from the cut plane: -iota' S (phi - phi_cut)
                    c%b = wells(k)%binormal_hat + surf%diota_ds*phi_cut*wells(k)%drift_hat
                    call collision_and_h(surf, phi0, grid%lambda(j), n_gauss, c)
                    n = n + 1
                    if (n > cap) then
                        cap = 2*cap
                        tmp = [tmp, [(wells_cell_t(), j2=1, cap - size(tmp))]]
                    end if
                    tmp(n) = c
                    owner(k) = n
                end do
                ! every well of this level, also those of other trees, for the
                ! containment test of the next level
                prev_a = pack(wells%theta_a, abs(q)*(wells%theta_b - wells%theta_a) <= 2*grid%period)
                prev_b = pack(wells%theta_b, abs(q)*(wells%theta_b - wells%theta_a) <= 2*grid%period)
                prev_cell = pack(owner, abs(q)*(wells%theta_b - wells%theta_a) <= 2*grid%period)
                nprev = size(prev_a)
                deallocate (owner)
            end do
            cell = tmp(1:n)
        end subroutine line_cells
    end subroutine wells_grid_build

    !> Continuation of every well towards +alpha. The lines are consecutive
    !> period segments of one field line, so the alpha neighbour of segment i
    !> is the next segment in sorted alpha, and a well that crosses the cut
    !> continues in that segment's neighbours along the line, at phi -/+ P.
    !> Each physical well is a candidate exactly once; sources and candidates
    !> pair in order of position along the line, one to one.
    subroutine family_chains(grid)
        type(wells_grid_t), intent(inout) :: grid
        integer, allocatable :: order(:), cline(:), cand(:), src(:), xs(:), xd(:)
        integer, allocatable :: start(:), list(:), fill(:)
        real(dp), allocatable :: cphi(:), pc(:)
        integer :: na, n, p, i, s, j, k, m, sh, q
        real(dp) :: gap, tol, d
        na = grid%n_alpha
        n = size(grid%cell)
        ! canonical representation: the segment whose period holds the centre
        allocate (cline(n), cphi(n))
        do k = 1, n
            m = floor((grid%cell(k)%phi_c - grid%phi_cut)/grid%period)
            cline(k) = grid%cell(k)%line + m
            cphi(k) = grid%cell(k)%phi_c - m*grid%period
        end do
        ! list(start(b) + 1:start(b + 1)): the wells of line and level b = slot,
        ! in ascending order, with the lines 0 and na + 1 beyond the segments
        allocate (start((na + 2)*grid%n_lambda + 1), source=0)
        allocate (list(n))
        do k = 1, n
            if (cline(k) < 0 .or. cline(k) > na + 1) cycle
            m = slot(cline(k), grid%cell(k)%level)
            start(m + 1) = start(m + 1) + 1
        end do
        do m = 1, (na + 2)*grid%n_lambda
            start(m + 1) = start(m + 1) + start(m)
        end do
        fill = start
        do k = 1, n
            if (cline(k) < 0 .or. cline(k) > na + 1) cycle
            m = slot(cline(k), grid%cell(k)%level)
            fill(m) = fill(m) + 1
            list(fill(m)) = k
        end do
        allocate (xs(0), xd(0))
        order = sort_index(grid%alpha)
        tol = grid%period/2
        do p = 1, na
            i = order(p)
            s = order(modulo(p, na) + 1)
            gap = modulo(grid%alpha(s) - grid%alpha(i), 2*pi)
            do j = 1, grid%n_lambda
                src = list(start(slot(i, j)) + 1:start(slot(i, j) + 1))
                if (size(src) == 0) cycle
                allocate (cand(0), pc(0))
                do sh = -1, 1
                    m = slot(s + sh, j)
                    cand = [cand, list(start(m) + 1:start(m + 1))]
                    pc = [pc, cphi(list(start(m) + 1:start(m + 1))) + sh*grid%period]
                end do
                do k = 1, size(src)
                    m = 0; d = tol
                    do q = 1, size(cand)
                        if (grid%cell(cand(q))%next_m /= 0) cycle
                        if (abs(pc(q) - cphi(src(k))) < d) then
                            d = abs(pc(q) - cphi(src(k))); m = q
                        end if
                    end do
                    if (m == 0) cycle
                    grid%cell(src(k))%next_p = cand(m); grid%cell(src(k))%da_p = gap
                    grid%cell(cand(m))%next_m = src(k); grid%cell(cand(m))%da_m = gap
                end do
                ! A chain end continues into the neighbouring well that holds
                ! its centre: two wells merge into it, or it splits into two.
                do k = 1, size(src)
                    do q = 1, size(cand)
                        d = abs(pc(q) - cphi(src(k)))
                        if (grid%cell(src(k))%next_p == 0 .and. d <= half(cand(q))) then
                            xs = [xs, src(k)]; xd = [xd, cand(q)]
                        else if (grid%cell(cand(q))%next_m == 0 .and. d <= half(src(k))) then
                            xs = [xs, src(k)]; xd = [xd, cand(q)]
                        end if
                    end do
                end do
                deallocate (cand, pc)
            end do
        end do
        grid%xsrc = xs; grid%xdst = xd
    contains
        integer function slot(line, level)
            integer, intent(in) :: line, level
            slot = line*grid%n_lambda + level
        end function slot

        !> half the toroidal extent of well k
        real(dp) function half(k)
            integer, intent(in) :: k
            half = abs(grid%q)*(grid%cell(k)%theta_b - grid%cell(k)%theta_a)/2
        end function half
    end subroutine family_chains

    !> Indices that sort x ascending (insertion sort, n small).
    function sort_index(x) result(idx)
        real(dp), intent(in) :: x(:)
        integer :: idx(size(x)), i, j, t
        idx = [(i, i=1, size(x))]
        do i = 2, size(x)
            t = idx(i); j = i - 1
            do while (j >= 1)
                if (x(idx(j)) <= x(t)) exit
                idx(j + 1) = idx(j); j = j - 1
            end do
            idx(j + 1) = t
        end do
    end function sort_index

    !> I = int B^-1 sqrt(w) dl and H = -(4 (G + iota I)/(3 psi')) int dphi
    !> k sqrt(w) (4 - lambda B)/B^3, w = 1 - lambda B, in the units of d.
    subroutine collision_and_h(surf, phi0, lam, n_gauss, c)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: phi0, lam
        integer, intent(in) :: n_gauss
        type(wells_cell_t), intent(inout) :: c
        real(dp), allocatable :: x(:), w(:)
        type(boozer_frame_t) :: fr
        real(dp) :: q, ctr, half, th, dphi, root, kg, gi
        integer :: n, i
        q = 1/surf%iota
        gi = surf%g_cov + surf%iota*surf%i_cov
        ctr = (c%theta_a + c%theta_b)/2; half = (c%theta_b - c%theta_a)/2
        n = max(16, ceiling(n_gauss*2*half/pi))
        allocate (x(n), w(n))
        call gauss_legendre(n, x, w)
        c%ri = 0; c%h = 0
        do i = 1, n
            th = ctr + half*sin(x(i)*pi/2)
            dphi = abs(q)*half*cos(x(i)*pi/2)*w(i)*pi/2
            fr = boozer_frame(surf, th, phi0 + q*th)
            root = sqrt(max(0.0_dp, 1 - lam*fr%bmod))
            kg = (surf%g_cov*fr%bmod_t - surf%i_cov*fr%bmod_p)/gi
            c%ri = c%ri + dphi*abs(gi)*root/fr%bmod**2
            c%h = c%h + dphi*kg*root*(4 - lam*fr%bmod)/fr%bmod**3
        end do
        c%h = -4*gi/(3*surf%psi_prime)*c%h
    end subroutine collision_and_h

    !> Solve for g and return the line-averaged flux F = <sum d g dlambda>_alpha.
    !> e is the E x B rate, nu the scaled collision frequency, magnetic = .false.
    !> drops the magnetic binormal drift.
    subroutine wells_bounce_solve(grid, e, nu, magnetic, flux, status, g)
        type(wells_grid_t), intent(in) :: grid
        real(dp), intent(in) :: e, nu
        logical, intent(in) :: magnetic
        real(dp), intent(out) :: flux
        integer, intent(out) :: status
        real(dp), intent(out), optional, allocatable :: g(:)
        type(csc_t) :: a
        type(fortsparse_status_t) :: st
        integer, allocatable :: rows(:), cols(:)
        real(dp), allocatable :: vals(:), rhs(:), x(:)
        real(dp), allocatable :: wa(:), rate(:), rsum(:), wsum(:)
        real(dp) :: dl, face, rf
        integer, allocatable :: nout(:), nin(:)
        integer :: n, k, nt, nb, ie
        status = 1; flux = 0
        n = size(grid%cell)
        if (n < 1) return
        allocate (rows(8*n), cols(8*n), vals(8*n), rhs(n), x(n))
        nt = 0
        ! alpha measure of each cell along its family chain
        allocate (wa(n), rate(n), nout(n), nin(n))
        nout = merge(1, 0, grid%cell%next_p /= 0); nin = merge(1, 0, grid%cell%next_m /= 0)
        do ie = 1, size(grid%xsrc)
            nout(grid%xsrc(ie)) = nout(grid%xsrc(ie)) + 1
            nin(grid%xdst(ie)) = nin(grid%xdst(ie)) + 1
        end do
        do k = 1, n
            associate (c => grid%cell(k))
                wa(k) = grid%weight(c%line)
                rate(k) = e*c%tau
                if (magnetic) rate(k) = rate(k) + c%b
            end associate
        end do
        if (level_rate) then
            allocate (rsum(grid%n_lambda), wsum(grid%n_lambda))
            rsum = 0; wsum = 0
            do k = 1, n
                rsum(grid%cell(k)%level) = rsum(grid%cell(k)%level) + wa(k)*rate(k)
                wsum(grid%cell(k)%level) = wsum(grid%cell(k)%level) + wa(k)
            end do
            do k = 1, n
                rate(k) = rsum(grid%cell(k)%level)/wsum(grid%cell(k)%level)
            end do
        end if
        do k = 1, n
            associate (c => grid%cell(k))
                dl = grid%dlambda(c%level)
                rhs(k) = -c%d*dl*wa(k)
                ! collisional flux through the upper face (towards lambda_c)
                if (c%parent > 0) then
                    face = (grid%lambda(c%level) - dl/2)*(c%ri + grid%cell(c%parent)%ri)/2 &
                        *wa(k)/dl
                    call add(k, k, -nu*face)
                    call add(k, c%parent, nu*face)
                    call add(c%parent, c%parent, -nu*face)
                    call add(c%parent, k, nu*face)
                else
                    face = (grid%lambda(c%level) - dl/2)*c%ri*wa(k)/(dl/2)
                    call add(k, k, -nu*face)
                end if
                ! Centred differences of the advective R d_alpha g along the
                ! links: exactly skew, so the flux comes from collisions and
                ! the outflow ends only.
                ! A chain end absorbs where the drift leaves it (g = 0 beyond)
                ! and is free where it enters, the upwind closure.
                if ((nout(k) == 0 .and. rate(k) > 0) .or. (nin(k) == 0 .and. rate(k) < 0)) &
                    call add(k, k, -abs(rate(k))*dl)
                nb = c%next_p
                if (nb > 0) then
                    rf = (rate(k) + rate(nb))/2
                    call add(k, nb, rf*dl/2); call add(nb, k, -rf*dl/2)
                end if
            end associate
        end do
        ! Merge and split links carry the rate of the smaller well, whose
        ! particles cross between the two.
        do ie = 1, size(grid%xsrc)
            k = grid%xsrc(ie); nb = grid%xdst(ie)
            rf = merge(rate(k), rate(nb), grid%cell(k)%tau < grid%cell(nb)%tau)
            dl = grid%dlambda(grid%cell(k)%level)
            call add(k, nb, rf*dl/2); call add(nb, k, -rf*dl/2)
        end do
        call csc_from_triplet(n, n, rows(:nt), cols(:nt), vals(:nt), a, st)
        if (st%code /= FORTSPARSE_OK) return
        ! The symmetric part of -a, collisions and absorbing ends, is positive
        ! definite: FortSparse then pivots on the diagonal.
        block
            type(sparse_solver_t) :: solver
            solver%backend_id = FORTSPARSE_BACKEND_NATIVE
            solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
            call sparse_factor(solver, a, st)
            if (st%code == FORTSPARSE_OK) call sparse_solve(solver, rhs, x, st)
            call sparse_destroy(solver)
        end block
        if (st%code /= FORTSPARSE_OK) return
        do k = 1, n
            flux = flux + wa(k)*grid%cell(k)%d*x(k)*grid%dlambda(grid%cell(k)%level)
        end do
        flux = flux/(2*pi)
        if (present(g)) g = x
        status = 0
    contains
        subroutine add(i, j, v)
            integer, intent(in) :: i, j
            real(dp), intent(in) :: v
            if (nt + 1 > size(rows)) then
                rows = [rows, rows]; cols = [cols, cols]; vals = [vals, vals]
            end if
            nt = nt + 1
            rows(nt) = i; cols(nt) = j; vals(nt) = v
        end subroutine add


    end subroutine wells_bounce_solve

    !> nu F in the limit nu -> infinity, <sum int H^2/(lambda I) dlambda>_alpha,
    !> from the closed-form H on the same levels.
    real(dp) function wells_onu_reference(grid) result(r)
        type(wells_grid_t), intent(in) :: grid
        integer :: k
        r = 0
        do k = 1, size(grid%cell)
            associate (c => grid%cell(k))
                if (c%ri > 0) r = r + grid%weight(c%line)*c%h**2/(grid%lambda(c%level)*c%ri) &
                    *grid%dlambda(c%level)
            end associate
        end do
        r = r/(2*pi)
    end function wells_onu_reference
end module milca_wells_kinetic
