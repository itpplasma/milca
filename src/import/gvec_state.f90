module milca_gvec_state
    ! A solved GVEC equilibrium (state file *_State_*.dat, GVEC's src/restart/restart.F90)
    ! as flux-coordinate equilibrium. X1 = R, X2 = Z and lambda are B-splines in
    ! rho = sqrt(s) times cos or sin of m theta - n zeta. GVEC's torus chart (hmap 1) is
    ! (R cos zeta, -R sin zeta, Z), so zeta = -phi: n and iota change sign, and lambda and
    ! Phi' in B^phi sqrt(g) = Phi' (1 + lambda_theta) do not.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_linalg, only: dense_solve
    use fortnum_status, only: fortnum_status_t
    use milca_vmec_state, only: vmec_state_set, vmec_state_jet, spline_moments
    use milca_ideal_flux_vmec, only: vmec_flux_t
    implicit none
    private
    public :: gvec_equilibrium_read, is_gvec_state
    real(dp), parameter :: twopi = 2*acos(-1.0_dp), mu0 = 4e-7_dp*acos(-1.0_dp)
    !> Surfaces of the state, equidistant in the toroidal flux.
    integer, parameter :: NS = 401

    type :: field_t
        integer :: nbase, degree, continuity, modes, kind, skip
        integer, allocatable :: mn(:, :)
        real(dp), allocatable :: c(:, :)
    end type field_t
contains
    logical function is_gvec_state(path)
        character(*), intent(in) :: path
        character(17) :: line
        integer :: unit, ios
        is_gvec_state = .false.
        open (newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        read (unit, '(a)', iostat=ios) line
        close (unit)
        is_gvec_state = ios == 0 .and. line == '## MHD3D Solution'
    end function is_gvec_state

    subroutine gvec_equilibrium_read(path, r0, eq, status, reason)
        !! r0 = 0: the mean major radius of the axis.
        character(*), intent(in) :: path
        real(dp), intent(in) :: r0
        type(vmec_flux_t), intent(out) :: eq
        integer, intent(out) :: status
        character(*), intent(out) :: reason
        type(field_t) :: x1, x2, la
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: info
        real(dp), allocatable :: breaks(:), points(:, :), collocation(:, :), basis(:, :), &
            xm(:), xn(:), c(:, :)
        real(dp), dimension(NS) :: iota, pressure
        real(dp) :: s(NS)
        integer, allocatable :: mn(:, :), odd(:)
        integer :: unit, elements, grid, nfp, rest(3), hmap, j, k
        reason = 'cannot read GVEC state '//path
        open (newunit=unit, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        read (unit, *, iostat=status)
        if (status == 0) read (unit, *, iostat=status)
        if (status == 0) read (unit, *, iostat=status)
        if (status == 0) read (unit, *, iostat=status) elements, grid
        if (status /= 0) return
        status = 1
        if (elements < 1) return
        allocate (breaks(elements + 1))
        read (unit, *, iostat=status)
        if (status == 0) read (unit, *, iostat=status) breaks
        if (status == 0) read (unit, *, iostat=status)
        if (status == 0) read (unit, *, iostat=status) nfp, rest, hmap
        if (status == 0) call head(x1)
        if (status == 0) call head(x2)
        if (status == 0) call head(la)
        if (status == 0) call body(x1)
        if (status == 0) call body(x2)
        if (status == 0) call body(la)
        if (status /= 0) return
        allocate (points(5, x1%nbase))
        read (unit, *, iostat=status)
        if (status == 0) read (unit, *, iostat=status) points
        close (unit)
        if (status /= 0) return
        status = 1
        if (hmap /= 1) then
            reason = 'GVEC state: only the torus chart (which_hmap = 1) is supported'; return
        end if
        if (any([x1%continuity - x1%degree, x2%continuity - x2%degree, &
            la%continuity - la%degree] /= -1)) then
            reason = 'GVEC state: the continuity must be one below the spline degree'; return
        end if
        ! One table of harmonics for the three fields.
        mn = x1%mn
        call add_modes(mn, x2%mn)
        call add_modes(mn, la%mn)
        xm = real(mn(1, :), dp); xn = -real(mn(2, :), dp)
        ! Without stellarator symmetry the second half holds sin in R and -cos in Z and
        ! lambda (vmec_state_t).
        odd = 0*mn(1, :)
        if (any([x1%kind, x2%kind, la%kind] /= [2, 1, 1])) then
            xm = [xm, xm]; xn = [xn, xn]; odd = [odd, odd + 1]
        end if
        s = [((j - 1.0_dp)/(NS - 1), j=1, NS)]
        block
            real(dp), dimension(size(xm), NS) :: r, z, lam
            r = 0; z = 0; lam = 0
            do j = 1, NS
                call place(x1, sqrt(s(j)), 1, r(:, j))
                call place(x2, sqrt(s(j)), 0, z(:, j))
                if (j > 1) call place(la, sqrt(s(j) - s(2)/2), 0, lam(:, j))
            end do
            ! signgs = -1 as in vmec_flux_read.
            call vmec_state_set(eq%state, nfp, xm, xn, r, z, lam, -twopi*points(2, x1%nbase), &
                odd)
        end block
        ! iota and p are given at the interpolation points of the X1 splines.
        call start(x1%degree)
        allocate (collocation(x1%nbase, x1%nbase), basis(0:0, x1%nbase))
        do k = 1, x1%nbase
            call bspline_eval_deriv(ws, points(1, k), 0, basis, info)
            collocation(k, :) = basis(0, :)
        end do
        allocate (c(x1%nbase, 2))
        call dense_solve(collocation, transpose(points(4:5, :)), c, status)
        if (status /= 0) then
            reason = 'GVEC state: profiles'; return
        end if
        do j = 1, NS
            call bspline_eval_deriv(ws, sqrt(s(j)), 0, basis, info)
            iota(j) = -dot_product(basis(0, :), c(:, 1))
            pressure(j) = dot_product(basis(0, :), c(:, 2))
        end do
        eq%phis = points(2, x1%nbase)
        eq%r0 = r0
        if (.not. r0 > 0) eq%r0 = sum(eq%state%gr(:, 1), mask=nint(xm) == 0 .and. nint(xn) == 0 .and. odd == 0)
        eq%b0 = abs(edge_current(eq, iota(NS)))/eq%r0
        if (.not. eq%b0 > 0) then
            status = 1; reason = 'vanishing poloidal-current function'; return
        end if
        eq%phis = eq%phis/eq%b0
        eq%state%iotaf = iota; eq%iota = reshape(iota, [1, NS])
        eq%state%presf = pressure; eq%pres = reshape(mu0*pressure/eq%b0**2, [1, NS])
        allocate (eq%iota_m(1, NS), eq%pres_m(1, NS))
        call spline_moments(eq%state%sf, eq%iota(1, :), eq%iota_m(1, :))
        call spline_moments(eq%state%sf, eq%pres(1, :), eq%pres_m(1, :))
        status = 0
    contains
        subroutine head(field)
            type(field_t), intent(out) :: field
            read (unit, *, iostat=status)
            if (status == 0) read (unit, *, iostat=status) field%nbase, field%degree, &
                field%continuity, field%modes, field%kind, field%skip
            if (status /= 0) return
            if (field%nbase < 1 .or. field%modes < 1) then
                status = 1; return
            end if
            allocate (field%mn(2, field%modes), field%c(field%nbase, field%modes))
        end subroutine head

        subroutine body(field)
            type(field_t), intent(inout) :: field
            integer :: i
            read (unit, *, iostat=status)
            do i = 1, field%modes
                if (status == 0) read (unit, *, iostat=status) field%mn(:, i), field%c(:, i)
            end do
        end subroutine body

        subroutine start(degree)
            integer, intent(in) :: degree
            call bspline_init(ws, degree + 1, elements + 1, info)
            call bspline_set_knots(ws, breaks, info)
        end subroutine start

        subroutine place(field, rho, other, row)
            ! The coefficients of the field at rho into its rows of the table. other: odd of
            ! the sine modes, 1 for R and 0 for Z and lambda.
            type(field_t), intent(in) :: field
            real(dp), intent(in) :: rho
            integer, intent(in) :: other
            real(dp), intent(inout) :: row(:)
            real(dp) :: b(0:0, field%nbase)
            integer :: i, at, sines
            ! GVEC lists the sine modes, never (0, 0), before the cosine modes.
            sines = merge(field%modes, 0, field%kind == 1)
            if (field%kind == 3) sines = (field%modes - 1 + field%skip)/2
            call start(field%degree)
            call bspline_eval_deriv(ws, rho, 0, b, info)
            do i = 1, field%modes
                at = findloc(mn(1, :) == field%mn(1, i) .and. mn(2, :) == field%mn(2, i), .true., 1)
                if (merge(other, 1 - other, i <= sines) == 0) then
                    row(at) = dot_product(b(0, :), field%c(:, i))
                else
                    row(size(mn, 2) + at) = merge(1, -1, other == 1)*dot_product(b(0, :), &
                        field%c(:, i))
                end if
            end do
        end subroutine place
    end subroutine gvec_equilibrium_read

    subroutine add_modes(mn, more)
        integer, allocatable, intent(inout) :: mn(:, :)
        integer, intent(in) :: more(:, :)
        integer :: i
        do i = 1, size(more, 2)
            if (any(mn(1, :) == more(1, i) .and. mn(2, :) == more(2, i))) cycle
            mn = reshape([mn, more(:, i)], [2, size(mn, 2) + 1])
        end do
    end subroutine add_modes

    real(dp) function edge_current(eq, iota)
        ! Mean covariant B_phi [T m] on the edge.
        type(vmec_flux_t), intent(in) :: eq
        real(dp), intent(in) :: iota
        real(dp) :: r(10), z(10), l(10), jac
        integer :: nt, np, i, j
        nt = 4*maxval(eq%state%m) + 2
        np = 4*nint(maxval(abs(eq%state%xn))/eq%state%nfp) + 2
        edge_current = 0
        do j = 0, np - 1
            do i = 0, nt - 1
                call vmec_state_jet(eq%state, 1.0_dp, twopi*i/nt, twopi*j/(np*eq%state%nfp), &
                    r, z, l)
                jac = r(1)*(r(3)*z(2) - r(2)*z(3))
                edge_current = edge_current + 2*eq%phis/jac/(nt*np)*( &
                    (iota - l(4))*(r(3)*r(4) + z(3)*z(4)) &
                    + (1 + l(3))*(r(1)**2 + r(4)**2 + z(4)**2))
            end do
        end do
    end function edge_current
end module milca_gvec_state
