!> Reader of the GS2/GX eik.out flux-tube geometry file: a header with
!! ntgrid, nperiod, ntheta, drhodpsi, rmaj, shat, kxfac and q, then the
!! blocks (gbdrift, gradpar, grho, theta), (cvdrift, gds2, bmag, theta),
!! (gds21, gds22, theta) and (cvdrift0, gbdrift0, theta) on 2 ntgrid + 1
!! equal-arc theta points. The values are those of the file, without GX's
!! factor 1/2 on the drifts.
module milca_gk_eik
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: gk_eik_t, gk_eik_read, gk_eik_derivative

    type :: gk_eik_t
        real(dp), allocatable :: theta(:), gbdrift(:), gradpar(:), grho(:), cvdrift(:), gds2(:), bmag(:), &
            gds21(:), gds22(:), cvdrift0(:), gbdrift0(:)
        real(dp) :: shat = 0, kxfac = 1, q = 0
    end type
contains
    !> status 0 on success, 1 if the file cannot be read.
    subroutine gk_eik_read(path, e, status)
        character(*), intent(in) :: path
        type(gk_eik_t), intent(out) :: e
        integer, intent(out) :: status
        character(512) :: line
        real(dp) :: drhodpsi, rmaj
        integer :: u, n, k, ntgrid, nper, ntheta, ios
        status = 1
        open (newunit=u, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        read (u, '(a)', iostat=ios) line
        if (ios == 0) read (u, *, iostat=ios) ntgrid, nper, ntheta, drhodpsi, rmaj, e%shat, e%kxfac, e%q
        if (ios /= 0) then
            close (u); return
        end if
        n = 2*ntgrid + 1
        allocate (e%theta(n), e%gbdrift(n), e%gradpar(n), e%grho(n), e%cvdrift(n), e%gds2(n), e%bmag(n), &
            e%gds21(n), e%gds22(n), e%cvdrift0(n), e%gbdrift0(n))
        read (u, '(a)', iostat=ios) line
        do k = 1, n
            if (ios == 0) read (u, *, iostat=ios) e%gbdrift(k), e%gradpar(k), e%grho(k), e%theta(k)
        end do
        if (ios == 0) read (u, '(a)', iostat=ios) line
        do k = 1, n
            if (ios == 0) read (u, *, iostat=ios) e%cvdrift(k), e%gds2(k), e%bmag(k)
        end do
        if (ios == 0) read (u, '(a)', iostat=ios) line
        do k = 1, n
            if (ios == 0) read (u, *, iostat=ios) e%gds21(k), e%gds22(k)
        end do
        if (ios == 0) read (u, '(a)', iostat=ios) line
        do k = 1, n
            if (ios == 0) read (u, *, iostat=ios) e%cvdrift0(k), e%gbdrift0(k)
        end do
        close (u)
        if (ios == 0) status = 0
    end subroutine gk_eik_read

    !> df/dx on the uniform points x: fourth-order central differences,
    !> one-sided at the ends.
    function gk_eik_derivative(x, f) result(d)
        real(dp), intent(in) :: x(:), f(:)
        real(dp) :: d(size(x)), h
        integer :: i, m
        m = size(x); h = x(2) - x(1)
        do i = 1, m
            if (i > 2 .and. i < m - 1) then
                d(i) = (f(i - 2) - 8*f(i - 1) + 8*f(i + 1) - f(i + 2))/(12*h)
            else if (i <= 2) then
                d(i) = (-25*f(i) + 48*f(i + 1) - 36*f(i + 2) + 16*f(i + 3) - 3*f(i + 4))/(12*h)
            else
                d(i) = (25*f(i) - 48*f(i - 1) + 36*f(i - 2) - 16*f(i - 3) + 3*f(i - 4))/(12*h)
            end if
        end do
    end function gk_eik_derivative
end module milca_gk_eik
