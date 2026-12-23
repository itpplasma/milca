module milca_wall_surface
    ! Conducting wall from a text file: one harmonic per line,
    !   m n rbc zbs [rbs zbc]
    ! in metres, R = sum rbc cos(a) + rbs sin(a), Z = sum zbs sin(a) + zbc cos(a) with
    ! a = m theta - n N_P phi as in a VMEC input. # starts a comment.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: wall_surface_read
contains
    subroutine wall_surface_read(path, nfp, nt, np, points, reason)
        ! points(3, nt*np) in metres on uniform theta and phi of one period, theta
        ! first. reason is empty on success.
        character(*), intent(in) :: path
        integer, intent(in) :: nfp, nt, np
        real(dp), allocatable, intent(out) :: points(:, :)
        character(:), allocatable, intent(out) :: reason
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        character(256) :: line
        real(dp) :: c(4), a, phi, r(nt*np), z(nt*np)
        integer :: unit, ios, m, n, i, j, k, harmonics
        reason = 'cannot read '//path
        open (newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        r = 0; z = 0; harmonics = 0
        do
            read (unit, '(a)', iostat=ios) line
            if (is_iostat_end(ios)) exit
            if (ios /= 0) return
            i = index(line, '#')
            if (i > 0) line(i:) = ''
            if (len_trim(line) == 0) cycle
            ! missing trailing coefficients are zero
            c = 0
            read (line, *, iostat=ios) m, n, c
            if (ios /= 0) then
                c = 0
                read (line, *, iostat=ios) m, n, c(:2)
            end if
            if (ios /= 0 .or. m < 0) then
                reason = 'wall file, not a line m n rbc zbs [rbs zbc]: '//trim(line)
                close (unit)
                return
            end if
            harmonics = harmonics + 1
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    a = twopi*(m*(i - 1)/real(nt, dp) - n*(j - 1)/real(np, dp))
                    r(k) = r(k) + c(1)*cos(a) + c(3)*sin(a)
                    z(k) = z(k) + c(2)*sin(a) + c(4)*cos(a)
                end do
            end do
        end do
        close (unit)
        if (harmonics == 0 .or. .not. minval(r) > 0) then
            reason = 'wall file without a surface at R > 0: '//path
            return
        end if
        allocate (points(3, nt*np))
        do j = 1, np
            phi = twopi*(j - 1)/(nfp*np)
            do i = 1, nt
                k = i + (j - 1)*nt
                points(:, k) = [r(k)*cos(phi), r(k)*sin(phi), z(k)]
            end do
        end do
        reason = ''
    end subroutine wall_surface_read
end module milca_wall_surface
