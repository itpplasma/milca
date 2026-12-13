!> Coils from Cartesian Fourier series with field-period and stellarator
!> symmetry (docs/edge-divertor.md).
!>
!> File layout of simsopt CurveXYZFourier.load_curves_from_file
!> (https://github.com/hiddenSymmetries/simsopt, MIT licence, commit
!> 05258a65d5673ae66475fa7eef951bca0e6d123b): comma-separated rows
!> m = 0..order, six columns per base coil (x_s, x_c, y_s, y_c, z_s, z_c),
!> x(theta) = sum_m x_c,m cos(m theta) + x_s,m sin(m theta). The base coils
!> are copied by rotation about z through 2 pi k/nfp, k = 0..nfp-1, and with
!> stellarator symmetry also as (x, y, z) -> (x', -y', -z') of the rotated
!> point with the current reversed, as in simsopt coils_via_symmetries.
module milca_coil_fourier
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines
    implicit none
    private
    public :: coil_fourier_read, coil_fourier_expand

    real(dp), parameter :: pi = acos(-1.0_dp)
contains

    !> Read the coefficients c(0:order, 6, ncoil) of a Fourier coil file.
    subroutine coil_fourier_read(path, c, status)
        character(*), intent(in) :: path
        real(dp), allocatable, intent(out) :: c(:, :, :)
        integer, intent(out) :: status
        character(len=65536) :: line
        real(dp), allocatable :: row(:), rows(:, :)
        integer :: unit, ios, ncol, nrow, k
        status = 1
        open (newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        read (unit, '(a)', iostat=ios) line
        if (ios /= 0) return
        ncol = 1
        do k = 1, len_trim(line)
            if (line(k:k) == ',') ncol = ncol + 1
        end do
        if (mod(ncol, 6) /= 0) return
        allocate (row(ncol), rows(ncol, 0))
        nrow = 0
        do
            read (line, *, iostat=ios) row
            if (ios /= 0) return
            rows = reshape([reshape(rows, [ncol*nrow]), row], [ncol, nrow + 1])
            nrow = nrow + 1
            read (unit, '(a)', iostat=ios) line
            if (ios /= 0 .or. len_trim(line) == 0) exit
        end do
        close (unit)
        allocate (c(0:nrow - 1, 6, ncol/6))
        do k = 1, ncol/6
            c(:, :, k) = transpose(rows(6*(k - 1) + 1:6*k, :))
        end do
        status = 0
    end subroutine coil_fourier_read

    !> Polylines of npts points per coil for all symmetry copies, and the
    !> current of each copy from the base currents [A].
    subroutine coil_fourier_expand(c, base_current, npts, nfp, stellsym, set, current, status)
        real(dp), intent(in) :: c(0:, :, :), base_current(:)
        integer, intent(in) :: npts, nfp
        logical, intent(in) :: stellsym
        type(coil_set_t), intent(out) :: set
        real(dp), allocatable, intent(out) :: current(:)
        integer, intent(out) :: status
        real(dp), allocatable :: pts(:, :), base(:, :)
        real(dp) :: th, rot(3, 3), p(3)
        integer :: nb, k, j, m, flip, nflip, n, i
        nb = size(c, 3)
        status = 1
        if (size(base_current) /= nb .or. npts < 3 .or. nfp < 1) return
        nflip = merge(2, 1, stellsym)
        allocate (base(3, npts), pts(3, npts*nb*nfp*nflip), current(nb*nfp*nflip))
        n = 0
        do flip = 1, nflip
            do k = 0, nfp - 1
                rot = reshape([cos(2*pi*k/nfp), sin(2*pi*k/nfp), 0.0_dp, -sin(2*pi*k/nfp), &
                    cos(2*pi*k/nfp), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
                do i = 1, nb
                    do j = 1, npts
                        th = 2*pi*(j - 1)/npts
                        base(:, j) = 0
                        do m = 0, ubound(c, 1)
                            base(:, j) = base(:, j) + c(m, [2, 4, 6], i)*cos(m*th) + &
                                c(m, [1, 3, 5], i)*sin(m*th)
                        end do
                        p = matmul(rot, base(:, j))
                        if (flip == 2) p(2:3) = -p(2:3)
                        pts(:, n*npts + j) = p
                    end do
                    n = n + 1
                    current(n) = merge(-1, 1, flip == 2)*base_current(i)
                end do
            end do
        end do
        call coil_set_from_polylines(set, [(npts, i=1, n)], pts, status=status)
    end subroutine coil_fourier_expand
end module milca_coil_fourier
