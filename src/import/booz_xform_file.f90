!> Field strength of a file of booz_xform (boozmn) on a grid in Boozer angles,
!> the input of SIMSOPT, FIRM3D and ESSOS (docs/wall-loads.md, "Confined region").
module milca_booz_xform_file
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, nf90_inquire_variable, &
        nf90_inquire_dimension, NF90_NOWRITE, NF90_NOERR
    implicit none
    private
    public :: booz_xform_strength
contains
    !> |B| [T] at r = sqrt(s), theta and zeta. The harmonics of the file over
    !> r^mod(m, 2) are cubic splines in s. Status 0: read.
    subroutine booz_xform_strength(path, r, theta, zeta, b, status)
        character(*), intent(in) :: path
        real(dp), intent(in) :: r(:), theta(:), zeta(:)
        real(dp), allocatable, intent(out) :: b(:, :, :)
        integer, intent(out) :: status
        real(dp), allocatable :: harmonic(:, :), s(:), p(:), p_s(:), part(:, :)
        integer, allocatable :: m(:), n(:), surfaces(:)
        type(cubic_spline_t) :: spline
        integer :: id, file, ns, axes(2), sizes(2), i, k, l
        status = 1
        if (nf90_open(path, NF90_NOWRITE, file) /= NF90_NOERR) return
        read_file: block
            if (nf90_inq_varid(file, 'ns_b', id) /= NF90_NOERR) exit read_file
            if (nf90_get_var(file, id, ns) /= NF90_NOERR) exit read_file
            if (nf90_inq_varid(file, 'bmnc_b', id) /= NF90_NOERR) exit read_file
            if (nf90_inquire_variable(file, id, dimids=axes) /= NF90_NOERR) exit read_file
            do i = 1, 2
                if (nf90_inquire_dimension(file, axes(i), len=sizes(i)) /= NF90_NOERR) exit read_file
            end do
            allocate (harmonic(sizes(1), sizes(2)), m(sizes(1)), n(sizes(1)), surfaces(sizes(2)))
            if (nf90_get_var(file, id, harmonic) /= NF90_NOERR) exit read_file
            if (nf90_inq_varid(file, 'ixm_b', id) /= NF90_NOERR) exit read_file
            if (nf90_get_var(file, id, m) /= NF90_NOERR) exit read_file
            if (nf90_inq_varid(file, 'ixn_b', id) /= NF90_NOERR) exit read_file
            if (nf90_get_var(file, id, n) /= NF90_NOERR) exit read_file
            if (nf90_inq_varid(file, 'jlist', id) /= NF90_NOERR) exit read_file
            if (nf90_get_var(file, id, surfaces) /= NF90_NOERR) exit read_file
            status = 0
        end block read_file
        i = nf90_close(file)
        if (status /= 0) return
        ! surface j of the full grid belongs to s in the middle below it
        s = (surfaces - 1.5_dp)/(ns - 1)
        do l = 1, size(m)
            harmonic(l, :) = harmonic(l, :)/sqrt(s)**mod(m(l), 2)
        end do
        call cubic_spline_init(s, transpose(harmonic), spline, status)
        if (status /= 0) return
        allocate (b(size(r), size(theta), size(zeta)))
        !$omp parallel do private(p, p_s, part, k, l)
        do i = 1, size(r)
            allocate (p(size(m)), p_s(size(m)), part(size(m), size(theta)))
            call cubic_spline_eval(spline, r(i)**2, p, p_s)
            p = p*r(i)**mod(m, 2)
            do l = 1, size(zeta)
                do k = 1, size(theta)
                    part(:, k) = cos(m*theta(k) - n*zeta(l))
                end do
                b(i, :, l) = matmul(p, part)
            end do
            deallocate (p, p_s, part)
        end do
        !$omp end parallel do
    end subroutine booz_xform_strength
end module milca_booz_xform_file
