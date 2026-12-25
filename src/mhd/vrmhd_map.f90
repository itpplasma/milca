module milca_vrmhd_map
    !! Fields of visco-resistive MHD on a domain that is the image X of an axisymmetric torus
    !! (docs/vrmhd-torus.md, "Mapped torus"). f is the Jacobian of X in the frames (R, phi, Z), rows of the
    !! image, columns of the torus. Scalars and velocities keep their components, A and J are covariant:
    !!     grad g = f^-T grad' g,  grad v = (grad' v) f^-1,  A = f^-T A',  curl A = f curl' A'/det f.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: vrmhd_frame, vrmhd_frame_fields, vrmhd_frame_fluxes, vrmhd_frame_matrix

    type, public :: vrmhd_frame_t
        real(dp) :: f(3, 3) = 0, inverse(3, 3) = 0, det = 0
    end type
contains
    pure type(vrmhd_frame_t) function vrmhd_frame(f) result(frame)
        real(dp), intent(in) :: f(3, 3)
        integer :: i, j, k
        frame%f = f
        do i = 1, 3
            j = modulo(i, 3) + 1; k = modulo(i + 1, 3) + 1
            frame%inverse(i, :) = [f(2, j)*f(3, k) - f(3, j)*f(2, k), f(3, j)*f(1, k) - f(1, j)*f(3, k), &
                f(1, j)*f(2, k) - f(2, j)*f(1, k)]
        end do
        frame%det = dot_product(frame%inverse(1, :), f(:, 1))
        frame%inverse = frame%inverse/frame%det
    end function

    pure subroutine vrmhd_frame_fields(frame, v)
        !! Field data of vrmhd_section_basis on the torus to those on its image, each column of v
        type(vrmhd_frame_t), intent(in) :: frame
        real(dp), intent(inout) :: v(:, :)
        integer, parameter :: covariant(5) = [5, 8, 13, 28, 31], curls(2) = [25, 34]
        integer :: k, i
        do k = 1, size(v, 2)
            do i = 1, 5
                associate (a => v(covariant(i):covariant(i) + 2, k))
                    a = matmul(a, frame%inverse)
                end associate
            end do
            v(16:24, k) = reshape(matmul(reshape(v(16:24, k), [3, 3]), frame%inverse), [9])
            do i = 1, 2
                associate (b => v(curls(i):curls(i) + 2, k))
                    b = matmul(frame%f, b)/frame%det
                end associate
            end do
        end do
    end subroutine

    pure subroutine vrmhd_frame_fluxes(frame, flux)
        !! Transpose for the fluxes of vrmhd_point_flux, with the change of the volume
        type(vrmhd_frame_t), intent(in) :: frame
        real(dp), intent(inout) :: flux(19, 6)
        integer :: row
        do row = 1, 6
            select case (row)
            case (1, 5, 6)
                flux(1, row) = frame%det*flux(1, row)
                flux(2:4, row) = frame%det*matmul(frame%inverse, flux(2:4, row))
            case (2)
                flux(5:7, row) = frame%det*flux(5:7, row)
                flux(8:16, row) = frame%det*reshape(matmul(reshape(flux(8:16, row), [3, 3]), &
                    transpose(frame%inverse)), [9])
            case (3, 4)
                flux(5:7, row) = frame%det*matmul(frame%inverse, flux(5:7, row))
                flux(17:19, row) = matmul(flux(17:19, row), frame%f)
            end select
        end do
    end subroutine

    pure subroutine vrmhd_frame_matrix(frame, kmat)
        !! kmat(test, field, row) between data of the image to that between data of the torus
        type(vrmhd_frame_t), intent(in) :: frame
        real(dp), intent(inout) :: kmat(:, :, :)
        real(dp) :: transform(36, 33)
        integer :: j, row
        transform = 0
        do j = 1, 33
            transform(j, j) = 1
        end do
        call vrmhd_frame_fields(frame, transform)
        do row = 1, 6
            kmat(:, :33, row) = matmul(kmat(:, :33, row), transform(:33, :))
        end do
        do j = 1, 33
            call vrmhd_frame_fluxes(frame, kmat(:, j, :))
        end do
    end subroutine
end module milca_vrmhd_map
