module milca_mgrid_basis
    !! Coil-group fields tabulated on an mgrid (MAKEGRID's cylindrical grid),
    !! group k at unit EXTCUR, so the vacuum field of a deck is
    !! sum_k EXTCUR_k b_k (sf_mgrid_field_set_currents).
    !!
    !! Grid: R_i = rmin + (i - 1) dR, i = 1..ir; Z_j = zmin + (j - 1) dZ,
    !! j = 1..jz; phi_l = 2 pi (l - 1)/(nfp kp), l = 1..kp, over one field
    !! period of the grid.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: mgrid_basis_t, mgrid_basis_init

    type :: mgrid_basis_t
        integer :: ir = 0, jz = 0, kp = 0, nfp = 1, ngroup = 0, degree = 5
        real(dp) :: rmin = 0, rmax = 0, zmin = 0, zmax = 0
        !> (B_R, B_phi, B_Z) per node, plane and group at unit EXTCUR.
        real(dp), allocatable :: b(:, :, :, :, :)
    end type

contains

    subroutine mgrid_basis_init(basis, b, nfp, rmin, rmax, zmin, zmax, scale, degree, &
                                status)
        !! b(3, ir, jz, kp, ngroup) as stored in the file; scale(k) converts
        !! group k to unit EXTCUR (1 for scaled grids, 1/raw_coil_cur for raw).
        type(mgrid_basis_t), intent(out) :: basis
        real(dp), intent(in) :: b(:, :, :, :, :), rmin, rmax, zmin, zmax, scale(:)
        integer, intent(in) :: nfp, degree
        integer, intent(out) :: status
        integer :: k
        status = 1
        if (size(b, 1) /= 3 .or. nfp < 1) return
        if (degree /= 1 .and. degree /= 3 .and. degree /= 5) return
        if (size(b, 2) < degree + 1 .or. size(b, 3) < degree + 1) return
        if (size(b, 4) < 1 .or. size(b, 5) < 1 .or. size(scale) /= size(b, 5)) return
        if (.not. (rmax > rmin .and. zmax > zmin .and. rmin > 0)) return
        if (.not. all(ieee_is_finite(scale))) return
        basis%ir = size(b, 2); basis%jz = size(b, 3); basis%kp = size(b, 4)
        basis%ngroup = size(b, 5); basis%nfp = nfp; basis%degree = degree
        basis%rmin = rmin; basis%rmax = rmax; basis%zmin = zmin; basis%zmax = zmax
        allocate (basis%b, mold=b)
        do k = 1, basis%ngroup
            basis%b(:, :, :, :, k) = scale(k)*b(:, :, :, :, k)
        end do
        if (.not. all(ieee_is_finite(basis%b))) return
        status = 0
    end subroutine
end module milca_mgrid_basis
