module milca_coil_jet_field
    ! Closed-form straight-segment coil field plus the vacuum toroidal field
    ! F/R, with its (R, Z) jet. B is linear in the coil currents and in F, so
    ! the derivative field with respect to one of them is this type with
    ! unit weight on that entry and zero elsewhere.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_coils_3d, only: coil_set_t, coil_mu0
    use milca_equilibrium_state, only: field_jet_t, EQ_BR, EQ_BZ, EQ_BPHI, &
        EQ_JET, EQ_JET_R, EQ_JET_RR
    use milca_island_leaves, only: segment_geometry, segment_field_jet, &
        toroidal_vacuum_jet
    implicit none
    private
    public :: coil_jet_field_t
    real(dp), parameter :: pi = acos(-1.0_dp)

    type, extends(field_jet_t) :: coil_jet_field_t
        type(coil_set_t) :: coils
        real(dp), allocatable :: currents(:)
        real(dp) :: ftor = 0
    contains
        procedure :: sample => coil_jet_sample
        procedure :: jet => coil_jet
    end type
contains
    subroutine coil_jet(field, point, jet, status)
        class(coil_jet_field_t), intent(in) :: field
        real(dp), intent(in) :: point(3)
        real(dp), intent(out) :: jet(3, EQ_JET)
        integer, intent(out) :: status
        real(dp) :: seg(3, EQ_JET), r1(3), c(3), c2, len2, n1, n2, t1, t2, cp, sp
        integer :: k, s
        jet = 0; status = 1
        if (.not. allocated(field%currents)) return
        if (size(field%currents) /= field%coils%ncoil) return
        if (.not. all(ieee_is_finite(point)) .or. point(1) <= 0) return
        cp = cos(point(3)); sp = sin(point(3))
        do k = 1, field%coils%ncoil
            if (field%currents(k) == 0) cycle
            do s = field%coils%first(k), field%coils%first(k + 1) - 1
                associate (a => field%coils%a(:, s), l => field%coils%l(:, s))
                    r1 = [point(1)*cp, point(1)*sp, point(2)] - a
                    call segment_geometry(r1(1), r1(2), r1(3), l(1), l(2), l(3), &
                        c(1), c(2), c(3), c2, len2, n1, n2, t1, t2)
                    ! The jet is singular on the supporting line.
                    if (c2 <= 1.0e-24_dp*len2*len2 .or. n1 <= 0 .or. n2 <= 0) return
                    call segment_field_jet(point(1), point(2), cp, sp, a(1), a(2), &
                        a(3), l(1), l(2), l(3), seg(1, 1), seg(2, 1), seg(3, 1), &
                        seg(1, 2), seg(2, 2), seg(3, 2), seg(1, 3), seg(2, 3), &
                        seg(3, 3), seg(1, 4), seg(2, 4), seg(3, 4), seg(1, 5), &
                        seg(2, 5), seg(3, 5), seg(1, 6), seg(2, 6), seg(3, 6))
                end associate
                jet = jet + field%currents(k)*seg
            end do
        end do
        jet = coil_mu0/(4*pi)*jet
        call toroidal_vacuum_jet(point(1), field%ftor, seg(1, 1), seg(1, 2), seg(1, 3))
        jet(EQ_BPHI, 1) = jet(EQ_BPHI, 1) + seg(1, 1)
        jet(EQ_BPHI, EQ_JET_R) = jet(EQ_BPHI, EQ_JET_R) + seg(1, 2)
        jet(EQ_BPHI, EQ_JET_RR) = jet(EQ_BPHI, EQ_JET_RR) + seg(1, 3)
        if (all(ieee_is_finite(jet))) status = 0
    end subroutine

    subroutine coil_jet_sample(field, points, values, statuses)
        class(coil_jet_field_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        real(dp) :: jet(3, EQ_JET), point(3)
        integer :: i
        values = 0
        do i = 1, size(points, 2)
            point = 0
            point(:size(points, 1)) = points(:, i)
            call field%jet(point, jet, statuses(i))
            values([EQ_BR, EQ_BZ, EQ_BPHI], i) = jet(:, 1)
        end do
    end subroutine
end module
