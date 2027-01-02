module milca_mrx_island
    ! Width of an island chain in a region of a relaxed equilibrium, measured by
    ! neo_island_measure of libneo. Lines are followed in the coordinates (rho, theta)
    ! of the region, drawn as the polar coordinates r = hole + rho and theta of a plane,
    ! which neo_island_measure takes as (R, Z). Circulating and trapped lines are the same there,
    ! and no point has to be located in the map. Regions about a hole have hole = 1, so that
    ! the point that the angle is counted about, r = 0, lies outside them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_periodic_orbits, mrx_eq_poincare, MRX_EQ_OK
    use milca_mrx_beltrami, only: mrx_point_b, MRX_OK
    use neo_island_measure, only: line_field_t, trace_options_t, island_width_t, island_width
    implicit none
    private
    public :: mrx_island_t, mrx_eq_islands
    real(dp), parameter :: pi = acos(-1.0_dp), centre = 10

    type, extends(line_field_t) :: region_lines_t
        type(mrx_equilibrium_t), pointer :: eq => null()
        integer :: region = 1
        real(dp) :: hole = 0
    contains
        procedure :: sample => region_sample
    end type region_lines_t

    !> O line that closes after one turn and crosses the symmetry line theta = 0 or pi at phi = 0
    type :: mrx_island_t
        integer :: region = 0
        !> theta there, rho, R (m) and Greene's residue of the O line
        real(dp) :: theta = 0, rho = 0, r = 0, residue = 0
        !> R (m) of the two edges on the symmetry line, and its error from the traces
        real(dp) :: edge(2) = 0, error = 0
        integer :: status = 1
    end type mrx_island_t
contains
    subroutine region_sample(self, x, b, status)
        class(region_lines_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp) :: r, rho, c, s, f(3), rz(2)
        r = hypot(x(1) - centre, x(3))
        b = [0, 1, 0]
        status = 0
        if (r <= tiny(r)) return
        c = (x(1) - centre)/r; s = x(3)/r
        rho = min(max(r - self%hole, 0.0_dp), 1.0_dp)
        call mrx_point_b(self%eq%reg(self%region), self%eq%map(self%region), rho, atan2(s, c), x(2), f, rz, status)
        if (status /= MRX_OK) return
        ! d(R, Z)/dphi = R (b_R, b_Z)/b_phi of neo_island_measure is the motion in this plane
        b([1, 3]) = [c*f(1) - r*s*f(2), s*f(1) + r*c*f(2)]/(f(3)*x(1))
    end subroutine region_sample

    !> Islands of region whose O line closes after one turn but not after one field period, as the
    !> magnetic axis does. In a torus of one period no island is therefore found next to the axis.
    !> turns: length of the traces.
    subroutine mrx_eq_islands(eq, region, turns, islands)
        type(mrx_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: region, turns
        type(mrx_island_t), allocatable, intent(out) :: islands(:)
        type(region_lines_t) :: lines
        type(trace_options_t) :: opt
        type(island_width_t) :: width
        type(mrx_island_t) :: one
        real(dp) :: orbits(5, 40), side, f(3), rz(2), after(4, 1)
        integer :: k, i, j, found, status
        allocate (islands(0))
        lines%eq => eq
        lines%region = region
        lines%hole = merge(0.0_dp, 1.0_dp, region == 1)
        opt%rtol = 1e-7_dp; opt%atol = 1e-9_dp
        opt%max_step = 2*pi/(8*eq%map(region)%nfp)
        do k = 0, 1
            call mrx_eq_periodic_orbits(eq, region, k*pi, 200, 64, orbits, found, status)
            if (status /= MRX_EQ_OK) cycle
            side = 1 - 2*k
            do i = 1, found
                if (.not. (orbits(5, i) > 0 .and. orbits(5, i) < 1)) cycle
                if (region == 1) then
                    call mrx_eq_poincare(eq, 1, orbits(1, i), orbits(2, i), 1, 64, after, status)
                    if (status /= MRX_EQ_OK) cycle
                    if (norm2(after(:2, 1) - orbits(3:4, i)) < 1e-5_dp) cycle
                end if
                one = mrx_island_t(region=region, theta=orbits(2, i), rho=orbits(1, i), r=orbits(3, i), &
                    residue=orbits(5, i))
                call island_width(lines, lines%hole + [0.01_dp, 0.99_dp], lines%hole + one%rho, [centre, 0.0_dp], &
                    [side, 0.0_dp], 0.0_dp, real(turns, dp), 1.0_dp, opt, width, scans=14)
                one%status = width%status
                if (width%status == 0) then
                    do j = 1, 2
                        call mrx_point_b(eq%reg(region), eq%map(region), width%edge(j) - lines%hole, k*pi, 0.0_dp, f, &
                            rz, status)
                        one%edge(j) = rz(1)
                    end do
                    one%error = (width%trace_error + width%duration_error + width%scan_error)* &
                        abs(one%edge(2) - one%edge(1))/width%metres
                end if
                islands = [islands, one]
            end do
        end do
    end subroutine mrx_eq_islands
end module milca_mrx_island
