!> Load of the triangles of a wall from power that arrives at points of it, its largest value with
!> the statistical error, and the temperature of the surface (docs/beam-loads.md, equation numbers
!> from there). SI units.
module milca_wall_heat
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_targets, only: edge_mesh_t
    use milca_wall_heat_leaves, only: wall_mode, wall_early
    implicit none
    private
    public :: wall_load_t, wall_peak_t, wall_plate_t, wall_peak, plate_rise, plate_time

    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Below this time over d^2/a the plate has no back: the next term is exp(-1/fo)
    real(dp), parameter :: short = 0.04_dp

    !> Sums over the markers on every triangle
    type :: wall_load_t
        real(dp), allocatable :: power(:) !! [W]
        real(dp), allocatable :: square(:) !! sum of the squares [W^2]
        real(dp), allocatable :: half(:, :) !! power of every second marker, twice [W]
        real(dp), allocatable :: slope(:, :) !! derivatives of power in the inputs
        real(dp) :: beside = 0 !! power [W] that meets no triangle
        integer :: markers = 0
    contains
        procedure :: start => load_start
        procedure :: add => load_add
        procedure :: join => load_join
    end type wall_load_t

    type :: wall_peak_t
        integer :: triangle = 0
        !> Load [W/m^2] of the triangle with the largest sum, its standard error, and the load
        !> without the bias of the choice
        real(dp) :: largest = 0, error = 0, fair = 0
    end type wall_peak_t

    !> Plate heated on one face: conductivity [W/(m K)], heat capacity [J/(m^3 K)], thickness [m]
    !> and cooling [W/(m^2 K)] of the other face
    type :: wall_plate_t
        real(dp) :: conductivity = 0, capacity = 0, thickness = 0, cooling = 0
    end type wall_plate_t
contains
    subroutine load_start(self, triangles, inputs)
        class(wall_load_t), intent(out) :: self
        integer, intent(in) :: triangles, inputs
        allocate (self%power(triangles), self%square(triangles), self%half(2, triangles), &
            self%slope(inputs, triangles), source=0.0_dp)
    end subroutine load_start

    pure subroutine load_add(self, triangle, power, slope)
        class(wall_load_t), intent(inout) :: self
        integer, intent(in) :: triangle
        real(dp), intent(in) :: power, slope(:)
        integer :: part
        self%markers = self%markers + 1
        if (triangle < 1) then
            self%beside = self%beside + power
            return
        end if
        part = 1 + mod(self%markers, 2)
        self%power(triangle) = self%power(triangle) + power
        self%square(triangle) = self%square(triangle) + power**2
        self%half(part, triangle) = self%half(part, triangle) + 2*power
        self%slope(:, triangle) = self%slope(:, triangle) + slope
    end subroutine load_add

    pure subroutine load_join(self, other)
        !! Adds the load of independent markers
        class(wall_load_t), intent(inout) :: self
        type(wall_load_t), intent(in) :: other
        self%power = self%power + other%power
        self%square = self%square + other%square
        self%half = self%half + other%half
        self%slope = self%slope + other%slope
        self%beside = self%beside + other%beside
        self%markers = self%markers + other%markers
    end subroutine load_join

    pure type(wall_peak_t) function wall_peak(mesh, load) result(o)
        !! (4), (5): the largest sum is too large on average, as its noise takes part in the
        !! choice. Each half of the markers chooses a triangle for the other one: their mean is the
        !! load of triangles that need not be the hottest, and too small on average.
        type(edge_mesh_t), intent(in) :: mesh
        type(wall_load_t), intent(in) :: load
        integer :: k, chosen
        o%triangle = maxloc(load%power/mesh%area, 1)
        associate (area => mesh%area(o%triangle))
            o%largest = load%power(o%triangle)/area
            o%error = sqrt(load%square(o%triangle))/area
        end associate
        do k = 1, 2
            chosen = maxloc(load%half(k, :)/mesh%area, 1)
            o%fair = o%fair + load%half(3 - k, chosen)/mesh%area(chosen)/2
        end do
    end function wall_peak

    pure subroutine plate_rise(plate, load, time, rise, rate)
        !! (6) to (8): rise of the temperature [K] of the heated face after the time [s] and its
        !! derivative in time [K/s]
        type(wall_plate_t), intent(in) :: plate
        real(dp), intent(in) :: load, time
        real(dp), intent(out) :: rise, rate
        real(dp) :: bi, fo, mu, term, dterm
        integer :: k
        rise = 0; rate = 0
        if (.not. (load > 0 .and. time > 0)) return
        bi = plate%cooling*plate%thickness/plate%conductivity
        fo = time*plate%conductivity/(plate%capacity*plate%thickness**2)
        if (fo < short) then
            call wall_early(fo, rise, rate)
        else if (bi > 0) then
            rise = 1 + 1/bi
            do k = 0, 60
                mu = root(k, bi)
                if (mu**2*fo > 40 .and. k > 0) exit
                call wall_mode(mu, bi, fo, term, dterm)
                rise = rise - term; rate = rate - dterm
            end do
        else
            ! the insulated plate heats up as a whole, its other modes have mu = k pi
            rise = fo + 1.0_dp/3; rate = 1
            do k = 1, 60
                if ((k*pi)**2*fo > 40 .and. k > 1) exit
                call wall_mode(k*pi, 0.0_dp, fo, term, dterm)
                rise = rise - term; rate = rate - dterm
            end do
        end if
        rise = rise*load*plate%thickness/plate%conductivity
        rate = rate*load/(plate%capacity*plate%thickness)
    end subroutine plate_rise

    pure real(dp) function root(k, bi) result(mu)
        !! Solution of mu tan(mu) = bi in (k pi, k pi + pi/2)
        integer, intent(in) :: k
        real(dp), intent(in) :: bi
        real(dp) :: low, high
        integer :: i
        low = k*pi; high = k*pi + pi/2
        do i = 1, 60
            mu = (low + high)/2
            if (mu*sin(mu) - bi*cos(mu) > 0 .neqv. mod(k, 2) == 1) then
                high = mu
            else
                low = mu
            end if
        end do
    end function root

    pure real(dp) function plate_time(plate, load, rise) result(time)
        !! Time [s] after which the heated face is warmer by rise [K], huge if it never is
        type(wall_plate_t), intent(in) :: plate
        real(dp), intent(in) :: load, rise
        real(dp) :: low, high, t, rate
        integer :: i
        time = huge(1.0_dp)
        if (.not. load > 0) return
        if (plate%cooling > 0) then
            if (load*(plate%thickness/plate%conductivity + 1/plate%cooling) <= rise) return
        end if
        low = 0; high = plate%capacity*plate%thickness**2/plate%conductivity
        do
            call plate_rise(plate, load, high, t, rate)
            if (t > rise .or. high > 1.0e12_dp) exit
            high = 2*high
        end do
        do i = 1, 60
            time = (low + high)/2
            call plate_rise(plate, load, time, t, rate)
            if (t > rise) then
                high = time
            else
                low = time
            end if
        end do
    end function plate_time
end module milca_wall_heat
