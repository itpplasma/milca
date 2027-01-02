!> Way of a neutral beam from its grid to the plasma: frames that scrape it, ionisation in the gas
!> of the duct and the distance to the coils (docs/beam-loads.md, equation numbers from there).
module milca_beam_duct
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beam_source, only: grid_axes
    use milca_coils_3d, only: coil_set_t
    use milca_neutral_beam, only: beam_t, beam_line_t, beam_speed
    implicit none
    private
    public :: beam_duct_t, duct_frames, gas_cross_section, gas_births, line_to_coils

    type :: beam_duct_t
        !> Distance [m] of each frame along the axis of the beam, half width and half height of its
        !> opening and its centre, to the left seen along the beam and upwards [m]
        real(dp), allocatable :: frame(:), half(:, :), centre(:, :)
        !> Density of the molecules [m^-3], linear between the distances [m] and 0 beyond them
        real(dp), allocatable :: at(:), gas(:)
    contains
        procedure :: column => duct_column
    end type beam_duct_t

    !> H + H2 -> H+ + e + H2, electron loss by fast atoms: energy [keV/u] and cross section
    !> [10^-20 m^2] of table 1, column 01, of J. Kim and H. H. Haselton, ORNL/TM-6302 (1978), with
    !> an error of 20 to 40 %
    real(dp), parameter :: energies(8) = [10, 20, 30, 40, 60, 80, 100, 120]
    real(dp), parameter :: losses(8) = [0.92_dp, 1.3_dp, 1.6_dp, 1.6_dp, 1.5_dp, 1.2_dp, 1.1_dp, &
        0.95_dp]
    real(dp), parameter :: elementary = 1.602176634e-19_dp
contains
    pure subroutine gas_cross_section(energy, sigma, slope)
        !! Linear in the logarithms of the table [m^2], and its derivative in ln(energy). Beyond the
        !! table the value at its end.
        real(dp), intent(in) :: energy
        real(dp), intent(out) :: sigma, slope
        integer :: i
        i = min(max(count(energies <= energy), 1), size(energies) - 1)
        slope = log(losses(i + 1)/losses(i))/log(energies(i + 1)/energies(i))
        sigma = 1.0e-20_dp*losses(i)*(min(max(energy, energies(1)), energies(8))/energies(i))**slope
        slope = merge(sigma*slope, 0.0_dp, energy > energies(1) .and. energy < energies(8))
    end subroutine gas_cross_section

    pure real(dp) function duct_column(self, way) result(column)
        !! Molecules per area [m^-2] on the axis up to the distance way
        class(beam_duct_t), intent(in) :: self
        real(dp), intent(in) :: way
        real(dp) :: part, h
        integer :: i
        column = 0
        do i = 2, size(self%at)
            h = self%at(i) - self%at(i - 1)
            part = min(max((way - self%at(i - 1))/h, 0.0_dp), 1.0_dp)
            column = column + h*part*((1 - part/2)*self%gas(i - 1) + part/2*self%gas(i))
        end do
    end function duct_column

    subroutine duct_frames(duct, beam, lines, scraped, ionised)
        !! Ends the lines that a frame stops: they miss the plasma and the wall. Shares of the power
        !! of the beam from the grid: scraped on each frame, and ionised by the gas in front of it
        !! or on the whole way
        type(beam_duct_t), intent(in) :: duct
        type(beam_t), intent(in) :: beam
        type(beam_line_t), intent(inout) :: lines(:)
        real(dp), allocatable, intent(out) :: scraped(:)
        real(dp), intent(out) :: ionised
        real(dp) :: axis(3), e(3, 2), away(3), along, sigma(3), slope, left
        integer :: i, k
        allocate (scraped(size(duct%frame)), source=0.0_dp)
        ionised = 0
        do i = 1, 3
            call gas_cross_section(beam%energy/i/beam%mass, sigma(i), slope)
        end do
        axis = beam%direction/norm2(beam%direction)
        call grid_axes(axis, e(:, 1), e(:, 2))
        do k = 1, size(lines)
            do i = 1, size(duct%frame)
                associate (o => lines(k))
                    away = o%origin - beam%position
                    along = (duct%frame(i) - dot_product(away, axis))/dot_product(o%along, axis)
                    away = away + along*o%along
                    if (all(abs(matmul(away, e) - duct%centre(:, i)) <= duct%half(:, i))) cycle
                    o%inside = .false.; o%triangle = 0; o%stopped = along
                    exit
                end associate
            end do
            associate (o => lines(k))
                left = sum(beam%share*exp(-sigma*duct%column(o%stopped)))
                ionised = ionised + o%weight*(1 - left)
                if (i <= size(duct%frame)) scraped(i) = scraped(i) + o%weight*left
            end associate
        end do
    end subroutine duct_frames

    subroutine gas_births(duct, beam, lines, n, x, v, weight)
        !! n ions from the gas in the duct: place [m], velocity [m/s] and ions per second. Equal
        !! steps of the ionised power on each line in turn. An ion behind the frame that stops its
        !! line is none, its weight is 0.
        type(beam_duct_t), intent(in) :: duct
        type(beam_t), intent(in) :: beam
        type(beam_line_t), intent(in) :: lines(:)
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: x(:, :), v(:, :), weight(:)
        real(dp) :: lost(3), sigma, slope, all, target, low, high, way
        real(dp), parameter :: golden = 0.618033988749895_dp
        integer :: i, j, k, turn
        allocate (x(3, n), v(3, n), weight(n))
        all = duct%column(huge(1.0_dp))
        do j = 1, 3
            call gas_cross_section(beam%energy/j/beam%mass, sigma, slope)
            lost(j) = beam%share(j)*(1 - exp(-sigma*all))
        end do
        do i = 1, n
            ! energy by its share of the power, line and depth as points that fill the square
            target = (i - 0.5_dp)/n*sum(lost)
            j = 1
            do while (j < 3)
                if (target < sum(lost(:j))) exit
                j = j + 1
            end do
            call gas_cross_section(beam%energy/j/beam%mass, sigma, slope)
            target = -log(1 - (i*golden - floor(i*golden))*(1 - exp(-sigma*all)))/sigma
            low = duct%at(1); high = duct%at(size(duct%at))
            do turn = 1, 50
                way = (low + high)/2
                if (duct%column(way) < target) then
                    low = way
                else
                    high = way
                end if
            end do
            k = 1 + mod(i - 1, size(lines))
            associate (o => lines(k))
                x(:, i) = o%origin + way*o%along
                v(:, i) = beam_speed(beam%energy/j, beam%mass)*o%along
                weight(i) = 1.0e6_dp*beam%power*sum(lost)/n*o%weight*size(lines) &
                    /(1.0e3_dp*elementary*beam%energy/j)
                if (way > o%stopped) weight(i) = 0
            end associate
        end do
    end subroutine gas_births

    pure real(dp) function line_to_coils(coils, origin, along, length) result(least)
        !! Smallest distance of the straight way to the filaments
        type(coil_set_t), intent(in) :: coils
        real(dp), intent(in) :: origin(3), along(3), length
        real(dp) :: l2, between, away(3), s, t, d
        integer :: k, i
        least = huge(1.0_dp)
        do k = 1, coils%nseg
            associate (a => coils%a(:, k), l => coils%l(:, k))
                away = origin - a
                l2 = dot_product(l, l); between = dot_product(l, along)
                ! closest points of both infinite lines, then in turn inside of the segments
                d = l2 - between**2
                t = 0
                if (d > 1.0e-12_dp*l2) t = (dot_product(l, away) - between*dot_product(along, away))/d
                do i = 1, 3
                    t = min(max(t, 0.0_dp), 1.0_dp)
                    s = min(max(dot_product(t*l - away, along), 0.0_dp), length)
                    t = dot_product(away + s*along, l)/l2
                end do
                t = min(max(t, 0.0_dp), 1.0_dp)
                least = min(least, norm2(away + s*along - t*l))
            end associate
        end do
    end function line_to_coils
end module milca_beam_duct
