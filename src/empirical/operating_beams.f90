module milca_operating_beams
    !! Reactions of neutral beams in a plasma with given shapes, averaged over its volume for the
    !! operating map (docs/beam-fusion.md, docs/operating-map.md). Energies in keV.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beam_fusion, only: fast_rule_t, fast_yield_t, fast_plasma_t, fast_rates_t, fast_yields, &
        fast_rates
    use milca_coulomb_logarithm, only: coulomb_electron
    use milca_fusion_channels, only: fuel_mixture_t, channels, isotopes
    implicit none
    private
    public :: beams_t, beam_moments_t, beam_rates_t, beam_moments, beam_rates, beam_shape
    public :: BY_TEMPERATURE, BY_PEAK_N, BY_PEAK_T, BY_RATIO, BY_AMOUNT, BY_CONTENT, BY_CHARGE, &
        BY_ENERGY, directions

    !> Changes of the plasma: of T, both peakings and T_i/T_e, and of the logarithms of the amounts,
    !! of content and charge of the impurity and of the energy of the beams
    integer, parameter :: BY_TEMPERATURE = 1, BY_PEAK_N = 2, BY_PEAK_T = 3, BY_RATIO = 4, &
        BY_AMOUNT(isotopes) = [5, 6, 7, 8], BY_CONTENT = 9, BY_CHARGE = 10, BY_ENERGY = 11, &
        directions = 11
    integer, parameter :: values = 2*channels

    type :: beams_t
        !! Parts of the beams with their isotope, the full energy over theirs and their share of the
        !! power. width: Gaussian births over the normalised radius
        integer, allocatable :: isotope(:)
        real(dp), allocatable :: part(:), share(:)
        real(dp) :: width = 0.4_dp
        real(dp) :: density(2) = 0 !! line averages [m^-3] between which beam_rates interpolates
        type(fast_rule_t) :: rule
    end type beams_t

    type :: beam_moments_t
        !! At both densities for one pair of beam energy and electron volume: L of each channel in
        !! (5) times ln Lambda_e, C times (n ln Lambda_e)^2, both averaged over the volume.
        !! of_fast: with a fast ion, most: largest fast part of an isotope times f n^2 ln Lambda_e,
        !! d: derivatives of value
        real(dp) :: value(values, 2) = 0, of_fast(values, 2) = 0, most(2) = 0
        real(dp) :: d(values, 2, directions) = 0
    end type beam_moments_t

    type :: beam_rates_t
        !! Reactions over volume and beam particles per volume and time: linear in the fuel ions per
        !! electron, and square in the beam particles. dn: along ln n
        real(dp) :: linear(channels) = 0, square(channels) = 0, dn(channels, 2) = 0, &
            d(channels, 2, directions) = 0, of_fast(channels, 2) = 0, most = 0
    end type beam_rates_t
contains
    pure real(dp) function beam_shape(x, width)
        !! Births over their volume average in a volume that grows with x^2
        real(dp), intent(in) :: x, width
        beam_shape = exp(-(x/width)**2)/(width**2*(1 - exp(-1/width**2)))
    end function beam_shape

    pure subroutine beam_moments(beams, mix, content, charge, energy, temperature, ratio, x, weight, &
            f, df, line, dline, slopes, m)
        !! f, df: density and temperature over their volume averages at the nodes x and their change
        !! with their own peaking. line, dline: line average of the density. content, charge: of
        !! the impurity. The ash is left out of the friction
        type(beams_t), intent(in) :: beams
        type(fuel_mixture_t), intent(in) :: mix
        real(dp), intent(in) :: content, charge, energy, temperature, ratio, x(:), weight(:), &
            f(:, :), df(:, :), line, dline
        logical, intent(in) :: slopes
        type(beam_moments_t), intent(out) :: m
        type(fast_plasma_t) :: p, d
        type(fast_rates_t) :: o, change
        type(fast_yield_t) :: y(size(beams%isotope))
        real(dp), dimension(size(beams%isotope)) :: e, births, none
        real(dp) :: log_(2), w, free, scale(2)
        integer :: i, j, k
        e = energy/beams%part; none = 0
        ! Fuel ions per electron without ash
        free = (1 - content*charge)/mix%charge
        p%share = mix%share; p%charge = mix%charge; p%mass = mix%mass
        p%pair = free*mix%slowing + content*charge/2
        do j = 1, 2
            call coulomb_electron(beams%density(j), 1000*temperature, log_(j))
            scale = [log_(j), (beams%density(j)*log_(j))**2]
            do i = 1, size(x)
                w = 2*x(i)*weight(i)
                p%n = beams%density(j)*f(1, i)/line
                p%te = temperature*f(2, i); p%ti = ratio*p%te
                ! Particles of a beam over those at the full energy for equal power
                births = beams%share*beams%part*beam_shape(x(i), beams%width)
                y = fast_yields(beams%rule, beams%isotope, e, p)
                call fast_rates(beams%isotope, e, births, none, none, y, p, fast_plasma_t(), o, change)
                m%value(:, j) = m%value(:, j) + w*[o%linear*scale(1), o%square*scale(2)]
                m%of_fast(:, j) = m%of_fast(:, j) + w*[o%of_fast(:, 1)*scale(1), &
                    o%of_fast(:, 2)*scale(2)]
                ! Also of an isotope that the amounts leave out
                m%most(j) = max(m%most(j), maxval(o%density/(p%n*max(p%share, 1.0e-30_dp))) &
                    *beams%density(j)**2*log_(j))
                if (.not. slopes) cycle
                do k = 1, directions
                    d = fast_plasma_t()
                    select case (k)
                    case (BY_TEMPERATURE); d%te = f(2, i); d%ti = ratio*f(2, i)
                    case (BY_PEAK_N); d%n = p%n*(df(1, i)/f(1, i) - dline/line)
                    case (BY_PEAK_T); d%te = temperature*df(2, i); d%ti = ratio*d%te
                    case (BY_RATIO); d%ti = p%te
                    case (BY_AMOUNT(1):BY_AMOUNT(isotopes))
                        associate (a => k - BY_AMOUNT(1) + 1)
                            d%share = mix%dshare(:, a); d%charge = mix%dcharge(a)
                            d%mass = mix%dmass(a)
                            d%pair = free*(mix%dslowing(a) - mix%slowing*mix%dcharge(a)/mix%charge)
                        end associate
                    case (BY_CONTENT, BY_CHARGE)
                        d%pair = content*charge*(0.5_dp - mix%slowing/mix%charge)
                    end select
                    call fast_rates(beams%isotope, e, births, merge(e, none, k == BY_ENERGY), none, &
                        y, p, d, o, change)
                    m%d(:, j, k) = m%d(:, j, k) + w*[change%linear*scale(1), change%square*scale(2)]
                end do
            end do
            ! d ln Lambda_e/dT = 1/T
            if (slopes) m%d(:, j, BY_TEMPERATURE) = m%d(:, j, BY_TEMPERATURE) + m%value(:, j) &
                /(temperature*log_(j))*[spread(1.0_dp, 1, channels), spread(2.0_dp, 1, channels)]
        end do
    end subroutine beam_moments

    pure type(beam_rates_t) function beam_rates(beams, m, density, temperature) result(r)
        !! At the line averaged density. What is left of the density dependence after the Coulomb
        !! logarithm is taken out is linear in ln n
        type(beams_t), intent(in) :: beams
        type(beam_moments_t), intent(in) :: m
        real(dp), intent(in) :: density, temperature
        real(dp) :: log_, span, s, scale(2)
        integer :: i, k, first, last
        call coulomb_electron(density, 1000*temperature, log_)
        span = log(beams%density(2)/beams%density(1))
        s = log(density/beams%density(1))/span
        scale = [log_, (density*log_)**2]
        r%most = ((1 - s)*m%most(1) + s*m%most(2))/(density**2*log_)
        do i = 1, 2
            first = channels*(i - 1) + 1; last = channels*i
            associate (v => m%value(first:last, :))
                r%dn(:, i) = (v(:, 2) - v(:, 1))/(span*scale(i))
                if (i == 1) r%linear = ((1 - s)*v(:, 1) + s*v(:, 2))/scale(1)
                if (i == 2) r%square = ((1 - s)*v(:, 1) + s*v(:, 2))/scale(2)
            end associate
            r%of_fast(:, i) = ((1 - s)*m%of_fast(first:last, 1) + s*m%of_fast(first:last, 2))/scale(i)
            do k = 1, directions
                r%d(:, i, k) = ((1 - s)*m%d(first:last, 1, k) + s*m%d(first:last, 2, k))/scale(i)
            end do
        end do
        ! d ln Lambda_e/d ln n = -1/2 and 1 along ln T
        r%dn(:, 1) = r%dn(:, 1) + r%linear/(2*log_)
        r%dn(:, 2) = r%dn(:, 2) + r%square*(1/log_ - 2)
        r%d(:, 1, BY_TEMPERATURE) = r%d(:, 1, BY_TEMPERATURE) - r%linear/(temperature*log_)
        r%d(:, 2, BY_TEMPERATURE) = r%d(:, 2, BY_TEMPERATURE) - 2*r%square/(temperature*log_)
    end function beam_rates
end module milca_operating_beams
