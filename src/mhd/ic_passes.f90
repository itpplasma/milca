module milca_ic_passes
    ! Fast wave across the plasma on a line, reduced to one equation of second order: absorption of
    ! one pass from either side, tunnelling, conversion at the hybrid resonance, and the sum over
    ! all passes between reflecting walls (docs/ion-cyclotron-passes.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ic_dielectric, only: ic_species_t, ic_state_t, ic_susceptibility, ic_cold, IC_C
    implicit none
    private
    public :: ic_pass_t, ic_pass, ic_all_passes

    !> For a wave of unit power from large R (1) and from small R (2)
    type :: ic_pass_t
        integer :: status = 0 !! 1: the wave propagates nowhere on the line
        integer :: inside(2) = 0 !! First and last point between the cutoffs of the edge
        real(dp) :: transmitted(2) = 0, reflected(2) = 0
        !> Power per length [1/m] to the species and, last, to the wave converted at the resonance
        real(dp), allocatable :: density(:, :, :) !! (species + 1, points, side)
        real(dp), allocatable :: share(:, :) !! The same summed, (species + 1, side)
        complex(dp), allocatable :: index2(:) !! Square of the index across the field
        complex(dp), allocatable :: factor(:) !! 1 - K1 of (2)
        real(dp) :: defect = 0 !! 1 - sum of all parts
    end type ic_pass_t
contains
    subroutine ic_pass(species, omega, major, npar, state, width, pass)
        !! major: equidistant points [m] with the states of the species and the index npar along
        !! the field. width: of ic_susceptibility
        type(ic_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: omega, major(:), npar(:), width
        type(ic_state_t), intent(in) :: state(:, :)
        type(ic_pass_t), intent(out) :: pass
        complex(dp), allocatable :: pole(:), damped(:), e(:, :), de(:, :)
        real(dp), allocatable :: part(:, :, :)
        complex(dp) :: k(2, 4), y(2), wave(2), forward, backward
        real(dp) :: h, k0, flux, slope, in
        integer :: i, j, n, m, side, low, high, step
        n = size(major); m = size(species); k0 = omega/IC_C; h = major(2) - major(1)
        allocate (pass%index2(n), pass%factor(n), pole(n), part(m + 1, 2, n))
        allocate (pass%density(m + 1, n, 2), pass%share(m + 1, 2), source=0.0_dp)
        !$omp parallel do schedule(dynamic) default(none) private(i) &
        !$omp shared(n, species, npar, state, width, pass, pole, part)
        do i = 1, n
            call local(species, npar(i), state(:, i), width, 0.0_dp, pass%index2(i), &
                pass%factor(i), pole(i), part(:, :, i))
        end do
        !$omp end parallel do
        ! The resonance gets a loss as wide as four cells. Its absorption does not depend on it
        allocate (damped(n))
        !$omp parallel do schedule(dynamic) default(none) private(i, slope) &
        !$omp shared(n, species, npar, state, width, pass, pole, damped, part)
        do i = 2, n - 1
            slope = abs(real(pole(i + 1) - pole(i - 1)))/2
            if (abs(pole(i)) < 40*slope) call local(species, npar(i), state(:, i), width, &
                4*slope, pass%index2(i), pass%factor(i), damped(i), part(:, :, i))
        end do
        !$omp end parallel do
        low = 2
        do while (low < n)
            if (good(low)) exit
            low = low + 1
        end do
        high = n - 1
        do while (high > 1)
            if (good(high)) exit
            high = high - 1
        end do
        pass%inside = [low, high]
        if (high - low < 10) then
            pass%status = 1
            return
        end if
        if (mod(high - low, 2) == 1) high = high - 1
        allocate (e(low:high, 2), de(low:high, 2))
        do side = 1, 2
            ! From the outgoing wave behind the plasma towards the antenna, in steps of two points
            i = merge(low, high, side == 1); step = merge(2, -2, side == 1)
            wave(1) = local_wave(i, merge(-1, 1, side == 1))
            y = [(1.0_dp, 0.0_dp), wave(1)]
            e(i, side) = y(1); de(i, side) = y(2)/pass%factor(i)
            do while (i /= merge(high, low, side == 1))
                k(:, 1) = rate(i, y)
                k(:, 2) = rate(i + step/2, y + step*h/2*k(:, 1))
                k(:, 3) = rate(i + step/2, y + step*h/2*k(:, 2))
                k(:, 4) = rate(i + step, y + step*h*k(:, 3))
                ! For the Hermite interpolation to the point in the middle
                forward = y(1); backward = y(2)
                y = y + step*h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
                i = i + step
                e(i, side) = y(1); de(i, side) = y(2)/pass%factor(i)
                k(:, 2) = rate(i, y)
                e(i - step/2, side) = (forward + y(1))/2 + step*h/8*(k(1, 1) - k(1, 2))
                de(i - step/2, side) = ((backward + y(2))/2 + step*h/8*(k(2, 1) - k(2, 2))) &
                    /pass%factor(i - step/2)
            end do
            ! Incident and reflected wave at this end
            wave(1) = local_wave(i, merge(-1, 1, side == 1))
            wave(2) = local_wave(i, merge(1, -1, side == 1))
            forward = (y(2) - wave(2)*y(1))/(wave(1) - wave(2)); backward = y(1) - forward
            in = abs(aimag(wave(1)))*abs(forward)**2
            j = merge(low, high, side == 1)
            flux = abs(aimag(conjg(e(j, side))*de(j, side)*pass%factor(j)))
            pass%transmitted(side) = flux/in
            pass%reflected(side) = abs(aimag(wave(2)))*abs(backward)**2/in
            do j = low, high
                pass%density(:, j, side) = (k0**2*part(:, 1, j)*abs(e(j, side))**2 &
                    + part(:, 2, j)*abs(de(j, side))**2)/in
            end do
            ! Simpson's rule over the steps of the integration
            do j = low, high - 2, 2
                pass%share(:, side) = pass%share(:, side) + h/3*(pass%density(:, j, side) &
                    + 4*pass%density(:, j + 1, side) + pass%density(:, j + 2, side))
            end do
        end do
        pass%defect = maxval(abs(1 - pass%transmitted - pass%reflected - sum(pass%share, 1)))
    contains
        logical function good(i)
            ! The wave propagates and its length changes little over a wavelength
            integer, intent(in) :: i
            real(dp) :: q
            q = real(pass%index2(i))
            good = .false.
            if (q > 0) good = abs(pass%index2(i + 1) - pass%index2(i - 1))/(4*h*k0*q**1.5_dp) < 0.15_dp
        end function good

        function local_wave(i, direction) result(w)
            ! (1 - K1) d ln E/dR of the wave towards larger (1) or smaller R (-1)
            integer, intent(in) :: i, direction
            complex(dp) :: w
            w = (0, 1)*direction*k0*sqrt(cmplx(real(pass%index2(i)), 0, dp))*real(pass%factor(i)) &
                - real(impedance(i + 1) - impedance(i - 1))/(8*h*impedance(i))*real(pass%factor(i))
        end function local_wave

        real(dp) function impedance(i)
            integer, intent(in) :: i
            impedance = real(pass%index2(i))*real(pass%factor(i))**2
        end function impedance

        function rate(i, y) result(d)
            integer, intent(in) :: i
            complex(dp), intent(in) :: y(2)
            complex(dp) :: d(2)
            d = [y(2)/pass%factor(i), -k0**2*pass%index2(i)*pass%factor(i)*y(1)]
        end function rate
    end subroutine ic_pass

    subroutine local(species, npar, state, width, loss, index2, factor, pole, part)
        !! Coefficients of (2) with E along R and along the field eliminated: K = K0 + K1 N^2
        !! around the index of the Alfven wave, where N^2 stands for -d^2/dR^2 over k0^2
        !! part: the species in Im K0 and Im K1, the last ones that of `loss`
        type(ic_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: npar, width, loss
        type(ic_state_t), intent(in) :: state(:)
        complex(dp), intent(out) :: index2, factor, pole
        real(dp), intent(out) :: part(:, :)
        real(dp), parameter :: below = 0.8_dp, most = 0.5_dp
        complex(dp) :: k(2), rise
        real(dp) :: alfven, limit, low(size(part, 1))
        logical :: second
        alfven = sum(state%x/state%y**2)
        call reduced(species, npar, below*alfven, state, width, loss, k(1), pole, part(:, 1))
        call reduced(species, npar, alfven, state, width, loss, k(2), pole, part(:, 2))
        rise = (k(2) - k(1))/((1 - below)*alfven)
        ! Where K1 is of the order of 1, a second wave exists. The equation keeps the fast one
        second = abs(rise) > most
        limit = merge(most/max(abs(rise), most), 1.0_dp, second)/((1 - below)*alfven)
        rise = (k(2) - k(1))*limit
        low = part(:, 1)
        part(:, 1) = part(:, 2) - alfven*limit*(part(:, 2) - low)
        part(:, 2) = limit*(part(:, 2) - low)
        if (second) then
            part(size(part, 1), :) = sum(part, 1); part(:size(part, 1) - 1, :) = 0
        end if
        factor = 1 - rise
        index2 = (k(2) - rise*alfven)/factor
    end subroutine local

    subroutine reduced(species, npar, nperp2, state, width, loss, k, pole, part)
        !! Square of the index K at the Larmor radii of nperp2, and the species in Im K
        type(ic_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: npar, nperp2, width, loss
        type(ic_state_t), intent(in) :: state(:)
        complex(dp), intent(out) :: k, pole
        real(dp), intent(out) :: part(:)
        complex(dp) :: chi(3, 3, size(species)), eps(3, 3), e(3)
        integer :: s, i
        do s = 1, size(species)
            if (state(s)%speed > 0) then
                chi(:, :, s) = ic_susceptibility(state(s), species(s)%harmonics, npar, &
                    sqrt(nperp2), width)
            else
                chi(:, :, s) = ic_cold(state(s), species(s)%collisions)
            end if
        end do
        eps = sum(chi, 3)
        do i = 1, 3
            eps(i, i) = eps(i, i) + 1
        end do
        eps(1, 1) = eps(1, 1) - npar**2 + (0, 1)*loss
        eps(2, 2) = eps(2, 2) - npar**2
        eps(3, 3) = eps(3, 3) - nperp2
        eps(1, 3) = eps(1, 3) + npar*sqrt(nperp2); eps(3, 1) = eps(3, 1) + npar*sqrt(nperp2)
        ! E = (e1, 1, e3) from the first and third row
        pole = eps(1, 1) - eps(1, 3)*eps(3, 1)/eps(3, 3)
        e(2) = 1
        e(1) = -(eps(1, 2) - eps(1, 3)*eps(3, 2)/eps(3, 3))/pole
        e(3) = -(eps(3, 1)*e(1) + eps(3, 2))/eps(3, 3)
        k = sum(eps(2, :)*e)
        do s = 1, size(species)
            part(s) = aimag(dot_product(e, matmul(chi(:, :, s), e)))
        end do
        part(size(species) + 1) = loss*abs(e(1))**2
    end subroutine reduced

    subroutine ic_all_passes(pass, wall, share, walls, flow)
        !! Passes between two walls that each absorb the fraction `wall`, without interference.
        !! share: parts of the species and of the converted wave, walls: of both walls, flow: power
        !! that enters the plasma from large and from small R
        type(ic_pass_t), intent(in) :: pass
        real(dp), intent(in) :: wall
        real(dp), intent(out) :: share(:), walls, flow(2)
        real(dp) :: r, a(2, 2), det
        r = 1 - wall
        ! flow = (1, 0) + what returns from the walls
        a = reshape([1 - r*pass%reflected(1), -r*pass%transmitted(1), -r*pass%transmitted(2), &
            1 - r*pass%reflected(2)], [2, 2])
        det = a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1)
        flow = [a(2, 2), -a(2, 1)]/det
        share = matmul(pass%share, flow)
        walls = wall*sum((pass%reflected + pass%transmitted)*flow)
    end subroutine ic_all_passes
end module milca_ic_passes
