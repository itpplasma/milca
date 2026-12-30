!> Kinetic ions on a field line against exact solutions (docs/edge-ion-kinetics.md).
program test_ion_line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ion_line, only: ion_line_t, ion_line_solve, ION_LINE_OK
    implicit none
    character(32) :: check
    call get_command_argument(1, check)
    select case (check)
    case ('cold_source'); call cold_source()
    case ('mirror'); call mirror()
    case default; error stop 'usage: test_ion_line cold_source|mirror'
    end select
contains

    !> Ions born at rest between two walls with Boltzmann electrons, (3) of the page. With the
    !> Dawson function D and the drop eta of the potential from the middle, the flux is sqrt(2) (2/pi) n_0 D(sqrt(eta)), largest at the wall, eta = 0.8540.
    subroutine cold_source()
        real(dp), parameter :: eta_wall = 0.854033_dp
        type(ion_line_t) :: line
        real(dp) :: error(3), place(3), eta, n0, exact, largest, x
        integer :: k, i, ns, status
        largest = dawson(sqrt(eta_wall))
        do k = 1, 3
            ns = 20*2**k
            call grid(line, ns, 28*2**k, -2.2_dp, 2.2_dp)
            line%source = 0
            ! At rest: half in each of the cells next to v = 0.
            i = minloc(abs(line%v), 1)
            line%source(i - 1:i, 1, :) = 0.5_dp/(line%v(i + 1) - line%v(i))
            call ion_line_solve(line, status)
            if (status /= ION_LINE_OK) error stop 'cold source: no solution'
            if (abs(sum(line%ions) - 2) > 1e-9_dp) error stop 'cold source: ions'
            if (abs(line%ions(1) - line%ions(2)) > 1e-7_dp) error stop 'cold source: symmetry'
            ! Density in the middle from that of the cell beside it.
            x = (line%s(ns/2 + 1) + line%s(ns/2 + 2))/2
            n0 = line%n(ns/2 + 1)*exp(drop(x*largest))
            exact = sqrt(2.0_dp)*2/acos(-1.0_dp)*largest
            error(k) = line%ions(2)/n0/exact - 1
            place(k) = 0
            do i = ns/2 + 1, ns
                x = (line%s(i) + line%s(i + 1))/2
                eta = log(n0/line%n(i))
                if (x < 0.9_dp) place(k) = max(place(k), abs(eta - drop(x*largest)))
            end do
            print '(a, i5, 2f9.4, a, i4)', 'cells, error of the flux and of the potential', ns, &
                error(k), place(k), ', steps', line%iterations
        end do
        if (abs(error(3)) > 0.01_dp .or. place(3) > 0.012_dp) error stop 'cold source: error'
        if (abs(error(2)/error(3)) < 2 .or. place(2)/place(3) < 1.8_dp) &
            error stop 'cold source: order'
    end subroutine cold_source

    !> A beam that climbs a mirror and a potential. v^2/2 + mu B + phi is constant, and ions
    !> with less energy than the top of the hill leave on the side they come from.
    subroutine mirror()
        real(dp), parameter :: mu = 0.5_dp, ratio = 1.5_dp, push = -0.2_dp
        type(ion_line_t) :: line
        real(dp) :: v0, x, gain, error(3)
        integer :: k, i, j, ns, status
        do k = 1, 3
            ns = 10*2**k
            do i = 1, 2
                call grid(line, ns, 20*2**k, -3.0_dp, 3.0_dp)
                line%mu = [mu]
                do j = 1, ns
                    x = (line%s(j) + line%s(j + 1))/2
                    line%b(j) = 1 + (ratio - 1)*(1 + x)/2
                    line%slope(j) = (ratio - 1)/2
                end do
                line%force = spread(push, 1, ns)
                ! The hill is mu (ratio - 1) - 2 push = 0.65 high at the far end.
                v0 = merge(1.6_dp, 0.8_dp, i == 1)
                line%source = 0
                do j = 1, size(line%v) - 1
                    x = (line%v(j) + line%v(j + 1))/2
                    line%source(j, 1, 1) = exp(-((x - v0)/0.12_dp)**2)
                end do
                line%source = line%source/(sum(line%source(:, 1, 1)*(line%v(2:) - &
                    line%v(:size(line%v) - 1)))*(line%s(2) - line%s(1)))
                call ion_line_solve(line, status)
                if (status /= ION_LINE_OK) error stop 'mirror: no solution'
                if (abs(sum(line%ions) - 1) > 1e-11_dp) error stop 'mirror: ions'
                if (i == 1) then
                    gain = (v0**2 + 0.12_dp**2/2)/2 + mu + 2*push
                    error(k) = line%energy(2)/line%ions(2)/gain - 1
                    if (line%ions(2) < 0.999_dp) error stop 'mirror: passing ions'
                else
                    if (line%ions(1) < 1 - 0.1_dp/4**k) error stop 'mirror: reflected ions'
                end if
            end do
            print '(a, i5, 3es11.3)', 'cells, error of the energy, ions through and back', ns, &
                error(k), 1 - line%ions(1), line%ions(2)
        end do
        if (abs(error(3)) > 2e-3_dp) error stop 'mirror: energy'
        if (abs(error(2)/error(3)) < 2.5_dp) error stop 'mirror: order'
    end subroutine mirror

    !> Cells between -1 and 1 that shrink towards the walls.
    subroutine grid(line, ns, nv, lo, hi)
        type(ion_line_t), intent(out) :: line
        integer, intent(in) :: ns, nv
        real(dp), intent(in) :: lo, hi
        real(dp) :: x
        integer :: i
        allocate (line%s(ns + 1), line%b(ns), line%slope(ns), line%source(nv, 1, ns))
        do i = 0, ns
            x = 2*real(i, dp)/ns - 1
            line%s(i + 1) = sign(1 - (1 - abs(x))**2, x)
        end do
        line%v = [(lo + (hi - lo)*i/nv, i=0, nv)]
        line%b = 1; line%slope = 0; line%mu = [0.0_dp]; line%weight = [1.0_dp]
    end subroutine grid

    !> eta with D(sqrt(eta)) = d below the maximum.
    pure real(dp) function drop(d) result(eta)
        real(dp), intent(in) :: d
        real(dp) :: lo, hi, x
        integer :: i
        lo = 0; hi = 0.92414_dp
        do i = 1, 50
            x = (lo + hi)/2
            if (dawson(x) < d) then
                lo = x
            else
                hi = x
            end if
        end do
        eta = lo**2
    end function drop

    !> exp(-x^2) int_0^x exp(t^2) dt = x sum_k (-2 x^2)^k/(1 3 5 ... (2k + 1)).
    pure real(dp) function dawson(x)
        real(dp), intent(in) :: x
        real(dp) :: term
        integer :: k
        term = x; dawson = x
        do k = 1, 60
            term = -term*2*x**2/(2*k + 1)
            dawson = dawson + term
        end do
    end function dawson
end program test_ion_line
