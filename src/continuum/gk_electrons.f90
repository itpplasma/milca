module milca_gk_electrons
    !! Drift-kinetic electrons of the linear flux tube (docs/gyrokinetics.md, "Kinetic
    !! electrons"). At constant energy E, over T_e, and pitch lambda = v_perp^2/(v^2 B) an electron
    !! runs along the line at xi = +-sqrt(1 - lambda B). The nonadiabatic response H obeys
    !!   dH/dt = -v_par gradpar dH/dz - i omega_d H - i omega_T phi - d(tau_ie phi)/dt + C <H>. (1)
    !! A cell lambda_- .. lambda_+ covers an interval of z, the whole line for passing electrons and
    !! one well of B for trapped ones. H is stored there for both directions, which are joined at
    !! the turning points of a well. The cell holds the share xi_- - xi_+ of a Maxwellian, exact
    !! over the turning points, and moves at xi = (lambda_+ - lambda_-) B/(2 share), so that a
    !! uniform H stays uniform and particles are conserved. Collisions act on the orbit average
    !! <H> of trapped electrons, with H = 0 at the trapping boundary of the whole line.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_lu, only: fortnum_zgbtrf, fortnum_zgbtrs, fortnum_zgetrf, fortnum_zgetrs
    use fortnum_quadrature, only: gauss_gen_laguerre
    implicit none
    private
    public :: gk_electrons_t, upwind_weights
    !> Half bandwidth with both directions of a point next to each other
    integer, parameter :: half = 5

    type :: gk_electrons_t
        integer :: nz = 0, cells = 0, trapped = 0, ne = 0 !! trapped cells come first
        integer :: states = 0 !! per energy
        integer, allocatable :: first(:), last(:), at(:) !! interval of z, offset in the state
        real(dp), allocatable :: share(:, :), speed(:, :), drift(:, :) !! (z, cell)
        real(dp), allocatable :: pitch(:, :) !! d_xi (1 - xi^2) d_xi/2 between orbit averages
        real(dp), allocatable :: orbit(:) !! weight of each state in the average of its orbit
        real(dp), allocatable :: energy(:), weight(:), rate(:) !! nodes, weights, deflection rate
        real(dp) :: tau_ie = 1, thermal = 0 !! v_te gradpar/dz
        ! Factors of the operator minus a shift
        complex(dp), allocatable :: band(:, :, :, :), response(:, :), collide(:, :, :)
        integer, allocatable :: pivot(:, :, :), small(:, :)
    contains
        procedure :: setup
        procedure :: factor
        procedure :: solve
        procedure :: stream
        procedure :: moment
    end type gk_electrons_t
contains
    subroutine setup(t, bmag, cv, gb, tau_ie, thermal, nu, zeff, trapped, passing, ne)
        !! Field and drift coefficients (omega_d = cv v^2 + gb mu B of the ions) on a uniform grid,
        !! tau_ie = T_i/T_e, nu the collision frequency at thermal speed, numbers of trapped and
        !! passing pitch cells and of energies. Without passing cells these electrons are Boltzmann.
        class(gk_electrons_t), intent(inout) :: t
        real(dp), intent(in) :: bmag(:), cv(:), gb(:), tau_ie, thermal, nu, zeff
        integer, intent(in) :: trapped, passing, ne
        real(dp) :: bmax, lo, hi, step, conduct, x, mass(size(bmag)*trapped + passing)
        integer :: before(size(bmag)), well(size(bmag)), z, j, k, parent, most
        t%nz = size(bmag); t%tau_ie = tau_ie; t%thermal = thermal; t%ne = ne
        bmax = maxval(bmag)
        most = size(mass)
        allocate (t%first(most), t%last(most), t%at(most + 1))
        allocate (t%share(t%nz, most), t%speed(t%nz, most), t%drift(t%nz, most), source=0.0_dp)
        allocate (t%pitch(most, most), source=0.0_dp)
        t%at(1) = 0
        before = 0
        do j = 1, trapped
            step = (1/minval(bmag) - 1/bmax)/trapped
            lo = 1/bmax + (j - 1)*step
            hi = lo + step
            well = 0
            z = 1
            do while (z <= t%nz)
                if (lo*bmag(z) < 1) then
                    call add_cell(z)
                    well(t%first(t%cells):t%last(t%cells)) = t%cells
                    z = t%last(t%cells)
                end if
                z = z + 1
            end do
            t%trapped = t%cells
            do k = 1, t%cells
                if (.not. any(well == k)) cycle
                ! Diffusion through lambda_-, the edge of this cell and part of the well below
                conduct = lo*sum(sqrt(max(0.0_dp, 1 - lo*bmag))/bmag, well == k) &
                    /(step*merge(1.0_dp, 0.5_dp, j > 1))
                t%pitch(k, k) = t%pitch(k, k) - conduct/mass(k)
                parent = maxval(before, well == k)
                if (parent == 0) cycle
                t%pitch(k, parent) = conduct/mass(k)
                t%pitch(parent, k) = conduct/mass(parent)
                t%pitch(parent, parent) = t%pitch(parent, parent) - conduct/mass(parent)
            end do
            before = well
        end do
        do j = 1, passing
            ! Equal steps of xi at the largest field
            lo = (1 - (real(j, dp)/passing)**2)/bmax
            hi = (1 - (real(j - 1, dp)/passing)**2)/bmax
            call add_cell(1)
        end do
        t%states = t%at(t%cells + 1)
        t%pitch = t%pitch(:t%trapped, :t%trapped)
        allocate (t%orbit(t%states))
        do k = 1, t%cells
            do z = t%first(k), t%last(k)
                t%orbit(state(t, k, z, 1):state(t, k, z, 2)) = t%share(z, k)/bmag(z)/mass(k)/2
            end do
        end do
        allocate (t%energy(ne), t%weight(ne), t%rate(ne))
        call gauss_gen_laguerre(ne, 0.5_dp, t%energy, t%weight)
        t%weight = t%weight/sum(t%weight)
        ! Deflection by ions and electrons, x = v/v_te
        do k = 1, ne
            x = sqrt(t%energy(k))
            t%rate(k) = nu/x**3*(zeff + (1 - 1/(2*x**2))*erf(x) &
                + exp(-x**2)/(x*sqrt(acos(-1.0_dp))))
        end do
    contains
        subroutine add_cell(start)
            integer, intent(in) :: start
            real(dp) :: a, b
            integer :: i, c
            t%cells = t%cells + 1
            c = t%cells
            t%first(c) = start
            do i = start, t%nz
                a = sqrt(max(0.0_dp, 1 - lo*bmag(i)))
                b = sqrt(max(0.0_dp, 1 - hi*bmag(i)))
                if (a <= 0) exit
                t%last(c) = i
                t%share(i, c) = a - b
                t%speed(i, c) = (hi - lo)*bmag(i)/(2*(a - b))
                ! Mean of xi^2 over the share is (a^2 + a b + b^2)/3
                t%drift(i, c) = -((2*cv(i) - gb(i))*(a**2 + a*b + b**2)/3 + gb(i))/tau_ie
            end do
            mass(c) = sum(t%share(:, c)/bmag)
            t%at(c + 1) = t%at(c) + 2*(t%last(c) - start + 1)
        end subroutine add_cell
    end subroutine setup

    pure integer function state(t, k, z, direction)
        type(gk_electrons_t), intent(in) :: t
        integer, intent(in) :: k, z, direction
        state = t%at(k) + 2*(z - t%first(k)) + direction
    end function state

    pure subroutine neighbour(t, k, z, direction, offset, index)
        !! State at z + offset on the orbit, 0 outside of an open line
        type(gk_electrons_t), intent(in) :: t
        integer, intent(in) :: k, z, direction, offset
        integer, intent(out) :: index
        integer :: at, side
        at = z + offset
        side = direction
        index = 0
        do while (at < t%first(k) .or. at > t%last(k))
            if (k > t%trapped) return
            at = merge(2*t%first(k) - 1, 2*t%last(k) + 1, at < t%first(k)) - at
            side = 3 - side
        end do
        index = state(t, k, at, side)
    end subroutine neighbour

    pure subroutine row(t, k, z, direction, e, value)
        !! Coefficients of H at the offsets -2 .. 2 in the rate of change of H, without collisions.
        !! Zero where passing electrons enter the line
        type(gk_electrons_t), intent(in) :: t
        integer, intent(in) :: k, z, direction, e
        complex(dp), intent(out) :: value(-2:2)
        real(dp) :: v
        value = 0
        if (k > t%trapped .and. z == merge(1, t%nz, direction == 1)) return
        v = (3 - 2*direction)*t%thermal*sqrt(2*t%energy(e))*t%speed(z, k)
        value = -v*upwind_weights(v)
        value(0) = value(0) - (0, 1)*t%energy(e)*t%drift(z, k)
    end subroutine row

    subroutine factor(t, sigma, info)
        !! Factors of (operator on H) - sigma
        class(gk_electrons_t), intent(inout) :: t
        complex(dp), intent(in) :: sigma
        integer, intent(out) :: info
        complex(dp) :: value(-2:2), mean
        integer :: e, k, z, d, i, j, n, bad, length
        n = maxval(t%at(2:t%cells + 1) - t%at(:t%cells))
        if (.not. allocated(t%band)) allocate (t%band(3*half + 1, n, t%cells, t%ne), &
            t%pivot(n, t%cells, t%ne), t%response(t%states, t%ne), &
            t%collide(t%trapped, t%trapped, t%ne), t%small(t%trapped, t%ne))
        t%band = 0
        bad = 0
        !$omp parallel do schedule(static) private(k, z, d, i, j, n, value, mean, info, length) &
        !$omp reduction(+:bad)
        do e = 1, t%ne
            do k = 1, t%cells
                length = t%at(k + 1) - t%at(k)
                do z = t%first(k), t%last(k)
                    do d = 1, 2
                        call row(t, k, z, d, e, value)
                        i = state(t, k, z, d) - t%at(k)
                        t%band(2*half + 1, i, k, e) = t%band(2*half + 1, i, k, e) - sigma
                        do n = -2, 2
                            call neighbour(t, k, z, d, n, j)
                            if (j == 0) cycle
                            j = j - t%at(k)
                            t%band(2*half + 1 + i - j, j, k, e) = &
                                t%band(2*half + 1 + i - j, j, k, e) + value(n)
                        end do
                    end do
                end do
                call fortnum_zgbtrf(length, length, half, half, t%band(:, :, k, e), 3*half + 1, &
                    t%pivot(:, k, e), info)
                if (info /= 0) bad = bad + 1
            end do
            if (all(t%rate == 0)) cycle
            ! H = A^(-1) (x - rate pitch <H>), closed by its orbit average
            t%response(:, e) = 1
            call orbits(t, e, t%response(:, e))
            t%collide(:, :, e) = 0
            do k = 1, t%trapped
                mean = average(t, k, t%response(:, e))
                t%collide(k, :, e) = t%rate(e)*mean*t%pitch(k, :)
                t%collide(k, k, e) = t%collide(k, k, e) + 1
            end do
            call fortnum_zgetrf(t%trapped, t%trapped, t%collide(:, :, e), t%trapped, t%small(:, e), info)
            if (info /= 0) bad = bad + 1
        end do
        !$omp end parallel do
        info = bad
    end subroutine factor

    subroutine orbits(t, e, x)
        !! Collisionless solution in place
        type(gk_electrons_t), intent(in) :: t
        integer, intent(in) :: e
        complex(dp), intent(inout) :: x(:)
        integer :: k, n, info
        do k = 1, t%cells
            n = t%at(k + 1) - t%at(k)
            call fortnum_zgbtrs('N', n, half, half, 1, t%band(:, :, k, e), 3*half + 1, &
                t%pivot(:, k, e), x(t%at(k) + 1:t%at(k + 1)), n, info)
        end do
    end subroutine orbits

    pure complex(dp) function average(t, k, x)
        type(gk_electrons_t), intent(in) :: t
        integer, intent(in) :: k
        complex(dp), intent(in) :: x(:)
        average = sum(t%orbit(t%at(k) + 1:t%at(k + 1))*x(t%at(k) + 1:t%at(k + 1)))
    end function average

    subroutine solve(t, x)
        !! x = (operator - sigma)^(-1) x for the state (states, energies)
        class(gk_electrons_t), intent(in) :: t
        complex(dp), intent(inout) :: x(t%states, t%ne)
        complex(dp) :: mean(t%trapped)
        integer :: e, k, info
        do e = 1, t%ne
            call orbits(t, e, x(:, e))
            if (all(t%rate == 0)) cycle
            mean = [(average(t, k, x(:, e)), k=1, t%trapped)]
            call fortnum_zgetrs('N', t%trapped, 1, t%collide(:, :, e), t%trapped, t%small(:, e), mean, &
                t%trapped, info)
            mean = t%rate(e)*matmul(t%pitch, mean)
            do k = 1, t%trapped
                associate (a => t%at(k) + 1, b => t%at(k + 1))
                    x(a:b, e) = x(a:b, e) - t%response(a:b, e)*mean(k)
                end associate
            end do
        end do
    end subroutine solve

    subroutine stream(t, h, phi, omega_n, omega_te, d)
        !! Right-hand side of (1) without the time derivative
        class(gk_electrons_t), intent(in) :: t
        complex(dp), intent(in) :: h(t%states, t%ne), phi(:)
        real(dp), intent(in) :: omega_n, omega_te
        complex(dp), intent(out) :: d(t%states, t%ne)
        complex(dp) :: value(-2:2), mean(t%trapped)
        integer :: e, k, z, s, n, i, j
        do e = 1, t%ne
            mean = [(average(t, k, h(:, e)), k=1, t%trapped)]
            mean = t%rate(e)*matmul(t%pitch, mean)
            do k = 1, t%cells
                do z = t%first(k), t%last(k)
                    do s = 1, 2
                        i = state(t, k, z, s)
                        d(i, e) = 0
                        call row(t, k, z, s, e, value)
                        if (k > t%trapped .and. z == merge(1, t%nz, s == 1)) cycle
                        do n = -2, 2
                            call neighbour(t, k, z, s, n, j)
                            if (j > 0) d(i, e) = d(i, e) + value(n)*h(j, e)
                        end do
                        d(i, e) = d(i, e) &
                            - (0, 1)*(omega_n + omega_te*(t%energy(e) - 1.5_dp))*phi(z)
                        if (k <= t%trapped) d(i, e) = d(i, e) + mean(k)
                    end do
                end do
            end do
        end do
    end subroutine stream

    subroutine moment(t, h, f, value)
        !! Density of f(E) H at every z, over that of the electrons
        class(gk_electrons_t), intent(in) :: t
        complex(dp), intent(in) :: h(t%states, t%ne)
        real(dp), intent(in) :: f(:)
        complex(dp), intent(out) :: value(:)
        integer :: e, k, z, i
        value = 0
        do e = 1, t%ne
            do k = 1, t%cells
                do z = t%first(k), t%last(k)
                    i = state(t, k, z, 1)
                    value(z) = value(z) + t%weight(e)*f(e)*t%share(z, k)*(h(i, e) + h(i + 1, e))/2
                end do
            end do
        end do
    end subroutine moment

    !> dz d/dz of the third-order upwind difference for speed sv, as weights
    !> of the points at offsets -2 .. 2.
    pure function upwind_weights(sv) result(w)
        real(dp), intent(in) :: sv
        real(dp) :: w(-2:2)
        if (sv > 0) then
            w = [1, -6, 3, 2, 0]/6.0_dp
        else
            w = [0, -2, -3, 6, -1]/6.0_dp
        end if
    end function upwind_weights
end module milca_gk_electrons
