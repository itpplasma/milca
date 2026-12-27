program test_island_width
    ! Strip without resonant helical current around the tearing-unstable resonance of a cylinder
    ! (docs/resonance-range.md, saturated island) against the linear equations of the cylinder
    ! outside the strip, with both sets of unknowns and in a twisted angle with 63 coupled
    ! harmonics. mu0 = a = 1.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_island_width, only: saturated_islands, saturated_island_t, ISLAND_OK
    use ideal_flux_charts, only: cylinder_t, twisted_t
    implicit none
    ! Internal procedures are passed as arguments and need no trampoline with static host variables
    save
    real(dp), parameter :: r0 = 2.2_dp, wavenumber = -1/r0, near = 1e-7_dp
    integer, parameter :: mode = 2
    type(cylinder_t) :: cylinder
    type(twisted_t) :: twisted
    type(saturated_island_t) :: island, coarse
    real(dp) :: rs, want, error(2), stiffness
    integer :: i, j, k
    ! Btheta = r/(1 + r^2), Bz^2 = 9 + 1/(1 + r^2)^2, no pressure
    cylinder = cylinder_t(a=1.0_dp, r0=r0, profile=7, slope=0.0_dp)
    rs = root(resonance, 0.1_dp, 0.95_dp)
    want = 2*root(jump, 0.01_dp, 0.9_dp*min(rs, 1 - rs))
    print '(a,2f10.6)', 'resonance, strip of the cylinder equations', rs, want
    coarse = single(cylinder, 0.04_dp, [2], [-1], 1, [4, 1])
    island = single(cylinder, 0.02_dp, [2], [-1], 1, [4, 1])
    error = [coarse%strip, island%strip]/want - 1
    print '(a,2es11.3)', 'errors with shells of 0.04 and 0.02', error
    if (abs(island%rho - rs) > 1e-10_dp) error stop 'resonance'
    if (island%stiffness >= 0) error stop 'the resonance is tearing unstable'
    ! 5e-3 from the cells beside the shell, 7e-4 if they grow half as fast
    if (any(abs(error) > 1e-2_dp)) error stop 'strip'
    ! 2 W = -(2 pi)^2 [B_theta] psi/m, psi = r0 r b_r, without the error of first order in the shell
    stiffness = -(2*acos(-1.0_dp))**2*jump(1e-6_dp)/(mode*r0)
    print '(a,2f10.4)', 'stiffness, extrapolated and exact', &
        2*island%stiffness - coarse%stiffness, stiffness
    if (abs((2*island%stiffness - coarse%stiffness)/stiffness - 1) > 1e-2_dp) error stop 'stiffness'
    coarse = single(cylinder, 0.02_dp, [2], [-1], 1, [4, 1], aligned=.true.)
    error = [coarse%strip/island%strip, coarse%stiffness/island%stiffness] - 1
    print '(a,2es11.3)', 'unknowns along the field, strip and stiffness', error
    if (any(abs(error) > 5e-3_dp)) error stop 'unknowns along the field'
    twisted%a = 1; twisted%r0 = r0; twisted%profile = 7; twisted%slope = 0; twisted%k = 0.2_dp
    twisted%nper = 4
    coarse = single(twisted, 0.02_dp, [((j, j=2 - 4, 2 + 4), k=-3, 3)], &
        [((-1 + 4*k, j=2 - 4, 2 + 4), k=-3, 3)], 4, [32, 20])
    print '(a,es11.3)', 'twisted angle against polar angle', coarse%strip/island%strip - 1
    ! 4e-4 and 1e-4, with 35 harmonics 2e-3 and 0.1
    if (abs(coarse%strip/island%strip - 1) > 2e-3_dp) error stop 'twisted angle'
    if (abs(4*coarse%stiffness/island%stiffness - 1) > 1e-2_dp) &
        error stop 'stiffness, twisted angle'
    print '(a)', 'PASS island width'
contains
    function single(equilibrium, shell, m, n, nfp, angles, aligned) result(island)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: shell
        integer, intent(in) :: m(:), n(:), nfp, angles(2)
        logical, intent(in), optional :: aligned
        type(saturated_island_t) :: island
        type(saturated_island_t), allocatable :: all(:)
        integer :: status
        call saturated_islands(equilibrium, nfp, m, n, angles, 8, 1.0_dp, shell, all, status, &
            aligned)
        if (status /= ISLAND_OK) error stop 'islands'
        do i = 1, size(all)
            print '(a,2i4,5f10.5)', '  m, n, rho, stiffness, strip, range ', &
                all(i)%m, all(i)%n, all(i)%rho, all(i)%stiffness, all(i)%strip, all(i)%range
        end do
        island = all(findloc(all%m == 2 .and. all%n == -1, .true., 1))
    end function single

    real(dp) function resonance(r)
        real(dp), intent(in) :: r
        real(dp) :: f(4)
        f = fields(r); resonance = f(3)
    end function resonance

    !> Resonant helical current between rs -+ half over the flux at the resonance
    real(dp) function jump(half)
        real(dp), intent(in) :: half
        jump = tangential(1e-3_dp, [1.0_dp, -1.0_dp], rs - near, rs - half) &
            - tangential(1.0_dp, [0.0_dp, 1.0_dp], rs + near, rs + half)
    end function jump

    !> r b_theta over y(surface) at the radius `at` of the solution with the values start at from
    real(dp) function tangential(from, start, surface, at)
        real(dp), intent(in) :: from, start(2), surface, at
        real(dp) :: here(2), there(2)
        here = solve(from, start, at); there = solve(at, here, surface)
        tangential = here(2)/there(1)
    end function tangential

    !> (y, u) of the perturbed field b = (i y, u, v)/r with b_r = i (k.B) xi, k = (m/r, wavenumber)
    function solve(from, start, to) result(y)
        real(dp), intent(in) :: from, start(2), to
        real(dp) :: y(2), r, h, k1(2), k2(2), k3(2), k4(2)
        y = start; r = from
        do while (abs(to - r) > 1e-14_dp)
            h = sign(min(4e-2_dp*min(abs(r - rs), r), 5e-3_dp, abs(to - r)), to - from)
            k1 = rate(r, y); k2 = rate(r + h/2, y + h/2*k1); k3 = rate(r + h/2, y + h/2*k2)
            k4 = rate(r + h, y + h*k3)
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4); r = r + h
        end do
    end function solve

    !> div b = 0 and curl b = mu b - mu' xi B, whose radial part is v = r (k_z u + mu y)/m
    function rate(r, y) result(slope)
        real(dp), intent(in) :: r, y(2)
        real(dp) :: slope(2), f(4), v
        f = fields(r)
        v = r*(wavenumber*y(2) + f(4)*y(1))/mode
        slope = [-mode*y(2)/r - wavenumber*v, &
            -mode*y(1)/r + f(4)*v - mu_slope(r)*y(1)*f(2)/f(3)]
    end function rate

    !> Btheta, Bz, k.B and mu = J.B/B^2
    pure function fields(r) result(f)
        real(dp), intent(in) :: r
        real(dp) :: f(4)
        f(1:2) = [r/(1 + r**2), sqrt(9 + 1/(1 + r**2)**2)]
        f(3) = mode*f(1)/r + wavenumber*f(2)
        f(4) = 2/(1 + r**2)**2/f(2)
    end function fields

    real(dp) function mu_slope(r)
        real(dp), intent(in) :: r
        real(dp), parameter :: h = 1e-5_dp
        real(dp) :: up(4), down(4)
        up = fields(r + h); down = fields(r - h)
        mu_slope = (up(4) - down(4))/(2*h)
    end function mu_slope

    real(dp) function root(f, lower, upper)
        interface
            real(dp) function f(x)
                import :: dp
                real(dp), intent(in) :: x
            end function f
        end interface
        real(dp), intent(in) :: lower, upper
        real(dp) :: left, right, middle, start
        left = lower; right = upper; start = f(left)
        if (start*f(right) > 0) error stop 'no root'
        do while (right - left > 1e-10_dp)
            middle = (left + right)/2
            if (start*f(middle) > 0) then
                left = middle
            else
                right = middle
            end if
        end do
        root = (left + right)/2
    end function root
end program test_island_width
