program test_island_width
    ! Saturated islands (docs/resonance-range.md) of cylinders against published resistive MHD and
    ! simulated bootstrap-driven islands, their stiffness against the linear equations of the
    ! cylinder, and both sets of unknowns and a twisted angle with 63 harmonics against each
    ! other. mu0 = a = 1.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, banana_width
    use milca_island_width, only: saturated_islands, saturated_island_t, island_drive_t, &
        ISLAND_OK, ISLAND_IDEAL_UNSTABLE
    use ideal_flux_charts, only: cylinder_t, twisted_t
    implicit none
    ! Internal procedures are passed as arguments and need no trampoline with static host variables
    save
    real(dp), parameter :: r0 = 2.2_dp, wavenumber = -1/r0, near = 1e-7_dp
    integer, parameter :: mode = 2
    type(cylinder_t) :: cylinder
    type(twisted_t) :: twisted
    type(saturated_island_t) :: island, coarse
    real(dp) :: rs, error(2), stiffness
    integer :: i, j, k
    ! Btheta = r/(1 + r^2), Bz^2 = 9 + 1/(1 + r^2)^2, no pressure
    cylinder = cylinder_t(a=1.0_dp, r0=r0, profile=7, slope=0.0_dp)
    rs = root(resonance, 0.1_dp, 0.95_dp)
    coarse = single(cylinder, 0.04_dp, [2], [-1], 1, [4, 1])
    island = single(cylinder, 0.02_dp, [2], [-1], 1, [4, 1])
    print '(a,es11.3)', 'width with a shell of 0.04 over 0.02', coarse%width/island%width - 1
    if (abs(island%rho - rs) > 1e-10_dp) error stop 'resonance'
    if (island%stiffness >= 0) error stop 'the resonance is tearing unstable'
    ! 2 W = -(2 pi)^2 [B_theta] psi/m, psi = r0 r b_r, without the error of first order in the shell
    stiffness = -(2*acos(-1.0_dp))**2*jump(1e-6_dp)/(mode*r0)
    print '(a,2f10.4)', 'stiffness, extrapolated and exact', &
        2*island%stiffness - coarse%stiffness, stiffness
    if (abs((2*island%stiffness - coarse%stiffness)/stiffness - 1) > 1e-2_dp) error stop 'stiffness'
    coarse = single(cylinder, 0.02_dp, [2], [-1], 1, [4, 1], aligned=.true.)
    error = [coarse%width/island%width, coarse%stiffness/island%stiffness] - 1
    print '(a,2es11.3)', 'unknowns along the field, width and stiffness', error
    if (any(abs(error) > 5e-3_dp)) error stop 'unknowns along the field'
    twisted%a = 1; twisted%r0 = r0; twisted%profile = 7; twisted%slope = 0; twisted%k = 0.2_dp
    twisted%nper = 4
    coarse = single(twisted, 0.02_dp, [((j, j=2 - 4, 2 + 4), k=-3, 3)], &
        [((-1 + 4*k, j=2 - 4, 2 + 4), k=-3, 3)], 4, [32, 20])
    print '(a,es11.3)', 'twisted angle against polar angle', coarse%width/island%width - 1
    ! 4e-4 and 1e-4, with 35 harmonics 2e-3 and 0.1
    if (abs(coarse%width/island%width - 1) > 2e-3_dp) error stop 'twisted angle'
    if (abs(4*coarse%stiffness/island%stiffness - 1) > 1e-2_dp) &
        error stop 'stiffness, twisted angle'
    call published()
    call bootstrap_driven()
    call pressure_gradient()
    call interchange()
    call shell_at_edge()
    call lost_share()
    print '(a)', 'PASS island width'
contains
    !> SpeCyl, Fig. 4 of Loizu and Bonfiglio, arXiv:2305.16785: q = q0 (1 + (r/0.81)^2), mode 2/1
    subroutine published()
        real(dp), parameter :: q0(3) = [1.1_dp, 1.3_dp, 1.7_dp]
        real(dp), parameter :: width(3) = [0.1047_dp, 0.1558_dp, 0.1120_dp]
        do k = 1, 3
            island = driven(2, [q0(k), 0.81_dp], 0.0_dp, 0.0_dp)
            print '(a,f5.2,a,2f8.4)', 'q0 ', q0(k), ', width and SpeCyl ', island%width, width(k)
            if (abs(island%width/width(k) - 1) > 0.08_dp) error stop 'published width'
        end do
    end subroutine published

    !> Stationary islands of the reduced equations with bootstrap current and heat conduction
    !> (benchmarks/island-width/bootstrap.py): q = 2.05 (1 + (r/0.9)^2), mode 3/1, which the current
    !> gradient damps. Critical over full width, drive and full width in minor radii. The first one
    !> is stable, the second is the seed, from which it grows.
    subroutine bootstrap_driven()
        real(dp), parameter :: cases(3, 2) = reshape([0.3_dp, 4.229_dp, 0.1007_dp, &
            1.2_dp, 11.178_dp, 0.0498_dp], [3, 2])
        real(dp), parameter :: tolerance(2) = [0.08_dp, 0.25_dp]
        real(dp) :: found
        do k = 1, 2
            island = driven(3, [2.05_dp, 0.9_dp], cases(2, k)*cases(3, k) &
                /(6.340_dp*0.9_dp*sqrt(3/2.05_dp - 1)), cases(1, k)*cases(3, k))
            found = merge(island%width, island%seed, k == 1)
            print '(a,4f9.4)', 'bootstrap: found, simulated, width, seed ', found, cases(3, k), &
                island%width, island%seed
            if (abs(found/cases(3, k) - 1) > tolerance(k)) &
                error stop 'bootstrap-driven island'
        end do
        island = driven(3, [2.05_dp, 0.9_dp], 0.0_dp, 0.0_dp)
        ! The curvature of the cylinder leaves 6.34 D/1.94 = 1e-3
        if (island%width > 3e-3_dp) error stop 'island without drive'
    end subroutine bootstrap_driven

    !> Suydam's drive of the pressure gradient
    subroutine pressure_gradient()
        real(dp) :: drive
        island = single(cylinder_t(a=1.0_dp, r0=r0, profile=7, slope=0.05_dp), 0.02_dp, [2], [-1], &
            1, [4, 1])
        drive = suydam(island%rho, 0.05_dp)
        print '(a,2f9.5)', 'pressure gradient, D ', island%curvature, drive
        ! alpha_s - H = 1 - D + ...
        if (abs(island%curvature*(1 - drive)/drive - 1) > 1e-2_dp) error stop 'pressure gradient'
    end subroutine pressure_gradient

    !> D = -2 p' q^2/(r Bz^2 q'^2) for p' = -slope r
    pure real(dp) function suydam(r, slope)
        real(dp), intent(in) :: r, slope
        suydam = 2*slope/(9 - slope*(1 - r**2) + 1/(1 + r**2)**2) &
            /(2*r/(1 + r**2) + (-2*r/(1 + r**2)**3 + slope*r) &
            /(9 - slope*(1 - r**2) + 1/(1 + r**2)**2))**2
    end function suydam

    !> Suydam's limit D < 1/4 exceeded: no widths, but the resonance with D_I = D - 1/4
    subroutine interchange()
        real(dp), parameter :: slope = 2.0_dp
        type(saturated_island_t), allocatable :: all(:)
        real(dp) :: expected
        integer :: status
        call saturated_islands(cylinder_t(a=1.0_dp, r0=r0, profile=7, slope=slope), 1, [2], [-1], &
            [4, 1], 8, 1.0_dp, 0.02_dp, all, status)
        if (status /= ISLAND_IDEAL_UNSTABLE) error stop 'interchange modes not found'
        if (size(all) /= 1) error stop 'unstable resonance not named'
        expected = suydam(all(1)%rho, slope) - 0.25_dp
        print '(a,2f9.5)', 'interchange, D_I ', all(1)%interchange, expected
        if (abs(all(1)%interchange/expected - 1) > 1e-8_dp) error stop 'interchange'
    end subroutine interchange

    !> Shell wider than the distance to the edge: overlapping without a width, and no failure
    subroutine shell_at_edge()
        type(saturated_island_t), allocatable :: all(:)
        integer :: status
        status = -1
        ! Resonance at 0.9
        call saturated_islands(cylinder_t(a=1.0_dp, r0=2.76_dp, profile=7, slope=0.0_dp), 1, [2], &
            [-1], [4, 1], 8, 1.0_dp, 0.4_dp, all, status)
        print '(a,i3,2f8.4)', 'shell at the edge: status, rho, width ', status, all(1)%rho, &
            all(1)%width
        if (status /= ISLAND_OK) error stop 'status of overlapping islands'
        if (.not. all(1)%overlapping .or. all(1)%width > 0) error stop 'shell at the edge'
    end subroutine shell_at_edge

    !> A share of the lost bootstrap current acts like a smaller current, separately for the width
    !! and its range
    subroutine lost_share()
        type(bootstrap_plasma_t) :: plasma
        type(island_drive_t) :: table
        type(saturated_island_t) :: part
        real(dp) :: width
        real(dp), parameter :: share(3) = [0.5_dp, 0.25_dp, 0.75_dp]
        ! Circular tokamak: width q rho_i/sqrt(eps) over a, with B = 2.5 T, R0 = 3 m, a = 1 m,
        ! q = 2, r = 0.6 m and 2 keV deuterium, rho_i = 3.656 mm
        plasma%density = [1e19_dp]; plasma%electron = [2e3_dp]; plasma%ion = [2e3_dp]
        width = banana_width(bootstrap_surface_t(s=0.36_dp, psi_s=1.25_dp, iota=0.5_dp, &
            g=7.5_dp, inverse=0.4_dp, eps=0.2_dp), plasma, 1, 2.014_dp)
        print '(a,2f9.5)', 'banana width ', width, 2*3.656e-3_dp/sqrt(0.2_dp)
        if (abs(width/(2*3.656e-3_dp/sqrt(0.2_dp)) - 1) > 1e-3_dp) error stop 'banana width'
        ! Constant between 0.001 and 0.9
        table%width = [1e-3_dp, 0.9_dp]
        table%share = reshape([share, share], [3, 2]); table%error = 0*table%share
        island = driven(3, [2.05_dp, 0.9_dp], 0.6_dp, 0.0_dp, table)
        do k = 1, 3
            part = driven(3, [2.05_dp, 0.9_dp], 0.6_dp*share(k), 0.0_dp)
            print '(a,6f9.5)', 'lost share ', island%width, island%range, part%width, part%range
            if (k == 1 .and. abs(island%width/part%width - 1) > 1e-10_dp) error stop 'share'
            if (k == 1) cycle
            if (abs(island%range(k - 1)/part%range(k - 1) - 1) > 1e-10_dp) error stop 'range'
        end do
        ! The motions in the other order, with an error
        table%share = table%share([1, 3, 2], :); table%error = 0.05_dp + table%error
        island = driven(3, [2.05_dp, 0.9_dp], 0.6_dp, 0.0_dp, table)
        do k = 1, 2
            part = driven(3, [2.05_dp, 0.9_dp], 0.6_dp*merge(0.2_dp, 0.8_dp, k == 1), 0.0_dp)
            print '(a,2f9.5)', 'range with error ', island%range(k), part%range(k)
            if (abs(island%range(k)/part%range(k) - 1) > 1e-10_dp) error stop 'error of the share'
        end do
        ! No drive in narrow islands leaves a seed between them and the wide ones
        table%width = [0.02_dp, 0.03_dp, 0.9_dp]
        table%share = reshape([0.0_dp, 0.0_dp, 0.0_dp, share, share], [3, 3])
        table%error = 0*table%share
        island = driven(3, [2.05_dp, 0.9_dp], 0.6_dp, 0.0_dp, table)
        print '(a,f9.5)', 'seed ', island%seed
        if (island%seed < 0.02_dp .or. island%seed > 0.03_dp) error stop 'seed'
    end subroutine lost_share

    !> Large cylinder with the relative loss of shear by the bootstrap current at the resonance and
    !> the critical width of heat conduction or the table of the drift kinetics
    function driven(m, safety, loss, critical, table) result(island)
        integer, intent(in) :: m
        real(dp), intent(in) :: safety(2), loss, critical
        type(island_drive_t), intent(in), optional :: table
        type(saturated_island_t) :: island
        type(saturated_island_t), allocatable :: all(:)
        real(dp), parameter :: long = 40
        real(dp) :: radius, slope, wave
        type(island_drive_t), allocatable :: drives(:)
        integer :: status
        if (present(table)) drives = [table]
        radius = safety(2)*sqrt(m/safety(1) - 1)
        slope = -2*radius/safety(2)**2*safety(1)/real(m, dp)**2
        wave = m*abs(slope)/long
        ! d iota = long mu0 j/r for a current that is lost, and W_c^2 = 8 sqrt(ratio)/wave
        call saturated_islands(cylinder_t(a=1.0_dp, r0=long, profile=8, safety=safety), &
            1, [-m], [1], [4, 1], 8, 1.0_dp, 0.01_dp, all, status, &
            bootstrap=[(loss*abs(slope)*radius/long, i=0, 4)], &
            conduction=(critical**2*wave/8)**2, drives=drives)
        if (status /= ISLAND_OK) error stop 'driven island'
        island = all(1)
    end function driven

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
            print '(a,2i4,5f10.5)', '  m, n, rho, stiffness, width, range ', &
                all(i)%m, all(i)%n, all(i)%rho, all(i)%stiffness, all(i)%width, all(i)%range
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
