program test_mrx_island
    ! Width of an island chain in a relaxed region against the helical flux of a cylinder.
    ! Vacuum field between the circle r1 and r2 + eps cos(2 theta - 2 phi) with
    ! B_theta/B_z = rs^2/(R0 r), which closes after one turn at rs. With u = 2 theta - 2 phi,
    ! r B_r = dF/du and 2 B_theta - 2 (r/R0) B_z = -dF/dr give
    !     F = -2 rs^2 log(r)/R0 + r^2/R0 + g (r^2/r1^2 - r1^2/r^2) cos(u),
    ! constant along the lines and on the boundary, which fixes g. The separatrix is the F of
    ! the X line at u = pi. Torus and cylinder differ by O((r2/R0)^2) in the mean of the
    ! chains at theta = 0 and pi, the first order has opposite sign there.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, MRX_EQ_OK
    use milca_mrx_island, only: mrx_island_t, mrx_eq_islands
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), r1 = 0.55_dp, r2 = 1, rs = 0.7_dp, eps = 2e-3_dp
    if (.not. abs(deviation(10.0_dp)) < 4e-3_dp) error stop 'width is off the helical flux at R0 = 10'
    if (.not. abs(deviation(20.0_dp)) < 1.5e-3_dp) error stop 'width is off the helical flux at R0 = 20'
contains
    real(dp) function deviation(major)
        real(dp), intent(in) :: major
        integer, parameter :: mpol = 6, ntor = 1
        type(mrx_equilibrium_t) :: eq
        type(mrx_island_t), allocatable :: islands(:)
        real(dp), allocatable :: x(:, :, :), f(:)
        real(dp) :: psi_t(2), psi_p(2), g, x_line, separatrix, edge(2)
        integer :: status
        allocate (x((1 + ntor) + mpol*(2*ntor + 1), 2, 2))
        x = 0
        x(at(0, 0), 1, :) = major
        x(at(1, 0), 1, :) = [r1, r2]
        x(at(1, 0), 2, :) = [r1, r2]
        x(at(3, 1), :, 2) = eps/2
        x(at(1, 1), :, 2) = [eps, -eps]/2
        psi_t = pi*[r1**2, r2**2 - r1**2]
        psi_p = 2*pi*[0.0_dp, rs**2*log(r2/r1)]
        call mrx_eq_init(eq, 2, mpol, ntor, 8, 4, x, [major, 0.0_dp], [0.0_dp, 0.0_dp], &
            [-0.6_dp/major, 0.0_dp], &
            [0.0_dp, 0.0_dp], psi_t, psi_p, status)
        if (status /= MRX_EQ_OK) error stop 'init'
        allocate (f(size(eq%kmode)))
        call mrx_eq_residual(eq, f, status)
        if (status /= MRX_EQ_OK) error stop 'field'
        call mrx_eq_islands(eq, 1, 200, islands)
        if (size(islands) /= 0) error stop 'the axis counts as an island'
        call mrx_eq_islands(eq, 2, 200, islands)
        if (size(islands) /= 2) error stop 'two chains expected'
        if (any(islands%status /= 0)) error stop 'edges'
        if (any((islands%edge(1) - islands%r)*(islands%edge(2) - islands%r) >= 0)) &
            error stop 'the edges do not enclose the O line'
        ! F(r2 + eps cos(u), u) = const to first order in eps
        g = -eps*(2*r2 - 2*rs**2/r2)/major/(r2**2/r1**2 - r1**2/r2**2)
        x_line = root(slope, rs - 0.05_dp, rs + 0.05_dp, -1, 0.0_dp, g, major)
        separatrix = helical(x_line, -1, g, major)
        edge = [root(helical, r1, rs, 1, separatrix, g, major), root(helical, rs, r2, 1, separatrix, g, major)]
        deviation = (abs(islands(1)%edge(2) - islands(1)%edge(1)) + abs(islands(2)%edge(2) - islands(2)%edge(1)))/2 &
            /(edge(2) - edge(1)) - 1
        print '(a,f5.1,a,2f9.6,a,f9.6,a,es10.3,a,2es9.2)', 'R0 ', major, '  widths ', &
            abs(islands%edge(2) - islands%edge(1)), '  helical flux ', edge(2) - edge(1), '  deviation ', deviation, &
            '  error of the traces ', islands%error
    end function deviation

    !> Place of the harmonic (m, n) in the coefficients of the map
    integer function at(m, n)
        integer, intent(in) :: m, n
        at = merge(1 + n, 1 + 3*m + n, m == 0)
    end function at

    real(dp) function helical(r, side, g, major)
        real(dp), intent(in) :: r, g, major
        integer, intent(in) :: side
        helical = (r**2 - 2*rs**2*log(r))/major + side*g*(r**2/r1**2 - r1**2/r**2)
    end function helical

    real(dp) function slope(r, side, g, major)
        real(dp), intent(in) :: r, g, major
        integer, intent(in) :: side
        slope = (2*r - 2*rs**2/r)/major + side*g*(2*r/r1**2 + 2*r1**2/r**3)
    end function slope

    !> Radius in [a, b] where f equals level on cos(u) = side
    real(dp) function root(f, a, b, side, level, g, major)
        interface
            real(dp) function f(r, side, g, major)
                import :: dp
                real(dp), intent(in) :: r, g, major
                integer, intent(in) :: side
            end function f
        end interface
        real(dp), intent(in) :: a, b, level, g, major
        integer, intent(in) :: side
        real(dp) :: low, high, above
        integer :: i
        low = a; high = b
        above = f(b, side, g, major) - level
        do i = 1, 60
            root = (low + high)/2
            if ((f(root, side, g, major) - level)*above > 0) then
                high = root
            else
                low = root
            end if
        end do
    end function root
end program test_mrx_island
