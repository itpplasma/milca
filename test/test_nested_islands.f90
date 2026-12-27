program test_nested_islands
    !! Island of a given width in an equilibrium with nested surfaces elsewhere
    !! (docs/current-sheet-equilibrium.md#relaxed-region): pinch as a torus with R0 = 100 a and 100
    !! field periods, against the separatrix of the helical flux in the relaxed region. At that
    !! aspect ratio the field depends on 2 theta - 100 phi alone, up to 1e-2.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_set_profiles, sf_map_initial, sf_map_report_t
    use milca_spline_fourier_trust, only: sf_trust_problem_t, sf_trust_init
    use milca_mrx_beltrami, only: mrx_flux_density
    use milca_nested_solver, only: nested_fixed_boundary, nested_options_t
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_island_width, only: saturated_island_t
    use milca_nested_islands, only: nested_islands
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), wanted = 0.2_dp, resonance = sqrt(0.5_dp)
    integer :: failures = 0, status
    type(sf_map_t) :: ideal, map
    type(toroidal_profile_t) :: profile
    type(sf_map_report_t) :: report
    type(nested_options_t) :: options
    type(saturated_island_t) :: islands(2)
    real(dp), allocatable :: width(:)
    real(dp) :: boundary(4, 0:0, 0:1)
    call sf_map_init(ideal, 100, 4, 1, 6, 5, 0, 0, 0, status, harmonic=.true.)
    profile%iota = [60.0_dp, -20.0_dp]; profile%pressure = [0.0_dp]
    call sf_map_set_profiles(ideal, profile, pi)
    boundary = 0; boundary(1, 0, 0) = 100; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
    call sf_map_set_boundary(ideal, boundary, 0, status)
    call sf_map_initial(ideal, [100.0_dp], [0.0_dp], status)
    options%tolerance = 1.0e-8_dp; options%max_iterations = 300
    call nested_fixed_boundary(ideal, options, report, status)
    call check('nested state', real(status, dp), 0.0_dp)
    ! The second one is stable and gets no region
    islands%m = [2, 3]; islands%n = [-100, -160]
    islands%rho = [resonance, 0.9_dp]; islands%width = [wanted, 0.0_dp]
    call nested_islands(ideal, islands, options, map, width, report, status, accuracy=0.02_dp)
    call check('islands', real(status, dp), 0.0_dp)
    call check('one region', abs(real(size(width) - 1, dp)), 0.0_dp)
    call check('width', abs(width(1)/wanted - 1), 0.02_dp)
    ! The pendulum of the module leaves out the change of the shear across the island
    call check('width of the separatrix', abs(separatrix()/width(1) - 1), 0.05_dp)
    if (failures > 0) error stop 1
contains
    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        print '(a,2(a,es10.3))', merge('ok   ', 'FAIL ', value <= limit), name//' ', value, &
            ' <= ', limit
        if (.not. value <= limit) failures = failures + 1
    end subroutine check

    function separatrix() result(full)
        !! Full width in rho at the O-point, from the toroidal flux between the two points where the
        !! helical flux f equals that of the X-point. With the field averaged along the helix
        !! u = 2 theta - 100 phi and the Jacobian J:
        !!     df/drho = J (B^theta - 50 B^phi), df/dtheta = -J B^rho.
        real(dp) :: full
        integer, parameter :: angles = 180, waves = 3
        type(sf_trust_problem_t) :: problem
        real(dp), allocatable :: x(:), b(:, :, :, :), f(:, :), a(:, :), mean(:)
        complex(dp), allocatable :: c(:, :, :)
        real(dp) :: energy, edge(2), level, t, step
        integer :: i, j, k, r, o, side, local
        call sf_trust_init(problem, map, x=x, status=local)
        call problem%evaluate(x, energy, local)
        associate (shell => problem%relaxed(1)%shell)
            allocate (b(shell%ntheta, shell%nphi, 3, shell%nrad), c(0:waves, 3, shell%nrad))
            allocate (f(shell%nrad, angles), a(shell%nrad, angles), mean(shell%nrad))
            call mrx_flux_density(problem%relaxed(1)%field, shell, b)
            c = 0
            do k = 0, waves
                do j = 1, shell%nphi
                    do i = 1, shell%ntheta
                        c(k, :, :) = c(k, :, :) + b(i, j, :, :)/(shell%ntheta*shell%nphi) &
                            *exp(cmplx(0, -k*(2*shell%theta(i) - 100*shell%phi(j)), dp))
                    end do
                end do
            end do
            mean = 0; a = 0
            do r = 2, shell%nrad
                step = shell%rho(r) - shell%rho(r - 1)
                mean(r) = mean(r - 1) + step*sum(real(c(0, 2, r - 1:r) - 50*c(0, 3, r - 1:r)))/2
                do j = 1, angles
                    a(r, j) = a(r - 1, j) + step*(wave(c(:, 3, r - 1), j) + wave(c(:, 3, r), j))/2
                end do
            end do
            do j = 1, angles
                do r = 1, shell%nrad
                    f(r, j) = mean(r) + wave([(0.0_dp, 0.0_dp), &
                        (cmplx(0, 0.5_dp/k, dp)*c(k, 1, r), k=1, waves)], j)
                end do
            end do
        end associate
        ! In rho f has one extremum. As a minimum it is lowest at the O- and highest at the X-point
        if (mean(size(mean)/2) > mean(1)) f = -f
        o = minloc(minval(f, 1), 1); level = min(maxval(minval(f, 1)), f(1, o), f(size(f, 1), o))
        do side = -1, 1, 2
            r = minloc(f(:, o), 1)
            do while (f(r, o) < level)
                r = r + side
            end do
            t = (level - f(r - side, o))/(f(r, o) - f(r - side, o))
            edge((side + 3)/2) = a(r - side, o) + t*(a(r, o) - a(r - side, o))
        end do
        ! The flux per angle is rho^2/2
        full = abs(edge(2) - edge(1))/resonance
    end function separatrix

    pure real(dp) function wave(c, j)
        complex(dp), intent(in) :: c(0:)
        integer, intent(in) :: j
        integer :: k
        wave = real(c(0)) + 2*sum([(real(c(k)*exp(cmplx(0, k*pi*j/90, dp))), k=1, ubound(c, 1))])
    end function wave
end program test_nested_islands
