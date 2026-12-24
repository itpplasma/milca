program spline_fourier
    ! Fixed-boundary three-period stellarator on the spline-Fourier map:
    ! R, Z and lambda are cubic B-splines in rho times Fourier modes in
    ! (theta, phi). Solves without and with pressure and writes
    ! spline_fourier_surfaces.svg.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_solve, sf_map_point, &
        sf_map_report_t, SF_OK
    use milca_toroidal_profile, only: toroidal_profile_t
    use fortplot, only: figure, subplot, plot, xlabel, ylabel, title, legend, savefig
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: nfp = 3, mpol = 3, ntor = 2, degree = 3
    real(dp), parameter :: beta(2) = [0.0_dp, 1e-3_dp]
    character(len=*), parameter :: case_name(2) = ['p = 0 ', 'p > 0 ']
    real(dp), parameter :: colour(3, 2) = reshape([0.12_dp, 0.47_dp, 0.71_dp, &
        1.0_dp, 0.5_dp, 0.05_dp], [3, 2])
    type(sf_map_t) :: map
    real(dp) :: phi, last_energy
    integer :: c, panel, nelem, last_iterations

    print '(a)', 'pressure  elements  Newton steps  W                       R_axis(phi=0)'
    call figure(figsize=[8.0_dp, 4.5_dp])
    do c = 1, 2
        do nelem = 2, 8, 2
            call solve(beta(c), nelem)
            print '(a8,i8,i12,es24.15,f16.10)', case_name(c), nelem, last_iterations, &
                last_energy, axis_r(0.0_dp)
        end do
        do panel = 1, 2
            phi = (panel - 1)*pi/nfp
            call subplot(1, 2, panel)
            call draw_surfaces(phi, colour(:, c), case_name(c))
        end do
    end do
    do panel = 1, 2
        call subplot(1, 2, panel)
        call xlabel('R'); call ylabel('Z')
        if (panel == 1) then
            call title('phi = 0')
            call legend()
        else
            call title('phi = pi/3')
        end if
    end do
    call savefig('spline_fourier_surfaces.svg')

contains

    subroutine solve(p0, nelem)
        real(dp), intent(in) :: p0
        integer, intent(in) :: nelem
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        real(dp) :: bnd(4, -1:1, 0:1)
        integer :: status
        call sf_map_init(map, nfp, mpol, ntor, nelem, degree, 0, 0, 0, status)
        if (status /= SF_OK) error stop 'init'
        ! iota = 0.8 + 0.1 s, mu0 p = p0 (1 - s)^2
        profile%iota = [0.8_dp, 0.1_dp]
        profile%pressure = p0*[1.0_dp, -2.0_dp, 1.0_dp]
        call sf_map_set_profiles(map, profile, 1.0_dp)
        ! R = 5 + cos(theta) + 0.3 cos(theta + 3 phi), Z = sin(theta) - 0.3 sin(theta + 3 phi)
        bnd = 0
        bnd(1, 0, 0) = 5; bnd(1, 0, 1) = 1; bnd(4, 0, 1) = 1
        bnd(1, -1, 1) = 0.3_dp; bnd(4, -1, 1) = -0.3_dp
        call sf_map_set_boundary(map, bnd, 1, status)
        call sf_map_initial(map, [5.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], status)
        call sf_map_solve(map, 1e-10_dp, 200, report, status)
        if (status /= SF_OK) error stop 'Newton did not converge'
        last_iterations = report%iterations
        last_energy = report%energy
    end subroutine solve

    real(dp) function axis_r(phi)
        real(dp), intent(in) :: phi
        real(dp) :: x(3), b(3), jac
        integer :: status
        call sf_map_point(map, 0.0_dp, 0.0_dp, phi, x, b, jac, status)
        axis_r = x(1)
    end function axis_r

    subroutine draw_surfaces(phi, colour, label)
        ! Images of the circles rho = 0.2, 0.4, ..., 1 and of the axis.
        real(dp), intent(in) :: phi
        real(dp), intent(in) :: colour(3)
        character(len=*), intent(in) :: label
        real(dp) :: x(3), b(3), jac, r(129), z(129)
        integer :: k, it, status
        do k = 1, 5
            do it = 1, 129
                call sf_map_point(map, 0.2_dp*k, 2*pi*(it - 1)/128, phi, x, b, jac, status)
                r(it) = x(1); z(it) = x(2)
            end do
            if (k == 5) then
                call plot(r, z, color=colour, label=trim(label))
            else
                call plot(r, z, color=colour)
            end if
        end do
        call sf_map_point(map, 0.0_dp, 0.0_dp, phi, x, b, jac, status)
        call plot([x(1)], [x(2)], color=colour, marker='o', linestyle='None')
    end subroutine draw_surfaces

end program spline_fourier
