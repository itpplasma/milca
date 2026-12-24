program test_error_field
    ! Response of a free-boundary stellarator to a field that breaks its symmetry. Coils
    ! displaced or tilted as a whole take the plasma with them, which is exact at any shape
    ! and pressure. The perturbing field is the change of the coil field at fixed points,
    ! in the family n = 1 of a state with three field periods and window coils.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial
    use milca_spline_fourier_trust, only: sf_trust_solve
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, sf_direct_field_t
    use milca_spline_fourier_flux, only: sf_flux
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_coils_3d, only: coil_set_from_polylines
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_ideal_families, only: family_response
    use milca_vacuum_family, only: vacuum_matrix
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi, current = 0.3e6_dp
    character(5), parameter :: cases(2) = ['shift', 'tilt ']
    type(sf_map_t) :: map
    type(sf_direct_field_t) :: field
    type(vmec_flux_t) :: eq
    type(flux_space_t) :: space
    type(flux_point_t) :: e
    integer, parameter :: nfp = 3, nt = 32, np = 16, all = nt*np*nfp
    integer, allocatable :: m(:), n(:)
    complex(dp), allocatable :: vacuum(:, :), drive(:), x(:), edge(:), rigid(:)
    real(dp), allocatable :: at(:, :), b(:, :), grad(:, :, :), applied(:, :), exact(:)
    real(dp) :: skew, move(3), axis(3), error, largest, work
    integer :: i, j, k, c, ok
    call solve(map, field)
    call sf_flux(map, 61, 1.0_dp, eq)
    m = [((i, i=-7, 7), j=-2, 2)]
    n = [((nfp*j - 1, i=-7, 7), j=-2, 2)]
    allocate (at(3, all), b(3, all), grad(3, 3, all), applied(3, all), exact(all), &
        rigid(size(m)))
    do c = 1, 2
        do j = 1, nfp*np
            do i = 1, nt
                call eq%evaluate(1.0_dp, 2*pi*(i - 1)/nt, 2*pi*(j - 1)/(nfp*np), e)
                at(:, i + nt*(j - 1)) = e%x
            end do
        end do
        call field%field_jacobian(at, b, grad, ok)
        if (ok /= 0) error stop 'field'
        axis = [0.2_dp, 1.0_dp, 0.0_dp]
        do j = 1, nfp*np
            do i = 1, nt
                k = i + nt*(j - 1)
                move = [1.0_dp, 0.3_dp, 0.0_dp]
                if (c == 2) move = cross(axis, at(:, k))
                applied(:, k) = -matmul(grad(:, :, k), move)
                if (c == 2) applied(:, k) = applied(:, k) + cross(axis, b(:, k))
                call eq%evaluate(1.0_dp, 2*pi*(i - 1)/nt, 2*pi*(j - 1)/(nfp*np), e)
                exact(k) = dot_product(move, cross(e%xu(:, 2), e%xu(:, 3)))
            end do
        end do
        call vacuum_matrix(eq, nfp, m, n, nt, np, 1.0_dp, .false., vacuum, skew, ok, &
            applied=applied, drive=drive)
        if (ok /= 0) error stop 'vacuum'
        call flux_space_init(space, [(k/8.0_dp, k=0, 8)], 3, m, n, nfp, 32, 20, ok, vacuum=vacuum)
        if (ok /= 0) error stop 'space'
        call family_response(space, eq, 0.0_dp, 1.0_dp, 1e-8_dp, drive, x, ok)
        if (ok /= 0) error stop 'response'
        edge = x(space%radial_dof(space%nr, :))
        error = 0; largest = 0
        do k = 1, size(m)
            rigid(k) = 0
            do j = 1, nfp*np
                do i = 1, nt
                    rigid(k) = rigid(k) + exact(i + nt*(j - 1))/all*exp(cmplx(0, &
                        -2*pi*m(k)*(i - 1)/nt - 2*pi*n(k)*(j - 1)/(nfp*np), dp))
                end do
            end do
            ! The perturbed normal field. Its harmonics are the displacement times m iota + n,
            ! which at m = 6 and 7 is down to 0.02.
            error = max(error, abs((m(k)*e%iota + n(k))*(edge(k) - rigid(k))))
            largest = max(largest, abs((m(k)*e%iota + n(k))*rigid(k)))
        end do
        work = real(dot_product(edge, drive), dp)/real(dot_product(rigid, drive), dp) - 1
        print '(2a,3es10.2)', cases(c), ' field: largest harmonic, error of any, of the work', &
            largest, error/largest, work
        if (error > 2.5e-3_dp*largest .or. abs(work) > 2e-4_dp) error stop 'rigid displacement'
    end do
    print '(a)', 'PASS plasma follows its coils'
contains
    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    subroutine solve(map, field)
        type(sf_map_t), intent(out) :: map
        type(sf_direct_field_t), intent(out) :: field
        integer, parameter :: nloop = 24
        type(sf_vacuum_t) :: vac
        type(toroidal_profile_t) :: profile
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:2), zaxis(0:2), ring(3, 64), &
            x(3, 2*nloop + 4*nfp), a, turn
        integer :: status, i
        call sf_map_init(map, nfp, 5, 2, 6, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        profile%iota = [0.4_dp]; profile%pressure = [0.004_dp, -0.008_dp, 0.004_dp]
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        call sf_map_set_profiles(map, profile, 3.0_dp)
        map%current_target = current*map%rho**2*(2 - map%rho**2)
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= 0) error stop 'start'
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        do i = 1, nloop
            a = 2*pi*(i - 1)/nloop
            x(:, i) = [8*cos(a), 8*sin(a), 4.0_dp]
            x(:, nloop + i) = [8*cos(a), 8*sin(a), -4.0_dp]
        end do
        do i = 1, 4*nfp
            turn = 2*pi*((i - 1)/4)/nfp
            a = merge(8.5_dp, 6.5_dp, any(mod(i - 1, 4) == [1, 2]))
            x(:, 2*nloop + i) = [a*cos(turn), a*sin(turn), 0.0_dp] &
                + merge(2.0_dp, -2.0_dp, mod(i - 1, 4) > 1)*[-sin(turn), cos(turn), 0.0_dp]
        end do
        call coil_set_from_polylines(field%coils, [nloop, nloop, (4, i=1, nfp)], x, status=status)
        if (status /= 0) error stop 'coils'
        field%weight = [2.8e5_dp, 2.8e5_dp, (3.5e5_dp, i=1, nfp)]; field%wire = 3
        allocate (field%y(3, 0), field%q(0))
        do i = 1, size(ring, 2)
            ring(:, i) = 3*[cos(2*pi*(i - 1)/64), sin(2*pi*(i - 1)/64), 0.0_dp]
        end do
        call sf_vacuum_init(vac, map, field, ring, status)
        if (status /= 0) error stop 'vacuum'
        vac%nystrom_grid = [24, 16]; vac%circulation = mu0*current
        options%max_iterations = 200
        options%gradient_tolerance = 1e-10_dp; options%relative_tolerance = 0
        call sf_trust_solve(map, vac, options, result, status, slice=.true.)
        if (status /= 0 .or. result%status /= 0) error stop 'equilibrium'
    end subroutine solve
end program test_error_field
