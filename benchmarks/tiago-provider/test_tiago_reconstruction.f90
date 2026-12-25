program test_tiago_reconstruction
    ! Coil currents, plasma current, pressure, flux and position of a three-dimensional free-
    ! boundary plasma from synthetic magnetic signals with noise. Coils and plasma are displaced
    ! as a whole, which the truth contains exactly as the opposite displacement of the sensors. The signals come from a state with
    ! more harmonics and elements than the fit has. Differences of re-solved equilibria check
    ! the Jacobian. With a file name as argument the program writes the signals of the truth
    ! without shift and their Jacobian for vmecpp_signals.py and ends.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_status, only: fortnum_status_t
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_tiago_magnetics, only: magnetic_sensors_t
    use milca_tiago_nested_posterior, only: nested_posterior_t
    use tiago_inference_engines, only: map_fit, laplace, laplace_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), noise = 3e-3_dp, &
        h(8) = [1e-3_dp, 1e-3_dp, 1e-3_dp, 1e-3_dp, 1e-3_dp, 1e-3_dp, 0.5_dp, 0.5_dp]
    integer, parameter :: probes = 12, planes = 2, loops = 6, turns = 120, nloop = 24
    character(16), parameter :: names(8) = [character(16) :: 'loop current', 'window current', &
        'plasma current 1', 'plasma current 2', 'axis pressure', 'edge flux', &
        'shift along x', 'shift along y']
    real(dp), parameter :: truth(8) = [1.05_dp, 0.93_dp, 1.04_dp, 0.95_dp, 1.10_dp, 0.98_dp, &
        0.8_dp, -0.5_dp], centimetre = 0.01_dp
    type(nested_posterior_t) :: fine, model
    type(laplace_t) :: fit
    type(rng_t) :: rng
    type(fortnum_status_t) :: seeded
    character(:), allocatable :: message
    real(dp), allocatable :: exact(:), signal(:), jac(:, :), up(:), down(:), z(:)
    real(dp), parameter :: start(8) = [1, 1, 1, 1, 1, 1, 0, 0]
    real(dp) :: theta(8), current(2), error, deviation
    integer :: k, steps, signals
    logical :: ok, converged
    if (command_argument_count() == 1) then
        call write_signals()
        stop
    end if
    call setup(fine, 5, 2, 7, [28, 16], -centimetre*[truth(7:8), 0.0_dp])
    call fine%predict([truth(:6), 0.0_dp, 0.0_dp], exact, ok)
    if (.not. ok) error stop 'truth'
    call setup(model, 4, 1, 5, [20, 12], [0.0_dp, 0.0_dp, 0.0_dp])
    signals = size(exact)
    allocate (model%sigma(signals), z(signals))
    model%sigma(:planes*probes) = noise*maxval(abs(exact(:planes*probes)))
    model%sigma(planes*probes + 1:signals - 1) = &
        noise*maxval(abs(exact(planes*probes + 1:signals - 1)))
    model%sigma(signals) = noise*abs(exact(signals))
    call model%predict(truth, signal, ok)
    if (.not. ok) error stop 'coarse truth'
    print '(a,es10.2)', 'largest error of the fit resolution over the noise', &
        maxval(abs(signal - exact)/model%sigma)
    call rng_seed(rng, 1_int64, seeded)
    do k = 1, signals
        call rng_normal(rng, z(k))
    end do
    model%observed = exact + model%sigma*z

    theta = start
    call model%predict(theta, signal, ok, jac)
    if (.not. ok) error stop 'Jacobian'
    do k = 1, 8
        theta = start; theta(k) = start(k) + h(k)
        call model%predict(theta, up, ok)
        theta(k) = start(k) - h(k)
        call model%predict(theta, down, ok)
        error = maxval(abs((up - down)/(2*h(k)) - jac(:, k)))/maxval(abs(jac(:, k)))
        print '(2a,es10.2)', names(k), ' Jacobian against differences', error
        ! Each solve places the exterior source surface anew, which changes differences by up
        ! to 3e-2. spline_fourier_current_sensitivity_free holds it and reaches 1e-9.
        if (.not. error < 3e-2_dp) error stop 'Jacobian'
    end do
    theta = start
    call map_fit(model, theta, 20, steps, message, converged, 1e-4_dp)
    print '(a,i0,a)', message//' after ', steps, ' steps'
    if (.not. converged) error stop 'fit'
    call laplace(model, theta, fit)
    if (fit%info /= 0) error stop 'covariance'
    print '(a)', 'parameter / truth, found, standard deviation, error over it'
    do k = 1, 8
        print '(a,3f12.6,f8.2)', names(k), truth(k), theta(k), sqrt(fit%cov(k, k)), &
            (theta(k) - truth(k))/sqrt(fit%cov(k, k))
    end do
    print '(a,f8.2,a,i0)', 'chi**2 ', fit%chi2, ' of ', signals
    ! Four standard deviations are exceeded by chance once in 16000 numbers.
    if (any(abs([(theta(k) - truth(k), k=1, 8)]) > 4*sqrt([(fit%cov(k, k), k=1, 8)]))) &
        error stop 'parameters'
    if (abs(fit%chi2 - signals) > 4*sqrt(2.0_dp*signals)) error stop 'misfit'
    ! Signals outside the plasma fix its total current and hardly the profile of it.
    current = model%unit(3:4)
    error = dot_product(current, theta(3:4) - truth(3:4))/dot_product(current, truth(3:4))
    deviation = sqrt(dot_product(current, matmul(fit%cov(3:4, 3:4), current))) &
        /dot_product(current, truth(3:4))
    print '(a,2es10.2)', 'total current: relative error, standard deviation', error, deviation
    if (abs(error) > 4*deviation .or. deviation > 1e-2_dp) error stop 'total current'
contains
    subroutine write_signals()
        character(512) :: name
        integer :: unit, i
        call get_command_argument(1, name)
        call setup(fine, 5, 2, 7, [28, 16], [0.0_dp, 0.0_dp, 0.0_dp])
        call fine%predict([truth(:6), 0.0_dp, 0.0_dp], exact, ok, jac)
        if (.not. ok) error stop 'signals'
        open (newunit=unit, file=trim(name), status='replace', action='write')
        do i = 1, size(exact)
            write (unit, '(7es22.13)') exact(i), jac(i, 1:6)
        end do
        close (unit)
    end subroutine write_signals

    subroutine setup(self, mpol, ntor, nelem, grid, moved)
        type(nested_posterior_t), intent(out) :: self
        integer, intent(in) :: mpol, ntor, nelem, grid(2)
        real(dp), intent(in) :: moved(3)
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:ntor), zaxis(0:ntor)
        integer :: status, i
        self%groups = 2
        self%unit = [5.6e5_dp, 4.5e5_dp, 1.1e6_dp, -0.55e6_dp, 0.015_dp, 3.0_dp, 1.0_dp, 1.0_dp]
        self%prior_mean = start; self%prior_sd = [(0.3_dp, i=1, 6), 1.0_dp, 1.0_dp]
        self%pressure_shape = [1.0_dp, -2.0_dp, 1.0_dp]
        self%wire = 3; self%vacuum_grid = grid
        call coils(self); call sensors(self%sensors)
        self%sensors%probe_points = self%sensors%probe_points &
            + spread(moved, 2, size(self%sensors%probe_points, 2))
        self%sensors%loop_points = self%sensors%loop_points &
            + spread(moved, 2, size(self%sensors%loop_points, 2))
        allocate (self%patterns(3, size(self%vertices, 2), 2), source=0.0_dp)
        self%patterns(1, :, 1) = centimetre; self%patterns(2, :, 2) = centimetre
        self%wire_moves = reshape([centimetre, 0.0_dp, 0.0_dp, 0.0_dp, centimetre, 0.0_dp], [3, 2])
        call sf_map_init(map, 2, mpol, ntor, nelem, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        profile%iota = [0.7_dp, -0.2_dp]; profile%pressure = 0.015_dp*self%pressure_shape
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        call sf_map_set_profiles(map, profile, 3.0_dp)
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= 0) error stop 'start'
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        call self%init(map, 3.0_dp, status)
        if (status /= 0) error stop 'vacuum'
    end subroutine setup

    subroutine coils(self)
        ! Two loops for the vertical field and one window coil per field period
        type(nested_posterior_t), intent(inout) :: self
        real(dp) :: x(3, 2*nloop + 8), a
        integer :: i
        do i = 1, nloop
            a = 2*pi*(i - 1)/nloop
            x(:, i) = [8*cos(a), 8*sin(a), 4.0_dp]
            x(:, nloop + i) = [8*cos(a), 8*sin(a), -4.0_dp]
        end do
        x(:, 2*nloop + 1:2*nloop + 4) = reshape([5.0_dp, -1.5_dp, 0.0_dp, 7.0_dp, -1.5_dp, &
            0.0_dp, 7.0_dp, 1.5_dp, 0.0_dp, 5.0_dp, 1.5_dp, 0.0_dp], [3, 4])
        x(:, 2*nloop + 5:) = x(:, 2*nloop + 1:2*nloop + 4)
        x(1:2, 2*nloop + 5:) = -x(1:2, 2*nloop + 5:)
        self%vertices = x; self%sizes = [nloop, nloop, 4, 4]; self%group = [1, 1, 2, 2]
    end subroutine coils

    subroutine sensors(set)
        ! Probes along and across a circle around the plasma in two planes, toroidal flux
        ! loops on the same circle and a Rogowski coil
        type(magnetic_sensors_t), intent(out) :: set
        real(dp), parameter :: major = 3.1_dp, minor = 1.6_dp
        real(dp) :: a, phi, r, z, along(2)
        integer :: i, j, k, n
        n = planes*probes
        set%signals = n + loops + 1
        allocate (set%probe_points(3, n + turns), set%probe_axes(3, n + turns), &
            set%loop_points(3, loops*turns), set%loop_steps(3, loops*turns))
        set%probe_owner = [(i, i=1, n), (n + loops + 1, i=1, turns)]
        set%loop_owner = [((n + j, i=1, turns), j=1, loops)]
        do j = 1, planes
            do i = 1, probes
                k = (j - 1)*probes + i; a = 2*pi*(i - 0.5_dp)/probes; phi = 0.5_dp*pi*(j - 1)
                along = merge([-sin(a), cos(a)], [cos(a), sin(a)], mod(i, 2) == 0)
                set%probe_points(:, k) = [(major + minor*cos(a))*[cos(phi), sin(phi)], &
                    minor*sin(a)]
                set%probe_axes(:, k) = [along(1)*[cos(phi), sin(phi)], along(2)]
            end do
        end do
        do i = 1, turns
            a = 2*pi*(i - 0.5_dp)/turns
            set%probe_points(:, n + i) = [major + minor*cos(a), 0.0_dp, minor*sin(a)]
            set%probe_axes(:, n + i) = 2*pi*minor/turns*[-sin(a), 0.0_dp, cos(a)]
            do j = 1, loops
                phi = 2*pi*(j - 0.5_dp)/loops
                r = major + minor*cos(phi); z = minor*sin(phi); k = (j - 1)*turns + i
                set%loop_points(:, k) = [r*cos(a), r*sin(a), z]
                set%loop_steps(:, k) = 2*pi*r/turns*[-sin(a), cos(a), 0.0_dp]
            end do
        end do
    end subroutine sensors
end program test_tiago_reconstruction
