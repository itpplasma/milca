program benchmark_thin_wall
    ! Decay times and response to a coil for the meshes of meshes.py, in the format
    ! of thincurr.py.
    !   benchmark_thin_wall MESH OUTPUT
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_thin_wall, only: thin_wall_t, thin_wall_build, thin_wall_inductance, &
        thin_wall_resistance, thin_wall_decay, thin_wall_linkage
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu = 4e-7_dp*pi, omega = 2e3_dp*pi
    type(thin_wall_t) :: wall
    real(dp), allocatable :: x(:, :), inductance(:, :), resistance(:, :), time(:), &
        current(:, :), coil(:), loop(:)
    integer, allocatable :: t(:, :)
    complex(dp) :: flux
    character(1024) :: path
    real(dp) :: center(3), above
    integer :: unit, nv, nt, status, j
    call get_command_argument(1, path)
    open (newunit=unit, file=path, status='old', action='read')
    read (unit, *) nv, nt
    allocate (x(3, nv), t(3, nt))
    read (unit, *) x
    read (unit, *) t
    close (unit)
    call thin_wall_build(x, t, wall, status)
    if (status /= 0) error stop 'mesh is not a surface'
    call thin_wall_inductance(wall, mu, inductance, status)
    if (status /= 0) error stop 'inductance'
    call thin_wall_resistance(wall, spread(2e-5_dp, 1, nt), resistance)
    call thin_wall_decay(inductance, resistance, time, current, status)
    if (status /= 0) error stop 'eigenvalues'
    if (maxval(x(1, :)) > 3) then
        center = [3.0_dp, 0.0_dp, 1.6_dp]
    else if (maxval(x(3, :)) - minval(x(3, :)) > 0) then
        center = [0.0_dp, 0.0_dp, 1.0_dp]
    else
        center = [0.0_dp, 0.0_dp, 0.3_dp]
    end if
    call thin_wall_linkage(wall, mu, circle(center), coil)
    above = center(3) + 0.2_dp
    call thin_wall_linkage(wall, mu, circle([center(:2), above]), loop)
    ! i omega (L I + coil) + R I = 0 in the decaying currents
    coil = matmul(coil, current); loop = matmul(loop, current)
    flux = -sum(loop*coil*cmplx(0, omega, dp)/cmplx(1.0_dp, omega*time, dp))
    call get_command_argument(2, path)
    open (newunit=unit, file=path, status='replace', action='write')
    write (unit, '(i0, a, i0, a)') wall%unknowns, ' unknowns, ', wall%handles, ' handles'
    write (unit, '(2es18.10)') real(flux), aimag(flux)
    write (unit, '(es18.10)') (time(j), j=1, min(100, size(time)))
    close (unit)
contains
    function circle(center) result(path)
        real(dp), intent(in) :: center(3)
        real(dp) :: path(3, 80), angle
        integer :: i
        do i = 1, 80
            angle = 2*pi*(i - 1)/80
            path(:, i) = center + 0.4_dp*[cos(angle), sin(angle), 0.0_dp]
        end do
    end function circle
end program benchmark_thin_wall
