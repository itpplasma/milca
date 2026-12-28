!> Drift kinetics of islands in a circular tokamak (docs/island-kinetics.md) for kinetics.py:
!! reads one namelist &island per line, writes the status, the share of the bootstrap current
!! that the island loses and the error of the resolution
program island_kinetics_benchmark
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_island, only: island_field_t, island_plasma_t, island_grid_t, island_share
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: harmonics = 12, points = 200
    ! Inverse aspect ratio, collisionality, poloidal ion gyroradius and half-width over the minor
    ! radius, diffusion per transit in units of the gyroradius squared, electric over density
    ! gradient, temperature over density gradient, 1 with the change of |B| across the island
    real(dp) :: eps, collisionality, gyroradius, half, diffusion, electric, eta, drift
    integer :: m
    type(island_grid_t) :: grid
    namelist /island/ eps, collisionality, gyroradius, half, diffusion, electric, eta, drift, m, &
        grid
    type(island_field_t) :: field
    type(island_plasma_t) :: plasma
    real(dp) :: angle, b, share, error
    integer :: i, k, status
    character(1000) :: line
    do
        read (*, '(a)', iostat=status) line
        if (status /= 0) exit
        eps = 0.1_dp; collisionality = 0.05_dp; gyroradius = 0.02_dp; half = 0.02_dp
        diffusion = 0; electric = 0; eta = 1; drift = 1; m = 2
        grid = island_grid_t(harmonics=4, layers=2)
        read (line, nml=island)
        field = island_field_t()
        allocate (field%cosine(0:harmonics), field%sine(0:harmonics), &
            field%slope_cosine(0:harmonics), field%slope_sine(0:harmonics), source=0.0_dp)
        do i = 1, points
            angle = 2*pi*i/points; b = 1/(1 + eps*cos(angle))
            do k = 0, harmonics
                associate (c => merge(1, 2, k == 0)*cos(k*angle)/points)
                    field%cosine(k) = field%cosine(k) + c*b
                    field%slope_cosine(k) = field%slope_cosine(k) + c*drift*half*b*(b - 1)
                end associate
            end do
        end do
        ! Unit shear and density decaying over the minor radius
        plasma = island_plasma_t(shear=-half, m=m, ion_radius=gyroradius/half, density=-half, &
            ion_temperature=-eta*half, electron_temperature=-eta*half, potential=-electric*half)
        plasma%electron_radius = -plasma%ion_radius/plasma%speed
        plasma%ii = collisionality*eps**1.5_dp; plasma%ee = plasma%ii; plasma%ei = plasma%ii
        plasma%diffusion = diffusion*plasma%ion_radius**2
        call island_share(field, plasma, grid, share, error, status)
        print '(i2, 2f9.4)', status, share, error
    end do
end program island_kinetics_benchmark
