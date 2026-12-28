program test_island_drive
    ! Input of the drift kinetics of an island from a surface (docs/island-kinetics.md) against the
    ! formulas of a circular tokamak and its isomorphism with a quasi-helical field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t
    use milca_dk_island, only: island_field_t, island_plasma_t
    use milca_island_drive, only: island_surface_t, island_kinetics
    implicit none
    ! B = 2.5 T, R0 = 3 m, a = 1 m, r = 0.6 m, q = 2, d q/d r = 2/m
    real(dp), parameter :: major = 3, r = 0.6_dp, q = 2, field0 = 2.5_dp, width = 0.05_dp
    real(dp), parameter :: density = 4e19_dp, electron = 3e3_dp, ion = 2e3_dp, z = 1.7_dp
    type(bootstrap_plasma_t) :: plasma
    type(island_surface_t) :: tokamak, helical
    type(island_plasma_t) :: k, h
    type(island_field_t) :: field
    real(dp) :: speed, gyroradius, transit
    ! Slopes in s = r^2
    plasma%density = density*[1.36_dp, -1.0_dp]; plasma%electron = electron*[1.72_dp, -2.0_dp]
    plasma%ion = ion*[2.08_dp, -3.0_dp]; plasma%z = z
    tokamak%average = bootstrap_surface_t(s=r**2, psi_s=field0/2, iota=1/q, g=field0*major)
    tokamak%reference = field0; tokamak%shear = -2/q**2; tokamak%gradient = 1
    allocate (tokamak%field%cosine(0:1), tokamak%field%sine(0:1), tokamak%field%slope_cosine(0:1), &
        tokamak%field%slope_sine(0:1), source=1.0_dp)
    call island_kinetics(tokamak, plasma, 1, 2.0_dp, 1.5_dp, 2, width, field, k)
    ! sqrt(2 T/m) of 2 keV and 2 u, m v/(e B) q R0/r
    speed = 4.3928e5_dp; gyroradius = 3.6420e-3_dp*q*major/r; transit = q*major/speed
    call compare('gyroradius', k%ion_radius, gyroradius/(width/2))
    call compare('shear', k%shear, -2/q*width/2)
    call compare('density', k%density, -2*r*width/2)
    call compare('electron temperature', k%electron_temperature, -4*r*width/2)
    call compare('ion temperature', k%ion_temperature, -6*r*width/2)
    call compare('diffusion', k%diffusion, 1.5_dp*transit/(width/2)**2)
    call compare('electron speed', k%speed, sqrt(electron/ion*3645.78_dp))
    call compare('electron gyroradius', k%electron_radius, -k%ion_radius*electron/ion/k%speed)
    call compare('drift', field%slope_cosine(1), width/2)
    ! Collisionality of Sauter et al., doi:10.1063/1.873240, (18b) and (18c) with Braginskii's
    ! rates, 4/(3 sqrt(pi)) of these
    call compare('collisions of ions', k%ii*0.75225_dp, 4.90e-18_dp*q*major*density*z &
        *(30 - log(sqrt(density)/ion**1.5_dp))/ion**2)
    call compare('collisions with ions', k%ei*0.75225_dp, 4.90e-18_dp*q*major*density*z &
        *(31.3_dp - log(sqrt(density)/electron))/electron**2)
    call compare('collisions of electrons', k%ee*z, k%ei)
    ! B(theta - 4 phi) with the same transform relative to the symmetry: G + N I and G + iota I
    ! have to agree with G of the tokamak
    helical = tokamak
    helical%average%iota = 4 + 1/q
    plasma%helicity = 1
    call island_kinetics(helical, plasma, 4, 2.0_dp, 1.5_dp, 2, width, field, h)
    call compare('isomorphism, gyroradius', h%ion_radius, k%ion_radius)
    call compare('isomorphism, shear', h%shear, k%shear)
    call compare('isomorphism, collisions', h%ei, k%ei)
    print '(a)', 'PASS island drive'
contains
    subroutine compare(name, value, exact)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, exact
        print '(a,3es13.5)', name//' ', value, exact, value/exact - 1
        if (.not. abs(value/exact - 1) < 2e-3_dp) error stop 'deviation'
    end subroutine compare
end program test_island_drive
