program test_plasma_response
    !! Numbers of a plasma under changes of its transport against similar plasmas, the solution with the same
    !! turbulence given, and a cold plasma with closed averages
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_plasma_response
    use milca_profile_case, only: profile_case_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi, qe = 1.602176634e-19_dp, amu = 1.66053907e-27_dp
    logical :: failed = .false.
    call similarity()
    call feedback()
    call barrier()
    call cold()
    if (failed) error stop 1
contains
    subroutine similarity()
        !! Without collisions and radiation the turbulent flux through similar surfaces is n T^(5/2)/B^2 S. A
        !! plasma with this power keeps the shape of its profiles, whatever size, field, density and temperature are
        real(dp), parameter :: size = 2, field = 1.5_dp, density = 1.3_dp, temperature = 0.7_dp
        type(plasma_t) :: one, two
        type(size_law_t) :: law
        real(dp) :: a(responses), b(responses), none(changes), gyro, power, beta
        logical :: good(2)
        law%size = 0.4_dp; law%beta = -0.2_dp; law%critical = 1/120.0_dp; none = 0
        call plasma(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, one)
        call plasma_response(one, none, law, a, good(1))
        call check('gyroradius', abs(exp(a(GYRORADIUS)) - sqrt(2.5_dp*amu*exp(a(LOCAL_E))/qe)/(2*0.5_dp)), 1e-14_dp)
        gyro = sqrt(temperature)/(field*size); beta = density*temperature/field**2
        power = density*temperature**2.5_dp/field**2*gyro**0.4_dp*beta**(-0.2_dp) &
            *(1 + (120*exp(a(GYRORADIUS)))**3)/(1 + (120*gyro*exp(a(GYRORADIUS)))**3)
        call plasma(size, field, density, temperature, power, two)
        call plasma_response(two, none, law, b, good(2))
        call check('similar plasmas: solved', real(count(.not. good), dp), 0.5_dp)
        b = b - a
        call check('similar plasmas: gyroradius', abs(b(GYRORADIUS) - log(gyro)), 1e-8_dp)
        call check('similar plasmas: pressure', abs(b(PRESSURE) - log(beta)), 1e-8_dp)
        call check('similar plasmas: temperatures', maxval(abs(b(MEAN_E:LOCAL_I) - log(temperature))), 1e-8_dp)
        call check('similar plasmas: energy', abs(b(ENERGY) - log(density*temperature*size**3)), 1e-8_dp)
    end subroutine similarity

    subroutine plasma(size, field, density, temperature, power, self)
        real(dp), intent(in) :: size, field, density, temperature, power
        type(plasma_t), intent(out) :: self
        type(profile_case_t) :: case
        character(:), allocatable :: message
        case%major = 2*size; case%minor = 0.5_dp*size; case%field = 2*field; case%edge = 0.9_dp; case%cells = 40
        case%iota(:2) = [1.0_dp, -0.7_dp]; case%density(:2) = [5e19_dp, -2e19_dp]*density
        case%power_e = 2e6_dp*power; case%power_i = 3e6_dp*power
        case%edge_te = 300*temperature; case%edge_ti = 400*temperature; case%centre = 2000*temperature
        case%model%axisymmetric = 0; case%model%exchange = 0; case%model%bremsstrahlung = 0
        call plasma_from_case(case, self, message)
        call check('case', merge(0.0_dp, 1.0_dp, message == ''), 0.5_dp)
    end subroutine plasma

    subroutine feedback()
        !! A tokamak whose turbulence depends on its own state equals one in which this factor is given
        type(plasma_t) :: tokamak
        type(size_law_t) :: law
        real(dp) :: a(responses), b(responses), change(changes), level, other
        logical :: good
        integer :: k
        do k = 1, 2
            ! ASDEX Upgrade and a small device, in which the factor is far from one
            tokamak = plasma_tokamak(1e6_dp, 2.5_dp, 7e19_dp, 8e6_dp, 1.65_dp, 1.7_dp, 0.3_dp, 2.0_dp, 40)
            if (k == 2) tokamak = plasma_tokamak(0.2e6_dp, 1.3_dp, 3e19_dp, 1e6_dp, 1.3_dp, 1.3_dp, 0.25_dp, 2.0_dp, 40)
            law = size_law_t(size=-0.3_dp, beta=0.3_dp, collisions=-0.2_dp, critical=1/120.0_dp)
            change = 0; change(EDGE) = 0.2_dp; change(SHARE) = 0.1_dp; change(THRESHOLD_I) = -0.1_dp
            call plasma_response(tokamak, change, law, a, good, level)
            call check('feedback: solved', merge(0.0_dp, 1.0_dp, good), 0.5_dp)
            call check('feedback: factor is that of the plasma', abs(size_factor(law, a(GYRORADIUS:COLLISIONALITY)) &
                - level), 1e-8_dp)
            if (k == 2) call check('feedback: far from one', 1/abs(level), 1.0_dp)
            change([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL]) = level
            call plasma_response(tokamak, change, size_law_t(), b, good, other)
            call check('feedback: same plasma', maxval(abs(a - b)), 1e-7_dp)
            call check('feedback: nothing left', abs(other), 1e-14_dp)
        end do
        ! More turbulence, less energy: a flipped sign in the feedback would not settle on this side
        change(STRENGTH_I) = change(STRENGTH_I) + 0.5_dp
        call plasma_response(tokamak, change, size_law_t(), a, good)
        call check('more turbulence, less energy', a(ENERGY) - b(ENERGY), -0.01_dp)
    end subroutine feedback

    subroutine barrier()
        !! The barrier at q, density and beta_p of the plasma that it produces, with beta_p from the definition
        type(plasma_t) :: tokamak
        type(barrier_law_t) :: top
        real(dp), parameter :: current = 2.5e6_dp, field = 2.7_dp, line = 6e19_dp, major = 2.95_dp, a = 0.9_dp, k = 1.7_dp, &
            pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
        real(dp) :: value(responses), other(responses), change(changes), height, bp, beta, q, expected
        logical :: good
        tokamak = plasma_tokamak(current, field, line, 1.5e7_dp, major, k, a/major, 2.0_dp, 40)
        top = barrier_law_t(safety=1.2_dp, density=0.4_dp, beta=0.5_dp); change = 0; change(DENSITY) = log(1.1_dp)
        call plasma_response(tokamak, change, size_law_t(), value, good, top=top, height=height)
        call check('barrier: solved', merge(0.0_dp, 1.0_dp, good), 0.5_dp)
        bp = mu0*current/(2*pi*a*sqrt((1 + k**2)/2))
        ! Mean pressure is 2/3 of the energy per volume
        beta = 2*mu0*(exp(value(ENERGY))*2/(3*2*pi**2*major*a**2*k))/bp**2
        q = 2*pi*a**2*field/(mu0*major*current)*(1 + k**2)/2
        expected = (q/3)**(-1.2_dp)*(1.1_dp*line*1e-20_dp*pi*a**2/(current*1e-6_dp)/0.5_dp)**0.4_dp*sqrt(beta)
        call check('barrier: factor is that of the plasma', abs(exp(height)/expected - 1), 1e-8_dp)
        call check('barrier: far from one', 0.05_dp/abs(height), 1.0_dp)
        change(EDGE) = height
        call plasma_response(tokamak, change, size_law_t(), other, good)
        call check('barrier: same plasma', maxval(abs(value - other)), 1e-7_dp)
    end subroutine barrier

    subroutine cold()
        !! Nearly no heating: both temperatures are those of the barrier, and averages have closed forms
        type(plasma_t) :: tokamak
        real(dp) :: a(responses), none(changes), volume, edge, whole, ions
        logical :: good
        none = 0
        tokamak = plasma_tokamak(1e6_dp, 2.5_dp, 7e19_dp, 1.0_dp, 1.65_dp, 1.7_dp, 0.3_dp, 2.0_dp, 60)
        ! Without radiation nothing cools it either
        tokamak%case%model%bremsstrahlung = 0
        call plasma_response(tokamak, none, size_law_t(), a, good)
        call check('cold: solved', merge(0.0_dp, 1.0_dp, good), 0.5_dp)
        ! Carbon with Z_eff = 2: n_C/n_e = 1/30, n_D/n_e = 24/30
        ions = 25/30.0_dp
        edge = tokamak%barrier/(7e19_dp*(1 - 0.4_dp*0.81_dp)/(1 - 0.4_dp/3)*(1 + ions)*qe)
        whole = 0.81_dp + 0.1_dp*2.8_dp/3
        volume = 2*pi**2*1.65_dp*(0.3_dp*1.65_dp)**2*1.7_dp
        call check('cold: centre', abs(a(CENTRE_E) - log(edge)), 1e-3_dp)
        call check('cold: average', abs(a(MEAN_E) - log(edge*whole)), 1e-3_dp)
        ! integral of (1 - 0.4 rho^2) 2 rho from 0 to 0.9 = 0.81 - 0.2*0.6561. Finite volumes of second order
        call check('cold: energy', abs(a(ENERGY) - log(1.5_dp*volume*qe*(1 + ions)*edge*7e19_dp/(1 - 0.4_dp/3) &
            *(0.81_dp - 0.2_dp*0.6561_dp + (1 - 0.4_dp*0.81_dp)*0.1_dp*2.8_dp/3))), 1e-3_dp)
        call check('cold: all energy is that of the barrier', abs(a(EDGE_SHARE)), 1e-3_dp)
    end subroutine cold

    subroutine check(name, error, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, limit
        print '(a50, 2es10.2)', name, error, limit
        failed = failed .or. .not. error < limit
    end subroutine check
end program test_plasma_response
