module milca_ec_startup
    ! Electron cyclotron waves before and just after the breakdown (docs/cyclotron-start-up.md): energy
    ! that one cold electron gains on one way through a beam across the field, and the optical
    ! depth of a thin and cold plasma. The energy gain needs no plasma, only the field of the wave.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_ec_waves, only: ec_absorption, EC_REST_ENERGY, EC_O_MODE
    implicit none
    private
    public :: startup_strength, startup_window, startup_gain, startup_orbit, startup_depth

    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp, impedance = 376.730313669_dp
contains
    pure real(dp) function startup_strength(power, radius, frequency) result(strength)
        !! e E/(m omega c) on the axis of a Gaussian beam of the 1/e radius [m] of the field
        real(dp), intent(in) :: power, radius, frequency
        strength = 2*sqrt(impedance*power/(pi*radius**2))*light/(2*pi*frequency*EC_REST_ENERGY)
    end function startup_strength

    pure real(dp) function startup_window(harmonic, strength) result(widest)
        !! Largest mismatch 1 - omega/(n Omega) at which the X mode takes along an electron at rest. 0
        !! from the third harmonic on, where an electron at rest stays there.
        integer, intent(in) :: harmonic
        real(dp), intent(in) :: strength
        select case (harmonic)
        case (1); widest = (27*strength**2/32)**(1.0_dp/3)
        case (2); widest = strength
        case default; widest = 0
        end select
    end function startup_window

    pure real(dp) function startup_gain(harmonic, strength, mismatch) result(gain)
        !! Energy over m c^2 that captured electrons at rest keep behind the beam, if they cross it
        !! slowly against the period of their motion in the wave. The others keep nothing.
        integer, intent(in) :: harmonic
        real(dp), intent(in) :: strength, mismatch
        gain = 0
        if (mismatch <= 0 .or. mismatch >= startup_window(harmonic, strength)) return
        ! The action of the orbit through the saddle at the strength where it opens, the same for both
        gain = 2*mismatch
    end function startup_gain

    subroutine startup_orbit(harmonic, strength, mismatch, width, along, phase, gain, perp)
        !! Relativistic orbit of an electron through the beam without any average: waves of the X mode
        !! along x with E along y, B along z, and the strength exp(-(z/width)^2). Lengths in c/omega,
        !! momenta in m c, phase that of the wave at the start. The electron starts with the momentum
        !! `along` in z and `perp` across B. gain is that of the kinetic energy over m c^2.
        integer, intent(in) :: harmonic
        real(dp), intent(in) :: strength, mismatch, width, along, phase
        real(dp), intent(out) :: gain
        real(dp), intent(in), optional :: perp
        ! The rotation about the field is exact, so that the gyration keeps its phase and radius over
        ! the millions of periods of a slow electron. The step enters the coupling as h^2/24.
        integer, parameter :: steps = 32 ! per period of the faster of wave and gyration
        real(dp) :: x(3), p(3), first(3), h, t, field
        real(dp) :: amplitude, e, b(3), size, angle, along_b(3)
        field = 1/(harmonic*(1 - mismatch))
        x = [0.0_dp, 0.0_dp, -4*width]; p = [0.0_dp, 0.0_dp, along]
        if (present(perp)) p(1) = perp
        first = p
        h = 2*pi/(steps*max(1.0_dp, field)); t = 0
        do while (abs(x(3)) <= 4.001_dp*width .and. t < 20*width/abs(along))
            x = x + h/2*p/sqrt(1 + sum(p**2)); t = t + h/2
            ! A_y = strength exp(-(z/width)^2) sin(x - t + phase): E = -dA/dt, B = curl A + field z
            amplitude = strength*exp(-(x(3)/width)**2)
            e = amplitude*cos(x(1) - t + phase)
            b = [2*x(3)/width**2*amplitude*sin(x(1) - t + phase), 0.0_dp, field + e]
            p(2) = p(2) - h/2*e
            size = norm2(b); along_b = b/size
            angle = size*h/sqrt(1 + sum(p**2))
            p = p*cos(angle) + sin(angle)*[along_b(2)*p(3) - along_b(3)*p(2), &
                along_b(3)*p(1) - along_b(1)*p(3), along_b(1)*p(2) - along_b(2)*p(1)] &
                + along_b*dot_product(along_b, p)*(1 - cos(angle))
            p(2) = p(2) - h/2*e
            x = x + h/2*p/sqrt(1 + sum(p**2)); t = t + h/2
        end do
        gain = energy(p) - energy(first)
    contains
        pure real(dp) function energy(p)
            real(dp), intent(in) :: p(3)
            energy = sum(p**2)/(1 + sqrt(1 + sum(p**2)))
        end function energy
    end subroutine startup_orbit

    real(dp) function startup_depth(mode, harmonic, frequency, density, temperature, major) result(tau)
        !! Optical depth [1] across B through the resonance of a field 1/R at R = major [m], at
        !! constant density [m^-3] and temperature [eV]
        integer, intent(in) :: mode, harmonic
        real(dp), intent(in) :: frequency, density, temperature, major
        integer, parameter :: nodes = 32, pieces = 24
        real(dp) :: x, y, n2, mu, rate, index, xi(nodes), w(nodes), s, low, high
        integer :: i, k
        mu = EC_REST_ENERGY/temperature
        x = density/(8.8541878188e-12_dp*EC_REST_ENERGY/light**2*(2*pi*frequency)**2/1.602176634e-19_dp)
        call gauss_legendre(nodes, xi, w)
        ! The line n Y = 1 + s/mu with s from 0 to 40, as the electrons are slower only
        tau = 0
        do k = 1, pieces
            low = 40*((k - 1)/real(pieces, dp))**2; high = 40*(k/real(pieces, dp))**2
            do i = 1, nodes
                s = (low + high)/2 + (high - low)/2*xi(i)
                y = (1 + s/mu)/harmonic
                if (mode == EC_O_MODE) then
                    n2 = 1 - x
                else
                    n2 = 1 - x*(1 - x)/(1 - x - y**2)
                end if
                ! Above the upper hybrid density the index is real again, but no wave from the vacuum
                ! passes the cut-off X = 1 - Y in front of it
                if (mode /= EC_O_MODE .and. y < 1 .and. x >= 1 - y) return
                if (.not. n2 > 0) return
                call ec_absorption(x, y, 0.0_dp, sqrt(n2), mu, rate, index)
                ! Power over length 2 k Im N = k Im N^2/N, dR = -R ds/(mu (1 + s/mu))
                tau = tau + w(i)*(high - low)/2*(2*pi*frequency/light)*rate/sqrt(n2) &
                    *major/(mu*(1 + s/mu)**2)
            end do
        end do
    end function startup_depth
end module milca_ec_startup
