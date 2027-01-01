module milca_ic_dielectric
    ! Dielectric tensor of a magnetised plasma of Maxwellians with two temperatures at any Larmor
    ! radius, for waves exp(i k.x - i omega t) (docs/ion-cyclotron-waves.md, (1) to (4)).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_special_bessel, only: bessel_in_scaled
    use fortnum_special_faddeeva, only: plasma_dispersion_z
    use milca_ion_cyclotron_leaves, only: ic_harmonic
    implicit none
    private
    public :: ic_species_t, ic_state_t, ic_state, ic_susceptibility, ic_frame, ic_axes, ic_absorbed
    public :: ic_cold

    real(dp), parameter, public :: IC_C = 299792458.0_dp, IC_EPS0 = 8.8541878128e-12_dp, &
        IC_E = 1.602176634e-19_dp, IC_U = 1.66053906660e-27_dp, IC_ME = 9.1093837015e-31_dp

    !> Charge number, negative for electrons, and mass [kg]
    type :: ic_species_t
        real(dp) :: charge = 1, mass = 1.007276_dp*IC_U
        integer :: harmonics = 3 !! -harmonics to harmonics
        real(dp) :: collisions = 0 !! Rate over omega
    end type ic_species_t

    !> One species at one place, seen by a wave of one frequency: omega_p^2/omega^2, gyrofrequency
    !> over omega, sqrt(2 T_par/m)/c, T_perp/T_par
    type :: ic_state_t
        real(dp) :: x = 0, y = 0, speed = 0, ratio = 1
    end type ic_state_t
contains
    elemental type(ic_state_t) function ic_state(species, omega, field, density, t_par, t_perp) &
            result(o)
        !! field [T], density [m^-3], temperatures [eV]
        type(ic_species_t), intent(in) :: species
        real(dp), intent(in) :: omega, field, density, t_par, t_perp
        o%x = density*(species%charge*IC_E)**2/(IC_EPS0*species%mass*omega**2)
        o%y = species%charge*IC_E*field/(species%mass*omega)
        o%speed = sqrt(2*t_par*IC_E/species%mass)/IC_C
        o%ratio = t_perp/t_par
    end function ic_state

    pure function ic_susceptibility(s, harmonics, npar, nperp, width, nu) result(chi)
        !! In the frame (x, y, z) with the index (nperp, 0, npar) and the field along z. The
        !! resonance of a wave across the field gets the width `width` of the frequency over omega,
        !! at least 1e-3 of the speed, so that a mesh can resolve it. Collisions of the rate nu omega
        !! widen the resonances
        type(ic_state_t), intent(in) :: s
        integer, intent(in) :: harmonics
        real(dp), intent(in) :: npar, nperp
        real(dp), intent(in), optional :: width, nu
        complex(dp) :: chi(3, 3)
        real(dp), parameter :: least = 1.0e-3_dp
        real(dp) :: np, ap, ns, lam, r(12), o(12), bessel(0:harmonics + 1), slope, rate
        complex(dp) :: z
        integer :: n
        chi = 0
        if (.not. s%x > 0) return
        rate = 0
        if (present(nu)) rate = nu
        ap = max(abs(npar), least)
        if (present(width)) ap = max(ap, width/s%speed)
        np = sign(ap, npar)
        ! The limit of no Larmor radius is reached to rounding at this nperp
        ns = max(abs(nperp), 1.0e-4_dp*abs(s%y)/(s%speed*sqrt(s%ratio)))
        lam = ns**2*s%ratio*s%speed**2/(2*s%y**2)
        do n = 0, harmonics + 1
            bessel(n) = bessel_in_scaled(n, lam)
        end do
        r = 0
        do n = -harmonics, harmonics
            if (n == 0) then
                slope = bessel(1)
            else
                slope = (bessel(abs(n) - 1) + bessel(abs(n) + 1))/2
            end if
            z = plasma_dispersion_z(cmplx(1 - n*s%y, rate, dp)/(ap*s%speed))
            call ic_harmonic(real(n, dp), s%y, np, ap, ns, s%speed, s%ratio, bessel(abs(n)), slope, &
                real(z), aimag(z), rate, o(1), o(2), o(3), o(4), o(5), o(6), o(7), o(8), o(9), o(10), &
                o(11), o(12))
            r = r + o
        end do
        r = s%x*r
        chi(1, 1) = cmplx(r(1), r(2), dp); chi(1, 2) = cmplx(r(3), r(4), dp)
        chi(1, 3) = cmplx(r(5), r(6), dp); chi(2, 2) = cmplx(r(7), r(8), dp)
        chi(2, 3) = cmplx(r(9), r(10), dp); chi(3, 3) = cmplx(r(11), r(12), dp)
        chi(2, 1) = -chi(1, 2); chi(3, 1) = chi(1, 3); chi(3, 2) = -chi(2, 3)
    end function ic_susceptibility

    pure function ic_cold(s, nu) result(chi)
        !! Without temperature, collisions of the rate nu omega
        type(ic_state_t), intent(in) :: s
        real(dp), intent(in) :: nu
        complex(dp) :: chi(3, 3), w
        w = cmplx(1.0_dp, nu, dp)
        chi = 0
        chi(1, 1) = -s%x*w/(w**2 - s%y**2); chi(2, 2) = chi(1, 1)
        chi(1, 2) = cmplx(0.0_dp, -1.0_dp, dp)*s%x*s%y/(w**2 - s%y**2); chi(2, 1) = -chi(1, 2)
        chi(3, 3) = -s%x/w
    end function ic_cold

    pure function ic_frame(b, n) result(q)
        !! Columns: unit vectors x, y, z of the frame of ic_susceptibility for the unit vector b of
        !! the field and the index n. Any direction across the field serves an index along it
        real(dp), intent(in) :: b(3), n(3)
        real(dp) :: q(3, 3), across(3)
        integer :: k
        across = n - dot_product(n, b)*b
        if (norm2(across) < 1.0e-9_dp*norm2(n) .or. norm2(n) <= 0) then
            across = 0
            k = minloc(abs(b), 1)
            across(k) = 1
            across = across - b(k)*b
        end if
        q(:, 1) = across/norm2(across)
        q(:, 3) = b
        q(:, 2) = [b(2)*q(3, 1) - b(3)*q(2, 1), b(3)*q(1, 1) - b(1)*q(3, 1), &
            b(1)*q(2, 1) - b(2)*q(1, 1)]
    end function ic_frame

    pure function ic_axes(b) result(q)
        !! Columns: two smooth axes across the field and its direction, all along R, phi, Z. The
        !! first one lies next to R, along which no confining field points
        real(dp), intent(in) :: b(3)
        real(dp) :: q(3, 3)
        q = ic_frame(b/norm2(b), [1.0_dp, 0.0_dp, 0.0_dp])
    end function ic_axes

    pure real(dp) function ic_absorbed(chi, field) result(p)
        !! E* . chi^A . E with the anti-Hermitian part chi^A. Times omega eps0/2 the absorbed power
        complex(dp), intent(in) :: chi(3, 3), field(3)
        p = aimag(dot_product(field, matmul(chi, field)))
    end function ic_absorbed
end module milca_ic_dielectric
