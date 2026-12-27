module milca_beam_stopping
    ! Stopping cross section of a beam of hydrogen atoms in a plasma, including the ionisation from
    ! excited states (docs/neutral-beams.md, equation numbers from there). Fit and coefficients:
    ! S. Suzuki et al., Plasma Phys. Control. Fusion 40, 2097 (1998), (24), (26), (28), tables 2 and
    ! 3, for a field of 5 T.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_current_quench_leaves, only: blend_fits, blend_fits_jvp
    use milca_neutral_beam_leaves, only: beam_stopping
    implicit none
    private
    public :: beam_stopping_t, beam_stopping_build, beam_cross_section

    !> Coefficients below and above 100 keV per atomic mass unit
    type :: beam_stopping_t
        real(dp) :: hydrogen(10, 2) = 0, impurity(12, 2) = 0
        integer :: charge = 0 !! of the impurity
        real(dp) :: largest = 1 !! Zeff up to which the fit holds
    end type beam_stopping_t

    !> Logarithm of the energy [keV/u] between the two fits and width of the blend
    real(dp), parameter :: border = log(100.0_dp), blend = 0.2_dp
    !> Plasma of H, D and T, first below 100 keV/u
    real(dp), parameter :: a(10, 3, 2) = reshape([ &
        -52.9_dp, -1.36_dp, 0.0719_dp, 0.0137_dp, 0.454_dp, 0.403_dp, -0.220_dp, 0.0666_dp, &
        -0.0677_dp, -0.00148_dp, &
        -67.9_dp, -1.22_dp, 0.0814_dp, 0.0139_dp, 0.454_dp, 0.465_dp, -0.273_dp, 0.0751_dp, &
        -0.0630_dp, -0.000508_dp, &
        -74.2_dp, -1.18_dp, 0.0843_dp, 0.0139_dp, 0.453_dp, 0.491_dp, -0.294_dp, 0.0788_dp, &
        -0.0612_dp, -0.000185_dp, &
        12.7_dp, 1.25_dp, 0.452_dp, 0.0105_dp, 0.547_dp, -0.102_dp, 0.360_dp, -0.0298_dp, &
        -0.0959_dp, 0.00421_dp, &
        14.1_dp, 1.11_dp, 0.408_dp, 0.0105_dp, 0.547_dp, -0.0403_dp, 0.345_dp, -0.0288_dp, &
        -0.0971_dp, 0.00474_dp, &
        12.7_dp, 1.26_dp, 0.449_dp, 0.0105_dp, 0.547_dp, -0.00577_dp, 0.336_dp, -0.0282_dp, &
        -0.0974_dp, 0.00487_dp], [10, 3, 2])
    !> He, Be, B for 1 < Zeff < Z and C, N, O, Fe for 1 < Zeff < 5. The paper prints the same
    !> column for Li and Be below 100 keV/u, and Li is left out.
    integer, parameter :: charges(7) = [2, 4, 5, 6, 7, 8, 26]
    real(dp), parameter :: b(12, 7, 2) = reshape([ &
        -0.792_dp, 0.0420_dp, 0.0530_dp, -0.0139_dp, 0.301_dp, -0.0264_dp, -0.0299_dp, &
        0.00607_dp, 0.000272_dp, 0.00611_dp, 0.00347_dp, -0.000919_dp, &
        0.112_dp, 0.0495_dp, 0.0116_dp, -0.00286_dp, -0.149_dp, -0.0331_dp, -0.00426_dp, &
        0.00098_dp, 0.0447_dp, 0.00652_dp, -0.000356_dp, -0.000203_dp, &
        0.122_dp, 0.0527_dp, -0.00043_dp, -0.00318_dp, -0.151_dp, -0.0364_dp, 0.00343_dp, &
        0.00151_dp, 0.0420_dp, 0.00692_dp, -0.00141_dp, -0.00029_dp, &
        0.161_dp, 0.0598_dp, -0.00336_dp, -0.00426_dp, -0.157_dp, -0.0396_dp, 0.0046_dp, &
        0.00219_dp, 0.0391_dp, 0.00711_dp, -0.00144_dp, -0.000385_dp, &
        0.139_dp, 0.0606_dp, -0.00306_dp, -0.00455_dp, -0.133_dp, -0.0394_dp, 0.00399_dp, &
        0.00236_dp, 0.0335_dp, 0.0069_dp, -0.00124_dp, -0.000405_dp, &
        0.111_dp, 0.0541_dp, -0.000346_dp, -0.00368_dp, -0.108_dp, -0.0347_dp, 0.00193_dp, &
        0.00181_dp, 0.0280_dp, 0.00604_dp, -0.000841_dp, -0.000317_dp, &
        -0.0110_dp, 0.0202_dp, 0.000946_dp, -0.00409_dp, -0.00666_dp, -0.0117_dp, -0.000236_dp, &
        0.00202_dp, 0.00408_dp, 0.00185_dp, -6.48e-5_dp, -0.000313_dp, &
        0.231_dp, 0.343_dp, -0.185_dp, -0.0162_dp, 0.105_dp, -0.0703_dp, 0.0531_dp, &
        0.00342_dp, -0.00838_dp, 0.00415_dp, -0.00335_dp, -0.000221_dp, &
        -0.613_dp, 0.0552_dp, -0.167_dp, -0.0159_dp, 0.304_dp, 0.00154_dp, 0.0436_dp, &
        0.00378_dp, -0.0201_dp, -0.000216_dp, -0.00251_dp, -0.000227_dp, &
        -0.732_dp, 0.0183_dp, -0.155_dp, -0.0172_dp, 0.321_dp, 0.00946_dp, 0.0397_dp, &
        0.0042_dp, -0.0204_dp, -0.000619_dp, -0.00224_dp, -0.000254_dp, &
        -1.01_dp, -0.00865_dp, -0.124_dp, -0.0145_dp, 0.391_dp, 0.0161_dp, 0.0298_dp, &
        0.00332_dp, -0.0248_dp, -0.00104_dp, -0.00152_dp, -0.000189_dp, &
        -1.02_dp, -0.0139_dp, -0.0979_dp, -0.0117_dp, 0.375_dp, 0.0156_dp, 0.0224_dp, &
        0.00254_dp, -0.0226_dp, -0.000889_dp, -0.00104_dp, -0.000139_dp, &
        -1.02_dp, -0.0148_dp, -0.0674_dp, -0.00917_dp, 0.359_dp, 0.0143_dp, 0.0139_dp, &
        0.00184_dp, -0.0209_dp, -0.000732_dp, -0.000502_dp, -9.49e-5_dp, &
        -0.820_dp, -0.00636_dp, 0.0542_dp, 0.00395_dp, 0.202_dp, 0.000806_dp, -0.0200_dp, &
        -0.00178_dp, -0.0061_dp, 0.000651_dp, 0.00175_dp, 0.000146_dp], [12, 7, 2])
contains
    pure subroutine beam_stopping_build(mass, charge, self, status)
        !! mass: mean mass number of the hydrogen ions of the plasma, 1 to 3. charge: of the
        !! impurity. status /= 0: no fit for it.
        real(dp), intent(in) :: mass
        integer, intent(in) :: charge
        type(beam_stopping_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp) :: w
        integer :: i, k
        i = findloc(charges, charge, 1)
        status = merge(0, 1, i > 0 .and. mass > 0.9_dp .and. mass < 3.1_dp)
        if (status /= 0) return
        k = merge(1, 2, mass < 2)
        w = min(1.0_dp, max(0.0_dp, mass - k))
        self%hydrogen = (1 - w)*a(:, k, :) + w*a(:, k + 1, :)
        self%impurity = b(:, i, :)
        self%charge = charge; self%largest = min(charge, 5)
    end subroutine beam_stopping_build

    pure subroutine beam_cross_section(self, energy, n, t, zeff, sigma, slope)
        !! (2), (3): sigma [10^-20 m^2] at the energy [keV/u], the density [10^20 m^-3] and the
        !! temperature [keV], and its derivatives in the logarithms of these three and in Zeff.
        !! Beyond the range of the fit in density and temperature the value at its end.
        type(beam_stopping_t), intent(in) :: self
        real(dp), intent(in) :: energy, n, t, zeff
        real(dp), intent(out) :: sigma, slope(4)
        real(dp) :: e, one(2), d(4, 2)
        integer :: k
        e = log(energy)
        if (abs(e - border) < blend/2) then
            do k = 1, 2
                call fit(k, one(k), d(:, k))
            end do
            call blend_fits(e, border, blend, one(1), one(2), sigma)
            call blend_fits_jvp(e, border, blend, one(1), one(2), [1, 0, 0, 0]*1.0_dp, 0.0_dp, &
                0.0_dp, d(:, 1), d(:, 2), slope)
        else
            call fit(merge(1, 2, e < border), sigma, slope)
        end if
    contains
        pure subroutine fit(k, value, d)
            integer, intent(in) :: k
            real(dp), intent(out) :: value, d(4)
            real(dp) :: ln, lt, low, high
            low = merge(energy/100, 1.0_dp, k == 1); high = merge(energy/2, 50.0_dp, k == 1)
            ln = log(min(max(10*n, 0.1_dp), 100.0_dp)); lt = log(min(max(t, low), high))
            associate (h => self%hydrogen(:, k), z => self%impurity(:, k))
                call beam_stopping(e, ln, lt, zeff - 1, h(1), h(2), h(3), h(4), h(5), h(6), &
                    h(7), h(8), h(9), h(10), z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), &
                    z(9), z(10), z(11), z(12), value, d(1), d(2), d(3), d(4))
            end associate
            ! The limits energy/100 and energy/2 move with the energy
            if (k == 1 .and. (t < low .or. t > high)) d(1) = d(1) + d(3)
            if (10*n < 0.1_dp .or. 10*n > 100) d(2) = 0
            if (t < low .or. t > high) d(3) = 0
        end subroutine fit
    end subroutine beam_cross_section
end module milca_beam_stopping
