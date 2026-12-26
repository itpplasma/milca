module milca_refinement_band
    !! Error band of results at three successive resolutions (docs/spline-fourier-map.md#error-bands). If a
    !! refinement reduces the error at least by a factor q < 1, the last result is within q/(1 - q) times the
    !! last change of the exact one. q is measured, so the band is an estimate.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: settled_ratio, refinement_band

    !> No smaller q is trusted, and a larger ratio than the last is no convergence. An
    !> unresolved resonance has 0.71 in the norm of the energy.
    real(dp), parameter, public :: least_ratio = 0.5_dp, largest_ratio = 0.8_dp
contains
    pure real(dp) function settled_ratio(first, second) result(q)
        !! Ratio of two successive changes, 1 where the first is no change but the second is.
        real(dp), intent(in) :: first, second
        q = 0
        if (second > 0) q = 1
        if (first > 0) q = second/first
    end function settled_ratio

    elemental real(dp) function refinement_band(first, second, q) result(band)
        !! Band of one result from its two changes and the ratio q of the changes of the whole state.
        !! The last change of one number can be small by chance, hence also the first one.
        real(dp), intent(in) :: first, second, q
        real(dp) :: ratio
        ratio = max(q, least_ratio)
        band = ratio/(1 - ratio)*max(abs(second), ratio*abs(first))
    end function refinement_band
end module milca_refinement_band
