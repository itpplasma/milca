module milca_refinement_band
    !! Error band of results at three successive resolutions (docs/spline-fourier-map.md#error-bands). If a
    !! refinement reduces the error at least by a factor q < 1, the last result is within q/(1 - q) times the
    !! last change of the exact one. q is measured, so the band is an estimate.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: settled_ratio, refinement_band, print_band, coarser_run, coarse_name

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
        !! Band of one result from its two changes and the measured ratio q of the changes of the whole state.
        !! The last change of one number can be small by chance, hence also q times the first one. The least
        !! ratio is for the changes to come.
        real(dp), intent(in) :: first, second, q
        real(dp) :: ratio
        ratio = max(q, least_ratio)
        band = ratio/(1 - ratio)*max(abs(second), q*abs(first))
    end function refinement_band

    subroutine print_band(names, v, scale)
        !! Prints the bands of the numbers v(:, 0) from those of both coarser states, v(:, 1) and v(:, 2), of which 2 is
        !! the coarsest. All share the ratio of their changes over scale. A value of huge says that there is none.
        character(*), intent(in) :: names
        real(dp), intent(in) :: v(:, 0:), scale(:)
        real(dp) :: first(size(v, 1)), second(size(v, 1)), ratio
        logical :: seen(size(v, 1))
        character(len=12) :: field(size(v, 1))
        integer :: k
        seen = all(v < huge(1.0_dp), dim=2)
        first = merge(v(:, 1) - v(:, 2), 0.0_dp, seen); second = merge(v(:, 0) - v(:, 1), 0.0_dp, seen)
        ratio = settled_ratio(norm2(first/scale), norm2(second/scale))
        if (.not. any(seen)) then
            write (*, '(3a)') 'error band of ', names, ': none, not found at every resolution'
            return
        end if
        if (ratio > largest_ratio) then
            write (*, '(3a,f6.2)') 'error band of ', names, ': none, the changes do not shrink, ratio', ratio
            return
        end if
        do k = 1, size(field)
            field(k) = '     unknown'
            if (seen(k)) write (field(k), '(es12.3)') refinement_band(first(k), second(k), ratio)
        end do
        write (*, '(3a,*(a))') 'error band of ', names, ':', field
    end subroutine print_band

    subroutine coarser_run(arguments, name, level)
        !! Runs this program with other arguments. It has to write its results to coarse_name(name, level, '.txt').
        character(*), intent(in) :: arguments, name
        integer, intent(in) :: level
        character(len=1024) :: program
        integer :: code, unit, ios
        open (newunit=unit, file=coarse_name(name, level, '.txt'), status='old', iostat=ios)
        if (ios == 0) close (unit, status='delete')
        call get_command_argument(0, program)
        call execute_command_line('"'//trim(program)//'" '//arguments//' > "'//coarse_name(name, level, '.log')// &
            '" 2>&1', exitstat=code)
        if (code /= 0) write (*, '(2a)') 'error band: a coarser solve failed, see ', coarse_name(name, level, '.log')
    end subroutine coarser_run

    pure function coarse_name(name, level, ending) result(file)
        character(*), intent(in) :: name, ending
        integer, intent(in) :: level
        character(:), allocatable :: file
        file = name//'.coarse'//achar(48 + level)//ending
    end function coarse_name
end module milca_refinement_band
