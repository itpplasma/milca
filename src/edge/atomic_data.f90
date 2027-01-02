!> One interface to atomic, molecular and surface data.
!>
!> A dataset y(x, s) is one process: a rate coefficient K(T, n) or a
!> radiated-power coefficient P(T, n) at electron temperature T and density
!> n, a cross section sigma(E) at impact energy E, or a sputtering yield Y(E)
!> at ion energy E per incident particle, or a particle or energy reflection
!> coefficient R_N(E), R_E(E). Readers of the source formats and
!> the owned fits fill it in MILCA units: x in eV, n in m^-3, K in m^3/s,
!> P in W m^3, sigma in m^2. The second argument s is a density for
!> density-dependent rates, a beam energy in eV for beam-Maxwellian rates,
!> the angle of incidence in degrees from the surface normal for yields and
!> reflection coefficients whose second unit is 'deg', and ignored
!> otherwise. Angle tables are interpolated in ln(1/cos theta), which is
!> smooth and even in theta.
!>
!> The representations are a table interpolated as ln y in (ln x, ln s)
!> (milca_edge_rate_table), a logarithmic double polynomial
!> ln(y/y_0) = sum_{i,j=0}^{8} c_ij (ln x)^i (ln(s/s_0))^j, the
!> Yamamura-Tawara and the three-parameter (Stangeby 2000, Eq. 3.9)
!> sputtering yields, the reflection fit of Krasheninnikov et al. (2020),
!> Eq. 3.2, and the ionization and recombination rate coefficients of Shull
!> and van Steenberg (1982). Queries outside the declared validity
!> range are rejected, never extrapolated. Every dataset carries its
!> provenance record, which callers write into the run record.
module milca_edge_atomic_data
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_rate_table, only: rate_table_t, rate_table_build, rate_table_eval, RATE_OK
    use milca_edge_atomic_leaves, only: log_poly8, yamamura_tawara_yield, sv82_ionization, &
        sv82_recombination
    use milca_edge_impurity_leaves, only: bohdansky_yield, reflection_fit
    implicit none
    private
    public :: atomic_provenance_t, atomic_data_t, yamamura_tawara_t, bohdansky_t, &
        reflection_fit_t
    public :: atomic_table, atomic_log_poly, atomic_remainder, atomic_eval, atomic_provenance_text

    integer, parameter, public :: ATOMIC_RATE = 1, ATOMIC_CROSS_SECTION = 2, &
        ATOMIC_YIELD = 3, ATOMIC_POWER = 4, ATOMIC_REFLECTION_N = 5, ATOMIC_REFLECTION_E = 6
    integer, parameter, public :: ATOMIC_FORM_TABLE = 1, ATOMIC_FORM_LOG_POLY = 2, &
        ATOMIC_FORM_YAMAMURA_TAWARA = 3, ATOMIC_FORM_SV82_IONIZATION = 4, &
        ATOMIC_FORM_SV82_RECOMBINATION = 5, ATOMIC_FORM_BOHDANSKY = 6, &
        ATOMIC_FORM_REFLECTION_FIT = 7
    real(dp), parameter :: deg = 4*atan(1.0_dp)/180
    integer, parameter, public :: ATOMIC_OK = 0, ATOMIC_INVALID = 1, &
        ATOMIC_OUT_OF_RANGE = 2, ATOMIC_UNREADABLE = 3, ATOMIC_UNSUPPORTED = 4, &
        ATOMIC_NOT_FOUND = 5

    !> What a run records for each dataset it uses.
    type :: atomic_provenance_t
        character(256) :: dataset = '', version = '', sha256 = '', source = '', &
            licence = '', process = '', isotope = '', fit = '', uncertainty = ''
        character(32) :: x_unit = 'eV', second_unit = '', y_unit = ''
        real(dp) :: x_range(2) = 0.0_dp, second_range(2) = 0.0_dp
        ! the value lies within [y/f, y f] for this factor f > 1 when the
        ! source states one; 0 when not stated
        real(dp) :: uncertainty_factor = 0.0_dp
    end type

    !> Parameters of Yamamura and Tawara (1996), Eq. (15), with E_th from
    !> Eq. (18) and alpha* from Eq. (17).
    type :: yamamura_tawara_t
        real(dp) :: z1 = 0, z2 = 0, m1 = 0, m2 = 0, us = 0, q = 0, w = 0, s = 0, &
            alpha_star = 0, eth = 0
    end type

    !> Stangeby (2000), Eqs. 3.9-3.11: threshold E_th, Thomas-Fermi energy
    !> E_TF (eV) and yield factor Q.
    type :: bohdansky_t
        real(dp) :: eth = 0, etf = 0, q = 0
    end type

    !> Krasheninnikov et al. (2020), Eqs. 3.2-3.3: projectile and target
    !> masses (amu) and nuclear charges, coefficients A_1..A_6.
    type :: reflection_fit_t
        real(dp) :: mp = 0, mt = 0, zp = 0, zt = 0, a(6) = 0
    end type

    type :: atomic_data_t
        integer :: quantity = 0, form = 0
        logical :: second_dependent = .false.
        type(atomic_provenance_t) :: provenance
        type(rate_table_t) :: table
        real(dp) :: coef(0:8, 0:8) = 0.0_dp, y_scale = 1.0_dp, second_scale = 1.0_dp
        type(yamamura_tawara_t) :: yt
        ! Shull and van Steenberg (1982), Table 2: A_col, T_col, A_rad, X_rad,
        ! A_di, B_di, T_0, T_1 in cm^3/s and K.
        real(dp) :: sv(8) = 0.0_dp
        type(bohdansky_t) :: bohdansky
        type(reflection_fit_t) :: reflection
    end type
contains
    !> y(i, j) = y(x(i), second(j)) in MILCA units; one second value declares
    !> a second-independent table. Non-positive values are invalid, so a
    !> source with a zero at threshold starts the table at its first positive
    !> point.
    subroutine atomic_table(data, quantity, x, second, y, provenance, status)
        type(atomic_data_t), intent(out) :: data
        integer, intent(in) :: quantity
        real(dp), intent(in) :: x(:), second(:), y(:, :)
        type(atomic_provenance_t), intent(in) :: provenance
        integer, intent(out) :: status
        integer :: table_status
        status = ATOMIC_INVALID
        if (quantity < ATOMIC_RATE .or. quantity > ATOMIC_REFLECTION_E) return
        if (is_angle(provenance) .and. size(second) > 1) then
            if (.not. all(second >= 0 .and. second < 90)) return
            call rate_table_build(data%table, x, angle_coordinate(second), y, &
                provenance%process(:64), table_status, logarithmic=.true.)
        else
            call rate_table_build(data%table, x, second, y, provenance%process(:64), &
                table_status, logarithmic=.true.)
        end if
        if (table_status /= RATE_OK) return
        data%quantity = quantity
        data%form = ATOMIC_FORM_TABLE
        data%second_dependent = size(second) > 1
        data%provenance = provenance
        data%provenance%x_range = [x(1), x(size(x))]
        data%provenance%second_range = [second(1), second(size(second))]
        status = ATOMIC_OK
    end subroutine

    !> ln(y/y_scale) = sum c(i, j) (ln x)^i (ln(second*second_scale))^j;
    !> a zero column block beyond j = 0 declares a second-independent fit.
    subroutine atomic_log_poly(data, quantity, coef, y_scale, second_scale, provenance, status)
        type(atomic_data_t), intent(out) :: data
        integer, intent(in) :: quantity
        real(dp), intent(in) :: coef(0:, 0:), y_scale, second_scale
        type(atomic_provenance_t), intent(in) :: provenance
        integer, intent(out) :: status
        status = ATOMIC_INVALID
        if (quantity < ATOMIC_RATE .or. quantity > ATOMIC_REFLECTION_E) return
        if (size(coef, 1) > 9 .or. size(coef, 2) > 9) return
        if (.not. (y_scale > 0 .and. second_scale > 0)) return
        if (.not. (provenance%x_range(1) > 0 .and. provenance%x_range(2) > provenance%x_range(1))) return
        data%coef(:size(coef, 1) - 1, :size(coef, 2) - 1) = coef
        data%second_dependent = any(abs(data%coef(:, 1:)) > 0)
        if (data%second_dependent .and. .not. (provenance%second_range(1) > 0 .and. &
            provenance%second_range(2) > provenance%second_range(1))) return
        data%quantity = quantity
        data%form = ATOMIC_FORM_LOG_POLY
        data%y_scale = y_scale
        data%second_scale = second_scale
        data%provenance = provenance
        status = ATOMIC_OK
    end subroutine

    !> The power paid [W m^3] less energy [J] per event of rate [m^3/s], both over temperature and
    !> density, as a table of their common range. Fits that leave less than a thousandth of the
    !> energy are held there.
    subroutine atomic_remainder(data, paid, rate, energy, status)
        type(atomic_data_t), intent(out) :: data
        type(atomic_data_t), intent(in) :: paid, rate
        real(dp), intent(in) :: energy
        integer, intent(out) :: status
        integer, parameter :: nt = 81, ns = 41
        type(atomic_provenance_t) :: p
        real(dp) :: t(nt), s(ns), y(nt, ns), one, other, slope(2), lo(2), hi(2)
        integer :: i, j
        lo = max([paid%provenance%x_range(1), paid%provenance%second_range(1)], &
            [rate%provenance%x_range(1), rate%provenance%second_range(1)])
        hi = min([paid%provenance%x_range(2), paid%provenance%second_range(2)], &
            [rate%provenance%x_range(2), rate%provenance%second_range(2)])
        status = ATOMIC_INVALID
        if (.not. (all(lo > 0) .and. all(hi > lo))) return
        t = [(lo(1)*(hi(1)/lo(1))**(real(i - 1, dp)/(nt - 1)), i=1, nt)]
        s = [(lo(2)*(hi(2)/lo(2))**(real(j - 1, dp)/(ns - 1)), j=1, ns)]
        t([1, nt]) = [lo(1), hi(1)]; s([1, ns]) = [lo(2), hi(2)]
        do j = 1, ns
            do i = 1, nt
                call atomic_eval(paid, t(i), s(j), one, slope(1), slope(2), status)
                if (status /= ATOMIC_OK) return
                call atomic_eval(rate, t(i), s(j), other, slope(1), slope(2), status)
                if (status /= ATOMIC_OK) return
                y(i, j) = max(one - energy*other, 1e-3_dp*energy*other)
            end do
        end do
        p = paid%provenance
        p%process = trim(p%process)//' less the energy of '//trim(rate%provenance%process)
        call atomic_table(data, ATOMIC_POWER, t, s, y, p, status)
    end subroutine atomic_remainder

    !> y and its partial derivatives at (x, second); second is ignored by
    !> second-independent data, whose dy_dsecond is zero.
    subroutine atomic_eval(data, x, second, y, dy_dx, dy_dsecond, status)
        type(atomic_data_t), intent(in) :: data
        real(dp), intent(in) :: x, second
        real(dp), intent(out) :: y, dy_dx, dy_dsecond
        integer, intent(out) :: status
        real(dp) :: q(0:8), dq(0:8), ln, p, dp_dlx, dp_dls, unused, s_table, ds_dsecond, eps
        integer :: i, table_status

        y = 0; dy_dx = 0; dy_dsecond = 0
        status = ATOMIC_INVALID
        if (data%form == 0) return
        ! The threshold fits define Y = 0 at and below E_th (Stangeby 2000,
        ! Eq. 3.11; Yamamura and Tawara 1996, Eq. 15), also below their range.
        status = ATOMIC_OK
        if (x >= 0 .and. data%form == ATOMIC_FORM_BOHDANSKY) then
            if (x <= data%bohdansky%eth) return
        end if
        if (x >= 0 .and. data%form == ATOMIC_FORM_YAMAMURA_TAWARA) then
            if (x <= data%yt%eth) return
        end if
        status = ATOMIC_OUT_OF_RANGE
        if (.not. (x >= data%provenance%x_range(1) .and. x <= data%provenance%x_range(2))) return
        if (data%second_dependent) then
            if (.not. (second >= data%provenance%second_range(1) .and. &
                second <= data%provenance%second_range(2))) return
        end if
        select case (data%form)
        case (ATOMIC_FORM_TABLE)
            s_table = merge(second, data%provenance%second_range(1), data%second_dependent)
            ds_dsecond = 1
            if (is_angle(data%provenance) .and. data%second_dependent) then
                s_table = angle_coordinate(s_table)
                ds_dsecond = s_table*tan(second*deg)*deg
            end if
            call rate_table_eval(data%table, x, s_table, y, dy_dx, dy_dsecond, table_status)
            if (table_status /= RATE_OK) return
            dy_dsecond = dy_dsecond*ds_dsecond
        case (ATOMIC_FORM_LOG_POLY)
            if (data%second_dependent) then
                ln = log(second*data%second_scale)
                do i = 0, 8
                    call log_poly8(ln, data%coef(i, 0), &
                        data%coef(i, 1), data%coef(i, 2), data%coef(i, 3), data%coef(i, 4), &
                        data%coef(i, 5), data%coef(i, 6), data%coef(i, 7), data%coef(i, 8), &
                        q(i), dq(i))
                end do
            else
                q = data%coef(:, 0); dq = 0
            end if
            ln = log(x)
            call log_poly8(ln, q(0), q(1), q(2), q(3), q(4), q(5), q(6), q(7), q(8), p, dp_dlx)
            dp_dls = 0
            if (data%second_dependent) call log_poly8(ln, dq(0), dq(1), dq(2), dq(3), dq(4), &
                dq(5), dq(6), dq(7), dq(8), dp_dls, unused)
            y = data%y_scale*exp(p)
            dy_dx = y*dp_dlx/x
            if (data%second_dependent) dy_dsecond = y*dp_dls/second
        case (ATOMIC_FORM_YAMAMURA_TAWARA)
            ! Eq. (15) vanishes at and below the threshold energy.
            if (x > data%yt%eth) then
                associate (t => data%yt)
                    call yamamura_tawara_yield(x, t%z1, t%z2, t%m1, t%m2, t%us, t%q, t%w, &
                        t%s, t%alpha_star, t%eth, y, dy_dx)
                end associate
            end if
        case (ATOMIC_FORM_SV82_IONIZATION)
            call sv82_ionization(x, data%sv(1), data%sv(2), y, dy_dx)
            y = 1.0e-6_dp*y; dy_dx = 1.0e-6_dp*dy_dx
        case (ATOMIC_FORM_SV82_RECOMBINATION)
            call sv82_recombination(x, data%sv(3), data%sv(4), data%sv(5), data%sv(6), &
                data%sv(7), data%sv(8), y, dy_dx)
            y = 1.0e-6_dp*y; dy_dx = 1.0e-6_dp*dy_dx
        case (ATOMIC_FORM_BOHDANSKY)
            ! Eq. 3.11 vanishes at and below the threshold energy.
            if (x > data%bohdansky%eth) then
                call bohdansky_yield(x, data%bohdansky%eth, data%bohdansky%etf, &
                    data%bohdansky%q, y, dy_dx)
            end if
        case (ATOMIC_FORM_REFLECTION_FIT)
            associate (f => data%reflection)
                call reflection_fit(x, f%mp, f%mt, f%zp, f%zt, f%a(1), f%a(2), f%a(3), f%a(4), &
                    f%a(5), f%a(6), eps, y)
            end associate
        end select
        status = ATOMIC_OK
    end subroutine

    !> The provenance record as "key: value" lines for a run record.
    function atomic_provenance_text(data) result(text)
        type(atomic_data_t), intent(in) :: data
        character(:), allocatable :: text
        character(*), parameter :: nl = new_line('a')
        character(64) :: range_x, range_s
        character(*), parameter :: quantities(6) = [character(16) :: 'rate coefficient', &
            'cross section', 'sputter yield', 'power coeff.', 'R_N reflection', 'R_E reflection']
        associate (p => data%provenance)
            write (range_x, '(es12.5,1x,es12.5)') p%x_range
            write (range_s, '(es12.5,1x,es12.5)') p%second_range
            text = 'dataset: '//trim(p%dataset)//nl//'version: '//trim(p%version)//nl// &
                'sha256: '//trim(p%sha256)//nl//'source: '//trim(p%source)//nl// &
                'licence: '//trim(p%licence)//nl//'process: '//trim(p%process)//nl// &
                'quantity: '//trim(quantities(max(1, data%quantity)))//nl// &
                'isotope: '//trim(p%isotope)//nl//'fit: '//trim(p%fit)//nl// &
                'uncertainty: '//trim(p%uncertainty)//nl//'units: x '//trim(p%x_unit)// &
                ', second '//trim(p%second_unit)//', y '//trim(p%y_unit)//nl// &
                'x range: '//trim(adjustl(range_x))
            if (data%second_dependent) text = text//nl//'second range: '//trim(adjustl(range_s))
            if (p%uncertainty_factor > 0) then
                write (range_x, '(g0.4)') p%uncertainty_factor
                text = text//nl//'uncertainty factor: '//trim(adjustl(range_x))
            end if
        end associate
    end function

    logical pure function is_angle(p)
        type(atomic_provenance_t), intent(in) :: p
        is_angle = trim(p%second_unit) == 'deg'
    end function

    !> 1/cos(theta) for theta in degrees, the second table coordinate of
    !> angle-resolved data.
    elemental real(dp) function angle_coordinate(theta)
        real(dp), intent(in) :: theta
        angle_coordinate = 1/cos(theta*deg)
    end function
end module milca_edge_atomic_data
