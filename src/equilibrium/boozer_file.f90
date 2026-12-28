!> Kinetic geometry on one surface of a Boozer-coordinate `.bc` file, the
!! input format of NEO-2, for comparisons on the same field.
!!
!! The file is read by libneo's `bc_file`, in the six-column
!! (stellarator-symmetric) or ten-column layout. On the Boozer angles
!! (theta, phi_B), with n the file's mode number without the field period N_p,
!!   R = sum rmnc cos(a) + rmns sin(a), Z = sum zmns sin(a) + zmnc cos(a),
!!   B = sum bmnc cos(a) + bmns sin(a),
!!   phi = phi_B - (2 pi/N_p) sum (vmns sin(a) + vmnc cos(a)),
!!   a = m theta - n N_p phi_B, in the file's chart;
!! as in NEO-2 (`neo_sub.f90`) for files of J. Geiger. Files of E. Strumberger
!! have a = m theta + n N_p phi_B and phi = phi_B + (2 pi/N_p) sum (...). Their
!! geometry shows this (has_plus_phase), and n and vmn are negated. The radial factor s^p uses
!! p = min(|m|, 12 + modulo(|m|, 2))/2, matching NEO-2's bounded regularity
!! normalization, lowered in integer steps to the power the mode's data show
!! near the axis (data_power). The cap and the lowering limit roundoff
!! amplification near the axis while preserving even/odd parity. Normalized coefficients and iota use not-a-knot
!! cubic splines; surfaces outside the tabulated range are refused.
!! The currents with Ampere's law of the chart orientation and iota fix the
!! field; the flux takes the sign the Boozer form then requires, and a
!! left-handed chart is turned right-handed by phi_B -> -phi_B (orient_chart):
!! every surface and point is in the right-handed chart, with n, iota, G, I
!! and psi of that chart and phi = chart phi_B - ...
!! Lengths in m, |B| in T, |grad s| in 1/m.
module milca_boozer_file
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use bc_file, only: bc_data_t, read_bc_file
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, &
        cubic_spline_eval
    use milca_boozer_file_leaves, only: boozer_axis_factor, boozer_metric
    implicit none
    private
    public :: boozer_file_t, boozer_surface_t, boozer_point_t, boozer_frame_t
    public :: load_boozer_file, boozer_surface, boozer_point, boozer_frame, boozer_average
    public :: boozer_jacobian_ratio, boozer_adopt_chart
    public :: boozer_field_t, boozer_field, boozer_field_eval, boozer_iota, &
        boozer_iota_integral, boozer_harmonics, spline_value
    integer, parameter, public :: BOOZER_OK = 0, BOOZER_OUTSIDE = 1, BOOZER_ORIENTATION = 2

    real(dp), parameter :: twopi = 8*atan(1.0_dp)
    real(dp), parameter :: mu0 = 2*twopi*1e-7_dp

    !> iota, G, I and the B harmonics of one toroidal mode number, cut from the
    !> file's spline: the columns keep their nodes and slopes, so the values
    !> are those of boozer_surface, without evaluating the other columns.
    type :: boozer_field_t
        integer :: n_tor = 0
        real(dp) :: psi_prime = 0
        ! File indices of the modes with n nper = n_tor, in file order.
        integer, allocatable :: mode(:), m(:)
        ! Radial power of each mode as a power of sqrt(s), and the largest.
        integer, allocatable :: half_power(:)
        integer :: max_half_power = 0
        ! Hermite data of the columns node by node: values (column, node) and
        ! slopes, so that one evaluation reads contiguous memory.
        real(dp), allocatable :: y(:, :), slope(:, :)
        ! int_{s_1}^{s_k} iota ds of the iota spline at its nodes.
        real(dp), allocatable :: iota_int(:)
        ! Columns: iota, G, I, bmnc and bmns of the modes divided by s^power.
        type(cubic_spline_t) :: spline
        type(cubic_spline_t) :: iota
    end type

    type :: boozer_file_t
        type(bc_data_t) :: d
        ! -1 when the file's chart was left-handed: phi_c = chart phi_B - ...
        real(dp) :: chart = 1
        ! False for a file without geometry or currents, whose chart is unknown.
        logical :: oriented = .false.
        ! True while n and vmn are negated against the file.
        logical :: switched = .false.
        ! Columns: iota, then rmnc, zmns, vmns, bmnc, rmns, zmnc, vmnc, bmns
        ! divided by s^power(mode), then the poloidal and toroidal currents.
        type(cubic_spline_t) :: spline
        real(dp), allocatable :: power(:)
        ! The axisymmetric part (n = 0), for guiding-centre orbits.
        type(boozer_field_t) :: axi
    end type

    type :: boozer_surface_t
        real(dp) :: s = 0, iota = 0, diota_ds = 0
        ! Covariant Boozer components G, I [T m], their s derivatives and
        ! dpsi_tor/ds [T m^2].
        real(dp) :: g_cov = 0, i_cov = 0, g_cov_s = 0, i_cov_s = 0, psi_prime = 0
        real(dp) :: chart = 1
        integer :: nper = 1
        integer, allocatable :: m(:), n(:)
        ! Symmetric parts (rmnc, zmns, vmns, bmnc) and their s derivatives,
        ! then the asymmetric partners (rmns, zmnc, vmnc, bmns), zero for a
        ! stellarator-symmetric file.
        real(dp), allocatable :: rmn(:), zmn(:), vmn(:), bmn(:)
        real(dp), allocatable :: rmn_s(:), zmn_s(:), vmn_s(:), bmn_s(:)
        real(dp), allocatable :: rma(:), zma(:), vma(:), bma(:)
        real(dp), allocatable :: rma_s(:), zma_s(:), vma_s(:), bma_s(:)
    end type

    !> Position, tangent vectors and |B| with its derivatives at one point:
    !> X_x = (r_x, r phi_x, z_x) in the cylindrical frame for x = s, theta, phi_B.
    type :: boozer_frame_t
        real(dp) :: r = 0, z = 0, phi = 0, bmod = 0
        real(dp) :: r_s = 0, r_t = 0, r_p = 0, z_s = 0, z_t = 0, z_p = 0
        real(dp) :: phi_s = 0, phi_t = 0, phi_p = 0
        real(dp) :: bmod_s = 0, bmod_t = 0, bmod_p = 0
    end type

    type :: boozer_point_t
        real(dp) :: r = 0, z = 0, phi = 0, bmod = 0
        real(dp) :: jacobian = 0 ! X_s . (X_theta x X_phiB), m^3
        real(dp) :: grad_s = 0 ! |grad s|, 1/m
    end type

contains

    pure real(dp) function radial_power(m) result(power)
        integer, intent(in) :: m
        ! Limit amplification of roundoff near the axis, preserving parity,
        ! as in NEO-2's radial spline normalization.
        integer, parameter :: max_m = 12
        power = 0.5_dp*min(abs(m), max_m + modulo(abs(m), 2))
    end function radial_power

    !> radial_power(m), lowered in integer steps (parity kept) while it exceeds
    !> by more than 1/2 the power amp ~ s^q the data show between the innermost
    !> surface s_1 and the first surface beyond 4 s_1. A coefficient at the noise
    !> floor of the transform does not decay like s^(m/2); dividing it by that
    !> power amplifies the noise into the radial spline and its derivative.
    pure real(dp) function data_power(m, s, amp) result(power)
        integer, intent(in) :: m
        real(dp), intent(in) :: s(:), amp(:)
        real(dp) :: q
        integer :: k

        power = radial_power(m)
        k = findloc(s >= 4*s(1), .true., 1)
        if (k == 0) k = size(s)
        if (k < 2 .or. amp(1) <= 0 .or. amp(k) <= 0) return
        q = log(amp(k)/amp(1))/log(s(k)/s(1))
        do while (power >= 1 .and. power > q + 0.5_dp)
            power = power - 1
        end do
    end function data_power

    subroutine load_boozer_file(filename, bf, status)
        character(*), intent(in) :: filename
        type(boozer_file_t), intent(out) :: bf
        integer, intent(out) :: status
        real(dp), allocatable :: y(:, :)
        real(dp) :: f, f_s
        integer :: k, i, nm

        call read_bc_file(filename, bf%d)
        nm = bf%d%nmode
        allocate (y(bf%d%nsurf, 3 + 8*nm), bf%power(nm))
        do i = 1, nm
            bf%power(i) = data_power(bf%d%m(i), bf%d%s, max(abs(bf%d%rmnc(:, i)), &
                abs(bf%d%zmns(:, i)), abs(bf%d%vmns(:, i)), abs(bf%d%bmnc(:, i)), &
                abs(bf%d%rmns(:, i)), abs(bf%d%zmnc(:, i)), abs(bf%d%vmnc(:, i)), &
                abs(bf%d%bmns(:, i))))
        end do
        do k = 1, bf%d%nsurf
            y(k, 1) = bf%d%iota(k)
            do i = 1, nm
                call boozer_axis_factor(bf%d%s(k), bf%power(i), f, f_s)
                y(k, 1 + i) = bf%d%rmnc(k, i)/f
                y(k, 1 + nm + i) = bf%d%zmns(k, i)/f
                y(k, 1 + 2*nm + i) = bf%d%vmns(k, i)/f
                y(k, 1 + 3*nm + i) = bf%d%bmnc(k, i)/f
                y(k, 1 + 4*nm + i) = bf%d%rmns(k, i)/f
                y(k, 1 + 5*nm + i) = bf%d%zmnc(k, i)/f
                y(k, 1 + 6*nm + i) = bf%d%vmnc(k, i)/f
                y(k, 1 + 7*nm + i) = bf%d%bmns(k, i)/f
            end do
            y(k, 2 + 8*nm) = bf%d%Jpol_over_nper(k)*bf%d%nper
            y(k, 3 + 8*nm) = bf%d%Itor(k)
        end do
        call cubic_spline_init(bf%d%s, y, bf%spline, status)
        if (status /= 0) then
            status = BOOZER_OUTSIDE
            return
        end if
        if (has_plus_phase(bf)) call switch_convention(bf)
        call orient_chart(bf, status)
        if (status /= BOOZER_OK) return
        call boozer_field(bf, 0, bf%axi)
    end subroutine load_boozer_file

    !> False for a perturbation file, whose R and Z, if any, are displacements
    !> without the major radius of the mode (0, 0).
    pure logical function has_geometry(bf)
        type(boozer_file_t), intent(in) :: bf
        integer :: k
        has_geometry = .false.
        do k = 1, bf%d%nmode
            if (bf%d%m(k) == 0 .and. bf%d%n(k) == 0) has_geometry = bf%d%rmnc(1, k) > 0
            if (has_geometry) return
        end do
    end function has_geometry

    !> Whether the geometry has the phase m theta + n N_p phi_B. In Boozer
    !> coordinates B is parallel to t = X_phiB + iota X_theta and |B| |t| =
    !> |G + iota I| is constant on a surface. Read with the wrong sign the file
    !> is the mirror image, where this holds only for -iota. A file that does
    !> not tell the two apart keeps the phase m theta - n N_p phi_B.
    logical function has_plus_phase(bf) result(plus)
        type(boozer_file_t), intent(in) :: bf
        type(boozer_surface_t) :: surf
        real(dp) :: minus_variation
        integer :: status
        plus = .false.
        if (.not. has_geometry(bf)) return
        call boozer_surface(bf, bf%d%s((bf%d%nsurf + 1)/2), surf, status)
        if (status /= BOOZER_OK) return
        minus_variation = tangent_variation(surf)
        surf%n = -surf%n
        surf%vmn = -surf%vmn
        surf%vma = -surf%vma
        plus = tangent_variation(surf) < 0.5_dp*minus_variation
    end function has_plus_phase

    !> Relative standard deviation of |B| |X_phiB + iota X_theta| on a surface.
    pure real(dp) function tangent_variation(surf) result(variation)
        type(boozer_surface_t), intent(in) :: surf
        integer, parameter :: n = 17
        type(boozer_frame_t) :: f
        real(dp) :: x(n, n), mean
        integer :: i, j
        do j = 1, n
            do i = 1, n
                f = boozer_frame(surf, twopi*(i - 1)/n, twopi*(j - 1)/(n*surf%nper))
                x(i, j) = f%bmod*norm2([f%r_p + surf%iota*f%r_t, f%z_p + surf%iota*f%z_t, &
                    f%r*(f%phi_p + surf%iota*f%phi_t)])
            end do
        end do
        mean = sum(x)/n**2
        variation = 0
        if (mean > 0) variation = sqrt(sum((x - mean)**2)/n**2)/mean
    end function tangent_variation

    !> Between a = m theta - n N_p phi_B, phi = phi_B - v and
    !> a = m theta + n N_p phi_B, phi = phi_B + v.
    subroutine switch_convention(bf)
        type(boozer_file_t), intent(inout) :: bf
        integer :: nm, k
        nm = bf%d%nmode
        bf%d%n = -bf%d%n
        bf%d%vmns = -bf%d%vmns
        bf%d%vmnc = -bf%d%vmnc
        do k = 1, nm
            bf%spline%y(:, 1 + 2*nm + k) = -bf%spline%y(:, 1 + 2*nm + k)
            bf%spline%slope(:, 1 + 2*nm + k) = -bf%spline%slope(:, 1 + 2*nm + k)
            bf%spline%y(:, 1 + 6*nm + k) = -bf%spline%y(:, 1 + 6*nm + k)
            bf%spline%slope(:, 1 + 6*nm + k) = -bf%spline%slope(:, 1 + 6*nm + k)
        end do
        bf%switched = .not. bf%switched
    end subroutine switch_convention

    !> The file has no handedness flag, and producers differ in the sign of
    !> the flux. The currents, with Ampere's law in the orientation of the
    !> chart, and iota fix B; the Boozer form 1/sqrt(g) = B^2/(psi' (G + iota I))
    !> then needs sign(psi' (G + iota I)) = sign(J), J = X_s . (X_theta x X_phiB)
    !> in the right-handed cylinder:
    !>   G = sign(J) mu0 N curr_pol/(2 pi), I = sign(J) mu0 curr_tor/(2 pi),
    !>   psi' = sign(J (G + iota I)) |flux|/(2 pi).
    !> A left-handed chart is then turned right-handed by phi_B -> -phi_B:
    !> n -> -n, iota -> -iota, G -> -G, with I and psi unchanged, so the
    !> consumers' right-handed Boozer formulas hold. A chart whose J changes
    !> sign on the middle surface is refused; a file without geometry or
    !> currents is kept and can follow another file (boozer_adopt_chart).
    subroutine orient_chart(bf, status)
        type(boozer_file_t), intent(inout) :: bf
        integer, intent(out) :: status
        type(boozer_surface_t) :: surf
        type(boozer_point_t) :: p
        real(dp) :: jac(4), g_cov, i_cov
        integer :: k
        status = BOOZER_OK
        if (.not. has_geometry(bf)) return
        call boozer_surface(bf, bf%d%s((bf%d%nsurf + 1)/2), surf, status)
        if (status /= BOOZER_OK) return
        status = BOOZER_ORIENTATION
        do k = 1, 4
            p = boozer_point(surf, twopi*(k - 0.5_dp)/4, twopi*(k - 1)/(4*bf%d%nper))
            jac(k) = p%jacobian
        end do
        ! Without geometry or currents the file carries no orientation.
        if (all(jac == 0) .or. (surf%g_cov == 0 .and. surf%i_cov == 0)) then
            status = BOOZER_OK
            return
        end if
        if (.not. (all(jac > 0) .or. all(jac < 0))) return
        bf%oriented = .true.
        g_cov = sign(1.0_dp, jac(1))*surf%g_cov
        i_cov = sign(1.0_dp, jac(1))*surf%i_cov
        if (g_cov + surf%iota*i_cov == 0) return
        bf%d%flux = sign(abs(bf%d%flux), jac(1)*(g_cov + surf%iota*i_cov))
        if (jac(1) < 0) then
            ! Left-handed Ampere law (G, I negated), then phi_B -> -phi_B
            ! (n, iota, G negated): G keeps the file's sign, I and iota flip.
            bf%chart = -1
            call reverse_phi(bf)
        end if
        status = BOOZER_OK
    end subroutine orient_chart

    !> A perturbation file without geometry, written in the chart of its
    !> equilibrium file ref, takes the chart ref was turned to: for chart -1,
    !> n, iota and I change sign as in orient_chart, the coefficients do not.
    !> Files of different oriented charts are refused. The consumers count n as
    !> the file does, so a converted n is taken back.
    subroutine boozer_adopt_chart(bf, ref, status)
        type(boozer_file_t), intent(inout) :: bf
        type(boozer_file_t), intent(in) :: ref
        integer, intent(out) :: status
        status = BOOZER_OK
        if (bf%switched) call switch_convention(bf)
        if (bf%oriented) then
            if (bf%chart /= ref%chart) status = BOOZER_ORIENTATION
            return
        end if
        if (bf%chart == ref%chart) return
        bf%chart = ref%chart
        call reverse_phi(bf)
        call boozer_field(bf, 0, bf%axi)
    end subroutine boozer_adopt_chart

    !> n, iota and I of the file read with phi_B -> -phi_B.
    subroutine reverse_phi(bf)
        type(boozer_file_t), intent(inout) :: bf
        integer :: nm
        nm = bf%d%nmode
        bf%d%n = -bf%d%n
        bf%spline%y(:, 1) = -bf%spline%y(:, 1)
        bf%spline%slope(:, 1) = -bf%spline%slope(:, 1)
        bf%spline%y(:, 3 + 8*nm) = -bf%spline%y(:, 3 + 8*nm)
        bf%spline%slope(:, 3 + 8*nm) = -bf%spline%slope(:, 3 + 8*nm)
    end subroutine reverse_phi

    !> The field of the modes with n nper = n_tor of a loaded file.
    subroutine boozer_field(bf, n_tor, fld)
        type(boozer_file_t), intent(in) :: bf
        integer, intent(in) :: n_tor
        type(boozer_field_t), intent(out) :: fld
        integer, allocatable :: col(:)
        real(dp) :: pw
        integer :: nm, nk
        nm = bf%d%nmode
        fld%n_tor = n_tor
        fld%psi_prime = bf%d%flux/twopi
        fld%mode = pack([(nk, nk=1, nm)], bf%d%n*bf%d%nper == n_tor)
        fld%m = bf%d%m(fld%mode)
        allocate (fld%half_power(size(fld%m)))
        do nk = 1, size(fld%m)
            fld%half_power(nk) = nint(2*bf%power(fld%mode(nk)))
        end do
        fld%max_half_power = max(0, maxval(fld%half_power))
        col = [1, 2 + 8*nm, 3 + 8*nm, 1 + 3*nm + fld%mode, 1 + 7*nm + fld%mode]
        fld%spline%x = bf%spline%x
        allocate (fld%spline%y(size(bf%spline%x), size(col)), &
            fld%spline%slope(size(bf%spline%x), size(col)))
        do nk = 1, size(col)
            fld%spline%y(:, nk) = bf%spline%y(:, col(nk))
            fld%spline%slope(:, nk) = bf%spline%slope(:, col(nk))
        end do
        fld%y = transpose(fld%spline%y)
        fld%slope = transpose(fld%spline%slope)
        fld%iota%x = bf%spline%x
        fld%iota%y = bf%spline%y(:, 1:1)
        fld%iota%slope = bf%spline%slope(:, 1:1)
        allocate (fld%iota_int(size(fld%iota%x)))
        fld%iota_int(1) = 0
        do nk = 2, size(fld%iota%x)
            pw = fld%iota%x(nk) - fld%iota%x(nk - 1)
            fld%iota_int(nk) = fld%iota_int(nk - 1) + pw*(fld%iota%y(nk - 1, 1) &
                + fld%iota%y(nk, 1))/2 + pw**2*(fld%iota%slope(nk - 1, 1) &
                - fld%iota%slope(nk, 1))/12
        end do
    end subroutine boozer_field

    !> iota, G, I [T m], dG/ds, dI/ds and the harmonics bmnc, bmns [T] of fld
    !> with their s derivatives at s, as boozer_surface gives them.
    subroutine boozer_field_eval(fld, s, iota, g_cov, i_cov, g_cov_s, i_cov_s, bmn, bma, &
            bmn_s, bma_s, status)
        type(boozer_field_t), intent(in) :: fld
        real(dp), intent(in) :: s
        real(dp), intent(out) :: iota, g_cov, i_cov, g_cov_s, i_cov_s
        real(dp), intent(out) :: bmn(:), bma(:), bmn_s(:), bma_s(:)
        integer, intent(out) :: status
        real(dp) :: g(3 + 2*size(fld%m)), g_s(3 + 2*size(fld%m)), f, f_s
        real(dp) :: rs(0:fld%max_half_power), h, t, h00, h10, h01, h11, d00, d10, d01, d11
        integer :: k, nm, n, lo, hi, mid
        status = BOOZER_OUTSIDE
        if (.not. allocated(fld%y)) return
        n = size(fld%spline%x)
        if (s < fld%spline%x(1) .or. s > fld%spline%x(n)) return
        nm = size(fld%m)
        ! The Hermite form of cubic_spline_eval on the node-major data.
        lo = 1
        hi = n - 1
        do while (hi > lo)
            mid = (lo + hi + 1)/2
            if (s >= fld%spline%x(mid)) then
                lo = mid
            else
                hi = mid - 1
            end if
        end do
        h = fld%spline%x(lo + 1) - fld%spline%x(lo)
        t = (s - fld%spline%x(lo))/h
        h00 = (1 + 2*t)*(1 - t)**2
        h10 = h*t*(1 - t)**2
        h01 = t*t*(3 - 2*t)
        h11 = h*t*t*(t - 1)
        d00 = 6*t*(t - 1)/h
        d10 = (1 - t)*(1 - 3*t)
        d01 = -d00
        d11 = t*(3*t - 2)
        g = h00*fld%y(:, lo) + h10*fld%slope(:, lo) + h01*fld%y(:, lo + 1) &
            + h11*fld%slope(:, lo + 1)
        g_s = d00*fld%y(:, lo) + d10*fld%slope(:, lo) + d01*fld%y(:, lo + 1) &
            + d11*fld%slope(:, lo + 1)
        iota = g(1)
        g_cov = mu0*g(2)/twopi
        i_cov = mu0*g(3)/twopi
        g_cov_s = mu0*g_s(2)/twopi
        i_cov_s = mu0*g_s(3)/twopi
        ! s^(j/2) of radial_power by products of sqrt(s), d/ds = (j/2) s^(j/2)/s.
        rs(0) = 1
        if (fld%max_half_power > 0) rs(1) = sqrt(s)
        do k = 2, fld%max_half_power
            rs(k) = rs(k - 1)*rs(1)
        end do
        do k = 1, nm
            f = rs(fld%half_power(k))
            f_s = 0.5_dp*fld%half_power(k)*f/s
            bmn(k) = f*g(3 + k)
            bma(k) = f*g(3 + nm + k)
            bmn_s(k) = f_s*g(3 + k) + f*g_s(3 + k)
            bma_s(k) = f_s*g(3 + nm + k) + f*g_s(3 + nm + k)
        end do
        status = BOOZER_OK
    end subroutine boozer_field_eval

    !> int_{s0}^s iota ds of the iota spline, exactly: the closed-form
    !> integrals of its cubic pieces, node sums and partial pieces taken
    !> apart so that short ranges keep their digits; zero outside the file.
    pure real(dp) function boozer_iota_integral(fld, s0, s) result(v)
        type(boozer_field_t), intent(in) :: fld
        real(dp), intent(in) :: s0, s
        integer :: n, k0, k1
        v = 0
        if (.not. allocated(fld%iota_int)) return
        n = size(fld%iota%x)
        if (min(s0, s) < fld%iota%x(1) .or. max(s0, s) > fld%iota%x(n)) return
        k0 = interval(s0)
        k1 = interval(s)
        v = (fld%iota_int(k1) - fld%iota_int(k0)) + (piece(k1, s) - piece(k0, s0))
    contains
        pure integer function interval(x) result(lo)
            real(dp), intent(in) :: x
            integer :: hi, mid
            lo = 1
            hi = n - 1
            do while (hi > lo)
                mid = (lo + hi + 1)/2
                if (x >= fld%iota%x(mid)) then
                    lo = mid
                else
                    hi = mid - 1
                end if
            end do
        end function interval

        !> int from node lo to x of the Hermite piece (basis h00, h10, h01, h11).
        pure real(dp) function piece(lo, x) result(q)
            integer, intent(in) :: lo
            real(dp), intent(in) :: x
            real(dp) :: h, t
            h = fld%iota%x(lo + 1) - fld%iota%x(lo)
            t = (x - fld%iota%x(lo))/h
            q = h*(fld%iota%y(lo, 1)*(t**4/2 - t**3 + t) &
                + h*fld%iota%slope(lo, 1)*(t**4/4 - 2*t**3/3 + t**2/2) &
                + fld%iota%y(lo + 1, 1)*(t**3 - t**4/2) &
                + h*fld%iota%slope(lo + 1, 1)*(t**4/4 - t**3/3))
        end function piece
    end function boozer_iota_integral

    !> cos(m theta) and sin(m theta) by angle addition from one sincos (rounding
    !> grows like |m| epsilon).
    pure subroutine boozer_harmonics(m, theta, cm, sm)
        integer, intent(in) :: m(:)
        real(dp), intent(in) :: theta
        real(dp), intent(out) :: cm(:), sm(:)
        complex(dp) :: z(0:max(0, maxval(abs(m)))), e
        integer :: k
        e = cmplx(cos(theta), sin(theta), dp)
        z(0) = 1
        do k = 1, ubound(z, 1)
            z(k) = z(k - 1)*e
        end do
        do k = 1, size(m)
            cm(k) = real(z(abs(m(k))), dp)
            sm(k) = sign(1, m(k))*aimag(z(abs(m(k))))
        end do
    end subroutine boozer_harmonics

    !> iota at s, zero outside the file as from boozer_surface.
    real(dp) function boozer_iota(fld, s) result(iota)
        type(boozer_field_t), intent(in) :: fld
        real(dp), intent(in) :: s
        real(dp) :: v_s
        iota = 0
        if (.not. allocated(fld%iota%x)) return
        if (s < fld%iota%x(1) .or. s > fld%iota%x(size(fld%iota%x))) return
        call spline_value(fld%iota, s, iota, v_s)
    end function boozer_iota

    !> Value and derivative of the first column of sp at x, the Hermite form of
    !> cubic_spline_eval without array temporaries (scalar hot paths).
    pure subroutine spline_value(sp, x, v, v_x)
        type(cubic_spline_t), intent(in) :: sp
        real(dp), intent(in) :: x
        real(dp), intent(out) :: v, v_x
        real(dp) :: h, t
        integer :: n, lo, hi, mid
        n = size(sp%x)
        lo = 1
        hi = n - 1
        do while (hi > lo)
            mid = (lo + hi + 1)/2
            if (x >= sp%x(mid)) then
                lo = mid
            else
                hi = mid - 1
            end if
        end do
        h = sp%x(lo + 1) - sp%x(lo)
        t = (x - sp%x(lo))/h
        v = (1 + 2*t)*(1 - t)**2*sp%y(lo, 1) + h*t*(1 - t)**2*sp%slope(lo, 1) &
            + t*t*(3 - 2*t)*sp%y(lo + 1, 1) + h*t*t*(t - 1)*sp%slope(lo + 1, 1)
        v_x = 6*t*(t - 1)/h*(sp%y(lo, 1) - sp%y(lo + 1, 1)) + (1 - t)*(1 - 3*t)*sp%slope(lo, 1) &
            + t*(3*t - 2)*sp%slope(lo + 1, 1)
    end subroutine spline_value

    subroutine boozer_surface(bf, s, surf, status)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s
        type(boozer_surface_t), intent(out) :: surf
        integer, intent(out) :: status
        real(dp), allocatable :: g(:), g_s(:)
        real(dp) :: f, f_s
        integer :: nm, i

        status = BOOZER_OUTSIDE
        if (.not. allocated(bf%spline%x)) return
        if (s < bf%d%s(1) .or. s > bf%d%s(bf%d%nsurf)) return
        nm = bf%d%nmode
        allocate (g(3 + 8*nm), g_s(3 + 8*nm))
        call cubic_spline_eval(bf%spline, s, g, g_s)
        surf%s = s
        surf%nper = bf%d%nper
        surf%chart = bf%chart
        surf%m = bf%d%m
        surf%n = bf%d%n
        surf%iota = g(1)
        surf%diota_ds = g_s(1)
        surf%g_cov = mu0*g(2 + 8*nm)/twopi
        surf%i_cov = mu0*g(3 + 8*nm)/twopi
        surf%g_cov_s = mu0*g_s(2 + 8*nm)/twopi
        surf%i_cov_s = mu0*g_s(3 + 8*nm)/twopi
        surf%psi_prime = bf%d%flux/twopi
        allocate (surf%rmn(nm), surf%zmn(nm), surf%vmn(nm), surf%bmn(nm), &
            surf%rmn_s(nm), surf%zmn_s(nm), surf%vmn_s(nm), surf%bmn_s(nm), &
            surf%rma(nm), surf%zma(nm), surf%vma(nm), surf%bma(nm), &
            surf%rma_s(nm), surf%zma_s(nm), surf%vma_s(nm), surf%bma_s(nm))
        do i = 1, nm
            call boozer_axis_factor(s, bf%power(i), f, f_s)
            surf%rmn(i) = f*g(1 + i)
            surf%zmn(i) = f*g(1 + nm + i)
            surf%vmn(i) = f*g(1 + 2*nm + i)
            surf%bmn(i) = f*g(1 + 3*nm + i)
            surf%rmn_s(i) = f_s*g(1 + i) + f*g_s(1 + i)
            surf%zmn_s(i) = f_s*g(1 + nm + i) + f*g_s(1 + nm + i)
            surf%vmn_s(i) = f_s*g(1 + 2*nm + i) + f*g_s(1 + 2*nm + i)
            surf%bmn_s(i) = f_s*g(1 + 3*nm + i) + f*g_s(1 + 3*nm + i)
            surf%rma(i) = f*g(1 + 4*nm + i)
            surf%zma(i) = f*g(1 + 5*nm + i)
            surf%vma(i) = f*g(1 + 6*nm + i)
            surf%bma(i) = f*g(1 + 7*nm + i)
            surf%rma_s(i) = f_s*g(1 + 4*nm + i) + f*g_s(1 + 4*nm + i)
            surf%zma_s(i) = f_s*g(1 + 5*nm + i) + f*g_s(1 + 5*nm + i)
            surf%vma_s(i) = f_s*g(1 + 6*nm + i) + f*g_s(1 + 6*nm + i)
            surf%bma_s(i) = f_s*g(1 + 7*nm + i) + f*g_s(1 + 7*nm + i)
        end do
        status = BOOZER_OK
    end subroutine boozer_surface

    pure function boozer_point(surf, theta, phi_b) result(p)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: theta, phi_b
        type(boozer_point_t) :: p
        type(boozer_frame_t) :: f

        f = boozer_frame(surf, theta, phi_b)
        p%r = f%r; p%z = f%z; p%phi = f%phi; p%bmod = f%bmod
        call boozer_metric(f%r, f%r_s, f%r_t, f%r_p, f%z_s, f%z_t, f%z_p, &
            f%phi_s, f%phi_t, f%phi_p, p%jacobian, p%grad_s)
    end function boozer_point

    pure function boozer_frame(surf, theta, phi_b) result(f)
        type(boozer_surface_t), intent(in) :: surf
        real(dp), intent(in) :: theta, phi_b
        type(boozer_frame_t) :: f
        real(dp) :: a, c, sn, mm, nn, v, v_s, v_t, v_p, shift
        integer :: i

        v = 0; v_s = 0; v_t = 0; v_p = 0
        do i = 1, size(surf%m)
            mm = surf%m(i)
            nn = surf%n(i)*surf%nper
            a = mm*theta - nn*phi_b
            c = cos(a); sn = sin(a)
            f%r = f%r + surf%rmn(i)*c + surf%rma(i)*sn
            f%z = f%z + surf%zmn(i)*sn + surf%zma(i)*c
            f%bmod = f%bmod + surf%bmn(i)*c + surf%bma(i)*sn
            v = v + surf%vmn(i)*sn + surf%vma(i)*c
            f%r_s = f%r_s + surf%rmn_s(i)*c + surf%rma_s(i)*sn
            f%r_t = f%r_t + mm*(surf%rma(i)*c - surf%rmn(i)*sn)
            f%r_p = f%r_p + nn*(surf%rmn(i)*sn - surf%rma(i)*c)
            f%z_s = f%z_s + surf%zmn_s(i)*sn + surf%zma_s(i)*c
            f%z_t = f%z_t + mm*(surf%zmn(i)*c - surf%zma(i)*sn)
            f%z_p = f%z_p + nn*(surf%zma(i)*sn - surf%zmn(i)*c)
            v_s = v_s + surf%vmn_s(i)*sn + surf%vma_s(i)*c
            v_t = v_t + mm*(surf%vmn(i)*c - surf%vma(i)*sn)
            v_p = v_p + nn*(surf%vma(i)*sn - surf%vmn(i)*c)
            f%bmod_s = f%bmod_s + surf%bmn_s(i)*c + surf%bma_s(i)*sn
            f%bmod_t = f%bmod_t + mm*(surf%bma(i)*c - surf%bmn(i)*sn)
            f%bmod_p = f%bmod_p + nn*(surf%bmn(i)*sn - surf%bma(i)*c)
        end do
        shift = twopi/surf%nper
        f%phi = surf%chart*phi_b - shift*v
        f%phi_s = -shift*v_s
        f%phi_t = -shift*v_t
        f%phi_p = surf%chart - shift*v_p
    end function boozer_frame

    !> Ratio of the surface integrals of the geometric Jacobian
    !! X_s.(X_theta x X_phiB) and of the Boozer flux-function Jacobian
    !! psi'(G + iota I)/B^2. It differs from 1 where the file's geometry and
    !! currents disagree. NEO-2 averages with the flux-function form, so its
    !! <|grad s|> is this ratio times the geometric one.
    function boozer_jacobian_ratio(surf, n_theta) result(ratio)
        type(boozer_surface_t), intent(in) :: surf
        integer, intent(in) :: n_theta
        real(dp) :: ratio, geometric, flux
        type(boozer_point_t) :: p
        integer :: it
        geometric = 0; flux = 0
        do it = 0, n_theta - 1
            p = boozer_point(surf, twopi*it/n_theta, 0.0_dp)
            geometric = geometric + abs(p%jacobian)
            flux = flux + abs(surf%psi_prime*(surf%g_cov + surf%iota*surf%i_cov)) &
                /p%bmod**2
        end do
        ratio = geometric/flux
    end function boozer_jacobian_ratio

    !> Flux-surface averages <|grad s|> and <B^2> with the Jacobian weight on
    !! a uniform (theta, phi_B) grid over one field period.
    subroutine boozer_average(surf, n_theta, n_phi, grad_s, b2)
        type(boozer_surface_t), intent(in) :: surf
        integer, intent(in) :: n_theta, n_phi
        real(dp), intent(out) :: grad_s, b2
        type(boozer_point_t) :: p
        real(dp) :: weight, total
        integer :: it, ip

        grad_s = 0; b2 = 0; total = 0
        do ip = 0, n_phi - 1
            do it = 0, n_theta - 1
                p = boozer_point(surf, twopi*it/n_theta, &
                    twopi*ip/(n_phi*surf%nper))
                weight = abs(p%jacobian)
                total = total + weight
                grad_s = grad_s + weight*p%grad_s
                b2 = b2 + weight*p%bmod**2
            end do
        end do
        grad_s = grad_s/total
        b2 = b2/total
    end subroutine boozer_average

end module milca_boozer_file
