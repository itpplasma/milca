module milca_itg_lines
    !! Threshold and strength of ion temperature gradient turbulence from the geometry of field
    !! lines (docs/profile-transport.md, "Stellarator turbulence"), a fit to nonlinear gyrokinetic
    !! runs with Boltzmann electrons and T_i = T_e in stellarators:
    !!   Q/Q_gB = strength f_q^slope_q g_T (g_T - threshold f_s^(-slope_s) - 1.10 g_n)_+,
    !! with g_T = -d ln T_i/drho, g_n = -d ln n/drho. The electron-scale flux is a published fit to
    !! runs in Wendelstein 7-X.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_local_ballooning, only: line_geometry
    use milca_profile_geometry, only: profile_geometry_t
    implicit none
    private
    public :: field_line, turn_length, itg_line, itg_faces
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: strength = 0.857_dp, slope_q = 0.756_dp
    real(dp), parameter :: threshold = 0.277_dp, slope_s = 1.697_dp
contains
    subroutine field_line(eq, rho, theta0, zeta0, minor, reference, step, line, status)
        !! Fields at points in equal steps of the arc length [minor] on a line centred at the angles
        !! theta0 and zeta0 with x = minor rho and B = B_r grad y x grad x, grad y without the
        !! secular part at the centre. line(:, i) = B/B_r, |grad x|^2, |grad y|^2,
        !! grad x.grad y, the drifts minor (b x kappa).k and minor (b x grad B).k/B times B_r/B for
        !! k = grad y, positive where they destabilise, and both for k = grad x. reference: B_r in
        !! units of eq
        class(flux_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: rho, theta0, zeta0, minor, reference, step
        real(dp), intent(out) :: line(:, :)
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp) :: alpha, s, k1, k2, k3, k4, now(8)
        integer :: i, side, n
        n = size(line, 2)
        status = 0
        call eq%evaluate(rho, theta0, zeta0, e)
        alpha = theta0 + e%lam0(1) - e%iota*zeta0
        do side = -1, 1, 2
            s = 0
            if (mod(n, 2) == 1) call point(s, k1)
            if (mod(n, 2) == 1) line(:, (n + 1)/2) = now
            do i = 1, n/2
                ! An even number of points lies half a step off the centre
                call advance(merge(0.5_dp, 1.0_dp, i == 1 .and. mod(n, 2) == 0)*side*step*minor)
                if (status == 0) call point(s, k1)
                if (status /= 0) return
                line(:, merge(n/2 + 1 - i, (n + 1)/2 + i, side == -1)) = now
            end do
        end do
    contains
        subroutine advance(h)
            real(dp), intent(in) :: h
            call point(s, k1)
            if (status == 0) call point(s + h/2*k1, k2)
            if (status == 0) call point(s + h/2*k2, k3)
            if (status == 0) call point(s + h*k3, k4)
            s = s + h/6*(k1 + 2*k2 + 2*k3 + k4)
        end subroutine advance

        subroutine point(at, slope)
            !! now at zeta0 + at, slope = d zeta/dl
            real(dp), intent(in) :: at
            real(dp), intent(out) :: slope
            real(dp) :: angle, bz, bb, wave2, geodesic(2), radial(3), sense
            call line_geometry(eq, rho, alpha, zeta0, at, 0.0_dp, e, angle, bz, bb, wave2, &
                geodesic, status, radial)
            slope = 1
            if (status /= 0) return
            slope = abs(bz)/sqrt(bb)
            ! kappa.grad psi < 0 destabilises. Without pressure the second value is that of
            ! grad(B^2/2) alone
            sense = -sign(1.0_dp, e%psi1)
            associate (y => minor*rho)
                now = [sqrt(bb)/reference, minor**2*radial_square(e), y**2*wave2, &
                    minor*y*sense*radial(1), sense*minor*y*reference*geodesic/bb, &
                    minor**2*reference*radial(2:3)/bb]
            end associate
        end subroutine point

        pure real(dp) function radial_square(e)
            !! |grad rho|^2
            type(flux_point_t), intent(in) :: e
            real(dp) :: normal(3)
            associate (a => e%xu(:, 2), c => e%xu(:, 3))
                normal = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
            end associate
            radial_square = sum(normal**2)/dot_product(e%xu(:, 1), normal)**2
        end function radial_square
    end subroutine field_line

    subroutine turn_length(eq, rho, theta0, zeta0, minor, length, status)
        !! Length of the line [minor] over one poloidal turn around the angles theta0 and zeta0
        class(flux_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: rho, theta0, zeta0, minor
        real(dp), intent(out) :: length
        integer, intent(out) :: status
        integer, parameter :: points = 512
        type(flux_point_t) :: e
        real(dp) :: alpha, angle, bz, bb, wave2, geodesic(2), step
        integer :: i
        call eq%evaluate(rho, theta0, zeta0, e)
        alpha = theta0 + e%lam0(1) - e%iota*zeta0
        step = 2*pi/abs(e%iota)/points
        length = 0
        status = 0
        do i = 1, points
            call line_geometry(eq, rho, alpha, zeta0, (i - (points + 1)/2.0_dp)*step, 0.0_dp, e, &
                angle, bz, bb, wave2, geodesic, status)
            if (status /= 0) return
            length = length + step*sqrt(bb)/abs(bz)/minor
        end do
    end subroutine turn_length

    subroutine itg_line(eq, rho, theta0, zeta0, minor, reference, length, n, fq, fs, gx, status)
        !! Averages over n points on a line of the given length in units of minor:
        !!   f_q = <(H(curvature) + 0.2) |grad x|^3 B_r/B>,
        !!   f_s = <(H(grad B) + 0.4) |grad x| (B_r/B)^(1/2)>,
        !!   gx = <|grad x|/B>/<1/B>, H = 1 where the drift is destabilising.
        class(flux_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: rho, theta0, zeta0, minor, reference, length
        integer, intent(in) :: n
        real(dp), intent(out) :: fq, fs, gx
        integer, intent(out) :: status
        real(dp) :: line(8, n)
        fq = 0; fs = 0; gx = 0
        call field_line(eq, rho, theta0, zeta0, minor, reference, length/n, line, status)
        if (status /= 0) return
        associate (b => line(1, :), grad => sqrt(line(2, :)))
            fq = sum(merge(1.2_dp, 0.2_dp, line(5, :) > 0)*grad**3/b)/n
            fs = sum(merge(1.4_dp, 0.4_dp, line(6, :) > 0)*grad/sqrt(b))/n
            gx = sum(grad/b)/sum(1/b)
        end associate
    end subroutine itg_line

    subroutine itg_faces(eq, nfp, unit, g, status)
        !! Coefficients on the faces of g, the mean over the four symmetric field lines through
        !! theta = 0, pi and zeta = 0, pi/nfp. The runs give <Q.grad x>/<|grad x|>. eq has
        !! lengths in m and B in units of unit [T].
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit
        type(profile_geometry_t), intent(inout) :: g
        integer, intent(out) :: status
        integer, parameter :: points = 96, lines = 4
        type(flux_point_t) :: e
        real(dp) :: minor, reference, rho, fq, fs, gx, limit, strong, mean, unit_flux, at
        integer :: j, i, bad, st
        if (allocated(g%line_limit)) deallocate (g%line_limit, g%line_strength, g%line_electron)
        allocate (g%line_limit(g%n), g%line_strength(g%n), g%line_electron(4, g%n))
        ! Minor radius of the plasma: r extrapolated to rho = 1 from the outermost face
        minor = g%radius(g%n) + g%slope(g%n)*(1 - (g%n - 0.5_dp)*g%edge/g%n)
        call eq%evaluate(g%edge, 0.0_dp, 0.0_dp, e)
        reference = abs(e%psi1)/(g%edge*minor**2)
        bad = 0
        !$omp parallel do schedule(dynamic) default(none) reduction(+:bad) &
        !$omp shared(eq, nfp, unit, g, minor, reference) &
        !$omp private(rho, fq, fs, gx, limit, strong, mean, unit_flux, at, i, st)
        do j = 1, g%n
            rho = (j - 0.5_dp)*g%edge/g%n
            limit = 0; strong = 0; mean = 0
            do i = 0, lines - 1
                call itg_line(eq, rho, pi*mod(i, 2), pi*(i/2)/nfp, minor, reference, &
                    24*pi, points, fq, fs, gx, st)
                if (st /= 0) bad = bad + 1
                if (st /= 0) exit
                limit = limit + threshold*fs**(-slope_s)/lines
                strong = strong + gx*strength*fq**slope_q/lines
                mean = mean + gx/lines
            end do
            ! g_T = (r'/R) R/L_T, heat V' <q.grad rho> through the face
            unit_flux = 4*pi**2*g%major*g%radius(j)*g%slope(j) &
                /(g%area(j)*minor**3*(reference*unit)**2)
            g%line_limit(j) = limit*g%major/g%slope(j)
            g%line_strength(j) = strong*g%slope(j)/g%major*unit_flux
            ! Farcas et al., arXiv:2511.04567, Eqs. (1), (B1), fitted for 0.1 <= rho <= 0.8
            at = min(max(rho, 0.1_dp), 0.8_dp)
            g%line_electron(:, j) = [mean*unit_flux*(0.43_dp - 1.27_dp*at + 2.47_dp*at**2), &
                2.80_dp + 0.55_dp*at - 2.53_dp*at**2, 1.04_dp + 0.17_dp*at, &
                0.76_dp*at - 1.83_dp]
        end do
        !$omp end parallel do
        status = merge(0, 1, bad == 0)
    end subroutine itg_faces
end module milca_itg_lines
