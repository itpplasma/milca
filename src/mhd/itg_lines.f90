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
    public :: itg_line, itg_faces
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: strength = 0.857_dp, slope_q = 0.756_dp
    real(dp), parameter :: threshold = 0.277_dp, slope_s = 1.697_dp
contains
    subroutine itg_line(eq, rho, theta0, zeta0, minor, reference, length, n, fq, fs, gx, status)
        !! Averages over n points in equal steps of the arc length on a line of the given length in
        !! units of minor, centred at the angles theta0 and zeta0:
        !!   f_q = <(H(-b x kappa.grad y) + 0.2) |grad x|^3 B_r/B>,
        !!   f_s = <(H(-b x grad B.grad y) + 0.4) |grad x| (B_r/B)^(1/2)>,
        !!   gx = <|grad x|/B>/<1/B>,
        !! x = minor rho, H = 1 where the drift is destabilising. reference: B_r in units of eq.
        class(flux_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: rho, theta0, zeta0, minor, reference, length
        integer, intent(in) :: n
        real(dp), intent(out) :: fq, fs, gx
        integer, intent(out) :: status
        type(flux_point_t) :: e
        real(dp) :: alpha, step, s, k1, k2, k3, k4, grad, curvature, drift, b, weight
        integer :: i, side
        fq = 0; fs = 0; gx = 0; weight = 0
        call eq%evaluate(rho, theta0, zeta0, e)
        alpha = theta0 + e%lam0(1) - e%iota*zeta0
        step = length*minor/n
        do side = -1, 1, 2
            s = 0
            do i = 1, n/2
                ! Midpoints of the steps: half a step to the first one
                call advance(merge(0.5_dp, 1.0_dp, i == 1)*side*step)
                if (status /= 0) return
                call point(s, k1)
                if (status /= 0) return
                fq = fq + (merge(1.2_dp, 0.2_dp, curvature > 0)*grad**3/b)/n
                fs = fs + (merge(1.4_dp, 0.4_dp, drift > 0)*grad/sqrt(b))/n
                gx = gx + grad/b
                weight = weight + 1/b
            end do
        end do
        gx = gx/weight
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
            !! Drifts, |grad x| and B/B_r at zeta0 + at, slope = d zeta/dl
            real(dp), intent(in) :: at
            real(dp), intent(out) :: slope
            real(dp) :: angle, bz, bb, wave2, geodesic(2), normal(3)
            call line_geometry(eq, rho, alpha, zeta0, at, 0.0_dp, e, angle, bz, bb, wave2, &
                geodesic, status)
            slope = 1
            if (status /= 0) return
            slope = abs(bz)/sqrt(bb)
            associate (a => e%xu(:, 2), c => e%xu(:, 3))
                normal = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
            end associate
            grad = minor*norm2(normal)/abs(dot_product(e%xu(:, 1), normal))
            b = sqrt(bb)/reference
            ! kappa.grad psi < 0 destabilises. Without pressure the second value is that of
            ! grad(B^2/2) alone
            curvature = -sign(1.0_dp, e%psi1)*geodesic(1)
            drift = -sign(1.0_dp, e%psi1)*geodesic(2)
        end subroutine point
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
