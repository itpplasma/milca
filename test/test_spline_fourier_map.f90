module sf_map_test_force
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_boundary_force_t, SF_OK, SF_R, SF_Z
    implicit none
    ! Boundary force -g0 + kappa (y - y0) + (a p + b p^2) on the R(m 1, n 0)
    ! coefficient, with the bordered parameter p and c = 1 - p. From p = 0 at
    ! the balanced start, the correction dp = c alone raises the merit
    ! sqrt(|g|^2 + (a c)^2) from a to |a + b| when b > 0.
    type, extends(sf_boundary_force_t) :: spring_t
        real(dp), allocatable :: g0(:, :), y0(:, :)
        real(dp) :: kappa = 0, a = 0, b = 0, p = 0
        integer :: k1 = 0
    contains
        procedure :: force => spring_force
        procedure :: stiffness => spring_stiffness
        procedure :: parameter_terms => spring_parameter
        procedure :: constraint => spring_constraint
        procedure :: shift_parameter => spring_shift
        procedure :: energy => spring_energy
        procedure :: energy_hessian => spring_stiffness
    end type
contains
    subroutine spring_force(self, map, gradient, status)
        class(spring_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(inout) :: gradient(:, :, :)
        integer, intent(out) :: status
        integer :: f
        do f = SF_R, SF_Z
            where (.not. map%fixed(map%nbasis, :, f)) gradient(map%nbasis, :, f) = &
                gradient(map%nbasis, :, f) - self%g0(:, f) &
                + self%kappa*(map%y(map%nbasis, :, f) - self%y0(:, f))
        end do
        gradient(map%nbasis, self%k1, SF_R) = gradient(map%nbasis, self%k1, SF_R) &
            + self%a*self%p + self%b*self%p**2
        status = SF_OK
    end subroutine

    subroutine spring_energy(self, map, value, status, gradient)
        ! sum over the free boundary coefficients of -g0 (y - y0) + kappa
        ! (y - y0)^2/2, plus (a p + b p^2)(y - y0) on R(m 1, n 0): its
        ! gradient is spring_force's addition and its Hessian spring_stiffness
        class(spring_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: value
        integer, intent(out) :: status
        real(dp), intent(out), optional :: gradient(:)
        real(dp) :: dy(map%nmode, 2)
        integer :: f
        dy = map%y(map%nbasis, :, SF_R:SF_Z) - self%y0
        do f = SF_R, SF_Z
            where (map%fixed(map%nbasis, :, f)) dy(:, f) = 0
        end do
        value = sum(-self%g0*dy + 0.5_dp*self%kappa*dy**2) &
            + (self%a*self%p + self%b*self%p**2)*dy(self%k1, SF_R)
        if (present(gradient)) then
            gradient = [-self%g0(:, 1) + self%kappa*dy(:, 1), -self%g0(:, 2) + self%kappa*dy(:, 2)]
            gradient(self%k1) = gradient(self%k1) + self%a*self%p + self%b*self%p**2
            where ([map%fixed(map%nbasis, :, SF_R), map%fixed(map%nbasis, :, SF_Z)]) gradient = 0
        end if
        status = SF_OK
    end subroutine

    subroutine spring_stiffness(self, map, h, status)
        class(spring_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        integer :: i
        h = 0
        do i = 1, 2*map%nmode
            if (.not. map%fixed(map%nbasis, mod(i - 1, map%nmode) + 1, merge(SF_R, SF_Z, &
                i <= map%nmode))) h(i, i) = self%kappa
        end do
        status = SF_OK
    end subroutine

    subroutine spring_parameter(self, map, fp, status)
        class(spring_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fp(:, :, :)
        integer, intent(out) :: status
        fp = 0
        fp(map%nbasis, self%k1, SF_R) = self%a + 2*self%b*self%p
        status = SF_OK
    end subroutine

    subroutine spring_constraint(self, map, c, status)
        class(spring_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: c
        integer, intent(out) :: status
        c = 1 - self%p
        status = SF_OK
        if (.false.) c = map%y(1, 1, 1)
    end subroutine

    subroutine spring_shift(self, dp_)
        class(spring_t), intent(inout) :: self
        real(dp), intent(in) :: dp_
        self%p = self%p + dp_
    end subroutine
end module

program test_spline_fourier_map
    ! Internal consistency of the spline-Fourier map on a rotating ellipse
    ! (nfp 3, mpol 3, ntor 2, 4 elements, degree 3) at a generic state, for
    ! the spline and the harmonic lambda:
    ! 1. R is regular on the axis: its even part along a diameter is O(rho^2);
    ! 2. the gradient against central differences of W;
    ! 3. the Hessian action (band, border and corner), all unknowns and
    !    lambda alone, against central differences of the gradient;
    ! 4. lambda elimination leaves no lambda gradient;
    ! 5. Newton from the initial map converges, and both lambda forms reach
    !    the same energy up to their different discrete spaces;
    ! 6. the fold check flags a map that is positive at every Gauss point but
    !    folds between two of them, and passes the unfolded map; the fold
    !    barrier on the points of the fold check: its Taylor remainders with
    !    the exact gradient and Hessian fall as h^2 and h^3;
    ! 7. the stationary Newton (band LU on indefinite Hessians), harmonic
    !    lambda, from a perturbed map where the Hessian is indefinite reaches
    !    the minimiser's state;
    ! 8. the free-boundary angle remap restores the reference spacing;
    ! 9. the free-boundary Newton converges with a bordered parameter whose
    !    own correction raises the merit;
    ! 10. the free-boundary trust-region Newton (fortopt) on the energy W + e,
    !    along the fold barrier path, ends where its gradient vanishes;
    ! 11. on the gauge slice of least spectral width (Riemannian trust region
    !    with retraction) it ends on the slice, c = 0, where the gradient is
    !    normal to it: g = -A^T mu with the multipliers fitted here;
    ! 12. a torus of circles about a helical axis, sampled in a distorted
    !    angle, comes back from sf_slice_boundary as its exact modes in the
    !    uniform angle, which minimises the width, on the slice c = 0;
    ! 13. a shaped section, whose relabelling stages end at the roundoff of
    !    the width gradient, gives the same boundary from two sample angles;
    ! 14. prescribed current (check_current): Ampere at every radial point
    !    after the joint (lambda, chip) elimination, Taylor remainders of W_I,
    !    and the fixed-boundary trust-region solve of W_I.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_relaxed_status, sf_map_report_t, SF_BAD_INPUT, &
        SF_NOT_CONVERGED, SF_FOLDED
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_energy, sf_map_hessian, sf_map_dof, &
        sf_map_eliminate_lambda, sf_map_point, sf_map_solve, sf_map_report_t, SF_OK, &
        SF_LAMBDA, sf_map_fold_check, sf_map_solve_stationary, sf_map_compose, sf_map_set_gauge, &
        sf_gauge_basis, &
        sf_gauge_retract, sf_gauge_quality, sf_map_barrier_points, sf_map_enclosed_current, &
        sf_map_border_width, sf_map_centroid_axis, sf_map_free_boundary
    use milca_toroidal_profile, only: toroidal_profile_t
    use sf_map_test_force, only: spring_t
    use milca_spline_fourier_trust, only: sf_trust_solve, sf_trust_problem_t, sf_trust_init, &
        sf_slice_boundary, sf_trust_tangent
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t, TR_CONVERGED
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0_si = 4e-7_dp*pi
    type(sf_map_t) :: map, probe, fm
    real(dp), allocatable :: fold_y0(:, :, :)
    real(dp) :: h, wsolved(2)
    integer :: status, failures, pass
    failures = 0
    ! Richardson differences: O(h^4) truncation, roundoff ~ eps W/(h |g.d|)
    h = 1e-5_dp
    do pass = 1, 2
        call setup(pass == 2)
        print '(a)', merge('harmonic lambda', 'spline lambda  ', pass == 2)
        call perturb()
        call check_axis()
        call check_gradient()
        call check_hessian(.false.)
        call check_hessian(.true.)
        call check_elimination()
        call setup(pass == 2)
        call check_newton(wsolved(pass))
        if (pass == 2) call check_stationary(wsolved(pass))
    end do
    do pass = 1, 2
        call setup(pass == 2, asymmetric=.true.)
        print '(a)', merge('without symmetry, harmonic lambda', &
            'without symmetry, spline lambda  ', pass == 2)
        call perturb()
        call check_axis()
        call check_gradient()
        call check_hessian(.false.)
        call check_hessian(.true.)
        call check_elimination()
    end do
    call check_shifted()
    ! The two discrete spaces differ by the lambda radial freedom, which
    ! the continuum energy does not see; the difference is truncation.
    call verdict('W(spline lambda) - W(harmonic lambda), relative', &
        abs(wsolved(1) - wsolved(2))/abs(wsolved(1)), 1e-6_dp)
    ! free boundary: the boundary slot's R, Z are unknowns
    do pass = 1, 2
        call setup(pass == 2)
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        print '(a)', merge('free boundary, spline lambda  ', 'free boundary, harmonic lambda', &
            pass == 1)
        call perturb()
        call check_gradient()
        call check_hessian(.false.)
    end do
    call check_fold()
    call check_barrier()
    call check_relaxed_status()
    call check_relabel()
    call check_bordered()
    call check_trust()
    call check_slice(.false.)
    call check_slice(.true.)
    call check_tangent()
    call check_slice_boundary()
    call check_slice_boundary_shaped()
    call check_current()
    if (failures > 0) error stop 'spline-Fourier map consistency'
contains

    subroutine check_slice_boundary_shaped()
        ! A D-shaped section about a helical axis, sampled at t = s + 0.2
        ! sin(s) + 0.1 sin(2 s - 3 phi) and at t = s - 0.15 sin(s) + 0.05
        ! sin(3 s - 3 phi) + 0.05 sin(3 phi): its least-width angle is not t,
        ! the transfer converges and lands on the same modes from both.
        real(dp), allocatable :: rc(:, :), zs(:, :), rk(:), zk(:), dn(:, :)
        integer :: sample
        call setup(.true.)
        allocate (rc(map%nmode, 2), zs(map%nmode, 2))
        do sample = 1, 2
            call sf_slice_boundary(map, shaped(sample, .true.), shaped(sample, .false.), rk, zk, dn, status)
            call verdict('shaped slice boundary: status', real(status, dp), 0.0_dp)
            rc(:, sample) = rk; zs(:, sample) = zk
        end do
        print '(a,es10.2)', '  shaped slice boundary: largest mode difference between the sample angles ', &
            maxval(abs([rc(:, 1) - rc(:, 2), zs(:, 1) - zs(:, 2)]))
        call verdict('shaped slice boundary: mode difference between the sample angles', &
            maxval(abs([rc(:, 1) - rc(:, 2), zs(:, 1) - zs(:, 2)])), 1e-8_dp)
    end subroutine

    function shaped(sample, radial) result(v)
        ! R (radial) or Z of the D-shaped section on 32 x 16 samples in the
        ! sample angle of the given sample
        integer, intent(in) :: sample
        logical, intent(in) :: radial
        real(dp) :: v(32, 16), s, phi, t
        integer :: i, j
        do j = 1, 16
            phi = 2*pi*(j - 1)/(3*16)
            do i = 1, 32
                s = 2*pi*(i - 1)/32
                if (sample == 1) then
                    t = s + 0.2_dp*sin(s) + 0.1_dp*sin(2*s - 3*phi)
                else
                    t = s - 0.15_dp*sin(s) + 0.05_dp*sin(3*s - 3*phi) + 0.05_dp*sin(3*phi)
                end if
                if (radial) then
                    v(i, j) = 5 + 0.3_dp*cos(3*phi) + cos(t) - 0.2_dp*cos(2*t)
                else
                    v(i, j) = 0.3_dp*sin(3*phi) + 1.3_dp*sin(t)
                end if
            end do
        end do
    end function

    subroutine check_slice_boundary()
        ! R = 5 + d cos(3 phi) + a cos(t), Z = d sin(3 phi) + a sin(t): every
        ! plane is a circle, whose width int |x_tt|^2 = a^2 int (eta_tt^2 +
        ! (1 + eta_t)^4) is least at the uniform angle t (Jensen), with the
        ! origin fixed by R_1s = Z_1c. Sampled at t = s + 0.2 sin(s) + 0.1
        ! sin(2 s - 3 phi) + 0.1 sin(3 phi), the map modes in the sample angle
        ! s are off by about 0.1 a.
        real(dp), parameter :: a = 1, d = 0.3_dp
        type(spring_t), target :: spring
        type(sf_trust_problem_t) :: prob
        real(dp), allocatable :: r(:, :), z(:, :), rc(:), zs(:), dn(:, :), x(:), c(:), rex(:), zex(:)
        real(dp) :: s, phi, t
        integer :: i, j, k, nt, np
        call setup(.true.)
        nt = 32; np = 16
        allocate (r(nt, np), z(nt, np))
        do j = 1, np
            phi = 2*pi*(j - 1)/(3*np)
            do i = 1, nt
                s = 2*pi*(i - 1)/nt
                t = s + 0.2_dp*sin(s) + 0.1_dp*sin(2*s - 3*phi) + 0.1_dp*sin(3*phi)
                r(i, j) = 5 + d*cos(3*phi) + a*cos(t)
                z(i, j) = d*sin(3*phi) + a*sin(t)
            end do
        end do
        call sf_slice_boundary(map, r, z, rc, zs, dn, status)
        allocate (rex(map%nmode), zex(map%nmode))
        rex = 0; zex = 0
        do k = 1, map%nmode
            if (map%m(k) == 0 .and. map%n(k) == 0) rex(k) = 5
            if (map%m(k) == 0 .and. map%n(k) == 1) then
                rex(k) = d; zex(k) = -d
            end if
            if (map%m(k) == 1 .and. map%n(k) == 0) then
                rex(k) = a; zex(k) = a
            end if
        end do
        map%y(map%nbasis, :, 1) = rc; map%y(map%nbasis, :, 2) = zs
        call sf_trust_init(prob, map, spring, x, status, slice=.true.)
        allocate (c(prob%constraint_count()))
        call prob%constraints(x, c, status)
        print '(a,es10.2,a,es10.2,a,es10.2)', '  slice boundary: largest mode error ', &
            maxval(abs([rc - rex, zs - zex])), ', normal remainder ', maxval(abs(dn)), ', |c| ', norm2(c)
        call verdict('slice boundary: largest mode error over a', maxval(abs([rc - rex, zs - zex]))/a, 1e-9_dp)
        call verdict('slice boundary: largest normal remainder over a', maxval(abs(dn))/a, 1e-9_dp)
        call verdict('slice boundary: |c|', norm2(c), 1e-9_dp)
    end subroutine

    subroutine check_relaxed_status()
        ! A failed solve returns an empty report (gradient 0); it must not
        ! count as converged. A solve cut off at its step limit does when its
        ! gradient is within the tolerance of the given scale.
        type(sf_map_report_t) :: report
        if (sf_relaxed_status(SF_BAD_INPUT, report, 1.0e-10_dp, 1.0_dp) /= SF_BAD_INPUT .or. &
            sf_relaxed_status(SF_FOLDED, report, 1.0e-10_dp, 1.0_dp) /= SF_FOLDED) &
            error stop 'relaxed status: a failed solve counts as converged'
        report%gradient = 1.0e-11_dp
        if (sf_relaxed_status(SF_NOT_CONVERGED, report, 1.0e-10_dp, 1.0_dp) /= SF_OK) &
            error stop 'relaxed status: converged on the scale'
        report%gradient = 1.0e-9_dp
        if (sf_relaxed_status(SF_NOT_CONVERGED, report, 1.0e-10_dp, 1.0_dp) /= SF_NOT_CONVERGED) &
            error stop 'relaxed status: not converged'
    end subroutine
    subroutine check_fold()
        ! Circle R = 3 + f cos theta, Z = f sin theta with f = rho + A psi_s:
        ! J = R f f', which folds where f' < 0. Two Gauss points per element;
        ! A just above the fold threshold of a 4000-point rho scan.
        type(toroidal_profile_t) :: profile
        real(dp) :: bnd(4, 0:0, 0:1), lo, hi, amp, w, jmin, bound
        logical :: folded
        integer :: it
        call sf_map_init(fm, 1, 1, 0, 4, 3, 0, 0, 2, status)
        profile%iota = [0.5_dp]
        profile%pressure = [0.0_dp]
        call sf_map_set_profiles(fm, profile, 1.0_dp)
        bnd = 0
        bnd(1, 0, 0) = 3; bnd(1, 0, 1) = 1; bnd(4, 0, 1) = 1
        call sf_map_set_boundary(fm, bnd, 0, status)
        call sf_map_initial(fm, [3.0_dp], [0.0_dp], status)
        call sf_map_fold_check(fm, folded, bound)
        call verdict('fold check on the unfolded circle (0: passes)', merge(1.0_dp, 0.0_dp, &
            folded), 0.0_dp)
        fold_y0 = fm%y
        lo = 0; hi = 4
        do it = 1, 60
            amp = (lo + hi)/2
            if (scan_minimum(amp) > 0) then
                lo = amp
            else
                hi = amp
            end if
        end do
        amp = hi*1.01_dp
        call perturb_circle(amp)
        call sf_map_energy(fm, w, status, min_jacobian=jmin)
        if (.not. (status == SF_OK .and. jmin > 0)) error stop 'fold test: a Gauss point folds'
        if (.not. scan_minimum(amp) < 0) error stop 'fold test: the scan does not fold'
        call sf_map_fold_check(fm, folded, bound)
        call verdict('fold check on a map positive at the Gauss points (1: flags)', &
            merge(0.0_dp, 1.0_dp, folded), 0.0_dp)
    end subroutine

    subroutine perturb_circle(a)
        real(dp), intent(in) :: a
        fm%y = fold_y0
        fm%y(3, 2, 1) = fm%y(3, 2, 1) + a
        fm%y(3, 2, 2) = fm%y(3, 2, 2) + a
    end subroutine

    real(dp) function scan_minimum(a) result(jm)
        real(dp), intent(in) :: a
        real(dp) :: x(3), b(3), jac
        integer :: k
        call perturb_circle(a)
        jm = huge(1.0_dp)
        do k = 1, 4000
            call sf_map_point(fm, k/4000.0_dp, 0.0_dp, 0.0_dp, x, b, jac, status)
            jm = min(jm, jac)
        end do
    end function

    subroutine check_barrier()
        ! B = sum_q w_q (-log J_q) on the points of the fold check, at a tenth
        ! of the generic perturbation of the free-boundary map (the full one
        ! folds between Gauss points): the remainders of its first- and
        ! second-order Taylor models along a direction d fall by 2^2 and 2^3
        ! when h halves.
        type(sf_map_t) :: bm
        real(dp), allocatable :: g(:, :, :), d(:, :, :), hd(:, :, :), y0(:, :, :)
        real(dp) :: b0, bh, r1(4), r2(4), step, bound
        logical :: folded
        integer :: k
        call setup(.true.)
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        y0 = map%y
        call perturb()
        map%y = y0 + 0.1_dp*(map%y - y0)
        call sf_map_fold_check(map, folded, bound)
        if (folded) error stop 'barrier test: the state folds'
        call sf_map_barrier_points(map, bm, status)
        if (status /= SF_OK) error stop 'barrier points'
        allocate (g(map%nbasis, map%nmode, 3))
        call sf_map_energy(bm, b0, status, gradient=g)
        if (status /= SF_OK) error stop 'barrier'
        d = direction(.false.)
        d(:, :, SF_LAMBDA) = 0
        hd = hessian_action(bm, d, .false.)
        do k = 1, 4
            step = 1.0e-3_dp*0.5_dp**(k - 1)
            bm%y = map%y + step*d
            call sf_map_energy(bm, bh, status)
            r1(k) = abs(bh - b0 - step*sum(g*d))
            r2(k) = abs(bh - b0 - step*sum(g*d) - 0.5_dp*step**2*sum(d*hd))
        end do
        print '(a,3f7.3,a,3f7.3)', '  barrier Taylor orders: first', log(r1(1:3)/r1(2:4))/log(2.0_dp), &
            ', second', log(r2(1:3)/r2(2:4))/log(2.0_dp)
        call verdict('barrier: first-order remainder order - 2', &
            abs(log(r1(3)/r1(4))/log(2.0_dp) - 2), 0.05_dp)
        call verdict('barrier: second-order remainder order - 3', &
            abs(log(r2(3)/r2(4))/log(2.0_dp) - 3), 0.1_dp)
    end subroutine

    subroutine check_relabel()
        ! Free-boundary angle remap (sf_gauge_retract): at the reference it
        ! changes nothing; after theta -> theta + 0.3 sin theta through all
        ! slots (sf_map_compose) the spacing quality min/max |x_theta|/|x0_theta|
        ! drops, and the retraction restores it to 1 within the fit, with
        ! the boundary on its old curve within the truncation of map_mpol 3.
        type(sf_map_t) :: rm
        real(dp), allocatable :: eta(:), y0(:, :, :)
        real(dp) :: bunched, restored
        integer :: k
        call setup(.true.)
        rm = map
        call sf_map_set_gauge(rm)
        y0 = rm%y
        call sf_gauge_retract(rm)
        call verdict('remap at the reference: |dy|', maxval(abs(rm%y - y0)), 1e-13_dp)
        allocate (eta(rm%nmode))
        eta = 0
        do k = 1, rm%nmode
            if (rm%m(k) == 1 .and. rm%n(k) == 0) eta(k) = 0.3_dp
        end do
        call sf_map_compose(rm, eta)
        bunched = sf_gauge_quality(rm)
        call sf_gauge_retract(rm)
        restored = sf_gauge_quality(rm)
        print '(a,2f8.4)', '  remap: spacing quality bunched, restored: ', bunched, restored
        call verdict('remap: quality of the bunched map below 0.8', bunched - 0.8_dp, 0.0_dp)
        call verdict('remap: 1 - restored quality', 1 - restored, 2e-2_dp)
        call verdict('remap: boundary distance from its old curve', curve_distance(rm, y0), 5e-3_dp)
    end subroutine

    real(dp) function curve_distance(mp, y0) result(dmax)
        ! largest distance of the boundary of mp, on a 32 x 4 grid, from the
        ! boundary y0 of the same modes in the same plane
        type(sf_map_t), intent(in) :: mp
        real(dp), intent(in) :: y0(:, :, :)
        real(dp) :: t, phi, x(2), d
        integer :: i, j, it
        dmax = 0
        do j = 1, 4
            phi = 2*pi*(j - 1)/(4*mp%nfp)
            do i = 1, 32
                t = 2*pi*(i - 1)/32
                x = surf(mp, mp%y(mp%nbasis, :, 1), mp%y(mp%nbasis, :, 2), t, phi)
                d = huge(1.0_dp)
                do it = 0, 3999
                    d = min(d, norm2(x - surf(mp, y0(mp%nbasis, :, 1), y0(mp%nbasis, :, 2), &
                        2*pi*it/4000, phi)))
                end do
                dmax = max(dmax, d)
            end do
        end do
    end function

    function surf(mp, rc, zs, t, ph) result(xx)
        ! (R, Z) of the surface (rc, zs) of the map's modes at (theta, phi)
        type(sf_map_t), intent(in) :: mp
        real(dp), intent(in) :: rc(:), zs(:), t, ph
        real(dp) :: xx(2)
        xx = [sum(rc*cos(mp%m*t - mp%n*mp%nfp*ph)), sum(zs*sin(mp%m*t - mp%n*mp%nfp*ph))]
    end function

    subroutine check_bordered()
        ! From the solved map, balanced by the spring force at p = 0, the
        ! bordered free-boundary Newton must reach c = 1 - p = 0 and a zero
        ! force (spring_t): the Levenberg shift has to damp the parameter
        ! step with the map step, since dp = c alone is rejected.
        type(spring_t) :: spring
        type(sf_map_report_t) :: report
        real(dp), allocatable :: g(:, :, :), ab(:, :), border(:, :), corner(:, :)
        real(dp) :: w
        integer :: k, n, kd
        call setup(.true.)
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        allocate (g(map%nbasis, map%nmode, 3))
        call sf_map_energy(map, w, status, gradient=g)
        spring%g0 = g(map%nbasis, :, 1:2); spring%y0 = map%y(map%nbasis, :, 1:2)
        ! ten times the largest plasma stiffness of the boundary coefficients
        n = map%nbasis*map%nband*map%nmode; kd = (map%degree + 1)*map%nband*map%nmode - 1
        allocate (ab(kd + 1, n), border(n, map%nmode), corner(map%nmode, map%nmode))
        call sf_map_hessian(map, ab, .false., border, corner)
        spring%kappa = 10*maxval(abs(ab(1, n - map%nband*map%nmode + 1:)))
        do k = 1, map%nmode
            if (map%m(k) == 1 .and. map%n(k) == 0) spring%k1 = k
        end do
        spring%a = 1e-4_dp*spring%kappa; spring%b = 3*spring%a
        spring%bordered = .true.
        call sf_map_solve(map, 1e-8_dp, 60, report, status, boundary=spring, &
            gradient_scale=spring%a)
        print '(a,i0,a,i0,a,es10.2)', '  bordered: status ', status, ', Newton ', &
            report%iterations, ', 1 - p ', 1 - spring%p
        call verdict('bordered Newton status (0: converged)', real(status, dp), 0.0_dp)
        call verdict('bordered: |1 - p|', abs(1 - spring%p), 1e-8_dp)
    end subroutine

    subroutine check_trust()
        ! The spring of check_bordered at a fixed parameter p = 1, whose energy
        ! is exact: the trust-region solve of W + e (sf_trust_solve) ends where
        ! the gradient vanishes on the interior and, projected on the frozen
        ! gauge of the start boundary, on the boundary, computed here from
        ! sf_map_energy and spring_energy; and it converges quadratically.
        type(spring_t) :: spring, spring0
        type(sf_map_report_t) :: report
        type(sf_map_t) :: start, trial
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res, again
        real(dp), allocatable :: g(:, :, :), ab(:, :), border(:, :), corner(:, :)
        real(dp), allocatable :: gb(:), gb0(:)
        real(dp) :: w, ginterior, gboundary
        integer :: k, n, kd, l, changed
        call setup(.true.)
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        allocate (g(map%nbasis, map%nmode, 3))
        call sf_map_energy(map, w, status, gradient=g)
        spring%g0 = g(map%nbasis, :, 1:2); spring%y0 = map%y(map%nbasis, :, 1:2)
        n = map%nbasis*map%nband*map%nmode; kd = (map%degree + 1)*map%nband*map%nmode - 1
        allocate (ab(kd + 1, n), border(n, map%nmode), corner(map%nmode, map%nmode))
        call sf_map_hessian(map, ab, .false., border, corner)
        spring%kappa = 10*maxval(abs(ab(1, n - map%nband*map%nmode + 1:)))
        do k = 1, map%nmode
            if (map%m(k) == 1 .and. map%n(k) == 0) spring%k1 = k
        end do
        spring%a = 1e-2_dp*spring%kappa; spring%b = 0; spring%p = 1
        start = map; spring0 = spring
        gb0 = projected_gradient(map, spring, start)
        opt%relative_tolerance = 1e-12_dp
        call sf_trust_solve(map, spring, opt, res, status)
        gb = projected_gradient(map, spring, start)
        call sf_map_energy(map, w, status, gradient=g)
        ginterior = maxval(abs(g(:map%nbasis - 1, :, 1:2)))
        gboundary = maxval(abs(gb))
        print '(a,i0,a,i0,a,i0,a,2es10.2)', '  trust region: status ', res%status, ', iterations ', &
            res%iterations, ', rejected ', res%rejected, ', |g| interior, P^T g boundary ', &
            ginterior, gboundary
        call verdict('trust: status (0: converged)', real(res%status, dp), 0.0_dp)
        ! six stages of the fold barrier path and the last at mu = 0, from one
        ! to two Newton steps each
        call verdict('trust: iterations above 12', real(res%iterations - 12, dp), 0.0_dp)
        call verdict('trust: |g| interior and P^T g boundary over P^T g at the start', &
            max(ginterior, gboundary)/maxval(abs(gb0)), 1e-9_dp)
        ! Round-off picks the basis of the gauge complement on this symmetric
        ! boundary. The path must not depend on it: starts changed by 1e-13
        changed = 0
        do l = 1, 8
            trial = start; spring = spring0
            do k = 1, map%nmode
                where (.not. trial%fixed(:, k, :)) trial%y(:, k, :) = trial%y(:, k, :) &
                    *(1 + 1e-13_dp*sin(real(7*k + 3*l, dp)))
            end do
            call sf_trust_solve(trial, spring, opt, again, status)
            if (again%iterations /= res%iterations) changed = changed + 1
        end do
        call verdict('trust: starts at round-off distance with other iterations', &
            real(changed, dp), 0.0_dp)
    end subroutine

    subroutine check_slice(asymmetric)
        ! The spring of check_trust with the boundary free on the slice c(y) =
        ! dM/d eta = 0: at the end c = 0 and the least-squares residual of
        ! g + A^T mu vanishes, both computed here from the problem's
        ! constraints, its Jacobian and the energies. asymmetric: a boundary
        ! without stellarator symmetry.
        logical, intent(in) :: asymmetric
        type(spring_t) :: spring
        type(sf_map_report_t) :: report
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        type(sf_trust_problem_t) :: prob
        real(dp), allocatable :: g(:, :, :), ab(:, :), border(:, :), corner(:, :), x(:)
        real(dp), allocatable :: c(:), a(:, :), gv(:), mu(:), r0(:)
        real(dp) :: w, gres, gres0
        real(dp) :: bnd(4, -1:1, 0:1), raxis(0:2), zaxis(0:2), raxis_sin(0:2), zaxis_cos(0:2)
        integer :: k, n, kd, m
        call setup(.true., asymmetric=asymmetric)
        if (asymmetric) then
            bnd = shifted_boundary(0.7_dp, 0.3_dp)
            bnd(2, 1, 1) = bnd(2, 1, 1) + 0.1_dp; bnd(3, 0, 1) = bnd(3, 0, 1) + 0.2_dp
            call sf_map_set_boundary(map, bnd, 1, status)
            call sf_map_centroid_axis(map, raxis, zaxis, raxis_sin, zaxis_cos)
            call sf_map_initial(map, raxis, zaxis, status, raxis_sin=raxis_sin, zaxis_cos=zaxis_cos)
        end if
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        call sf_map_free_boundary(map)
        allocate (g(map%nbasis, map%nmode, 3))
        call sf_map_energy(map, w, status, gradient=g)
        spring%g0 = g(map%nbasis, :, 1:2); spring%y0 = map%y(map%nbasis, :, 1:2)
        n = map%nbasis*map%nband*map%nmode; kd = (map%degree + 1)*map%nband*map%nmode - 1
        allocate (ab(kd + 1, n), border(n, map%nmode), corner(map%nmode, map%nmode))
        call sf_map_hessian(map, ab, .false., border, corner)
        spring%kappa = 10*maxval(abs(ab(1, n - map%nband*map%nmode + 1:)))
        do k = 1, map%nmode
            if (map%m(k) == 1 .and. map%n(k) == 0 .and. map%odd(k) == 0) spring%k1 = k
        end do
        spring%a = 1e-2_dp*spring%kappa; spring%b = 0; spring%p = 1
        call sf_trust_init(prob, map, spring, x, status, slice=.true.)
        gres0 = residual(prob, x)
        opt%relative_tolerance = 1e-12_dp
        call sf_trust_solve(map, spring, opt, res, status, slice=.true.)
        call sf_trust_init(prob, map, spring, x, status, slice=.true.)
        gres = residual(prob, x)
        m = prob%constraint_count()
        allocate (c(m))
        call prob%constraints(x, c, status)
        print '(a,l2,a,i0,a,i0,a,es10.2,a,es10.2)', '  slice: asymmetric', asymmetric, ', status ', res%status, ', iterations ', &
            res%iterations, ', |c| ', norm2(c), ', |g + A^T mu|/start ', gres/gres0
        call verdict('slice: status (0: converged)', real(res%status, dp), 0.0_dp)
        call verdict('slice: |c|', norm2(c), 1e-10_dp)
        call verdict('slice: |g + A^T mu| over its start value', gres/gres0, 1e-9_dp)
    end subroutine

    subroutine check_tangent()
        ! The spring of check_slice at the pressure (1 + t) p0: the exact
        ! tangent dy of sf_trust_tangent at t = 0 predicts the minimiser y(t)
        ! to second order, |y(t) - y(0) - t dy| = O(t^2), while |y(t) - y(0)|
        ! = O(t). With the spring stiffness negative the Hessian has negative
        ! directions on the slice and the tangent reports no minimum.
        type(spring_t) :: spring
        type(sf_map_report_t) :: report
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        type(sf_map_t) :: base, moved
        real(dp), allocatable :: g(:, :, :), ab(:, :), border(:, :), corner(:, :), dy(:, :, :), p0(:)
        real(dp) :: w, t(3), r1(3), r2(3), e1(2), e2(2)
        integer :: k, n, kd, q
        logical :: positive
        call setup(.true.)
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        allocate (g(map%nbasis, map%nmode, 3))
        call sf_map_energy(map, w, status, gradient=g)
        spring%g0 = g(map%nbasis, :, 1:2); spring%y0 = map%y(map%nbasis, :, 1:2)
        n = map%nbasis*map%nband*map%nmode; kd = (map%degree + 1)*map%nband*map%nmode - 1
        allocate (ab(kd + 1, n), border(n, map%nmode), corner(map%nmode, map%nmode))
        call sf_map_hessian(map, ab, .false., border, corner)
        spring%kappa = 10*maxval(abs(ab(1, n - map%nband*map%nmode + 1:)))
        do k = 1, map%nmode
            if (map%m(k) == 1 .and. map%n(k) == 0) spring%k1 = k
        end do
        spring%a = 1e-2_dp*spring%kappa; spring%b = 0; spring%p = 1
        opt%relative_tolerance = 1e-13_dp
        call sf_trust_solve(map, spring, opt, res, status, slice=.true.)
        base = map; p0 = map%pres
        call sf_trust_tangent(base, p0, dy, positive, status, spring, slice=.true.)
        call verdict('tangent: status (0: computed)', real(status, dp), 0.0_dp)
        call verdict('tangent: positive definite on the slice (0: yes)', merge(0.0_dp, 1.0_dp, &
            positive), 0.0_dp)
        t = [0.04_dp, 0.02_dp, 0.01_dp]
        do q = 1, 3
            moved = base
            moved%pres = (1 + t(q))*p0
            call sf_trust_solve(moved, spring, opt, res, status, slice=.true.)
            r1(q) = maxval(abs(moved%y(:, :, 1:2) - base%y(:, :, 1:2)))
            r2(q) = maxval(abs(moved%y(:, :, 1:2) - base%y(:, :, 1:2) - t(q)*dy(:, :, 1:2)))
        end do
        e1 = log(r1(:2)/r1(2:))/log(2.0_dp); e2 = log(r2(:2)/r2(2:))/log(2.0_dp)
        print '(a,2f6.2,a,2f6.2,a,3es10.2)', '  tangent: exponents of |y(t) - y(0)|', e1, &
            ', of |y(t) - y(0) - t dy|', e2, ', remainders', r2
        call verdict('tangent: |y(t) - y(0)| of first order', maxval(abs(e1 - 1)), 0.1_dp)
        call verdict('tangent: |y(t) - y(0) - t dy| of second order', maxval(abs(e2 - 2)), 0.1_dp)
        spring%kappa = -spring%kappa
        call sf_trust_tangent(base, p0, dy, positive, status, spring, slice=.true.)
        call verdict('tangent: negative spring, positive definite on the slice (1: no)', &
            merge(0.0_dp, 1.0_dp, .not. positive), 0.0_dp)
    end subroutine

    subroutine check_current()
        ! Prescribed current I(s) = 5e4 s (2 - s) A, harmonic lambda, 64 angles
        ! in theta:
        ! a. after the joint (lambda, chip) elimination at the start map the
        !    enclosed current of sf_map_enclosed_current (Ampere's integral by
        !    point evaluation on 8 x 64 angles), averaged over the planes of the
        !    map grid, is the target at every radial point. At the perturbed
        !    map the trapezoidal sum in theta converges slowly (misfit 6e-3,
        !    9e-5, 2e-6, 7e-9 at 64, 128, 192, 256 angles);
        ! b. at the perturbed map the Taylor remainders of W_I in (R, Z,
        !    lambda, chip) and of the reduced W_I(x) = min over (lambda, chip)
        !    fall as h^3 with the gradient and the Hessian (band, border and
        !    corner). The third-order term of R, Z near the axis hides an error
        !    of the lambda and chip blocks there, so they are also tested
        !    alone: along (lambda, chip) W_I is quadratic and the remainder is
        !    roundoff (corner), and the mixed second difference along x and
        !    chip, W(x + c) - W(x) - W(c) + W(0) = h^2 x^T B c + O(h^3),
        !    Richardson-extrapolated, gives the chip border: relative error
        !    8e-4, 2e-4, 7e-5 at h = 2e-4, 1e-4, 5e-5 (truncation), then 5e-5
        !    and 6e-5 (roundoff), where a border wrong by 1 % gives 1e-2;
        ! c. with the current of a prescribed-iota minimiser as target, the
        !    fixed-boundary trust-region solve of W_I and Newton on it return
        !    that minimiser and its iota.
        real(dp), allocatable :: g(:, :, :), gc(:), d(:, :, :), dc(:), y0(:, :, :), chip0(:)
        real(dp), allocatable :: dl(:, :, :)
        real(dp) :: w, e, r2(3), r1(3), hs(3), slope, q
        type(sf_map_t) :: start
        type(sf_map_report_t) :: report
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        integer :: r, k
        call setup(.true., 64)
        allocate (map%current_target(map%nrad))
        map%current_target = 5e4_dp*map%rho**2*(2 - map%rho**2)
        call sf_map_eliminate_lambda(map, status)
        call verdict('current: joint elimination status', real(status, dp), 0.0_dp)
        allocate (g(map%nbasis, map%nmode, 3), gc(map%nrad))
        call sf_map_energy(map, w, status, gradient=g, gchip=gc)
        call verdict('current: |dW_I/dchip| / |wrad 2 pi mu0 I|', &
            maxval(abs(gc))/maxval(abs(map%wrad*2*pi*mu0_si*map%current_target)), 1e-12_dp)
        call verdict('current: |dW_I/dlambda| / |dW_I/dx|', &
            maxval(abs(g(:, :, SF_LAMBDA)))/maxval(abs(g(:, :, 1:2))), 1e-12_dp)
        call sf_map_enclosed_current(map, map%rho(map%nrad), e, slope, status)
        print '(a,es10.2)', '  current: I(rho_r) - I_r in the plane phi = 0 alone, last point, '// &
            'relative ', (e - map%current_target(map%nrad))/map%current_target(map%nrad)
        call verdict('current: max_r |I(rho_r) - I_r| / max |I|, mean over the planes', &
            current_misfit(map), 1e-13_dp)
        ! b. full variables: direction in R, Z, lambda and chip
        call perturb()
        call sf_map_eliminate_lambda(map, status)
        call sf_map_energy(map, w, status, gradient=g, gchip=gc)
        d = direction(.false.)
        dc = [(0.1_dp*cos(0.9_dp*r), r=1, map%nrad)]
        allocate (dl, mold=d)
        hs = 2e-4_dp*[1.0_dp, 0.5_dp, 0.25_dp]
        do k = 1, 3
            probe = map
            probe%y = map%y + hs(k)*d; probe%chip = map%chip + hs(k)*dc
            call sf_map_energy(probe, e, status)
            r1(k) = e - w - hs(k)*(sum(g*d) + sum(gc*dc))
            r2(k) = r1(k) - 0.5_dp*hs(k)**2*quadratic(d, dc, .false.)
        end do
        print '(a,3es10.2,a,2f6.2)', '  current: W_I(R, Z, lambda, chip) remainders with H ', r2, &
            ', orders ', log(r2(1:2)/r2(2:3))/log(2.0_dp)
        print '(a,2f6.2)', '  current: orders without H ', log(r1(1:2)/r1(2:3))/log(2.0_dp)
        call verdict('current: |order of the Taylor remainder of W_I - 3|', &
            maxval(abs(log(r2(1:2)/r2(2:3))/log(2.0_dp) - 3)), 0.1_dp)
        ! the corner: lambda and chip alone
        dl = 0; dl(1, :, SF_LAMBDA) = d(1, :, SF_LAMBDA)
        q = quadratic(dl, dc, .false.)
        e = shifted(hs(1)*dl, hs(1)*dc) - w - hs(1)*(sum(g*dl) + sum(gc*dc))
        call verdict('current: (lambda, chip) remainder with H / its quadratic term', &
            abs(e - 0.5_dp*hs(1)**2*q)/abs(0.5_dp*hs(1)**2*q), 1e-8_dp)
        ! the chip border: x^T B c
        d(:, :, SF_LAMBDA) = 0
        do k = 1, 2
            r1(k) = shifted(0.25_dp*hs(k)*d, 0.25_dp*hs(k)*dc) - shifted(0.25_dp*hs(k)*d, 0*dc) &
                - shifted(0*d, 0.25_dp*hs(k)*dc) + w
        end do
        q = 0.5_dp*(quadratic(d, dc, .false.) - quadratic(d, 0*dc, .false.) &
            - quadratic(0*d, dc, .false.))
        call verdict('current: Richardson x^T B c of the mixed difference / x^T B c - 1', &
            abs((8*r1(2) - r1(1))/(0.25_dp*hs(1))**2/q - 1), 2e-4_dp)
        ! reduced: R, Z only, lambda and chip eliminated at every point
        do k = 1, 3
            probe = map
            probe%y = map%y + hs(k)*d
            call sf_map_eliminate_lambda(probe, status)
            call sf_map_energy(probe, e, status)
            r1(k) = e - w - hs(k)*sum(g*d)
            r2(k) = r1(k) - 0.5_dp*hs(k)**2*quadratic(d, dc, .true.)
        end do
        print '(a,3es10.2,a,2f6.2)', '  current: reduced W_I(R, Z) remainders with H ', r2, &
            ', orders ', log(r2(1:2)/r2(2:3))/log(2.0_dp)
        print '(a,2f6.2)', '  current: orders without H ', log(r1(1:2)/r1(2:3))/log(2.0_dp)
        call verdict('current: |order of the Taylor remainder of reduced W_I - 3|', &
            maxval(abs(log(r2(1:2)/r2(2:3))/log(2.0_dp) - 3)), 0.1_dp)
        ! c. the current of the prescribed-iota minimiser, from dW/dchip
        call setup(.true., 64)
        start = map
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        y0 = map%y; chip0 = map%chip
        call sf_map_energy(map, w, status, gchip=gc)
        map = start
        map%current_target = gc/(map%wrad*2*pi*mu0_si/map%mu0)
        map%chip = 0.5_dp*map%chip
        start = map
        opt%relative_tolerance = 1e-12_dp
        call sf_trust_solve(map, options=opt, result=res, status=status)
        print '(a,i0,a,i0,a,i0,a,2es10.2)', '  current: trust region status ', res%status, &
            ', iterations ', res%iterations, ', rejected ', res%rejected, &
            ', |iota - iota_0|, |y - y_0| ', maxval(abs(map%chip - chip0)/map%phip), &
            maxval(abs(map%y(:, :, 1:2) - y0(:, :, 1:2)))
        call verdict('current: trust status (0: converged)', real(res%status, dp), 0.0_dp)
        call verdict('current: trust |iota - iota of the prescribed-iota minimiser|', &
            maxval(abs(map%chip - chip0)/map%phip), 1e-9_dp)
        call verdict('current: trust |y_RZ - y_RZ of the prescribed-iota minimiser|', &
            maxval(abs(map%y(:, :, 1:2) - y0(:, :, 1:2))), 1e-9_dp)
        call verdict('current: trust, max_r |I(rho_r) - I_r| / max |I|', current_misfit(map), &
            1e-9_dp)
        map = start
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        print '(a,i0,a,i0,a,es10.2)', '  current: Newton status ', status, ', steps ', &
            report%iterations, ', |iota - iota_0| ', maxval(abs(map%chip - chip0)/map%phip)
        call verdict('current: Newton status (0: converged)', real(status, dp), 0.0_dp)
        call verdict('current: Newton |iota - iota of the prescribed-iota minimiser|', &
            maxval(abs(map%chip - chip0)/map%phip), 1e-9_dp)
    end subroutine

    real(dp) function shifted(dy, dchip) result(e)
        ! W_I at the map's y + dy, chip + dchip
        real(dp), intent(in) :: dy(:, :, :), dchip(:)
        probe = map
        probe%y = map%y + dy; probe%chip = map%chip + dchip
        call sf_map_energy(probe, e, status)
    end function

    real(dp) function current_misfit(mp) result(e)
        ! max_r |I(rho_r) - I_r| / max |I|, I(rho_r) the mean of
        ! sf_map_enclosed_current over the planes of the map grid
        type(sf_map_t), intent(in) :: mp
        real(dp) :: c, slope, mean
        integer :: r, j, st
        e = 0
        do r = 1, mp%nrad
            mean = 0
            do j = 1, mp%nphi
                call sf_map_enclosed_current(mp, mp%rho(r), c, slope, st, phi=mp%phi(j))
                mean = mean + c/mp%nphi
            end do
            e = max(e, abs(mean - mp%current_target(r)))
        end do
        e = e/maxval(abs(mp%current_target))
    end function

    real(dp) function quadratic(d, dc, reduced) result(q)
        ! d^T H d of the band ab, border B and corner C in (R, Z; lambda, chip),
        ! or with reduced the Schur form x^T (A - B C^-1 B^T) x of R, Z alone
        real(dp), intent(in) :: d(:, :, :), dc(:)
        logical, intent(in) :: reduced
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), x(:), ax(:), l(:), t(:)
        integer :: n, kd, nb, slot, k, f, row, col, info
        n = map%nbasis*map%nband*map%nmode; kd = (map%degree + 1)*map%nband*map%nmode - 1
        nb = sf_map_border_width(map)
        allocate (ab(kd + 1, n), border(n, nb), corner(nb, nb), x(n), ax(n))
        call sf_map_hessian(map, ab, .false., border, corner)
        do slot = 1, map%nbasis
            do f = 1, map%nband
                do k = 1, map%nmode
                    x(sf_map_dof(map, slot, k, f)) = d(slot, k, f)
                end do
            end do
        end do
        ax = 0
        do col = 1, n
            do row = col, min(n, col + kd)
                ax(row) = ax(row) + ab(1 + row - col, col)*x(col)
                if (row /= col) ax(col) = ax(col) + ab(1 + row - col, col)*x(row)
            end do
        end do
        t = matmul(transpose(border), x)
        if (reduced) then
            l = t
            call dposv('L', nb, 1, corner, nb, l, nb, info)
            q = dot_product(x, ax) - dot_product(t, l)
        else
            l = [d(1, :, SF_LAMBDA), dc]
            q = dot_product(x, ax) + 2*dot_product(t, l) + dot_product(l, matmul(corner, l))
        end if
    end function

    real(dp) function residual(prob, x) result(gres)
        ! min over mu of |g + A^T mu|, g the gradient of W + e at x
        type(sf_trust_problem_t), intent(inout) :: prob
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: gv(:), a(:, :), mu(:), s(:, :)
        real(dp) :: f
        integer :: st, m, info
        integer, allocatable :: piv(:)
        allocate (gv(size(x)))
        call prob%evaluate(x, f, st, gv)
        m = prob%constraint_count()
        allocate (a(m, size(x)), mu(m), s(m, m), piv(m))
        call prob%constraint_jacobian(x, a, st)
        s = matmul(a, transpose(a)); mu = -matmul(a, gv)
        call dgesv(m, 1, s, m, piv, mu, m, info)
        gres = norm2(gv + matmul(transpose(a), mu))
    end function

    function projected_gradient(mp, sp, start) result(out)
        ! gradient of W + e at mp on the boundary, projected on the gauge
        ! variables P^T of the start boundary
        type(sf_map_t), intent(in) :: mp, start
        type(spring_t), intent(inout) :: sp
        real(dp), allocatable :: out(:), g(:, :, :), ge(:), tg(:, :), gb(:)
        integer, allocatable :: gidx(:)
        real(dp) :: w, e
        integer :: i, q, k, f, slot, keep, st
        allocate (g(mp%nbasis, mp%nmode, 3), ge(2*mp%nmode))
        call sf_map_energy(mp, w, st, gradient=g)
        call sp%energy(mp, e, st, gradient=ge)
        call sf_gauge_basis(start, tg, gidx, keep)
        allocate (gb(size(gidx)))
        do i = 1, size(gidx)
            q = gidx(i) - 1
            k = mod(q, mp%nmode) + 1
            f = mod(q/mp%nmode, mp%nband) + 1
            slot = q/(mp%nmode*mp%nband) + 1
            gb(i) = g(slot, k, f) + ge(merge(k, mp%nmode + k, f == 1))
        end do
        out = matmul(transpose(tg(:, 1:keep)), gb)
    end function

    subroutine verdict(label, value, tolerance)
        character(*), intent(in) :: label
        real(dp), intent(in) :: value, tolerance
        print '(a,es10.2,a,es8.1,a)', '  '//label//': ', value, ' (tolerance ', tolerance, ')'
        if (.not. value <= tolerance) failures = failures + 1
    end subroutine

    subroutine setup(harmonic, ntheta, asymmetric)
        logical, intent(in) :: harmonic
        integer, intent(in), optional :: ntheta
        logical, intent(in), optional :: asymmetric
        type(toroidal_profile_t) :: profile
        real(dp) :: bnd(4, -1:1, 0:1)
        integer :: nth
        nth = 0
        if (present(ntheta)) nth = ntheta
        call sf_map_init(map, 3, 3, 2, 4, 3, nth, 0, 0, status, harmonic=harmonic, &
            asymmetric=asymmetric)
        if (status /= SF_OK) error stop 'init'
        profile%iota = [0.4_dp, 0.05_dp]
        profile%pressure = [1e-3_dp, -2e-3_dp, 1e-3_dp]
        call sf_map_set_profiles(map, profile, 1.0_dp)
        bnd = 0
        bnd(1, 0, 0) = 5; bnd(1, 0, 1) = 1; bnd(4, 0, 1) = 1
        bnd(1, -1, 1) = 0.3_dp; bnd(4, -1, 1) = -0.3_dp
        call sf_map_set_boundary(map, bnd, 1, status)
        call sf_map_initial(map, [5.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], status)
    end subroutine

    subroutine perturb()
        integer :: slot, k, f
        do f = 1, 3
            do k = 1, map%nmode
                do slot = 1, map%nbasis
                    if (.not. map%fixed(slot, k, f)) map%y(slot, k, f) = map%y(slot, k, f) &
                        + merge(0.3_dp, 1.0_dp, map%asymmetric) &
                        *merge(0.001_dp, 0.01_dp, slot == map%nbasis)*sin(1.0_dp*slot + 2.0_dp*k &
                        + 3.0_dp*f)
                end do
            end do
        end do
    end subroutine

    function direction(lambda_only) result(d)
        logical, intent(in) :: lambda_only
        real(dp) :: d(map%nbasis, map%nmode, 3)
        integer :: slot, k, f
        d = 0
        do f = merge(3, 1, lambda_only), 3
            do k = 1, map%nmode
                do slot = 1, map%nbasis
                    if (.not. map%fixed(slot, k, f)) d(slot, k, f) = cos(0.7_dp*slot + 1.3_dp*k + f)
                end do
            end do
        end do
    end function

    subroutine check_axis()
        ! (R(rho, t) + R(rho, t + pi))/2 - R(0) holds the even m only: O(rho^2).
        real(dp) :: x(3), y(3), b(3), jac, r0, e
        integer :: it
        e = 0
        call sf_map_point(map, 0.0_dp, 0.0_dp, 0.3_dp, x, b, jac, status)
        r0 = x(1)
        do it = 0, 7
            call sf_map_point(map, 1e-3_dp, 2*pi*it/8, 0.3_dp, x, b, jac, status)
            call sf_map_point(map, 1e-3_dp, 2*pi*it/8 + pi, 0.3_dp, y, b, jac, status)
            e = max(e, abs((x(1) + y(1))/2 - r0)/1e-6_dp)
        end do
        call verdict('even part of R at rho = 1e-3, / rho^2', e, 10.0_dp)
    end subroutine

    subroutine check_gradient()
        ! Richardson-extrapolated central differences at h and 2h: O(h^4)
        ! truncation, roundoff ~ 1e-16 W/(h |g.d|) ~ 1e-10.
        real(dp) :: g(map%nbasis, map%nmode, 3), d(map%nbasis, map%nmode, 3), w, e(2, 2)
        integer :: s
        call sf_map_energy(map, w, status, gradient=g)
        if (status /= SF_OK) error stop 'energy'
        d = direction(.false.)
        do s = 1, 2
            probe = map; probe%y = map%y + s*h*d
            call sf_map_energy(probe, e(1, s), status)
            probe%y = map%y - s*h*d
            call sf_map_energy(probe, e(2, s), status)
        end do
        w = (4*(e(1, 1) - e(2, 1))/(2*h) - (e(1, 2) - e(2, 2))/(4*h))/3
        call verdict('gradient . d against central differences of W', &
            abs(w - sum(g*d))/abs(sum(g*d)), 1e-9_dp)
    end subroutine

    subroutine check_hessian(lambda_only)
        logical, intent(in) :: lambda_only
        real(dp) :: d(map%nbasis, map%nmode, 3), hd(map%nbasis, map%nmode, 3)
        real(dp) :: fd(map%nbasis, map%nmode, 3)
        d = direction(lambda_only)
        hd = hessian_action(map, d, lambda_only)
        fd = (4*gradient_difference(d, h) - gradient_difference(d, 2*h))/3
        where (map%fixed) fd = 0
        if (lambda_only) fd(:, :, 1:2) = 0
        if (lambda_only) then
            call verdict('lambda Hessian . d against differences of dW', &
                maxval(abs(hd - fd))/maxval(abs(fd)), 1e-8_dp)
        else
            call verdict('Hessian . d against differences of dW', &
                maxval(abs(hd - fd))/maxval(abs(fd)), 1e-8_dp)
        end if
    end subroutine

    function hessian_action(mp, d, lambda_only) result(hy)
        ! H d from the band (lower storage), border and corner of mp.
        type(sf_map_t), intent(in) :: mp
        real(dp), intent(in) :: d(:, :, :)
        logical, intent(in) :: lambda_only
        real(dp) :: hy(mp%nbasis, mp%nmode, 3)
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), x(:), y(:)
        integer :: nb, nv, n, kd, row, col, slot, k, f
        nb = merge(1, mp%nband, lambda_only .and. .not. mp%harmonic)
        nv = nb*mp%nmode
        n = mp%nbasis*nv
        kd = (mp%degree + 1)*nv - 1
        allocate (ab(kd + 1, n), x(n), y(n), border(n, mp%nmode), corner(mp%nmode, mp%nmode))
        hy = 0
        if (mp%harmonic) then
            call sf_map_hessian(mp, ab, lambda_only, border, corner)
            if (lambda_only) then
                hy(1, :, SF_LAMBDA) = matmul(corner, d(1, :, SF_LAMBDA))
                where (mp%fixed(1, :, SF_LAMBDA)) hy(1, :, SF_LAMBDA) = 0
                return
            end if
        else
            call sf_map_hessian(mp, ab, lambda_only)
        end if
        do slot = 1, mp%nbasis
            do f = merge(3, 1, nb == 1), merge(3, nb, nb == 1)
                do k = 1, mp%nmode
                    x(slot_index(mp, nb, slot, k, f)) = d(slot, k, f)
                end do
            end do
        end do
        y = 0
        do col = 1, n
            do row = col, min(n, col + kd)
                y(row) = y(row) + ab(1 + row - col, col)*x(col)
                if (row /= col) y(col) = y(col) + ab(1 + row - col, col)*x(row)
            end do
        end do
        if (mp%harmonic) y = y + matmul(border, d(1, :, SF_LAMBDA))
        do slot = 1, mp%nbasis
            do f = merge(3, 1, nb == 1), merge(3, nb, nb == 1)
                do k = 1, mp%nmode
                    if (.not. mp%fixed(slot, k, f)) hy(slot, k, f) = y(slot_index(mp, nb, slot, k, f))
                end do
            end do
        end do
        if (mp%harmonic) then
            hy(1, :, SF_LAMBDA) = matmul(transpose(border), x) + matmul(corner, d(1, :, SF_LAMBDA))
            where (mp%fixed(1, :, SF_LAMBDA)) hy(1, :, SF_LAMBDA) = 0
        end if
    end function

    integer function slot_index(mp, nb, slot, k, f)
        type(sf_map_t), intent(in) :: mp
        integer, intent(in) :: nb, slot, k, f
        if (nb == 1) then
            slot_index = (slot - 1)*mp%nmode + k
        else
            slot_index = sf_map_dof(mp, slot, k, f)
        end if
    end function

    function gradient_difference(dl, step) result(dg)
        real(dp), intent(in) :: dl(:, :, :), step
        real(dp) :: dg(size(dl, 1), size(dl, 2), size(dl, 3))
        real(dp) :: g1(size(dl, 1), size(dl, 2), size(dl, 3)), g2(size(dl, 1), size(dl, 2), size(dl, 3))
        real(dp) :: w
        probe = map; probe%y = map%y + step*dl
        call sf_map_energy(probe, w, status, gradient=g1)
        probe%y = map%y - step*dl
        call sf_map_energy(probe, w, status, gradient=g2)
        dg = (g1 - g2)/(2*step)
    end function

    subroutine check_elimination()
        real(dp) :: g(map%nbasis, map%nmode, 3), w
        call sf_map_eliminate_lambda(map, status)
        call sf_map_energy(map, w, status, gradient=g)
        call verdict('lambda gradient after elimination / R, Z gradient', &
            maxval(abs(g(:, :, SF_LAMBDA)))/maxval(abs(g(:, :, 1:2))), 1e-12_dp)
    end subroutine

    subroutine check_newton(w)
        real(dp), intent(out) :: w
        type(sf_map_report_t) :: report
        call sf_map_solve(map, 1e-10_dp, 100, report, status)
        w = report%energy
        print '(a,i0,a,es24.15,a,es10.2)', '  Newton steps ', report%iterations, ', W ', w, &
            ', |g|/|g0| ', report%gradient/report%initial_gradient
        call verdict('Newton status (0: converged)', real(status, dp), 0.0_dp)
    end subroutine

    function shifted_boundary(a, b) result(bnd)
        ! the boundary of setup at theta + a, phi + b
        real(dp), intent(in) :: a, b
        real(dp) :: bnd(4, -1:1, 0:1), d
        integer :: m, n
        bnd = 0
        bnd(1, 0, 0) = 5; bnd(1, 0, 1) = 1; bnd(4, 0, 1) = 1
        bnd(1, -1, 1) = 0.3_dp; bnd(4, -1, 1) = -0.3_dp
        do m = 0, 1
            do n = -1, 1
                d = m*a - n*map%nfp*b
                bnd(2, n, m) = -bnd(1, n, m)*sin(d); bnd(1, n, m) = bnd(1, n, m)*cos(d)
                bnd(3, n, m) = bnd(4, n, m)*sin(d); bnd(4, n, m) = bnd(4, n, m)*cos(d)
            end do
        end do
    end function

    subroutine check_shifted()
        ! With the origins of theta and phi moved, the stellarator-symmetric
        ! boundary has all four kinds of coefficients and the same equilibrium,
        ! at the shifted phi. The map finds its origin of theta itself. The angular
        ! grid moves against the plasma, which changes the solution by the
        ! quadrature error.
        real(dp), parameter :: a = 0.7_dp, b = 0.3_dp
        real(dp) :: x(3), y(3), field(3), other(3), jac, wsym, worst
        real(dp) :: raxis(0:2), zaxis(0:2), raxis_sin(0:2), zaxis_cos(0:2)
        type(sf_map_report_t) :: report
        type(sf_map_t) :: symmetric
        integer :: i
        call setup(.true., ntheta=25)
        call sf_map_solve(map, 1e-10_dp, 100, report, status)
        if (status /= SF_OK) error stop 'symmetric reference'
        symmetric = map; wsym = report%energy
        call setup(.true., ntheta=25, asymmetric=.true.)
        call sf_map_set_boundary(map, shifted_boundary(a, b), 1, status)
        call sf_map_centroid_axis(map, raxis, zaxis, raxis_sin, zaxis_cos)
        call sf_map_initial(map, raxis, zaxis, status, raxis_sin=raxis_sin, zaxis_cos=zaxis_cos)
        call sf_map_solve(map, 1e-10_dp, 100, report, status)
        call verdict('shifted origins: Newton status', real(status, dp), 0.0_dp)
        worst = 0
        do i = 1, 20
            call sf_map_point(map, i/20.0_dp, 2.4_dp*i, 0.7_dp*i, x, field, jac, status)
            call sf_map_point(symmetric, i/20.0_dp, 2.4_dp*i, 0.7_dp*i + b, y, other, jac, status)
            worst = max(worst, maxval(abs(x(1:2) - y(1:2))), maxval(abs(field - other)))
        end do
        call verdict('shifted origins: energy, relative', abs(report%energy - wsym)/abs(wsym), 1e-12_dp)
        call verdict('shifted origins: points and field', worst, 1e-9_dp)
    end subroutine

    subroutine check_stationary(wmin)
        real(dp), intent(in) :: wmin
        type(sf_map_report_t) :: report
        integer :: slot, k, f
        do f = 1, 2
            do k = 2, map%nmode
                do slot = 1, map%nbasis
                    if (.not. map%fixed(slot, k, f)) map%y(slot, k, f) = map%y(slot, k, f) &
                        + 0.01_dp*sin(1.0_dp*slot + 2.0_dp*k + 3.0_dp*f)
                end do
            end do
        end do
        call sf_map_solve_stationary(map, 1e-10_dp, 100, report, status)
        print '(a,i0,a,i0,a,es24.15)', '  stationary Newton steps ', report%iterations, &
            ', on indefinite Hessians ', report%indefinite_steps, ', W ', report%energy
        call verdict('stationary status (0: converged)', real(status, dp), 0.0_dp)
        call verdict('stationary steps on indefinite Hessians > 0 (0: yes)', &
            merge(0.0_dp, 1.0_dp, report%indefinite_steps > 0), 0.0_dp)
        call verdict('|W(stationary) - W(minimiser)| / |W|', abs(report%energy - wmin)/abs(wmin), &
            1e-11_dp)
    end subroutine
end program test_spline_fourier_map
