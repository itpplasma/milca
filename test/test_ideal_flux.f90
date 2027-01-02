module round_torus
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: round_t
    !> Surfaces R = major + rho cos(theta), B_zeta = current, no force balance. No derivatives in rho.
    type, extends(flux_equilibrium_t) :: round_t
        real(dp) :: major = 3, minor = 0.5_dp, current = 1.7_dp, iota = 0.4_dp
    contains
        procedure :: evaluate, flux
    end type round_t
contains
    pure real(dp) function flux(self)
        ! d psi/d rho for which the mean of lambda_theta vanishes
        class(round_t), intent(in) :: self
        flux = self%current*self%minor/sqrt(self%major**2 - self%minor**2)
    end function flux

    subroutine evaluate(self, rho, theta, zeta, point)
        class(round_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r, c, s, e(3), f(3), z(3)
        c = cos(theta); s = sin(theta); r = self%major + rho*c
        e = [cos(zeta), sin(zeta), 0.0_dp]; f = [-sin(zeta), cos(zeta), 0.0_dp]; z = [0, 0, 1]
        ! sqrt(g) = -rho R
        point%xu(:, 1) = c*e + s*z; point%xu(:, 2) = rho*(-s*e + c*z); point%xu(:, 3) = r*f
        point%xuu(:, 1, 2) = -s*e + c*z; point%xuu(:, 2, 2) = -rho*(c*e + s*z)
        point%xuu(:, 1, 3) = c*f; point%xuu(:, 2, 3) = -rho*s*f; point%xuu(:, 3, 3) = -r*e
        point%xuu(:, 2, 1) = point%xuu(:, 1, 2); point%xuu(:, 3, 1) = point%xuu(:, 1, 3)
        point%xuu(:, 3, 2) = point%xuu(:, 2, 3)
        point%psi1 = -self%flux(); point%iota = self%iota
        point%lam(1) = self%current*rho/(self%flux()*r) - 1
        point%lam(4) = self%current*rho*rho*s/(self%flux()*r**2)
    end subroutine evaluate
end module round_torus

program test_ideal_flux
    ! P1e.3 checks of the flux-coordinate leaves and assembly. The leaves are
    ! compared with an independent dual-basis evaluation of B and with central
    ! differences on a non-axisymmetric analytic chart; the assembly on a
    ! straight-cylinder chart must reproduce the cylinder results of P1e.2.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_assemble, &
        flux_point_t, flux_energy_terms, flux_normal_spectrum, flux_continuum
    use milca_ideal_mercier, only: mercier_t, flux_mercier
    use milca_local_ballooning, only: ballooning_t, local_ballooning, &
        resistive_ballooning
    use milca_ideal_cylinder, only: cylinder_space_t, cylinder_space_init, &
        cylinder_assemble
    use milca_vacuum_family, only: vacuum_matrix
    use milca_flux_symmetry, only: flux_symmetry_error
    use milca_ideal_flux_gradient, only: flux_gradient_t
    use milca_wall_surface, only: wall_surface_read
    use fortnum_special_bessel, only: bessel_in, bessel_kn
    use round_torus, only: round_t
    use ideal_flux_charts, only: cylinder_t, relabeled_t, rippled_t, twisted_t, torus_t
    use milca_ideal_flux_leaves, only: flux_jets_array, flux_aligned_array, flux_form_matrix_array, &
        flux_coupling_array
    implicit none
    interface
        subroutine zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, &
                rwork, info)
            import :: dp
            integer, intent(in) :: itype, n, lda, ldb, lwork
            character, intent(in) :: jobz, uplo
            complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
            real(dp), intent(out) :: w(*), rwork(*)
            complex(dp), intent(inout) :: work(*)
            integer, intent(out) :: info
        end subroutine zhegv
    end interface
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! Analytic chart parameters.
    real(dp), parameter :: r0 = 3.0_dp, aa = 1.0_dp, dd = 0.15_dp, kap = 0.2_dp, &
        phi_edge = 1.3_dp, iota0 = 0.4_dp, iota2 = 0.3_dp
    ! Cylinder chart (S2.1-3 of docs/s0-spectrum.md): a = 2, R0 = 2.5, n = -1.
    real(dp), parameter :: kink_reference = -0.1949752661_dp
    type(cylinder_t) :: cyl
    character(32) :: mode
    mode = 'all'
    if (command_argument_count() > 0) call get_command_argument(1, mode)
    if (mode == 'all' .or. mode == 'leaves') call leaves()
    if (mode == 'all' .or. mode == 'kink') call cylinder_kink()
    if (mode == 'all' .or. mode == 'uniform') call uniform_harmonics()
    if (mode == 'all' .or. mode == 'family') call mode_family()
    if (mode == 'all' .or. mode == 'energy') call energy_terms()
    if (mode == 'all' .or. mode == 'spectrum') call normal_spectrum()
    if (mode == 'all' .or. mode == 'mercier') call mercier_suydam()
    if (mode == 'all' .or. mode == 'ballooning') call local_limit()
    if (mode == 'all' .or. mode == 'free') call free_edge()
    if (mode == 'all' .or. mode == 'vacuum') call vacuum()
    if (mode == 'all' .or. mode == 'linked') call linked()
    if (mode == 'all' .or. mode == 'wall_file') call wall_file()
    if (mode == 'all' .or. mode == 'symmetry') call symmetry()
    if (mode == 'all' .or. mode == 'continuum') call continuum()
    if (mode == 'all' .or. mode == 'aligned') call aligned_basis()
    print '(a)', 'PASS ideal flux ('//trim(mode)//')'
contains
    !> Circular torus with constant B_zeta on the surface: |B| = C/R. With t1 and t2 inserted f is
    !> 2 N psi'/B_zeta sin(theta), whose root mean square is the amplitude over sqrt(2).
    subroutine symmetry()
        type(round_t) :: torus
        type(flux_gradient_t) :: slope
        real(dp) :: error, want
        integer :: n
        do n = -1, 1
            call flux_symmetry_error(torus, [0.5_dp], n, 2, [32, 4], error, slope)
            want = abs(2*n)*torus%flux()/torus%current/sqrt(2.0_dp)
            print '(a,i3,2es22.14)', 'helicity', n, error, want
            if (.not. abs(error - want) < 1e-13_dp) error stop 'deviation from quasi-symmetry'
            if (n == 0) cycle
            ! It does not depend on iota, though every term of it does.
            if (.not. abs(sum(slope%point%iota)) < 1e-12_dp) error stop 'its derivative in iota'
        end do
    end subroutine symmetry

    !> Alfven and slow continua of the screw pinch with pressure (profile 1,
    !> gamma = 5/3): rho lambda = F^2 and lambda = gamma p F^2/(B^2 + gamma p)
    !> with F = m B_theta/r + n B_z/R0, exactly for decoupled harmonics, and in
    !> a relabeled poloidal angle as the harmonic window grows.
    subroutine continuum()
        real(dp), parameter :: gam = 5.0_dp/3, rho = 0.5_dp
        type(cylinder_t) :: c
        type(relabeled_t) :: rl
        type(twisted_t) :: tw
        integer, parameter :: ms(3) = [1, 2, 3]
        real(dp) :: lam(6), want(6), share(6), r, bt, bz, p, f, errs(3)
        real(dp), allocatable :: lw(:)
        integer :: a, st, w, mmin, k, j
        integer, allocatable :: m(:), n(:)
        c%a = 1; c%r0 = 3; c%profile = 1
        r = rho; bt = r; bz = sqrt(0.25_dp + r*r); p = 1.5_dp*(1 - r*r)
        do a = 1, 3
            f = ms(a)*bt/r - bz/c%r0
            want(2*a - 1) = f**2
            want(2*a) = gam*p*f**2/(bt**2 + bz**2 + gam*p)
        end do
        call flux_continuum(c, rho, ms, [-1, -1, -1], 1, 16, 1, gam, 1.0_dp, lam, st, share)
        if (st /= 0) error stop 'continuum: cylinder'
        ! the slow branch moves along B, the Alfven branch across it
        do a = 1, 6
            f = merge(1.0_dp, 0.0_dp, any(abs(lam(a) - want(1:5:2)) <= 1e-10_dp*lam(a)))
            if (abs(share(a) - f) > 1e-10_dp) then
                print '(a, 6f10.6)', 'share', share
                error stop 'continuum: polarisation of the cylinder branches'
            end if
        end do
        call sort(want)
        if (maxval(abs(lam - want))/maxval(want) > 1e-12_dp) then
            print '(a, 6es14.6)', 'lambda', lam
            print '(a, 6es14.6)', 'want  ', want
            error stop 'continuum: cylinder against F^2 and the slow branch'
        end if
        ! Relabeled angle: the m = 2 Alfven value from growing windows.
        rl%a = 1; rl%r0 = 3; rl%profile = 1; rl%k = 0.3_dp
        f = 2*bt/r - bz/rl%r0
        do w = 1, 3
            mmin = 2 - 3*w
            m = [(k, k=mmin, 2 + 3*w)]
            n = [(-1, k=1, size(m))]
            if (allocated(lw)) deallocate (lw)
            allocate (lw(2*size(m)))
            call flux_continuum(rl, rho, m, n, 1, 64, 1, gam, 1.0_dp, lw, st)
            if (st /= 0) error stop 'continuum: relabeled'
            errs(w) = minval(abs(lw - f**2))/f**2
        end do
        print '(a, 3es10.2)', 'relabeled continuum, window 7, 13, 19:', errs
        if (errs(3) > 1e-8_dp .or. errs(3) > errs(1)) &
            error stop 'continuum: relabeled angle does not converge to F^2'
        ! Helically twisted angle with two periods: a 3D chart of the cylinder,
        ! harmonics (m, -1 + 2 k).
        tw%a = 1; tw%r0 = 3; tw%profile = 1; tw%k = 0.3_dp; tw%nper = 2
        do w = 1, 3
            m = [((j, j=2 - 2*w, 2 + 2*w), k=-w, w)]
            n = [((-1 + 2*k, j=2 - 2*w, 2 + 2*w), k=-w, w)]
            if (allocated(lw)) deallocate (lw)
            allocate (lw(2*size(m)))
            call flux_continuum(tw, rho, m, n, 2, 48, 32, gam, 1.0_dp, lw, st)
            if (st /= 0) error stop 'continuum: twisted'
            errs(w) = minval(abs(lw - f**2))/f**2
        end do
        print '(a, 3es10.2)', 'twisted continuum, windows 1, 2, 3:', errs
        if (errs(3) > 1e-8_dp .or. errs(3) > errs(1)) &
            error stop 'continuum: twisted 3D angle does not converge to F^2'
    end subroutine continuum

    !> The field-aligned tangential unknowns (mu, eta) span, as the mesh is
    !> refined, the same space as (D^theta, D^zeta): the unstable eigenvalue
    !> of the screw pinch with a rigid core agrees, for m = 1 and for the
    !> compressible set m = 0..2 with gamma = 5/3.
    subroutine aligned_basis()
        real(dp), allocatable :: ld(:), la(:)
        real(dp) :: dev
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        call spectrum([1], [-1], 64, 3, 8, 0.0_dp, ld, core=0.2_dp)
        call spectrum([1], [-1], 64, 3, 8, 0.0_dp, la, core=0.2_dp, aligned=.true.)
        dev = abs(la(1)/ld(1) - 1)
        print '(a, 2es20.11, es10.2)', 'aligned basis, kink with core', ld(1), la(1), dev
        if (dev > 1e-6_dp) error stop 'aligned basis: kink'
        call spectrum([0, 1, 2], [-1, -1, -1], 64, 3, 16, 5.0_dp/3, ld, core=0.2_dp)
        call spectrum([0, 1, 2], [-1, -1, -1], 64, 3, 16, 5.0_dp/3, la, core=0.2_dp, &
            aligned=.true.)
        ! the unstable mode; the next eigenvalues lie in the slow continuum
        dev = abs(la(1)/ld(1) - 1)
        print '(a, 2es20.11, es10.2)', 'aligned basis, gamma = 5/3   ', ld(1), la(1), dev
        if (dev > 1e-6_dp) error stop 'aligned basis: compressible'
    end subroutine aligned_basis

    subroutine leaves()
        real(dp) :: u(3), xu(3, 3), xuu(3, 3, 3), lam(7), jac, b(3), g(3, 3), &
            q(3), t(12, 12), bref(3), dual(3, 3), bp(3), bm(3), du(3, 3), gfd(3, 3), &
            h, psi1, psi2, iota, iota1, xp(3), xm(3), afd(3, 3), jets(12), d(3), &
            c(12, 12), hb(12, 3), vb(12, 3), along(12), slope(3)
        real(dp) :: map(5, 4)
        integer :: k, s
        h = 1e-5_dp
        do s = 1, 4
            u = [0.3_dp + 0.15_dp*s, 0.7_dp*s, 0.4_dp*s - 0.2_dp]
            call chart(u, xu, xuu, psi1, psi2, iota, iota1, lam)
            call flux_jets_array(xu, xuu, psi1, psi2, iota, iota1, 0.0_dp, lam, &
                jac, b, g, q, t)
            ! Independent B from the dual basis of the numerically inverted chart.
            dual = transpose(inverse(xu))
            bref = psi1*cross(dual(:, 1), dual(:, 2) + lam(3)*dual(:, 1) &
                + lam(1)*dual(:, 2) + lam(2)*dual(:, 3)) &
                + iota*psi1*cross(dual(:, 3), dual(:, 1))
            if (maxval(abs(b - bref)) > 1e-13_dp*maxval(abs(bref))) &
                error stop 'B differs from the dual-basis formula'
            if (abs(g(1,1) + g(2,2) + g(3,3)) > 1e-12_dp*maxval(abs(g))) &
                error stop 'div B /= 0'
            ! d_u B by central differences, then g = sum_u d_u B grad u.
            do k = 1, 3
                bp = field(u + h*unit(k)); bm = field(u - h*unit(k))
                du(:, k) = (bp - bm)/(2*h)
            end do
            ! Map from the aligned unknowns to the densities and its derivatives.
            call flux_aligned_array(xu, xuu, psi1, psi2, iota, iota1, lam, map)
            if (maxval(abs(map(:, 1)/aligned_entries(u) - 1)) > 1e-12_dp) error stop 'aligned map'
            do k = 1, 3
                if (maxval(abs(map(:, 1 + k) - (aligned_entries(u + h*unit(k)) &
                    - aligned_entries(u - h*unit(k)))/(2*h))) > 1e-8_dp*maxval(abs(map))) &
                    error stop 'derivatives of the aligned map differ from central differences'
            end do
            gfd = matmul(du, transpose(dual))
            if (maxval(abs(g - gfd)) > 1e-7_dp*maxval(abs(g))) &
                error stop 'grad B differs from central differences'
            ! xi from densities D = d0 + rho d1 (componentwise) and its gradient.
            jets = 0
            d = density(u)
            jets(1:3) = d
            do k = 1, 3
                jets(3*k + 1:3*k + 3) = (density(u + h*unit(k)) &
                    - density(u - h*unit(k)))/(2*h)
            end do
            do k = 1, 3
                xp = displacement(u + h*unit(k)); xm = displacement(u - h*unit(k))
                du(:, k) = (xp - xm)/(2*h)
            end do
            afd = matmul(du, transpose(dual))
            if (maxval(abs(matmul(t(1:3, :), jets) - displacement(u))) > 1e-13_dp) &
                error stop 'xi from densities'
            if (maxval(abs(reshape(matmul(t(4:12, :), jets), [3, 3]) - afd)) &
                > 1e-7_dp*maxval(abs(afd))) error stop 'grad xi from densities'
            if (abs(jac*(t(4, 4) + t(8, 4) + t(12, 4)) - 1) > 1e-12_dp) &
                error stop 'sqrt(g) div xi /= d_rho D^rho'
            if (abs(jac*(t(4, 8) + t(8, 8) + t(12, 8)) - 1) > 1e-12_dp) &
                error stop 'sqrt(g) div xi /= d_theta D^theta'
            if (abs(jac*(t(4, 12) + t(8, 12) + t(12, 12)) - 1) > 1e-12_dp) &
                error stop 'sqrt(g) div xi /= d_zeta D^zeta'
            ! The displacement alpha B moves no flux and does no work without
            ! pressure, although the forces of this field do not balance.
            slope = [0.4_dp, -1.1_dp, 0.8_dp]
            along(1:3) = 0.7_dp*b
            along(4:12) = reshape(0.7_dp*g + spread(b, 2, 3)*spread(slope, 1, 3), [9])
            call flux_form_matrix_array(b, g, q, 0.0_dp, 5.0_dp/3, 1.0_dp, c)
            call flux_coupling_array(b, g, q, 1.0_dp, hb, vb)
            if (maxval(abs(matmul(c, along))) > 1e-12_dp*maxval(abs(c)) &
                *maxval(abs(along))) error stop 'work of a displacement along B'
            if (maxval(abs(matmul(along, hb))) > 1e-12_dp*maxval(abs(hb)) &
                *maxval(abs(along))) error stop 'resistive work along B'
        end do
        print '(a)', 'leaves: B, grad B, xi and grad xi agree; div B = 0'
    end subroutine leaves

    function aligned_entries(u) result(m)
        ! 1/B^2, sqrt(g) B . grad theta, sqrt(g) B . grad zeta, B . x_zeta/B^2, -B . x_theta/B^2
        real(dp), intent(in) :: u(3)
        real(dp) :: m(5), xu(3, 3), xuu(3, 3, 3), psi1, psi2, iota, iota1, lam(7), b(3), dual(3, 3), volume
        call chart(u, xu, xuu, psi1, psi2, iota, iota1, lam)
        b = field(u); dual = transpose(inverse(xu))
        volume = dot_product(xu(:, 1), cross(xu(:, 2), xu(:, 3)))
        m = [1.0_dp, volume*dot_product(b, dual(:, 2))*dot_product(b, b), &
            volume*dot_product(b, dual(:, 3))*dot_product(b, b), dot_product(b, xu(:, 3)), &
            -dot_product(b, xu(:, 2))]/dot_product(b, b)
    end function aligned_entries

    function field(u) result(bv)
        real(dp), intent(in) :: u(3)
        real(dp) :: bv(3), xu(3, 3), xuu(3, 3, 3), lam(7), jac, g(3, 3), q(3), &
            t(12, 12), psi1, psi2, iota, iota1
        call chart(u, xu, xuu, psi1, psi2, iota, iota1, lam)
        call flux_jets_array(xu, xuu, psi1, psi2, iota, iota1, 0.0_dp, lam, jac, &
            bv, g, q, t)
    end function field

    function density(u) result(d)
        real(dp), intent(in) :: u(3)
        real(dp) :: d(3)
        d = [0.2_dp + u(1)*cos(u(2)), -0.4_dp*u(1)**2 + sin(u(3)), &
            0.3_dp*u(1)*sin(u(2) - u(3))]
    end function density

    function displacement(u) result(xi)
        real(dp), intent(in) :: u(3)
        real(dp) :: xi(3), xu(3, 3), xuu(3, 3, 3), lam(7), psi1, psi2, iota, &
            iota1, jac
        call chart(u, xu, xuu, psi1, psi2, iota, iota1, lam)
        jac = dot_product(xu(:, 1), cross(xu(:, 2), xu(:, 3)))
        xi = matmul(xu, density(u))/jac
    end function displacement

    subroutine chart(u, xu, xuu, psi1, psi2, iota, iota1, lam)
        ! R = r0 + a rho cos t + d rho cos(t - 2z), Z = a rho sin t
        ! - d rho sin(t - 2z), phi = z; lambda = kap rho^2 sin(t - z);
        ! psi = phi_edge rho^2 / 2, iota = iota0 + iota2 rho^2.
        real(dp), intent(in) :: u(3)
        real(dp), intent(out) :: xu(3, 3), xuu(3, 3, 3), psi1, psi2, iota, &
            iota1, lam(7)
        real(dp) :: r, t, z, rr(3), rz(3, 3), zz(3), zzz(3, 3), cr(3), c, s, c2, s2
        integer :: i, j
        r = u(1); t = u(2); z = u(3)
        c = cos(t); s = sin(t); c2 = cos(t - 2*z); s2 = sin(t - 2*z)
        ! R and Z with first and second derivatives in (rho, theta, zeta).
        rr = [aa*c + dd*c2, -aa*r*s - dd*r*s2, 2*dd*r*s2]
        rz = 0
        rz(1, 2) = -aa*s - dd*s2; rz(1, 3) = 2*dd*s2
        rz(2, 2) = -aa*r*c - dd*r*c2; rz(2, 3) = 2*dd*r*c2; rz(3, 3) = -4*dd*r*c2
        zz = [aa*s - dd*s2, aa*r*c - dd*r*c2, 2*dd*r*c2]
        zzz = 0
        zzz(1, 2) = aa*c - dd*c2; zzz(1, 3) = 2*dd*c2
        zzz(2, 2) = -aa*r*s + dd*r*s2; zzz(2, 3) = -2*dd*r*s2; zzz(3, 3) = 4*dd*r*s2
        do j = 1, 3
            do i = 1, j - 1
                rz(j, i) = rz(i, j); zzz(j, i) = zzz(i, j)
            end do
        end do
        cr = [cos(z), sin(z), 0.0_dp]
        block
            real(dp) :: big, e(3), ep(3)
            big = r0 + aa*r*c + dd*r*c2
            e = cr; ep = [-sin(z), cos(z), 0.0_dp]
            do i = 1, 3
                xu(:, i) = rr(i)*e + [0.0_dp, 0.0_dp, zz(i)]
            end do
            xu(:, 3) = xu(:, 3) + big*ep
            do j = 1, 3
                do i = 1, 3
                    xuu(:, i, j) = rz(i, j)*e + [0.0_dp, 0.0_dp, zzz(i, j)]
                    if (i == 3) xuu(:, i, j) = xuu(:, i, j) + rr(j)*ep
                    if (j == 3) xuu(:, i, j) = xuu(:, i, j) + rr(i)*ep
                    if (i == 3 .and. j == 3) xuu(:, i, j) = xuu(:, i, j) - big*e
                end do
            end do
        end block
        psi1 = phi_edge*r; psi2 = phi_edge
        iota = iota0 + iota2*r*r; iota1 = 2*iota2*r
        ! lambda_theta, lambda_zeta, d(rho,theta,zeta) lambda_theta,
        ! d(rho,zeta) lambda_zeta.
        lam = [kap*r*r*cos(t - z), -kap*r*r*cos(t - z), &
            2*kap*r*cos(t - z), -kap*r*r*sin(t - z), kap*r*r*sin(t - z), &
            -2*kap*r*cos(t - z), -kap*r*r*sin(t - z)]
    end subroutine chart

    subroutine cylinder_kink()
        real(dp), allocatable :: lam(:)
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        call spectrum([1], [-1], 32, 3, 8, 0.0_dp, lam)
        print '(a,es20.11,es10.2)', 'kink, m = 1     ', lam(1), &
            abs(lam(1)/kink_reference - 1)
        if (abs(lam(1)/kink_reference - 1) > 1e-6_dp) error stop 'kink, m = 1'
        call spectrum([0, 1, 2], [-1, -1, -1], 32, 3, 16, 0.0_dp, lam)
        print '(a,es20.11,es10.2)', 'kink, m = 0..2  ', lam(1), &
            abs(lam(1)/kink_reference - 1)
        if (abs(lam(1)/kink_reference - 1) > 1e-6_dp) error stop 'kink, m = 0..2'
    end subroutine cylinder_kink

    subroutine uniform_harmonics()
        ! The straight cylinder decouples harmonics: the spectrum with m = 1, 2, 3
        ! is the union of the single-harmonic spectra.
        real(dp), allocatable :: lam(:), single(:), union(:)
        integer :: m, k
        cyl = cylinder_t(a=1.0_dp, r0=1.0_dp, profile=2)
        allocate(union(0))
        do m = 1, 3
            call spectrum([m], [1], 12, 3, 8, 5.0_dp/3, single)
            union = [union, single]
        end do
        call spectrum([1, 2, 3], [1, 1, 1], 12, 3, 16, 5.0_dp/3, lam)
        call sort(union)
        if (size(lam) /= size(union)) error stop 'dof count'
        do k = 1, size(lam)
            if (abs(lam(k) - union(k)) > 1e-9_dp*max(1.0_dp, abs(union(k)))) &
                error stop 'harmonics couple in a straight cylinder'
        end do
        print '(a,es10.2)', 'uniform: union of single-harmonic spectra, max dev', &
            maxval(abs(lam - union)/max(1.0_dp, abs(union)))
    end subroutine uniform_harmonics


    subroutine mode_family()
        ! Harmonics of two families are rejected. For one family, one field
        ! period with nfp = 2 gives half the full-torus matrix; over the full
        ! torus, harmonics of different families do not couple on a
        ! two-period chart, which a one-period quadrature would alias.
        type(flux_space_t) :: half, full, mixed
        type(csc_z_t) :: k2, m2, k1, m1, km, mm
        type(fortsparse_status_t) :: st
        type(rippled_t) :: ripple
        real(dp), allocatable :: edges(:)
        complex(dp), allocatable :: dense(:, :)
        real(dp) :: dev, cross_max
        integer :: ok, j, k, kk, i1, i2
        edges = [(real(j, dp)/6, j = 0, 6)]
        call flux_space_init(mixed, edges, 2, [1, 1], [1, 2], 2, 8, 6, ok)
        if (ok == 0) error stop 'two mode families accepted'
        ! n = 3 and -3 coincide on a single toroidal point.
        call flux_space_init(mixed, edges, 2, [1, 1], [3, -3], 1, 8, 1, ok)
        if (ok == 0) error stop 'aliased harmonics accepted'
        call flux_space_init(half, edges, 2, [0, 1, 2], [-1, 1, 3], 2, 8, 6, ok)
        if (ok /= 0) error stop 'antiperiodic family rejected'
        call flux_space_init(full, edges, 2, [0, 1, 2], [-1, 1, 3], 1, 8, 12, ok)
        if (ok /= 0) error stop 'full-torus space'
        call flux_assemble(half, ripple, 0.0_dp, 1.0_dp, k2, m2, st)
        if (st%code /= FORTSPARSE_OK) error stop 'half assembly'
        call flux_assemble(full, ripple, 0.0_dp, 1.0_dp, k1, m1, st)
        if (st%code /= FORTSPARSE_OK) error stop 'full assembly'
        dev = max(maxval(abs(k1%val - 2*k2%val))/maxval(abs(k1%val)), &
            maxval(abs(m1%val - 2*m2%val))/maxval(abs(m1%val)))
        print '(a,es10.2)', 'family: full torus vs 2 x one period, odd n:', dev
        if (dev > 1e-12_dp) error stop 'one-period assembly of the odd family'
        call flux_space_init(mixed, edges, 2, [1, 1], [1, 2], 1, 8, 12, ok)
        if (ok /= 0) error stop 'full-torus mixed space'
        call flux_assemble(mixed, ripple, 0.0_dp, 1.0_dp, km, mm, st)
        if (st%code /= FORTSPARSE_OK) error stop 'mixed assembly'
        allocate(dense(mixed%ndof, mixed%ndof)); dense = 0
        do j = 1, mixed%ndof
            do kk = km%col_ptr(j), km%col_ptr(j + 1) - 1
                dense(km%row_idx(kk), j) = km%val(kk)
            end do
        end do
        cross_max = 0
        do k = 2, mixed%nr - 1
            do j = 2, mixed%nr - 1
                i1 = mixed%radial_dof(k, 1); i2 = mixed%radial_dof(j, 2)
                cross_max = max(cross_max, abs(dense(i1, i2)))
            end do
        end do
        print '(a,es10.2)', 'family: full-torus coupling of n = 1 and n = 2:', &
            cross_max/maxval(abs(km%val))
        if (cross_max > 1e-12_dp*maxval(abs(km%val))) &
            error stop 'families couple over the full torus'
    end subroutine mode_family

    subroutine energy_terms()
        ! Intuitive-form split of the m = 1 kink eigenvector at two meshes. The
        ! Eulerian value is x^H K x, the eigenvalue, and the five terms sum to
        ! it (here gamma = 0, so the sound term vanishes).
        real(dp) :: terms(5), total, lam1, gap(2)
        integer :: level, ne
        cyl = cylinder_t(a=2.0_dp, r0=2.5_dp, profile=1)
        do level = 1, 2
            ne = 16*level
            call lowest_terms(ne, lam1, terms, total)
            gap(level) = abs(sum(terms) - total)/sum(abs(terms))
            print '(a,i3,a,es12.4,a,5es11.3,a,es9.2)', 'energy: ne', ne, &
                ' x^H K x', total, ' terms', terms, ' |sum - total|/sum|.|', &
                gap(level)
            if (abs(total - lam1) > 1e-10_dp*abs(lam1)) &
                error stop 'Eulerian value differs from x^H K x'
        end do
        if (maxval(gap) > 1e-8_dp) error stop 'intuitive terms do not sum to delta W'
    end subroutine energy_terms

    subroutine lowest_terms(ne, lam1, terms, total)
        integer, intent(in) :: ne
        real(dp), intent(out) :: lam1, terms(5), total
        type(flux_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        complex(dp), allocatable :: ka(:, :), ma(:, :), work(:)
        real(dp), allocatable :: rwork(:), edges(:), lam(:)
        integer :: ok, j, k, info
        edges = [(real(j, dp)/ne, j = 0, ne)]
        call flux_space_init(space, edges, 3, [1], [-1], 1, 8, 1, ok)
        if (ok /= 0) error stop 'space'
        call flux_assemble(space, cyl, 0.0_dp, 1.0_dp, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) error stop 'assembly'
        allocate(ka(space%ndof, space%ndof), ma(space%ndof, space%ndof))
        ka = 0; ma = 0
        do j = 1, space%ndof
            do k = stiffness%col_ptr(j), stiffness%col_ptr(j + 1) - 1
                ka(stiffness%row_idx(k), j) = stiffness%val(k)
                ma(mass%row_idx(k), j) = mass%val(k)
            end do
        end do
        allocate(lam(space%ndof), work(4*space%ndof), rwork(3*space%ndof))
        call zhegv(1, 'V', 'U', space%ndof, ka, space%ndof, ma, space%ndof, lam, &
            work, size(work), rwork, info)
        if (info /= 0) error stop 'dense generalized eigensolve'
        lam1 = lam(1)
        call flux_energy_terms(space, cyl, 0.0_dp, 1.0_dp, ka(:, 1), terms, &
            total, ok)
        if (ok /= 0) error stop 'energy terms'
    end subroutine lowest_terms

    subroutine normal_spectrum()
        ! D^rho = f(rho) exp(i(theta - zeta)) on the relabeled cylinder, whose
        ! straight angle is phi = theta + k rho^2 sin theta: the coefficient of
        ! exp(i m phi) is J_(1-m)(m k rho^2) times a surface constant, and the
        ! mean power is that constant squared over sqrt(1 - (k rho^2)^2).
        type(relabeled_t) :: chart
        type(flux_space_t) :: space
        complex(dp), allocatable :: x(:)
        real(dp) :: power(-4:4, -1:1), z, expected, dev
        real(dp), parameter :: rho = 0.6_dp
        integer :: ok, m, j
        chart = relabeled_t(a=2.0_dp, r0=2.5_dp, profile=1, k=0.5_dp)
        call flux_space_init(space, [(real(j, dp)/8, j = 0, 8)], 3, [1], [-1], 1, &
            8, 1, ok)
        if (ok /= 0) error stop 'space'
        allocate(x(space%ndof)); x = 0
        x(pack(space%radial_dof(:, 1), space%radial_dof(:, 1) > 0)) = 1
        call flux_normal_spectrum(space, chart, x, rho, 64, 4, 4, 1, power, ok)
        if (ok /= 0) error stop 'spectrum'
        z = chart%k*rho**2
        dev = 0
        do m = -4, 4
            expected = bessel_jn(abs(1 - m), m*z)**2*sqrt(1 - z*z)
            dev = max(dev, abs(power(m, -1) - expected))
        end do
        print '(a,f9.6,a,es10.2)', 'spectrum: power in m = 1', power(1, -1), &
            ', max deviation from Bessel', dev
        if (dev > 1e-12_dp) error stop 'normal-displacement spectrum'
        if (maxval(abs(power(:, 0:1))) > 1e-14_dp) error stop 'spurious n'
    end subroutine normal_spectrum

    subroutine mercier_suydam()
        ! Screw pinch of length 2 pi R0, psi the toroidal flux per radian:
        ! D_Merc = R0^2 Btheta^2/(2 pi^2 r^5 Bz^6) [r Bz^2 (q'/q)^2/8 + p'],
        ! Suydam's criterion times a positive factor, and d2V/dpsi2 =
        ! -4 pi^2 R0 Bz'/(r Bz^3) (derivation in docs/stability-benchmarks.md). Here
        ! Btheta = r, Bz = sqrt(1/4 + r^2), p' = -3 r and mu0 = 1. The same
        ! cylinder in a non-straight angle must give the same values.
        type(mercier_t) :: mc, ml
        type(relabeled_t) :: chart
        real(dp), parameter :: r0 = 3.0_dp
        real(dp) :: r, bz, suydam, d_ref, v_ref
        integer :: i, ok
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=1)
        chart = relabeled_t(a=1.0_dp, r0=r0, profile=1, k=0.5_dp)
        do i = 1, 4
            r = 0.2_dp*i
            call flux_mercier(cyl, r, 1, 16, 4, 1.0_dp, mc, ok)
            if (ok /= 0) error stop 'mercier'
            call flux_mercier(chart, r, 1, 64, 4, 1.0_dp, ml, ok)
            if (ok /= 0) error stop 'mercier, relabeled'
            bz = sqrt(0.25_dp + r*r)
            suydam = r*bz**2*(r/bz**2)**2/8 - 3*r
            d_ref = r0**2*r**2/(2*pi**2*r**5*bz**6)*suydam
            v_ref = -4*pi**2*r0*(r/bz)/(r*bz**3)
            print '(a,f4.1,a,4es13.5)', 'mercier r', r, &
                ': D, form (4.1), Suydam form, d2V/dpsi2', mc%total, &
                mc%total_alt, d_ref, mc%vpp
            if (abs(mc%total - d_ref) > 1e-10_dp*abs(d_ref)) &
                error stop 'Mercier differs from the Suydam form'
            if (abs(mc%total_alt - d_ref) > 1e-10_dp*abs(d_ref)) &
                error stop 'form (4.1) differs from the Suydam form'
            if (abs(mc%vpp - v_ref) > 1e-10_dp*abs(v_ref)) &
                error stop 'magnetic well differs'
            if (abs(ml%total - d_ref) > 1e-10_dp*abs(d_ref) .or. &
                abs(ml%vpp - v_ref) > 1e-10_dp*abs(v_ref)) &
                error stop 'Mercier depends on the poloidal angle'
        end do
    end subroutine mercier_suydam

    !> Local ballooning limit. Without shear the coefficients are constant along
    !> the line: with Bz = 1, Btheta = c r, p' = -2 c^2 r and mu0 rho = 1
    !>   gamma^2 = 4 c^4 r^2/B^2 - (pi/(2 half R0))^2.
    !> With shear, a twisted 3D angle must give the values of the plain chart at
    !> every ballooning angle, and shifting zeta0 changes nothing in a cylinder.
    subroutine local_limit()
        type(ballooning_t) :: a, b
        type(twisted_t) :: tw
        real(dp), parameter :: r0 = 3.0_dp, half = 4.0_dp
        real(dp) :: r, want
        integer :: i, ok
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=5)
        do i = 1, 3
            r = 0.3_dp*i
            want = 4*cyl%twist**4*r**2/(1 + (cyl%twist*r)**2) - (pi/(2*half*r0))**2
            call local_ballooning(cyl, r, 0.7_dp, 0.4_dp, half, 200, 1.0_dp, a, ok)
            if (ok /= 0) error stop 'local ballooning'
            print '(a,f4.1,a,3es18.10)', 'ballooning r', r, ': gamma^2, balance, exact', &
                a%gamma2, a%balance, want
            if (abs(a%gamma2 - want) > 1e-9_dp .or. abs(a%balance - want) > 1e-9_dp) &
                error stop 'ballooning differs from the shearless screw pinch'
        end do
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=1)
        tw = twisted_t(a=1.0_dp, r0=r0, profile=1, k=0.3_dp, nper=2)
        do i = 1, 3
            r = 0.3_dp*i
            call local_ballooning(cyl, r, 0.7_dp, 0.0_dp, half, 400, 1.0_dp, a, ok)
            if (ok /= 0) error stop 'local ballooning, sheared'
            call local_ballooning(tw, r, 1.9_dp, 0.4_dp, half, 400, 1.0_dp, b, ok)
            if (ok /= 0) error stop 'local ballooning, twisted'
            print '(a,f4.1,a,3es18.10)', 'ballooning r', r, ': gamma^2, twisted, error', &
                a%gamma2, b%gamma2, a%error
            if (abs(b%gamma2 - a%gamma2) > 1e-9_dp*abs(a%gamma2)) &
                error stop 'ballooning depends on the chart or on zeta0'
        end do
        call damped_limit()
    end subroutine local_limit

    !> Free edge of the screw pinch with uniform current: with the exact vacuum
    !> energy of the cylinder, -(1/mu) a F^2 K_m/(k K_m') |xi_r|^2, the flux
    !> space gives the external kink of the cylinder solver, which is checked
    !> against theory (ideal_cylinder_free).
    subroutine free_edge()
        integer, parameter :: ne = 12, m(3) = [1, 2, 3]
        ! Without pressure the sound waves have eigenvalue zero.
        real(dp), parameter :: r0 = 3.0_dp, floor = 1e-6_dp
        type(flux_space_t) :: space
        type(cylinder_space_t) :: reference
        type(csc_z_t) :: k, w
        type(fortsparse_status_t) :: st
        complex(dp) :: energy(3, 3)
        real(dp), allocatable :: lam(:), one(:)
        real(dp) :: edges(0:ne), x, field, want
        integer :: h, j, ok, unstable
        logical :: aligned
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=3)
        edges = [(0.2_dp + 0.8_dp*j/ne, j=0, ne)]; edges(ne) = 1
        energy = 0; want = 0; unstable = 0
        x = 1/r0
        do h = 1, 3
            ! D^rho = r a R0 xi_r, B_theta = 1 and B_z = sqrt(7) at the edge
            field = m(h) - sqrt(7.0_dp)/r0
            energy(h, h) = field**2*bessel_kn(m(h), x)/(x*(bessel_kn(m(h) - 1, x) &
                + bessel_kn(m(h) + 1, x))/2)/r0*(2*pi)**2
            call cylinder_space_init(reference, edges, 3, m(h), -1/r0, ok, wall=0.0_dp)
            call cylinder_assemble(reference, uniform_current, 5.0_dp/3, 1.0_dp, k, w, st)
            if (ok /= 0 .or. st%code /= FORTSPARSE_OK) error stop 'free edge: cylinder'
            one = dense_spectrum(k, w)
            want = min(want, minval(one)); unstable = unstable + count(one < -floor)
        end do
        do j = 1, 2
            aligned = j == 2
            if (aligned) energy = energy/64  ! B^2 = 8 at the edge
            call flux_space_init(space, edges, 3, m, [-1, -1, -1], 1, 16, 1, ok, &
                aligned, vacuum=energy)
            if (ok /= 0) error stop 'free edge: space'
            call flux_assemble(space, cyl, 5.0_dp/3, 1.0_dp, k, w, st)
            if (st%code /= FORTSPARSE_OK) error stop 'free edge: assembly'
            lam = dense_spectrum(k, w)
            print '(a,l2,2es18.10,2i4)', 'free edge: aligned, lowest, cylinder, unstable', &
                aligned, minval(lam), want, count(lam < -floor), unstable
            if (unstable /= 1 .or. count(lam < -floor) /= unstable) &
                error stop 'free edge: number of external kinks'
            if (abs(minval(lam)/want - 1) > 1e-8_dp) &
                error stop 'free edge differs from the external kink of the cylinder'
        end do
    end subroutine free_edge

    pure subroutine uniform_current(r, bt, btp, bz, bzp, p, pp, rho)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: bt, btp, bz, bzp, p, pp, rho
        bt = r; btp = 1; bz = sqrt(9 - 2*r*r); bzp = -2*r/bz; p = 0; pp = 0; rho = 1
    end subroutine uniform_current

    !> Vacuum energy of a slender torus against the cylinder, of one surface
    !> cut into 1 and into 3 periods, and its convergence on a twisted surface.
    subroutine vacuum()
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), w(:, :)
        real(dp) :: skew, err(2), x, want, finer, y, walled(2), far(2), flux(2)
        complex(dp) :: link
        integer :: j, k, ok, nfp
        integer, parameter :: m(3) = [1, 2, 3], n(3) = [-2, -2, 1]
        do j = 1, 2
            nfp = 20*j
            torus%r0 = nfp; torus%iota = 0.3_dp*nfp
            ! k a = 1 with n = nfp + 1 and a = 1
            call vacuum_matrix(torus, nfp, [2], [nfp + 1], 24, 24, 1.0_dp, .false., v, &
                skew, ok)
            if (ok /= 0) error stop 'vacuum: slender torus'
            x = (nfp + 1)/torus%r0
            want = (2*torus%iota + nfp + 1)**2*bessel_kn(2, x)/(x*(bessel_kn(1, x) &
                + bessel_kn(3, x))/2)/torus%r0**3*(2*pi)**2/nfp
            err(j) = abs(real(v(1, 1))/want - 1)
            print '(a,i4,3es14.6)', 'vacuum: R0/a, torus, cylinder, difference', nfp, &
                real(v(1, 1)), want, err(j)
            ! Ideal wall at 1.5 a: K_2/K_2' at the edge becomes the ratio of
            ! K_2(kr) I_2'(kb) - I_2(kr) K_2'(kb) and its derivative.
            y = 1.5_dp*x
            want = want*(bessel_kn(2, x)*di(y) - bessel_in(2, x)*dk(y)) &
                /(dk(x)*di(y) - di(x)*dk(y))/(bessel_kn(2, x)/dk(x))
            call vacuum_matrix(torus, nfp, [2], [nfp + 1], 24, 24, 1.0_dp, .false., w, &
                skew, ok, wall=1.5_dp)
            if (ok /= 0) error stop 'vacuum: slender torus with wall'
            walled(j) = abs(real(w(1, 1))/want - 1)
            print '(a,i4,3es14.6)', 'wall at 1.5 a: R0/a, torus, cylinder, difference', &
                nfp, real(w(1, 1)), want, walled(j)
            call vacuum_matrix(torus, nfp, [2], [nfp + 1], 24, 24, 1.0_dp, .false., w, &
                skew, ok, wall=8.0_dp)
            if (ok /= 0) error stop 'vacuum: distant wall'
            far(j) = abs(real(w(1, 1))/real(v(1, 1)) - 1)
            ! D^rho moves the flux link D^rho in the cylinder limit, sqrt(g) = -R0.
            call vacuum_matrix(torus, nfp, [2], [nfp + 1], 24, 24, 1.0_dp, .false., w, &
                skew, ok, flux=.true.)
            if (ok /= 0) error stop 'vacuum: flux'
            link = -cmplx(0, (2*torus%iota + nfp + 1)/torus%r0, dp)
            w = w*reshape([cmplx(1, 0, dp), conjg(link), link, &
                cmplx(abs(link)**2, 0, dp)], [2, 2])
            flux(j) = maxval(abs(w/v(1, 1) - 1))
        end do
        print '(a,2es10.2)', 'wall at 8 a against no wall', far
        print '(a,2es10.2)', 'flux of the potential against that of the displacement', flux
        ! toroidal corrections are of second order in a/R0
        if (err(2) > 5e-3_dp .or. err(2) > err(1)/3) error stop 'vacuum: cylinder limit'
        if (walled(2) > 5e-3_dp .or. walled(2) > walled(1)/3) &
            error stop 'vacuum: cylinder limit with wall'
        if (flux(2) > 0.03_dp .or. flux(2) > flux(1)/1.8_dp) error stop 'vacuum: flux'
        ! I_2'(ka) K_2'(kb)/(K_2'(ka) I_2'(kb)) is about (a/b)^4
        if (maxval(far) > 1e-3_dp) error stop 'vacuum: distant wall'
        torus = torus_t(r0=4.0_dp, iota=0.4_dp, helix=0.3_dp, nper=3)
        call vacuum_matrix(torus, 3, m, n, 28, 16, 1.0_dp, .true., v, skew, ok)
        if (ok /= 0) error stop 'vacuum: three periods'
        call vacuum_matrix(torus, 3, m, n, 40, 24, 1.0_dp, .true., w, finer, ok)
        if (ok /= 0) error stop 'vacuum: fine grid'
        print '(a,3es10.2)', 'vacuum: asymmetry on two grids, change', skew, finer, &
            maxval(abs(v - w))/maxval(abs(w))
        do k = 1, 3
            if (.not. real(w(k, k)) > 0) error stop 'vacuum: energy is not positive'
        end do
        if (finer > skew/3 .or. finer > 1e-3_dp) error stop 'vacuum: asymmetry'
        if (maxval(abs(v - w)) > 1e-2_dp*maxval(abs(w))) error stop 'vacuum: convergence'
    end subroutine vacuum

    !> Vacuum energy of the family n = 0 mod nfp, whose field links the torus:
    !> closed forms, and one surface taken as one period against three periods.
    subroutine linked()
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), w(:, :), u(:, :)
        integer, parameter :: m(5) = [1, 2, 3, 0, 1], n(5) = [-2, -2, 1, 0, 0]
        real(dp), parameter :: b = 1.5_dp
        real(dp) :: skew, err(3, 2), want, r
        integer :: j, k, ok
        ! Concentric circles, B of a poloidal current only, displacement 1/sqrt(g):
        ! c = (2 pi)^2/(nfp sqrt(r^2 - 1)) and G = int R^-2 dV.
        torus%r0 = 3; torus%iota = 0; r = torus%r0
        call vacuum_matrix(torus, 2, [0], [0], 24, 12, 1.0_dp, .false., v, skew, ok, wall=b)
        if (ok /= 0) error stop 'linked: poloidal current'
        want = (2*pi)**2/(2*(r**2 - 1))/(sqrt(r**2 - 1) - sqrt(r**2 - b**2))
        print '(a,3es14.6)', 'linked: poloidal current, exact, asymmetry', real(v(1, 1)), &
            want, skew
        if (abs(real(v(1, 1))/want - 1) > 1e-6_dp .or. skew > 1e-6_dp) &
            error stop 'linked: poloidal current differs'
        do j = 1, 3
            r = 20*2**(j - 1); torus%r0 = r; torus%iota = 0.3_dp*r
            ! the external inductance r (ln 8 r - 2) of a ring, and with the wall
            ! the flux between two cylinders
            call vacuum_matrix(torus, nint(r), [0], [0], 24, 12, 1.0_dp, .false., v, skew, ok)
            if (ok /= 0) error stop 'linked: ring'
            want = (2*pi)**2/r**2*0.3_dp**2/(log(8*r) - 2)
            err(j, 1) = abs(real(v(1, 1))/want - 1)
            call vacuum_matrix(torus, nint(r), [0], [0], 24, 12, 1.0_dp, .false., v, skew, ok, &
                wall=b)
            if (ok /= 0) error stop 'linked: cylinders'
            want = (2*pi)**2/r**2*(2/(b**2 - 1) + 0.3_dp**2/log(b))
            err(j, 2) = abs(real(v(1, 1))/want - 1)
        end do
        print '(a,3es10.2)', 'linked: ring at R0/a = 20, 40 and 80, error', err(:, 1)
        print '(a,3es10.2)', 'linked: cylinders at R0/a = 20, 40 and 80, error', err(:, 2)
        ! toroidal corrections are of second order in a/R0
        if (any(err(3, :) > 5e-3_dp) .or. any(err(2:, :) > err(:2, :)/3)) &
            error stop 'linked: cylinder limit'
        torus = torus_t(r0=4.0_dp, iota=0.4_dp, helix=0.3_dp, nper=3)
        do j = 1, 2
            if (j == 1) then
                call vacuum_matrix(torus, 1, m, n, 32, 60, 1.0_dp, .true., v, skew, ok)
                call vacuum_matrix(torus, 3, m(:3), n(:3), 32, 20, 1.0_dp, .true., w, skew, k)
            else
                call vacuum_matrix(torus, 1, m, n, 32, 60, 1.0_dp, .true., v, skew, ok, wall=b)
                call vacuum_matrix(torus, 3, m(:3), n(:3), 32, 20, 1.0_dp, .true., w, skew, k, &
                    wall=b)
            end if
            if (ok /= 0 .or. k /= 0) error stop 'linked: one period'
            u = 3*w
            print '(a,2es10.2)', 'linked: one against three periods, coupling to n = 0', &
                maxval(abs(v(:3, :3) - u))/maxval(abs(u)), &
                maxval(abs(v(:3, 4:)))/maxval(abs(u))
            if (maxval(abs(v(:3, :3) - u)) > 1e-6_dp*maxval(abs(u))) &
                error stop 'linked: one against three periods'
            if (maxval(abs(v(:3, 4:))) > 1e-6_dp*maxval(abs(u))) &
                error stop 'linked: families of three periods couple'
        end do
    end subroutine linked

    !> Wall read from a file: the enlarged edge of a twisted torus with three
    !> periods, its poloidal angle shifted by delta, against the factor wall.
    subroutine wall_file()
        real(dp), parameter :: b = 1.5_dp, helix = 0.3_dp, delta = 0.4_dp
        character(*), parameter :: path = 'ideal_flux_wall.txt'
        type(torus_t) :: torus
        complex(dp), allocatable :: v(:, :), w(:, :), cv(:, :), cw(:, :)
        real(dp), allocatable :: points(:, :), dv(:), dw(:)
        character(:), allocatable :: reason
        real(dp) :: skew, c, s, err
        integer :: unit, ok
        torus = torus_t(r0=4.0_dp, iota=0.4_dp, helix=helix, nper=3)
        c = b*cos(delta); s = b*sin(delta)
        open (newunit=unit, file=path, action='write')
        write (unit, '(a)') '# m n rbc zbs rbs zbc', '0 0 4 0   # major radius'
        write (unit, '(a,4es24.16)') '1 0', c, c, -s, s
        write (unit, '(a,4es24.16)') '1 1', helix*c, -helix*c, -helix*s, -helix*s
        close (unit)
        call wall_surface_read(path, 3, 40, 24, points, reason)
        if (len(reason) > 0) error stop 'wall_file: not read'
        call vacuum_matrix(torus, 3, [1, 2], [-2, 1], 40, 24, 1.0_dp, .true., w, skew, ok, &
            wall=b, conductance=0.7_dp, coupling=cw, decay=dw)
        if (ok /= 0) error stop 'wall_file: factor'
        call vacuum_matrix(torus, 3, [1, 2], [-2, 1], 40, 24, 1.0_dp, .true., v, skew, ok, &
            conductance=0.7_dp, coupling=cv, decay=dv, surface=points)
        if (ok /= 0) error stop 'wall_file: surface'
        err = maxval(abs(v - w))/maxval(abs(w))
        ! without inertia the wall currents add coupling coupling^H/decay
        cv = matmul(cv/spread(dv, 1, 2), conjg(transpose(cv)))
        cw = matmul(cw/spread(dw, 1, 2), conjg(transpose(cw)))
        print '(a,2es10.2)', 'wall_file: energy and wall currents against the factor', err, &
            maxval(abs(cv - cw))/maxval(abs(cw))
        if (err > 1e-4_dp .or. maxval(abs(cv - cw)) > 1e-4_dp*maxval(abs(cw))) &
            error stop 'wall_file: differs'
        ! a wall beside the plasma and one without R > 0
        open (newunit=unit, file=path, action='write')
        write (unit, '(a)') '0 0 12 0', '1 0 1.5 1.5'
        close (unit)
        call wall_surface_read(path, 3, 40, 24, points, reason)
        if (len(reason) > 0) error stop 'wall_file: second file not read'
        call vacuum_matrix(torus, 3, [1, 2], [-2, 1], 40, 24, 1.0_dp, .true., v, skew, ok, &
            surface=points)
        if (ok == 0) error stop 'wall_file: wall beside the plasma accepted'
        open (newunit=unit, file=path, action='write')
        write (unit, '(a)') '0 0 1 0', '1 0 1.5 1.5'
        close (unit)
        call wall_surface_read(path, 3, 40, 24, points, reason)
        if (len(reason) == 0) error stop 'wall_file: R < 0 accepted'
        open (newunit=unit, file=path)
        close (unit, status='delete')
    end subroutine wall_file

    !> Derivatives of I_2 and K_2.
    pure real(dp) function di(z)
        real(dp), intent(in) :: z
        di = (bessel_in(1, z) + bessel_in(3, z))/2
    end function di

    pure real(dp) function dk(z)
        real(dp), intent(in) :: z
        dk = -(bessel_kn(1, z) + bessel_kn(3, z))/2
    end function dk

    !> Constant coefficients of the shearless screw pinch: with K = w^2 (1/r^2 +
    !> c^2) and the line bending q^2 = (pi/(2 L))^2 on a line of half length L,
    !>   gamma (gamma + nu K) (gamma + eta K) = 4 c^4 r^2/B^2 (gamma + eta K)
    !>     - q^2 gamma,
    !> on a line where the ideal mode is stable and on one where it grows.
    subroutine damped_limit()
        real(dp), parameter :: r0 = 3.0_dp, r = 0.6_dp, wave = 4.0_dp
        real(dp), parameter :: half(2) = [1.5_dp, 6.0_dp]
        real(dp), parameter :: eta(3) = [1e-3_dp, 0.0_dp, 2e-3_dp], &
            nu(3) = [0.0_dp, 3e-3_dp, 1e-3_dp]
        type(ballooning_t) :: a
        real(dp) :: gamma, error, drive, q2, k2, rest
        integer :: i, j, ok
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=5)
        drive = 4*cyl%twist**4*r**2/(1 + (cyl%twist*r)**2)
        k2 = wave**2*(1/r**2 + cyl%twist**2)
        do j = 1, 2
            q2 = (pi/(2*half(j)*r0))**2
            do i = 1, 3
                call resistive_ballooning(cyl, r, 0.7_dp, 0.4_dp, half(j), 200, 1.0_dp, &
                    wave, eta(i), nu(i), gamma, error, ok)
                if (ok /= 0) error stop 'resistive ballooning'
                rest = gamma*(gamma + nu(i)*k2)*(gamma + eta(i)*k2) &
                    - drive*(gamma + eta(i)*k2) + q2*gamma
                print '(a,2i2,a,2es12.4)', 'damped ballooning', j, i, &
                    ': gamma, remainder', gamma, rest
                if (abs(rest) > 1e-9_dp .or. &
                    (gamma > 0) .neqv. (drive > q2 .or. eta(i) > 0)) &
                    error stop 'damped ballooning differs from its dispersion relation'
            end do
        end do
        call local_ballooning(cyl, r, 0.7_dp, 0.4_dp, half(2), 200, 1.0_dp, a, ok)
        call resistive_ballooning(cyl, r, 0.7_dp, 0.4_dp, half(2), 200, 1.0_dp, wave, &
            0.0_dp, 0.0_dp, gamma, error, ok)
        if (abs(gamma**2 - a%gamma2) > 1e-9_dp) error stop 'ideal limit of resistive ballooning'
    end subroutine damped_limit

    subroutine spectrum(m, n, ne, deg, ntheta, gam, lam, core, aligned)
        integer, intent(in) :: m(:), n(:), ne, deg, ntheta
        real(dp), intent(in) :: gam
        real(dp), allocatable, intent(out) :: lam(:)
        real(dp), intent(in), optional :: core
        logical, intent(in), optional :: aligned
        type(flux_space_t) :: space
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        real(dp), allocatable :: edges(:)
        integer :: ok, j
        edges = [(real(j, dp)/ne, j = 0, ne)]
        if (present(core)) edges = core + (1 - core)*edges
        call flux_space_init(space, edges, deg, m, n, 1, ntheta, 1, ok, aligned)
        if (ok /= 0) error stop 'space'
        call flux_assemble(space, cyl, gam, 1.0_dp, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) error stop 'assembly'
        lam = dense_spectrum(stiffness, mass)
    end subroutine spectrum

    function dense_spectrum(stiffness, mass) result(lam)
        type(csc_z_t), intent(in) :: stiffness, mass
        real(dp), allocatable :: lam(:)
        complex(dp), allocatable :: ka(:, :), ma(:, :), work(:)
        real(dp), allocatable :: rwork(:)
        integer :: j, k, nd, info
        nd = size(stiffness%col_ptr) - 1
        allocate(ka(nd, nd), ma(nd, nd))
        ka = 0; ma = 0
        do j = 1, nd
            do k = stiffness%col_ptr(j), stiffness%col_ptr(j + 1) - 1
                ka(stiffness%row_idx(k), j) = stiffness%val(k)
                ma(mass%row_idx(k), j) = mass%val(k)
            end do
        end do
        allocate(lam(nd), work(4*nd), rwork(3*nd))
        call zhegv(1, 'N', 'U', nd, ka, nd, ma, nd, lam, &
            work, size(work), rwork, info)
        if (info /= 0) error stop 'dense generalized eigensolve'
    end function dense_spectrum

    pure function unit(k) result(e)
        integer, intent(in) :: k
        real(dp) :: e(3)
        e = 0; e(k) = 1
    end function unit

    pure function cross(p, q) result(w)
        real(dp), intent(in) :: p(3), q(3)
        real(dp) :: w(3)
        w = [p(2)*q(3) - p(3)*q(2), p(3)*q(1) - p(1)*q(3), p(1)*q(2) - p(2)*q(1)]
    end function cross

    function inverse(a) result(b)
        ! Gauss-Jordan with partial pivoting, independent of the cross-product
        ! dual basis used by the leaves.
        real(dp), intent(in) :: a(3, 3)
        real(dp) :: b(3, 3), w(3, 6), row(6)
        integer :: i, k, piv
        w(:, 1:3) = a; w(:, 4:6) = 0
        do i = 1, 3
            w(i, 3 + i) = 1
        end do
        do k = 1, 3
            piv = k - 1 + maxloc(abs(w(k:3, k)), 1)
            row = w(k, :); w(k, :) = w(piv, :); w(piv, :) = row
            w(k, :) = w(k, :)/w(k, k)
            do i = 1, 3
                if (i /= k) w(i, :) = w(i, :) - w(i, k)*w(k, :)
            end do
        end do
        b = w(:, 4:6)
    end function inverse

    subroutine sort(x)
        real(dp), intent(inout) :: x(:)
        real(dp) :: v
        integer :: i, j
        do i = 2, size(x)
            v = x(i); j = i - 1
            do while (j >= 1)
                if (x(j) <= v) exit
                x(j + 1) = x(j); j = j - 1
            end do
            x(j + 1) = v
        end do
    end subroutine sort
end program test_ideal_flux
