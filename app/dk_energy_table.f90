!> Monoenergetic radial diffusion coefficients of electrons and ions along the
!! energy and the fluxes that follow, for given E_r (mono_coefficients_3d).
!! Usage: dk_energy_table NAMELIST
!!
!! &energy_table
!!   boozer_file, profile_file, minor_radius, n_theta, n_zeta, n_leg, ion_mass,
!!   ion_z, lnlambda  as in dk_ambipolar_profile
!!   er        E_r [V/m], one value per line of profile_file
!!   x_max, panels, points: Gauss-Legendre panels of x = v/v_th
!! /
!!
!! With K = x^2, Gamma = -n [L1 (n'/n - Z e E_r/T - 3 T'/(2 T)) + L2 T'/T] and the
!! kinetic energy flux Q = -n T [L2 (...) + L3 T'/T],
!! Lj = (2/sqrt(pi)) int sqrt(K) exp(-K) K^(j-1) D(K) dK. Output in SI units, r [m]:
!!   energy s r E_r K v nu_D nu* v_E D D*  with nu* = R_0 nu_D/(|iota| v),
!!     v_E = E_r/(v B_0) and D* = D over the plateau value, as in Beidler et al. (2011)
!!   sums s r E_r L1 L2 L3 Gamma(3) Q(3)   the shares of dn/dr, dT/dr and E_r
program dk_energy_table
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    use milca_dk_mono, only: mono_coefficients_t, mono_coefficients_3d, MONO_OK
    use milca_dk_collop, only: collop_deflection, eps0 => collop_eps0
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837015e-31_dp
    character(1024) :: boozer_file = '', profile_file = '', path
    real(dp) :: minor_radius = 0, x_max = 5, ion_mass = 1.67262192369e-27_dp, ion_z = 1, &
        lnlambda = 17, er(200) = 0
    integer :: n_theta = 25, n_zeta = 25, n_leg = 60, panels = 5, points = 6
    namelist /energy_table/ boozer_file, profile_file, minor_radius, n_theta, n_zeta, n_leg, &
        x_max, panels, points, ion_mass, ion_z, lnlambda, er
    type(boozer_file_t) :: eq
    type(boozer_surface_t) :: surf
    real(dp), allocatable :: b(:, :), x(:), wx(:), d(:, :), nu(:, :), node(:), weight(:)
    real(dp) :: row(7), b0, b00, a, q, ig, kappa, psi_r, phi_prime, rate, m(2), z(2), n(2), t(2), &
        dn(2), dt(2), vt(2), l(3), force(3), v, scale
    type(mono_coefficients_t) :: c
    integer :: u, io, status, i, j, k, s, line, bad
    if (command_argument_count() < 1) error stop 'usage: dk_energy_table NAMELIST'
    call get_command_argument(1, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    read (u, nml=energy_table)
    close (u)
    call load_boozer_file(trim(boozer_file), eq, status)
    if (status /= BOOZER_OK) error stop 'cannot read the Boozer file'
    a = minor_radius
    if (a <= 0) a = eq%d%a
    allocate (node(points), weight(points), x(panels*points), wx(panels*points), &
        d(panels*points, 2), nu(panels*points, 2))
    call gauss_legendre(points, node, weight)
    do k = 1, panels
        x((k - 1)*points + 1:k*points) = x_max/panels*(k - 1 + (node + 1)/2)
        wx((k - 1)*points + 1:k*points) = x_max/panels*weight/2
    end do
    m = [me, ion_mass]; z = [-1.0_dp, ion_z]
    open (newunit=u, file=trim(profile_file), status='old', action='read')
    line = 0
    do
        read (u, *, iostat=io) row
        if (io /= 0) exit
        line = line + 1
        call boozer_surface(eq, row(1)**2, surf, status)
        if (status /= BOOZER_OK) error stop 'surface outside the file'
        call dk_surface_geometry(surf, n_theta, n_zeta, b, b0, q, ig, kappa, status)
        if (status /= DKS_OK) error stop 'bad surface grid'
        b00 = surf%bmn(findloc(surf%m == 0 .and. surf%n == 0, .true., 1))
        psi_r = surf%psi_prime*2*row(1)/a
        call dk_ambipolar_electric(er(line), psi_r, q, ig, phi_prime, rate)
        n = [row(2), row(2)/ion_z]; dn = [row(3), row(3)/ion_z]
        t = [row(6), row(4)]*qe; dt = [row(7), row(5)]*qe
        vt = sqrt(2*t/m)
        bad = 0
        !$omp parallel do collapse(2) schedule(dynamic) private(v, c, status, j) reduction(+: bad)
        do s = 1, 2
            do i = 1, size(x)
                v = vt(s)*x(i)
                nu(i, s) = 0
                do j = 1, 2
                    nu(i, s) = nu(i, s) + n(j)*(z(s)*z(j)*qe**2)**2*lnlambda/(4*pi*eps0**2*m(s)**2*v**3) &
                        *collop_deflection(v*sqrt(m(j)/(2*t(j))))
                end do
                call mono_coefficients_3d(b, eq%d%nper, q, ig, kappa, nu(i, s)/v, n_leg, c, status, &
                    omega_e=rate/v)
                if (status /= MONO_OK) bad = bad + 1
                d(i, s) = (surf%g_cov*m(s)/(surf%iota*z(s)*qe*b0))**2*v**3*c%d11/psi_r**2
            end do
        end do
        !$omp end parallel do
        if (bad > 0) error stop 'monoenergetic solve'
        do s = 1, 2
            do i = 1, size(x)
                v = vt(s)*x(i)
                ! plateau of the tokamak with the same R_0 and iota
                scale = pi/4*(m(s)*v**2/(2*z(s)*qe*eq%d%R*b00))**2*eq%d%R/(v*abs(surf%iota))
                print '(a,1x,a1,10es15.7)', 'energy', merge('e', 'i', s == 1), a*row(1), er(line), x(i)**2, v, &
                    nu(i, s), eq%d%R*nu(i, s)/(abs(surf%iota)*v), er(line)/(v*b00), d(i, s), d(i, s)/scale
            end do
            do k = 1, 3
                l(k) = 4/sqrt(pi)*sum(wx*x**(2*k)*exp(-x**2)*d(:, s))
            end do
            force = [dn(s)/n(s), dt(s)/t(s), -z(s)*qe*er(line)/t(s)]
            print '(a,1x,a1,11es15.7)', 'sums', merge('e', 'i', s == 1), a*row(1), er(line), l, &
                -n(s)*[l(1)*force(1), (l(2) - 1.5_dp*l(1))*force(2), l(1)*force(3)], &
                -n(s)*t(s)*[l(2)*force(1), (l(3) - 1.5_dp*l(2))*force(2), l(2)*force(3)]
        end do
        flush (6)
    end do
end program dk_energy_table
