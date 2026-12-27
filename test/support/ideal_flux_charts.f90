module ideal_flux_charts
    ! Analytic test equilibria for milca_ideal_flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: cylinder_t, relabeled_t, rippled_t, twisted_t, slid_t, torus_t, circle_t
    !> Straight periodic cylinder x = (a rho cos t, a rho sin t, R0 zeta).
    type, extends(flux_equilibrium_t) :: cylinder_t
        real(dp) :: a = 1, r0 = 1
        integer :: profile = 1
        !> Profile 4: force-free field Bz = J0(alpha r), Btheta = J1(alpha r).
        real(dp) :: alpha = 3.8_dp
        !> Profile 5: Bz = 1, Btheta = twist r, p' = -2 twist^2 r, no shear.
        real(dp) :: twist = 0.5_dp
        !> Profile 6: Btheta = twist r, Bz^2 = 1 - 2 twist^2 r^2, no pressure.
        !> Profile 7: Btheta = r/(1 + r^2), p = slope (a^2 - r^2)/2 and
        !> Bz^2 = 9 - 2 p + 1/(1 + r^2)^2, a peaked current with pressure.
        real(dp) :: slope = 0
        !> Profile 8: Bz = 1, q = safety(1) (1 + (r/safety(2))^2), p at the edge zero.
        real(dp) :: safety(2) = 1
        !> Relative conductivity conductivity(0) + conductivity(1) rho^2.
        real(dp) :: conductivity(0:1) = [1, 0]
        !> Angular velocity along zeta: rotation(0) + rotation(1) rho^2.
        real(dp) :: rotation(0:1) = 0
    contains
        procedure :: evaluate => cylinder
    end type cylinder_t
    !> The same cylinder in the angle theta with phi = theta + k rho^2 sin theta
    !> the geometric angle: lambda = k rho^2 sin theta.
    type, extends(cylinder_t) :: relabeled_t
        real(dp) :: k = 0.5_dp
    contains
        procedure :: evaluate => relabeled
    end type relabeled_t
    !> The same cylinder in a helically twisted angle theta with geometric
    !> angle phi = theta + k rho^2 sin(theta - nper zeta): lambda = k rho^2
    !> sin(theta - nper zeta), a 3D chart with nper field periods.
    type, extends(cylinder_t) :: twisted_t
        real(dp) :: k = 0.3_dp
        integer :: nper = 2
    contains
        procedure :: evaluate => twisted
    end type twisted_t
    !> The cylinder (profile 1 or 3) in a toroidal angle zeta with geometric angle
    !> zeta + g, g = k rho sin(theta - nper zeta): lambda = -iota g. Its
    !> Boozer and Hamada angles are the geometric ones, nu = g.
    type, extends(cylinder_t) :: slid_t
        real(dp) :: k = 0.2_dp
        integer :: nper = 2
    contains
        procedure :: evaluate => slid
    end type slid_t
    !> A chart with two field periods, R = 3 + rho cos t + 0.15 rho cos(t - 2z),
    !> Z = rho sin t - 0.15 rho sin(t - 2z), phi = z; not an equilibrium.
    type, extends(flux_equilibrium_t) :: rippled_t
    contains
        procedure :: evaluate => rippled
    end type rippled_t
    !> Edge of a torus of circular section with the straight field lines
    !> B^theta/B^zeta = iota, for the vacuum only: no equilibrium and no second
    !> derivatives. Section shape and phase of theta rotate nper times.
    type, extends(flux_equilibrium_t) :: torus_t
        real(dp) :: r0 = 3, iota = 0.4_dp, helix = 0
        integer :: nper = 1
    contains
        procedure :: evaluate => torus
    end type torus_t
    !> Torus R = major + rho cos(theta) with |B| = 1 + tilt rho cos(theta) for iota = 0 and a
    !> right-handed (side = 1) or left-handed chart: no equilibrium and no second derivatives.
    type, extends(flux_equilibrium_t) :: circle_t
        real(dp) :: major = 0, tilt = 0, iota = 0, side = 1
    contains
        procedure :: evaluate => circle
    end type circle_t
contains
    subroutine circle(self, rho, theta, zeta, point)
        class(circle_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r, t
        t = self%side*theta; r = self%major + rho*cos(t)
        point%x = [r*cos(zeta), r*sin(zeta), -rho*sin(t)]
        point%xu(:, 1) = [cos(t)*cos(zeta), cos(t)*sin(zeta), -sin(t)]
        point%xu(:, 2) = -self%side*rho*[sin(t)*cos(zeta), sin(t)*sin(zeta), cos(t)]
        point%xu(:, 3) = r*[-sin(zeta), cos(zeta), 0.0_dp]
        point%psi1 = self%side*rho; point%iota = self%side*self%iota
        point%lam(1) = self%tilt*rho*cos(t)
    end subroutine circle

    subroutine torus(self, rho, theta, zeta, point)
        class(torus_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: c, s, r, z, a, d(2, 3)
        a = theta - self%nper*zeta; c = cos(zeta); s = sin(zeta)
        r = self%r0 + rho*(cos(theta) + self%helix*cos(a))
        z = rho*(sin(theta) - self%helix*sin(a))
        d(:, 1) = [r - self%r0, z]/rho
        d(:, 2) = rho*[-sin(theta) - self%helix*sin(a), cos(theta) - self%helix*cos(a)]
        d(:, 3) = rho*self%helix*self%nper*[sin(a), cos(a)]
        point%x = [r*c, r*s, z]
        point%xu(:, 1) = [d(1, 1)*c, d(1, 1)*s, d(2, 1)]
        point%xu(:, 2) = [d(1, 2)*c, d(1, 2)*s, d(2, 2)]
        point%xu(:, 3) = [d(1, 3)*c - r*s, d(1, 3)*s + r*c, d(2, 3)]
        point%psi1 = rho; point%psi2 = 1; point%iota = self%iota
    end subroutine torus

    subroutine cylinder(self, rho, theta, zeta, point)
        class(cylinder_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r, bz, bzp, bt, p, pp, c, s, cyl_a, cyl_r0
        cyl_a = self%a; cyl_r0 = self%r0
        r = cyl_a*rho; c = cos(theta + 0*zeta); s = sin(theta)
        if (self%profile == 1) then
            bz = sqrt(0.25_dp + r*r); bzp = r/bz
            p = 1.5_dp*(cyl_a**2 - r*r); pp = -3*r
        else if (self%profile == 3) then
            ! Uniform current without pressure: Btheta = r, Bz^2 = 9 - 2 r^2.
            bz = sqrt(9 - 2*r*r); bzp = -2*r/bz
            p = 0; pp = 0
        else if (self%profile == 4) then
            bz = bessel_j0(self%alpha*r); bzp = -self%alpha*bessel_j1(self%alpha*r)
            p = 0; pp = 0
        else if (self%profile == 5) then
            bz = 1; bzp = 0
            p = self%twist**2*(cyl_a**2 - r*r); pp = -2*self%twist**2*r
        else if (self%profile == 6) then
            bz = sqrt(1 - 2*(self%twist*r)**2); bzp = -2*self%twist**2*r/bz
            p = 0; pp = 0
        else if (self%profile == 7) then
            p = self%slope*(cyl_a**2 - r*r)/2; pp = -self%slope*r
            bz = sqrt(9 - 2*p + 1/(1 + r*r)**2); bzp = (-pp - 2*r/(1 + r*r)**3)/bz
        else if (self%profile == 8) then
            associate (q0 => self%safety(1), width => self%safety(2))
                bz = 1; bzp = 0
                p = (width/(cyl_r0*q0))**2/2*(1/(1 + (r/width)**2)**2 - 1/(1 + (cyl_a/width)**2)**2)
                pp = -2*r/(cyl_r0*q0)**2/(1 + (r/width)**2)**3
            end associate
        else
            bz = 1; bzp = 0; p = 0.3_dp; pp = 0
        end if
        point%xu(:, 1) = [cyl_a*c, cyl_a*s, 0.0_dp]
        point%xu(:, 2) = [-r*s, r*c, 0.0_dp]
        point%xu(:, 3) = [0.0_dp, 0.0_dp, cyl_r0]
        point%xuu = 0
        point%xuu(:, 1, 2) = [-cyl_a*s, cyl_a*c, 0.0_dp]
        point%xuu(:, 2, 1) = point%xuu(:, 1, 2)
        point%xuu(:, 2, 2) = [-r*c, -r*s, 0.0_dp]
        ! psi' = a r Bz, iota = R0 Btheta/(r Bz) in rho; zeta = z/R0.
        point%psi1 = cyl_a*r*bz
        point%psi2 = cyl_a**2*(bz + r*bzp)
        if (self%profile == 4) then
            bt = bessel_j1(self%alpha*r)
            point%iota = cyl_r0*bt/(r*bz)
            point%iota1 = cyl_a*cyl_r0*((self%alpha*bz - 2*bt/r)/(r*bz) &
                - bt*bzp/(r*bz**2))
        else if (self%profile == 5) then
            point%iota = cyl_r0*self%twist; point%iota1 = 0
        else if (self%profile == 6) then
            point%iota = cyl_r0*self%twist/bz
            point%iota1 = -cyl_a*cyl_r0*self%twist*bzp/bz**2
        else if (self%profile == 7) then
            point%iota = cyl_r0/(bz*(1 + r*r))
            point%iota1 = -cyl_a*point%iota*(bzp/bz + 2*r/(1 + r*r))
        else if (self%profile == 8) then
            point%iota = 1/(self%safety(1)*(1 + (r/self%safety(2))**2))
            point%iota1 = -cyl_a*point%iota**2*self%safety(1)*2*r/self%safety(2)**2
        else if (self%profile /= 2) then
            point%iota = cyl_r0/bz
            point%iota1 = -cyl_a*cyl_r0*bzp/bz**2
        else
            point%iota = 0; point%iota1 = 0
        end if
        point%lam = 0
        point%p = p; point%pp = cyl_a*pp; point%density = 1
        point%conductivity = self%conductivity(0) + self%conductivity(1)*rho**2
        point%rotation = [self%rotation(0) + self%rotation(1)*rho**2, &
            2*self%rotation(1)*rho, 2*self%rotation(1)]
    end subroutine cylinder

    subroutine relabeled(self, rho, theta, zeta, point)
        class(relabeled_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: phi, fr, ft, frr, frt, ftt, xr(3), xf(3), xrf(3), xff(3)
        phi = theta + self%k*rho**2*sin(theta)
        fr = 2*self%k*rho*sin(theta); ft = 1 + self%k*rho**2*cos(theta)
        frr = 2*self%k*sin(theta); frt = 2*self%k*rho*cos(theta)
        ftt = -self%k*rho**2*sin(theta)
        call cylinder(self, rho, phi, zeta, point)
        xr = point%xu(:, 1); xf = point%xu(:, 2)
        xrf = point%xuu(:, 1, 2); xff = point%xuu(:, 2, 2)
        point%xu(:, 1) = xr + xf*fr
        point%xu(:, 2) = xf*ft
        point%xuu(:, 1, 1) = 2*xrf*fr + xff*fr**2 + xf*frr
        point%xuu(:, 1, 2) = xrf*ft + xff*fr*ft + xf*frt
        point%xuu(:, 2, 1) = point%xuu(:, 1, 2)
        point%xuu(:, 2, 2) = xff*ft**2 + xf*ftt
        point%lam = 0
        point%lam(1) = self%k*rho**2*cos(theta)
        point%lam(3) = 2*self%k*rho*cos(theta)
        point%lam(4) = -self%k*rho**2*sin(theta)
    end subroutine relabeled

    subroutine twisted(self, rho, theta, zeta, point)
        class(twisted_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: phi, f(3), ff(3, 3), xr(3), xf(3), xrf(3), xff(3), xz(3), sn, c
        integer :: u, v
        sn = sin(theta - self%nper*zeta); c = cos(theta - self%nper*zeta)
        phi = theta + self%k*rho**2*sn
        ! phi_u and phi_uv in (rho, theta, zeta).
        f = [2*self%k*rho*sn, 1 + self%k*rho**2*c, -self%nper*self%k*rho**2*c]
        ff(1, :) = [2*self%k*sn, 2*self%k*rho*c, -2*self%nper*self%k*rho*c]
        ff(2, :) = [2*self%k*rho*c, -self%k*rho**2*sn, self%nper*self%k*rho**2*sn]
        ff(3, :) = [-2*self%nper*self%k*rho*c, self%nper*self%k*rho**2*sn, &
            -self%nper**2*self%k*rho**2*sn]
        call cylinder(self, rho, phi, zeta, point)
        xr = point%xu(:, 1); xf = point%xu(:, 2); xz = point%xu(:, 3)
        xrf = point%xuu(:, 1, 2); xff = point%xuu(:, 2, 2)
        point%xu(:, 1) = xr + xf*f(1)
        point%xu(:, 2) = xf*f(2)
        point%xu(:, 3) = xz + xf*f(3)
        do v = 1, 3
            do u = 1, 3
                point%xuu(:, u, v) = xff*f(u)*f(v) + xf*ff(u, v)
                if (u == 1) point%xuu(:, u, v) = point%xuu(:, u, v) + xrf*f(v)
                if (v == 1) point%xuu(:, u, v) = point%xuu(:, u, v) + xrf*f(u)
            end do
        end do
        ! lambda_theta, lambda_zeta; d_rho, d_theta, d_zeta of lambda_theta;
        ! d_rho, d_zeta of lambda_zeta.
        point%lam = [self%k*rho**2*c, -self%nper*self%k*rho**2*c, 2*self%k*rho*c, &
            -self%k*rho**2*sn, self%nper*self%k*rho**2*sn, &
            -2*self%nper*self%k*rho*c, -self%nper**2*self%k*rho**2*sn]
        point%lam0 = [self%k*rho**2*sn, 2*self%k*rho*sn, 2*self%k*sn]
    end subroutine twisted

    subroutine slid(self, rho, theta, zeta, point)
        class(slid_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: g, gu(3), guu(3, 3), xz(3), sn, c, kk, io, io1, io2, r, bz, bzp, &
            bzpp
        integer :: u, v, nn
        kk = self%k; nn = self%nper
        sn = sin(theta - nn*zeta); c = cos(theta - nn*zeta)
        g = kk*rho*sn
        gu = [kk*sn, kk*rho*c, -nn*kk*rho*c]
        guu(1, :) = [0.0_dp, kk*c, -nn*kk*c]
        guu(2, :) = [kk*c, -kk*rho*sn, nn*kk*rho*sn]
        guu(3, :) = [-nn*kk*c, nn*kk*rho*sn, -nn**2*kk*rho*sn]
        call cylinder(self, rho, theta, zeta + g, point)
        xz = point%xu(:, 3)
        point%xu(:, 1) = point%xu(:, 1) + xz*gu(1)
        point%xu(:, 2) = point%xu(:, 2) + xz*gu(2)
        point%xu(:, 3) = xz*(1 + gu(3))
        do v = 1, 3
            do u = 1, 3
                point%xuu(:, u, v) = point%xuu(:, u, v) + xz*guu(u, v)
            end do
        end do
        ! iota = R0/Bz: iota'' = -a^2 R0 (Bz''/Bz^2 - 2 Bz'^2/Bz^3).
        r = self%a*rho
        if (self%profile == 3) then
            bz = sqrt(9 - 2*r*r); bzp = -2*r/bz; bzpp = -2/bz - 4*r*r/bz**3
        else
            bz = sqrt(0.25_dp + r*r); bzp = r/bz; bzpp = 1/bz - r*r/bz**3
        end if
        io = point%iota; io1 = point%iota1
        io2 = -self%a**2*self%r0*(bzpp/bz**2 - 2*bzp**2/bz**3)
        point%lam = -[io*gu(2), io*gu(3), io1*gu(2) + io*guu(2, 1), io*guu(2, 2), &
            io*guu(2, 3), io1*gu(3) + io*guu(3, 1), io*guu(3, 3)]
        point%lam0 = -[io*g, io1*g + io*gu(1), io2*g + 2*io1*gu(1) + io*guu(1, 1)]
    end subroutine slid

    subroutine rippled(self, rho, theta, zeta, point)
        class(rippled_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp), parameter :: r0 = 3, d = 0.15_dp
        real(dp) :: c, s, c2, s2, big, rr(3), zz(3), rz(3, 3), zzz(3, 3), e(3), &
            ep(3)
        integer :: i, j
        c = cos(theta); s = sin(theta)
        c2 = cos(theta - 2*zeta); s2 = sin(theta - 2*zeta)
        rr = [c + d*c2, -rho*s - d*rho*s2, 2*d*rho*s2]
        zz = [s - d*s2, rho*c - d*rho*c2, 2*d*rho*c2]
        rz = 0; zzz = 0
        rz(1, 2) = -s - d*s2; rz(1, 3) = 2*d*s2
        rz(2, 2) = -rho*c - d*rho*c2; rz(2, 3) = 2*d*rho*c2; rz(3, 3) = -4*d*rho*c2
        zzz(1, 2) = c - d*c2; zzz(1, 3) = 2*d*c2
        zzz(2, 2) = -rho*s + d*rho*s2; zzz(2, 3) = -2*d*rho*s2; zzz(3, 3) = 4*d*rho*s2
        do j = 1, 3
            do i = 1, j - 1
                rz(j, i) = rz(i, j); zzz(j, i) = zzz(i, j)
            end do
        end do
        big = r0 + rho*c + d*rho*c2
        e = [cos(zeta), sin(zeta), 0.0_dp]; ep = [-sin(zeta), cos(zeta), 0.0_dp]
        point%x = big*e + [0.0_dp, 0.0_dp, rho*s - d*rho*s2]
        do i = 1, 3
            point%xu(:, i) = rr(i)*e + [0.0_dp, 0.0_dp, zz(i)]
        end do
        point%xu(:, 3) = point%xu(:, 3) + big*ep
        do j = 1, 3
            do i = 1, 3
                point%xuu(:, i, j) = rz(i, j)*e + [0.0_dp, 0.0_dp, zzz(i, j)]
                if (i == 3) point%xuu(:, i, j) = point%xuu(:, i, j) + rr(j)*ep
                if (j == 3) point%xuu(:, i, j) = point%xuu(:, i, j) + rr(i)*ep
                if (i == 3 .and. j == 3) point%xuu(:, i, j) = point%xuu(:, i, j) &
                    - big*e
            end do
        end do
        point%psi1 = 1.3_dp*rho; point%psi2 = 1.3_dp
        point%iota = 0.4_dp + 0.3_dp*rho**2; point%iota1 = 0.6_dp*rho
        point%lam = 0
        point%p = 0.1_dp*(1 - rho**2); point%pp = -0.2_dp*rho; point%density = 1
    end subroutine rippled
end module ideal_flux_charts
