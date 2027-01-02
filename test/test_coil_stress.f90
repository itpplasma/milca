module stress_cases
    !! Coil stresses against textbook solutions and integration of the equations, D-shaped coils
    !! and inductances against geometry and tables (docs/coil-stress.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coil_stress
    use milca_coils_3d, only: coil_mu0
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAILED '//what
        error stop 1
    end subroutine check

    !> Rotating long tube with free ends (Timoshenko and Goodier, Theory of Elasticity, section 32),
    !! here split into two layers of the same material
    subroutine tube
        type(layered_cylinder_t) :: c
        real(dp) :: s(3, 2, 2), strain, q, nu, a, b, r, radial, hoop
        integer :: status, i, k
        a = 1.0_dp; b = 2.5_dp; nu = 0.3_dp; q = 4.0e7_dp
        allocate (c%r(3), source=[a, 1.6_dp, b])
        allocate (c%plane(2), c%axial(2), source=2.0e11_dp)
        allocate (c%nu(2), source=nu)
        allocate (c%load(3, 2), source=0.0_dp)
        c%load(2, :) = q
        call layered_cylinder(c, s, strain, status)
        call check(status == 0, 'solution')
        do i = 1, 2
            do k = 1, 2
                r = c%r(i + k - 1)
                radial = q*(3 - 2*nu)/(8*(1 - nu))*(a**2 + b**2 - (a*b/r)**2 - r**2)
                hoop = q/(8*(1 - nu))*((3 - 2*nu)*(a**2 + b**2 + (a*b/r)**2) - (1 + 2*nu)*r**2)
                print '(a, f5.2, a, 2es12.4, a, 2es12.4)', 'r', r, ' radial, hoop', s(1:2, k, i), ' textbook', radial, hoop
                call check(abs(s(1, k, i) - radial) < 1e-9_dp*q .and. abs(s(2, k, i) - hoop) < 1e-9_dp*q, 'rotating tube')
            end do
        end do
        ! Free ends: the strain is the contraction by the mean stress in the plane
        call check(abs(strain*2e11_dp + nu*q*(a**2 + b**2)/2) < 1e-9_dp*q, 'contraction of the tube')
    end subroutine tube

    subroutine toroidal_coil(c)
        type(layered_cylinder_t), intent(out) :: c
        real(dp) :: j
        allocate (c%r(4), source=[2.17_dp, 2.40_dp, 2.99_dp, 3.09_dp])
        allocate (c%plane(3), source=[2.05e11_dp, 0.9e11_dp, 2.05e11_dp])
        allocate (c%axial(3), source=[2.05e11_dp, 1.3e11_dp, 1.9e11_dp])
        allocate (c%nu(3), source=[0.3_dp, 0.25_dp, 0.3_dp])
        allocate (c%load(3, 3), source=0.0_dp)
        j = 1.643e8_dp/(pi*(c%r(3)**2 - c%r(2)**2))
        c%load(:, 2) = toroidal_load(j, c%r(2), 0.0_dp)
        c%force = 1.8e9_dp
    end subroutine toroidal_coil

    !> Three unlike layers against the integration of the two equations for displacement and radial
    !! stress from the inner surface, with the compliances inverted in every step
    subroutine layers
        type(layered_cylinder_t) :: c, up, down, d
        real(dp) :: s(3, 2, 3), ds(3, 2, 3), su(3, 2, 3), sd(3, 2, 3), strain, x, y1(3), y2(3), y(3), &
            part, h, hoop
        integer :: status, k
        call toroidal_coil(c)
        call layered_cylinder(c, s, strain, status)
        call check(status == 0, 'solution')
        y1 = shoot(0.0_dp, hoop); y2 = shoot(-1.0e-3_dp, hoop)
        part = -y1(2)/(y2(2) - y1(2))
        y = shoot(-1.0e-3_dp*part, hoop)
        print '(a, 3es14.6)', 'hoop stress nose, outer surface, axial force', s(2, 1, 1), s(2, 2, 3), c%force
        print '(a, 3es14.6)', 'integrated                                  ', first_hoop(-1.0e-3_dp*part), hoop, y(3)
        call check(abs(hoop/s(2, 2, 3) - 1) < 1e-6_dp, 'hoop stress outside')
        call check(abs(first_hoop(-1.0e-3_dp*part)/s(2, 1, 1) - 1) < 1e-6_dp, 'hoop stress inside')
        call check(abs(y(3)/c%force - 1) < 1e-6_dp, 'axial force')
        call check(abs(s(1, 1, 1)) + abs(s(1, 2, 3)) < 1.0_dp, 'free surfaces')
        ! Derivative along a change of all inputs
        h = 1e-5_dp; d = c; up = c; down = c
        d%r = [0.3_dp, -0.2_dp, 0.5_dp, 0.1_dp]*c%r
        d%plane = [0.1_dp, 0.7_dp, -0.4_dp]*c%plane; d%axial = [-0.3_dp, 0.5_dp, 0.2_dp]*c%axial
        d%nu = [0.1_dp, -0.2_dp, 0.3_dp]*c%nu; d%load = 0.6_dp*c%load; d%force = -0.8_dp*c%force
        call layered_cylinder(c, s, strain, status, d, ds)
        call step(up, h); call step(down, -h)
        call layered_cylinder(up, su, x, status); call layered_cylinder(down, sd, x, status)
        do k = 1, 3
            call check(all(abs(ds(:, :, k) - (su(:, :, k) - sd(:, :, k))/(2*h)) < 1e-6_dp*maxval(abs(ds))), &
                'derivative of the stresses')
        end do
    contains
        subroutine step(e, by)
            type(layered_cylinder_t), intent(inout) :: e
            real(dp), intent(in) :: by
            e%r = c%r + by*d%r; e%plane = c%plane + by*d%plane; e%axial = c%axial + by*d%axial
            e%nu = c%nu + by*d%nu; e%load = c%load + by*d%load; e%force = c%force + by*d%force
        end subroutine step

        !> Stresses from strains by the compliance of layer l, Cramer's rule
        subroutine stresses(l, r, u, sr, du, st, sz)
            integer, intent(in) :: l
            real(dp), intent(in) :: r, u, sr
            real(dp), intent(out) :: du, st, sz
            real(dp) :: a, bb, e, f, det
            ! hoop strain u/r = (st - nu sr)/Ep - nu sz/Ez, axial strain = sz/Ez - nu (sr + st)/Ez
            a = 1/c%plane(l); bb = -c%nu(l)/c%axial(l); e = u/r + c%nu(l)*sr/c%plane(l)
            f = strain + c%nu(l)*sr/c%axial(l)
            det = a/c%axial(l) - bb**2
            st = (e/c%axial(l) - bb*f)/det
            sz = (a*f - bb*e)/det
            du = (sr - c%nu(l)*st)/c%plane(l) + bb*sz
        end subroutine stresses

        real(dp) function first_hoop(u) result(st)
            real(dp), intent(in) :: u
            real(dp) :: du, sz
            call stresses(1, c%r(1), u, 0.0_dp, du, st, sz)
        end function first_hoop

        !> Displacement, radial stress and axial force at the outer surface
        function shoot(u0, st) result(yy)
            real(dp), intent(in) :: u0
            real(dp), intent(out) :: st
            real(dp) :: yy(3), k1(3), k2(3), k3(3), k4(3), dr, r, du, sz
            integer :: l, i
            integer, parameter :: steps = 200
            yy = [u0, 0.0_dp, 0.0_dp]
            do l = 1, 3
                dr = (c%r(l + 1) - c%r(l))/steps
                do i = 0, steps - 1
                    r = c%r(l) + i*dr
                    k1 = rate(l, r, yy); k2 = rate(l, r + dr/2, yy + dr/2*k1)
                    k3 = rate(l, r + dr/2, yy + dr/2*k2); k4 = rate(l, r + dr, yy + dr*k3)
                    yy = yy + dr/6*(k1 + 2*k2 + 2*k3 + k4)
                end do
            end do
            call stresses(3, c%r(4), yy(1), yy(2), du, st, sz)
        end function shoot

        function rate(l, r, yy) result(dy)
            integer, intent(in) :: l
            real(dp), intent(in) :: r, yy(3)
            real(dp) :: dy(3), st, sz
            call stresses(l, r, yy(1), yy(2), dy(1), st, sz)
            dy(2) = -(yy(2) - st)/r - c%load(1, l) - c%load(2, l)*r - c%load(3, l)/r
            dy(3) = 2*pi*r*sz
        end function rate
    end subroutine layers

    !> Loads: the smeared field of the coils and the field of a solenoid push with B^2/2 mu0
    subroutine loads
        real(dp) :: load(3), r1, r2, j, total, pressure, r, sum_(2)
        integer :: i
        integer, parameter :: n = 20000
        r1 = 2.4_dp; r2 = 3.0_dp; j = 1.6e7_dp
        load = toroidal_load(j, r1, 0.0_dp)
        sum_ = 0
        do i = 1, n
            r = r1 + (r2 - r1)*(i - 0.5_dp)/n
            sum_(1) = sum_(1) + (load(2)*r + load(3)/r)*r**2*(r2 - r1)/n
            sum_(2) = sum_(2) + (r2 - r1)/n*dot_product(solenoid_load(13.0_dp, r1, r2), [1.0_dp, r, 1/r])
        end do
        ! Torque-free balance: integral of f r^2 is r^2 B^2/2 mu0 at the outer side
        total = coil_mu0*j*(r2**2 - r1**2)/(2*r2)
        pressure = -r2**2*total**2/(2*coil_mu0)
        print '(a, 2es14.6)', 'legs', sum_(1), pressure
        call check(abs(sum_(1)/pressure - 1) < 1e-7_dp, 'load of the legs')
        call check(abs(sum_(2)*2*coil_mu0/13.0_dp**2 - 1) < 1e-7_dp, 'load of a solenoid')
        ! Hoop force of the vault from the forces between separate legs, whose difference from the
        ! smeared field falls as 1/n^2
        do i = 1, 2
            total = -wedges(18*4**(i - 1), r1, r2, 1.6e8_dp)
            pressure = hoop_force(toroidal_load(1.6e8_dp/(pi*(r2**2 - r1**2)), r1, 0.0_dp), r1, r2)
            print '(a, i3, 2es14.6)', 'hoop force, legs', 18*4**(i - 1), total, pressure
            call check(abs(total/pressure - 1) < 0.02_dp/16**(i - 1), 'hoop force of the vault')
        end do
    end subroutine loads

    !> Hoop force per length of n wedged legs between r1 and r2 with the whole current, from the
    !! attraction of their lines of current. Packs fill 85 % of the circumference
    real(dp) function wedges(n, r1, r2, current) result(force)
        integer, intent(in) :: n
        real(dp), intent(in) :: r1, r2, current
        integer, parameter :: m = 24
        real(dp) :: x(2, m*m), y(2), part(m*m), d(2), r, a
        integer :: i, k, c
        do i = 1, m
            do k = 1, m
                r = r1 + (r2 - r1)*(i - 0.5_dp)/m; a = 0.85_dp*2*pi/n*((k - 0.5_dp)/m - 0.5_dp)
                x(:, (i - 1)*m + k) = r*[cos(a), sin(a)]; part((i - 1)*m + k) = r
            end do
        end do
        part = part/sum(part)*current/n
        force = 0
        do c = 1, n - 1
            a = 2*pi*c/n
            do i = 1, m*m
                y = [cos(a)*x(1, i) - sin(a)*x(2, i), sin(a)*x(1, i) + cos(a)*x(2, i)]
                do k = 1, m*m
                    d = y - x(:, k)
                    force = force - coil_mu0/(2*pi)*part(i)*part(k)*d(1)/dot_product(d, d)
                end do
            end do
        end do
        ! n radial forces F on a ring hold the hoop force n F/2 pi
        force = force*n/(2*pi)
    end function wedges

    !> Shape without bending: height and area by integration of the curve, tension of both legs
    !! equal to the force that opens the torus
    subroutine shape
        type(d_coil_t) :: c, up, down
        real(dp) :: k, r0, z, a, h, area, length, top, r, before, x(3)
        integer :: i
        integer, parameter :: n = 100000
        call d_coil(2.7_dp, 10.6_dp, 32.86_dp, c)
        k = log(10.6_dp/2.7_dp)/2; r0 = sqrt(2.7_dp*10.6_dp)
        z = 0; area = 0; length = 0; top = 0; h = pi/n
        do i = 1, n
            a = (i - 0.5_dp)*h; r = r0*exp(k*cos(a)); before = z
            z = z + h*r*k*cos(a)
            area = area + 2*(z + before)/2*h*k*sin(a)
            length = length + 2*h*r*k
            top = max(top, z)
        end do
        print '(a, 4es14.6)', 'leg, height, length, energy', c%leg, c%height, c%length, c%energy
        print '(a, 4es14.6)', 'integrated                 ', z, top, length + 2*z, pi*32.86_dp**2/coil_mu0*area
        call check(abs(c%leg/z - 1) < 1e-8_dp .and. abs(c%height/top - 1) < 1e-8_dp, 'height')
        call check(abs(c%length/(length + 2*z) - 1) < 1e-8_dp, 'length')
        call check(abs(c%energy/(pi*32.86_dp**2/coil_mu0*area) - 1) < 1e-8_dp, 'energy')
        ! Tension of one leg: current times half of the field times radius of curvature k r
        call check(abs(c%force/(2*(2*pi*32.86_dp/coil_mu0)*(32.86_dp/2)*k) - 1) < 1e-12_dp, 'force')
        x = [2.7_dp, 10.6_dp, 32.86_dp]
        do i = 1, 3
            call d_coil(x(1) + merge(1e-5_dp, 0.0_dp, i == 1), x(2) + merge(1e-5_dp, 0.0_dp, i == 2), &
                x(3) + merge(1e-5_dp, 0.0_dp, i == 3), up)
            call d_coil(x(1) - merge(1e-5_dp, 0.0_dp, i == 1), x(2) - merge(1e-5_dp, 0.0_dp, i == 2), &
                x(3) - merge(1e-5_dp, 0.0_dp, i == 3), down)
            call check(abs(c%denergy(i)/((up%energy - down%energy)/2e-5_dp) - 1) < 1e-7_dp, 'derivative of the energy')
            call check(abs(c%dforce(i)/((up%force - down%force)/2e-5_dp) - 1) < 1e-7_dp, 'derivative of the force')
        end do
    end subroutine shape

    !> Ring with a rectangular section: inductance mu0 R (ln(8 R/g) - 2) with the geometric mean
    !! distance g = 0.2235 (a + b) of the section from itself (Grover, Inductance Calculations)
    subroutine ring
        real(dp) :: x(3, 128), energy, inductance, a, error, deviation, section(2), distance
        integer :: i, k
        do i = 1, 64
            a = 2*pi*(i - 1)/64
            x(:, i) = [cos(a), sin(a), 0.0_dp]
        end do
        x(:, 65:) = x(:, :64)
        call line_energy(x(:, :64), [1, 65], [1.0_dp], 0.04_dp, 0.06_dp, energy)
        inductance = coil_mu0*(log(8/(0.2235_dp*0.1_dp)) - 2)
        print '(a, 2es14.6)', 'inductance of a ring', 2*energy, inductance
        ! The constant 0.2235 holds within 0.2 % for any ratio of the sides, the curvature adds (a/R)^2
        call check(abs(2*energy/inductance - 1) < 1.5e-3_dp, 'inductance of a ring')
        ! Two thick rings on one axis against circles over their sections. The stated error holds and is not wide
        do k = 1, 5
            section = [0.2_dp, 0.3_dp]; if (mod(k, 2) == 0) section = section/2
            ! A tall section has the less exact own energy
            if (k == 5) section = [0.1_dp, 0.3_dp]
            distance = merge(0.5_dp, 20.0_dp, k == 3 .or. k == 4)
            x(3, 65:) = distance
            call line_energy(x, [1, 65, 129], [1.0_dp, 1.0_dp], section(1), section(2), energy, error)
            inductance = (4*bundle(section, distance, 20) - bundle(section, distance, 10))/3
            deviation = 2*energy/inductance - 1
            print '(a, 2f6.3, a, f5.1, 3es12.4)', 'rings of', section, ' at', distance, inductance, deviation, error
            call check(abs(deviation) < error .and. error < 0.1_dp*maxval(section)**2, 'stated error of two rings')
        end do
    contains
        !> Twice the energy of two rings of radius 1 m at the distance along the axis, m x m circles in each
        real(dp) function bundle(sides, apart, m) result(l)
            real(dp), intent(in) :: sides(2), apart
            integer, intent(in) :: m
            real(dp) :: r(m*m), z(m*m)
            integer :: p, q
            do p = 1, m
                do q = 1, m
                    r((p - 1)*m + q) = 1 + sides(1)*((p - 0.5_dp)/m - 0.5_dp)
                    z((p - 1)*m + q) = sides(2)*((q - 0.5_dp)/m - 0.5_dp)
                end do
            end do
            l = 0
            do p = 1, m*m
                do q = 1, m*m
                    l = l + 2*mutual(r(p), r(q), z(p) - z(q) + apart)
                    if (p /= q) l = l + 2*mutual(r(p), r(q), z(p) - z(q))
                end do
                l = l + 2*coil_mu0*r(p)*(log(8*r(p)/(0.2235_dp*sum(sides)/m)) - 2)
            end do
            l = l/real(m, dp)**4
        end function bundle

        !> Maxwell's formula, complete elliptic integrals by the arithmetic-geometric mean
        real(dp) function mutual(r1, r2, z)
            real(dp), intent(in) :: r1, r2, z
            real(dp) :: m, u, v, next, total, first
            integer :: i_
            m = 4*r1*r2/((r1 + r2)**2 + z**2)
            u = 1; v = sqrt(1 - m); total = m/2
            do i_ = 0, 20
                total = total + 2.0_dp**i_*((u - v)/2)**2
                next = (u + v)/2; v = sqrt(u*v); u = next
                if (abs(u - v) < 1e-15_dp) exit
            end do
            first = pi/(2*u)
            mutual = coil_mu0*sqrt(r1*r2)*((2/sqrt(m) - sqrt(m))*first - 2/sqrt(m)*first*(1 - total))
        end function mutual
    end subroutine ring
end module stress_cases

program test_coil_stress
    use stress_cases
    implicit none
    character(16) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('tube'); call tube
    case ('layers'); call layers
    case ('loads'); call loads
    case ('shape'); call shape
    case ('ring'); call ring
    case default; error stop 'case'
    end select
end program test_coil_stress
