module milca_ec_bernstein
    ! Electron Bernstein waves behind the conversion at the cut-off (docs/cyclotron-wave-conversion.md):
    ! electrostatic dispersion relation of a Maxwellian in all orders of the Larmor radius, its rays
    ! and absorption, and the start of a ray from an O mode ray that reaches the cut-off. A ray has
    ! the type and the state of milca_ec_waves, so that the deposition is the same.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_ode, only: ode_problem_t, ode_workspace_t, ode_solution_t, ode_integrate
    use fortnum_quadrature, only: gauss_legendre_ab
    use fortnum_special_faddeeva, only: faddeeva_w
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_species, only: electron_mass_si, elementary_charge_si
    use milca_ec_waves, only: ec_trace, ec_medium_t, ec_point_t, ec_wave_t, ec_ray_t, ec_solve, &
        ec_solve_transposed, ec_vector_y, EC_REST_ENERGY, EC_STATE, EC_OK, EC_UNFINISHED, &
        EC_RESONANCE, EC_O_MODE
    use milca_ec_slab, only: ec_slab_t, ec_slab, ec_slab_beam, ec_mjolhus, EC_SLAB_OK
    use milca_flux_line, only: line_bundle
    use milca_ec_deposition, only: ec_flux_medium_t, ec_beam_t, ec_enter, ec_deposit, ec_yield
    use milca_ec_wave_leaves, only: ec_path_along, ec_bernstein, ec_bernstein_harmonic, &
        ec_resonant_argument, ec_resonant_weight, ec_resonant_prefactor
    use milca_current_drive, only: drive_profile_t, drive_response_t
    implicit none
    private
    public :: bernstein_dispersion, bernstein_damping, bernstein_index, bernstein_trace, bernstein_launch
    public :: bernstein_heat, bernstein_t, bernstein_kick, layer_shift

    !> Fractions of the launched power of an O mode beam on an overdense plasma:
    !> ordinary + absorbed + left = 1
    type :: bernstein_t
        real(dp), allocatable :: power(:) !! in every shell, of both waves
        real(dp), allocatable :: current(:)
            !! Driven current of both waves in every shell [A per W launched] along the toroidal angle
        real(dp) :: ordinary = 0 !! absorbed from the O mode in front of the cut-off
        real(dp) :: converted = 0, absorbed = 0 !! Bernstein wave
        real(dp) :: left = 0 !! reflected at the cut-off or not absorbed
        real(dp) :: mean = 0, width = 0 !! of rho over the power of the Bernstein wave
        real(dp) :: parallel = 0 !! N along B over that power, for the direction of a current
        real(dp) :: length = 0, rho = 0 !! k_0 L and the start at the upper hybrid layer, central ray
        real(dp) :: hamiltonian = 0
        integer :: failed = 0 !! rays without a start behind the cut-off although they convert
        type(ec_ray_t) :: axis
    end type bernstein_t

    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp
    !> Below this k_0 times the scale length the full wave replaces the formula of a long gradient
    real(dp), parameter, public :: BERNSTEIN_SHORT = 20
    !> The electrostatic ray starts where X exceeds the upper hybrid value by this fraction
    real(dp), parameter :: start = 0.05_dp

    type :: context_t
        class(ec_medium_t), pointer :: medium => null()
        type(ec_wave_t) :: wave
    end type context_t
contains
    subroutine bernstein_dispersion(perp2, par, x, y, u, d, g)
        !! D = N^2 + (2X/u) (1 + zeta_0 sum_n Gamma_n(b) Z(zeta_n)) with u = 2 T_e/(m c^2),
        !! b = N_perp^2 u/(2 Y^2), zeta_n = (1 - n Y)/(|N_par| sqrt(u)) and Gamma_n = exp(-b) I_n(b).
        !! g: derivatives in N_perp^2, N_par, X, Y and u.
        real(dp), intent(in) :: perp2, par, x, y, u
        complex(dp), intent(out) :: d, g(5)
        integer, parameter :: most = 120
        real(dp), parameter :: flat = 1.0e-5_dp
        real(dp) :: gam(0:most + 1), b, width, bend, slope, sums(8), part(8), re(6), im(6)
        complex(dp) :: z
        integer :: n, top, k
        b = max(perp2*u/(2*y**2), 1.0e-14_dp)
        top = min(most, 6 + int(6*sqrt(b) + 0.2_dp*b))
        call scaled_bessel(b, top + 1, gam)
        ! The limit N_par = 0 is regular but for the resonances
        width = max(abs(par), flat)*sqrt(u); bend = 0
        if (abs(par) > flat) bend = 1/par
        sums = 0
        do n = -top, top
            k = abs(n)
            z = (0, 1)*sqrt(pi)*faddeeva_w(cmplx((1 - n*y)/width, 0, dp))
            slope = (gam(abs(k - 1)) + gam(k + 1))/2 - gam(k)
            call ec_bernstein_harmonic(real(n, dp), y, width, gam(k), slope, real(z), aimag(z), part(1), &
                part(2), part(3), part(4), part(5), part(6), part(7), part(8))
            sums = sums + part
        end do
        call ec_bernstein(perp2, par, x, y, u, width, bend, sums(1), sums(2), sums(3), &
            sums(4), sums(5), sums(6), sums(7), sums(8), re(1), re(2), re(3), re(4), &
            re(5), re(6), im(1), im(2), im(3), im(4), im(5), im(6))
        d = cmplx(re(1), im(1), dp); g = cmplx(re(2:), im(2:), dp)
    end subroutine bernstein_dispersion

    real(dp) function bernstein_damping(perp2, par, x, y, u) result(damping)
        !! Im D of a relativistic Maxwellian with theta = u/2. The resonance gamma = n Y + N_par u_par
        !! leaves one integral per harmonic over the momentum u_par along the field,
        !! pi X/(2 theta^2 K_2(1/theta)) int gamma^2 J_n^2(N_perp u_perp/Y) exp(-gamma/theta) du_par.
        !! One gamma is the volume element, the other the time in units of the slower gyration.
        !! For omega next to the cyclotron frequency the electrons that gain mass fall behind, so that
        !! Im D of bernstein_dispersion is too large by a multiple there.
        real(dp), intent(in) :: perp2, par, x, y, u
        integer, parameter :: points = 64
        real(dp) :: node(points), weight(points), theta, p, low, high, square, part, factor
        integer :: n, i
        damping = 0
        theta = u/2; p = abs(par)
        do n = -1, 4
            call resonance(n*y, p, theta, low, high)
            if (high <= low) cycle
            call gauss_legendre_ab(points, low, high, node, weight)
            do i = 1, points
                call ec_resonant_argument(node(i), n*y, p, perp2, y, square)
                call ec_resonant_weight(node(i), n*y, p, theta, &
                    bessel_jn(abs(n), sqrt(max(square, 0.0_dp))), part)
                damping = damping + weight(i)*part
            end do
        end do
        call ec_resonant_prefactor(x, theta, factor)
        damping = factor*damping
    end function bernstein_damping

    pure subroutine resonance(ny, p, theta, low, high)
        !! Momenta along the field from low to high on gamma = ny + p u >= 1, p >= 0, where a
        !! Maxwellian of the temperature theta has electrons. high <= low without any
        real(dp), intent(in) :: ny, p, theta
        real(dp), intent(out) :: low, high
        real(dp), parameter :: reach = 40 !! energy of the last electrons over T_e
        real(dp) :: root, size2, gam
        low = 0; high = 0; size2 = 1 - p**2
        root = ny**2 - size2
        if (root <= 0) return
        root = sqrt(root)
        ! Smallest energy on the resonance, then the other end or the last electrons
        if (ny*p + root <= 0) return
        low = (1 - ny**2)/(ny*p + root); high = low
        gam = ny + p*low
        if (gam < 1 .or. gam - 1 > reach*theta) return
        high = huge(high)
        if (size2*high > ny*p + root) high = (ny*p + root)/size2
        if (p*high > p*low + reach*theta) high = low + reach*theta/p
    end subroutine resonance

    real(dp) function bernstein_kick(perp2, par, y, theta, b, response) result(kick)
        !! Mean change of the response of the current per absorbed energy m c^2, over the electrons and
        !! with the weights of bernstein_damping, at b = B/Bmax and theta = T_e/(m c^2)
        real(dp), intent(in) :: perp2, par, y, theta, b
        type(drive_response_t), intent(in) :: response
        integer, parameter :: points = 64
        real(dp) :: node(points), weight(points), cut(4), p, square, w, total, gain, qa, qb, disc
        real(dp) :: momentum, lambda, dp_, dlambda
        integer :: n, i, j
        total = 0; gain = 0; p = abs(par)
        do n = -1, 4
            call resonance(n*y, p, theta, cut(1), cut(4))
            if (cut(4) <= cut(1)) cycle
            ! Electrons become trapped at u^2 = (1 - b) (gamma^2 - 1), where the response has a kink
            cut(2:3) = cut(1)
            qa = (1 - b)*p**2 - 1; qb = (1 - b)*n*y*p
            disc = qb**2 - qa*(1 - b)*((n*y)**2 - 1)
            if (disc > 0) cut(2:3) = min(max((-qb + [1, -1]*sqrt(disc))/qa, cut(1)), cut(4))
            do j = 1, 3
                if (cut(j + 1) <= cut(j)) cycle
                call gauss_legendre_ab(points, cut(j), cut(j + 1), node, weight)
                do i = 1, points
                    call ec_resonant_argument(node(i), n*y, p, perp2, y, square)
                    call ec_resonant_weight(node(i), n*y, p, theta, &
                        bessel_jn(abs(n), sqrt(max(square, 0.0_dp))), w)
                    w = weight(i)*w
                    call ec_path_along(node(i), n*y, p, b, momentum, lambda, dp_, dlambda)
                    total = total + w
                    gain = gain + w*response%kick(momentum, lambda, node(i), dp_, dlambda)
                end do
            end do
        end do
        kick = 0
        if (total > 0) kick = sign(gain/total, gain*par)
    end function bernstein_kick

    pure subroutine scaled_bessel(b, last, gam)
        ! exp(-b) I_n(b), n = 0 to last, by the recurrence downwards with sum Gamma_n = 1
        real(dp), intent(in) :: b
        integer, intent(in) :: last
        real(dp), intent(out) :: gam(0:)
        real(dp) :: above, here, below, total
        integer :: n
        gam = 0; above = 0; here = 1.0e-280_dp; total = 0
        do n = last + 20 + int(2*sqrt(b)), 0, -1
            if (n <= last) gam(n) = here
            total = total + merge(1, 2, n == 0)*here
            if (n == 0) exit
            below = above + 2*n/b*here
            above = here; here = below
            if (here > 1.0e200_dp) then
                above = above*1.0e-200_dp; here = here*1.0e-200_dp
                total = total*1.0e-200_dp; gam = gam*1.0e-200_dp
            end if
        end do
        gam = gam/total
    end subroutine scaled_bessel

    real(dp) function bernstein_index(par, x, y, u) result(perp)
        !! N_perp of the Bernstein wave, the largest root of Re D for 1/2 < Y < 1. 0 without one.
        real(dp), intent(in) :: par, x, y, u
        integer, parameter :: steps = 400
        real(dp) :: low, high, middle
        complex(dp) :: d, g(5)
        integer :: i
        perp = 0
        ! b from 50 downwards. D > 0 for short waves
        high = sqrt(100*y**2/u)
        do i = 1, steps
            low = high*0.98_dp
            call bernstein_dispersion(low**2, par, x, y, u, d, g)
            if (real(d) < 0) exit
            high = low
        end do
        if (i > steps) return
        do i = 1, 60
            middle = (low + high)/2
            call bernstein_dispersion(middle**2, par, x, y, u, d, g)
            if (real(d) < 0) then
                low = middle
            else
                high = middle
            end if
        end do
        perp = (low + high)/2
    end function bernstein_index

    subroutine bernstein_trace(medium, wave, y0, n0, ray)
        !! The ray from y0 with the index n0 until its power is absorbed or it leaves the plasma. The
        !! parameter t is the length in m. For Y < 1.
        class(ec_medium_t), intent(in), target :: medium
        type(ec_wave_t), intent(in) :: wave
        real(dp), intent(in) :: y0(3), n0(3)
        type(ec_ray_t), intent(out) :: ray
        integer, parameter :: parts = 1000
        real(dp), parameter :: absorbed = 25
        type(ode_problem_t) :: problem
        type(ode_workspace_t) :: work
        type(ode_solution_t) :: part
        type(ec_point_t) :: point
        type(context_t) :: context
        type(fortnum_status_t) :: status
        real(dp) :: z(EC_STATE), step, d
        integer :: k, i, last
        context%medium => medium; context%wave = wave
        step = medium%length/50
        z = 0; z(1:3) = y0; z(4:6) = n0
        problem%rhs => ray_rhs
        problem%rtol = wave%tolerance; problem%atol = wave%tolerance/10; problem%hmax = step
        allocate (ray%t(1), ray%z(EC_STATE, 1))
        ray%t = 0; ray%z(:, 1) = z
        do k = 1, parts
            problem%t0 = (k - 1)*step; problem%t1 = k*step; problem%y0 = z
            call ode_integrate(problem, work, part, status, context)
            last = part%nsteps + 1
            do i = 2, last
                z = part%y(:, i)
                call medium%evaluate(z(1:3), point)
                if (.not. point%inside) then
                    last = i - 1; ray%status = EC_OK; exit
                end if
                call hamiltonian(wave, point, z(4:6), d)
                ray%hamiltonian = max(ray%hamiltonian, abs(d))
                if (z(7) > absorbed) then
                    last = i; ray%status = EC_OK; exit
                end if
                ! Next to the resonance Re D needs the relativistic mass and diverges without it. What
                ! is left is absorbed within this distance, so that it counts as absorbed here
                if (1 - norm2(ec_vector_y(point, wave)) < 2*point%temperature/EC_REST_ENERGY) then
                    part%y(8:9, i) = z(8:9) + [point%rho, point%rho**2]*exp(-z(7))
                    part%y(7, i) = absorbed + z(7)
                    last = i; ray%status = EC_OK; exit
                end if
            end do
            ray%t = [ray%t, part%t(2:last)]
            ray%z = reshape([ray%z, part%y(:, 2:last)], [EC_STATE, size(ray%t)])
            if (ray%status == EC_UNFINISHED .and. status%code /= FORTNUM_OK) ray%status = EC_RESONANCE
            if (ray%status /= EC_UNFINISHED) exit
        end do
    end subroutine bernstein_trace

    subroutine ray_rhs(t, y, dydt, ctx)
        ! Group velocity along -dD/dN, because D grows with the frequency:
        ! dx/dt = -dD/dN, dN/dt = dD/dx, d tau/dt = 2 k Im D, over |dx/dt|, Im D relativistic
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        type(ec_point_t) :: p
        complex(dp) :: d, g(5)
        real(dp) :: yv(3), yy, b(3), across(3), par, x, u, dn(3), dyv(3), force(3), speed
        associate (unused => t); end associate
        select type (ctx)
        type is (context_t)
            call ctx%medium%evaluate(y(1:3), p)
            yv = ec_vector_y(p, ctx%wave); yy = norm2(yv); b = yv/yy
            x = density_ratio(p, ctx%wave); u = 2*p%temperature/EC_REST_ENERGY
            par = dot_product(y(4:6), b); across = y(4:6) - par*b
            call bernstein_dispersion(sum(across**2), par, x, yy, u, d, g)
            dn = real(g(2))*b + 2*real(g(1))*across
            dyv = real(g(4))*b + (real(g(2)) - 2*par*real(g(1)))*across/yy
            force = matmul(dyv, p%by)*yy/norm2(p%b)
            if (p%density > 0) force = force + real(g(3))*x/p%density*p%ny
            force = force + real(g(5))*2/EC_REST_ENERGY*p%ty
            speed = norm2(dn)
            dydt(1:3) = -ec_solve(p%xy, dn)/speed
            dydt(4:6) = ec_solve_transposed(p%xy, force)/speed
            dydt(7) = 2*(2*pi*ctx%wave%frequency/light)*bernstein_damping(sum(across**2), par, x, yy, u) &
                /speed
            dydt(8:9) = [p%rho, p%rho**2]*exp(-y(7))*dydt(7)
        end select
    end subroutine ray_rhs

    subroutine hamiltonian(wave, p, n, error)
        ! Re D over the size of its terms
        type(ec_wave_t), intent(in) :: wave
        type(ec_point_t), intent(in) :: p
        real(dp), intent(in) :: n(3)
        real(dp), intent(out) :: error
        complex(dp) :: d, g(5)
        real(dp) :: yv(3), par, perp2
        yv = ec_vector_y(p, wave)
        par = dot_product(n, yv)/norm2(yv); perp2 = sum(n**2) - par**2
        call bernstein_dispersion(perp2, par, density_ratio(p, wave), norm2(yv), &
            2*p%temperature/EC_REST_ENERGY, d, g)
        error = real(d)/(perp2*abs(g(1)))
    end subroutine hamiltonian

    real(dp) function density_ratio(p, wave) result(x)
        type(ec_point_t), intent(in) :: p
        type(ec_wave_t), intent(in) :: wave
        x = p%density*elementary_charge_si**2/(8.8541878188e-12_dp*electron_mass_si &
            *(2*pi*wave%frequency)**2)
    end function density_ratio

    subroutine bernstein_launch(medium, wave, ray, converted, depth, length, y0, n0, status, &
            waist, reached, margin)
        !! Conversion of an O mode ray at the cut-off. converted is the fraction of the power there,
        !! depth the optical depth of the O mode up to it, length k_0 times the scale length of the
        !! density. The layer between the cut-off and the upper hybrid resonance counts as flat: the
        !! index along it stays. The Bernstein ray starts at y0 with n0. status 0, or 1 if the ray does
        !! not come near a cut-off, 2 for Y outside of 1/2 to 1 or no wave at the resonance. reached is
        !! the step of the ray at the cut-off. The start lies further along the layer by layer_shift.
        !! waist is k_0 times the radius of the beam, whose plane
        !! waves spread around each ray, or 0. margin replaces `start`.
        class(ec_medium_t), intent(in) :: medium
        type(ec_wave_t), intent(in) :: wave
        type(ec_ray_t), intent(in) :: ray !! O mode
        real(dp), intent(out) :: converted, depth, length, y0(3), n0(3)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: waist, margin
        integer, intent(out), optional :: reached
        type(ec_point_t) :: p
        type(ec_slab_t) :: slab
        real(dp) :: up(3), yv(3), yy, b(3), k0, x, last, nz, ny, tangential(3), par, perp, r(2)
        real(dp) :: radius, first, normal, side(3), u, yc(3), move(2)
        integer :: i, k
        converted = 0; depth = 0; length = 0; y0 = 0; n0 = 0; status = 1
        if (wave%mode /= EC_O_MODE) return
        k0 = 2*pi*wave%frequency/light; radius = 0; first = start
        if (present(waist)) radius = waist
        if (present(margin)) first = margin
        last = -1; k = 0
        do i = 1, size(ray%t)
            call medium%evaluate(ray%z(1:3, i), p)
            x = density_ratio(p, wave)
            if (x < last) exit
            k = i; last = x
            if (x > 1) exit
        end do
        if (present(reached)) reached = k
        if (last < 0.3_dp) return
        depth = ray%z(7, k)
        yc = ray%z(1:3, k)
        call medium%evaluate(yc, p)
        up = ec_solve_transposed(p%xy, p%ny)
        if (.not. norm2(up) > 0) return
        up = up/norm2(up)
        ! On to the cut-off itself, where the gradient counts
        call along(1.0_dp, 0.0_dp, yc, up, p, i)
        if (i /= 0) return
        length = k0*p%density/norm2(ec_solve_transposed(p%xy, p%ny))
        yv = ec_vector_y(p, wave); yy = norm2(yv); b = yv/yy
        status = 2
        if (yy >= 1 .or. yy <= 0.5_dp) return
        tangential = ray%z(4:6, k) - dot_product(ray%z(4:6, k), up)*up
        nz = dot_product(tangential, b)
        side = [b(2)*up(3) - b(3)*up(2), b(3)*up(1) - b(1)*up(3), b(1)*up(2) - b(2)*up(1)]
        ny = dot_product(tangential, side/norm2(side))
        if (length >= BERNSTEIN_SHORT) then
            converted = ec_mjolhus(length, yy, ny, nz, radius)
        else
            ! x along the gradient, z along B: y = z x x
            x = (1 + yy)*length + 15
            call ec_slab([(x*i/3, i=0, 3)], [(x*i/(3*length), i=0, 3)], &
                spread([0.0_dp, 0.0_dp, yy], 2, 4), slab, i)
            if (i == EC_SLAB_OK) call ec_slab_beam(slab, ny, nz, [radius, radius], EC_O_MODE, converted, &
                r, i)
            if (i /= EC_SLAB_OK) return
        end if
        ! The same index in the frame of field and gradient at the start, where the layer has turned
        move = layer_shift(length/k0, yy, ny, nz)
        yc = ec_solve(p%xy, move(1)*side/norm2(side) + move(2)*b) + yc
        call medium%evaluate(yc, p)
        up = ec_solve_transposed(p%xy, p%ny); up = up/norm2(up)
        ! The hotter the plasma, the further inside the electrostatic wave begins
        do k = 0, 3
            y0 = yc
            call along(0.0_dp, 1 + first*2**k, y0, up, p, i)
            if (i /= 0) return
            yv = ec_vector_y(p, wave); u = 2*p%temperature/EC_REST_ENERGY
            perp = bernstein_index(nz, density_ratio(p, wave), norm2(yv), u)
            if (perp > 0) exit
        end do
        up = ec_solve_transposed(p%xy, p%ny); up = up/norm2(up)
        b = yv/norm2(yv)
        side = [b(2)*up(3) - b(3)*up(2), b(3)*up(1) - b(1)*up(3), b(1)*up(2) - b(2)*up(1)]
        normal = perp**2 - ny**2
        if (.not. perp > 0 .or. .not. normal > 0) return
        ! The group velocity points to the dense side, against N across the field
        n0 = nz*b + ny*side/norm2(side) - sqrt(normal)*up
        status = 0
    contains
        subroutine along(aim, hybrid, y, up, p, status)
            ! y moves on the straight line through it along up to where X = aim + hybrid (1 - Y^2)
            real(dp), intent(in) :: aim, hybrid, up(3)
            real(dp), intent(inout) :: y(3)
            type(ec_point_t), intent(out) :: p
            integer, intent(out) :: status
            real(dp) :: value, slope, step
            integer :: it
            status = 1
            do it = 1, 60
                call medium%evaluate(y, p)
                value = density_ratio(p, wave) - aim - hybrid*(1 - sum(ec_vector_y(p, wave)**2))
                if (abs(value) < 1.0e-11_dp) then
                    status = 0; return
                end if
                slope = dot_product(ec_solve_transposed(p%xy, p%ny), up)*density_ratio(p, wave) &
                    /max(p%density, 1.0_dp)
                if (.not. p%inside .or. .not. slope > 0) return
                ! One step is at most a fifth of the scale length of the density
                step = -value/slope
                step = sign(min(abs(step), 0.2_dp*medium%length), step)
                y = y + ec_solve(p%xy, step*up)
            end do
        end subroutine along
    end subroutine bernstein_launch

    function layer_shift(scale, y, ny, nz) result(move)
        !! Way [m] of the wave across B and along it between the cut-off and the upper hybrid
        !! resonance of a flat cold layer, density scale length [m] and field as at the cut-off. The
        !! phase is stationary, so that the way is -d/dN of the integral of N_x over the path: inwards
        !! on the smaller root of the cold dispersion relation up to where both roots meet, and back
        !! on the larger one to the resonance. 0 if they do not meet.
        real(dp), intent(in) :: scale, y, ny, nz
        real(dp) :: move(2)
        real(dp), parameter :: step = 1.0e-3_dp
        move = 0
        if (meeting(abs(nz) - step) > 3 .or. meeting(abs(nz) + step) > 3) return
        move = -scale*[sign(1.0_dp, ny)*(phase(abs(ny) + step, abs(nz)) - phase(abs(ny) - step, abs(nz))), &
            sign(1.0_dp, nz)*(phase(ny, abs(nz) + step) - phase(ny, abs(nz) - step))]/(2*step)
    contains
        pure subroutine roots(x, par, large, small, both)
            real(dp), intent(in) :: x, par
            real(dp), intent(out) :: large, small, both
            real(dp) :: s, d, p, b, c
            s = 1 - x/(1 - y**2); d = x*y/(1 - y**2); p = 1 - x
            b = (s - par**2)*(s + p) - d**2; c = p*((s - par**2)**2 - d**2)
            both = b**2 - 4*s*c
            large = (b - sqrt(max(both, 0.0_dp)))/(2*s); small = (b + sqrt(max(both, 0.0_dp)))/(2*s)
        end subroutine roots

        pure real(dp) function meeting(par) result(x)
            ! X > 1 where the two roots become one, above 3 if nowhere before
            real(dp), intent(in) :: par
            real(dp) :: large, small, both, low
            integer :: i
            x = 1
            do i = 1, 400
                low = x; x = x + 0.006_dp
                call roots(x, par, large, small, both)
                if (both < 0) exit
            end do
            if (both >= 0) return
            do i = 1, 40
                call roots((low + x)/2, par, large, small, both)
                if (both < 0) then
                    x = (low + x)/2
                else
                    low = (low + x)/2
                end if
            end do
        end function meeting

        pure real(dp) function phase(across, par) result(total)
            ! Midpoint rule in the angle that removes the roots at both ends of each part
            real(dp), intent(in) :: across, par
            integer, parameter :: n = 2000
            real(dp) :: ends(3), large, small, both, a, w
            integer :: i, k
            ends = [meeting(par), 1.0_dp, 1 - y**2]
            total = 0
            do k = 1, 2
                do i = 1, n
                    a = (i - 0.5_dp)*pi/(2*n)
                    w = (ends(k) - ends(k + 1))*sin(2*a)*pi/(2*n)
                    call roots(ends(k) + (ends(k + 1) - ends(k))*sin(a)**2, par, large, small, both)
                    total = total + w*sqrt(max(large - across**2, 0.0_dp))
                    if (k == 1) total = total - w*sqrt(max(small - across**2, 0.0_dp))
                end do
            end do
        end function phase
    end function layer_shift

    subroutine bernstein_heat(medium, beam, edges, result, drive)
        !! Power of an O mode beam between the labels edges(k) and edges(k+1) through the conversion at
        !! the cut-off. What is reflected there leaves without further absorption.
        type(ec_flux_medium_t), intent(in) :: medium
        type(ec_beam_t), intent(in) :: beam
        real(dp), intent(in) :: edges(:)
        type(bernstein_t), intent(out) :: result
        type(drive_profile_t), intent(in), optional :: drive
        type(ec_ray_t), allocatable :: rays(:)
        real(dp), allocatable :: weight(:), x0(:, :), d0(:, :), share(:, :), sums(:, :), &
            current(:, :)
        integer, allocatable :: failed(:)
        integer :: k, n
        call line_bundle(beam%position, beam%direction, beam%radius, beam%focus, beam%rings, &
            beam%spokes, weight, x0, d0)
        n = size(weight)
        allocate (rays(n), share(size(edges) - 1, n), sums(8, n), failed(n))
        allocate (current(size(edges) - 1, n))
        !$omp parallel do default(none) schedule(dynamic) private(k) &
        !$omp shared(n, medium, beam, edges, x0, d0, rays, share, sums, failed, &
        !$omp drive, current)
        do k = 1, n
            call one_ray(medium, beam, x0(:, k), d0(:, k), edges, rays(k), share(:, k), sums(:, k), &
                failed(k), current(:, k), drive)
        end do
        !$omp end parallel do
        result%power = matmul(share, weight); result%current = matmul(current, weight)
        sums(:6, :) = sums(:6, :)*spread(weight, 1, 6)
        result%ordinary = sum(sums(1, :)); result%converted = sum(sums(2, :))
        result%absorbed = sum(sums(3, :)); result%failed = sum(failed)
        result%left = sum(weight) - result%ordinary - result%absorbed
        if (result%absorbed > 0) then
            result%mean = sum(sums(4, :))/result%absorbed
            result%width = sqrt(max(sum(sums(5, :))/result%absorbed - result%mean**2, 0.0_dp))
            result%parallel = sum(sums(6, :))/result%absorbed
        end if
        result%length = sums(7, n); result%rho = sums(8, n); result%axis = rays(n)
        do k = 1, n
            result%hamiltonian = max(result%hamiltonian, rays(k)%hamiltonian)
        end do
    end subroutine bernstein_heat

    subroutine one_ray(medium, beam, x0, d0, edges, ray, share, sums, failed, current, drive)
        ! sums: absorbed O mode, converted, absorbed Bernstein wave, its integrals of rho, rho^2 and
        ! N_par, k_0 L, rho of the start
        type(ec_flux_medium_t), intent(in) :: medium
        type(ec_beam_t), intent(in) :: beam
        real(dp), intent(in) :: x0(3), d0(3), edges(:)
        type(ec_ray_t), intent(out) :: ray
        real(dp), intent(out) :: share(:), sums(8)
        integer, intent(out) :: failed
        real(dp), intent(out) :: current(:) !! [A per W of the ray]
        type(drive_profile_t), intent(in), optional :: drive
        type(drive_response_t) :: response
        real(dp), allocatable :: yield(:)
        type(ec_ray_t) :: cold
        type(ec_point_t) :: p
        real(dp) :: z0(EC_STATE), converted, depth, length, y0(3), n0(3), before, step
        real(dp) :: part(size(share)), flow(size(share)), y(3)
        integer :: status, reached, i, last
        share = 0; sums = 0; failed = 0; current = 0
        call ec_enter(medium, beam%wave, x0, d0, z0, status)
        if (status /= EC_OK) return
        call ec_trace(medium, beam%wave, z0(1:3), z0(4:6), cold)
        call bernstein_launch(medium, beam%wave, cold, converted, depth, length, y0, n0, status, &
            2*pi*beam%wave%frequency/light*beam%radius, reached)
        cold%t = cold%t(:reached); cold%z = cold%z(:, :reached)
        if (present(drive)) then
            call ec_deposit(cold, edges, share, ec_yield(medium, beam%wave, cold, drive), current)
        else
            call ec_deposit(cold, edges, share)
        end if
        before = exp(-cold%z(7, reached))
        sums(1) = 1 - before
        if (status == 1) return
        converted = converted*before
        sums(2) = converted; sums(7) = length
        if (status /= 0) then
            failed = merge(1, 0, converted > 0)
            return
        end if
        sums(8) = norm2(y0(1:2))
        call bernstein_trace(medium, beam%wave, y0, n0, ray)
        last = size(ray%t)
        allocate (yield(last), source=0.0_dp)
        sums(3) = converted*(1 - exp(-ray%z(7, last)))
        sums(4:5) = converted*ray%z(8:9, last)
        do i = 1, last
            call medium%evaluate(ray%z(1:3, i), p)
            step = dot_product(ray%z(4:6, i), p%b)/norm2(p%b)
            if (i > 1) sums(6) = sums(6) + converted*(step + length)/2 &
                *(exp(-ray%z(7, i - 1)) - exp(-ray%z(7, i)))
            length = step
            if (.not. present(drive)) cycle
            ! Where no power goes the current is not needed
            if (ray%z(7, min(i + 1, last)) - ray%z(7, max(i - 1, 1)) < 1.0e-8_dp) cycle
            call drive%at(p%rho, response)
            y = ec_vector_y(p, beam%wave)
            yield(i) = response%unit*bernstein_kick(sum(ray%z(4:6, i)**2) - step**2, step, norm2(y), &
                p%temperature/EC_REST_ENERGY, min(norm2(p%b)/response%bmax, 1.0_dp), response)
        end do
        call ec_deposit(ray, edges, part, yield, flow)
        share = share + converted*part; current = current + converted*flow
    end subroutine one_ray
end module milca_ec_bernstein
