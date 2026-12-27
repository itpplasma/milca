!> Heat and pressure balance along one open field line from the upstream scrape-off layer to
!> the target, with impurity radiation, cross-field loss, field expansion and a fitted thin
!> layer in front of the target (docs/divertor-detachment.md).
!>
!> With pressure constant along the line, heat conduction makes the squared heat flux an
!> explicit integral over the temperature. Three equations remain: the length of both parts of
!> the line and the upstream heat flux. Their unknowns are the temperatures upstream and at the
!> divertor entrance, and either the impurity concentration for a given target temperature or
!> the target temperature for a given concentration. Derivatives follow from the implicit
!> function theorem at the solution. Temperatures in eV, everything else in SI.
module milca_divertor_detachment
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_species, only: elementary_charge_si
    use milca_edge_cooling_rate, only: cooling_t, cooling_rate, cooling_charge
    use milca_divertor_detachment_leaves, only: detachment_state, detachment_state_jvp, &
        detachment_slope
    implicit none
    private
    public :: detachment_t, detachment_result_t, detachment_threshold, detachment_target
    public :: detachment_curve, detachment_error, detachment_tested

    integer, parameter, public :: DETACHMENT_OK = 0, DETACHMENT_INVALID = 1, &
        DETACHMENT_NOT_CONVERGED = 2, DETACHMENT_COLDER = 3
    !> Inputs in the columns of the derivatives. IN_GIVEN is the target temperature of
    !> detachment_threshold and the concentration of detachment_target.
    integer, parameter, public :: IN_FLUX = 1, IN_DENSITY = 2, IN_LENGTH = 3, &
        IN_LENGTH_DIVERTOR = 4, IN_EXPANSION = 5, IN_SHEATH = 6, IN_MASS = 7, &
        IN_CONDUCTIVITY = 8, IN_LOSS = 9, IN_COOLING = 10, IN_NE_TAU = 11, &
        IN_CROSS = 12, IN_GIVEN = 13
    integer, parameter, public :: OUT_TARGET_T = 1, OUT_UPSTREAM_T = 2, OUT_DIVERTOR_T = 3, &
        OUT_CONCENTRATION = 4, OUT_TARGET_FLUX = 5, OUT_TARGET_DENSITY = 6, OUT_RADIATED = 7, &
        OUT_LOST = 8
    integer, parameter, public :: DETACHMENT_NIN = 13, DETACHMENT_NOUT = 8
    integer, parameter :: ng = 8, nv = 16
    ! Columns of the system: unknowns first, then the inputs IN_FLUX to IN_CROSS.
    integer, parameter :: v_tu = 1, v_td = 2, v_c = 3, v_tt = 4
    !> No layer: heat, momentum and particles pass unchanged, density halves at Mach 1.
    real(dp), parameter, public :: DETACHMENT_NO_LAYER(3, 3) = reshape([1.0_dp, 1e-4_dp, &
        1.0_dp, 1.0_dp, 1e-4_dp, 1.0_dp, 0.5_dp, 1e-4_dp, 1.0_dp], [3, 3])

    type :: detachment_t
        !> Upstream parallel heat flux [W m^-2] and electron density [m^-3].
        real(dp) :: flux = 0, density = 0
        !> Length of the line from upstream to the target and its part in the divertor [m].
        real(dp) :: length = 0, length_divertor = 0
        !> Cross section of the flux tube in the divertor over that upstream.
        real(dp) :: expansion = 1
        !> Sheath transmission of the total heat, ion mass [kg], conductivity over T^(5/2)
        !> [W m^-1 eV^-7/2] at effective charge 1, spitzer_conductivity of
        !> milca_edge_background.
        real(dp) :: sheath = 8, mass = 3.3435837768e-27_dp, conductivity = 0
        !> Cross-field loss chi/width^2 [s^-1] of the thermal energy of one species.
        real(dp) :: loss = 0
        !> Heat conducted across the field towards the target, (chi_e + chi_i)/pitch^2 [m^2/s]
        !> with the pitch of the line in the island (Feng et al. 2006). Small in tokamaks.
        real(dp) :: cross = 0
        !> Factor on all cooling rates, n_e tau of the impurity [m^-3 s], temperature of its
        !> mean charge [eV].
        real(dp) :: cooling = 1, ne_tau = 0.5e17_dp, charge_temperature = 30
        !> A, w [eV], s of g = A (1 - exp(-T/w))^s in front of the target. Ratios target over
        !> layer end: heat flux g1, total pressure g2, density 1 - g3. Body et al. (2025),
        !> Table 1 and the text around it, digits of curve_fit.yml in
        !> github.com/cfs-energy/extended-lengyel (MIT, commit 86af1257).
        real(dp) :: layer(3, 3) = reshape([0.8532115_dp, 5.1954813_dp, 0.9642428_dp, &
            0.8858679_dp, 3.8263045_dp, 0.8282348_dp, 0.5587910_dp, 2.0204271_dp, &
            0.9600158_dp], [3, 3])
        !> Seeded species with their share of the concentration, and constant concentrations.
        type(cooling_t), allocatable :: species(:)
        real(dp), allocatable :: share(:), fixed(:)
        !> Largest panel of the quadrature in ln T.
        real(dp) :: panel = 0.7_dp
    end type detachment_t

    type :: detachment_result_t
        real(dp) :: target_temperature = 0, upstream_temperature = 0, divertor_temperature = 0
        !> Seeded impurity density over electron density. Negative: colder without impurity.
        real(dp) :: concentration = 0
        !> Parallel heat flux [W m^-2] and density [m^-3] at the target, temperature [eV] and
        !> heat flux at the end of the layer.
        real(dp) :: target_flux = 0, target_density = 0, layer_temperature = 0, layer_flux = 0
        !> Shares of the upstream power: radiated, lost across the field, lost in the layer,
        !> to the target. Their sum differs from 1 by the error of the quadrature.
        real(dp) :: radiated = 0, lost = 0, layer = 0, transmitted = 0
        !> d(output)/d(input), equal to the difference quotient at fixed other inputs.
        real(dp) :: derivative(DETACHMENT_NOUT, DETACHMENT_NIN) = 0
        real(dp) :: residual = 0
        !> Number of target temperatures with this concentration (detachment_target).
        integer :: roots = 1
    end type detachment_result_t

    type :: rule_t
        real(dp) :: x(ng), w(ng), cumulative(ng, ng)
    end type rule_t

    !> One part of the line, between the temperatures t0 and t1.
    type :: segment_t
        real(dp) :: length = 0, y1 = 0, radiated = 0
        !> Slope of y and of the length in T at both ends.
        real(dp) :: slope(2) = 0, step(2) = 0
        !> y1 and length differentiated by y0, as, af, d, ln(n_e tau) and r.
        real(dp) :: dy(6) = 0, dl(6) = 0
        logical :: ok = .false.
    end type segment_t
contains
    !> Impurity concentration at which the plasma in front of the target has the temperature
    !> target_temperature.
    subroutine detachment_threshold(d, target_temperature, r, status)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: target_temperature
        type(detachment_result_t), intent(out) :: r
        integer, intent(out) :: status
        type(rule_t) :: rule
        real(dp) :: v(4)
        status = DETACHMENT_INVALID
        if (.not. (valid(d) .and. target_temperature > 0)) return
        call make_rule(rule)
        call first_guess(d, rule, target_temperature, v)
        call newton(d, rule, [v_tu, v_td, v_c], v, r, status)
    end subroutine detachment_threshold

    !> Target temperature for a given concentration: the hottest solution, that is the state
    !> reached from low concentration. DETACHMENT_COLDER: only below coldest.
    subroutine detachment_target(d, concentration, r, status, coldest)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: concentration
        type(detachment_result_t), intent(out) :: r
        integer, intent(out) :: status
        real(dp), intent(in), optional :: coldest
        integer, parameter :: npoint = 48
        type(rule_t) :: rule
        type(detachment_result_t) :: point
        real(dp) :: v(4), last(4), low, high, t, weight
        integer :: i, roots, code
        logical :: started
        status = DETACHMENT_INVALID
        if (.not. valid(d)) return
        call make_rule(rule)
        low = 1
        if (present(coldest)) low = coldest
        ! All heat through the sheath at the upstream temperature.
        high = ((2*d%flux/(d%sheath*d%layer(1, 2)*d%density*elementary_charge_si))**2 &
            *d%mass/(2*elementary_charge_si))**(1.0_dp/3)
        roots = 0
        started = .false.
        do i = 0, npoint
            t = low*(high/low)**(real(i, dp)/npoint)
            call first_guess(d, rule, t, v)
            call newton(d, rule, [v_tu, v_td, v_c], v, point, code)
            if (code /= DETACHMENT_OK) then
                if (.not. started) cycle
                ! Hotter than the heat flux allows. The last root lies before this point.
                if (last(v_c) > concentration) call polish(last)
                exit
            end if
            if (started) then
                if ((last(v_c) - concentration)*(v(v_c) - concentration) <= 0) then
                    weight = (concentration - last(v_c))/(v(v_c) - last(v_c))
                    last = last + weight*(v - last)
                    call polish(last)
                end if
            end if
            last = v
            started = .true.
        end do
        if (roots > 0) then
            r%roots = roots
            status = DETACHMENT_OK
        else
            status = DETACHMENT_COLDER
        end if
    contains
        subroutine polish(guess)
            real(dp), intent(in) :: guess(4)
            real(dp) :: u(4)
            integer :: st
            u = guess
            u(v_c) = concentration
            call newton(d, rule, [v_tu, v_td, v_tt], u, point, st)
            if (st /= DETACHMENT_OK) return
            if (roots > 0) then
                if (abs(u(v_tt) - r%target_temperature) < 1e-6_dp*u(v_tt)) return
            end if
            roots = roots + 1
            r = point
        end subroutine polish
    end subroutine detachment_target

    !> Concentration at each target temperature. Where it falls towards lower temperature the
    !> state jumps to a colder one.
    subroutine detachment_curve(d, temperature, concentration, status)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: temperature(:)
        real(dp), intent(out) :: concentration(:)
        integer, intent(out) :: status(:)
        type(detachment_result_t) :: r
        integer :: i
        do i = 1, size(temperature)
            call detachment_threshold(d, temperature(i), r, status(i))
            concentration(i) = r%concentration
        end do
    end subroutine detachment_curve

    !> Standard deviation of every output from independent relative errors of the inputs.
    pure function detachment_error(d, r, given, relative) result(sigma)
        type(detachment_t), intent(in) :: d
        type(detachment_result_t), intent(in) :: r
        real(dp), intent(in) :: given, relative(DETACHMENT_NIN)
        real(dp) :: sigma(DETACHMENT_NOUT)
        integer :: i
        do i = 1, DETACHMENT_NOUT
            sigma(i) = norm2(r%derivative(i, :)*inputs(d, given)*relative)
        end do
    end function detachment_error

    !> Inside the range of the measurements, tokamak divertors with lines of 20 to 27 m. In
    !> islands opposite flows exchange momentum, which this balance leaves out: the target of
    !> W7-X comes out 2 to 7 times too cold (docs/divertor-detachment.md, Measurements).
    pure logical function detachment_tested(d)
        type(detachment_t), intent(in) :: d
        real(dp), parameter :: longest = 60
        detachment_tested = d%length <= longest .and. .not. d%cross > 0
    end function detachment_tested

    pure function inputs(d, given) result(p)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: given
        real(dp) :: p(DETACHMENT_NIN)
        p = [d%flux, d%density, d%length, d%length_divertor, d%expansion, d%sheath, d%mass, &
            d%conductivity, d%loss, d%cooling, d%ne_tau, d%cross, given]
    end function inputs

    pure logical function valid(d)
        type(detachment_t), intent(in) :: d
        valid = min(d%flux, d%density, d%length_divertor, d%expansion, d%sheath, d%mass, &
            d%conductivity, d%cooling, d%ne_tau, d%panel, d%charge_temperature) > 0 .and. &
            d%length > d%length_divertor .and. min(d%loss, d%cross) >= 0 .and. all(d%layer > 0)
        if (.not. valid) return
        valid = allocated(d%species) .and. allocated(d%share) .and. allocated(d%fixed)
        if (.not. valid) return
        valid = size(d%share) == size(d%species) .and. size(d%fixed) == size(d%species) .and. &
            all(d%share >= 0) .and. all(d%fixed >= 0) .and. any(d%share > 0)
    end function valid

    !> Gauss points on (-1, 1) and the integrals from -1 to each point.
    subroutine make_rule(rule)
        type(rule_t), intent(out) :: rule
        real(dp) :: p(0:ng, ng)
        integer :: i, j, k
        call gauss_legendre(ng, rule%x, rule%w)
        p(0, :) = 1
        p(1, :) = rule%x
        do k = 1, ng - 1
            p(k + 1, :) = ((2*k + 1)*rule%x*p(k, :) - k*p(k - 1, :))/(k + 1)
        end do
        do j = 1, ng
            do i = 1, ng
                rule%cumulative(i, j) = (rule%x(i) + 1)*rule%w(j)/2
                do k = 1, ng - 1
                    rule%cumulative(i, j) = rule%cumulative(i, j) &
                        + rule%w(j)*p(k, j)*(p(k + 1, i) - p(k - 1, i))/2
                end do
            end do
        end do
    end subroutine make_rule

    !> Conduction without losses gives both temperatures, the squared flux then the
    !> concentration.
    subroutine first_guess(d, rule, tt, v)
        type(detachment_t), intent(in) :: d
        type(rule_t), intent(in) :: rule
        real(dp), intent(in) :: tt
        real(dp), intent(out) :: v(4)
        type(segment_t) :: a, b
        real(dp) :: s(10), zs, zf, dz(2), square
        call charges(d, zs, zf, dz)
        call state(d, [1.0_dp, 1.0_dp, 0.0_dp, tt], zs, zf, s)
        v(v_td) = (s(3)**3.5_dp + 3.5_dp*d%flux/d%expansion*d%length_divertor/s(9))**(2.0_dp/7)
        v(v_tu) = (v(v_td)**3.5_dp + 3.5_dp*d%flux*(d%length - d%length_divertor)/s(9)) &
            **(2.0_dp/7)
        v(v_tt) = tt
        v(v_c) = 1
        call state(d, v, zs, zf, s)
        ! Coefficient of c in the squared flux, with the flux of the layer.
        call segment(d, rule, s(3), v(v_td), s(4), s(6), s(7), s(8), s(9), s(10), a)
        call segment(d, rule, v(v_td), v(v_tu), d%expansion**2*s(4), s(6), s(7), s(8), s(9), &
            s(10), b)
        square = d%expansion**2*a%y1 + b%y1 - d%expansion**2*s(4)
        v(v_c) = 1 - (square - d%flux**2)/(s(6)*(d%expansion**2*a%dy(2) + b%dy(2)))
    end subroutine first_guess

    subroutine newton(d, rule, unknown, v, r, status)
        type(detachment_t), intent(in) :: d
        type(rule_t), intent(in) :: rule
        integer, intent(in) :: unknown(3)
        real(dp), intent(inout) :: v(4)
        type(detachment_result_t), intent(out) :: r
        integer, intent(out) :: status
        real(dp) :: f(3), jac(3, nv), step(3), scale(4), trial(4), g(3), factor, merit
        integer :: it, half
        logical :: ok
        status = DETACHMENT_NOT_CONVERGED
        call system(d, rule, v, f, jac, ok)
        if (.not. ok) return
        do it = 1, 60
            merit = norm2(f)
            if (merit < 1e-13_dp) exit
            step = -solve3(jac(:, unknown), f)
            if (.not. all(abs(step) < huge(1.0_dp))) return
            scale = [v(v_tu), v(v_td), max(abs(v(v_c)), 1e-3_dp), v(v_tt)]
            factor = min(1.0_dp, 0.5_dp/max(maxval(abs(step/scale(unknown))), 1e-30_dp))
            do half = 1, 12
                trial = v
                trial(unknown) = v(unknown) + factor*step
                call system(d, rule, trial, g, jac, ok)
                if (ok .and. (norm2(g) < merit .or. merit < 1e-10_dp)) exit
                factor = factor/2
            end do
            if (half > 12) exit
            v = trial
            if (norm2(g) >= merit) exit ! Rounding reached.
            f = g
        end do
        call system(d, rule, v, f, jac, ok)
        if (.not. (ok .and. norm2(f) < 1e-9_dp)) return
        status = DETACHMENT_OK
        call finish(d, rule, unknown, v, jac, r)
        r%residual = norm2(f)
    end subroutine newton

    !> Residuals and their derivatives in all unknowns and inputs.
    subroutine system(d, rule, v, f, jac, ok, parts, values, tangents)
        type(detachment_t), intent(in) :: d
        type(rule_t), intent(in) :: rule
        real(dp), intent(in) :: v(4)
        real(dp), intent(out) :: f(3), jac(3, nv)
        logical, intent(out) :: ok
        type(segment_t), intent(out), optional :: parts(2)
        real(dp), intent(out), optional :: values(10), tangents(10, nv)
        type(segment_t) :: a, b
        real(dp) :: s(10), ds(10), zs, zf, dz(2), b2, l1, l2, dl1, dl2, dy1, dy2, dt0, seed(nv)
        real(dp) :: change(6), l0(3)
        integer :: j
        f = 0; jac = 0
        ok = .false.
        if (.not. (minval(v([v_tu, v_td, v_tt])) > 0)) return
        call charges(d, zs, zf, dz)
        if (.not. (1 + v(v_c)*zs + zf > 0)) return
        call state(d, v, zs, zf, s)
        if (.not. (v(v_td) > s(3) .and. v(v_tu) > v(v_td))) return
        call segment(d, rule, s(3), v(v_td), s(4), s(6), s(7), s(8), s(9), s(10), a)
        if (.not. a%ok) return
        b2 = d%expansion**2
        call segment(d, rule, v(v_td), v(v_tu), b2*a%y1, s(6), s(7), s(8), s(9), s(10), b)
        if (.not. b%ok) return
        ok = .true.
        l1 = d%length_divertor
        l2 = d%length - l1
        f = [a%length/l1 - 1, b%length/l2 - 1, b%y1/s(5) - 1]
        do j = 1, nv
            seed = 0
            seed(j) = 1
            call state_tangent(d, v, zs, zf, dz, seed, ds)
            l0 = seed([4 + IN_LENGTH, 4 + IN_LENGTH_DIVERTOR, 4 + IN_EXPANSION])
            ! Divertor: starts at the layer.
            dt0 = ds(3)
            change = [ds(4) - a%slope(1)*dt0, ds(6), ds(7), ds(8), seed(4 + IN_NE_TAU)/d%ne_tau, &
                ds(10)]
            dl1 = dot_product(a%dl, change) + a%length*ds(9)/s(9) &
                + a%step(2)*seed(v_td) - a%step(1)*dt0
            dy1 = dot_product(a%dy, change) + a%slope(2)*seed(v_td)
            ! Upstream part: starts at the divertor entrance with the flux times expansion.
            change(1) = b2*dy1 + 2*d%expansion*l0(3)*a%y1 - b%slope(1)*seed(v_td)
            dl2 = dot_product(b%dl, change) + b%length*ds(9)/s(9) &
                + b%step(2)*seed(v_tu) - b%step(1)*seed(v_td)
            dy2 = dot_product(b%dy, change) + b%slope(2)*seed(v_tu)
            jac(:, j) = [dl1/l1 - a%length/l1**2*l0(2), &
                dl2/l2 - b%length/l2**2*(l0(1) - l0(2)), dy2/s(5) - b%y1/s(5)**2*ds(5)]
            if (present(tangents)) tangents(:, j) = ds
        end do
        if (present(parts)) parts = [a, b]
        if (present(values)) values = s
    end subroutine system

    subroutine finish(d, rule, unknown, v, jac, r)
        type(detachment_t), intent(in) :: d
        type(rule_t), intent(in) :: rule
        integer, intent(in) :: unknown(3)
        real(dp), intent(in) :: v(4)
        real(dp), intent(inout) :: jac(3, nv)
        type(detachment_result_t), intent(inout) :: r
        type(segment_t) :: part(2)
        real(dp) :: s(10), ds(10, nv), f(3), dv(4), total(10), rhs(3), area, dlost, b, q, dq, db
        real(dp) :: length, dlength
        integer :: column(DETACHMENT_NIN), given, i, k
        logical :: ok
        call system(d, rule, v, f, jac, ok, part, s, ds)
        b = d%expansion; q = d%flux
        given = merge(v_c, v_tt, unknown(3) == v_tt)
        column = [(4 + i, i=1, DETACHMENT_NIN - 1), given]
        r%upstream_temperature = v(v_tu); r%divertor_temperature = v(v_td)
        r%concentration = v(v_c); r%target_temperature = v(v_tt)
        r%target_flux = s(1); r%target_density = s(2); r%layer_temperature = s(3)
        r%layer_flux = sqrt(s(4))
        ! Loss per volume e s p with the pressure p = n T_u of one species.
        area = elementary_charge_si*d%loss*d%density*v(v_tu)/q
        length = b*d%length_divertor + d%length - d%length_divertor
        r%lost = area*length
        r%radiated = (b*part(1)%radiated + part(2)%radiated)/q
        r%transmitted = b*s(1)/q
        r%layer = b*r%layer_flux/q - r%transmitted
        do i = 1, DETACHMENT_NIN
            k = column(i)
            rhs = jac(:, k)
            dv = 0
            dv(unknown) = -solve3(jac(:, unknown), rhs)
            if (k <= 4) dv(k) = 1
            total = matmul(ds(:, 1:4), dv)
            if (k > 4) total = total + ds(:, k)
            dq = merge(1, 0, i == IN_FLUX)
            db = merge(1, 0, i == IN_EXPANSION)
            dlength = db*d%length_divertor
            if (i == IN_LENGTH) dlength = 1
            if (i == IN_LENGTH_DIVERTOR) dlength = b - 1
            dlost = r%lost*(dv(v_tu)/v(v_tu) - dq/q + dlength/length)
            if (i == IN_DENSITY) dlost = dlost + r%lost/d%density
            if (i == IN_LOSS) dlost = dlost + length*elementary_charge_si*d%density*v(v_tu)/q
            r%derivative(:, i) = [dv(v_tt), dv(v_tu), dv(v_td), dv(v_c), total(1), total(2), &
                -dlost - b*r%layer_flux/q*(total(4)/(2*s(4)) + db/b - dq/q), dlost]
        end do
    end subroutine finish

    !> Integrates from t0 to t1 in panels of ln T that end at the edges of the cooling fits and
    !> resolve the growth of y.
    subroutine segment(d, rule, t0, t1, y0, as, af, dw, kap, r, g)
        type(detachment_t), intent(in) :: d
        type(rule_t), intent(in) :: rule
        real(dp), intent(in) :: t0, t1, y0, as, af, dw, kap, r
        type(segment_t), intent(out) :: g
        real(dp) :: x, x1, h, y, slope, step, unused, mid, t(ng), jac(ng), dy(6, ng), f(ng), ff(ng)
        real(dp) :: yy(ng), dx(ng), rad(ng), l(4), w(ng), ls(ng), lf(ng), lt(ng), sl(ng)
        real(dp) :: wide(ng), dr(ng)
        integer :: i, k, panel
        x = log(t0); x1 = log(t1); y = y0
        call rates(d, t0, t0, as, af, l)
        call detachment_slope(t0, l(1), l(2), y, as, af, dw, kap, r, g%slope(1), g%step(1), unused)
        slope = g%slope(1)*t0
        do panel = 1, 2000
            h = min(d%panel, x1 - x)
            if (abs(slope) > 0) h = min(h, 2*d%panel*y/abs(slope))
            do k = 1, size(d%species)
                do i = 1, size(d%species(k)%edge)
                    step = log(d%species(k)%edge(i)) - x
                    if (step > 1e-12_dp) h = min(h, step)
                end do
            end do
            mid = exp(x + h/2)
            t = exp(x + h*(rule%x + 1)/2)
            jac = h/2*t
            w = rule%w*jac
            do i = 1, ng
                call rates(d, t(i), mid, as, af, l)
                ls(i) = l(1); lf(i) = l(2); lt(i) = l(3)
            end do
            wide = 1 + r*t**(-3.5_dp)
            f = wide*sqrt(t)*ls*jac
            ff = wide*sqrt(t)*lf*jac
            dr = t**(-3)*(as*ls + af*lf)*jac
            dy(1, :) = 1
            dy(2, :) = g%dy(2) + matmul(rule%cumulative, f)
            dy(3, :) = g%dy(3) + matmul(rule%cumulative, ff)
            dy(4, :) = t**3.5_dp - t0**3.5_dp + 3.5_dp*r*log(t/t0)
            dy(5, :) = g%dy(5) + matmul(rule%cumulative, wide*sqrt(t)*lt*jac)
            dy(6, :) = g%dy(6) + matmul(rule%cumulative, dr) + 3.5_dp*dw*log(t/exp(x))
            yy = y0 + as*dy(2, :) + af*dy(3, :) + dw*dy(4, :)
            if (.not. all(yy > 0)) return
            call detachment_slope(t, ls, lf, yy, as, af, dw, kap, r, sl, dx, rad)
            g%length = g%length + sum(w*dx)
            g%radiated = g%radiated + sum(w*rad)
            do k = 1, 6
                g%dl(k) = g%dl(k) - sum(w*dx*dy(k, :)/yy)/2
            end do
            g%dl(6) = g%dl(6) + sum(w*dx*t**(-3.5_dp)/wide)
            g%dy(2) = g%dy(2) + sum(rule%w*f)
            g%dy(3) = g%dy(3) + sum(rule%w*ff)
            g%dy(5) = g%dy(5) + sum(w*wide*sqrt(t)*lt)
            g%dy(6) = g%dy(6) + sum(rule%w*dr) + 3.5_dp*dw*h
            x = x + h
            if (x1 - x < 1e-14_dp*max(1.0_dp, abs(x1))) x = x1
            g%dy(4) = exp(3.5_dp*x) - t0**3.5_dp + 3.5_dp*r*(x - log(t0))
            y = y0 + as*g%dy(2) + af*g%dy(3) + dw*g%dy(4)
            if (.not. y > 0) return
            call rates(d, exp(x), merge(mid, exp(x), x >= x1), as, af, l)
            call detachment_slope(exp(x), l(1), l(2), y, as, af, dw, kap, r, g%slope(2), &
                g%step(2), unused)
            slope = g%slope(2)*exp(x)
            if (x >= x1) exit
        end do
        if (panel > 2000) return
        g%dy(1) = 1
        g%y1 = y
        g%ok = .true.
    end subroutine segment

    !> Cooling rates of the seeded mix and of the constant impurities, and the derivative of
    !> as l(1) + af l(2) in ln(n_e tau).
    pure subroutine rates(d, t, pick, as, af, l)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: t, pick, as, af
        real(dp), intent(out) :: l(4)
        real(dp) :: rate, slope, dlt
        integer :: k
        l = 0
        do k = 1, size(d%species)
            call cooling_rate(d%species(k), t, pick, d%ne_tau, rate, slope, dlt)
            l(1) = l(1) + d%share(k)*rate
            l(2) = l(2) + d%fixed(k)*rate
            l(3) = l(3) + (as*d%share(k) + af*d%fixed(k))*dlt
        end do
    end subroutine rates

    !> Sum of Z (Z - 1) over the seeded mix and the constant impurities.
    pure subroutine charges(d, zs, zf, dz)
        type(detachment_t), intent(in) :: d
        real(dp), intent(out) :: zs, zf, dz(2)
        real(dp) :: z, dlt
        integer :: k
        zs = 0; zf = 0; dz = 0
        do k = 1, size(d%species)
            call cooling_charge(d%species(k), d%charge_temperature, d%ne_tau, z, dlt)
            zs = zs + d%share(k)*z*(z - 1)
            zf = zf + d%fixed(k)*z*(z - 1)
            dz = dz + [d%share(k), d%fixed(k)]*(2*z - 1)*dlt
        end do
    end subroutine charges

    pure subroutine state(d, v, zs, zf, s)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: v(4), zs, zf
        real(dp), intent(out) :: s(10)
        call detachment_state(v(v_tt), v(v_tu), v(v_c), d%flux, d%density, d%sheath, d%mass, &
            d%conductivity, d%loss, d%cooling, zs, zf, elementary_charge_si, d%layer(1, 1), &
            d%layer(2, 1), d%layer(3, 1), d%layer(1, 2), d%layer(2, 2), d%layer(3, 2), &
            d%layer(1, 3), d%layer(2, 3), d%layer(3, 3), d%cross, s(1), s(2), s(3), &
            s(4), s(5), s(6), s(7), s(8), s(9), s(10))
    end subroutine state

    pure subroutine state_tangent(d, v, zs, zf, dz, seed, ds)
        type(detachment_t), intent(in) :: d
        real(dp), intent(in) :: v(4), zs, zf, dz(2), seed(nv)
        real(dp), intent(out) :: ds(10)
        real(dp) :: dlt
        dlt = seed(4 + IN_NE_TAU)/d%ne_tau
        call detachment_state_jvp(v(v_tt), v(v_tu), v(v_c), d%flux, d%density, d%sheath, &
            d%mass, d%conductivity, d%loss, d%cooling, zs, zf, elementary_charge_si, &
            d%layer(1, 1), d%layer(2, 1), d%layer(3, 1), d%layer(1, 2), d%layer(2, 2), &
            d%layer(3, 2), d%layer(1, 3), d%layer(2, 3), d%layer(3, 3), d%cross, seed(v_tt), &
            seed(v_tu), seed(v_c), seed(4 + IN_FLUX), seed(4 + IN_DENSITY), &
            seed(4 + IN_SHEATH), seed(4 + IN_MASS), seed(4 + IN_CONDUCTIVITY), &
            seed(4 + IN_LOSS), seed(4 + IN_COOLING), dz(1)*dlt, dz(2)*dlt, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, seed(4 + IN_CROSS), &
            ds(1), ds(2), ds(3), ds(4), ds(5), ds(6), ds(7), ds(8), ds(9), ds(10))
    end subroutine state_tangent

    pure function solve3(a, b) result(x)
        real(dp), intent(in) :: a(3, 3), b(3)
        real(dp) :: x(3), r(3, 3)
        r(1, :) = cross(a(:, 2), a(:, 3))
        r(2, :) = cross(a(:, 3), a(:, 1))
        r(3, :) = cross(a(:, 1), a(:, 2))
        x = matmul(r, b)/dot_product(a(:, 1), r(1, :))
    end function solve3

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_divertor_detachment
