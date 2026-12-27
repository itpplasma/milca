!> Drift kinetics of ions and electrons in and around a magnetic island as narrow as their orbits
!! (docs/island-kinetics.md), in an axisymmetric or quasi-symmetric field.
!!
!! Unknowns of a species at each speed: g(k, l, i), harmonic k of the helical angle xi, pitch l
!! (passing along and against the field, trapped), canonical momentum p_i in half-widths of the
!! island. The equation is linear in g for a given potential, with one block-tridiagonal matrix
!! per speed. The flow that conserves the momentum in collisions follows from GMRES, the potential
!! from Anderson's iteration on quasineutrality.
!! g(-p, -sigma) = -g(p, sigma), which leaves p >= 0.
module milca_dk_island
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_krylov, only: real_gmres, real_linear_operator_t, KRYLOV_OK
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use fortnum_quadrature, only: gauss_gen_laguerre, gauss_legendre
    use fortnum_roots, only: root_brent, scalar_root_function_t
    use fortnum_status, only: fortnum_status_t
    use milca_dk_collop, only: collop_deflection
    use milca_dk_island_leaves, only: dk_island_orbit
    implicit none
    private
    public :: island_field_t, island_plasma_t, island_grid_t, island_response_t, island_response, &
        island_share

    integer, parameter, public :: DK_ISLAND_OK = 0, DK_ISLAND_BAD_INPUT = 1, &
        DK_ISLAND_SINGULAR = 2, DK_ISLAND_NO_CONVERGENCE = 3
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Projection of cos xi on the current that a wide island with flat profiles inside changes
    !! (docs/island-kinetics.md, eq. 12)
    real(dp), parameter, public :: wide_island = -0.396257_dp
    !> Polynomials in |B| for the flow along the field at a point of an orbit
    integer, parameter :: flows = 3

    !> |B| over any reference and its change per half-width at a fixed angle eta along the field,
    !! sum of cosine(k) cos(k eta) + sine(k) sin(k eta), k from 0. One minimum and one
    !! maximum.
    type :: island_field_t
        real(dp), allocatable :: cosine(:), sine(:), slope_cosine(:), slope_sine(:)
    end type island_field_t

    !> All lengths in half-widths of the island, all rates per transit time R q/v of the species
    type :: island_plasma_t
        real(dp) :: shear = 0.02_dp !! change of iota over iota - M over a half-width
        integer :: m = 2 !! poloidal mode number
        !> Gyroradii in the field that closes the orbits, with the sign of the charge
        real(dp) :: ion_radius = 0, electron_radius = 0
        real(dp) :: speed = 60.7_dp !! thermal speed of electrons over that of ions
        !> Collisions of ions with ions, electrons with electrons, electrons with ions
        real(dp) :: ii = 0, ee = 0, ei = 0
        !> Diffusion across the surfaces per ion transit
        real(dp) :: diffusion = 0
        !> Logarithmic gradients and e dPhi/T_e far from the island in its frame
        real(dp) :: density = 0, ion_temperature = 0, electron_temperature = 0, potential = 0
        real(dp) :: charge = 1, ratio = 1 !! charge of the ions, T_e/T_i
    end type island_plasma_t

    type :: island_grid_t
        integer :: harmonics = 6, momenta = 60, speeds = 4, degree = 3, layers = 3, angles = 12
        real(dp) :: reach = 400, core = 0.5_dp !! end of the grid and scale of its first cells
        real(dp) :: tolerance = 1e-3_dp !! of the potential over its change across the island
        integer :: iterations = 40
    end type island_grid_t

    type :: island_response_t
        !> Integral over x of the mean over xi of cos xi and sin xi times the current along the
        !! field, in e n v_i, of ions and electrons
        real(dp) :: cosine(2) = 0, sine(2) = 0
        real(dp) :: far(2) = 0 !! current far from the island, same units
        !> x, and e Phi/T_e, densities over that far away, current: harmonics 1, cos, sin, ...
        real(dp), allocatable :: x(:), potential(:, :), density(:, :, :), current(:, :, :)
        real(dp) :: residual = 0
        integer :: iterations = 0
    end type island_response_t

    !> Quadrature point in pitch with the dofs of its element
    type :: pitch_t
        integer :: n = 0, passing = 0 !! dofs, those of one direction
        integer, allocatable :: dof(:, :)
        real(dp), allocatable :: lambda(:), weight(:), direction(:), value(:, :), slope(:, :)
        real(dp), allocatable :: b(:, :), change(:, :), measure(:, :), flow(:, :, :)
    end type pitch_t

    type :: species_t
        real(dp) :: radius = 0, sign = 1, diffusion = 0
        real(dp), allocatable :: self(:), rate(:), gradient(:)
        !> Orbit averages of phi_i(p) phi_j(p + shift) integrated over p, with the weights of the
        !! density and of the flows, and the time-weighted phi_j(p_i + shift): i, j, (c), q, speed
        real(dp), allocatable :: density(:, :, :, :), flow(:, :, :, :, :), nodal(:, :, :, :)
        !> Orbit averages of 1, shift, shift^2, drift, drift shift, time and the scattering terms
        real(dp), allocatable :: mean(:, :, :)
        real(dp) :: far(flows) = 0
        real(dp), allocatable :: lu(:, :, :, :), gain(:, :, :, :), upper(:, :, :, :)
        integer, allocatable :: pivot(:, :, :)
    end type species_t

    type :: setting_t
        type(pitch_t) :: pitch
        integer :: nk = 0, n = 0, np = 0, nv = 0
        real(dp) :: sense = 1, strength = 1, half_shear = 1
        real(dp), allocatable :: p(:), mass(:, :), inverse(:, :), v(:), w(:), norm(:)
        real(dp), allocatable :: coupling(:, :, :)
        real(dp) :: volume = 1, mean(flows) = 0
    end type setting_t

    !> |B| - level, or the slope of |B|
    type, extends(scalar_root_function_t) :: crossing_t
        type(island_field_t) :: field
        real(dp) :: level = 0
        logical :: extremum = .false.
    contains
        procedure :: evaluate => crossing_evaluate
    end type crossing_t

    type, extends(real_linear_operator_t) :: momentum_operator_t
        type(setting_t), pointer :: set => null()
        type(species_t), pointer :: species => null()
        integer :: status = 0
    contains
        procedure :: apply => momentum_apply
    end type momentum_operator_t

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, a(lda, *), b(ldb, *), beta
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface
contains
    subroutine island_response(field, plasma, grid, response, status)
        type(island_field_t), intent(in) :: field
        type(island_plasma_t), intent(in) :: plasma
        type(island_grid_t), intent(in) :: grid
        type(island_response_t), intent(out) :: response
        integer, intent(out) :: status
        type(setting_t), target :: set
        type(species_t), target :: ion, electron
        real(dp), allocatable :: phi(:, :), change(:, :), next(:, :), history(:, :, :), one(:)
        real(dp), allocatable :: flow(:, :, :), none(:, :, :), ui(:, :, :), ue(:, :, :)
        real(dp), allocatable :: g(:, :, :, :)
        real(dp) :: scale
        integer :: k, n
        status = DK_ISLAND_BAD_INPUT
        if (.not. (abs(plasma%shear) > 0 .and. plasma%m > 0 .and. plasma%ii > 0 .and. &
            plasma%ee + plasma%ei > 0 .and. plasma%diffusion >= 0 .and. plasma%speed > 0)) return
        if (min(grid%harmonics, grid%momenta, grid%speeds, grid%degree, grid%layers) < 1) return
        call prepare(field, plasma, grid, set, status)
        if (status /= 0) return
        call species(set, plasma%ion_radius, plasma%diffusion, [plasma%ii, 0.0_dp], &
            plasma%density + plasma%charge*plasma%ratio*plasma%potential, &
            plasma%ion_temperature, 1.0_dp, ion)
        call species(set, plasma%electron_radius, plasma%diffusion/plasma%speed, &
            [plasma%ee, plasma%ei], plasma%density - plasma%potential, &
            plasma%electron_temperature, -plasma%speed, electron)
        n = set%np
        allocate (phi(-n:n, set%nk), change(-n:n, set%nk), next(-n:n, set%nk), &
            none(-n:n, flows, set%nk), source=0.0_dp)
        allocate (history(size(phi), 2, 0:10), source=0.0_dp)
        allocate (response%density(-n:n, set%nk, 2), response%current(-n:n, set%nk, 2))
        flow = none; ui = none; ue = none
        one = [(1.0_dp, k=1, set%nv)]
        call far_field(set, ion, [(0.0_dp, k=1, flows)], status)
        if (status == 0) call far_field(set, electron, ion%far/plasma%speed, status)
        if (status /= 0) return
        response%far = [ion%sign*sum(ion%far*set%mean), electron%sign*sum(electron%far*set%mean)]
        scale = max(abs(plasma%density), abs(plasma%potential), abs(plasma%ion_temperature), &
            abs(plasma%electron_temperature), tiny(scale))
        do k = 1, grid%iterations
            phi = change
            phi(:, 1) = phi(:, 1) + plasma%potential*set%p
            call solve(set, ion, plasma%charge*plasma%ratio*phi, none, ui, g, status)
            if (status /= 0) return
            call observe(ion, 1)
            call solve(set, electron, -phi, flow/plasma%speed, ue, g, status)
            if (status /= 0) return
            call observe(electron, 2)
            next = (response%density(:, :, 1) - response%density(:, :, 2)) &
                /(1 + plasma%charge*plasma%ratio)
            response%residual = maxval(abs(next - change))/scale
            response%iterations = k
            if (response%residual < grid%tolerance .and. k > 2) exit
            call anderson(k, history, change, next)
        end do
        response%x = set%p
        response%potential = phi
        status = merge(DK_ISLAND_OK, DK_ISLAND_NO_CONVERGENCE, response%residual < grid%tolerance)
    contains
        subroutine observe(o, i)
            type(species_t), intent(in) :: o
            integer, intent(in) :: i
            integer :: c
            call density(set, o, g, response%density(:, :, i))
            call moments(set, o, g, one, flow)
            call project(set, o, g, response%cosine(i), response%sine(i))
            response%current(:, :, i) = 0
            do c = 1, flows
                response%current(:, :, i) = response%current(:, :, i) &
                    + o%sign*set%mean(c)*flow(:, c, :)
            end do
        end subroutine observe
    end subroutine island_response

    subroutine island_share(field, plasma, grid, share, error, status)
        !! Current that the island loses over that of a wide island with flat profiles inside, which
        !! loses the current far away. Error of first order in 1/harmonics, from the kink of the
        !! solution on the separatrix, extrapolated from half as many. Without convergence the
        !! last iterate, whose residual of the potential adds to the error
        type(island_field_t), intent(in) :: field
        type(island_plasma_t), intent(in) :: plasma
        type(island_grid_t), intent(in) :: grid
        real(dp), intent(out) :: share, error
        integer, intent(out) :: status
        type(island_grid_t) :: coarse
        type(island_response_t) :: fine, half
        integer :: unsolved
        share = 0; error = huge(error)
        coarse = grid
        coarse%harmonics = grid%harmonics/2
        call island_response(field, plasma, coarse, half, unsolved)
        if (.not. any(unsolved == [DK_ISLAND_OK, DK_ISLAND_NO_CONVERGENCE])) status = unsolved
        if (.not. any(unsolved == [DK_ISLAND_OK, DK_ISLAND_NO_CONVERGENCE])) return
        call island_response(field, plasma, grid, fine, status)
        if (.not. any(status == [DK_ISLAND_OK, DK_ISLAND_NO_CONVERGENCE])) return
        status = max(status, unsolved)
        if (.not. abs(sum(fine%far)) > 0) return
        share = sum(2*fine%cosine - half%cosine)/(wide_island*sum(fine%far))
        error = abs(sum(fine%cosine - half%cosine)/(wide_island*sum(fine%far)))
        if (status /= DK_ISLAND_OK) error = error + max(fine%residual, half%residual)
    end subroutine island_share

    subroutine prepare(field, plasma, grid, set, status)
        type(island_field_t), intent(in) :: field
        type(island_plasma_t), intent(in) :: plasma
        type(island_grid_t), intent(in) :: grid
        type(setting_t), intent(out) :: set
        integer, intent(out) :: status
        real(dp) :: scale
        real(dp), allocatable :: x(:), work(:, :), e(:, :), de(:, :)
        integer, allocatable :: pivot(:)
        integer :: i, j, a, b, c, points, info
        call pitch_grid(field, grid, set, status)
        if (status /= 0) return
        set%sense = sign(1.0_dp, plasma%shear)
        set%strength = 1/(plasma%m*abs(plasma%shear))
        set%half_shear = 1/(2*plasma%shear)
        set%nk = 2*grid%harmonics + 1; set%n = set%nk*set%pitch%n
        set%np = grid%momenta; set%nv = grid%speeds
        allocate (set%p(-set%np:set%np))
        scale = asinh(grid%reach/grid%core)/set%np
        set%p = [(grid%core*sinh(scale*i), i=-set%np, set%np)]
        associate (n => set%np)
            allocate (set%mass(-n:n, -n:n), set%inverse(-n:n, -n:n), source=0.0_dp)
            allocate (pivot(2*n + 1))
            do i = -n, n - 1
                scale = set%p(i + 1) - set%p(i)
                set%mass(i:i + 1, i:i + 1) = set%mass(i:i + 1, i:i + 1) &
                    + scale/6*reshape([2, 1, 1, 2], [2, 2])
            end do
            do i = -n, n
                set%inverse(i, i) = 1
            end do
            work = set%mass
            call dgetrf(2*n + 1, 2*n + 1, work, 2*n + 1, pivot, info)
            call dgetrs('N', 2*n + 1, 2*n + 1, work, 2*n + 1, pivot, set%inverse, 2*n + 1, info)
        end associate
        allocate (x(set%nv), set%w(set%nv))
        ! Exact for polynomials in v^2, which keeps particles, momentum and energy
        call gauss_gen_laguerre(set%nv, 0.5_dp, x, set%w)
        set%v = sqrt(x)
        set%w = set%w*2/sqrt(pi)
        ! mean over xi of e_c e_a' e_b, exact for the points
        points = 3*grid%harmonics + 1
        allocate (e(points, set%nk), de(points, set%nk), set%norm(set%nk), &
            set%coupling(set%nk, set%nk, set%nk))
        e(:, 1) = 1; de(:, 1) = 0; set%norm = 0.5_dp; set%norm(1) = 1
        do j = 1, grid%harmonics
            do i = 1, points
                scale = 2*pi*i*j/points
                e(i, 2*j:2*j + 1) = [cos(scale), sin(scale)]
                de(i, 2*j:2*j + 1) = j*[-sin(scale), cos(scale)]
            end do
        end do
        do c = 1, set%nk
            do b = 1, set%nk
                do a = 1, set%nk
                    set%coupling(a, b, c) = sum(e(:, c)*de(:, a)*e(:, b))/points
                end do
            end do
        end do
    end subroutine prepare

    elemental subroutine strength(field, eta, b, slope, change)
        ! |B|, its derivative along eta and its change per half-width
        type(island_field_t), intent(in) :: field
        real(dp), intent(in) :: eta
        real(dp), intent(out) :: b, slope, change
        integer :: k
        b = 0; slope = 0; change = 0
        do k = 0, ubound(field%cosine, 1)
            b = b + field%cosine(k)*cos(k*eta) + field%sine(k)*sin(k*eta)
            slope = slope + k*(field%sine(k)*cos(k*eta) - field%cosine(k)*sin(k*eta))
            change = change + field%slope_cosine(k)*cos(k*eta) &
                + field%slope_sine(k)*sin(k*eta)
        end do
    end subroutine strength

    pure function crossing_evaluate(self, x) result(y)
        class(crossing_t), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: y, b, slope, change
        call strength(self%field, x, b, slope, change)
        y = merge(slope, b - self%level, self%extremum)
    end function crossing_evaluate

    subroutine pitch_grid(field, grid, set, status)
        ! Elements in lambda = 2 mu/v^2, packed at the boundary between passing and trapped, and
        ! the points of the orbits
        type(island_field_t), intent(in) :: field
        type(island_grid_t), intent(in) :: grid
        type(setting_t), intent(inout), target :: set
        integer, intent(out) :: status
        integer, parameter :: scan = 720
        real(dp), parameter :: packing = 0.3_dp
        real(dp) :: b(0:scan), slope(0:scan), change(0:scan), eta(0:scan), top, bottom, edge(3)
        real(dp) :: node(grid%degree + 1), z(grid%degree + 2), w(grid%degree + 2)
        real(dp) :: cut(0:grid%layers), t(grid%angles), tw(grid%angles), from, to, h, end(2)
        integer :: i, j, q, side, e, k, at(2), points
        type(pitch_t), pointer :: o
        status = DK_ISLAND_BAD_INPUT
        if (.not. allocated(field%cosine)) return
        k = ubound(field%cosine, 1)
        if (any([ubound(field%sine, 1), ubound(field%slope_cosine, 1), &
            ubound(field%slope_sine, 1)] /= k) .or. lbound(field%cosine, 1) /= 0) return
        eta = [(2*pi*i/scan, i=0, scan)]
        call strength(field, eta, b, slope, change)
        if (any(b <= 0)) return
        ! One maximum and one minimum
        if (count(slope(1:) > 0 .neqv. cshift(slope(1:) > 0, 1)) > 2) return
        at = [maxloc(b(:scan - 1), 1), minloc(b(:scan - 1), 1)] - 1
        end = eta(at)
        do i = 1, 2
            end(i) = crossing(end(i) - 2*pi/scan, end(i) + 2*pi/scan)
        end do
        call strength(field, end(1), top, h, from)
        call strength(field, end(2), bottom, h, from)
        if (.not. top > bottom) return
        o => set%pitch
        o%passing = grid%layers*grid%degree
        o%n = 3*o%passing + 1
        points = grid%layers*(grid%degree + 2)*4
        allocate (o%dof(grid%degree + 1, points), o%value(grid%degree + 1, points), &
            o%slope(grid%degree + 1, points), o%lambda(points), o%weight(points), &
            o%direction(points), o%b(2*grid%angles, points), o%change(2*grid%angles, points), &
            o%measure(2*grid%angles, points), o%flow(2*grid%angles, points, flows))
        node = [(-cos(pi*i/grid%degree), i=0, grid%degree)]
        call gauss_legendre(grid%degree + 2, z, w)
        call gauss_legendre(grid%angles, t, tw)
        t = (1 + t)/2; tw = tw/2
        cut = [1.0_dp, (packing**i, i=1, grid%layers - 1), 0.0_dp]
        edge = [0.0_dp, 1/top, 1/bottom]
        q = 0
        do e = 1, grid%layers
            do side = 1, 2 ! passing, trapped
                if (side == 1) then
                    from = edge(2)*(1 - cut(e - 1)); to = edge(2)*(1 - cut(e))
                else
                    from = edge(2) + (edge(3) - edge(2))*cut(grid%layers + 1 - e)
                    to = edge(2) + (edge(3) - edge(2))*cut(grid%layers - e)
                end if
                do i = 1, grid%degree + 2
                    h = (from + to)/2 + z(i)*(to - from)/2
                    do j = 1, -1, -2
                        q = q + 1
                        o%lambda(q) = h; o%weight(q) = w(i)*(to - from)/2; o%direction(q) = j
                        call lagrange_weights(grid%degree + 1, z(i), node, o%value(:, q))
                        call lagrange_deriv_weights(grid%degree + 1, z(i), node, o%slope(:, q))
                        o%slope(:, q) = o%slope(:, q)*2/(to - from)
                        do k = 0, grid%degree
                            o%dof(k + 1, q) = (e - 1)*grid%degree + k + 1
                            if (side == 2) then
                                o%dof(k + 1, q) = o%dof(k + 1, q) + 2*o%passing
                            else if (o%dof(k + 1, q) > o%passing) then
                                o%dof(k + 1, q) = 2*o%passing + 1
                            else if (j < 0) then
                                o%dof(k + 1, q) = o%dof(k + 1, q) + o%passing
                            end if
                        end do
                        call orbit(q)
                    end do
                end do
            end do
        end do
        call flow_basis()
        status = DK_ISLAND_OK
    contains
        subroutine orbit(q)
            ! Points on both branches of an orbit with weights for the mean over eta
            integer, intent(in) :: q
            real(dp) :: s, reach, u, at, start, scale, lift, along
            integer :: branch, r
            do branch = 1, 2
                ! From the maximum to the minimum of |B|
                reach = modulo(end(2) - end(1), 2*pi)
                if (branch == 2) reach = reach - 2*pi
                start = end(1)
                if (o%lambda(q)*top > 1) then
                    start = crossing(end(1), end(1) + reach, 1/o%lambda(q))
                    s = abs(start - end(1))
                    scale = asinh(sqrt(abs(end(1) + reach - start)/s))
                else
                    s = 2*sqrt(1 - o%lambda(q)*top)
                    scale = asinh(abs(reach)/s)
                end if
                do r = 1, grid%angles
                    if (o%lambda(q)*top > 1) then
                        u = s*sinh(t(r)*scale)**2
                        lift = 2*s*sinh(t(r)*scale)*cosh(t(r)*scale)*scale
                    else
                        u = s*sinh(t(r)*scale); lift = s*cosh(t(r)*scale)*scale
                    end if
                    at = start + sign(u, reach)
                    associate (k => r + (branch - 1)*grid%angles)
                        call strength(field, at, o%b(k, q), along, o%change(k, q))
                        o%measure(k, q) = tw(r)*lift/(2*pi)
                    end associate
                end do
            end do
        end subroutine orbit

        real(dp) function crossing(from, to, level) result(at)
            ! Place where |B| = level, without level that of its extremum
            real(dp), intent(in) :: from, to
            real(dp), intent(in), optional :: level
            type(crossing_t) :: f
            type(fortnum_status_t) :: info
            f%field = field
            f%extremum = .not. present(level)
            if (present(level)) f%level = level
            call root_brent(f, from, to, at, info)
        end function crossing

        subroutine flow_basis()
            ! Polynomials in |B|, orthonormal in the mean over the surface, d eta/b^2
            real(dp) :: f(0:scan - 1, flows), values(2*grid%angles, points, flows), part, mean
            integer :: a, c
            mean = sum(b(:scan - 1))/scan
            set%volume = sum(1/b(:scan - 1)**2)/scan
            do a = 1, flows
                f(:, a) = (b(:scan - 1)/mean - 1)**(a - 1)
                values(:, :, a) = (o%b/mean - 1)**(a - 1)
                do c = 1, a - 1
                    part = sum(f(:, a)*f(:, c)/b(:scan - 1)**2)/scan
                    f(:, a) = f(:, a) - part*f(:, c)
                    values(:, :, a) = values(:, :, a) - part*o%flow(:, :, c)
                end do
                part = sqrt(sum(f(:, a)**2/b(:scan - 1)**2)/scan)
                f(:, a) = f(:, a)/part
                o%flow(:, :, a) = values(:, :, a)/part
                set%mean(a) = sum(f(:, a)/b(:scan - 1))/scan
            end do
        end subroutine flow_basis
    end subroutine pitch_grid

    subroutine species(set, radius, diffusion, collisions, pressure, temperature, sign, o)
        type(setting_t), intent(in) :: set
        real(dp), intent(in) :: radius, diffusion, collisions(2), pressure, temperature, sign
        type(species_t), intent(out) :: o
        integer :: iv, q, n, points
        points = size(set%pitch%lambda); n = set%np
        o%radius = radius; o%diffusion = diffusion; o%sign = sign
        associate (v => set%v)
            ! Deflection by like particles and by heavy ones
            o%self = collisions(1)*collop_deflection(v)/v**3
            o%rate = o%self + collisions(2)/v**3
            o%gradient = pressure + (v**2 - 1.5_dp)*temperature
        end associate
        allocate (o%density(0:n, -n:n, points, set%nv), o%nodal(0:n, -n:n, points, set%nv), &
            o%flow(0:n, -n:n, flows, points, set%nv), o%mean(9, points, set%nv))
        !$omp parallel do collapse(2) default(none) shared(set, o, points) private(iv, q)
        do iv = 1, set%nv
            do q = 1, points
                call orbit_average(set, o%radius, q, set%v(iv), o%density(:, :, q, iv), &
                    o%flow(:, :, :, q, iv), o%nodal(:, :, q, iv), o%mean(:, q, iv))
            end do
        end do
        !$omp end parallel do
    end subroutine species

    pure integer function cell(p, x) result(j)
        ! p(j) <= x < p(j + 1), at the ends the last cell
        real(dp), intent(in) :: p(:), x
        integer :: low, high
        low = 1; high = size(p)
        do while (high - low > 1)
            j = (low + high)/2
            if (p(j) <= x) then
                low = j
            else
                high = j
            end if
        end do
        j = low
    end function cell

    subroutine orbit_average(set, radius, q, v, density, flow, nodal, mean)
        type(setting_t), intent(in) :: set
        real(dp), intent(in) :: radius, v
        integer, intent(in) :: q
        real(dp), intent(out) :: density(0:, -set%np:), flow(0:, -set%np:, :), nodal(0:, -set%np:)
        real(dp), intent(out) :: mean(:)
        real(dp), parameter :: gauss = 0.577350269189625765_dp
        real(dp) :: y, shift, time, drift, scatter(3), h, from, to, right, point, fi(0:1), fj(2)
        real(dp) :: part
        integer :: r, i, j, a, c, side, n
        n = set%np
        density = 0; flow = 0; nodal = 0; mean = 0
        associate (p => set%p, t => set%pitch)
            do r = 1, size(t%b, 1)
                call dk_island_orbit(t%lambda(q), t%b(r, q), t%change(r, q), radius, v, y, shift, &
                    time, drift, scatter(1), scatter(2), scatter(3))
                shift = shift*t%direction(q); scatter(2) = scatter(2)*t%direction(q)
                mean = mean + t%measure(r, q)*[1.0_dp, shift, shift**2, drift, drift*shift, time, &
                    scatter]
                do i = 0, n
                    j = cell(p, p(i) + shift) - n - 1
                    h = (p(i) + shift - p(j))/(p(j + 1) - p(j))
                    nodal(i, j:j + 1) = nodal(i, j:j + 1) + t%measure(r, q)*time*[1 - h, h]
                end do
                ! Exact products on the pieces between the nodes of p and of x = p + shift. Beyond
                ! the grid g is constant, and x ends
                do a = -1, n
                    from = max(p(a), p(-n) - shift)
                    right = p(n) - shift
                    if (a < n) right = min(right, p(a + 1))
                    do while (from < right)
                        j = cell(p, from + shift + 1e-12_dp*(1 + abs(from))) - n - 1
                        to = min(right, p(j + 1) - shift)
                        if (j == n - 1) to = right
                        if (to <= from) exit
                        do side = -1, 1, 2
                            point = (from + to)/2 + side*gauss*(to - from)/2
                            fj(2) = (point + shift - p(j))/(p(j + 1) - p(j)); fj(1) = 1 - fj(2)
                            fi = [1, 0]
                            if (a < n) then
                                fi(1) = (point - p(a))/(p(a + 1) - p(a)); fi(0) = 1 - fi(1)
                            end if
                            do i = max(a, 0), min(a + 1, n)
                                part = (to - from)/2*fi(i - a)*t%measure(r, q)/t%b(r, q)
                                density(i, j:j + 1) = density(i, j:j + 1) + part/y*fj
                                do c = 1, flows
                                    flow(i, j:j + 1, c) = flow(i, j:j + 1, c) &
                                        + part*t%direction(q)*t%flow(r, q, c)*fj
                                end do
                            end do
                        end do
                        from = to
                    end do
                end do
            end do
        end associate
    end subroutine orbit_average

    subroutine far_field(set, o, external, status)
        ! Flow without the island: g = gradient p + h(lambda), h odd in the direction and zero for
        ! trapped particles
        type(setting_t), intent(in) :: set
        type(species_t), intent(inout) :: o
        real(dp), intent(in) :: external(flows)
        integer, intent(out) :: status
        real(dp) :: matrix(set%pitch%passing, set%pitch%passing), norm
        real(dp) :: h(set%pitch%passing, 0:flows), self(flows, 0:flows), total(flows, 0:flows)
        real(dp) :: system(flows, flows), u(flows, 1), at, average(flows)
        integer :: iv, q, a, b, c, l, m, info, pivot(set%pitch%passing), n
        self = 0; total = 0; norm = 2*sum(set%w*o%self*set%v**2)/3
        n = set%pitch%passing
        associate (t => set%pitch)
            do iv = 1, set%nv
                matrix = 0; h = 0
                do q = 1, size(t%lambda)
                    if (t%dof(1, q) > n) cycle
                    average = [(sum(t%measure(:, q)*t%flow(:, q, c)/t%b(:, q)), c=1, flows)]
                    do a = 1, size(t%dof, 1)
                        l = t%dof(a, q)
                        if (l > n) cycle
                        h(l, 0) = h(l, 0) - t%weight(q)*o%rate(iv)*o%mean(8, q, iv)*t%slope(a, q) &
                            *o%gradient(iv) + t%weight(q)*t%value(a, q)*2 &
                            *(o%rate(iv) - o%self(iv))*sum(average*external)
                        h(l, 1:) = h(l, 1:) + t%weight(q)*t%value(a, q)*2*o%self(iv)*average
                        do b = 1, size(t%dof, 1)
                            m = t%dof(b, q)
                            if (m <= n) matrix(l, m) = matrix(l, m) + t%weight(q)*o%rate(iv) &
                                *o%mean(7, q, iv)*t%slope(a, q)*t%slope(b, q)
                        end do
                    end do
                end do
                call dgetrf(n, n, matrix, n, pivot, info)
                status = merge(DK_ISLAND_OK, DK_ISLAND_SINGULAR, info == 0)
                if (info /= 0) return
                call dgetrs('N', n, flows + 1, matrix, n, pivot, h, n, info)
                do q = 1, size(t%lambda)
                    do c = 1, flows
                        at = -o%gradient(iv)*o%radius*set%v(iv) &
                            *sum(t%measure(:, q)*t%flow(:, q, c) &
                            *sqrt(1 - t%lambda(q)*t%b(:, q))/t%b(:, q)**2)
                        at = at*t%weight(q)/4*set%w(iv)*set%v(iv)
                        self(c, 0) = self(c, 0) + at*o%self(iv)
                        total(c, 0) = total(c, 0) + at
                        if (t%dof(1, q) > n) cycle
                        at = 2*t%weight(q)/4*set%w(iv)*set%v(iv) &
                            *sum(t%measure(:, q)*t%flow(:, q, c)/t%b(:, q))
                        do a = 1, size(t%dof, 1)
                            l = t%dof(a, q)
                            if (l > n) cycle
                            self(c, :) = self(c, :) + at*o%self(iv)*t%value(a, q)*h(l, :)
                            total(c, :) = total(c, :) + at*t%value(a, q)*h(l, :)
                        end do
                    end do
                end do
            end do
        end associate
        system = -self(:, 1:); u(:, 1) = self(:, 0)
        do c = 1, flows
            system(c, c) = system(c, c) + norm
        end do
        call dgetrf(flows, flows, system, flows, pivot, info)
        call dgetrs('N', flows, 1, system, flows, pivot, u, flows, info)
        o%far = total(:, 0) + matmul(total(:, 1:), u(:, 1))
    end subroutine far_field

    subroutine stream(set, o, iv, phi, s)
        ! Stream function of the slow motion at p_i, harmonics k and points q in pitch
        type(setting_t), intent(in) :: set
        type(species_t), intent(in) :: o
        integer, intent(in) :: iv
        real(dp), intent(in) :: phi(-set%np:, :)
        real(dp), intent(out) :: s(0:set%np, set%nk, size(set%pitch%lambda))
        integer :: q
        do q = 1, size(s, 3)
            associate (a => o%mean(:, q, iv), p => set%p(0:), d => set%pitch%direction(q))
                call dgemm('N', 'N', set%np + 1, set%nk, 2*set%np + 1, o%radius*set%half_shear, &
                    o%nodal(0, -set%np, q, iv), set%np + 1, phi, 2*set%np + 1, 0.0_dp, s(0, 1, q), &
                    set%np + 1)
                s(:, 1, q) = s(:, 1, q) + d*(a(1)*p**2 + 2*a(2)*p + a(3))/2 &
                    + o%radius*set%half_shear*(a(4)*p + a(5))
                s(:, 2, q) = s(:, 2, q) - d*a(1)/4
            end associate
        end do
    end subroutine stream

    subroutine factor(set, o, iv, phi, status)
        ! Block elimination from the edge of the grid to p = 0
        type(setting_t), intent(in) :: set
        type(species_t), intent(inout) :: o
        integer, intent(in) :: iv
        real(dp), intent(in) :: phi(-set%np:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: s(:, :, :), r(:, :, :, :), e(:, :, :), k(:, :, :), d(:, :), &
            block(:, :, :, :), row(:, :)
        real(dp) :: h, sign(2), part
        integer :: q, a, b, c, i, l, m, n, nl, nk, x, y, info
        n = set%n; nl = set%pitch%n; nk = set%nk
        allocate (s(0:set%np, nk, size(set%pitch%lambda)), r(nl, nl, nk, 0:set%np), k(nl, nl, 3), &
            source=0.0_dp)
        allocate (e(n, n, 2), d(n, n), block(n, n, 2, 2), row(nk, nk))
        call stream(set, o, iv, phi, s)
        associate (t => set%pitch)
            do q = 1, size(t%lambda)
                do b = 1, size(t%dof, 1)
                    m = t%dof(b, q)
                    do a = 1, size(t%dof, 1)
                        l = t%dof(a, q)
                        part = t%weight(q)*set%sense*t%value(a, q)*t%value(b, q)
                        do c = 1, nk
                            r(l, m, c, :) = r(l, m, c, :) + part*s(:, c, q)
                        end do
                        part = t%weight(q)*set%strength
                        associate (f => o%mean(:, q, iv))
                            k(l, m, :) = k(l, m, :) + part &
                                *[o%rate(iv)*f(7)*t%slope(a, q)*t%slope(b, q), &
                                o%rate(iv)*f(8)*t%value(a, q)*t%slope(b, q), (o%rate(iv)*f(9) &
                                + o%diffusion*f(6))*t%value(a, q)*t%value(b, q)]
                        end associate
                    end do
                end do
            end do
        end associate
        sign = [-1, 1]
        d = 0
        call bracket(set%np, e(:, :, 2))
        do i = set%np - 1, 0, -1
            call bracket(i, e(:, :, 1))
            h = set%p(i + 1) - set%p(i)
            do b = 1, 2
                do a = 1, 2
                    ! Test function a, solution b
                    do y = 1, n
                        do x = 1, n
                            block(x, y, a, b) = sum(sign(b)*merge(2, 1, [1, 2] == a)*e(x, y, :) &
                                - sign(a)*merge(2, 1, [1, 2] == b)*e(y, x, :))/6
                        end do
                    end do
                    do m = 1, nl
                        do l = 1, nl
                            part = k(l, m, 1)*h/merge(3, 6, a == b) + k(l, m, 3)*sign(a)*sign(b)/h &
                                + k(l, m, 2)*sign(a)/2 + k(m, l, 2)*sign(b)/2
                            do c = 1, nk
                                x = (l - 1)*nk + c; y = (m - 1)*nk + c
                                block(x, y, a, b) = block(x, y, a, b) + part*set%norm(c)
                            end do
                        end do
                    end do
                end do
            end do
            e(:, :, 2) = e(:, :, 1)
            if (i == 0) then
                do a = 1, 2
                    call fold(block(:, :, 1, a))
                    block(:, :, a, 1) = transpose(block(:, :, a, 1))
                    call fold(block(:, :, a, 1))
                    block(:, :, a, 1) = transpose(block(:, :, a, 1))
                end do
                do x = set%pitch%passing*nk + 1, n
                    block(x, x, 1, 1) = 1
                end do
            end if
            d = d + block(:, :, 2, 2)
            call dgetrf(n, n, d, n, o%pivot(:, i + 1, iv), info)
            if (info == 0) then
                o%gain(:, :, i + 1, iv) = block(:, :, 2, 1)
                call dgetrs('N', n, n, d, n, o%pivot(:, i + 1, iv), o%gain(:, :, i + 1, iv), n, &
                    info)
            end if
            status = merge(DK_ISLAND_OK, DK_ISLAND_SINGULAR, info == 0)
            if (info /= 0) return
            o%lu(:, :, i + 1, iv) = d
            o%upper(:, :, i, iv) = block(:, :, 1, 2)
            d = block(:, :, 1, 1)
            call dgemm('N', 'N', n, n, n, -1.0_dp, block(:, :, 1, 2), n, &
                o%gain(:, :, i + 1, iv), n, 1.0_dp, d, n)
        end do
        call dgetrf(n, n, d, n, o%pivot(:, 0, iv), info)
        status = merge(DK_ISLAND_OK, DK_ISLAND_SINGULAR, info == 0)
        o%lu(:, :, 0, iv) = d
    contains
        subroutine bracket(i, e)
            ! int over the pitch and mean over xi of S (test)_xi solution
            integer, intent(in) :: i
            real(dp), intent(out) :: e(:, :)
            integer :: l, m, c
            do m = 1, nl
                do l = 1, nl
                    row = 0
                    if (any(abs(r(l, m, :, i)) > 0)) then
                        do c = 1, nk
                            row = row + r(l, m, c, i)*set%coupling(:, :, c)
                        end do
                    end if
                    e((l - 1)*nk + 1:l*nk, (m - 1)*nk + 1:m*nk) = row
                end do
            end do
        end subroutine bracket

        subroutine fold(a)
            ! At p = 0 the solution is odd in the direction and vanishes for trapped particles
            real(dp), intent(inout) :: a(:, :)
            integer :: half
            half = set%pitch%passing*nk
            a(1:half, :) = a(1:half, :) - a(half + 1:2*half, :)
            a(half + 1:, :) = 0
        end subroutine fold
    end subroutine factor

    subroutine back_substitution(set, o, iv, g)
        type(setting_t), intent(in) :: set
        type(species_t), intent(in) :: o
        integer, intent(in) :: iv
        real(dp), intent(inout) :: g(set%n, 0:set%np)
        integer :: i, n, half, info
        n = set%n; half = set%pitch%passing*set%nk
        g(1:half, 0) = g(1:half, 0) - g(half + 1:2*half, 0)
        g(half + 1:, 0) = 0
        do i = set%np, 0, -1
            if (i < set%np) call dgemm('N', 'N', n, 1, n, -1.0_dp, o%upper(1, 1, i, iv), n, &
                g(1, i + 1), n, 1.0_dp, g(1, i), n)
            call dgetrs('N', n, 1, o%lu(1, 1, i, iv), n, o%pivot(1, i, iv), g(1, i), n, info)
        end do
        do i = 1, set%np
            call dgemm('N', 'N', n, 1, n, -1.0_dp, o%gain(1, 1, i, iv), n, g(1, i - 1), n, 1.0_dp, &
                g(1, i), n)
        end do
        g(half + 1:2*half, 0) = -g(1:half, 0)
    end subroutine back_substitution

    subroutine load(set, q, s, g)
        ! Weak form of the values s(p_i, k) at point q in pitch
        type(setting_t), intent(in) :: set
        integer, intent(in) :: q
        real(dp), intent(in) :: s(0:, :)
        real(dp), intent(inout) :: g(set%nk, set%pitch%n, 0:set%np)
        integer :: a, k, l
        associate (t => set%pitch)
            do a = 1, size(t%dof, 1)
                l = t%dof(a, q)
                do k = 1, set%nk
                    g(k, l, :) = g(k, l, :) + t%weight(q)*t%value(a, q)*set%norm(k)*s(:, k)
                end do
            end do
        end associate
    end subroutine load

    subroutine momentum_source(set, o, iv, rate, u, g)
        ! Collisions with a species that flows with u(x, c, k)
        type(setting_t), intent(in) :: set
        type(species_t), intent(in) :: o
        integer, intent(in) :: iv
        real(dp), intent(in) :: rate, u(-set%np:, :, :)
        real(dp), intent(inout) :: g(:, :, :)
        real(dp) :: s(0:set%np, set%nk)
        integer :: q
        do q = 1, size(set%pitch%lambda)
            call dgemm('N', 'N', set%np + 1, set%nk, (2*set%np + 1)*flows, 2*rate*set%strength, &
                o%flow(0, -set%np, 1, q, iv), set%np + 1, u, (2*set%np + 1)*flows, 0.0_dp, s, &
                set%np + 1)
            s(0, :) = s(0, :)/2 ! the other half belongs to p < 0
            call load(set, q, s, g)
        end do
    end subroutine momentum_source

    subroutine solve(set, o, phi, external, u, g, status)
        type(setting_t), intent(in), target :: set
        type(species_t), intent(inout), target :: o
        real(dp), intent(in) :: phi(-set%np:, :), external(-set%np:, :, :)
        real(dp), intent(inout) :: u(-set%np:, :, :)
        real(dp), allocatable, intent(inout) :: g(:, :, :, :)
        integer, intent(out) :: status
        real(dp), parameter :: accuracy = 1e-7_dp
        real(dp), allocatable :: base(:, :, :, :), s(:, :, :), slope(:, :), rhs(:, :, :), x(:), &
            mass(:, :)
        type(momentum_operator_t) :: operator
        real(dp) :: residual
        integer :: iv, q, k, info, iterations, failed
        if (.not. allocated(o%lu)) then
            allocate (o%lu(set%n, set%n, 0:set%np, set%nv), o%gain(set%n, set%n, set%np, set%nv), &
                o%upper(set%n, set%n, 0:set%np - 1, set%nv), o%pivot(set%n, 0:set%np, set%nv))
        end if
        allocate (base(set%nk, set%pitch%n, 0:set%np, set%nv), source=0.0_dp)
        ! Products on p >= 0
        mass = set%mass(0:, 0:); mass(1, 1) = mass(1, 1)/2
        failed = 0
        !$omp parallel do default(none) shared(set, o, phi, external, base, mass) &
        !$omp private(iv, s, slope, q, k, info) reduction(max:failed) schedule(dynamic)
        do iv = 1, set%nv
            call factor(set, o, iv, phi, info)
            failed = max(failed, info)
            allocate (s(0:set%np, set%nk, size(set%pitch%lambda)), slope(0:set%np, set%nk))
            call stream(set, o, iv, phi, s)
            do q = 1, size(s, 3)
                slope(:, 1) = 0
                do k = 2, set%nk, 2
                    slope(:, k) = k/2*s(:, k + 1, q)
                    slope(:, k + 1) = -k/2*s(:, k, q)
                end do
                call load(set, q, set%sense*o%gradient(iv)*matmul(mass, slope), base(:, :, :, iv))
            end do
            deallocate (s, slope)
            if (o%rate(iv) > o%self(iv)) call momentum_source(set, o, iv, o%rate(iv) - o%self(iv), &
                external, base(:, :, :, iv))
        end do
        !$omp end parallel do
        status = failed
        if (failed /= 0) return
        operator%set => set; operator%species => o
        g = base
        call substitute()
        rhs = u
        call moments(set, o, g, o%self, rhs)
        x = reshape(u, [size(u)])
        call real_gmres(operator, reshape(rhs, [size(rhs)]), x, accuracy, 200, 60, info, &
            iterations, residual)
        status = merge(DK_ISLAND_OK, DK_ISLAND_NO_CONVERGENCE, info == KRYLOV_OK)
        if (info /= KRYLOV_OK) return
        u = reshape(x, shape(u))
        g = base
        !$omp parallel do default(none) shared(set, o, u, g) private(iv)
        do iv = 1, set%nv
            call momentum_source(set, o, iv, o%self(iv), u, g(:, :, :, iv))
        end do
        !$omp end parallel do
        call substitute()
    contains
        subroutine substitute()
            !$omp parallel do default(none) shared(set, o, g) private(iv)
            do iv = 1, set%nv
                call back_substitution(set, o, iv, g(:, :, :, iv))
            end do
            !$omp end parallel do
        end subroutine substitute
    end subroutine solve

    subroutine momentum_apply(self, input, output)
        !! Flow minus the flow that the response to its collisions has
        class(momentum_operator_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        type(setting_t), pointer :: set
        type(species_t), pointer :: o
        real(dp), allocatable :: g(:, :, :, :), u(:, :, :), w(:, :, :)
        integer :: iv
        set => self%set; o => self%species
        allocate (g(set%nk, set%pitch%n, 0:set%np, set%nv), source=0.0_dp)
        u = reshape(input, [2*set%np + 1, flows, set%nk])
        w = u
        !$omp parallel do default(none) shared(set, o, u, g) private(iv)
        do iv = 1, set%nv
            call momentum_source(set, o, iv, o%self(iv), u, g(:, :, :, iv))
            call back_substitution(set, o, iv, g(:, :, :, iv))
        end do
        !$omp end parallel do
        call moments(set, o, g, o%self, w)
        output = reshape(u - w, [size(u)])
    end subroutine momentum_apply

    subroutine at_pitch(set, g, q, f)
        ! g(p_i, k) at point q in pitch, half of it at p = 0, which p < 0 shares
        type(setting_t), intent(in) :: set
        real(dp), intent(in) :: g(set%nk, set%pitch%n, 0:set%np)
        integer, intent(in) :: q
        real(dp), intent(out) :: f(0:, :)
        integer :: a, k
        f = 0
        associate (t => set%pitch)
            do a = 1, size(t%dof, 1)
                do k = 1, set%nk
                    f(:, k) = f(:, k) + t%value(a, q)*g(k, t%dof(a, q), :)
                end do
            end do
        end associate
        f(0, :) = f(0, :)/2
    end subroutine at_pitch

    subroutine moments(set, o, g, rate, u)
        ! Flows u(x, c, k) along the field, weighted with the rate of each speed
        type(setting_t), intent(in) :: set
        type(species_t), intent(in) :: o
        real(dp), intent(in) :: g(:, :, :, :), rate(:)
        real(dp), intent(inout) :: u(:, :, :)
        real(dp) :: f(0:set%np, set%nk), sum1(2*set%np + 1, flows, set%nk)
        integer :: iv, q, n
        n = 2*set%np + 1
        sum1 = 0
        !$omp parallel do collapse(2) default(none) shared(set, o, g, rate, n) private(iv, q, f) &
        !$omp reduction(+:sum1)
        do iv = 1, set%nv
            do q = 1, size(set%pitch%lambda)
                call at_pitch(set, g(:, :, :, iv), q, f)
                call dgemm('T', 'N', n*flows, set%nk, set%np + 1, set%w(iv)*set%v(iv)*rate(iv) &
                    *set%pitch%weight(q)/4, o%flow(0, -set%np, 1, q, iv), set%np + 1, f, &
                    set%np + 1, 1.0_dp, sum1, n*flows)
            end do
        end do
        !$omp end parallel do
        sum1 = (sum1 + sum1(n:1:-1, :, :))/(2*sum(set%w*rate*set%v**2)/3)
        do q = 1, set%nk
            u(:, :, q) = matmul(set%inverse, sum1(:, :, q))
        end do
    end subroutine moments

    subroutine density(set, o, g, n)
        ! Part of the density that g carries over the density far away
        type(setting_t), intent(in) :: set
        type(species_t), intent(in) :: o
        real(dp), intent(in) :: g(:, :, :, :)
        real(dp), intent(out) :: n(:, :)
        real(dp) :: f(0:set%np, set%nk), sum1(2*set%np + 1, set%nk)
        integer :: iv, q, m
        m = 2*set%np + 1
        sum1 = 0
        !$omp parallel do collapse(2) default(none) shared(set, o, g, m) private(iv, q, f) &
        !$omp reduction(+:sum1)
        do iv = 1, set%nv
            do q = 1, size(set%pitch%lambda)
                call at_pitch(set, g(:, :, :, iv), q, f)
                call dgemm('T', 'N', m, set%nk, set%np + 1, set%w(iv)*set%pitch%weight(q)/4, &
                    o%density(0, -set%np, q, iv), set%np + 1, f, set%np + 1, 1.0_dp, sum1, m)
            end do
        end do
        !$omp end parallel do
        n = matmul(set%inverse, sum1 - sum1(m:1:-1, :))/set%volume
    end subroutine density

    subroutine project(set, o, g, cosine, sine)
        ! Current that the island feels: only passing particles move along the perturbed field
        type(setting_t), intent(in) :: set
        type(species_t), intent(in) :: o
        real(dp), intent(in) :: g(:, :, :, :)
        real(dp), intent(out) :: cosine, sine
        real(dp) :: f(0:set%np, set%nk), part(2), width(0:set%np)
        integer :: iv, q
        width = sum(set%mass(:, 0:), 1)
        part = 0
        do iv = 1, set%nv
            do q = 1, size(set%pitch%lambda)
                call at_pitch(set, g(:, :, :, iv), q, f)
                part = part + 2*set%w(iv)*set%v(iv)*set%pitch%weight(q)/4*o%mean(1, q, iv) &
                    *set%pitch%direction(q)*matmul(width, f(:, 2:3))/2
            end do
        end do
        cosine = o%sign*part(1); sine = o%sign*part(2)
    end subroutine project

    subroutine anderson(k, history, x, fx)
        ! Next iterate of x = f(x) from the last ones, history(:, 1 or 2, age): x and f(x) - x
        integer, intent(in) :: k
        real(dp), intent(inout) :: history(:, :, 0:), x(:, :)
        real(dp), intent(in) :: fx(:, :)
        real(dp), parameter :: first = 0.6_dp, floor = 1e-13_dp
        real(dp) :: gram(ubound(history, 3), ubound(history, 3)), c(ubound(history, 3), 1)
        integer :: i, j, m, info, pivot(ubound(history, 3))
        do i = ubound(history, 3), 1, -1
            history(:, :, i) = history(:, :, i - 1)
        end do
        history(:, 1, 0) = reshape(x, [size(x)]); history(:, 2, 0) = reshape(fx - x, [size(x)])
        m = min(k - 1, ubound(history, 3))
        if (m == 0) then
            x = x + first*(fx - x)
            return
        end if
        do j = 1, m
            do i = 1, m
                gram(i, j) = sum((history(:, 2, 0) - history(:, 2, i)) &
                    *(history(:, 2, 0) - history(:, 2, j)))
            end do
            c(j, 1) = sum((history(:, 2, 0) - history(:, 2, j))*history(:, 2, 0))
        end do
        do j = 1, m
            gram(j, j) = gram(j, j)*(1 + floor)
        end do
        call dgetrf(m, m, gram, size(gram, 1), pivot, info)
        call dgetrs('N', m, 1, gram, size(gram, 1), pivot, c, size(c, 1), info)
        x = fx
        do j = 1, m
            x = x - c(j, 1)*reshape(history(:, 1, 0) - history(:, 1, j) + history(:, 2, 0) &
                - history(:, 2, j), shape(x))
        end do
    end subroutine anderson
end module milca_dk_island
