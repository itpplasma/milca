module milca_runaway_kinetics
    !! Relativistic electrons on one flux surface of any nested field (docs/runaway-kinetics.md).
    !! f(p, lambda, sigma) with p = momentum/(m c), lambda = (1 - xi^2)/b, b = B/Bmax and sigma the
    !! sign of the parallel velocity is constant along the field line. The average over the surface
    !! leaves S(lambda) = <sqrt(1 - lambda b)>, <b^3 sqrt(1 - lambda b)>, <b> and <b^2>.
    !! Time in units of tau_c = m c/(e E_c), field E = <E.B>/<B> in units of E_c.
    !!
    !! Galerkin method with continuous elements in p and xi_0 = sigma sqrt(1 - lambda bmin). The
    !! constant is a test function, so that the number of electrons changes by the flux at the
    !! largest momentum only. Elimination from the largest momentum downwards keeps the relative
    !! accuracy of the tail, however small it is.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use fortnum_quadrature, only: gauss_legendre, gauss_legendre_ab, gauss_lobatto_legendre
    use milca_beliaev_budker, only: juttner_frequencies, juttner_exchange
    use milca_current_quench_leaves, only: kinetic_collisions, radiation_drag, compton_node_jvp, &
        tritium_share_jvp, field_unit
    use milca_runaway_rates, only: quench_plasma_t, quench_composition, ARGUMENTS, AT_TEMPERATURE, &
        AT_CURRENT, AT_IMPURITY, AT_FIELD, AT_HYDROGEN, AT_DREICER, AT_LOSS, &
        AT_TRITIUM, AT_PHOTONS, RATES, RATE_FIELD, &
        RATE_RUNAWAY, local_rates, runaway_threshold, current_unit
    implicit none
    private
    public :: runaway_surface_t, runaway_surface, kinetic_medium_t, runaway_kinetics_t, &
        runaway_rates_t
    public :: kinetics_build, kinetics_operator, kinetics_solve, kinetics_rates, kinetics_step, &
        kinetics_cooling, kinetics_dreicer
    public :: kinetics_maxwell, kinetics_density, kinetics_current, kinetics_mass, &
        kinetics_frequencies, kinetics_medium

    real(dp), parameter :: pi = acos(-1.0_dp), rest = 510998.95_dp   ! m c^2 [eV]
    !> Degree of the elements, points of the quadrature in momentum and pitch
    integer, parameter :: deg = 4, nq = 7, nx = 10

    !> Averages of the surface and matrices of the pitch elements
    type :: runaway_surface_t
        integer :: n = 0                        !! unknowns in pitch
        real(dp) :: b1 = 1, b2 = 1              !! <b>, <b^2>
        real(dp) :: trapping = 0                !! |xi_0| below which electrons are trapped
        real(dp), allocatable :: b(:), weight(:)
        real(dp), allocatable :: xi(:)          !! xi_0 of the unknowns
        !> Matrices (test, trial) of <b/|xi|>, deflection, acceleration in p and lambda, radiation
        !! in p and lambda
        real(dp), allocatable :: mass(:, :), deflect(:, :), push(:, :), turn(:, :), drag(:, :), &
            narrow(:, :)
        !> <b>, <b/|xi|> and lambda <b^4/|xi|> per d xi_0 of the co-moving passing electrons at the
        !! points of the quadrature, with its weights
        real(dp), allocatable :: leave(:, :, :)
        real(dp), allocatable :: flow(:)        !! first Legendre moment over b
        !> Elements: ends in xi_0, unknowns, -1 counter-moving, 0 trapped, 1 co-moving
        real(dp), allocatable :: edge(:, :)
        integer, allocatable :: node(:, :), part(:)
    end type runaway_surface_t

    !> Background: temperature over m c^2, Coulomb logarithms of thermal and relativistic
    !! electrons, densities of free electrons and impurity ions [1e20 m^-3], charges, screening as
    !! in quench_plasma_t, field at Bmax [T]
    type :: kinetic_medium_t
        real(dp) :: theta = 0, lam0 = 0, lamc = 0, ne = 0, zeff = 1, nz = 0, z = 0, zn = 0
        real(dp) :: screen(3) = 0, excite(3) = 0, field = 0
        logical :: recoil = .true.  !! momentum returned by the bulk. false: test particles only
    end type kinetic_medium_t

    type :: runaway_kinetics_t
        type(runaway_surface_t) :: surface
        integer :: elements = 0, unknowns = 0   !! unknowns: 0 (p = 0) to this number
        real(dp), allocatable :: edge(:), p(:)  !! ends of the elements, momenta of the nodes
        real(dp), allocatable :: pq(:, :)       !! points of the quadrature
        integer :: rows = 0                     !! elements that exchange momentum with the bulk
        real(dp), allocatable :: exchange(:, :, :)
        !> Factors of the operator
        logical :: anchored = .false., recoil = .false.
        real(dp) :: d0 = 0
        real(dp), allocatable :: d(:, :, :), below(:, :, :), above(:, :, :), outflow(:)
        integer, allocatable :: pivot(:, :), small_pivot(:)
        real(dp), allocatable :: couple(:, :), response(:, :), small(:, :)
    end type runaway_kinetics_t

    type :: runaway_rates_t
        integer :: status = 1
        real(dp) :: primary = 0         !! Dreicer mechanism, per electron and tau_c
        real(dp) :: growth = 0          !! avalanche, per runaway electron and tau_c
        real(dp) :: tritium = 0         !! share of the decays that run away
        real(dp) :: compton = 0         !! cross section per electron over pi r_0^2 in ITER
        real(dp) :: current = 0         !! <j.B>/<B> over e c n_e
        !> Steady distribution of density 1 and probability to run away
        real(dp), allocatable :: f(:), probability(:)
    end type runaway_rates_t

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
        subroutine dgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: ta, tb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface

contains

    subroutine runaway_surface(b, weight, narrowest, refine, self)
        !! b: field at points of the surface in any unit, weight: their share of the volume,
        !! narrowest: 1 - xi_0 of the smallest element, refine: elements relative to the standard
        real(dp), intent(in) :: b(:), weight(:), narrowest
        integer, intent(in) :: refine
        type(runaway_surface_t), intent(out) :: self
        real(dp), allocatable :: cut(:)
        real(dp) :: bottom, xt, x, lambda, s1, s3, root, h, xq(nx), wq(nx), phi(0:deg), dphi(0:deg)
        real(dp) :: node(0:deg), w, both, side, slope
        integer :: e, q, i, j, k, m, n, elements, trapped, at, to
        self%b = b/maxval(b); self%weight = weight/sum(weight)
        self%b1 = sum(self%weight*self%b); self%b2 = sum(self%weight*self%b**2)
        bottom = minval(self%b)
        xt = sqrt(1 - bottom)
        if (xt < 1.0e-6_dp) xt = 0
        self%trapping = xt
        ! 1 - |xi_0| of the passing elements. They shrink towards the beam and, for the logarithmic
        ! singularity, towards the trapping boundary
        cut = [1 - xt]
        do while (cut(1) > narrowest)
            cut = [cut(1)/3, cut]
        end do
        cut = [0.0_dp, cut]
        k = size(cut)
        if (xt > 0) cut = [cut(:k - 1), cut(k) - (cut(k) - cut(k - 1))*[0.3_dp, 0.06_dp], cut(k)]
        call divide(cut, refine)
        k = size(cut) - 1
        trapped = merge(4*refine, 0, xt > 0)
        elements = 2*k + trapped
        allocate (self%edge(2, elements), self%part(elements), self%node(0:deg, elements))
        self%edge(:, :k) = reshape([(cut(e) - 1, cut(e + 1) - 1, e=1, k)], [2, k])
        self%edge(:, elements - k + 1:) = reshape([(1 - cut(e + 1), 1 - cut(e), &
            e=k, 1, -1)], [2, k])
        self%part = 1; self%part(:k) = -1
        if (xt > 0) then
            cut = xt*[0.0_dp, 0.5_dp, 0.8_dp, 0.96_dp, 1.0_dp]
            call divide(cut, refine)
            self%edge(:, k + 1:k + trapped) = reshape([(cut(e), cut(e + 1), e=1, trapped)], &
                [2, trapped])
            self%part(k + 1:k + trapped) = 0
        end if
        ! Counter-moving, trapped and co-moving electrons share the unknown at the boundary
        n = 0
        do e = 1, elements
            if (e == 1 .or. e == k + 1 .and. xt > 0) then
                n = n + 1
                self%node(0, e) = n
            else if (e == k + trapped + 1) then
                self%node(0, e) = k*deg + 1
            else
                self%node(0, e) = self%node(deg, e - 1)
            end if
            do i = 1, deg
                if (e == k + trapped .and. xt > 0 .and. i == deg) then
                    self%node(i, e) = k*deg + 1
                else
                    n = n + 1
                    self%node(i, e) = n
                end if
            end do
        end do
        self%n = n
        allocate (self%xi(n), self%flow(n), self%mass(n, n), self%deflect(n, n), self%push(n, n), &
            self%turn(n, n), self%drag(n, n), self%narrow(n, n), &
            self%leave(3, nx, elements))
        self%flow = 0; self%mass = 0; self%deflect = 0; self%push = 0; self%turn = 0
        self%drag = 0; self%narrow = 0; self%leave = 0
        do e = 1, elements
            node = nodes_of(self%edge(1, e), self%edge(2, e))
            self%xi(self%node(:, e)) = node
            call gauss_legendre_ab(nx, self%edge(1, e), self%edge(2, e), xq, wq)
            side = merge(-1, 1, self%part(e) < 0)
            both = merge(2, 1, self%part(e) == 0)   ! trapped electrons of both signs are equal
            do q = 1, nx
                x = xq(q); w = wq(q)
                call lagrange_weights(deg + 1, x, node, phi)
                call lagrange_deriv_weights(deg + 1, x, node, dphi)
                lambda = (1 - x**2)/bottom; slope = 2*abs(x)/bottom    ! |d lambda/d xi_0|
                s1 = 0; s3 = 0
                if (self%part(e) == 1) self%leave(1, q, e) = self%b1*slope*w
                do m = 1, size(self%b)
                    if (lambda*self%b(m) >= 1) cycle
                    root = self%weight(m)*sqrt(1 - lambda*self%b(m))
                    s1 = s1 + root
                    s3 = s3 + root*self%b(m)**3
                    if (self%part(e) == 1) self%leave(2:, q, e) = self%leave(2:, q, e) + slope*w &
                        *self%weight(m)**2/root*[self%b(m), lambda*self%b(m)**4]
                end do
                do j = 0, deg
                    to = self%node(j, e)
                    if (self%part(e) /= 0) self%flow(to) = self%flow(to) &
                        + 0.75_dp*side*slope*w*phi(j)
                    do i = 0, deg
                        at = self%node(i, e)
                        h = phi(i)*dphi(j) + dphi(i)*phi(j)
                        ! <b/|xi|> = -2 dS/d lambda by parts, since S is smoother
                        self%mass(at, to) = self%mass(at, to) - 2*both*side*s1*h*w
                        self%drag(at, to) = self%drag(at, to) + 2*both*s3*(slope*phi(i)*phi(j) &
                            - side*lambda*h)*w
                        self%deflect(at, to) = self%deflect(at, to) + both*2*lambda*s1/slope &
                            *dphi(i)*dphi(j)*w
                        self%narrow(at, to) = self%narrow(at, to) + both*2*side*lambda*s3*dphi(i) &
                            *phi(j)*w
                        if (self%part(e) == 0) cycle
                        self%push(at, to) = self%push(at, to) + side*self%b1*slope*phi(i)*phi(j)*w
                        self%turn(at, to) = self%turn(at, to) + 2*self%b1*lambda*dphi(i)*phi(j)*w
                    end do
                end do
            end do
        end do
        self%mass(1, 1) = self%mass(1, 1) + 2
        at = self%node(deg, elements)
        self%mass(at, at) = self%mass(at, at) + 2
    end subroutine runaway_surface

    subroutine divide(cut, parts)
        real(dp), allocatable, intent(inout) :: cut(:)
        integer, intent(in) :: parts
        integer :: i, j
        cut = [((cut(i) + (cut(i + 1) - cut(i))*j/parts, j=0, parts - 1), i=1, size(cut) - 1), &
            cut(size(cut))]
    end subroutine divide

    function nodes_of(from, to) result(x)
        real(dp), intent(in) :: from, to
        real(dp) :: x(0:deg), w(0:deg)
        call gauss_lobatto_legendre(deg + 1, x, w)
        x = from + (to - from)*(1 + x)/2
        x(0) = from; x(deg) = to
    end function nodes_of

    subroutine kinetics_build(surface, coldest, hottest, largest, refine, self)
        !! Range of the temperature [eV], largest momentum over m c, refine: elements relative to
        !! the standard
        type(runaway_surface_t), intent(in) :: surface
        real(dp), intent(in) :: coldest, hottest, largest
        integer, intent(in) :: refine
        type(runaway_kinetics_t), intent(out) :: self
        real(dp) :: thermal, h, p, w(nq)
        integer :: e, i, j
        self%surface = surface
        thermal = sqrt(2*coldest/rest)
        ! Uniform in the core of the coldest Maxwellian, then in constant ratio. A Maxwellian falls
        ! by exp(-6) per element at most until it is negligible: polynomials do not follow more
        self%edge = [0.0_dp]
        p = 0
        do while (p < largest)
            h = max(0.6_dp*thermal, 0.22_dp*p)
            if (p < 10*thermal) h = min(h, 3*thermal**2/max(p, thermal))
            p = p + h
            if (p + 0.5_dp*h > largest) p = largest
            self%edge = [self%edge, p]
        end do
        call divide(self%edge, refine)
        self%elements = size(self%edge) - 1
        self%unknowns = self%elements*deg*surface%n
        allocate (self%p(0:self%elements*deg), self%pq(nq, self%elements))
        do e = 1, self%elements
            self%p((e - 1)*deg:e*deg) = nodes_of(self%edge(e), self%edge(e + 1))
            call gauss_legendre_ab(nq, self%edge(e), self%edge(e + 1), self%pq(:, e), w)
        end do
        self%rows = count(self%edge(:self%elements) < sqrt((1 + 50*hottest/rest)**2 - 1))
        allocate (self%exchange(4, nq*self%elements, nq*self%rows))
        !$omp parallel do private(i, j)
        do j = 1, nq*self%rows
            do i = 1, nq*self%elements
                call juttner_exchange(self%pq(1 + modulo(j - 1, nq), 1 + (j - 1)/nq), &
                    self%pq(1 + modulo(i - 1, nq), 1 + (i - 1)/nq), self%exchange(:, i:i, j))
            end do
        end do
    end subroutine kinetics_build

    type(kinetic_medium_t) function kinetics_medium(plasma, u) result(medium)
        !! The background of the local laws with their arguments u
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp) :: slope
        associate (m => medium)
            call quench_composition(plasma, u, m%z, slope, m%ne, m%zeff, m%lam0, m%lamc)
            m%theta = exp(u(AT_TEMPERATURE))/rest
            m%nz = u(AT_IMPURITY); m%zn = plasma%zn; m%field = u(AT_FIELD)
            m%screen = plasma%screen; m%excite = plasma%excite
        end associate
    end function kinetics_medium

    subroutine kinetics_frequencies(medium, p, nus, nud, norm)
        !! Friction dp/dt = -nus p and deflection nud per tau_c at increasing momenta, norm of the
        !! Maxwellian
        type(kinetic_medium_t), intent(in) :: medium
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: nus(:), nud(:), norm
        real(dp) :: free(size(p)), spread(size(p))
        call juttner_frequencies(medium%theta, p, free, spread, norm)
        associate (m => medium, a => medium%screen, b => medium%excite)
            call kinetic_collisions(m%lamc, m%ne, m%zeff, m%nz, m%z, m%zn, a(1), a(2), a(3), b(1), &
                b(2), b(3), log(p), m%theta, m%lam0, free, spread, nus, nud)
        end associate
    end subroutine kinetics_frequencies

    subroutine kinetics_operator(self, medium, field, shift, scale, anchored, status)
        !! Factors of shift*mass - scale*A, with A the change of f per tau_c by the electric field
        !! (field over E_c), collisions and radiation. anchored: f at p = 0 is given
        type(runaway_kinetics_t), intent(inout) :: self
        type(kinetic_medium_t), intent(in) :: medium
        real(dp), intent(in) :: field, shift, scale
        logical, intent(in) :: anchored
        integer, intent(out) :: status
        real(dp) :: nus(nq*self%elements), nud(nq*self%elements), norm, syn, br0, br1, drag, p, r(8)
        real(dp) :: xq(nq), wq(nq), node(0:deg), phi(0:deg), dphi(0:deg), gamma, bremsstrahlung, &
            xi(nx), wq_xi(nx), flux
        real(dp), allocatable :: block(:, :)
        integer :: e, q, a, c, n, m, i, info, last
        n = self%surface%n; m = deg*n; last = m - n + 1
        self%anchored = anchored
        if (.not. allocated(self%d)) allocate (self%d(m, m, self%elements), &
            self%below(m, n, self%elements), self%above(n, m, self%elements), &
            self%pivot(m, self%elements), self%outflow(0:self%unknowns))
        self%d = 0; self%below = 0; self%above = 0; self%d0 = 0; self%outflow = 0
        call kinetics_frequencies(medium, reshape(self%pq, [size(self%pq)]), nus, nud, norm)
        call radiation_drag(medium%lamc, medium%ne, medium%nz, medium%z, medium%zn, medium%field, &
            syn, br0, br1)
        !$omp parallel do private(e, q, a, c, i, r, xq, wq, node, phi, dphi, gamma, &
        !$omp& bremsstrahlung, drag, p, block, xi, wq_xi, flux)
        do e = 1, self%elements
            allocate (block(0:m + n - 1, 0:m + n - 1))
            block = 0
            node = self%p((e - 1)*deg:e*deg)
            call gauss_legendre_ab(nq, self%edge(e), self%edge(e + 1), xq, wq)
            do c = 0, deg
                do a = 0, deg
                    r = 0
                    do q = 1, nq
                        p = xq(q); gamma = sqrt(1 + p**2)
                        call lagrange_weights(deg + 1, p, node, phi)
                        call lagrange_deriv_weights(deg + 1, p, node, dphi)
                        i = q + (e - 1)*nq
                        bremsstrahlung = p*(br0 + br1*log(gamma))
                        r(1) = r(1) + wq(q)*p**2*phi(a)*phi(c)
                        r(2) = r(2) + wq(q)*p**2*dphi(a)*phi(c)
                        r(3) = r(3) + wq(q)*p*phi(a)*phi(c)
                        r(4) = r(4) + wq(q)*p**2*dphi(a)*(nus(i)*(p*phi(c) &
                            + gamma*medium%theta*dphi(c)) + bremsstrahlung*phi(c))
                        r(5) = r(5) + wq(q)*p**2*nud(i)*phi(a)*phi(c)
                        r(6) = r(6) + wq(q)*p**3*gamma*syn*dphi(a)*phi(c)
                        r(7) = r(7) + wq(q)*p**2/gamma*syn*phi(a)*phi(c)
                    end do
                    associate (s => self%surface)
                        block(a*n:a*n + n - 1, c*n:c*n + n - 1) = shift*r(1)*s%mass &
                            - scale*(field*(r(2)*s%push + r(3)*s%turn) - r(4)*s%mass &
                            - r(5)*s%deflect - r(6)*s%drag + r(7)*s%narrow)
                    end associate
                end do
            end do
            if (e == self%elements) then
                ! Co-moving electrons leave where the field exceeds the friction
                p = self%edge(e + 1); gamma = sqrt(1 + p**2)
                drag = p*(nus(nq*e) + br0 + br1*log(gamma))
                associate (s => self%surface)
                    do i = 1, size(s%part)
                        node = nodes_of(s%edge(1, i), s%edge(2, i))
                        call gauss_legendre_ab(nx, s%edge(1, i), s%edge(2, i), xi, wq_xi)
                        do q = 1, nx
                            flux = p**2*(field*s%leave(1, q, i) - drag*s%leave(2, q, i) &
                                - p*gamma*syn*s%leave(3, q, i))
                            if (flux <= 0) cycle
                            call lagrange_weights(deg + 1, xi(q), node, phi)
                            do c = 0, deg
                                block(m - 1 + s%node(:, i), m - 1 + s%node(c, i)) = scale*flux &
                                    *phi*phi(c) + block(m - 1 + s%node(:, i), m - 1 + s%node(c, i))
                            end do
                            associate (to => self%unknowns - n + s%node(:, i))
                                self%outflow(to) = self%outflow(to) + pi*flux*phi
                            end associate
                        end do
                    end do
                end associate
            end if
            !$omp critical
            self%d(:, :, e) = self%d(:, :, e) + block(n:, n:)
            if (e == 1) then
                ! Electrons at p = 0 have no pitch: one unknown
                self%d0 = sum(block(:n - 1, :n - 1))
                self%below(:, 1, 1) = sum(block(n:, :n - 1), 2)
                self%above(1, :, 1) = sum(block(:n - 1, n:), 1)
            else
                self%d(last:, last:, e - 1) = self%d(last:, last:, e - 1) + block(:n - 1, :n - 1)
                self%below(:, :, e) = block(n:, :n - 1)
                self%above(:, :, e) = block(:n - 1, n:)
            end if
            !$omp end critical
            deallocate (block)
        end do
        status = 0
        do e = self%elements, 1, -1
            call dgetrf(m, m, self%d(1, 1, e), m, self%pivot(1, e), info)
            if (info /= 0) status = 1
            call dgetrs('N', m, merge(1, n, e == 1), self%d(1, 1, e), m, self%pivot(1, e), &
                self%below(1, 1, e), m, info)
            if (e > 1) call dgemm('N', 'N', n, n, m, -1.0_dp, self%above(1, 1, e), n, &
                self%below(1, 1, e), m, 1.0_dp, self%d(last, last, e - 1), m)
        end do
        self%d0 = self%d0 - dot_product(self%above(1, :, 1), self%below(:, 1, 1))
        self%recoil = medium%recoil
        if (self%recoil) call add_exchange(self, medium, norm, scale, status)
    end subroutine kinetics_operator

    subroutine add_exchange(self, medium, norm, scale, status)
        !! Momentum that the bulk receives from f: a matrix of low rank, since it acts on the first
        !! Legendre degree and at thermal momenta only
        type(runaway_kinetics_t), intent(inout) :: self
        type(kinetic_medium_t), intent(in) :: medium
        real(dp), intent(in) :: norm, scale
        integer, intent(inout) :: status
        real(dp) :: xq(nq), wq(nq), node(0:deg), phi(0:deg), dphi(0:deg), maxwell, p, gamma, w
        real(dp) :: weight(nq*self%elements), value(0:deg, nq*self%elements), &
            slope(0:deg, nq*self%elements)
        real(dp), allocatable :: kernel(:, :)
        integer :: e, q, i, j, k, r, c, n, rank, info
        n = self%surface%n; rank = self%rows*deg
        allocate (kernel(0:rank, 0:self%elements*deg))
        kernel = 0
        do e = 1, self%elements
            node = self%p((e - 1)*deg:e*deg)
            call gauss_legendre_ab(nq, self%edge(e), self%edge(e + 1), xq, wq)
            do q = 1, nq
                i = q + (e - 1)*nq
                call lagrange_weights(deg + 1, xq(q), node, phi)
                call lagrange_deriv_weights(deg + 1, xq(q), node, dphi)
                weight(i) = wq(q)*xq(q)**2
                value(:, i) = phi/xq(q); slope(:, i) = dphi
            end do
        end do
        do j = 1, nq*self%rows
            r = (j - 1)/nq
            p = self%pq(1 + modulo(j - 1, nq), 1 + r)
            maxwell = exp(-p**2/((1 + sqrt(1 + p**2))*medium%theta))
            if (maxwell < 1.0e-30_dp) cycle
            do i = 1, nq*self%elements
                c = (i - 1)/nq
                p = self%pq(1 + modulo(i - 1, nq), 1 + c); gamma = sqrt(1 + p**2)
                w = medium%lam0/(medium%lamc*norm)*weight(i)*weight(j)*maxwell
                associate (x => self%exchange(:, i, j))
                    do k = 0, deg
                        ! Slope of f over the Maxwellian, times the Maxwellian
                        kernel(r*deg:r*deg + deg, c*deg + k) = kernel(r*deg:r*deg + deg, &
                            c*deg + k) + w*((slope(k, i) + p**2/(gamma*medium%theta)*value(k, i)) &
                            *(slope(:, j)*x(1) + value(:, j)*x(3)) &
                            + value(k, i)*(slope(:, j)*x(2) + value(:, j)*x(4)))
                    end do
                end associate
            end do
        end do
        if (.not. allocated(self%couple)) allocate (self%couple(0:self%unknowns, rank), &
            self%response(0:self%unknowns, rank), self%small(rank, rank), self%small_pivot(rank))
        self%couple = 0; self%response = 0
        do i = 1, rank
            self%response((i - 1)*n + 1:i*n, i) = self%surface%flow
            do j = 1, self%elements*deg
                self%couple((j - 1)*n + 1:j*n, i) = -scale*self%surface%b2*kernel(i, j) &
                    *self%surface%flow
            end do
        end do
        call forward(self, rank, self%response, 0.0_dp)
        call dgemm('T', 'N', rank, rank, self%unknowns + 1, 1.0_dp, self%couple, &
            self%unknowns + 1, self%response, self%unknowns + 1, 0.0_dp, self%small, rank)
        do i = 1, rank
            self%small(i, i) = self%small(i, i) + 1
        end do
        call dgetrf(rank, rank, self%small, rank, self%small_pivot, info)
        if (info /= 0) status = 1
    end subroutine add_exchange

    subroutine forward(self, k, x, at_rest)
        !! Solution without the exchange, x: k right-hand sides on entry
        type(runaway_kinetics_t), intent(in) :: self
        integer, intent(in) :: k
        real(dp), intent(inout) :: x(0:self%unknowns, k)
        real(dp), intent(in) :: at_rest
        real(dp) :: y(size(self%d, 1), k)
        integer :: e, n, m, info, from, prev
        n = self%surface%n; m = deg*n
        do e = self%elements, 1, -1
            from = (e - 1)*m + 1; prev = from - n
            y = x(from:from + m - 1, :)
            call dgetrs('N', m, k, self%d(1, 1, e), m, self%pivot(1, e), y, m, info)
            x(from:from + m - 1, :) = y
            if (e > 1) then
                x(prev:from - 1, :) = x(prev:from - 1, :) - matmul(self%above(:, :, e), y)
            else
                x(0, :) = x(0, :) - matmul(self%above(1, :, 1), y)
            end if
        end do
        x(0, :) = x(0, :)/self%d0
        if (self%anchored) x(0, :) = at_rest
        do e = 1, self%elements
            from = (e - 1)*m + 1; prev = from - n
            if (e == 1) then
                do info = 1, k
                    x(1:m, info) = x(1:m, info) - self%below(:, 1, 1)*x(0, info)
                end do
            else
                y(:n, :) = x(prev:from - 1, :)
                call dgemm('N', 'N', m, k, n, -1.0_dp, self%below(1, 1, e), m, y, m, 1.0_dp, &
                    x(from, 1), self%unknowns + 1)
            end if
        end do
    end subroutine forward

    subroutine backward(self, x, at_rest)
        !! The same for the transposed matrix
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(inout) :: x(0:)
        real(dp), intent(in) :: at_rest
        real(dp) :: y(size(self%d, 1), 1)
        integer :: e, n, m, info, from
        n = self%surface%n; m = deg*n
        do e = self%elements, 2, -1
            from = (e - 1)*m + 1
            x(from - n:from - 1) = x(from - n:from - 1) - matmul(x(from:from + m - 1), &
                self%below(:, :, e))
        end do
        x(0) = (x(0) - dot_product(x(1:m), self%below(:, 1, 1)))/self%d0
        if (self%anchored) x(0) = at_rest
        do e = 1, self%elements
            from = (e - 1)*m + 1
            if (e == 1) then
                y(:, 1) = x(1:m) - self%above(1, :, 1)*x(0)
            else
                y(:, 1) = x(from:from + m - 1) - matmul(x(from - n:from - 1), self%above(:, :, e))
            end if
            call dgetrs('T', m, 1, self%d(1, 1, e), m, self%pivot(1, e), y, m, info)
            x(from:from + m - 1) = y(:, 1)
        end do
    end subroutine backward

    subroutine kinetics_solve(self, x, transposed, at_rest)
        !! x: right-hand side on entry, solution on return, at_rest: value at p = 0 if anchored
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(inout) :: x(0:)
        logical, intent(in) :: transposed
        real(dp), intent(in), optional :: at_rest
        real(dp), allocatable :: s(:, :), y(:, :)
        real(dp) :: start
        integer :: rank, i, n, info
        start = 0
        if (present(at_rest)) start = at_rest
        if (transposed) then
            call backward(self, x, start)
        else
            call forward(self, 1, x, start)
        end if
        if (.not. self%recoil) return
        rank = size(self%small, 1); n = self%surface%n
        allocate (s(rank, 1), y(0:self%unknowns, 1))
        if (transposed) then
            s(:, 1) = [(dot_product(self%surface%flow, x((i - 1)*n + 1:i*n)), i=1, rank)]
            call dgetrs('T', rank, 1, self%small, rank, self%small_pivot, s, rank, info)
            y = matmul(self%couple, s)
            call backward(self, y(:, 1), 0.0_dp)
            x = x - y(:, 1)
        else
            s(:, 1) = matmul(x, self%couple)
            call dgetrs('N', rank, 1, self%small, rank, self%small_pivot, s, rank, info)
            x = x - matmul(self%response, s(:, 1))
        end if
    end subroutine kinetics_solve

    function kinetics_mass(self, x) result(y)
        !! Mass matrix times x, the density without its factor pi for the test function 1
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(in) :: x(0:)
        real(dp) :: y(0:self%unknowns)
        y = image(self, x, .false.)
    end function kinetics_mass

    function image(self, x, field) result(y)
        !! x times the mass matrix or the matrix of the change by a field of 1
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(in) :: x(0:)
        logical, intent(in) :: field
        real(dp) :: y(0:self%unknowns)
        real(dp) :: xq(nq), wq(nq), node(0:deg), phi(0:deg), dphi(0:deg)
        real(dp), dimension(0:deg, 0:deg) :: radial, turn
        real(dp), dimension(self%surface%n, 0:deg) :: local, part
        integer :: e, q, a, n
        n = self%surface%n
        y = 0
        do e = 1, self%elements
            node = self%p((e - 1)*deg:e*deg)
            call gauss_legendre_ab(nq, self%edge(e), self%edge(e + 1), xq, wq)
            radial = 0; turn = 0
            do q = 1, nq
                call lagrange_weights(deg + 1, xq(q), node, phi)
                call lagrange_deriv_weights(deg + 1, xq(q), node, dphi)
                do a = 0, deg
                    radial(:, a) = radial(:, a) + wq(q)*xq(q)**2*merge(dphi(a), phi(a), field)*phi
                    turn(:, a) = turn(:, a) + wq(q)*xq(q)*phi(a)*phi
                end do
            end do
            do a = 0, deg
                local(:, a) = at_node(self, x, (e - 1)*deg + a)
            end do
            if (field) then
                part = matmul(self%surface%push, matmul(local, radial)) &
                    + matmul(self%surface%turn, matmul(local, turn))
            else
                part = matmul(self%surface%mass, matmul(local, radial))
            end if
            do a = 0, deg
                if (e == 1 .and. a == 0) then
                    y(0) = y(0) + sum(part(:, 0))
                else
                    associate (to => ((e - 1)*deg + a - 1)*n)
                        y(to + 1:to + n) = y(to + 1:to + n) + part(:, a)
                    end associate
                end if
            end do
        end do
    end function image

    pure function at_node(self, x, i) result(pitch)
        !! Values over the pitch at node i of the momentum
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(in) :: x(0:)
        integer, intent(in) :: i
        real(dp) :: pitch(self%surface%n)
        if (i == 0) then
            pitch = x(0)
        else
            pitch = x((i - 1)*self%surface%n + 1:i*self%surface%n)
        end if
    end function at_node

    real(dp) function kinetics_density(self, f) result(density)
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(in) :: f(0:)
        density = pi*sum(kinetics_mass(self, f))
    end function kinetics_density

    real(dp) function kinetics_current(self, f) result(current)
        !! <j.B>/<B> over e c, positive in the direction of the force
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(in) :: f(0:)
        real(dp) :: xq(nq), wq(nq), phi(0:deg), moment(0:deg)
        integer :: e, q, a
        current = 0
        do e = 1, self%elements
            call gauss_legendre_ab(nq, self%edge(e), self%edge(e + 1), xq, wq)
            moment = [(dot_product(self%surface%flow, at_node(self, f, (e - 1)*deg + a)), a=0, deg)]
            do q = 1, nq
                call lagrange_weights(deg + 1, xq(q), self%p((e - 1)*deg:e*deg), phi)
                current = current + wq(q)*xq(q)**3/sqrt(1 + xq(q)**2)*dot_product(phi, moment)
            end do
        end do
        current = 4*pi/3*self%surface%b2/self%surface%b1*current
    end function kinetics_current

    function kinetics_maxwell(self, theta) result(f)
        !! Maxwell-Juttner distribution of density 1 on the grid
        type(runaway_kinetics_t), intent(in) :: self
        real(dp), intent(in) :: theta
        real(dp) :: f(0:self%unknowns)
        integer :: i, n
        n = self%surface%n
        f(0) = 1
        do i = 1, self%elements*deg
            f((i - 1)*n + 1:i*n) = exp(-self%p(i)**2/((1 + sqrt(1 + self%p(i)**2))*theta))
        end do
        f = f/kinetics_density(self, f)
    end function kinetics_maxwell

    subroutine kinetics_rates(self, medium, field, rates)
        !! Steady generation of runaway electrons: electrons that reach the largest momentum. The
        !! slowest mode decays by the rate of the Dreicer mechanism. Its left eigenvector 1 - P has
        !! the probability P to run away, and a source gives its integral times P
        type(runaway_kinetics_t), intent(inout) :: self
        type(kinetic_medium_t), intent(in) :: medium
        real(dp), intent(in) :: field
        type(runaway_rates_t), intent(out) :: rates
        real(dp), allocatable :: w(:), mass(:)
        real(dp) :: before
        integer :: it
        allocate (rates%f(0:self%unknowns), w(0:self%unknowns))
        do it = 1, 12
            before = rates%primary
            call kinetics_operator(self, medium, field, -before, 1.0_dp, .true., rates%status)
            if (rates%status /= 0) return
            rates%f = 0
            call kinetics_solve(self, rates%f, .false., 1.0_dp)
            rates%f = rates%f/kinetics_density(self, rates%f)
            rates%primary = dot_product(self%outflow, rates%f)
            ! In a time of deflection at the thermal momentum the loss is a small number
            if (abs(rates%primary - before) <= 1.0e-8_dp*max(abs(before), 1.0e-4_dp)) exit
        end do
        if (it > 12) rates%status = 2
        ! w = 1 - P. The equation of P has the flux at the largest momentum as its source
        w = self%outflow/pi
        if (rates%primary > 0) w = w - rates%primary*kinetics_mass(self, spread(1.0_dp, 1, size(w)))
        call kinetics_solve(self, w, .true., 0.0_dp)
        mass = kinetics_mass(self, rates%f)
        rates%probability = (w*sum(mass) - dot_product(w, mass))/(sum(mass) - dot_product(w, mass))
        rates%current = kinetics_current(self, rates%f)
        call source_rates(self, medium, rates)
    end subroutine kinetics_rates

    subroutine source_rates(self, medium, rates)
        type(runaway_kinetics_t), intent(in) :: self
        type(kinetic_medium_t), intent(in) :: medium
        type(runaway_rates_t), intent(inout) :: rates
        integer, parameter :: photons = 16
        real(dp) :: xq(nq), wq(nq), phi(0:deg), x(photons), wx(photons), even(self%surface%n), &
            forward_(self%surface%n), pitch(self%surface%n), p, q_, gamma, slope, total, many
        integer :: e, q, a, i
        call gauss_legendre_ab(photons, 0.0_dp, 1.0_dp, x, wx)
        even = sum(self%surface%mass, 1)/4
        many = (medium%ne + medium%nz*(medium%zn - medium%z))/medium%ne
        do e = 1, self%elements
            ! Collisions at large angles with electrons outside of the bulk
            if (self%edge(e) < 3*sqrt(2*medium%theta)) cycle
            call gauss_legendre_ab(nq, self%edge(e), self%edge(e + 1), xq, wq)
            do q = 1, nq
                p = xq(q); gamma = sqrt(1 + p**2); q_ = log(p)
                call lagrange_weights(deg + 1, p, self%p((e - 1)*deg:e*deg), phi)
                pitch = 0
                do a = 0, deg
                    pitch = pitch + phi(a)*at_node(self, rates%probability, (e - 1)*deg + a)
                end do
                ! Rosenbluth and Putvinski, Nucl. Fusion 37, 1355 (1997), as (2.2) of Embreus et
                ! al., J. Plasma Phys. 84, 905840102 (2018): infinite primary energy along B,
                ! their density proportional to B
                forward_ = knock_on_pitch(self%surface, gamma)
                rates%growth = rates%growth + wq(q)*p/gamma/(2*medium%lamc*(gamma - 1)**2) &
                    *many*dot_product(forward_, pitch)
                ! Isotropic electrons of tritium decays and of Compton scattering
                total = dot_product(even, pitch)
                if (gamma < 1 + 18600/rest) then
                    call tritium_share_jvp(q_, 1.0_dp, slope)
                    rates%tritium = rates%tritium - wq(q)/p*slope*total
                end if
                do i = 1, photons
                    call compton_node_jvp(x(i), q_, 0.0_dp, 1.0_dp, slope)
                    rates%compton = rates%compton - wq(q)/p*wx(i)*slope*total
                end do
            end do
        end do
        ! Secondary electrons above the largest momentum
        gamma = sqrt(1 + self%edge(self%elements + 1)**2)
        rates%growth = rates%growth + many/(2*medium%lamc*(gamma - 1)) &
            *dot_product(knock_on_pitch(self%surface, gamma), &
            at_node(self, rates%probability, self%elements*deg))
    end subroutine source_rates

    function knock_on_pitch(surface, gamma) result(weight)
        !! <b/<b> phi> of the pitch elements at xi^2 = (gamma - 1)/(gamma + 1)
        type(runaway_surface_t), intent(in) :: surface
        real(dp), intent(in) :: gamma
        real(dp) :: weight(surface%n), xi, phi(0:deg), bottom, lambda
        integer :: m, e, part
        weight = 0
        bottom = 1 - surface%trapping**2
        do m = 1, size(surface%b)
            lambda = 2/((gamma + 1)*surface%b(m))
            xi = sqrt(max(1 - lambda*bottom, 0.0_dp))
            part = merge(1, 0, xi >= surface%trapping)
            do e = 1, size(surface%part)
                if (surface%part(e) == part .and. xi <= surface%edge(2, e)) exit
            end do
            call lagrange_weights(deg + 1, xi, nodes_of(surface%edge(1, e), &
                surface%edge(2, e)), phi)
            weight(surface%node(:, e)) = weight(surface%node(:, e)) + phi*surface%weight(m) &
                *surface%b(m)/surface%b1
        end do
    end function knock_on_pitch

    subroutine kinetics_step(self, medium, dt, field, f, status, current, lost)
        !! f after one step of the L-stable, stiffly accurate method of order 2 with two stages.
        !! medium, field and the step dt over tau_c at 1 - 1/sqrt(2) and at the end of the step.
        !! current: the field on return drives this <j.B>/<B> over e c, on entry it is a guess.
        !! lost: electrons that passed the largest momentum
        type(runaway_kinetics_t), intent(inout) :: self
        type(kinetic_medium_t), intent(in) :: medium(2)
        real(dp), intent(in) :: dt(2)
        real(dp), intent(inout) :: field(2), f(0:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: current
        real(dp), intent(out), optional :: lost
        real(dp), parameter :: part = 1 - 1/sqrt(2.0_dp)
        real(dp) :: start(0:self%unknowns), first(0:self%unknowns)
        start = kinetics_mass(self, f)
        call stage(1, start)
        if (status /= 0) return
        first = kinetics_mass(self, f)
        if (present(lost)) lost = (1 - part)*dt(1)*dot_product(self%outflow, f)
        call stage(2, start + (1 - part)/part*(first - start))
        if (present(lost)) lost = lost + part*dt(2)*dot_product(self%outflow, f)
    contains
        subroutine stage(k, right)
            integer, intent(in) :: k
            real(dp), intent(in) :: right(0:)
            real(dp) :: slope(0:self%unknowns), miss
            integer :: it
            do it = 1, 20
                call kinetics_operator(self, medium(k), field(k), 1.0_dp, part*dt(k), .false., &
                    status)
                if (status /= 0) return
                f = right
                call kinetics_solve(self, f, .false.)
                if (.not. present(current)) return
                ! Newton's method: d f/d field solves the same equation
                miss = current - kinetics_current(self, f)
                slope = part*dt(k)*image(self, f, .true.)
                call kinetics_solve(self, slope, .false.)
                miss = miss/kinetics_current(self, slope)
                field(k) = field(k) + miss
                f = f + miss*slope
                ! The error of the last step is of the order of its square
                if (abs(miss)*kinetics_current(self, slope) <= 1.0e-3_dp*abs(current)) return
            end do
            status = 2
        end subroutine stage
    end subroutine kinetics_step

    subroutine kinetics_dreicer(plasma, u, status)
        !! Dreicer rate of the kinetic equation for local_rates: its ratio to the rate of complete
        !! screening on nodes in field, temperature and mixture, at the densities and the magnetic
        !! field of u. Without trapped electrons, which are collisional after a thermal quench
        type(quench_plasma_t), intent(inout) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        integer, intent(out) :: status
        integer, parameter :: fields = 7, temperatures = 30, ratios = 3
        ! Above 0.05 of the Dreicer field the bulk accelerates in hydrogen. Below 0.012 the rate is
        ! negligible, as below the least ratio, that of rounding errors. The mixture varies around
        ! that of u only for its derivative
        real(dp), parameter :: low(2) = [0.012_dp, 1.0_dp], high(2) = [0.05_dp, 300.0_dp], &
            width = 0.3_dp, least = 1.0e-10_dp, acceleration = 586.6792_dp   ! e/(m c) [m/(V s)]
        type(quench_plasma_t) :: complete
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: steady
        type(kinetic_medium_t) :: medium
        real(dp) :: v(ARGUMENTS), law(RATES), formula(RATES), free, effective, dreicer, &
            mix(ratios),             table(fields, temperatures, ratios)
        integer :: i, j, k, n, failed
        complete = plasma
        if (allocated(complete%dreicer)) deallocate (complete%dreicer)
        plasma%dreicer_field = chebyshev(log(low(1)), log(high(1)), fields)
        plasma%dreicer_temperature = log(low(2)) + [(j, j=0, temperatures - 1)] &
            *log(high(2)/low(2))/(temperatures - 1)
        n = merge(ratios, 1, u(AT_IMPURITY) > 0)
        mix = [0.0_dp, 0.0_dp, 0.0_dp]
        if (n > 1) mix = chebyshev(-width, width, ratios)
        plasma%dreicer_ratio = log(max(u(AT_IMPURITY), tiny(1.0_dp))/u(AT_HYDROGEN)) + mix(:n)
        call runaway_surface([1.0_dp], [1.0_dp], 0.1_dp, 1, surface)
        failed = 0; table = 0
        !$omp parallel do private(i, k, v, law, formula, free, effective, dreicer, medium, grid) &
        !$omp& private(steady) reduction(max: failed) schedule(dynamic)
        do j = 1, temperatures
            ! The largest momentum lies above the critical one of 0.012 Dreicer fields
            call kinetics_build(surface, exp(plasma%dreicer_temperature(j)), &
                exp(plasma%dreicer_temperature(j)), &
                40*sqrt(exp(plasma%dreicer_temperature(j))/rest), 1, grid)
            do k = 1, n
                v = 0
                v(AT_CURRENT) = 1; v(AT_TEMPERATURE) = plasma%dreicer_temperature(j)
                v(AT_HYDROGEN:) = 1
                v(AT_FIELD) = u(AT_FIELD)
                v(AT_HYDROGEN) = u(AT_HYDROGEN)*exp(-mix(k)/2)
                v(AT_IMPURITY) = u(AT_IMPURITY)*exp(mix(k)/2)
                v(AT_TRITIUM) = 0; v(AT_PHOTONS) = 0; v(AT_LOSS) = 0; v(AT_DREICER) = 1
                call runaway_threshold(complete, v, free, effective)
                medium = kinetics_medium(plasma, v)
                dreicer = free*medium%lam0/medium%lamc/medium%theta
                call local_rates(complete, v, law)
                do i = 1, fields
                    effective = exp(plasma%dreicer_field(i))*dreicer
                    call kinetics_rates(grid, medium, effective/free, steady)
                    v(AT_CURRENT) = effective/law(RATE_FIELD)
                    failed = max(failed, steady%status)
                    call local_rates(complete, v, formula)
                    ! 1/tau_c = e E_c/(m c)
                    table(i, j, k) = log(max(steady%primary*medium%ne*current_unit*free &
                        *acceleration/formula(RATE_RUNAWAY), least))
                end do
            end do
        end do
        !$omp end parallel do
        status = failed
        plasma%dreicer = table(:, :, :n)
    contains
        pure function chebyshev(from, to, count) result(x)
            real(dp), intent(in) :: from, to
            integer, intent(in) :: count
            real(dp) :: x(count)
            integer :: m
            x = [((from + to - (to - from)*cos(pi*(m - 1)/(count - 1)))/2, m=1, count)]
        end function chebyshev
    end subroutine kinetics_dreicer

    subroutine kinetics_cooling(self, plasma, u, hot, time, steps, runaway, status, field)
        !! Runaway electrons left by a thermal quench at constant current density. The temperature
        !! falls as exp(-t/time) from hot [eV] to that of u, and the impurity of u mixes in with it
        type(runaway_kinetics_t), intent(inout) :: self
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS), hot, time
        integer, intent(in) :: steps
        real(dp), intent(out) :: runaway                !! current density [A/m^2]
        integer, intent(out) :: status
        real(dp), intent(out), optional :: field(steps) !! at the end of the steps [V/m]
        real(dp), parameter :: unit = 4.80320471e9_dp   ! e c 1e20 [A m]
        real(dp), parameter :: inertia = 1.70450902e-3_dp   ! m c/e [V s/m]
        real(dp), parameter :: length = 10              ! end over time: T within 5e-5 of hot
        type(kinetic_medium_t) :: medium(2)
        type(runaway_rates_t) :: rates
        real(dp), allocatable :: f(:)
        real(dp) :: critical(2), drive(2), dt, density, target, fast, ohmic, gone, more
        integer :: i, k
        runaway = 0; gone = 0; target = u(AT_CURRENT)/unit; dt = length*time/steps
        call at(0.0_dp, 1)
        density = medium(1)%ne
        ! The start carries the current: the field is small, so that two steps find it
        drive = 1.0e-3_dp/medium(1)%theta
        do k = 1, 3
            call kinetics_rates(self, medium(1), drive(1), rates)
            status = rates%status
            if (status /= 0) return
            drive = drive*target/(rates%current*density)
        end do
        f = rates%f*density
        do i = 1, steps
            ! Electrons of the impurity are born cold
            call at((i - 1)*dt, 1)
            f = f + (medium(1)%ne - density)*kinetics_maxwell(self, medium(1)%theta)
            density = medium(1)%ne
            call at((i - 1/sqrt(2.0_dp))*dt, 1)
            call at(i*dt, 2)
            call kinetics_step(self, medium, dt*critical/inertia, drive, f, status, &
                target - gone, more)
            if (status /= 0) return
            gone = gone + more
            if (present(field)) field(i) = drive(2)*critical(2)
        end do
        call kinetics_rates(self, medium(2), drive(2), rates)
        status = rates%status
        fast = gone + pi*dot_product(rates%probability, kinetics_mass(self, f))
        ! Electrons that carry the current without running away yet leave a field below that of
        ! Ohm. 2 %: time in which the bulk follows the temperature
        ohmic = rates%current*density
        if (target - ohmic > 0.02_dp*target) fast = max(fast, target - ohmic)
        runaway = unit*min(target, max(fast, 0.0_dp))
    contains
        subroutine at(t, k)
            real(dp), intent(in) :: t
            integer, intent(in) :: k
            real(dp) :: now(ARGUMENTS), cold
            cold = exp(u(AT_TEMPERATURE))
            now = u
            now(AT_TEMPERATURE) = log(cold + (hot - cold)*exp(-t/time))
            now(AT_IMPURITY) = u(AT_IMPURITY)*(1 - exp(-t/time))
            medium(k) = kinetics_medium(plasma, now)
            call field_unit(medium(k)%ne, medium(k)%lamc, critical(k))
        end subroutine at
    end subroutine kinetics_cooling
end module milca_runaway_kinetics
