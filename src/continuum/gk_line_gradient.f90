module milca_gk_line_gradient
    !! Derivatives of growth rates and quasilinear fluxes of milca_gk_line in the geometry of the
    !! line and in the plasma (docs/gyrokinetics.md, "Derivatives on the line").
    !! With M(omega, p) phi = 0 and psi^T M = 0,
    !!   d omega/dp = -psi^T (dM/dp) phi/(psi^T (dM/domega) phi).                              (1)
    !! psi^T M phi is a sum over orbits. An orbit gives H_j = D_j H_(j-1) + a_j S_from + b_j S_to
    !! over its steps j. The adjoint L_j = G_j + D_(j+1) L_(j+1), with G_j the weight of H_j in the
    !! sum, runs backwards, and every step adds L_j (dD_j H_(j-1) + d(a_j S_from) + d(b_j S_to)).
    !! Averages <H> that scatter in pitch have adjoints of their own. All steps of the
    !! discretisation are differentiated, the pitch grid included.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_lu, only: fortnum_zgetrf, fortnum_zgetrs
    use milca_gk_line, only: gk_line_t, gk_species_t, gk_line_matrix, average_index, leg, response, &
        gk_energy_t, gk_energy, gk_disc
    implicit none
    private
    public :: gk_gradient_t, gk_line_root_gradient, gk_line_flux_gradient

    integer, parameter, public :: GK_DENSITY = 1, GK_TEMPERATURE = 2, GK_FPRIM = 3, GK_TPRIM = 4, &
        GK_NU = 5, GK_ZEFF = 6, GK_SHEARED = 7, GK_BIRTH = 8, GK_CRITICAL = 9, gk_species_inputs = 9
    complex(dp), parameter :: im = (0, 1)

    !> Derivatives of a complex number in the real inputs: fields of the line at every point, its step
    !! and beta, and the fields of every species. With beta the curvature stands for gradb too, unless
    !! the line has compression.
    !! That in nu is 0 without collisions
    type :: gk_gradient_t
        complex(dp), allocatable :: bmag(:), wave2(:), curvature(:), gradb(:)
        complex(dp) :: dl = 0, beta = 0
        complex(dp), allocatable :: species(:, :) !! (GK_..., species)
        complex(dp) :: omega = 0 !! of the sum psi^T M phi, no input of a root
        ! Adjoints of the pitch grid
        complex(dp), allocatable, private :: share(:, :), speed(:, :), xi2(:, :), mass(:)
        complex(dp), allocatable, private :: exchange(:, :, :) !! (side, z, cell)
    end type gk_gradient_t
contains
    subroutine gk_line_root_gradient(t, species, ky, omega, phi, gradient, status)
        !! (1) for a root of gk_line_root
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:)
        type(gk_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        complex(dp) :: m(size(phi), size(phi)), slope(size(phi)), left(size(phi))
        integer :: pivot(size(phi)), n, k
        n = size(phi)
        call gk_line_matrix(t, species, ky, omega, m, phi, slope)
        call fortnum_zgetrf(n, n, m, n, pivot, status)
        if (status /= 0) return
        ! Inverse iteration, from the left vector of a matrix that equals its transpose with the
        ! weight 1/B
        left = phi*[(1/t%bmag, k=1, t%fields)]
        do k = 1, 3
            call fortnum_zgetrs('T', n, 1, m, n, pivot, left, n, status)
            left = left/maxval(abs(left))
        end do
        left = left/sum(left*slope)
        call start_gradient(t, size(species), gradient)
        call add_field_equations(t, species, ky, omega, phi, -left, gradient)
        call pitch_gradient(t, gradient)
    end subroutine gk_line_root_gradient

    subroutine gk_line_flux_gradient(t, species, ky, omega, phi, weight, flux, gradient, status)
        !! sum_s weight(1, s) Gamma_s + weight(2, s) Q_s with the fluxes of gk_line_flux, all drives
        !! together, along a root. The derivatives of this real number are the real parts
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky, weight(:, :)
        complex(dp), intent(in) :: omega, phi(:)
        real(dp), intent(out) :: flux
        type(gk_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        complex(dp), dimension(size(phi) + 1, size(phi) + 1) :: bordered
        complex(dp), dimension(size(phi), size(phi)) :: m, density, heat
        complex(dp) :: slope(size(phi)), left(size(phi)), moment(size(phi)), right(size(phi) + 1)
        real(dp) :: volume(size(phi)), norm
        integer :: pivot(size(phi) + 1), n, k, s
        n = size(phi)
        norm = sum(abs(phi(:t%nz))**2/t%bmag)
        volume = [(1/t%bmag, k=1, t%fields)]/norm
        left = conjg(phi)*volume
        call start_gradient(t, size(species), gradient)
        ! Im(left^T R phi) with the response R
        moment = 0; right = 0
        do s = 1, size(species)
            if (species(s)%boltzmann .or. all(abs(weight(:, s)) <= 0)) cycle
            call response(t, species(s), ky, omega, density, heat=heat)
            density = weight(1, s)*density + weight(2, s)*heat
            moment = moment + matmul(phi, density)
            right(:n) = right(:n) + matmul(density, left)
            call add_response(t, species(s), ky, omega, phi, weight(1, s)*left, weight(2, s)*left, &
                gradient, gradient%species(:, s))
        end do
        flux = aimag(sum(left*moment))
        ! Explicit 1/B and norm
        do k = 1, t%fields
            associate (at => (k - 1)*t%nz + 1, to => k*t%nz)
                gradient%bmag = gradient%bmag - left(at:to)*moment(at:to)/t%bmag
            end associate
        end do
        gradient%bmag = gradient%bmag + im*flux*abs(phi(:t%nz))**2/t%bmag**2/norm
        ! d flux = Im(r^T d phi + r_omega d omega) through conj(phi) and the norm too
        right(:n) = right(:n) - conjg(volume*moment)
        right(:t%nz) = right(:t%nz) - 2*im*flux*left(:t%nz)
        right(n + 1) = gradient%omega
        ! phi and omega follow M phi = 0 at a fixed value of phi at its maximum
        call gk_line_matrix(t, species, ky, omega, m, phi, slope)
        k = maxloc(abs(phi(:t%nz)), 1)
        bordered = 0
        bordered(:n, :n) = transpose(m)
        bordered(n + 1, :n) = slope
        bordered(k, n + 1) = 1
        call fortnum_zgetrf(n + 1, n + 1, bordered, n + 1, pivot, status)
        if (status /= 0) return
        call fortnum_zgetrs('N', n + 1, 1, bordered, n + 1, pivot, right, n + 1, status)
        call add_field_equations(t, species, ky, omega, phi, -right(:n), gradient)
        call pitch_gradient(t, gradient)
        ! Im of z is the real part of -i z
        gradient%bmag = -im*gradient%bmag; gradient%wave2 = -im*gradient%wave2
        gradient%curvature = -im*gradient%curvature; gradient%gradb = -im*gradient%gradb
        gradient%dl = -im*gradient%dl; gradient%beta = -im*gradient%beta
        gradient%species = -im*gradient%species
    end subroutine gk_line_flux_gradient

    subroutine start_gradient(t, species, g)
        type(gk_line_t), intent(in) :: t
        integer, intent(in) :: species
        type(gk_gradient_t), intent(out) :: g
        allocate (g%bmag(t%nz), g%wave2(t%nz), g%curvature(t%nz), g%gradb(t%nz), &
            g%species(gk_species_inputs, species), g%share(t%nz, t%cells), g%speed(t%nz, t%cells), &
            g%xi2(t%nz, t%cells), g%mass(size(t%mass)), g%exchange(2, t%nz, t%cells), &
            source=(0.0_dp, 0.0_dp))
    end subroutine start_gradient

    subroutine add_field_equations(t, species, ky, omega, phi, left, g)
        !! Derivatives of left^T M phi
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:), left(:)
        type(gk_gradient_t), intent(inout) :: g
        complex(dp) :: factor(size(phi)), field, magnetic(t%nz)
        real(dp) :: still, d_still(2)
        type(gk_energy_t) :: node
        integer :: s, z, f, e
        field = sum(left(:t%nz)*phi(:t%nz))
        if (t%fields >= 2) then
            magnetic = 2/t%beta*ky**2*left(t%nz + 1:2*t%nz)*phi(t%nz + 1:2*t%nz)
            g%wave2 = g%wave2 + magnetic*t%bmag**2
            g%bmag = g%bmag + 2*magnetic*t%wave2*t%bmag
            g%beta = g%beta - sum(magnetic*t%wave2*t%bmag**2)/t%beta
        end if
        if (t%fields == 3) then
            magnetic = -2/t%beta*left(2*t%nz + 1:)*phi(2*t%nz + 1:)
            g%bmag = g%bmag + 2*magnetic*t%bmag
            g%beta = g%beta - sum(magnetic*t%bmag**2)/t%beta
        end if
        do s = 1, size(species)
            associate (p => species(s), gs => g%species(:, s))
                still = 1; d_still = 0
                if (p%birth > 0) then
                    still = 0
                    do e = 1, size(t%energy)
                        node = gk_energy(t, p, e)
                        still = still + node%weight*node%source(1)
                        d_still = d_still + node%change(2, :)*node%source(1) + node%weight*node%change(3, :)
                    end do
                end if
                gs(GK_DENSITY) = gs(GK_DENSITY) + p%charge**2/p%temperature*still*field
                gs(GK_TEMPERATURE) = gs(GK_TEMPERATURE) &
                    - p%charge**2*p%density/p%temperature**2*still*field
                gs(GK_BIRTH:GK_CRITICAL) = gs(GK_BIRTH:GK_CRITICAL) &
                    + p%charge**2*p%density/p%temperature*d_still*field
                if (p%boltzmann) cycle
                factor = [((cmplx((-1)**f*p%charge, 0, dp), z=1, t%nz), f=1, t%fields)]*left
                gs(GK_DENSITY) = gs(GK_DENSITY) + response_sum(factor)
                if (p%density <= 0) cycle
                call add_response(t, p, ky, omega, phi, p%density*factor, 0*factor, g, gs)
            end associate
        end do
    contains
        complex(dp) function response_sum(factor)
            !! factor^T R phi
            complex(dp), intent(in) :: factor(:)
            complex(dp) :: parts(3, size(phi))
            associate (p => species(s))
                call response(t, p, ky, omega, parts, phi=reshape(phi, [t%nz, t%fields]))
                response_sum = sum(factor*(parts(1, :) + p%fprim*parts(2, :) + p%tprim*parts(3, :)))
            end associate
        end function response_sum
    end subroutine add_field_equations

    subroutine add_response(t, s, ky, omega, phi, left, hot, g, gs)
        !! Derivatives of sum (left + E hot)^T R_E phi, with R of response
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:), left(:), hot(:)
        type(gk_gradient_t), intent(inout) :: g
        complex(dp), intent(inout) :: gs(:)
        complex(dp), dimension(size(t%mass)) :: mean, sink, kick, scattered, push
        complex(dp), allocatable :: closure(:, :), h(:, :), l(:, :)
        complex(dp) :: change
        real(dp) :: v, rate, per_nu
        type(gk_energy_t) :: p
        integer, allocatable :: pivot(:)
        integer :: e, k, nt, info, a, b, z, side, j
        nt = merge(size(t%mass), 0, s%nu > 0 .and. s%birth <= 0)
        allocate (closure(nt, nt), pivot(nt))
        do e = 1, size(t%energy)
            p = gk_energy(t, s, e)
            v = sqrt(p%e)
            per_nu = (s%zeff + (1 - 1/(2*v**2))*erf(v) + exp(-v**2)/(v*sqrt(acos(-1.0_dp))))/v**3
            rate = s%nu*per_nu
            push = 0; kick = 0
            if (nt > 0) then
                ! mean = <H> and kick, the derivative of the sum in the source of an average
                closure = 0; mean = 0
                do k = 1, t%cells
                    call averages(k, closure, mean)
                end do
                closure = -rate*matmul(closure, t%pitch)
                do k = 1, nt
                    closure(k, k) = closure(k, k) + 1
                end do
                call fortnum_zgetrf(nt, nt, closure, nt, pivot, info)
                call fortnum_zgetrs('N', nt, 1, closure, nt, pivot, mean, nt, info)
                scattered = matmul(t%pitch, mean)
                push = rate*scattered
                ! sink, the derivative in <H>, from kick with sink = 0
                sink = 0
                do k = 1, t%cells
                    call cell_orbit(t, s, k, e, ky, omega, phi, left + p%e*hot, push, sink, &
                        h, l, kick)
                end do
                sink = rate*matmul(kick, t%pitch)
                call fortnum_zgetrs('T', nt, 1, closure, nt, pivot, sink, nt, info)
                kick = 0
            else
                sink = 0
            end if
            do k = 1, t%cells
                call cell_orbit(t, s, k, e, ky, omega, phi, left + p%e*hot, push, sink, h, l, &
                    kick, g, gs, hot)
            end do
            if (nt == 0) cycle
            ! kick^T rate C <H>, with C = (exchange between cells)/mass
            change = sum(kick*scattered)
            gs(GK_NU) = gs(GK_NU) + change*per_nu
            gs(GK_ZEFF) = gs(GK_ZEFF) + change*s%nu/v**3
            g%mass = g%mass - rate*kick*scattered/t%mass
            do k = 1, t%cells
                do z = t%first(k), t%last(k)
                    j = partner(t, z, k)
                    if (j < 0) cycle
                    do side = 1, 2
                        a = average_index(t, k, side, z)
                        if (j == 0) then
                            g%exchange(side, z, k) = g%exchange(side, z, k) &
                                - rate*kick(a)/t%mass(a)*mean(a)
                        else
                            b = average_index(t, j, side, z)
                            g%exchange(side, z, k) = g%exchange(side, z, k) &
                                - rate*(kick(a)/t%mass(a) - kick(b)/t%mass(b))*(mean(a) - mean(b))
                        end if
                    end do
                end do
            end do
        end do
    contains
        subroutine averages(k, closure, mean)
            !! <H> of the fields without collisions and of a source 1 in one average
            integer, intent(in) :: k
            complex(dp), intent(inout) :: closure(:, :), mean(:)
            complex(dp) :: unit(size(mean)), dummy(size(mean)), nothing(size(phi)), rest(size(mean))
            integer :: part, way, from
            nothing = 0; rest = 0
            unit = 0
            call cell_orbit(t, s, k, e, ky, omega, phi, nothing, unit, rest, h, l, dummy)
            call collect(k, mean)
            do way = 1, merge(1, 2, k <= t%trapped)
                do part = t%part(t%first(k)), t%part(t%last(k))
                    from = t%offset(way, k) + part
                    unit = 0; unit(from) = 1
                    call cell_orbit(t, s, k, e, ky, omega, nothing, nothing, unit, rest, h, l, dummy)
                    call collect(k, closure(:, from))
                end do
            end do
        end subroutine averages

        subroutine collect(k, mean)
            integer, intent(in) :: k
            complex(dp), intent(inout) :: mean(:)
            integer :: z, side, own
            do side = 1, 2
                do z = t%first(k), t%last(k)
                    own = average_index(t, k, side, z)
                    mean(own) = mean(own) + t%share(z, k)/t%bmag(z)/t%mass(own)/2 &
                        *h(z - t%first(k) + 1, side)
                end do
            end do
        end subroutine collect
    end subroutine add_response

    pure integer function partner(t, z, k) result(j)
        !! Cell on the other side of the edge at which milca_gk_line joins cell k to its neighbour:
        !! 0 for the trapping boundary without passing cells, -1 if there is none
        type(gk_line_t), intent(in) :: t
        integer, intent(in) :: z, k
        if (k <= t%trapped) then
            j = t%below(z, k)
            if (j == 0 .and. t%levels(2) > 0) j = t%trapped + 1
        else
            j = merge(-1, k - 1, k == t%trapped + 1)
        end if
    end function partner

    subroutine cell_orbit(t, s, k, e, ky, omega, phi, left, push, sink, h, l, kick, g, gs, hot)
        !! Orbit of cell k at energy e in the fields phi with the source push of its averages.
        !! h: H at (point, direction). l: adjoint of h in the sum of left^T R phi and of sink on
        !! the averages. kick: adjoint of push, added up. g, gs: derivatives, added up. hot: d left/dE
        type(gk_line_t), intent(in) :: t
        type(gk_species_t), intent(in) :: s
        integer, intent(in) :: k, e
        real(dp), intent(in) :: ky
        complex(dp), intent(in) :: omega, phi(:), left(:), push(:), sink(:)
        complex(dp), allocatable, intent(out) :: h(:, :), l(:, :)
        complex(dp), intent(inout) :: kick(:)
        type(gk_gradient_t), intent(inout), optional :: g
        complex(dp), intent(inout), optional :: gs(:)
        complex(dp), intent(in), optional :: hot(:)
        integer, parameter :: ends(2) = [1, 2]
        complex(dp), dimension(t%last(k) - t%first(k) + 2) :: a, decay, start, finish, d_decay, &
            d_start, d_finish, decay_b, start_b, finish_b, a_b, time_b
        complex(dp), dimension(t%last(k) - t%first(k) + 1) :: flow, gyro_b, disc_b, drift_b, flow_b, &
            speed_b, xi2_b
        complex(dp), dimension(2*(t%last(k) - t%first(k) + 1)) :: value, adjoint, weight
        complex(dp) :: source, source_b, u_b, total, before, c, field, extra, per_speed, x, plain, squeezed
        real(dp), dimension(t%last(k) - t%first(k) + 2) :: time
        real(dp), dimension(t%last(k) - t%first(k) + 1) :: drift, gyro, disc, ratio, square
        real(dp) :: u, w, velocity, scale
        type(gk_energy_t) :: p
        complex(dp) :: nodes_b(5), kinetic !! adjoints of gk_energy and of T E
        integer :: n, i, j, z, zz, side, from, to, step, own, most
        logical :: trapped
        n = t%last(k) - t%first(k) + 1
        trapped = k <= t%trapped
        p = gk_energy(t, s, e)
        u = sqrt(2*p%e*s%temperature/s%mass)
        w = p%weight
        scale = 2*p%e*(ky/s%charge)**2*s%temperature*s%mass
        allocate (h(n, 2), l(n, 2))
        associate (z0 => t%first(k) - 1, v => t%speed(:, k))
            do i = 1, n
                z = z0 + i
                drift(i) = ky*s%temperature/s%charge*p%e &
                    *((2*t%curvature(z) - t%gradb(z))*t%xi2(z, k) + t%gradb(z))
                square(i) = scale*(1 - t%xi2(z, k))*t%wave2(z)
                gyro(i) = bessel_j0(sqrt(square(i)))
                disc(i) = 0
                if (t%fields == 3) disc(i) = s%temperature/s%charge*p%e*(1 - t%xi2(z, k))*gk_disc(sqrt(square(i)))
                flow(i) = im*ky*s%sheared*s%mass/s%temperature/t%bmag(z)*u*t%xi2(z, k)/v(z) &
                    *p%source(1)
            end do
            time(1) = t%dl/(u*v(z0 + 1)); time(n + 1) = t%dl/(u*v(z0 + n))
            a(1) = im*(drift(1) - omega)*time(1); a(n + 1) = im*(drift(n) - omega)*time(n + 1)
            do i = 2, n
                time(i) = t%dl/(2*u)*(1/v(z0 + i - 1) + 1/v(z0 + i))
                a(i) = im*((drift(i - 1) + drift(i))/2 - omega)*time(i)
            end do
        end associate
        call leg(size(a), a, decay, start, finish, d_decay, d_start, d_finish)
        source = -im*(omega*s%charge/s%temperature*p%source(1) &
            - ky*(s%fprim*p%source(2) + s%tprim*p%source(3)))
        most = 2*n
        ! Forwards. Trapped particles return, passing ones enter with H = 0
        value = 0; total = 1; before = 0
        do j = 1, most
            call find_step(j)
            if (step == 0) then
                before = 0
            else
                before = decay(step)*before + time(step)*(start(step)*drive(from, side_of_from()) &
                    + finish(step)*drive(to, side))
                if (trapped) total = total*decay(step)
            end if
            value(j) = before
        end do
        if (trapped) then
            before = before/(1 - total)
            do j = 1, most
                call find_step(j)
                before = decay(step)*before
                value(j) = value(j) + before
            end do
        end if
        ! Weight of H in the sum: moments of the fields, averages
        do j = 1, most
            call find_step(j)
            z = t%first(k) - 1 + to
            own = average_index(t, k, side, z)
            weight(j) = w*t%share(z, k)*moment(left, to, side)/2 &
                + sink(own)*t%share(z, k)/t%bmag(z)/t%mass(own)/2
        end do
        ! Backwards
        before = 0
        do j = most, 1, -1
            before = before + weight(j)
            adjoint(j) = before
            call find_step(j)
            if (step == 0) then
                before = 0
            else
                before = decay(step)*before
            end if
        end do
        if (trapped) then
            before = before/(1 - total)
            do j = most, 1, -1
                adjoint(j) = adjoint(j) + before
                call find_step(j)
                before = decay(step)*before
            end do
        end if
        do j = 1, most
            call find_step(j)
            h(to, side) = value(j); l(to, side) = adjoint(j)
            if (step == 0) cycle
            z = t%first(k) - 1 + from
            own = average_index(t, k, side_of_from(), z)
            kick(own) = kick(own) + adjoint(j)*time(step)*start(step)
            own = average_index(t, k, side, t%first(k) - 1 + to)
            kick(own) = kick(own) + adjoint(j)*time(step)*finish(step)
        end do
        if (.not. present(g)) return

        decay_b = 0; start_b = 0; finish_b = 0; time_b = 0
        gyro_b = 0; disc_b = 0; flow_b = 0; drift_b = 0; speed_b = 0; xi2_b = 0; source_b = 0; u_b = 0
        do j = 1, most
            call find_step(j)
            if (step == 0) cycle
            before = value(merge(j - 1, most, j > 1))
            decay_b(step) = decay_b(step) + adjoint(j)*before
            start_b(step) = start_b(step) + adjoint(j)*time(step)*drive(from, side_of_from())
            finish_b(step) = finish_b(step) + adjoint(j)*time(step)*drive(to, side)
            time_b(step) = time_b(step) + adjoint(j)*(start(step)*drive(from, side_of_from()) &
                + finish(step)*drive(to, side))
            call drive_adjoint(from, side_of_from(), adjoint(j)*time(step)*start(step))
            call drive_adjoint(to, side, adjoint(j)*time(step)*finish(step))
        end do
        ! Moments and averages of H
        nodes_b = 0
        do i = 1, n
            z = t%first(k) - 1 + i
            x = 0; per_speed = 0; plain = 0; squeezed = 0
            do side = 1, 2
                x = x + moment(left, i, side)*h(i, side)/2
                if (present(hot)) nodes_b(1) = nodes_b(1) &
                    + w*t%share(z, k)*moment(hot, i, side)*h(i, side)/2
                plain = plain + bare(left, i, side)*h(i, side)/2
                if (t%fields == 3) squeezed = squeezed + left(2*t%nz + z)*h(i, side)/2
                if (t%fields >= 2) per_speed = per_speed &
                    - merge(1, -1, side == 1)*left(t%nz + z)*h(i, side)/2
                own = average_index(t, k, side, z)
                c = sink(own)*h(i, side)/t%bmag(z)/t%mass(own)/2
                g%share(z, k) = g%share(z, k) + c
                g%bmag(z) = g%bmag(z) - c*t%share(z, k)/t%bmag(z)
                g%mass(own) = g%mass(own) - c*t%share(z, k)/t%mass(own)
            end do
            g%share(z, k) = g%share(z, k) + w*x
            nodes_b(2) = nodes_b(2) + t%share(z, k)*x
            gyro_b(i) = gyro_b(i) + w*t%share(z, k)*plain
            disc_b(i) = disc_b(i) + w*t%share(z, k)*squeezed
            speed_b(i) = speed_b(i) + w*t%share(z, k)*gyro(i)*u*per_speed
            u_b = u_b + w*t%share(z, k)*gyro(i)*t%speed(z, k)*per_speed
        end do
        ! Steps
        a_b = decay_b*d_decay + start_b*d_start + finish_b*d_finish
        time_b = time_b + a_b*a/time
        g%omega = g%omega - im*sum(a_b*time)
        g%dl = g%dl + sum(time_b*time)/t%dl
        u_b = u_b - sum(time_b*time)/u
        do zz = 1, n + 1
            do i = max(1, zz - 1), min(n, zz)
                c = merge(1.0_dp, 0.5_dp, zz == 1 .or. zz == n + 1)
                drift_b(i) = drift_b(i) + c*im*time(zz)*a_b(zz)
                speed_b(i) = speed_b(i) - c*time_b(zz)*t%dl/(u*t%speed(t%first(k) - 1 + i, k)**2)
            end do
        end do
        ! J0(x) with x^2 = square: dJ0 = -J1(x)/(2 x) d(x^2)
        ratio = 0.25_dp
        where (square > 1e-16_dp) ratio = bessel_j1(sqrt(square))/(2*sqrt(square))
        gyro_b = -gyro_b*ratio
        associate (at => t%first(k), last => t%last(k))
            if (t%fields == 3) then
                ! T/Z E (1 - xi^2) L with dL = -J2(x)/x^2 d(x^2), J2 = L - J0
                ratio = 0.125_dp
                where (square > 1e-4_dp) ratio = (gk_disc(sqrt(square)) - gyro)/square
                c = s%temperature/s%charge*p%e
                xi2_b = xi2_b - c*disc_b*gk_disc(sqrt(square))
                gyro_b = gyro_b - c*disc_b*(1 - t%xi2(at:last, k))*ratio
            end if
            associate (xi2 => t%xi2(at:last, k), v => t%speed(at:last, k), b => t%bmag(at:last))
                g%wave2(at:last) = g%wave2(at:last) + gyro_b*scale*(1 - xi2)
                xi2_b = xi2_b - gyro_b*scale*t%wave2(at:last)
                kinetic = sum(gyro_b*square) + sum(drift_b*drift) + sum(disc_b*disc)
                c = ky*s%temperature/s%charge*p%e
                g%curvature(at:last) = g%curvature(at:last) + 2*c*drift_b*xi2
                g%gradb(at:last) = g%gradb(at:last) + c*drift_b*(1 - xi2)
                xi2_b = xi2_b + c*drift_b*(2*t%curvature(at:last) - t%gradb(at:last))
                x = im*ky*s%mass/s%temperature*u*p%source(1)
                gs(GK_SHEARED) = gs(GK_SHEARED) + x*sum(flow_b*xi2/v/b)
                xi2_b = xi2_b + x*s%sheared*flow_b/v/b
                speed_b = speed_b - flow_b*flow/v
                g%bmag(at:last) = g%bmag(at:last) - flow_b*flow/b
                u_b = u_b + sum(flow_b*flow)/u
                gs(GK_TEMPERATURE) = gs(GK_TEMPERATURE) - sum(flow_b*flow)/s%temperature
            end associate
            g%speed(at:last, k) = g%speed(at:last, k) + speed_b
            g%xi2(at:last, k) = g%xi2(at:last, k) + xi2_b
        end associate
        kinetic = kinetic + u_b*u/2
        gs(GK_TEMPERATURE) = gs(GK_TEMPERATURE) + kinetic/s%temperature &
            + im*omega*s%charge/s%temperature**2*p%source(1)*source_b
        gs(GK_FPRIM) = gs(GK_FPRIM) + im*ky*p%source(2)*source_b
        gs(GK_TPRIM) = gs(GK_TPRIM) + im*ky*p%source(3)*source_b
        g%omega = g%omega - im*s%charge/s%temperature*p%source(1)*source_b
        nodes_b(1) = nodes_b(1) + kinetic/p%e
        nodes_b(3) = sum(flow_b*flow)/p%source(1) - im*omega*s%charge/s%temperature*source_b
        nodes_b(4:) = im*ky*[s%fprim, s%tprim]*source_b
        gs(GK_BIRTH:GK_CRITICAL) = gs(GK_BIRTH:GK_CRITICAL) + matmul(nodes_b, p%change)
    contains
        subroutine find_step(j)
            !! Step j of the orbit, up the line and back: its number, 0 where a passing particle
            !! enters, and its points
            integer, intent(in) :: j
            integer :: i
            side = merge(1, 2, j <= n)
            i = j - merge(0, n, side == 1)
            to = merge(i, n + 1 - i, side == 1)
            step = merge(to, to + 1, side == 1)
            from = to
            if (i > 1) from = merge(to - 1, to + 1, side == 1)
            if (.not. trapped .and. i == 1) step = 0
        end subroutine find_step

        integer function side_of_from()
            !! Before a turning point the particle has the other direction
            side_of_from = side
            if (from == to) side_of_from = ends(3 - side)
        end function side_of_from

        complex(dp) function drive(i, direction)
            !! Source of H at a point, with v_par of the step
            integer, intent(in) :: i, direction
            call find_field(i, direction)
            drive = (gyro(i)*field + extra)*(source + flow(i)*merge(1, -1, direction == 1)) &
                + push(average_index(t, k, direction, t%first(k) - 1 + i))
        end function drive

        subroutine find_field(i, direction)
            integer, intent(in) :: i, direction
            velocity = merge(1, -1, direction == 1)*t%dl/time(step)
            field = phi(t%first(k) - 1 + i)
            if (t%fields >= 2) field = field - velocity*phi(t%nz + t%first(k) - 1 + i)
            extra = 0
            if (t%fields == 3) extra = disc(i)*phi(2*t%nz + t%first(k) - 1 + i)
        end subroutine find_field

        subroutine drive_adjoint(i, direction, c)
            integer, intent(in) :: i, direction
            complex(dp), intent(in) :: c
            complex(dp) :: first
            call find_field(i, direction)
            first = source + flow(i)*merge(1, -1, direction == 1)
            gyro_b(i) = gyro_b(i) + c*field*first
            source_b = source_b + c*(gyro(i)*field + extra)
            flow_b(i) = flow_b(i) + c*(gyro(i)*field + extra)*merge(1, -1, direction == 1)
            if (t%fields == 1) return
            if (t%fields == 3) disc_b(i) = disc_b(i) + c*first*phi(2*t%nz + t%first(k) - 1 + i)
            associate (v_b => -c*gyro(i)*first*phi(t%nz + t%first(k) - 1 + i)*velocity)
                g%dl = g%dl + v_b/t%dl
                time_b(step) = time_b(step) - v_b/time(step)
            end associate
        end subroutine drive_adjoint

        complex(dp) function moment(left, i, direction)
            !! Fields of left at a point with J0, -v_par J0 and T/Z E (1 - xi^2) L
            complex(dp), intent(in) :: left(:)
            integer, intent(in) :: i, direction
            moment = gyro(i)*bare(left, i, direction)
            if (t%fields == 3) moment = moment + disc(i)*left(2*t%nz + t%first(k) - 1 + i)
        end function moment

        complex(dp) function bare(left, i, direction)
            !! Fields of left at a point with 1 and -v_par
            complex(dp), intent(in) :: left(:)
            integer, intent(in) :: i, direction
            associate (z => t%first(k) - 1 + i)
                bare = left(z)
                if (t%fields >= 2) bare = bare &
                    - merge(1, -1, direction == 1)*u*t%speed(z, k)*left(t%nz + z)
            end associate
        end function bare
    end subroutine cell_orbit

    subroutine pitch_gradient(t, g)
        !! From the pitch cells of gk_line_setup to |B|
        type(gk_line_t), intent(in) :: t
        type(gk_gradient_t), intent(inout) :: g
        complex(dp) :: bound(2, t%cells), a_b, b_b, c
        real(dp) :: a, b, edge, step, value, part(2)
        integer :: k, z, side, own, j, low, high, at
        bound = 0
        low = minloc(t%bmag, 1); high = maxloc(t%bmag, 1)
        ! Exchange edge sqrt(1 - edge B)/(2 B step) through the edges between cells
        do k = 1, t%cells
            at = merge(1, 2, k <= t%trapped)
            edge = t%bound(at, k)
            do z = t%first(k), t%last(k)
                j = partner(t, z, k)
                if (j < 0) cycle
                step = (t%bound(2, k) - t%bound(1, k))/2
                if (j > 0) step = step + (t%bound(2, j) - t%bound(1, j))/2
                value = edge*sqrt(max(0.0_dp, 1 - edge*t%bmag(z)))/t%bmag(z)/step/2
                if (value <= 0) cycle
                c = sum(g%exchange(:, z, k))*value
                bound(at, k) = bound(at, k) + c*(1/edge - t%bmag(z)/(2*(1 - edge*t%bmag(z))))
                g%bmag(z) = g%bmag(z) - c*(1/t%bmag(z) + edge/(2*(1 - edge*t%bmag(z))))
                bound(:, k) = bound(:, k) + c/(2*step)*[1, -1]
                if (j > 0) bound(:, j) = bound(:, j) + c/(2*step)*[1, -1]
            end do
        end do
        do k = 1, t%cells
            do side = 1, 2
                do z = t%first(k), t%last(k)
                    own = average_index(t, k, side, z)
                    g%share(z, k) = g%share(z, k) + g%mass(own)/(2*t%bmag(z))
                    g%bmag(z) = g%bmag(z) - g%mass(own)*t%share(z, k)/(2*t%bmag(z)**2)
                end do
            end do
        end do
        do k = 1, t%cells
            do z = t%first(k), t%last(k)
                ! xi at the edges
                a = sqrt(1 - t%bound(1, k)*t%bmag(z))
                b = sqrt(max(0.0_dp, 1 - t%bound(2, k)*t%bmag(z)))
                c = g%speed(z, k)*t%speed(z, k)
                g%bmag(z) = g%bmag(z) + c/t%bmag(z)
                bound(:, k) = bound(:, k) + c/(t%bound(2, k) - t%bound(1, k))*[-1, 1]
                a_b = g%share(z, k) - c/(a - b) + g%xi2(z, k)*(2*a + b)/3
                b_b = -g%share(z, k) + c/(a - b) + g%xi2(z, k)*(2*b + a)/3
                a_b = -a_b/(2*a)
                b_b = merge(-b_b/(2*max(b, tiny(b))), (0.0_dp, 0.0_dp), b > 0)
                bound(:, k) = bound(:, k) + t%bmag(z)*[a_b, b_b]
                g%bmag(z) = g%bmag(z) + t%bound(1, k)*a_b + t%bound(2, k)*b_b
            end do
            ! Edges between 1/B_max and 1/B_min, those of passing cells below 1/B_max
            if (k <= t%trapped) then
                part = (t%level(k) - [1, 0])/real(t%levels(1), dp)
                g%bmag(low) = g%bmag(low) - sum(bound(:, k)*part)/t%bmag(low)**2
                part = 1 - part
            else
                part = 1 - ((t%level(k) - [0, 1])/real(t%levels(2), dp))**2
            end if
            g%bmag(high) = g%bmag(high) - sum(bound(:, k)*part)/t%bmag(high)**2
        end do
        ! Without the fluctuation of |B| gk_line_setup sets gradb to the curvature
        if (t%fields == 2) then
            g%curvature = g%curvature + g%gradb
            g%gradb = 0
        end if
    end subroutine pitch_gradient
end module milca_gk_line_gradient
