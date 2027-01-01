module milca_ic_full_wave
    ! Wave equation of a hot plasma in the poloidal plane or on a line across it, for one toroidal
    ! mode (docs/ion-cyclotron-waves.md, (5) to (8)). The components of the field across and along
    ! the static field are Fourier sums in R and Z: the one along it is smaller by the ratio of the
    ! masses, and the turn of the axes would hide it in any fixed ones. The current is the Weyl
    ! transform of the local susceptibility of the whole wave vector in these components, so that
    ! every Larmor radius is included and a plasma without resonances absorbs nothing, to rounding.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_fft, only: fft_c2c, fortnum_fft_plan_t, fft_c2c_plan_init, fortnum_fft_workspace_t, &
        fft_workspace_init
    use fortnum_lapack_lu, only: fortnum_zgetrf, fortnum_zgetrs
    use milca_ic_dielectric, only: ic_species_t, ic_state_t, ic_susceptibility, ic_cold, ic_frame, &
        ic_axes, IC_C, IC_EPS0
    implicit none
    private
    public :: ic_plane_t, ic_wave_t, ic_plane, ic_solve, ic_field

    integer, parameter, public :: IC_VACUUM = 0, IC_PLASMA = 1, IC_WALL = 2

    !> Rectangle of the poloidal plane with its plasma on 2 modes(1) x 2 modes(2) points at the
    !> centres of equal cells. modes(2) = 1: a line along R, the wave has the index vertical along Z
    type :: ic_plane_t
        real(dp) :: corner(2) = 0, size(2) = 1 !! [m], R and Z
        integer :: modes(2) = [32, 1]
        real(dp) :: omega = 0, toroidal = 0, vertical = 0 !! toroidal: mode number
        real(dp) :: width = 0 !! of ic_susceptibility
        !> (7). False: the tensor at the wave number of the field alone, as other codes have it
        logical :: centred = .true.
        type(ic_species_t), allocatable :: species(:)
        integer, allocatable :: region(:, :)
        real(dp), allocatable :: b(:, :, :) !! [T], along R, phi, Z
        type(ic_state_t), allocatable :: state(:, :, :) !! (species, i, j)
        real(dp), allocatable :: loss(:, :) !! Imaginary part added to the permittivity
        complex(dp), allocatable :: current(:, :, :) !! Current density of the antenna, any unit
    end type ic_plane_t

    type :: ic_wave_t
        integer :: status = 0
        !> Field [V/m] at the points for an absorbed power of 1 W
        complex(dp), allocatable :: field(:, :, :)
        complex(dp), allocatable :: amplitude(:, :) !! of its components in ic_axes
        !> Absorbed power [W/m^3] of the species, the last one that of `loss`
        real(dp), allocatable :: power(:, :, :)
        real(dp), allocatable :: share(:) !! Parts of the power
        real(dp) :: defect = 0 !! 1 - power out of the antenna over absorbed power
        !> Power of the amplitudes at the two highest wave numbers over that of all
        real(dp) :: unresolved = 0
    end type ic_wave_t
contains
    subroutine ic_plane(corner, extent, modes, species, omega, toroidal, p)
        !! Vacuum everywhere
        real(dp), intent(in) :: corner(2), extent(2), omega, toroidal
        integer, intent(in) :: modes(2)
        type(ic_species_t), intent(in) :: species(:)
        type(ic_plane_t), intent(out) :: p
        integer :: m(2)
        p%corner = corner; p%size = extent; p%modes = modes; p%omega = omega; p%toroidal = toroidal
        p%species = species
        m = points(modes)
        allocate (p%region(m(1), m(2)), source=IC_VACUUM)
        allocate (p%b(3, m(1), m(2)), p%loss(m(1), m(2)), source=0.0_dp)
        allocate (p%state(size(species), m(1), m(2)))
        allocate (p%current(3, m(1), m(2)), source=(0.0_dp, 0.0_dp))
    end subroutine ic_plane

    pure function points(modes) result(m)
        integer, intent(in) :: modes(2)
        integer :: m(2)
        m = merge(2*modes, 1, modes > 1)
    end function points

    subroutine ic_solve(p, wave)
        !! Solves (5) for the antenna. Dense equations, 3 modes(1) modes(2) unknowns
        type(ic_plane_t), intent(in) :: p
        type(ic_wave_t), intent(out) :: wave
        complex(dp), allocatable :: a(:, :), rhs(:, :), amplitude(:, :), drive(:), out(:, :, :)
        complex(dp), allocatable :: density(:, :, :), inner(:, :, :)
        real(dp), allocatable :: major(:), axes(:, :, :, :)
        integer, allocatable :: pivot(:)
        integer :: m(2), n, i, j, k, s, info, species
        real(dp) :: k0, cell, scale, total, radiated, high
        m = points(p%modes); n = product(p%modes); species = size(p%species)
        k0 = p%omega/IC_C
        major = p%corner(1) + p%size(1)*[(i - 0.5_dp, i=1, m(1))]/m(1)
        allocate (a(3*n, 3*n), rhs(3*n, 1), axes(3, 3, m(1), m(2)))
        do j = 1, m(2)
            do i = 1, m(1)
                axes(:, :, i, j) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
                if (norm2(p%b(:, i, j)) > 0) axes(:, :, i, j) = ic_axes(p%b(:, i, j))
            end do
        end do
        call assemble(p, major, axes, k0, a)
        ! The antenna: i times the current, weighted with R
        allocate (out(3, m(1), m(2)))
        do j = 1, m(2)
            do i = 1, m(1)
                out(:, i, j) = (0, 1)*matmul(p%current(:, i, j), axes(:, :, i, j))*major(i)
            end do
        end do
        call to_modes(p%modes, out, rhs(:, 1))
        drive = rhs(:, 1)
        allocate (pivot(3*n))
        call fortnum_zgetrf(3*n, 3*n, a, 3*n, pivot, info)
        wave%status = info
        if (info /= 0) return
        call fortnum_zgetrs('N', 3*n, 1, a, 3*n, pivot, rhs, 3*n, info)
        deallocate (a)
        amplitude = reshape(rhs, [3, n])
        radiated = -real(dot_product(rhs(:, 1), (0, -1)*drive))
        allocate (wave%field(3, m(1), m(2)), inner(3, m(1), m(2)))
        call to_points(p%modes, amplitude, inner)
        do j = 1, m(2)
            do i = 1, m(1)
                wave%field(:, i, j) = matmul(axes(:, :, i, j), inner(:, i, j))
            end do
        end do
        allocate (wave%power(species + 1, m(1), m(2)), wave%share(species + 1))
        call currents(p, major, axes, k0, amplitude, density)
        do s = 1, species
            call to_points(p%modes, density(:, :, s), out)
            do j = 1, m(2)
                do i = 1, m(1)
                    wave%power(s, i, j) = aimag(dot_product(inner(:, i, j), out(:, i, j))) &
                        /major(i)
                end do
            end do
        end do
        do j = 1, m(2)
            do i = 1, m(1)
                wave%power(species + 1, i, j) = p%loss(i, j)*sum(abs(wave%field(:, i, j))**2)
            end do
        end do
        do s = 1, species + 1
            wave%share(s) = sum(wave%power(s, :, :)*spread(major, 2, m(2)))/product(m)
        end do
        total = sum(wave%share)
        wave%defect = 1 - radiated/total
        ! To 1 W: omega eps0/2 times the integral over the torus
        cell = 2*acos(-1.0_dp)*product(p%size)
        scale = 1/(total*cell)
        wave%share = wave%share/total
        wave%power = wave%power*scale
        wave%field = wave%field*sqrt(scale/(p%omega*IC_EPS0/2))
        wave%amplitude = amplitude*sqrt(scale/(p%omega*IC_EPS0/2))
        high = 0
        do k = 1, n
            associate (at => mode(p%modes, k))
                if (any(p%modes > 1 .and. (at <= -p%modes/2 + 1 .or. at >= p%modes/2 - 2))) &
                    high = high + sum(abs(amplitude(:, k))**2)
            end associate
        end do
        wave%unresolved = high/sum(abs(amplitude)**2)
    end subroutine ic_solve

    pure subroutine ic_field(p, wave, at, field, slope)
        !! Components of the field [V/m] in ic_axes and their derivatives in R and Z at a place
        type(ic_plane_t), intent(in) :: p
        type(ic_wave_t), intent(in) :: wave
        real(dp), intent(in) :: at(2)
        complex(dp), intent(out) :: field(3), slope(3, 2)
        real(dp) :: number(2), from(2)
        complex(dp) :: e(3)
        integer :: k, c
        from = p%corner + p%size/(2*points(p%modes))
        field = 0; slope = 0
        do k = 1, size(wave%amplitude, 2)
            number = 2*acos(-1.0_dp)/p%size*mode(p%modes, k) + [0.0_dp, p%vertical*p%omega/IC_C]
            e = wave%amplitude(:, k)*exp((0, 1)*dot_product(number, at - from))
            field = field + e
            do c = 1, 2
                slope(:, c) = slope(:, c) + (0, 1)*number(c)*e
            end do
        end do
    end subroutine ic_field

    pure function mode(modes, k) result(at)
        !! Wave numbers of the amplitude k, -modes/2 to modes/2 - 1
        integer, intent(in) :: modes(2), k
        integer :: at(2)
        at = [mod(k - 1, modes(1)), (k - 1)/modes(1)] - modes/2
    end function mode

    subroutine permittivity(p, major, axes, index, which, eps)
        !! R times the tensor of (7) in the axes of the field at all points for one index of the
        !! wave, 9 components. which = 0: all species, loss, walls and vacuum, otherwise the
        !! susceptibility of one
        type(ic_plane_t), intent(in) :: p
        real(dp), intent(in) :: major(:), axes(:, :, :, :), index(2)
        integer, intent(in) :: which
        complex(dp), intent(out) :: eps(:, :, :)
        !> The field of a good conductor is E = 0. Its permittivity is real and absorbs nothing
        real(dp), parameter :: conductor = -1.0e7_dp
        complex(dp) :: t(3, 3)
        real(dp) :: q(3, 3), n(3)
        integer :: i, j, s, k
        do j = 1, size(p%region, 2)
            do i = 1, size(major)
                t = 0
                if (which == 0) then
                    do k = 1, 3
                        t(k, k) = merge(conductor, 1.0_dp, p%region(i, j) == IC_WALL) &
                            + (0, 1)*p%loss(i, j)
                    end do
                end if
                if (p%region(i, j) == IC_PLASMA) then
                    n = matmul([index(1), p%toroidal*IC_C/(p%omega*major(i)), index(2)], &
                        axes(:, :, i, j))
                    q = ic_frame([0.0_dp, 0.0_dp, 1.0_dp], n)
                    do s = 1, size(p%species)
                        if (which > 0 .and. s /= which) cycle
                        t = t + matmul(q, matmul(tensor(p%state(s, i, j)), transpose(q)))
                    end do
                end if
                eps(i, j, :) = major(i)*reshape(t, [9])
            end do
        end do
    contains
        pure function tensor(state) result(chi)
            type(ic_state_t), intent(in) :: state
            complex(dp) :: chi(3, 3)
            if (state%speed > 0) then
                chi = ic_susceptibility(state, p%species(s)%harmonics, dot_product(n, q(:, 3)), &
                    dot_product(n, q(:, 1)), p%width, p%species(s)%collisions)
            else
                chi = ic_cold(state, p%species(s)%collisions)
            end if
        end function tensor
    end subroutine permittivity

    subroutine assemble(p, major, axes, k0, a)
        !! (7): the matrix between the amplitudes m2 and m1. It depends on the mean of both wave
        !! numbers through the permittivity and on their difference through the transform in space
        type(ic_plane_t), intent(in) :: p
        real(dp), intent(in) :: major(:), axes(:, :, :, :), k0
        complex(dp), intent(out) :: a(:, :)
        complex(dp), allocatable :: eps(:, :, :), curl(:, :, :, :, :)
        real(dp) :: unit(2), n1(0:2), n2(0:2), half
        type(fortnum_fft_plan_t) :: plan(2)
        type(fortnum_fft_workspace_t) :: work(2)
        integer :: m(2), s1, s2, i1, i2, j1, j2, k, kk, row, col, low(2), d1, d2, last(2), &
            more(2)
        complex(dp) :: block(9)
        m = points(p%modes)
        unit = 2*acos(-1.0_dp)/(p%size*k0)
        do k = 1, 2
            call fft_c2c_plan_init(plan(k), m(k))
        end do
        call curls(p, major, axes, k0, plan, curl)
        low = -p%modes/2; last = merge(2*p%modes - 2, p%modes - 1, p%centred)
        half = merge(0.5_dp, 1.0_dp, p%centred); more = merge(0, p%modes, p%centred)
        !$omp parallel do collapse(2) schedule(dynamic) default(none) &
        !$omp shared(p, major, axes, a, curl, unit, plan, m, low, last, half, more) &
        !$omp private(eps, work, s1, s2, i1, i2, j1, j2, k, kk, row, col, block, n1, n2, d1, d2)
        do s2 = 0, last(2)
            do s1 = 0, last(1)
                if (.not. allocated(eps)) then
                    allocate (eps(m(1), m(2), 9))
                    call fft_workspace_init(work(1), plan(1)); call fft_workspace_init(work(2), plan(2))
                end if
                call permittivity(p, major, axes, unit*(low + [s1, s2]*half) + [0.0_dp, &
                    p%vertical], 0, eps)
                call transform(eps, plan, work)
                do j1 = max(0, s2 - p%modes(2) + 1), min(s2 + more(2), p%modes(2) - 1)
                    j2 = s2 - merge(j1, 0, p%centred)
                    do i1 = max(0, s1 - p%modes(1) + 1), min(s1 + more(1), p%modes(1) - 1)
                        i2 = s1 - merge(i1, 0, p%centred)
                        row = 3*(i1 + p%modes(1)*j1); col = 3*(i2 + p%modes(1)*j2)
                        d1 = 1 + modulo(i1 - i2, m(1)); d2 = 1 + modulo(j1 - j2, m(2))
                        n1 = [1.0_dp, unit*(low + [i1, j1]) + [0.0_dp, p%vertical]]
                        n2 = [1.0_dp, unit*(low + [i2, j2]) + [0.0_dp, p%vertical]]
                        block = -eps(d1, d2, :)
                        do kk = 0, 2
                            do k = 0, 2
                                block = block + n1(k)*n2(kk)*curl(:, k, kk, d1, d2)
                            end do
                        end do
                        a(row + 1:row + 3, col + 1:col + 3) = reshape(block, [3, 3])
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine assemble

    subroutine curls(p, major, axes, k0, plan, curl)
        !! Transforms of R G(k)^H G(l), where the curl over k0 of a component of unit amplitude with
        !! the index (N_R, N_Z) in the axes of the field is G(0) + N_R G(1) + N_Z G(2)
        type(ic_plane_t), intent(in) :: p
        real(dp), intent(in) :: major(:), axes(:, :, :, :), k0
        type(fortnum_fft_plan_t), intent(in) :: plan(2)
        complex(dp), allocatable, intent(out) :: curl(:, :, :, :, :)
        real(dp), parameter :: along(3, 3) = reshape([0, 0, 0, 0, 0, 1, 0, -1, 0], [3, 3])
        real(dp), parameter :: up(3, 3) = reshape([0, 1, 0, -1, 0, 0, 0, 0, 0], [3, 3])
        complex(dp), parameter :: im = (0, 1)
        complex(dp), allocatable :: g(:, :, :, :, :), f(:, :, :)
        type(fortnum_fft_workspace_t) :: work(2)
        complex(dp) :: around(3, 3)
        real(dp) :: dr(3, 3), dz(3, 3)
        integer :: m(2), i, j, k, l
        m = points(p%modes)
        allocate (g(3, 3, 0:2, m(1), m(2)), f(m(1), m(2), 9), curl(9, 0:2, 0:2, m(1), m(2)))
        do j = 1, m(2)
            do i = 1, m(1)
                around = 0
                around(1, 3) = im*p%toroidal/(k0*major(i)); around(3, 1) = -around(1, 3)
                around(3, 2) = 1/(k0*major(i))
                do k = 1, 3
                    do l = 1, 3
                        dr(l, k) = derivative(axes(l, k, :, j), i)*m(1)/p%size(1)
                        dz(l, k) = derivative(axes(l, k, i, :), j)*m(2)/p%size(2)
                    end do
                end do
                g(:, :, 0, i, j) = (matmul(along, dr) + matmul(up, dz))/k0 &
                    + matmul(around, axes(:, :, i, j))
                g(:, :, 1, i, j) = im*matmul(along, axes(:, :, i, j))
                g(:, :, 2, i, j) = im*matmul(up, axes(:, :, i, j))
            end do
        end do
        call fft_workspace_init(work(1), plan(1)); call fft_workspace_init(work(2), plan(2))
        do l = 0, 2
            do k = 0, 2
                do j = 1, m(2)
                    do i = 1, m(1)
                        f(i, j, :) = major(i)*reshape(matmul(conjg(transpose(g(:, :, k, i, j))), &
                            g(:, :, l, i, j)), [9])
                    end do
                end do
                call transform(f, plan, work)
                do j = 1, m(2)
                    do i = 1, m(1)
                        curl(:, k, l, i, j) = f(i, j, :)
                    end do
                end do
            end do
        end do
    end subroutine curls

    pure real(dp) function derivative(f, i) result(d)
        !! Of sixth order in the steps, of lower order next to the walls, which hold no field
        real(dp), intent(in) :: f(:)
        integer, intent(in) :: i
        integer :: n
        n = size(f)
        if (n == 1) then
            d = 0
        else if (i > 3 .and. i < n - 2) then
            d = (45*(f(i + 1) - f(i - 1)) - 9*(f(i + 2) - f(i - 2)) + f(i + 3) - f(i - 3))/60
        else
            d = (f(min(n, i + 1)) - f(max(1, i - 1)))/(min(n, i + 1) - max(1, i - 1))
        end if
    end function derivative

    subroutine transform(f, plan, work)
        !! Mean of f exp(-i k x) over the points, for every component
        complex(dp), intent(inout) :: f(:, :, :)
        type(fortnum_fft_plan_t), intent(in) :: plan(2)
        type(fortnum_fft_workspace_t), intent(inout) :: work(2)
        complex(dp) :: line(size(f, 2))
        integer :: i, j, k
        do k = 1, size(f, 3)
            do j = 1, size(f, 2)
                call fft_c2c(f(:, j, k), -1, plan(1), work(1))
            end do
            if (size(f, 2) == 1) cycle
            do i = 1, size(f, 1)
                line = f(i, :, k)
                call fft_c2c(line, -1, plan(2), work(2))
                f(i, :, k) = line
            end do
        end do
        f = f/(size(f, 1)*size(f, 2))
    end subroutine transform

    subroutine currents(p, major, axes, k0, amplitude, density)
        !! R chi E of every species at the wave numbers of the field
        type(ic_plane_t), intent(in) :: p
        real(dp), intent(in) :: major(:), axes(:, :, :, :), k0
        complex(dp), intent(in) :: amplitude(:, :)
        complex(dp), allocatable, intent(out) :: density(:, :, :)
        complex(dp), allocatable :: eps(:, :, :)
        type(fortnum_fft_plan_t) :: plan(2)
        type(fortnum_fft_workspace_t) :: work(2)
        real(dp) :: unit(2), half
        integer :: m(2), s, s1, s2, i1, i2, j1, j2, k, low(2), to, from, last(2), &
            more(2)
        m = points(p%modes); low = -p%modes/2
        last = merge(2*p%modes - 2, p%modes - 1, p%centred)
        half = merge(0.5_dp, 1.0_dp, p%centred); more = merge(0, p%modes, p%centred)
        unit = 2*acos(-1.0_dp)/(p%size*k0)
        allocate (density(3, size(amplitude, 2), size(p%species)), source=(0.0_dp, 0.0_dp))
        do k = 1, 2
            call fft_c2c_plan_init(plan(k), m(k))
        end do
        !$omp parallel do collapse(3) schedule(dynamic) default(none) reduction(+:density) &
        !$omp shared(p, major, axes, amplitude, unit, plan, m, low, last, half, more) &
        !$omp private(eps, work, s, s1, s2, i1, i2, j1, j2, to, from)
        do s = 1, size(p%species)
            do s2 = 0, last(2)
                do s1 = 0, last(1)
                    if (.not. allocated(eps)) then
                        allocate (eps(m(1), m(2), 9))
                        call fft_workspace_init(work(1), plan(1)); call fft_workspace_init(work(2), plan(2))
                    end if
                    call permittivity(p, major, axes, unit*(low + [s1, s2]*half) + [0.0_dp, &
                        p%vertical], s, eps)
                    call transform(eps, plan, work)
                    do j1 = max(0, s2 - p%modes(2) + 1), min(s2 + more(2), p%modes(2) - 1)
                        j2 = s2 - merge(j1, 0, p%centred)
                        do i1 = max(0, s1 - p%modes(1) + 1), min(s1 + more(1), p%modes(1) - 1)
                            i2 = s1 - merge(i1, 0, p%centred)
                            to = 1 + i1 + p%modes(1)*j1; from = 1 + i2 + p%modes(1)*j2
                            density(:, to, s) = density(:, to, s) &
                                + matmul(reshape(eps(1 + modulo(i1 - i2, m(1)), &
                                1 + modulo(j1 - j2, m(2)), :), [3, 3]), amplitude(:, from))
                        end do
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine currents

    subroutine to_modes(modes, f, a)
        !! Amplitudes of the field f at the points
        integer, intent(in) :: modes(2)
        complex(dp), intent(in) :: f(:, :, :)
        complex(dp), intent(out) :: a(3, *)
        complex(dp), allocatable :: g(:, :, :)
        type(fortnum_fft_plan_t) :: plan(2)
        type(fortnum_fft_workspace_t) :: work(2)
        integer :: k, c, at(2), m(2)
        m = points(modes)
        allocate (g(m(1), m(2), 3))
        do c = 1, 3
            g(:, :, c) = f(c, :, :)
        end do
        do k = 1, 2
            call fft_c2c_plan_init(plan(k), m(k)); call fft_workspace_init(work(k), plan(k))
        end do
        call transform(g, plan, work)
        do k = 1, product(modes)
            at = 1 + modulo(mode(modes, k), m)
            a(:, k) = g(at(1), at(2), :)
        end do
    end subroutine to_modes

    subroutine to_points(modes, a, f)
        integer, intent(in) :: modes(2)
        complex(dp), intent(in) :: a(:, :)
        complex(dp), intent(out) :: f(:, :, :)
        complex(dp), allocatable :: g(:, :, :)
        type(fortnum_fft_plan_t) :: plan(2)
        type(fortnum_fft_workspace_t) :: work(2)
        integer :: k, c, at(2), m(2)
        m = points(modes)
        allocate (g(m(1), m(2), 3), source=(0.0_dp, 0.0_dp))
        do k = 1, product(modes)
            at = 1 + modulo(mode(modes, k), m)
            g(at(1), at(2), :) = conjg(a(:, k))
        end do
        do k = 1, 2
            call fft_c2c_plan_init(plan(k), m(k)); call fft_workspace_init(work(k), plan(k))
        end do
        ! The inverse transform is the conjugate of the forward one of the conjugate
        call transform(g, plan, work)
        do c = 1, 3
            f(c, :, :) = conjg(g(:, :, c))*product(m)
        end do
    end subroutine to_points
end module milca_ic_full_wave
