module ion_line_bottle
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, FIELD_OK
    implicit none
    real(dp), parameter :: tesla = 5
    real(dp), parameter, private :: r_axis = 0.4_dp, r0 = 0.2198_dp, kappa = 1.57_dp, delta = 0.6_dp
    !> Field along z at R = 1 m that changes by the share growth to the plates at z = -1
    !> and 1 m.
    type, extends(edge_field_t) :: bottle_t
        real(dp) :: growth = 0
    contains
        procedure :: eval => bottle
    end type
contains
    subroutine bottle(self, x, b, status, jac)
        class(bottle_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        status = FIELD_OK
        b = tesla*[-(x(1) - 1)*2*self%growth*x(3), 0.0_dp, 1 + self%growth*x(3)**2]
        if (.not. present(jac)) return
        jac = 0
        jac(1, 1) = -tesla*2*self%growth*x(3)
        jac(1, 3) = -tesla*(x(1) - 1)*2*self%growth
        jac(3, 3) = tesla*2*self%growth*x(3)
    end subroutine bottle
    !> Length from the end of the line [m] and field [T] at 2001 poloidal angles from -end to
    !> end, 2.5 cm outside of the last closed surface of LTX-beta in the model of Miller.
    subroutine ltx_line(end, theta, length, field)
        real(dp), intent(in) :: end
        real(dp), intent(out) :: theta(0:2000), length(0:2000), field(0:2000)
        real(dp), parameter :: b_axis = 0.224374548_dp, minor = 0.1948_dp, &
            q_edge = 3.69546081_dp, shear = 2.27976219_dp
        real(dp) :: slope
        integer :: i
        ! Poloidal flux per radius from the safety factor.
        slope = 0
        do i = 0, 1999
            slope = slope + jacobian(2*acos(-1.0_dp)*i/2000)/major(2*acos(-1.0_dp)*i/2000)**2/2000
        end do
        slope = slope*b_axis*r_axis/(q_edge/(1 - shear*(r0 - minor)/minor))
        do i = 0, 2000
            theta(i) = end*(real(i, dp)/1000 - 1)
            field(i) = hypot(b_axis*r_axis/major(theta(i)), slope/jacobian(theta(i))*arc(theta(i)))
            length(i) = field(i)*jacobian(theta(i))/slope
        end do
        ! Length along the line from the middle [m].
        length = [0.0_dp, (length(i - 1)/2 + length(i)/2, i=1, 2000)]*(theta(1) - theta(0))
        do i = 1, 2000
            length(i) = length(i) + length(i - 1)
        end do
    end subroutine ltx_line

    pure real(dp) function major(t)
        real(dp), intent(in) :: t
        major = r_axis + r0*cos(t + asin(delta)*sin(t))
    end function major
    !> Length of the surface per poloidal angle.
    pure real(dp) function arc(t)
        real(dp), intent(in) :: t
        arc = hypot(r0*sin(t + asin(delta)*sin(t))*(1 + asin(delta)*cos(t)), kappa*r0*cos(t))
    end function arc
    pure real(dp) function jacobian(t)
        real(dp), intent(in) :: t
        jacobian = major(t)*(cos(t + asin(delta)*sin(t))*kappa*r0*cos(t) + r0*sin(t + &
            asin(delta)*sin(t))*(1 + asin(delta)*cos(t))*kappa*sin(t))
    end function jacobian
end module ion_line_bottle

!> Kinetic ions on a field line against exact solutions (docs/edge-ion-kinetics.md).
program test_ion_line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use ion_line_bottle, only: bottle_t, ltx_line
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_given, BG_NF, BG_PHI, BG_N, BG_T
    use milca_edge_cells, only: edge_cells_t, cells_build, cell_of
    use milca_edge_orbit, only: orbit_space_t
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_ion_line, only: ion_line_t, ion_line_solve, ion_line_collisions, ion_line_collisions, ION_LINE_OK
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_point_source_t, mc_control_t, &
        mc_result_t, mc_run, MC_OK, CELL_NUMBER, TRI_COUNT, TRI_ENERGY
    implicit none
    character(32) :: check
    call get_command_argument(1, check)
    select case (check)
    case ('cold_source'); call cold_source()
    case ('mirror'); call mirror()
    case ('particles'); call particles(-0.4_dp, 0.0_dp)
    case ('relaxation'); call relaxation()
    case ('ltx_low'); call ltx(178.0_dp, 70.0_dp, 1.95e22_dp, 40.0_dp, 'dougherty', &
        [1.51_dp, 0.86_dp, 71.0_dp])
    case ('ltx_low_landau'); call ltx(178.0_dp, 70.0_dp, 1.95e22_dp, 40.0_dp, 'landau', &
        [0.0_dp, 0.0_dp, 0.0_dp])
    case ('ltx_low_nonlinear'); call ltx(178.0_dp, 70.0_dp, 1.95e22_dp, 40.0_dp, 'nonlinear', &
        [0.0_dp, 0.0_dp, 0.0_dp])
    case ('ltx_high_nonlinear'); call ltx(30.0_dp, 10.0_dp, 1.65e22_dp, 12.0_dp, 'nonlinear', &
        [0.0_dp, 0.0_dp, 0.0_dp])
    case ('ltx_high'); call ltx(30.0_dp, 10.0_dp, 1.65e22_dp, 12.0_dp, 'dougherty', &
        [2.18_dp, 1.45_dp, 8.04_dp])
    case ('ltx_high_landau'); call ltx(30.0_dp, 10.0_dp, 1.65e22_dp, 12.0_dp, 'landau', &
        [0.0_dp, 0.0_dp, 0.0_dp])
    case ('trapped'); call particles(0.5_dp, 4.0_dp)
    case default; error stop 'usage: test_ion_line cold_source|mirror|particles|trapped|'// &
        'relaxation|ltx_low|ltx_high|ltx_low_landau|ltx_high_landau|ltx_low_nonlinear|'// &
        'ltx_high_nonlinear'
    end select
contains

    !> Ions born at rest between two walls with Boltzmann electrons, (3) of the page. With the
    !> Dawson function D and the drop eta of the potential from the middle, the flux is sqrt(2) (2/pi) n_0 D(sqrt(eta)), largest at the wall, eta = 0.8540.
    subroutine cold_source()
        real(dp), parameter :: eta_wall = 0.854033_dp
        type(ion_line_t) :: line
        real(dp) :: error(3), place(3), eta, n0, exact, largest, x
        integer :: k, i, ns, status
        largest = dawson(sqrt(eta_wall))
        do k = 1, 3
            ns = 20*2**k
            call grid(line, ns, 28*2**k, -2.2_dp, 2.2_dp)
            line%source = 0
            ! At rest: half in each of the cells next to v = 0.
            i = minloc(abs(line%v), 1)
            line%source(i - 1:i, 1, :) = 0.5_dp/(line%v(i + 1) - line%v(i))
            call ion_line_solve(line, status)
            if (status /= ION_LINE_OK) error stop 'cold source: no solution'
            if (abs(sum(line%ions) - 2) > 1e-9_dp) error stop 'cold source: ions'
            if (abs(line%ions(1) - line%ions(2)) > 1e-7_dp) error stop 'cold source: symmetry'
            ! Density in the middle from that of the cell beside it.
            x = (line%s(ns/2 + 1) + line%s(ns/2 + 2))/2
            n0 = line%n(ns/2 + 1)*exp(drop(x*largest))
            exact = sqrt(2.0_dp)*2/acos(-1.0_dp)*largest
            error(k) = line%ions(2)/n0/exact - 1
            place(k) = 0
            do i = ns/2 + 1, ns
                x = (line%s(i) + line%s(i + 1))/2
                eta = log(n0/line%n(i))
                if (x < 0.9_dp) place(k) = max(place(k), abs(eta - drop(x*largest)))
            end do
            print '(a, i5, 2f9.4, a, i4)', 'cells, error of the flux and of the potential', ns, &
                error(k), place(k), ', steps', line%iterations
        end do
        if (abs(error(3)) > 0.01_dp .or. place(3) > 0.012_dp) error stop 'cold source: error'
        if (abs(error(2)/error(3)) < 2 .or. place(2)/place(3) < 1.8_dp) &
            error stop 'cold source: order'
    end subroutine cold_source

    !> A beam that climbs a mirror and a potential. v^2/2 + mu B + phi is constant, and ions
    !> with less energy than the top of the hill leave on the side they come from.
    subroutine mirror()
        real(dp), parameter :: mu = 0.5_dp, ratio = 1.5_dp, push = -0.2_dp
        type(ion_line_t) :: line
        real(dp) :: v0, x, gain, error(3)
        integer :: k, i, j, ns, status
        do k = 1, 3
            ns = 10*2**k
            do i = 1, 2
                call grid(line, ns, 20*2**k, -3.0_dp, 3.0_dp)
                line%mu = [mu]
                do j = 1, ns
                    x = (line%s(j) + line%s(j + 1))/2
                    line%b(j) = 1 + (ratio - 1)*(1 + x)/2
                    line%slope(j) = (ratio - 1)/2
                end do
                line%force = spread(push, 1, ns)
                ! The hill is mu (ratio - 1) - 2 push = 0.65 high at the far end.
                v0 = merge(1.6_dp, 0.8_dp, i == 1)
                line%source = 0
                do j = 1, size(line%v) - 1
                    x = (line%v(j) + line%v(j + 1))/2
                    line%source(j, 1, 1) = exp(-((x - v0)/0.12_dp)**2)
                end do
                line%source = line%source/(sum(line%source(:, 1, 1)*(line%v(2:) - &
                    line%v(:size(line%v) - 1)))*(line%s(2) - line%s(1)))
                call ion_line_solve(line, status)
                if (status /= ION_LINE_OK) error stop 'mirror: no solution'
                if (abs(sum(line%ions) - 1) > 1e-11_dp) error stop 'mirror: ions'
                if (i == 1) then
                    gain = (v0**2 + 0.12_dp**2/2)/2 + mu + 2*push
                    error(k) = line%energy(2)/line%ions(2)/gain - 1
                    if (line%ions(2) < 0.999_dp) error stop 'mirror: passing ions'
                else
                    if (line%ions(1) < 1 - 0.1_dp/4**k) error stop 'mirror: reflected ions'
                end if
            end do
            print '(a, i5, 3es11.3)', 'cells, error of the energy, ions through and back', ns, &
                error(k), 1 - line%ions(1), line%ions(2)
        end do
        if (abs(error(3)) > 2e-3_dp) error stop 'mirror: energy'
        if (abs(error(2)/error(3)) < 2.5_dp) error stop 'mirror: order'
    end subroutine mirror

    !> Ions born with the temperature of the electrons in a field that changes by the share
    !> growth to both walls, with collisions of the strength rate. Those that a rising field
    !> traps leave by collisions alone. Particles in the potential of the finite volumes have to return its density.
    subroutine particles(growth, rate)
        real(dp), intent(in) :: growth, rate
        integer, parameter :: batches = 8, nz = 401, bins = 10
        real(dp), parameter :: mass = 3.3435837768e-27_dp, qe = 1.602176634e-19_dp, te = 100*qe, &
            coulomb = 15, permittivity = 8.8541878128e-12_dp
        type(ion_line_t) :: line
        type(bottle_t), target :: field
        type(edge_mesh_t), target :: mesh
        type(edge_bg3d_t), target :: bg
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: ion
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        type(edge_cells_t) :: cells
        real(dp) :: n(bins), mean(bins), square(bins), energy, energy2, exact, c, &
            values(BG_NF, 4, 4, nz), z(nz), d, r(4), before(bins), e0
        integer :: k, i, j, status
        c = sqrt(te/mass)
        do k = 1, 2
            before = n
            e0 = exact
            call bottle_line(line, 10*2**k, 20*2**k, 6*2**(k - 1), growth, rate)
            call ion_line_solve(line, status)
            if (status /= ION_LINE_OK) error stop 'particles: no solution'
            exact = sum(line%energy)/sum(line%ions)
            call rebin(line, n)
        end do
        print '(a, 2f9.5)', 'change with the grid: density and energy at the wall', &
            maxval(abs(before/n - 1)), abs(e0/exact - 1)

        ! turned by 0.05, so that the line does not end on an edge between triangles
        call mesh_add_revolution(mesh, 1, reshape([0.8_dp, -1.0_dp, 1.2_dp, -1.0_dp, 1.2_dp, &
            1.0_dp, 0.8_dp, 1.0_dp, 0.8_dp, -1.0_dp], [2, 5]), 0.05_dp, 0.05_dp + 2*acos(-1.0_dp), 36)
        call mesh_finalize(mesh, 32)
        z = [(2.0_dp*(i - 1)/(nz - 1) - 1, i=1, nz)]
        r = [0.8_dp, 0.95_dp, 1.05_dp, 1.2_dp]
        values = 0
        ! rate = n ln(Lambda) e^4/(4 pi eps0^2 m^2) L/c^4 with L = 1 m
        values(BG_N, :, :, :) = max(rate*c**4*4*acos(-1.0_dp)*(permittivity*mass/qe**2)**2/ &
            coulomb, 1e10_dp)
        values(BG_T, :, :, :) = te
        associate (x => (line%s(2:) + line%s(:size(line%n)))/2)
            do i = 1, nz
                j = max(1, min(count(x < z(i)), size(x) - 1))
                d = (z(i) - x(j))/(x(j + 1) - x(j))
                values(BG_PHI, :, :, i) = te/qe*((1 - d)*log(line%n(j)) + d*log(line%n(j + 1)))
            end do
        end associate
        call bg3d_given(bg, 2*acos(-1.0_dp), r, z, values, status)
        if (status /= 0) error stop 'particles: plasma'
        space%field => field; space%mesh => mesh; space%bg => bg
        field%growth = growth
        plasma%bg => bg
        if (rate > 0) then
            plasma%mass = [mass]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
            plasma%coulomb_log = coulomb
        end if
        ion%mass = mass
        allocate (source%x(3, nz - 1), source%cdf(nz - 1))
        do i = 1, nz - 1
            source%x(:, i) = [1.0_dp, 0.0_dp, (z(i) + z(i + 1))/2]
            source%cdf(i) = 1/(1 + growth*source%x(3, i)**2)
            if (i > 1) source%cdf(i) = source%cdf(i) + source%cdf(i - 1)
        end do
        source%cdf = source%cdf/source%cdf(nz - 1)
        source%energy = 0; source%charge = 1; source%rate = 1
        call cells_build(cells, [0.8_dp, 1.2_dp], [-1.0_dp, 1.0_dp], 1, 2*bins, 1)
        control%markers = 10000; control%step_length = 0.8_dp
        mean = 0; square = 0; energy = 0; energy2 = 0
        do k = 1, batches
            control%seed = k
            call mc_run(space, plasma, ion, source, control, res, cells)
            if (res%status /= MC_OK) error stop 'particles: run'
            if (abs(sum(res%tri(TRI_COUNT, :)) - 1) > 1e-9_dp) error stop 'particles: ions'
            associate (part => [(sum([(res%cell(CELL_NUMBER, cell_of(cells, [1.0_dp, 0.0_dp, &
                    j*(i - 0.5_dp)/bins])), j=-1, 1, 2)]), i=1, bins)]*c*bins/2)
                mean = mean + part/batches
                square = square + part**2/batches
            end associate
            d = sum(res%tri(TRI_ENERGY, :))/te
            energy = energy + d/batches; energy2 = energy2 + d**2/batches
        end do
        square = sqrt(max(square - mean**2, 0.0_dp)/(batches - 1))
        energy2 = sqrt(max(energy2 - energy**2, 0.0_dp)/(batches - 1))
        do i = 1, bins
            print '(f7.3, 2f10.5, 2es10.2)', (i - 0.5_dp)/bins, n(i), mean(i), &
                mean(i)/n(i) - 1, square(i)/n(i)
        end do
        print '(a, 2f9.5, es10.2)', 'energy at the wall over T_e, finite volumes and particles', &
            exact, energy, energy2
        ! The rest is the error of the finite volumes, below the change on the last refinement.
        if (any(abs(mean - n) > 4*square + abs(before - n))) error stop 'particles: density'
        if (abs(energy - exact) > 4*energy2 + abs(e0 - exact)) error stop 'particles: energy'
    end subroutine particles

    !> Landau collisions of a Maxwellian with the temperatures 1 along and 1 + a across the
    !> field: d t_perp/dt = -nu (t_perp - t_par), t_par + 2 t_perp and the momentum stay,
    !>   nu = gam/(2 sqrt(pi)) t_par^(-3/2) (-3 + (a + 3) atan(sqrt(a))/sqrt(a))/a^2
    !> with gam for the density 1 (NRL Plasma Formulary, thermal equilibration, atanh for a < 0).
    subroutine relaxation()
        type(ion_line_t) :: line
        real(dp), allocatable :: f(:, :, :), rate(:, :, :), v(:)
        real(dp) :: a, exact, found(4), error, before, x
        integer :: i, j, k, m, nv, nm
        before = 0
        do k = 1, 2
            a = merge(1.0_dp, -0.5_dp, k == 1)
            x = sqrt(abs(a))
            exact = 1/(2*sqrt(acos(-1.0_dp)))*(-3 + (a + 3)*merge(atan(x), atanh(x), a > 0)/x)/a**2
            do i = 1, 3
                nv = 10*2**i; nm = 6*2**i
                call grid(line, 2, nv, -5.0_dp, 5.0_dp)
                deallocate (line%source)
                call moments(line, nm)
                line%mu = line%mu*2; line%weight = line%weight*2
                line%rate = [1.0_dp, 1.0_dp]; line%t = [1.0_dp, 1.0_dp]; line%u = [0.0_dp, 0.0_dp]
                line%own = .true.; line%nonlinear = .true.
                v = (line%v(2:) + line%v(:nv))/2
                allocate (f(nv, nm, 2))
                do m = 1, nm
                    do j = 1, nv
                        f(j, m, :) = exp(-(v(j) - 0.3_dp)**2/2 - line%mu(m)/(1 + a))/(1 + a)/ &
                            sqrt(2*acos(-1.0_dp))
                    end do
                end do
                rate = ion_line_collisions(line, f)
                found = 0
                do m = 1, nm
                    found = found + line%weight(m)*(line%v(2) - line%v(1))*[sum(rate(:, m, 1)), &
                        sum(rate(:, m, 1)*v), sum(rate(:, m, 1)*(v**2/2 + line%mu(m))), &
                        sum(rate(:, m, 1))*line%mu(m)]
                end do
                deallocate (f)
                print '(a, f6.2, 2i4, 3es10.2, 2f10.5)', 'anisotropy, cells, change of '// &
                    'number, momentum, energy, rate, exact', a, nv, nm, found(:3), -found(4)/a, exact
                if (any(abs(found(:3)) > 1e-12_dp)) error stop 'relaxation: conservation'
                error = abs(-found(4)/a/exact - 1)
                if (i > 1 .and. error > before/3) error stop 'relaxation: order'
                before = error
            end do
            if (error > 5e-3_dp) error stop 'relaxation: rate'
        end do
    end subroutine relaxation

    !> Scrape-off layer of LTX-beta between two limiters, hydrogen that collides with itself
    !> after Dougherty, electrons of the temperature te [eV]: input gr30 and gt30 of Maan et al.
    !> (arXiv:2610.35455), whose collision frequency belongs to ti. The source [1/(m^3 s)] with
    !> the temperature t_source fills the inner half of the poloidal angle.
    subroutine ltx(te, ti, source, t_source, kind, published)
        character(*), intent(in) :: kind
        real(dp), intent(in) :: published(3)
        real(dp), intent(in) :: te, ti, source, t_source
        real(dp), parameter :: end = 0.62_dp*acos(-1.0_dp), density = 1.78e18_dp, &
            proton = 1.67262192e-27_dp, qe = 1.602176634e-19_dp, eps0 = 8.8541878128e-12_dp
        type(ion_line_t) :: line
        real(dp), allocatable :: angle(:)
        character(len=8) :: text
        real(dp) :: got(3), particles, energy, c, nu, unit, a, b, v0
        real(dp), dimension(0:2000) :: length, theta, field
        integer :: i, j, m, ns, nv, nm, status
        c = sqrt(te*qe/proton)
        nu = (6.6_dp - 0.5_dp*log(density/1e20_dp) + 1.5_dp*log(ti))*qe**4*density/(12* &
            acos(-1.0_dp)**1.5_dp*eps0**2*sqrt(proton)*(ti*qe)**1.5_dp)
        call ltx_line(end, theta, length, field)
        length = length - length(1000)
        unit = length(2000)
        ns = 20; nv = 20; nm = 24
        if (command_argument_count() == 4) then
            call get_command_argument(2, text); read (text, *) ns
            call get_command_argument(3, text); read (text, *) nv
            call get_command_argument(4, text); read (text, *) nm
        end if
        v0 = sqrt(ti/te)
        call grid(line, ns, nv, -4.5_dp*v0, 4.5_dp*v0)
        line%s = line%s*unit
        deallocate (line%source)
        allocate (line%source(nv, nm, ns), angle(ns), source=0.0_dp)
        call moments(line, nm)
        line%mu = line%mu*1.5_dp*ti/te/field(1000); line%weight = line%weight*1.5_dp*ti/te/ &
            field(1000)
        do i = 1, ns
            a = centre(line, i)
            j = min(count(length <= a) - 1, 1999)
            b = (a - length(j))/(length(j + 1) - length(j))
            angle(i) = (1 - b)*theta(j) + b*theta(j + 1)
            line%b(i) = (1 - b)*field(j) + b*field(j + 1)
            line%slope(i) = (field(j + 1) - field(j))/(length(j + 1) - length(j))
            if (abs(angle(i)) > end/2) cycle
            do m = 1, nm
                line%source(:, m, i) = exp(-line%mu(m)*line%b(i)*te/t_source)*(erf(line%v(2:)* &
                    sqrt(te/t_source/2)) - erf(line%v(:nv)*sqrt(te/t_source/2)))/2/ &
                    (line%v(2:) - line%v(:nv))*te/t_source*source/c/1e18_dp
            end do
        end do
        line%rate = spread(nu/c, 1, ns); line%t = 0*line%rate + ti/te; line%u = 0*line%rate
        line%dougherty = kind == 'dougherty'; line%own = .true.
        line%nonlinear = kind == 'nonlinear'
        ! Landau with the frequency nu of the friction at the density and temperature of nu
        if (.not. line%dougherty) line%rate = nu/c*3*sqrt(acos(-1.0_dp))/8*(4*ti/te)**1.5_dp/ &
            (density/1e18_dp)
        call ion_line_solve(line, status, tolerance=1e-6_dp)
        if (status /= ION_LINE_OK) error stop 'ltx: no solution'
        print '(a, 2i5, 2f9.3, es10.2)', '# cells, steps, length [m], mirror ratio, nu [1/s]', &
            ns, line%iterations, 2*unit, field(2000)/field(1000), nu
        print '(a)', '# angle, density [1e18 m^-3], flow [km/s], ion temperature [eV]'
        do i = ns/2 + 1, ns
            print '(4f10.4)', angle(i), line%n(i), line%u(i)*c/1e3_dp, line%t(i)*te
        end do
        call balance(line, particles, energy)
        print '(a, 2f9.4)', '# ions and energy on the walls over supply', particles, energy
        if (abs(particles - 1) > 1e-6_dp) error stop 'ltx: ions'
        if (abs(energy - 1) > 0.02_dp) error stop 'ltx: energy'
        ! Read from figure 6 of the paper to 2 %. 40 cells along the line change n by up to 7 %.
        if (kind /= 'dougherty') return
        got = [line%n(ns/2 + 1), line%n(ns), line%t(ns/2 + 1)*te]
        print '(a, 3f8.4)', '# over Gkeyll: density middle, end, temperature middle', got/published
        if (any(abs(got/published - 1) > 0.07_dp)) error stop 'ltx: Gkeyll'
    end subroutine ltx

    !> Ions on the walls over the source, and their energy over the energy of the source and
    !> the work of the electric field. Collisions of the ions with each other change neither.
    subroutine balance(line, particles, energy)
        type(ion_line_t), intent(in) :: line
        real(dp), intent(out) :: particles, energy
        real(dp) :: born, heat, work, flux(size(line%b)), v(size(line%v) - 1), ds
        integer :: i, m, ns
        ns = size(line%b); v = (line%v(2:) + line%v(:size(v)))/2
        born = 0; heat = 0; flux = 0
        do i = 1, ns
            ds = line%s(i + 1) - line%s(i)
            do m = 1, size(line%mu)
                associate (w => line%weight(m)*(line%v(2:) - line%v(:size(v))))
                    born = born + ds*sum(w*line%source(:, m, i))
                    heat = heat + ds*sum(w*line%source(:, m, i)*(v**2/2 + line%mu(m)*line%b(i)))
                    flux(i) = flux(i) + sum(w*line%f(:, m, i)*v)
                end associate
            end do
        end do
        ! Potential ln n, continued to the walls by half a cell with the last slope.
        work = 0
        do i = 1, ns - 1
            work = work - (flux(i) + flux(i + 1))/2*log(line%n(i + 1)/line%n(i))
        end do
        work = work + flux(1)*log(line%n(2)/line%n(1))/2*(line%s(2) - line%s(1))/ &
            (centre(line, 2) - centre(line, 1))*2 - flux(ns)*log(line%n(ns)/line%n(ns - 1))/2* &
            (line%s(ns + 1) - line%s(ns))/(centre(line, ns) - centre(line, ns - 1))*2
        particles = sum(line%ions)/born
        energy = sum(line%energy)/(heat + work)
        print '(a, 3f9.4)', '# source temperature, work, wall energy per ion', heat/born/1.5_dp, &
            work/born, sum(line%energy)/born
    end subroutine balance

    pure real(dp) function centre(line, i)
        type(ion_line_t), intent(in) :: line
        integer, intent(in) :: i
        centre = (line%s(i) + line%s(i + 1))/2
    end function centre

    !> Nodes from mu = 0 to 12, equal steps in the velocity across the field, with the
    !> integrals of the linear elements between them.
    subroutine moments(line, nm)
        type(ion_line_t), intent(inout) :: line
        integer, intent(in) :: nm
        integer :: m
        line%mu = [(12*((m - 1.0_dp)/(nm - 1))**2, m=1, nm)]
        line%weight = [(line%mu(min(m + 1, nm)) - line%mu(max(m - 1, 1)), m=1, nm)]/2
    end subroutine moments

    !> Ions per length of the tube, n/B, as mean of equal bins from the middle to a wall.
    subroutine rebin(line, n)
        type(ion_line_t), intent(in) :: line
        real(dp), intent(out) :: n(:)
        real(dp) :: lo, hi
        integer :: i, j
        n = 0
        do j = 1, size(n)
            lo = (j - 1.0_dp)/size(n); hi = real(j, dp)/size(n)
            do i = 1, size(line%n)
                n(j) = n(j) + max(0.0_dp, min(hi, line%s(i + 1)) - max(lo, line%s(i)))* &
                    line%n(i)/line%b(i)/(hi - lo)
            end do
        end do
    end subroutine rebin

    !> Source of one ion with the Maxwellian of the electrons, uniform in space.
    subroutine bottle_line(line, ns, nv, nm, growth, rate)
        type(ion_line_t), intent(out) :: line
        integer, intent(in) :: ns, nv, nm
        real(dp), intent(in) :: growth, rate
        ! Gauss-Laguerre, zeros of L_6
        real(dp), parameter :: node(6) = [0.222846604179260689464_dp, 1.18893210167262303074_dp, &
            2.99273632605931407769_dp, 5.77514356910451050184_dp, 9.83746741838258991772_dp, &
            15.9828739806017017825_dp]
        real(dp) :: x
        integer :: i, m
        call grid(line, ns, nv, -5.0_dp, 5.0_dp)
        deallocate (line%source)
        allocate (line%source(nv, merge(nm, 6, rate > 0), ns))
        line%mu = node
        ! x exp(x)/(7 L_7(x))^2, without the exp(-mu B) of B = 1
        line%weight = node*exp(node)/(7*laguerre(7, node))**2
        if (rate > 0) then
            call moments(line, nm)
            line%rate = spread(rate, 1, ns); line%t = 0*line%rate + 1; line%u = 0*line%rate
        end if
        do i = 1, ns
            x = (line%s(i) + line%s(i + 1))/2
            line%b(i) = 1 + growth*x**2
            line%slope(i) = 2*growth*x
            do m = 1, size(line%mu)
                line%source(:, m, i) = exp(-line%mu(m)*line%b(i))*(erf(line%v(2:)/sqrt(2.0_dp)) - &
                    erf(line%v(:nv)/sqrt(2.0_dp)))/(line%v(2:) - line%v(:nv))
            end do
        end do
        x = 0
        do i = 1, ns
            do m = 1, size(line%mu)
                x = x + line%weight(m)*(line%s(i + 1) - line%s(i))* &
                    sum(line%source(:, m, i)*(line%v(2:) - line%v(:nv)))
            end do
        end do
        line%source = line%source/x
    end subroutine bottle_line

    elemental real(dp) function laguerre(n, x) result(l)
        integer, intent(in) :: n
        real(dp), intent(in) :: x
        real(dp) :: below, next
        integer :: k
        below = 1; l = 1 - x
        do k = 1, n - 1
            next = ((2*k + 1 - x)*l - k*below)/(k + 1)
            below = l; l = next
        end do
    end function laguerre

    !> Cells between -1 and 1 that shrink towards the walls.
    subroutine grid(line, ns, nv, lo, hi)
        type(ion_line_t), intent(out) :: line
        integer, intent(in) :: ns, nv
        real(dp), intent(in) :: lo, hi
        real(dp) :: x
        integer :: i
        allocate (line%s(ns + 1), line%b(ns), line%slope(ns), line%source(nv, 1, ns))
        do i = 0, ns
            x = 2*real(i, dp)/ns - 1
            line%s(i + 1) = sign(1 - (1 - abs(x))**2, x)
        end do
        line%v = [(lo + (hi - lo)*i/nv, i=0, nv)]
        line%b = 1; line%slope = 0; line%mu = [0.0_dp]; line%weight = [1.0_dp]
    end subroutine grid

    !> eta with D(sqrt(eta)) = d below the maximum.
    pure real(dp) function drop(d) result(eta)
        real(dp), intent(in) :: d
        real(dp) :: lo, hi, x
        integer :: i
        lo = 0; hi = 0.92414_dp
        do i = 1, 50
            x = (lo + hi)/2
            if (dawson(x) < d) then
                lo = x
            else
                hi = x
            end if
        end do
        eta = lo**2
    end function drop

    !> exp(-x^2) int_0^x exp(t^2) dt = x sum_k (-2 x^2)^k/(1 3 5 ... (2k + 1)).
    pure real(dp) function dawson(x)
        real(dp), intent(in) :: x
        real(dp) :: term
        integer :: k
        term = x; dawson = x
        do k = 1, 60
            term = -term*2*x**2/(2*k + 1)
            dawson = dawson + term
        end do
    end function dawson
end program test_ion_line
