module milca_bundle_run
    !! Every applicable program on one plasma bundle (docs/plasma-bundle.md#run). The programs keep
    !! their own inputs, which are written here into one directory and stay there.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_bundle, only: bundle_t, integer_text
    use milca_bundle_results, only: results_t, model_t, value_t, curve_t
    use milca_gfile, only: gfile_t, gfile_convert, gfile_write, gfile_radius, cocos_signs
    use milca_chart_file, only: chart_file_read
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_profile_geometry, only: volumes
    use milca_plasma_closures, only: bremsstrahlung
    use milca_fusion_reactivity_leaves, only: dt_reactivity
    use milca_vacuum_surfaces, only: psi_grid_t, surface_t, eqdsk_read, surface_build, profiles_of_psin
    use milca_equilibrium_import, only: imported_equilibrium_t, boundary_fit, spline_profile, &
        import_normalize, import_write, IMPORT_OK
    use milca_power_ledger
    implicit none
    private
    public :: bundle_run_all, nested_input

    integer, parameter :: nodes = 41
    !> Poloidal flux at which the charts of a G-EQDSK file end, as in chart_file_read
    real(dp), parameter :: last = 0.99_dp
    real(dp), parameter :: pi = acos(-1.0_dp), charge = 1.602176634e-19_dp, degree = 180/pi

    type :: plasma_t
        !! Profiles at equal steps of the radius x, which is 1 at the boundary of the chart. There
        !! the radius of the bundle is edge
        real(dp) :: edge = 1
        real(dp), dimension(nodes) :: x, rho, density, temperature, zeff, ion_density, pressure, &
            ion_temperature, deuterium, tritium, density_error, temperature_error
        logical :: complete = .false. !! profiles of electrons and ions
        logical :: errors = .false.
        real(dp) :: hydrogen_mass = 2, zeff_mean = 1, share(2) = 0 !! of D and T in the electrons
        integer :: impurity = 6
        !> Density, temperature and charge of each kind of ions at the nodes, and its mass [u]
        real(dp), allocatable :: each_density(:, :), each_temperature(:, :), each_charge(:, :), mass(:)
    end type plasma_t

    type :: shells_t
        !! Gauss points of the radius x and the volume that belongs to each
        real(dp), allocatable :: x(:), volume(:)
    end type shells_t

    type :: shop_t
        !! Where the programs are and where they work
        character(:), allocatable :: programs, directory, equilibrium, wout
        type(results_t) :: results
    end type shop_t
contains
    subroutine bundle_run_all(self, directory, programs, results, message)
        !! directory exists and is the place of all files. programs is the directory of MILCA's
        !! programs
        type(bundle_t), intent(in) :: self
        character(*), intent(in) :: directory, programs
        type(results_t), intent(out) :: results
        character(:), allocatable, intent(out) :: message
        type(shop_t) :: shop
        type(plasma_t) :: p
        class(flux_equilibrium_t), allocatable :: eq
        real(dp) :: unit
        integer :: nfp, status, k
        logical :: axisymmetric
        character(1024) :: reason
        message = ''
        shop%programs = programs; shop%directory = directory; shop%wout = ''
        allocate (shop%results%models(0), shop%results%values(0), shop%results%curves(0))
        shop%results%title = self%title; shop%results%time = self%time
        if (self%format == '') then
            message = 'the bundle has no equilibrium, so that no model applies'
            return
        end if
        if (allocated(self%gfile)) then
            shop%equilibrium = 'equilibrium_cocos1.eqdsk'
            call write_converted(self%gfile, directory//'/'//shop%equilibrium, message)
            if (message /= '') return
        else
            shop%equilibrium = trim(self%equilibrium)
            k = index(shop%equilibrium, '/', back=.true.)
            shop%equilibrium = 'input/'//shop%equilibrium(k + 1:)
            shop%wout = shop%equilibrium
        end if
        call chart_file_read(directory//'/'//shop%equilibrium, eq, nfp, unit, axisymmetric, status, &
            reason)
        if (status /= 0) then
            message = '&equilibrium: '//trim(reason)
            return
        end if
        p = resampled(self)
        call account(self, p, eq, nfp, shop)
        if (allocated(self%gfile)) call nested(self%gfile, shop)
        call beams(self, p, shop)
        call launchers(self, p, shop)
        call neutrons(self, p, shop)
        call ballooning(self, p, shop)
        call bootstrap(self, p, shop)
        call alphas(p, shop)
        do k = 1, size(self%antennas)
            call skip(shop, 'antenna', trim(self%antennas(k)%name), 'no model of ion cyclotron waves')
        end do
        if (shop%results%has_ledger) call shop%results%ledger%derive()
        results = shop%results
    end subroutine bundle_run_all

    ! ------------------------------------------------------------------ plasma

    function resampled(self) result(p)
        type(bundle_t), intent(in) :: self
        type(plasma_t) :: p
        real(dp), allocatable :: radius(:), charges(:), hydrogen(:)
        real(dp) :: n, t, ni, most
        integer :: k, j, i
        p%x = [((k - 1.0_dp)/(nodes - 1), k=1, nodes)]
        if (allocated(self%gfile)) then
            radius = gfile_radius(self%gfile)
            p%edge = between([((k - 1.0_dp)/(size(radius) - 1), k=1, size(radius))], radius**2, last)
            p%edge = sqrt(p%edge)
        else
            p%edge = self%rho_boundary
        end if
        p%rho = p%x*p%edge
        if (.not. allocated(self%rho) .or. size(self%ions) == 0) return
        p%complete = .true.
        p%errors = allocated(self%density_error) .and. allocated(self%temperature_error)
        p%density_error = 0; p%temperature_error = 0; p%deuterium = 0; p%tritium = 0
        allocate (charges(size(self%ions)), source=0.0_dp)
        allocate (hydrogen(4), source=0.0_dp)
        allocate (p%each_density(nodes, size(self%ions)), p%each_temperature(nodes, size(self%ions)), &
            p%each_charge(nodes, size(self%ions)))
        p%mass = self%ions%a
        do k = 1, nodes
            p%density(k) = between(self%rho, self%density, p%rho(k))
            p%temperature(k) = between(self%rho, self%temperature, p%rho(k))
            if (p%errors) then
                p%density_error(k) = between(self%rho, self%density_error, p%rho(k))/p%density(k)
                p%temperature_error(k) = between(self%rho, self%temperature_error, p%rho(k))/p%temperature(k)
            end if
            p%zeff(k) = 0; ni = 0; p%pressure(k) = charge*p%density(k)*p%temperature(k); most = 0
            do j = 1, size(self%ions)
                associate (o => self%ions(j))
                    n = between(self%rho, o%density, p%rho(k))
                    t = between(self%rho, o%temperature, p%rho(k))
                    ni = ni + n; most = most + n*t
                    p%pressure(k) = p%pressure(k) + charge*n*t
                    p%each_density(k, j) = n; p%each_temperature(k, j) = t; p%each_charge(k, j) = o%z
                    if (allocated(o%charge)) p%each_charge(k, j) = between(self%rho, o%charge, p%rho(k))
                    p%zeff(k) = p%zeff(k) + n*p%each_charge(k, j)**2
                    if (allocated(o%fast)) p%zeff(k) = p%zeff(k) + o%z**2*between(self%rho, o%fast, p%rho(k))
                    charges(j) = charges(j) + p%x(k)*n*o%z**2
                    i = nint(o%a)
                    if (nint(o%z) == 1 .and. i <= 3) then
                        hydrogen(i) = hydrogen(i) + p%x(k)*n
                        hydrogen(4) = hydrogen(4) + p%x(k)*n*o%a
                        if (i == 2) p%deuterium(k) = p%deuterium(k) + n
                        if (i == 3) p%tritium(k) = p%tritium(k) + n
                    end if
                end associate
            end do
            p%ion_density(k) = ni; p%ion_temperature(k) = most/max(ni, 1.0_dp)
            p%zeff(k) = p%zeff(k)/p%density(k)
        end do
        if (sum(hydrogen(:3)) > 0) p%hydrogen_mass = hydrogen(4)/sum(hydrogen(:3))
        p%zeff_mean = sum(p%x*p%density*p%zeff)/sum(p%x*p%density)
        p%share = hydrogen(2:3)/sum(p%x*p%density)
        where (self%ions%z < 1.5_dp) charges = 0
        if (maxval(charges) > 0) p%impurity = nint(self%ions(maxloc(charges, 1))%z)
    end function resampled

    pure real(dp) function between(x, y, at) result(value)
        real(dp), intent(in) :: x(:), y(:), at
        integer :: k
        k = min(max(count(x <= at), 1), size(x) - 1)
        value = y(k) + (at - x(k))/(x(k + 1) - x(k))*(y(k + 1) - y(k))
    end function between

    subroutine write_converted(g, path, message)
        !! For the readers of the programs: flux per radian, phi counter-clockwise, from axis to
        !! boundary with the sign of the current
        type(gfile_t), intent(in) :: g
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: message
        type(gfile_t) :: h
        h = g
        call gfile_convert(h, 1)
        call gfile_write(path, h, message)
    end subroutine write_converted

    ! ------------------------------------------------------------------ models

    subroutine account(self, p, eq, nfp, shop)
        !! Integrals over the plasma of what the bundle itself states
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        type(shop_t), intent(inout) :: shop
        real(dp), parameter :: per_reaction = reaction_energy(CHANNEL_DT)*1.0e6_dp*charge
        type(shells_t) :: many, few
        real(dp) :: fine(5), coarse(5), input(5), edge_error
        real(dp), dimension(2) :: e, i, n !! with many and few shells
        integer :: k
        real(dp) :: start
        start = seconds()
        many = shells(eq, nfp, 40); few = shells(eq, nfp, 20)
        call integrate(p, many, fine)
        call integrate(halved(p), few, coarse)
        edge_error = 0
        if (allocated(self%gfile)) edge_error = volume_error(shop%directory//'/'//shop%equilibrium, fine(1))
        input = -1
        if (p%complete .and. p%errors) call moved_integrals(self, many, fine, input)
        call done(shop, 'account', '', seconds() - start)
        ! Errors of shells, nodes and of the shape of the last surface add to each integral
        coarse = abs(fine - coarse) + edge_error*abs(fine)
        call add(shop, 'account', '', 'volume', 'm^3', fine(1), coarse(1), 0.0_dp, 0.0_dp)
        call add(shop, 'account', '', 'boundary in rho of the bundle', '1', p%edge, -1.0_dp, 0.0_dp, 0.0_dp)
        if (.not. p%complete) return
        call add(shop, 'account', '', 'thermal energy', 'MJ', fine(2)*1.0e-6_dp, coarse(2)*1.0e-6_dp, &
            1.0e-6_dp*input(2), 0.0_dp)
        call add(shop, 'account', '', 'bremsstrahlung', 'MW', fine(3)*1.0e-6_dp, coarse(3)*1.0e-6_dp, &
            1.0e-6_dp*input(3), -1.0_dp)
        call add(shop, 'account', '', 'mean electron density', 'm^-3', fine(5)/fine(1), &
            abs(fine(5)/fine(1))*(coarse(1)/fine(1) + coarse(5)/fine(5)), input(5)/fine(1), 0.0_dp)
        if (minval(p%share) > 0) &
            ! Error of the fit of Bosch and Hale, Nucl. Fusion 32, 611 (1992), 0.25 %
            call add(shop, 'account', '', 'fusion power of D-T', 'MW', fine(4)*per_reaction*1.0e-6_dp, &
                coarse(4)*per_reaction*1.0e-6_dp, 1.0e-6_dp*per_reaction*input(4), &
                2.5e-9_dp*fine(4)*per_reaction)
        do k = 1, size(self%sources)
            associate (o => self%sources(k))
                e = 0; i = 0; n = 0
                if (allocated(o%electrons)) e = [total(self%rho, o%electrons, p%edge, many), &
                    total(self%rho, o%electrons, p%edge, few)]
                if (allocated(o%ions)) i = [total(self%rho, o%ions, p%edge, many), &
                    total(self%rho, o%ions, p%edge, few)]
                if (allocated(o%particles)) n = [total(self%rho, o%particles, p%edge, many), &
                    total(self%rho, o%particles, p%edge, few)]
                if (abs(e(1)) + abs(i(1)) > 0) then
                    call add(shop, 'source', o%name, 'to electrons', 'MW', e(1)*1.0e-6_dp, &
                        (edge_error*abs(e(1)) + abs(e(1) - e(2)))*1.0e-6_dp, -1.0_dp, 0.0_dp)
                    call add(shop, 'source', o%name, 'to ions', 'MW', i(1)*1.0e-6_dp, &
                        (edge_error*abs(i(1)) + abs(i(1) - i(2)))*1.0e-6_dp, -1.0_dp, 0.0_dp)
                end if
                if (abs(n(1)) > 0) call add(shop, 'source', o%name, 'electrons', 's^-1', n(1), &
                    edge_error*abs(n(1)) + abs(n(1) - n(2)), -1.0_dp, 0.0_dp)
            end associate
        end do
        associate (l => shop%results%ledger)
            shop%results%has_ledger = .true.
            l%title = self%title; l%boundary = p%edge
            call l%set(W_THERMAL, fine(2)*1.0e-6_dp); call l%set(P_BREMSSTRAHLUNG, fine(3)*1.0e-6_dp)
            call l%set(DENSITY_VOLUME, fine(5)/fine(1))
            call l%set(DENSITY_CENTRE, p%density(1), ORIGIN_GIVEN)
            call l%set(P_BEAM, sum(self%beams%power)*1.0e-6_dp, ORIGIN_GIVEN)
            call l%set(P_ELECTRON_CYCLOTRON, sum(self%launchers%power)*1.0e-6_dp, ORIGIN_GIVEN)
            call l%set(P_ION_CYCLOTRON, sum(self%antennas%power)*1.0e-6_dp, ORIGIN_GIVEN)
            call l%set(P_OTHER, 0.0_dp, ORIGIN_NEGLECTED); call l%set(P_UNABSORBED, 0.0_dp, ORIGIN_NEGLECTED)
            call l%set(P_PROMPT, 0.0_dp, ORIGIN_NEGLECTED); call l%set(P_COLLISIONAL, 0.0_dp, ORIGIN_NEGLECTED)
            call l%set(P_EXCHANGE, 0.0_dp, ORIGIN_NEGLECTED)
            if (size(self%beams) == 0) then
                call l%set(P_SHINE, 0.0_dp); call l%set(P_MISSED, 0.0_dp); call l%set(P_FAST_BORN, 0.0_dp)
            end if
            if (minval(p%share) > 0) call l%set(reaction(CHANNEL_DT, PAIR_THERMAL), fine(4))
        end associate
        call curve(shop, 'account', '', 'pressure of the thermal plasma', 'Pa', p%rho, p%pressure)
        call curve(shop, 'account', '', 'electron density', 'm^-3', p%rho, p%density)
        call curve(shop, 'account', '', 'electron temperature', 'eV', p%rho, p%temperature)
    end subroutine account

    function shells(eq, nfp, n) result(grid)
        !! Four Gauss points in each of n equal steps
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp, n
        type(shells_t) :: grid
        integer, parameter :: order = 4
        real(dp) :: node(order), weight(order)
        real(dp), allocatable :: unused(:)
        integer :: k
        call gauss_legendre(order, node, weight)
        grid%x = [((k - 0.5_dp + node/2)/n, k=1, n)]
        call volumes(eq, nfp, grid%x, grid%volume, unused)
        grid%volume = grid%volume*[(weight, k=1, n)]/(2*n)
    end function shells

    pure function halved(p) result(q)
        !! On every second node. The straight lines between the nodes of p are wrong by a quarter of
        !! those of q, so that the change is three times the error
        type(plasma_t), intent(in) :: p
        type(plasma_t) :: q
        q = p
        if (.not. p%complete) return
        call thin(q%density); call thin(q%temperature); call thin(q%zeff); call thin(q%pressure)
        call thin(q%ion_temperature); call thin(q%deuterium); call thin(q%tritium)
    contains
        pure subroutine thin(y)
            real(dp), intent(inout) :: y(nodes)
            y(2:nodes - 1:2) = (y(1:nodes - 2:2) + y(3:nodes:2))/2
        end subroutine thin
    end function halved

    subroutine moved_integrals(self, grid, sums, input)
        !! Standard deviations of the integrals from independent errors: density of all species
        !! together, which keeps the plasma neutral, temperature of the electrons and all ions that
        !! state no error of their own, and density and temperature of each ion that states one
        type(bundle_t), intent(in) :: self
        type(shells_t), intent(in) :: grid
        real(dp), intent(in) :: sums(5)
        real(dp), intent(out) :: input(5)
        type(bundle_t) :: b
        integer :: j
        input = 0
        b = self
        b%density = self%density + self%density_error
        do j = 1, size(self%ions)
            b%ions(j)%density = self%ions(j)%density*(b%density/self%density)
            if (allocated(self%ions(j)%fast)) b%ions(j)%fast = self%ions(j)%fast*(b%density/self%density)
        end do
        call move()
        b%temperature = self%temperature + self%temperature_error
        do j = 1, size(self%ions)
            if (.not. allocated(self%ions(j)%temperature_error)) b%ions(j)%temperature = &
                self%ions(j)%temperature*(b%temperature/self%temperature)
        end do
        call move()
        do j = 1, size(self%ions)
            if (allocated(self%ions(j)%density_error)) then
                b%ions(j)%density = self%ions(j)%density + self%ions(j)%density_error
                call move()
            end if
            if (allocated(self%ions(j)%temperature_error)) then
                b%ions(j)%temperature = self%ions(j)%temperature + self%ions(j)%temperature_error
                call move()
            end if
        end do
    contains
        subroutine move()
            real(dp) :: other(5)
            call integrate(resampled(b), grid, other)
            input = sqrt(input**2 + (other - sums)**2)
            b = self
        end subroutine move
    end subroutine moved_integrals

    subroutine integrate(p, grid, sums)
        !! Volume, energy [J], bremsstrahlung [W], D-T reactions [1/s], electrons
        type(plasma_t), intent(in) :: p
        type(shells_t), intent(in) :: grid
        real(dp), intent(out) :: sums(5)
        real(dp) :: rate, slope, l, dl, electrons, ions
        integer :: k
        sums = 0
        sums(1) = sum(grid%volume)
        if (.not. p%complete) return
        do k = 1, size(grid%x)
            associate (w => grid%volume(k), x => grid%x(k))
                electrons = between(p%x, p%density, x)
                sums(2) = sums(2) + w*1.5_dp*between(p%x, p%pressure, x)
                sums(5) = sums(5) + w*electrons
                call bremsstrahlung(between(p%x, p%temperature, x), between(p%x, p%zeff, x), l, dl)
                sums(3) = sums(3) + w*electrons**2*l
                ions = between(p%x, p%ion_temperature, x)
                ! Below the range of the fit the rate is less than 1e-10 of that at 10 keV
                if (ions < 200) cycle
                call dt_reactivity(ions*1.0e-3_dp, rate, slope)
                sums(4) = sums(4) + w*rate*between(p%x, p%deuterium, x)*between(p%x, p%tritium, x)
            end associate
        end do
    end subroutine integrate

    pure real(dp) function total(rho, y, edge, grid) result(sum_)
        !! Volume integral up to the last surface of the chart, whose label x is rho/edge
        real(dp), intent(in) :: rho(:), y(:), edge
        type(shells_t), intent(in) :: grid
        integer :: k
        sum_ = sum(grid%volume*[(between(rho, y, edge*grid%x(k)), k=1, size(grid%x))])
    end function total

    real(dp) function volume_error(path, volume) result(error)
        !! Relative difference to the volume inside of the traced last surface, by Pappus
        character(*), intent(in) :: path
        real(dp), intent(in) :: volume
        type(psi_grid_t) :: grid
        type(surface_t) :: s
        integer :: status
        error = 0
        call eqdsk_read(path, grid, status)
        if (status == 0) call surface_build(grid, last, 1024, s, status)
        if (status /= 0) return
        error = abs(pi*sum((s%r + cshift(s%r, 1))**2/4*(cshift(s%z, 1) - s%z))/volume - 1)
    end function volume_error

    subroutine nested_input(g, path, wout, message)
        !! Fixed-boundary input of nested_equilibrium: surface at last of the poloidal flux,
        !! toroidal flux from the integral of q, iota and pressure on its surfaces
        type(gfile_t), intent(in) :: g
        character(*), intent(in) :: path, wout
        character(:), allocatable, intent(out) :: message
        integer, parameter :: points = 512, harmonics = 24, surfaces = 33
        type(gfile_t) :: h
        type(psi_grid_t) :: grid
        type(surface_t) :: s
        type(imported_equilibrium_t) :: eq
        real(dp) :: x(surfaces), q(surfaces), flux(surfaces), pressure(surfaces), unused(5), sense
        character(256) :: line
        character(:), allocatable :: text
        integer :: k, status, io
        logical :: ok
        message = ''
        h = g
        call gfile_convert(h, 1)
        call gfile_write(path//'.eqdsk', h, message)
        if (message == '') call eqdsk_read(path//'.eqdsk', grid, status)
        if (message == '' .and. status /= 0) message = 'cannot read '//path//'.eqdsk'
        if (message /= '') return
        ! Closer at the axis, where iota in the toroidal flux has its largest curvature for the
        ! steps of the poloidal flux, and at the boundary, where q rises
        do k = 1, surfaces
            x(k) = last*sin(pi*(k - 1)/(2*(surfaces - 1.0_dp)))**2
        end do
        do k = 2, surfaces
            call surface_build(grid, x(k), points, s, status)
            if (status /= 0) then
                message = 'a surface of the G-EQDSK file is not closed'
                return
            end if
            q(k) = abs(s%q)
        end do
        q(1) = q(2) - x(2)*(q(3) - q(2))/(x(3) - x(2))
        flux = antiderivative(x, q)*2*pi*abs(h%psi_edge - h%psi_axis)
        do k = 1, surfaces
            call profiles_of_psin(grid, x(k), unused(1), unused(2), pressure(k), unused(3), unused(4))
        end do
        eq%format = 'G-EQDSK'; eq%source = path//'.eqdsk'; eq%geometry_tolerance = 1.0e-4_dp
        eq%phiedge = sign(flux(surfaces), h%b_centre)
        call boundary_fit(eq, reshape(s%r, [points, 1]), reshape(s%z, [points, 1]), harmonics, 0)
        ! theta runs counter-clockwise in (R, Z), against the field of a current along phi
        sense = -sign(1.0_dp, h%current*h%b_centre)
        eq%iota = spline_profile(flux/flux(surfaces), sense/q, ok)
        if (ok) eq%pressure = spline_profile(flux/flux(surfaces), pressure, ok)
        if (.not. ok) then
            message = 'no profile of iota'
            return
        end if
        call import_normalize(eq)
        call import_write(eq, path//'.tmp', ok)
        if (eq%status /= IMPORT_OK .or. .not. ok) then
            message = 'no input of nested_equilibrium: '//trim(eq%reason)
            return
        end if
        ! Settings that the import leaves to the user
        text = ''
        open (newunit=io, file=path//'.tmp', status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            if (index(line, 'max_iterations') > 0) line = "  max_iterations = 400, radial_elements = 12,"// &
                " map_mpol = 16, tolerance = 1e-9, wout_file = '"//wout//"',"
            text = text//trim(line)//new_line('a')
        end do
        close (io, status='delete')
        open (newunit=io, file=path, status='replace', action='write')
        write (io, '(a)') text
        close (io)
    end subroutine nested_input

    pure function antiderivative(x, y) result(sums)
        !! Of the parabolas through three nodes, exact for quadratics
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: sums(size(x)), a, b, first, second
        integer :: k, j
        sums(1) = 0
        do k = 2, size(x)
            j = min(k, size(x) - 1)
            first = (y(j) - y(j - 1))/(x(j) - x(j - 1))
            second = ((y(j + 1) - y(j))/(x(j + 1) - x(j)) - first)/(x(j + 1) - x(j - 1))
            a = x(k - 1) - x(j - 1); b = x(k) - x(j - 1)
            ! y = y(j-1) + first t + second t (t - h)
            sums(k) = sums(k - 1) + y(j - 1)*(b - a) + first*(b**2 - a**2)/2 &
                + second*((b**3 - a**3)/3 - (x(j) - x(j - 1))*(b**2 - a**2)/2)
        end do
    end function antiderivative

    subroutine nested(g, shop)
        type(gfile_t), intent(in) :: g
        type(shop_t), intent(inout) :: shop
        character(:), allocatable :: message
        logical :: ok
        call nested_input(g, shop%directory//'/nested.nml', 'wout_nested.nc', message)
        if (message /= '') then
            call state(shop, 'nested_equilibrium', '', 'failed', message, 0.0_dp)
            return
        end if
        call execute(shop, 'nested_equilibrium', '', '--config nested.nml', 'nested', ok)
        if (ok) shop%wout = 'wout_nested.nc'
    end subroutine nested

    subroutine beams(self, p, shop)
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(inout) :: shop
        character(16), parameter :: label(8) = [character(16) :: 'shine-through', 'to electrons', &
            'to ions', 'fast ions', 'their energy', 'unshielded', 'driven current', 'torque']
        character(8), parameter :: unit(8) = [character(8) :: 'of 1', 'MW', 'MW', '1e20', 'MJ', 'kA', &
            'kA', 'N m']
        character(32), parameter :: column(8) = [character(32) :: 'births', 'heat to electrons', &
            'heat to ions', 'parallel pressure of fast ions', 'perpendicular pressure of fast ions', &
            'driven current', 'torque', '']
        character(12), parameter :: column_unit(8) = [character(12) :: 'm^-3 s^-1', 'W/m^3', 'W/m^3', &
            'Pa', 'Pa', 'A/m^2', 'N/m^2', '']
        character(:), allocatable :: file
        ! What the programs state in their own accounts adds up
        integer, parameter :: entry(6) = [P_SHINE, P_MISSED, P_FAST_BORN, P_TO_ELECTRONS, P_TO_IONS, &
            W_FAST]
        type(power_ledger_t) :: own
        character(:), allocatable :: message
        real(dp) :: sums(6)
        integer :: k, io
        logical :: ok, all_done
        sums = 0; all_done = .true.
        do k = 1, size(self%beams)
            associate (b => self%beams(k))
                if (.not. p%complete) then
                    call skip(shop, 'neutral_beam', b%name, 'needs profiles and ions')
                    all_done = .false.
                    cycle
                else if (nint(b%z) /= 1) then
                    call skip(shop, 'neutral_beam', b%name, 'only hydrogen beams')
                    all_done = .false.
                    cycle
                end if
                file = 'beam_'//integer_text(k)
                open (newunit=io, file=shop%directory//'/'//file//'.nml', status='replace')
                write (io, '(a)') '&injection', "  equilibrium = '"//shop%equilibrium//"'"
                call put(io, 'energy', [b%energy*1.0e-3_dp]); call put(io, 'mass', [b%a])
                call put(io, 'power', [b%power*1.0e-6_dp]); call put(io, 'shares', b%shares)
                call put(io, 'launcher', b%position*[1.0_dp, degree, 1.0_dp])
                call put(io, 'toroidal_angle', [b%toroidal_angle*degree])
                call put(io, 'poloidal_angle', [b%poloidal_angle*degree])
                call put(io, 'radius', [b%radius]); call put(io, 'focus', [b%focus])
                call put(io, 'density', p%density); call put(io, 'temperature', p%temperature)
                call put(io, 'zeff', [p%zeff_mean]); call put(io, 'ion_mass', [p%hydrogen_mass])
                write (io, '(a, i0)') '  impurity = ', nearest([2, 4, 5, 6, 7, 8, 26], p%impurity)
                if (p%errors) then
                    call put(io, 'density_error', [mean_error(p, p%density_error)])
                    call put(io, 'temperature_error', [mean_error(p, p%temperature_error)])
                end if
                call put(io, 'energy_error', [b%energy_error])
                write (io, '(a)') '/'
                close (io)
                call execute(shop, 'neutral_beam', b%name, file//'.nml', file, ok)
                if (.not. ok) then
                    all_done = .false.
                    cycle
                end if
                call table(shop, 'neutral_beam', b%name, file, label, unit, label, p%errors, &
                    [0.0_dp, spread(b%power_error, 1, 7)])
                open (newunit=io, file=shop%directory//'/'//file//'.log', status='old', action='read')
                call own%read(io, message)
                close (io)
                all_done = all_done .and. message == ''
                sums = sums + own%value(entry)
                call columns(shop, 'neutral_beam', b%name, file, '#    rho', column(:7), column_unit(:7), &
                    p%edge)
            end associate
        end do
        if (.not. shop%results%has_ledger .or. .not. all_done .or. size(self%beams) == 0) return
        do k = 1, size(entry)
            call shop%results%ledger%set(entry(k), sums(k), merge(ORIGIN_REMAINDER, ORIGIN_CALCULATED, &
                entry(k) == P_FAST_BORN))
        end do
    end subroutine beams

    subroutine launchers(self, p, shop)
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(inout) :: shop
        character(20), parameter :: label(4) = [character(20) :: 'absorbed fraction', 'optical depth', &
            'mean rho', 'width in rho (rms)']
        character(:), allocatable :: file
        real(dp) :: lost
        integer :: k, io, from
        logical :: ok, all_done
        lost = 0; all_done = .true.
        do k = 1, size(self%launchers)
            associate (b => self%launchers(k))
                if (.not. allocated(self%rho)) then
                    call skip(shop, 'ec_heating', b%name, 'needs profiles')
                    all_done = .false.
                    cycle
                end if
                file = 'launcher_'//integer_text(k)
                open (newunit=io, file=shop%directory//'/'//file//'.nml', status='replace')
                write (io, '(a)') '&heating', "  equilibrium = '"//shop%equilibrium//"'", &
                    "  mode = '"//b%mode//"'"
                call put(io, 'frequency', [b%frequency]); call put(io, 'power', [b%power*1.0e-6_dp])
                call put(io, 'launcher', b%position*[1.0_dp, degree, 1.0_dp])
                call put(io, 'toroidal_angle', [b%toroidal_angle*degree])
                call put(io, 'poloidal_angle', [b%poloidal_angle*degree])
                call put(io, 'radius', [b%radius]); call put(io, 'focus', [b%focus])
                call put(io, 'density', p%density); call put(io, 'temperature', p%temperature)
                if (p%errors) then
                    call put(io, 'density_error', [mean_error(p, p%density_error)])
                    call put(io, 'temperature_error', [mean_error(p, p%temperature_error)])
                end if
                call put(io, 'angle_error', [b%angle_error*degree])
                write (io, '(a)') '/'
                close (io)
                call execute(shop, 'ec_heating', b%name, file//'.nml', file, ok)
                if (.not. ok) then
                    all_done = .false.
                    cycle
                end if
                from = size(shop%results%values)
                call table(shop, 'ec_heating', b%name, file, label, [character(8) :: '1', '1', '1', '1'], &
                    label, p%errors, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
                associate (v => shop%results%values(from + 1:))
                    if (size(v) == 4) then
                        lost = lost + (1 - v(1)%value)*b%power*1.0e-6_dp
                        ! From the radius of the chart to that of the bundle
                        v(3:4)%value = p%edge*v(3:4)%value
                        v(3:4)%numerical = p%edge*v(3:4)%numerical
                    end if
                end associate
                call columns(shop, 'ec_heating', b%name, file, '#     rho', [character(32) :: &
                    'power in the shell', 'absorbed power density'], [character(12) :: 'MW', 'MW/m^3'], p%edge)
            end associate
        end do
        if (.not. shop%results%has_ledger .or. .not. all_done) return
        associate (l => shop%results%ledger)
            if (size(self%launchers) > 0) call l%set(P_UNABSORBED, lost)
            ! No model says how much of the ion cyclotron waves is absorbed
            if (size(self%antennas) == 0) call l%set(P_DIRECT, l%value(P_ELECTRON_CYCLOTRON) - lost)
        end associate
    end subroutine launchers

    subroutine neutrons(self, p, shop)
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(inout) :: shop
        character(24), parameter :: label(4) = [character(24) :: 'peak load [MW/m^2]', &
            'mean load [MW/m^2]', 'peaking factor', 'smallest load [MW/m^2]']
        character(24), parameter :: name(4) = [character(24) :: 'peak load', 'mean load', &
            'peaking factor', 'smallest load']
        character(:), allocatable :: file
        integer :: k, io
        logical :: ok
        if (size(self%walls) == 0) call skip(shop, 'neutron_load', '', 'needs a wall')
        do k = 1, size(self%walls)
            associate (w => self%walls(k))
                if (.not. p%complete .or. .not. minval(p%share) > 0) then
                    call skip(shop, 'neutron_load', w%name, 'needs profiles with deuterium and tritium')
                    cycle
                else if (w%format /= 'polygon') then
                    call skip(shop, 'neutron_load', w%name, 'reads meshes in the OBJ format only')
                    cycle
                else if (self%device /= 'tokamak') then
                    call skip(shop, 'neutron_load', w%name, 'a polygon is the wall of a tokamak')
                    cycle
                end if
                file = 'wall_'//integer_text(k)
                open (newunit=io, file=shop%directory//'/'//file//'.nml', status='replace')
                write (io, '(a)') '&neutrons', "  equilibrium = '"//shop%equilibrium//"'"
                call put(io, 'rho', p%x)
                ! Equal densities with the product of the two
                call put(io, 'density', 2*sqrt(p%deuterium*p%tritium))
                call put(io, 'temperature', p%ion_temperature*1.0e-3_dp)
                call put(io, 'wall_r', w%outline(1, :)); call put(io, 'wall_z', w%outline(2, :))
                if (p%errors) call put(io, 'errors', [mean_error(p, p%density_error), &
                    mean_error(p, p%temperature_error), 0.0_dp, 0.0_dp])
                write (io, '(a)') '/'
                close (io)
                call execute(shop, 'neutron_load', w%name, file//'.nml', file, ok)
                if (ok) call table(shop, 'neutron_load', w%name, file, label, [character(8) :: 'MW/m^2', &
                    'MW/m^2', '1', 'MW/m^2'], name, p%errors, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
            end associate
        end do
    end subroutine neutrons

    subroutine ballooning(self, p, shop)
        !! Square of the growth rate over that of Alfven waves along the major radius, negative if
        !! stable
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(inout) :: shop
        character(*), parameter :: mark = 'ballooning: s, gamma^2, balance, error, alpha, zeta0'
        real(dp), parameter :: rho(5) = [0.3_dp, 0.5_dp, 0.7_dp, 0.8_dp, 0.9_dp] !! of the bundle
        character(512) :: line
        character(8) :: place
        real(dp) :: v(6)
        integer :: io, status
        logical :: ok
        if (shop%wout == '') then
            call skip(shop, 'ballooning', '', 'needs an equilibrium of nested_equilibrium')
            return
        end if
        open (newunit=io, file=shop%directory//'/ballooning.nml', status='replace')
        write (io, '(a)') '&stability', "  equilibrium = '"//shop%wout//"'", "  problem = 'ballooning'"
        ! Only the rate in 1/s needs the mass
        write (io, '(a)') '  mass_density = 1e-7'
        call put(io, 'surfaces', (rho/p%edge)**2)
        ! All field lines of a tokamak surface are equal
        if (self%device == 'tokamak') write (io, '(a)') '  nalpha = 1'
        write (io, '(a)') '/'
        close (io)
        call execute(shop, 'mhd_stability', 'ballooning', 'ballooning.nml', 'ballooning', ok)
        if (.not. ok) return
        open (newunit=io, file=shop%directory//'/ballooning.log', status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            if (index(line, mark) /= 1) cycle
            read (line(len(mark) + 1:), *, iostat=status) v
            if (status /= 0) cycle
            write (place, '(f4.2)') p%edge*sqrt(v(1))
            call add(shop, 'mhd_stability', 'ballooning', 'gamma^2 R^2/v_A^2 at rho = '//trim(place), '1', &
                v(2), v(4), -1.0_dp, -1.0_dp)
        end do
        close (io)
    end subroutine ballooning

    subroutine bootstrap(self, p, shop)
        !! One run for each surface, with the straight lines in the toroidal flux that touch the
        !! profiles there. The drift-kinetic equation knows no more of them
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(inout) :: shop
        real(dp), parameter :: rho(3) = [0.3_dp, 0.5_dp, 0.7_dp] !! of the bundle
        integer, parameter :: degrees(4) = [80, 120, 180, 270] !! of the Legendre polynomials
        integer, parameter :: points(4) = [25, 37, 57, 85] !! on the line along the surface
        real(dp) :: radius(3), current(size(degrees))
        character(:), allocatable :: file, item
        character(4) :: place
        integer :: k, j, n
        logical :: ok
        if (.not. p%complete) then
            call skip(shop, 'neoclassical_surfaces', '', 'needs profiles and ions')
            return
        else if (shop%wout == '') then
            call skip(shop, 'neoclassical_surfaces', '', 'needs an equilibrium of nested_equilibrium')
            return
        end if
        radius = rho/p%edge
        do k = 1, size(radius)
            write (place, '(f4.2)') rho(k)
            item = 'rho = '//place
            file = 'neoclassical_'//integer_text(k)
            if (self%device /= 'tokamak') then
                call bootstrap_deck(self, p, shop, file, radius(k), degrees(1), points(1))
                call state(shop, 'neoclassical_surfaces', item, 'prepared', 'several GB of memory in '// &
                    'three dimensions, run: neoclassical_surfaces '//file//'.nml', 0.0_dp)
                cycle
            end if
            n = 0
            do j = 1, size(degrees)
                file = 'neoclassical_'//integer_text(k)//'_'//integer_text(degrees(j))
                call bootstrap_deck(self, p, shop, file, radius(k), degrees(j), points(j))
                call execute(shop, 'neoclassical_surfaces', item//', degree '//integer_text(degrees(j)), &
                    file//'.nml', file, ok)
                if (ok) call parallel_current(shop%directory//'/'//file//'.log', current(j), ok)
                if (.not. ok) exit
                n = j
                if (j > 1) then
                    if (error(j) <= 0.005_dp*abs(current(j))) exit
                end if
            end do
            if (n > 0) call add(shop, 'neoclassical_surfaces', item, 'bootstrap current <j.B>', &
                'T A/m^2', current(n), error(n), -1.0_dp, -1.0_dp)
        end do
    contains
        real(dp) function error(at)
            !! While the layer at the trapped orbits is thinner than the polynomials resolve, the
            !! error falls with the inverse of the degree. That of 1.5 times the degree is then twice
            !! the change. Once resolved, it falls exponentially, down to the seven printed digits
            integer, intent(in) :: at
            error = -1
            if (at > 1) error = 2*abs(current(at) - current(at - 1)) + 1.0e-6_dp*abs(current(at))
        end function error
    end subroutine bootstrap

    subroutine bootstrap_deck(self, p, shop, file, x, degree_, points)
        type(bundle_t), intent(in) :: self
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(in) :: shop
        character(*), intent(in) :: file
        real(dp), intent(in) :: x
        integer, intent(in) :: degree_ !! largest one of the Legendre polynomials
        integer, intent(in) :: points !! in theta for a tokamak
        real(dp), parameter :: trace = 1.0e-9_dp !! of the electrons, left out
        real(dp), allocatable :: density(:), z(:)
        real(dp) :: scale
        integer, allocatable :: kinds(:)
        integer :: io, k, j
        open (newunit=io, file=shop%directory//'/'//file//'.nml', status='replace')
        write (io, '(a)') '&neoclassical', "  equilibrium = '"//shop%wout//"'"
        call put(io, 's', [x**2])
        call put(io, 'density', tangent(p, p%density, x))
        call put(io, 'electron_temperature', tangent(p, p%temperature, x))
        ! Each charge is that of this surface at all radii, as in the equation: its slope is no gradient
        ! of pressure. The equation needs a neutral plasma, so that all thermal ions are scaled by one
        ! number close to 1, which also makes up for fast ions.
        density = [(between(p%x, p%each_density(:, k), x), k=1, size(p%mass))]
        z = [(between(p%x, p%each_charge(:, k), x), k=1, size(p%mass))]
        kinds = pack([(k, k=1, size(p%mass))], density > trace*between(p%x, p%density, x) .and. z > 0)
        scale = between(p%x, p%density, x)/sum(density(kinds)*z(kinds))
        call put(io, 'options%ion_charge', z(kinds)); call put(io, 'options%ion_mass', p%mass(kinds))
        do j = 1, size(kinds)
            k = kinds(j)
            call put(io, 'options%ion_density(:2, '//integer_text(j)//')', &
                scale*tangent(p, p%each_density(:, k), x))
            call put(io, 'options%ion_temperature(:2, '//integer_text(j)//')', &
                tangent(p, p%each_temperature(:, k), x))
        end do
        write (io, '(a, i0)') '  options%legendre = ', degree_
        if (self%device == 'tokamak') then
            ! The ladder of degrees gives the error
            write (io, '(a)') '  helicity = 0', '  boozer = 16, 0', '  options%nzeta = 1', '  errors = F'
            write (io, '(a, i0)') '  options%ntheta = ', points
        else
            write (io, '(a)') '  options%ambipolar = .true.'
        end if
        write (io, '(a)') '/'
        close (io)
    end subroutine bootstrap_deck

    subroutine parallel_current(path, current, ok)
        !! Second number of the first line that is no comment
        character(*), intent(in) :: path
        real(dp), intent(out) :: current
        logical, intent(out) :: ok
        character(512) :: line
        real(dp) :: v(9)
        integer :: io, status
        ok = .false.; current = 0
        open (newunit=io, file=path, status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            if (line(1:1) == '#' .or. line == '') cycle
            read (line, *, iostat=status) v
            ok = status == 0
            if (ok) exit
        end do
        close (io)
        if (ok) current = v(2)
    end subroutine parallel_current

    pure function tangent(p, y, x) result(line)
        !! Value at s = 0 and slope in s = x^2, by central differences over one step of the nodes
        type(plasma_t), intent(in) :: p
        real(dp), intent(in) :: y(nodes), x
        real(dp) :: line(2)
        real(dp), parameter :: h = 2.0_dp/(nodes - 1)
        line(2) = (between(p%x, y, x + h) - between(p%x, y, x - h))/(4*h*x)
        line(1) = between(p%x, y, x) - line(2)*x**2
    end function tangent

    subroutine alphas(p, shop)
        !! Input for the loss of alpha particles before they have slowed down. The orbits take hours of
        !! processor time
        type(plasma_t), intent(in) :: p
        type(shop_t), intent(inout) :: shop
        real(dp) :: births(nodes), slope
        integer :: io, k
        if (.not. p%complete .or. .not. minval(p%share) > 0) then
            call skip(shop, 'alpha_orbits', '', 'needs profiles with deuterium and tritium')
            return
        else if (shop%wout == '') then
            call skip(shop, 'alpha_orbits', '', 'needs an equilibrium of nested_equilibrium')
            return
        end if
        births = 0
        do k = 1, nodes
            if (p%ion_temperature(k) > 200) then
                call dt_reactivity(p%ion_temperature(k)*1.0e-3_dp, births(k), slope)
                births(k) = births(k)*p%deuterium(k)*p%tritium(k)
            end if
        end do
        open (newunit=io, file=shop%directory//'/alpha.nml', status='replace')
        write (io, '(a)') '&alpha', "  equilibrium = '"//shop%wout//"'"
        call put(io, 'density', p%density); call put(io, 'temperature', p%temperature)
        call put(io, 'births', births/maxval(births)); call put(io, 'times', [10.0_dp])
        call put(io, 'ion_share', p%share)
        write (io, '(a)') '/'
        close (io)
        call state(shop, 'alpha_orbits', '', 'prepared', 'hours of processor time, run: alpha_orbits '// &
            'alpha.nml', 0.0_dp)
    end subroutine alphas

    ! ------------------------------------------------------------------ programs

    subroutine execute(shop, program, item, arguments, log, ok)
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: program, item, arguments, log
        logical, intent(out) :: ok
        character(256) :: line, reason
        integer :: status, io, read_status
        real(dp) :: start
        logical :: found
        inquire (file=shop%programs//'/'//program, exist=found)
        ok = .false.
        if (.not. found) then
            call state(shop, program, item, 'failed', 'not built: '//shop%programs//'/'//program, 0.0_dp)
            return
        end if
        start = seconds()
        call execute_command_line("cd '"//shop%directory//"' && '"//shop%programs//'/'//program//"' "// &
            arguments//' > '//log//'.log 2> '//log//'.err', exitstat=status)
        ok = status == 0
        reason = ''
        if (.not. ok) then
            reason = 'exit '//integer_text(status)
            open (newunit=io, file=shop%directory//'/'//log//'.err', status='old', action='read', &
                iostat=read_status)
            if (read_status == 0) then
                do
                    read (io, '(a)', iostat=read_status) line
                    if (read_status /= 0) exit
                    if (index(line, program//':') > 0) reason = adjustl(line)
                end do
                close (io)
            end if
            reason = trim(reason)//', see '//log//'.err'
        end if
        call state(shop, program, item, trim(merge('done  ', 'failed', ok)), trim(reason), seconds() - start)
    end subroutine execute

    subroutine table(shop, model, item, log, label, unit, name, errors, power_error)
        !! Lines with a name, its unit, the value and its errors from grids, input and model
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item, log, label(:), unit(:), name(:)
        logical, intent(in) :: errors !! the bundle states errors of its profiles
        real(dp), intent(in) :: power_error(:) !! relative, of quantities proportional to the power
        character(256) :: line
        real(dp) :: v(4)
        integer :: io, status, k, at
        logical :: found(size(label))
        found = .false.
        open (newunit=io, file=shop%directory//'/'//log//'.log', status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            do k = 1, size(label)
                ! Derivatives may follow under the same names
                if (found(k) .or. index(line, trim(label(k))) /= 1) cycle
                at = len_trim(label(k)) + 1
                ! The unit may stand between name and value
                if (index(adjustl(line(at:)), trim(unit(k))//' ') == 1 .and. unit(k) /= '1') &
                    at = at + index(line(at:), trim(unit(k))) + len_trim(unit(k))
                v = -1
                read (line(at:), *, iostat=status) v
                if (status /= 0) then
                    v = -1
                    read (line(at:), *, iostat=status) v(:3)
                end if
                if (status /= 0) cycle
                found(k) = .true.
                if (errors) then
                    v(3) = sqrt(v(3)**2 + (power_error(k)*v(1))**2)
                else
                    v(3) = -1
                end if
                call add(shop, model, item, trim(name(k)), trim(unit(k)), v(1), v(2), v(3), v(4))
                exit
            end do
        end do
        close (io)
    end subroutine table

    subroutine columns(shop, model, item, log, mark, name, unit, edge)
        !! The profile below the line that begins with mark, over the radius of the bundle
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item, log, mark, name(:), unit(:)
        real(dp), intent(in) :: edge
        character(512) :: line
        real(dp) :: row(size(name) + 1)
        real(dp), allocatable :: rows(:, :)
        integer :: io, status, k
        logical :: inside
        allocate (rows(size(row), 0)); inside = .false.
        open (newunit=io, file=shop%directory//'/'//log//'.log', status='old', action='read')
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            if (index(line, mark) == 1) then
                inside = .true.
                cycle
            end if
            if (.not. inside) cycle
            read (line, *, iostat=status) row
            if (status /= 0) exit
            rows = reshape([rows, row], [size(row), size(rows, 2) + 1])
        end do
        close (io)
        if (size(rows, 2) < 2) return
        do k = 1, size(name)
            call curve(shop, model, item, trim(name(k)), trim(unit(k)), edge*rows(1, :), rows(k + 1, :))
        end do
    end subroutine columns

    subroutine put(io, name, values)
        integer, intent(in) :: io
        character(*), intent(in) :: name
        real(dp), intent(in) :: values(:)
        write (io, '(a)') '  '//name//' ='
        write (io, '(4x, 4es24.15e3)') values
    end subroutine put

    subroutine add(shop, model, item, name, unit, value, numerical, input, model_error)
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item, name, unit
        real(dp), intent(in) :: value, numerical, input, model_error
        shop%results%values = [shop%results%values, value_t(model, item, name, unit, value, numerical, &
            input, model_error)]
    end subroutine add

    subroutine curve(shop, model, item, name, unit, rho, y)
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item, name, unit
        real(dp), intent(in) :: rho(:), y(:)
        type(curve_t) :: new
        ! gfortran 12 to 16 copy a section with a stride as if it had none when it stands in a
        ! structure constructor, hence the assignments
        new%model = model; new%item = item; new%name = name; new%unit = unit
        new%rho = rho; new%y = y
        shop%results%curves = [shop%results%curves, new]
    end subroutine curve

    subroutine state(shop, model, item, what, reason, time)
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item, what, reason
        real(dp), intent(in) :: time
        shop%results%models = [shop%results%models, model_t(model, item, what, reason, time)]
    end subroutine state

    subroutine done(shop, model, item, time)
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item
        real(dp), intent(in) :: time
        call state(shop, model, item, 'done', '', time)
    end subroutine done

    subroutine skip(shop, model, item, reason)
        type(shop_t), intent(inout) :: shop
        character(*), intent(in) :: model, item, reason
        call state(shop, model, item, 'not applicable', reason, 0.0_dp)
    end subroutine skip

    real(dp) function seconds()
        integer(8) :: count, rate
        call system_clock(count, rate)
        seconds = real(count, dp)/real(rate, dp)
    end function seconds

    pure real(dp) function mean_error(p, error) result(mean)
        !! The programs take one relative error for the whole profile: that of the contents
        type(plasma_t), intent(in) :: p
        real(dp), intent(in) :: error(nodes)
        mean = sum(p%x*p%pressure*error)/sum(p%x*p%pressure)
    end function mean_error

    pure integer function nearest(list, k) result(found)
        integer, intent(in) :: list(:), k
        found = list(minloc(abs(list - k), 1))
    end function nearest
end module milca_bundle_run
