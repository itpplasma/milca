!> Impurity concentration at which a divertor detaches, or the target temperature at a given
!! concentration, from the heat balance along one field line (docs/divertor-detachment.md).
!! Usage: divertor_detachment INPUT, with INPUT a namelist &line and an optional &tokamak that
!! gives the heat flux and the expansion (doc/user/divertor-detachment.md). Any number of pairs.
program divertor_detachment
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, iostat_end
    use milca_edge_cooling_rate, only: cooling_t, cooling_species
    use milca_edge_background, only: spitzer_conductivity
    use milca_divertor_detachment
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), atomic_mass = 1.66053907e-27_dp
    !> Calculated over measured nitrogen concentration, extremes of 13 cases in ASDEX Upgrade and
    !> 10 in JET (docs/divertor-detachment.md#measurements).
    real(dp), parameter :: ratio_low = 1.1_dp, ratio_high = 5.3_dp
    integer, parameter :: most = 5, npoint = 60
    ! Upstream parallel heat flux [W/m^2], density [1/m^3], lengths [m], area ratio
    real(dp) :: flux, density, length, length_divertor, expansion
    ! Cross-field heat diffusivity of electrons plus ions [m^2/s], width [m] of the loss to
    ! neighbouring lines, pitch of the line in an island: heat conducted down the island
    real(dp) :: diffusivity, width, pitch
    real(dp) :: ion_mass, sheath, coulomb_log, ne_tau, target_temperature, concentration
    character(4) :: species(most)
    real(dp) :: share(most), fixed(most)
    ! Relative errors: heat flux, density, both lengths, expansion, loss, cooling, residence
    real(dp) :: flux_error, density_error, length_error, expansion_error, loss_error, &
        cooling_error, ne_tau_error
    namelist /line/ flux, density, length, length_divertor, expansion, diffusivity, width, &
        pitch, ion_mass, sheath, coulomb_log, ne_tau, target_temperature, concentration, &
        species, share, fixed, &
        flux_error, density_error, length_error, expansion_error, loss_error, cooling_error, &
        ne_tau_error
    ! Power over the separatrix [W], share of the outer divertor, radii [m], elongation,
    ! current [A], field [T], width of the heat flux and its spreading in the divertor [m]
    real(dp) :: power, outer_share, major_radius, minor_radius, elongation, current, field, &
        flux_width, spreading
    namelist /tokamak/ power, outer_share, major_radius, minor_radius, elongation, current, &
        field, flux_width, spreading
    type(detachment_t) :: d
    character(1024) :: path, reason
    integer :: io, status, count
    if (command_argument_count() /= 1) call fail('usage: divertor_detachment INPUT')
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(path))
    count = 0
    do
        call defaults()
        read (io, nml=line, iostat=status, iomsg=reason)
        if (status == iostat_end) exit
        if (status /= 0) call fail('namelist line: '//trim(reason))
        count = count + 1
        if (flux <= 0) then
            read (io, nml=tokamak, iostat=status, iomsg=reason)
            if (status /= 0) call fail('no flux and no namelist tokamak: '//trim(reason))
            call tokamak_flux()
        end if
        call set_line()
        if (concentration >= 0) then
            call state_of_concentration()
        else
            call threshold()
        end if
    end do
    if (count == 0) call fail('no namelist line')
contains
    subroutine defaults()
        flux = 0; density = 0; length = 0; length_divertor = 0; expansion = 1
        diffusivity = 0; width = 0; pitch = 0; ion_mass = 2.0141_dp; sheath = 8
        coulomb_log = 13; ne_tau = 0.5e17_dp
        target_temperature = 4; concentration = -1
        species = ''; share = 0; fixed = 0
        species(1) = 'N'; share(1) = 1
        flux_error = 0; density_error = 0; length_error = 0; expansion_error = 0
        loss_error = 0; cooling_error = 0.15_dp; ne_tau_error = 0.5_dp
        power = 0; outer_share = 2.0_dp/3; major_radius = 0; minor_radius = 0
        elongation = 1; current = 0; field = 0; flux_width = 0; spreading = 0
    end subroutine defaults

    !> Heat flux at the outer midplane along the field, averaged over one decay width, and the
    !> widening of the flux tube by the spreading in the divertor.
    subroutine tokamak_flux()
        real(dp) :: poloidal, toroidal
        if (min(power, outer_share, major_radius, minor_radius, elongation, abs(current), &
            abs(field)) <= 0) call fail('incomplete namelist tokamak')
        ! Ampere's law on an ellipse, times the outer midplane over the mean, 4/3.
        poloidal = 4*pi*1e-7_dp*abs(current)/(2*pi*minor_radius &
            *sqrt((1 + elongation**2)/2))*4/3
        toroidal = abs(field)*major_radius/(major_radius + minor_radius)
        ! Eich et al. (2013), regression 14, attached H-mode, for the width not given
        if (flux_width <= 0) flux_width = 0.63e-3_dp*poloidal**(-1.19_dp)
        flux = power*outer_share*(1 - exp(-1.0_dp))/(2*pi*(major_radius + minor_radius) &
            *flux_width)*sqrt(poloidal**2 + toroidal**2)/poloidal
        expansion = 1 + 1.64_dp*spreading/flux_width
    end subroutine tokamak_flux

    subroutine set_line()
        integer :: i, n
        n = max(1, findloc(species /= '', .true., 1, back=.true.))
        if (allocated(d%species)) deallocate (d%species, d%share, d%fixed)
        allocate (d%species(n))
        do i = 1, n
            call cooling_species(species(i), d%species(i), status)
            if (status /= 0) call fail('species is C, N, O, Ne or Ar: '//species(i))
        end do
        d%share = share(:n); d%fixed = fixed(:n)
        d%flux = flux; d%density = density
        d%length = length; d%length_divertor = length_divertor
        d%expansion = expansion; d%sheath = sheath; d%mass = ion_mass*atomic_mass
        d%ne_tau = ne_tau; d%loss = 0; d%cross = 0
        d%conductivity = 0
        if (coulomb_log > 0) d%conductivity = spitzer_conductivity(coulomb_log)
        if (width > 0) d%loss = diffusivity/width**2
        if (pitch > 0) d%cross = diffusivity/pitch**2
        print '(a, es10.3, a, es10.3, a, f7.2, a, f7.2, a, f6.3)', '# flux', flux, &
            ' W/m2  density', density, ' 1/m3  length', length, ' m  divertor', &
            length_divertor, ' m  expansion', expansion
        if (.not. detachment_tested(d)) print '(a)', 'OUTSIDE VALIDITY: island or line '// &
            'above 60 m, no momentum loss. In W7-X the target is 2 to 7 times too cold.'
    end subroutine set_line

    subroutine threshold()
        type(detachment_result_t) :: r, fine
        real(dp) :: t(npoint), c(npoint), sigma(DETACHMENT_NOUT)
        integer :: code(npoint), i, at
        call detachment_threshold(d, target_temperature, r, status)
        if (status /= DETACHMENT_OK) then
            print '(a)', '# always colder: the heat flux cannot sustain this target temperature'
            return
        end if
        if (r%concentration <= 0) then
            print '(a)', '# colder than this target temperature without the impurity'
            return
        end if
        call halved(target_temperature, .true., fine)
        sigma = detachment_error(d, r, target_temperature, relative(0.0_dp))
        call show(r, fine, sigma)
        if (detachment_tested(d)) print '(a, 2f9.5)', &
            'model range of concentration ', r%concentration/ratio_high, &
            r%concentration/ratio_low
        ! A maximum at a hotter target: the plasma jumps from there to the cold state.
        t = target_temperature*(100/target_temperature)**([(i, i=0, npoint - 1)]/(npoint - 1.0_dp))
        call detachment_curve(d, t, c, code)
        at = maxloc(c, 1, code == DETACHMENT_OK)
        if (at > 1) print '(a, f9.5, a, f7.2, a)', 'largest concentration ', c(at), &
            ' at the target temperature', t(at), ' eV: jump to the cold state above it'
    end subroutine threshold

    subroutine state_of_concentration()
        real(dp), parameter :: factor(2) = [ratio_low, ratio_high]
        type(detachment_result_t) :: r, fine
        real(dp) :: temperature(2)
        integer :: i
        call detachment_target(d, concentration, r, status)
        if (status == DETACHMENT_COLDER) then
            print '(a)', 'target below 1 eV: detached beyond the validity of the model'
            return
        end if
        if (status /= DETACHMENT_OK) call fail('no solution')
        call halved(concentration, .false., fine)
        call show(r, fine, detachment_error(d, r, concentration, relative(0.0_dp)))
        if (r%roots > 1) print '(i0, a)', r%roots, ' states, this is the hottest'
        if (.not. detachment_tested(d)) return
        do i = 1, 2
            call detachment_target(d, concentration*factor(i), r, status)
            if (status == DETACHMENT_OK) then
                temperature(i) = r%target_temperature
            else if (status == DETACHMENT_COLDER) then
                temperature(i) = 0
            else
                call fail('no solution')
            end if
        end do
        print '(a, 2f8.2, a)', 'model range of the target temperature', temperature(2:1:-1), &
            ' eV (0: below 1)'
    end subroutine state_of_concentration

    !> The same state with panels of half the length: error of the quadrature.
    subroutine halved(given, temperature, fine)
        real(dp), intent(in) :: given
        logical, intent(in) :: temperature
        type(detachment_result_t), intent(out) :: fine
        d%panel = d%panel/2
        if (temperature) then
            call detachment_threshold(d, given, fine, status)
        else
            call detachment_target(d, given, fine, status)
        end if
        d%panel = 2*d%panel
        if (status /= DETACHMENT_OK) call fail('no solution with the finer quadrature')
    end subroutine halved

    pure function relative(given) result(e)
        real(dp), intent(in) :: given
        real(dp) :: e(DETACHMENT_NIN)
        e = 0
        e(IN_FLUX) = flux_error; e(IN_DENSITY) = density_error
        e(IN_LENGTH) = length_error; e(IN_LENGTH_DIVERTOR) = length_error
        e(IN_EXPANSION) = expansion_error; e(IN_LOSS) = loss_error
        e(IN_COOLING) = cooling_error; e(IN_NE_TAU) = ne_tau_error; e(IN_GIVEN) = given
    end function relative

    subroutine show(r, fine, sigma)
        type(detachment_result_t), intent(in) :: r, fine
        real(dp), intent(in) :: sigma(:)
        integer :: at
        print '(a)', '#                                value  numerical      input'
        call row('target temperature eV', r%target_temperature, fine%target_temperature, &
            sigma(OUT_TARGET_T))
        call row('upstream temperature eV', r%upstream_temperature, fine%upstream_temperature, &
            sigma(OUT_UPSTREAM_T))
        call row('divertor temperature eV', r%divertor_temperature, fine%divertor_temperature, &
            sigma(OUT_DIVERTOR_T))
        call row('concentration', r%concentration, fine%concentration, &
            sigma(OUT_CONCENTRATION))
        call row('target heat flux W/m2', r%target_flux, fine%target_flux, &
            sigma(OUT_TARGET_FLUX))
        call row('target density 1/m3', r%target_density, fine%target_density, &
            sigma(OUT_TARGET_DENSITY))
        call row('radiated share', r%radiated, fine%radiated, sigma(OUT_RADIATED))
        call row('cross-field share', r%lost, fine%lost, sigma(OUT_LOST))
        ! Slope of the unknown: concentration, or target temperature at a given concentration
        at = merge(OUT_CONCENTRATION, OUT_TARGET_T, concentration < 0)
        print '(3a, 4f8.3)', 'd ln ', merge('c  ', 'T_t', concentration < 0), &
            ' / d ln (flux, density, length, divertor length)', &
            r%derivative(at, [IN_FLUX, IN_DENSITY, IN_LENGTH, IN_LENGTH_DIVERTOR]) &
            *[flux, density, length, length_divertor] &
            /merge(r%concentration, r%target_temperature, concentration < 0)
    end subroutine show

    subroutine row(name, value, other, sigma)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, other, sigma
        print '(a24, es14.6, 2es11.2)', adjustl(name//repeat(' ', 24)), value, &
            abs(value - other), abs(sigma)
    end subroutine row

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'divertor_detachment: '//message
        error stop 1
    end subroutine fail
end program divertor_detachment
