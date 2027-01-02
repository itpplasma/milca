module milca_fast_ions
    ! What fast ions give to the transport, on shells of rho, and where their power goes
    ! (docs/fast-ions.md). SI units, per volume of a shell.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: fast_ion_profiles_t, fast_ion_profiles, fast_ion_add, fast_ion_write, fast_ion_read

    !> Causes of a loss: atoms that cross the plasma, atoms that pass beside it, ions that leave
    !> on their first orbit, later on collisional or stochastic orbits, and as atoms after charge
    !> exchange
    integer, parameter, public :: LOSS_SHINE = 1, LOSS_BESIDE = 2, LOSS_PROMPT = 3, &
        LOSS_ORBIT = 4, LOSS_EXCHANGE = 5, LOSS_CAUSES = 5
    !> Reactions of a fast ion with a thermal one: D(t,n)He4, D(d,n)He3, D(d,p)T, He3(d,p)He4
    integer, parameter, public :: REACTION_DT = 1, REACTION_DDN = 2, REACTION_DDP = 3, &
        REACTION_DHE3 = 4, REACTION_CHANNELS = 4
    character(8), parameter :: cause_name(LOSS_CAUSES) = [character(8) :: 'shine', 'beside', &
        'prompt', 'orbit', 'exchange']
    character(8), parameter :: channel_name(REACTION_CHANNELS) = [character(8) :: 'D_T_n', &
        'D_D_n', 'D_D_p', 'He3_D_p']

    type :: fast_ion_profiles_t
        !> Edges 0:n of the shells in rho, the root of the normalised toroidal flux, and their
        !> volumes [m^3], so that dV/drho = volume/(rho(k) - rho(k-1))
        real(dp), allocatable :: rho(:), volume(:)
        !> Collisional power to electrons and ions [W/m^3], and the energy that the ions bring
        !> with them when they join the thermal plasma [W/m^3]
        real(dp), allocatable :: electrons(:), ions(:), thermal(:)
        !> Ions that join the thermal plasma [1/(m^3 s)] and density of the fast ones [1/m^3]
        real(dp), allocatable :: particles(:), density(:)
        !> Pressure <m v_par^2 f>, <m v_perp^2/2 f> [Pa]
        real(dp), allocatable :: parallel(:), perpendicular(:)
        !> <j.B>/<B^2>^(1/2) [A/m^2], positive along B: of the fast ions, and with the electrons
        !> that they drag
        real(dp), allocatable :: unshielded(:), current(:)
        !> Charge of the fast ions [e/m^3], which as many thermal ions leave room for
        real(dp), allocatable :: charges(:)
        !> Reactions with the thermal ions [1/(m^3 s)], (channel, shell)
        real(dp), allocatable :: reactions(:, :)
        !> Power [W] and particles [1/s] of the source and of every loss. The energies of reacting
        !> ions stay in the plasma.
        real(dp) :: power = 0, source = 0, lost(LOSS_CAUSES) = 0, escaped(LOSS_CAUSES) = 0
        !> Growth of the energy [W] and of the number [1/s] of the fast ions, 0 in a steady state
        real(dp) :: stored = 0, growth = 0
        !> Mass [u] and charge [e] of the ions, of several kinds the means over all of them
        real(dp) :: mass = 0, charge = 0
    contains
        procedure :: energy_defect, particle_defect, slope, inside
    end type fast_ion_profiles_t
contains
    pure type(fast_ion_profiles_t) function fast_ion_profiles(rho, volume) result(o)
        !! Zero profiles on the shells between the edges rho(0:n)
        real(dp), intent(in) :: rho(0:), volume(:)
        integer :: n
        n = size(volume)
        allocate (o%rho(0:n), source=rho)
        o%volume = volume
        allocate (o%electrons(n), o%ions(n), o%thermal(n), o%particles(n), o%density(n), &
            o%parallel(n), o%perpendicular(n), o%unshielded(n), o%current(n), o%charges(n), source=0.0_dp)
        allocate (o%reactions(REACTION_CHANNELS, n), source=0.0_dp)
    end function fast_ion_profiles

    pure real(dp) function energy_defect(self) result(d)
        !! Source less deposition, losses and growth [W], 0 for a closed balance
        class(fast_ion_profiles_t), intent(in) :: self
        d = self%power - sum((self%electrons + self%ions + self%thermal)*self%volume) &
            - sum(self%lost) - self%stored
    end function energy_defect

    pure real(dp) function particle_defect(self) result(d)
        !! The same for the particles [1/s]
        class(fast_ion_profiles_t), intent(in) :: self
        d = self%source - sum(self%particles*self%volume) - sum(self%escaped) - self%growth
    end function particle_defect

    pure function slope(self) result(d)
        !! dV/drho [m^3] in the shells
        class(fast_ion_profiles_t), intent(in) :: self
        real(dp) :: d(size(self%volume))
        integer :: n
        n = size(self%volume)
        d = self%volume/(self%rho(1:n) - self%rho(0:n - 1))
    end function slope

    pure real(dp) function inside(self, density, rho) result(total)
        !! Integral over the volume inside rho of one of the profiles, uniform in rho^2 in a shell
        class(fast_ion_profiles_t), intent(in) :: self
        real(dp), intent(in) :: density(:), rho
        integer :: n
        n = size(self%volume)
        associate (low => self%rho(0:n - 1), high => self%rho(1:n))
            total = sum(density*self%volume*max(0.0_dp, min(1.0_dp, &
                (rho**2 - low**2)/(high**2 - low**2))))
        end associate
    end function inside

    pure subroutine fast_ion_add(a, b, status)
        !! Adds b, for instance another beam, to a. status /= 0: other shells
        type(fast_ion_profiles_t), intent(inout) :: a
        type(fast_ion_profiles_t), intent(in) :: b
        integer, intent(out) :: status
        real(dp) :: number(2)
        status = 1
        if (size(a%volume) /= size(b%volume)) return
        if (any(abs(a%rho - b%rho) > 1.0e-12_dp) .or. &
            any(abs(a%volume - b%volume) > 1.0e-9_dp*a%volume)) return
        number = [sum(a%density*a%volume), sum(b%density*b%volume)]
        if (sum(number) > 0) then
            a%mass = dot_product(number, [a%mass, b%mass])/sum(number)
            a%charge = dot_product(number, [a%charge, b%charge])/sum(number)
        end if
        a%charges = a%charges + b%charges
        a%electrons = a%electrons + b%electrons; a%ions = a%ions + b%ions
        a%thermal = a%thermal + b%thermal; a%particles = a%particles + b%particles
        a%density = a%density + b%density; a%parallel = a%parallel + b%parallel
        a%perpendicular = a%perpendicular + b%perpendicular
        a%unshielded = a%unshielded + b%unshielded; a%current = a%current + b%current
        a%reactions = a%reactions + b%reactions
        a%power = a%power + b%power; a%source = a%source + b%source
        a%lost = a%lost + b%lost; a%escaped = a%escaped + b%escaped
        a%stored = a%stored + b%stored; a%growth = a%growth + b%growth
        status = 0
    end subroutine fast_ion_add

    subroutine fast_ion_write(o, path, status)
        !! Table with the totals as comments, one line per shell
        type(fast_ion_profiles_t), intent(in) :: o
        character(*), intent(in) :: path
        integer, intent(out) :: status
        integer :: io, k
        open (newunit=io, file=path, status='replace', action='write', iostat=status)
        if (status /= 0) return
        write (io, '(a, es23.15, a, es23.15)') '# source_W,', o%power, ',source_per_s,', o%source
        do k = 1, LOSS_CAUSES
            write (io, '(3a, es23.15, a, es23.15)') '# lost_', trim(cause_name(k)), '_W,', &
                o%lost(k), ',per_s,', o%escaped(k)
        end do
        write (io, '(a, es23.15, a, es23.15)') '# stored_W,', o%stored, ',per_s,', o%growth
        write (io, '(a, es23.15, a, es23.15)') '# mass_u,', o%mass, ',charge,', o%charge
        write (io, '(a, *(a, :, ","))') 'rho_in,rho_out,volume_m3,electrons_W_m3,ions_W_m3,'// &
            'thermal_W_m3,particles_m3_s,density_m3,p_par_Pa,p_perp_Pa,j_fast_A_m2,j_A_m2,', &
            (trim(channel_name(k))//'_m3_s', k=1, REACTION_CHANNELS)
        do k = 1, size(o%volume)
            write (io, '(*(es23.15, :, ","))') o%rho(k - 1:k), o%volume(k), o%electrons(k), &
                o%ions(k), o%thermal(k), o%particles(k), o%density(k), o%parallel(k), &
                o%perpendicular(k), o%unshielded(k), o%current(k), o%reactions(:, k)
        end do
        close (io, iostat=status)
    end subroutine fast_ion_write

    subroutine fast_ion_read(path, o, status)
        !! Reads a table of fast_ion_write. status /= 0: no such file or another form
        character(*), intent(in) :: path
        type(fast_ion_profiles_t), intent(out) :: o
        integer, intent(out) :: status
        integer, parameter :: columns = 12 + REACTION_CHANNELS, most = 10000
        character(1024) :: line
        character(32) :: name, unit
        real(dp) :: head(2, LOSS_CAUSES + 3), row(columns)
        real(dp), allocatable :: table(:, :)
        integer :: io, k, n, comma
        open (newunit=io, file=path, status='old', action='read', iostat=status)
        if (status /= 0) return
        do k = 1, LOSS_CAUSES + 3
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            name = 'source'
            if (k > 1 .and. k < LOSS_CAUSES + 2) name = 'lost_'//cause_name(k - 1)
            if (k == LOSS_CAUSES + 2) name = 'stored'
            name = trim(name)//'_W'
            if (k == LOSS_CAUSES + 3) name = 'mass_u'
            comma = index(line, ',')
            if (line(:max(comma, 1)) /= '# '//trim(name)//',') status = 1
            if (status == 0) read (line(comma + 1:), *, iostat=status) head(1, k), unit, head(2, k)
            if (status /= 0) exit
        end do
        if (status == 0) read (io, '(a)', iostat=status) line
        if (status == 0 .and. index(line, 'rho_in,rho_out,volume_m3,') /= 1) status = 1
        allocate (table(columns, 0))
        do while (status == 0 .and. size(table, 2) < most)
            read (io, *, iostat=k) row
            if (k > 0) status = k
            if (k /= 0) exit
            table = reshape([table, row], [columns, size(table, 2) + 1])
        end do
        close (io)
        n = size(table, 2)
        if (status == 0 .and. n == 0) status = 1
        if (status /= 0) return
        if (.not. (all(table(2, :) > table(1, :)) .and. all(table(3, :) > 0))) status = 1
        if (any(abs(table(1, 2:) - table(2, :n - 1)) > 1.0e-12_dp)) status = 1
        if (status /= 0) return
        o = fast_ion_profiles([table(1, 1), table(2, :)], table(3, :))
        o%electrons = table(4, :); o%ions = table(5, :); o%thermal = table(6, :)
        o%particles = table(7, :); o%density = table(8, :)
        o%parallel = table(9, :); o%perpendicular = table(10, :)
        o%unshielded = table(11, :); o%current = table(12, :); o%reactions = table(13:, :)
        o%power = head(1, 1); o%source = head(2, 1)
        o%lost = head(1, 2:LOSS_CAUSES + 1); o%escaped = head(2, 2:LOSS_CAUSES + 1)
        o%stored = head(1, LOSS_CAUSES + 2); o%growth = head(2, LOSS_CAUSES + 2)
        o%mass = head(1, LOSS_CAUSES + 3); o%charge = head(2, LOSS_CAUSES + 3)
        o%charges = o%charge*o%density
    end subroutine fast_ion_read
end module milca_fast_ions
