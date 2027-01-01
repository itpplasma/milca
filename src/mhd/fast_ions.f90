module milca_fast_ions
    ! What fast ions give to the transport, on shells of rho, and where their power goes
    ! (docs/fast-ions.md). SI units, per volume of a shell.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: fast_ion_profiles_t, fast_ion_profiles, fast_ion_add, fast_ion_write

    !> Causes of a loss: atoms that cross the plasma, atoms that pass beside it, ions that leave
    !> before their first collision matters (within the first orbit), later on collisional or
    !> stochastic orbits, and as atoms after charge exchange
    integer, parameter, public :: LOSS_SHINE = 1, LOSS_BESIDE = 2, LOSS_PROMPT = 3, &
        LOSS_ORBIT = 4, LOSS_EXCHANGE = 5, LOSS_CAUSES = 5
    !> Reactions of a fast ion with a thermal one: D(t,n)He4, D(d,n)He3, D(d,p)T, He3(d,p)He4
    integer, parameter, public :: REACTION_DT = 1, REACTION_DDN = 2, REACTION_DDP = 3, &
        REACTION_DHE3 = 4, REACTION_CHANNELS = 4
    character(8), parameter :: cause_name(LOSS_CAUSES) = [character(8) :: 'shine', 'beside', &
        'prompt', 'orbit', 'exchange']
    character(8), parameter :: channel_name(REACTION_CHANNELS) = [character(8) :: 'D(t,n)', &
        'D(d,n)', 'D(d,p)', 'He3(d,p)']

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
        !> Reactions with the thermal ions [1/(m^3 s)], (channel, shell)
        real(dp), allocatable :: reactions(:, :)
        !> Power [W] and particles [1/s] of the source and of every loss. The energies of reacting
        !> ions stay in the plasma.
        real(dp) :: power = 0, source = 0, lost(LOSS_CAUSES) = 0, escaped(LOSS_CAUSES) = 0
        !> Growth of the energy [W] and of the number [1/s] of the fast ions, 0 in a steady state
        real(dp) :: stored = 0, growth = 0
    contains
        procedure :: energy_defect, particle_defect, slope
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
            o%parallel(n), o%perpendicular(n), o%unshielded(n), o%current(n), source=0.0_dp)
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

    pure subroutine fast_ion_add(a, b, status)
        !! Adds b, for instance another beam, to a. status /= 0: other shells
        type(fast_ion_profiles_t), intent(inout) :: a
        type(fast_ion_profiles_t), intent(in) :: b
        integer, intent(out) :: status
        status = 1
        if (size(a%volume) /= size(b%volume)) return
        if (any(abs(a%rho - b%rho) > 1.0e-12_dp) .or. &
            any(abs(a%volume - b%volume) > 1.0e-9_dp*a%volume)) return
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
end module milca_fast_ions
