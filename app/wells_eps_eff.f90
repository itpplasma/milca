!> Effective ripple eps_eff^(3/2) (milca_wells_ripple) and Gamma_c (milca_wells_gamma_c) of
!! the wells on surfaces of a Boozer file. Usage: wells_eps_eff BC R0 B0 N_TURNS S...
!! with R0 [m] and B0 [T] the references; prints s, eps_eff^(3/2), Gamma_c and the
!! numerical errors of both (from half the turns, levels and points).
program wells_eps_eff_app
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, boozer_surface_t, &
        boozer_surface, BOOZER_OK
    use milca_orbit_wells, only: orbit_line_turns
    use milca_wells_gamma_c, only: wells_gamma_c
    use milca_wells_ripple, only: wells_eps_eff
    implicit none
    type(boozer_file_t) :: bf
    type(boozer_surface_t) :: surf
    character(1024) :: arg
    real(dp) :: r0, b0, s, eps32, gamma_c, error(2)
    integer, parameter :: levels = 256 !! in each of 12 panels. 16 leave up to 5 % of the ripple
    integer :: st, turns, points, k
    if (command_argument_count() < 5) error stop 'usage: wells_eps_eff BC R0 B0 N_TURNS S...'
    call get_command_argument(1, arg)
    call load_boozer_file(trim(arg), bf, st)
    if (st /= BOOZER_OK) error stop 'cannot read the Boozer file'
    call get_command_argument(2, arg); read (arg, *) r0
    call get_command_argument(3, arg); read (arg, *) b0
    call get_command_argument(4, arg); read (arg, *) turns
    do k = 5, command_argument_count()
        call get_command_argument(k, arg); read (arg, *) s
        call boozer_surface(bf, s, surf, st)
        if (st /= BOOZER_OK) error stop 'surface'
        if (orbit_line_turns(surf%iota/surf%nper) > turns) print '(a, f10.6, a, f9.6, a, es8.1, a)', '# s =', s, &
            ', iota =', surf%iota, ' is close to a low rational. The field line covers the surface after', &
            orbit_line_turns(surf%iota/surf%nper), ' turns, the printed errors leave this out'
        ! a fixed number per turn leaves four points per field period in LHD, 10 % off in Gamma_c
        points = 2*max(24, ceiling(16*surf%nper/abs(surf%iota)))
        call wells_eps_eff(surf, r0, b0, 0.0_dp, turns, 12, levels, points, eps32, st, error(1))
        if (st /= 0) error stop 'eps_eff'
        call wells_gamma_c(surf, 0.0_dp, turns, 12, levels, points, gamma_c, st, error(2))
        if (st /= 0) error stop 'Gamma_c'
        print '(f10.6, 2es16.8, 2es10.2)', s, eps32, gamma_c, error
    end do
end program wells_eps_eff_app
