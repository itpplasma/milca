program edge_background_main
    ! Writes the B1 background (docs/edge-background.md) on a chart grid with
    ! its triangulated wall and sheath loads to output/edge_background.nc.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: elementary_charge_si
    use milca_edge_background, only: b1_t, b1_state_t, b1_setup, b1_chart_point, &
        B1_SLAB, B1_CYLINDER, B1_TORUS, B1_OK
    use milca_edge_background_wall, only: b1_wall_t, b1_wall, B1_WALL_TAGS
    use milca_result_io, only: run_t, result_file_t
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    type(run_t) :: run
    type(result_file_t) :: out
    type(b1_t) :: b
    type(b1_wall_t) :: wall
    character(len=16) :: geometry = 'slab'
    character(len=256) :: message
    integer :: n1 = 33, n2 = 1, n3 = 65, wall_n1 = 64, wall_n2 = 16, unit, ios, status
    integer :: i, j, k
    real(dp) :: b0, half_length, r0, qs, r_wall, height, rho_lcfs, n_sep, q_sep, &
        lambda_n, lambda_q, m_i, lnlambda
    real(dp), allocatable :: c1(:), c2(:), c3(:), field(:, :, :, :)
    character(len=*), parameter :: names(13) = [character(len=11) :: 'x', 'y', 'z', 'bx', &
        'by', 'bz', 'density', 'temperature', 'u_par', 'phi', 's_target', 'half_length', &
        'closed']
    character(len=*), parameter :: units(13) = [character(len=5) :: 'm', 'm', 'm', 'T', &
        'T', 'T', 'm^-3', 'eV', 'm/s', 'V', 'm', 'm', '1']
    character(len=*), parameter :: long(13) = [character(len=64) :: &
        'Cartesian x of the node', 'Cartesian y of the node', 'Cartesian z of the node', &
        'B_x', 'B_y', 'B_z', 'electron and ion density', 'electron and ion temperature', &
        'ion parallel flow along b', 'electrostatic potential, wall at 0 V', &
        'distance along the field line to the nearest target', &
        'half connection length (closed lines: reference length)', &
        '1 on closed field lines, 0 on open ones']
    namelist /edge_background/ geometry, n1, n2, n3, wall_n1, wall_n2, b0, half_length, &
        r0, qs, r_wall, height, rho_lcfs, n_sep, q_sep, lambda_n, lambda_q, m_i, lnlambda

    b0 = b%b0; half_length = b%half_length; r0 = b%r0; qs = b%qs; r_wall = b%r_wall
    height = b%height; rho_lcfs = b%rho_lcfs; n_sep = b%n_sep; q_sep = b%q_sep
    lambda_n = b%lambda_n; lambda_q = b%lambda_q; m_i = b%m_i; lnlambda = b%lnlambda
    call run%start('edge_background')
    ios = 0; message = ''
    call run%open_config(unit)
    if (run%has_config()) read (unit, nml=edge_background, iostat=ios, iomsg=message)
    call run%close_config(unit, 'edge_background', ios, message)
    if (run%argument_count() /= 0) error stop 'usage: edge_background [--config FILE]'
    select case (trim(geometry))
    case ('slab')
        b%geometry = B1_SLAB
    case ('cylinder')
        b%geometry = B1_CYLINDER
    case ('torus')
        b%geometry = B1_TORUS
    case default
        error stop 'edge_background: geometry is slab, cylinder or torus'
    end select
    b%b0 = b0; b%half_length = half_length; b%r0 = r0; b%qs = qs; b%r_wall = r_wall
    b%height = height; b%rho_lcfs = rho_lcfs; b%n_sep = n_sep; b%q_sep = q_sep
    b%lambda_n = lambda_n; b%lambda_q = lambda_q; b%m_i = m_i; b%lnlambda = lnlambda
    call b1_setup(b, status)
    if (status /= B1_OK) error stop 'edge_background: invalid parameters'
    if (min(n1, n2, n3, wall_n1, wall_n2) < 1) error stop 'edge_background: empty grid'
    call run%open_resolved(unit)
    write (unit, nml=edge_background)
    call run%close_resolved(unit)

    c1 = axis(n1, 0.0_dp, r_wall, .false.)
    select case (b%geometry)
    case (B1_SLAB)
        c2 = axis(n2, 0.0_dp, height, .false.)
        c3 = axis(n3, -half_length, half_length, .false.)
    case (B1_CYLINDER)
        c2 = axis(n2, 0.0_dp, 2*pi, .true.)
        c3 = axis(n3, -half_length, half_length, .false.)
    case default
        c2 = axis(n2, 0.0_dp, 2*pi, .true.)
        c3 = axis(n3, 0.0_dp, 2*pi, .false.)
    end select
    allocate (field(n1, n2, n3, 13))
    status = B1_OK
    !$omp parallel do collapse(2) schedule(dynamic) reduction(max:status)
    do k = 1, n3
        do j = 1, n2
            call column(j, k, status)
        end do
    end do
    !$omp end parallel do
    if (status /= B1_OK) error stop 'edge_background: two-point model without root'
    call b1_wall(b, wall_n1, wall_n2, wall, status)
    if (status /= B1_OK) error stop 'edge_background: wall loads failed'

    call out%create(run)
    call out%attribute('background_schema', 'milca-edge-background-v1')
    call out%attribute('geometry', trim(geometry))
    select case (b%geometry)
    case (B1_SLAB)
        call out%attribute('chart', 'x,y,z')
    case (B1_CYLINDER)
        call out%attribute('chart', 'r,theta,z')
    case default
        call out%attribute('chart', 'r,theta,phi')
    end select
    call out%attribute('wall_tags', B1_WALL_TAGS)
    call out%write('chart1', c1, 'm', 'first chart coordinate (x or r)', dims='chart1')
    call out%write('chart2', c2, trim(merge('m  ', 'rad', b%geometry == B1_SLAB)), &
        'second chart coordinate (y or theta)', dims='chart2')
    call out%write('chart3', c3, trim(merge('rad', 'm  ', b%geometry == B1_TORUS)), &
        'third chart coordinate (z or phi)', dims='chart3')
    do i = 1, 13
        call out%write(trim(names(i)), field(:, :, :, i), trim(units(i)), trim(long(i)), &
            dims='chart1,chart2,chart3')
    end do
    call out%write('wall_vertex', wall%vertex, 'm', 'Cartesian wall vertices', &
        dims='xyz,wall_vertex')
    call out%write('wall_triangle', real(wall%triangle, dp), '1', &
        'vertex indices of each triangle, 1-based', dims='corner,wall_triangle')
    call out%write('wall_tag', real(wall%tag, dp), '1', &
        'surface of each triangle, 1-based index into wall_tags', dims='wall_triangle')
    call out%write('wall_area', wall%area, 'm^2', 'triangle area', dims='wall_triangle')
    call out%write('wall_normal', wall%normal, '1', 'unit normal into the plasma', &
        dims='xyz,wall_triangle')
    call out%write('wall_incidence', wall%incidence, '1', '|b.n| at the centroid', &
        dims='wall_triangle')
    call out%write('wall_ion_flux', wall%ion_flux, 'm^-2 s^-1', 'ion particle flux density', &
        dims='wall_triangle')
    call out%write('wall_q_total', wall%q_total, 'W/m^2', 'total energy flux density', &
        dims='wall_triangle')
    call out%write('wall_q_ion', wall%q_ion, 'W/m^2', 'ion energy flux density', &
        dims='wall_triangle')
    call out%write('wall_q_electron', wall%q_electron, 'W/m^2', &
        'electron energy flux density', dims='wall_triangle')
    call out%write('kappa0', b%kappa0*elementary_charge_si**3.5_dp, 'W m^-1 eV^-7/2', &
        'Spitzer-Harm coefficient')
    call out%write('sheath_drop', b%phi_sheath, '1', 'e dphi_sheath/T_e')
    call out%write('gamma', b%gamma, '1', 'sheath heat transmission coefficient')
    call out%write('gamma_ion', b%gamma_i, '1', 'ion part of gamma before the sheath drop')
    call out%close()
    print '(a,i0,a,i0,a)', 'edge_background: ', n1*n2*n3, ' nodes, ', size(wall%tag), &
        ' wall triangles'

contains

    !> n points on [a, b]; periodic axes omit b.
    function axis(n, a, c, periodic) result(x)
        integer, intent(in) :: n
        real(dp), intent(in) :: a, c
        logical, intent(in) :: periodic
        real(dp) :: x(n)
        integer :: m
        if (n == 1) then
            x = a
        else if (periodic) then
            x = [(a + (c - a)*m/n, m=0, n - 1)]
        else
            x = [(a + (c - a)*m/(n - 1), m=0, n - 1)]
        end if
    end function axis

    subroutine column(j, k, status)
        integer, intent(in) :: j, k
        integer, intent(inout) :: status
        type(b1_state_t) :: st
        integer :: i, s
        do i = 1, n1
            call b1_chart_point(b, [c1(i), c2(j), c3(k)], st, s)
            status = max(status, s)
            if (s /= B1_OK) return
            field(i, j, k, :) = [st%x, st%b, st%n, st%t/elementary_charge_si, st%u_par, &
                st%phi, st%s_target, st%half_length, merge(1.0_dp, 0.0_dp, st%closed)]
        end do
    end subroutine column
end program edge_background_main
