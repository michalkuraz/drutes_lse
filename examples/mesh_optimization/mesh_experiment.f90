program mesh_experiment

  use typy, only: ikind, rkind
  use globals, only: elements, drutes_config, n_steps, dt_seconds, q1, q2, q3, bf
  use hydrotools, only: read_mesh, init_hydro
  use tools, only: compute_areas, compute_avgalt, compute_element_slopes
  use model_config, only: run_configuration, read_run_config, profile_elements, discharge_only
  use material_config, only: init_materials
  use globals, only: materials, material_region, element_material_index
  use solver, only: update_storage_odes
  use routing, only: read_routing_config, init_flow_topology, route_mrm, routing_storage_volume, profile_peaks
  use printtools, only: start_run_log, finish_run_log
  use ieee_arithmetic, only: ieee_is_finite
  use iso_fortran_env, only: output_unit
  implicit none

  type :: overlap_map
    integer(kind=ikind) :: hours, land_cells, pairs
    integer(kind=ikind), dimension(:), allocatable :: land, reach
    real(kind=rkind), dimension(:), allocatable :: area
  end type

  type(run_configuration) :: config
  character(len=16) :: mode

  call get_command_argument(1, mode)
  call start_run_log()
  call read_run_config(config)
  if (.not. discharge_only) error stop 'The experiment requires compact output mode'
  call report_activity('reading mesh')
  call read_mesh(config%mesh_file)
  call compute_areas()
  call compute_avgalt()
  drutes_config%dimen = 2

  select case (mode)
  case ('land')
    call calculate_runoff()
  case ('route', 'route-reference')
    call calculate_profiles()
  case default
    error stop 'Expected land or route'
  end select
  call finish_run_log()

contains

  subroutine calculate_runoff()

    integer(kind=ikind) :: step, unit

    call report_activity('computing slopes and materials')
    call compute_element_slopes()
    call init_materials(config%material_file)
    call read_landscape_parameters()
    call report_activity('loading weather and initializing hydrology')
    call init_hydro(.false., 0_ikind, config%meteo_file)
    call report_activity('solving hourly land runoff')
    open(newunit=unit, file='depths.bin', access='stream', form='unformatted', status='replace')
    do step = 1, n_steps
      call update_storage_odes(step, 1_ikind, 0_ikind)
      write(unit) q1(:,1) + q2(:,1) + q3(:,1) + bf(:,1)
      call report_hour(step, n_steps)
    end do
    close(unit)

  end subroutine

  subroutine calculate_profiles()

    type(overlap_map) :: map
    type(profile_peaks) :: peaks
    integer(kind=ikind) :: unit, depths, profiles, step, k, cell, file_size
    real(kind=rkind) :: outlet(4), stored, previous, residual
    real(kind=rkind), dimension(:,:), allocatable :: volumes
    real(kind=rkind), dimension(:), allocatable :: depth, incoming, outgoing

    call read_routing_config()
    call init_flow_topology()
    open(newunit=unit, file='overlap.bin', access='stream', form='unformatted', status='old')
    read(unit) map%hours, map%land_cells, map%pairs
    allocate(map%land(map%pairs), map%reach(map%pairs), map%area(map%pairs))
    read(unit) map%land, map%reach, map%area
    close(unit)
    if (any(map%land < 1 .or. map%land > map%land_cells)) error stop 'Invalid land cell in overlap'
    if (any(map%reach < 1 .or. map%reach > elements%kolik)) error stop 'Invalid channel cell in overlap'
    if (any(map%area <= 0) .or. .not. all(ieee_is_finite(map%area))) error stop 'Invalid overlap area'
    if (any(profile_elements > elements%kolik)) error stop 'Invalid profile ID'
    inquire(file='depths.bin', size=file_size)
    if (file_size /= map%hours * map%land_cells * storage_size(0.0_rkind)/8) error stop 'Incomplete land output'
    allocate(depth(map%land_cells), volumes(elements%kolik,4), incoming(elements%kolik), outgoing(elements%kolik))
    open(newunit=depths, file='depths.bin', access='stream', form='unformatted', status='old')
    open(newunit=profiles, file='closure_profiles.csv', status='replace')
    write(profiles,'(A)') 'hour_ending,element,discharge_m3s'
    if (mode == 'route-reference') then
      peaks%element = profile_elements
      allocate(peaks%discharge(size(profile_elements)), source=-huge(0.0_rkind))
      allocate(peaks%time_seconds(size(profile_elements)), source=0.0_rkind)
    end if
    call report_activity('routing hourly runoff')
    previous = 0.0_rkind
    do step = 1, map%hours
      read(depths) depth
      volumes = 0.0_rkind
      do k = 1, map%pairs
        cell = map%reach(k)
        volumes(cell,1) = volumes(cell,1) + depth(map%land(k)) * map%area(k) / 1000.0_rkind
      end do
      if (allocated(peaks%element)) then
        call route_mrm(volumes, incoming, outgoing, outlet, peaks)
      else
        call route_mrm(volumes, incoming, outgoing, outlet)
      end if
      stored = routing_storage_volume()
      residual = previous + sum(volumes) - stored - sum(outlet)
      if (.not. ieee_is_finite(residual) .or. abs(residual) > 1.0e-9_rkind * max(1.0_rkind, previous + sum(volumes))) &
        error stop 'Channel water balance did not close'
      previous = stored
      do k = 1, size(profile_elements)
        cell = profile_elements(k)
        write(profiles,'(I0,",",I0,",",ES24.16E3)') step, cell, (incoming(cell) + volumes(cell,1))/dt_seconds
      end do
      call report_hour(step, map%hours)
    end do
    close(depths)
    close(profiles)
    if (allocated(peaks%element)) then
      open(newunit=unit, file='profile_peaks.csv', status='replace')
      write(unit,'(A)') 'element,peak_m3s,time_seconds'
      do k = 1, size(peaks%element)
        write(unit,'(I0,2(",",ES24.16E3))') peaks%element(k), peaks%discharge(k), peaks%time_seconds(k)
      end do
      close(unit)
    end if

  end subroutine

  subroutine read_landscape_parameters()

    type(material_region) :: base
    integer(kind=ikind) :: unit, nmaterials, ncells, i
    real(kind=rkind), dimension(4) :: fields
    logical :: exists

    inquire(file='land_parameters.bin', exist=exists)
    if (.not. exists) return
    open(newunit=unit, file='land_parameters.bin', status='old', access='stream', form='unformatted')
    read(unit) nmaterials, ncells
    if (ncells /= elements%kolik .or. nmaterials < 1 .or. nmaterials > ncells) error stop 'Invalid landscape dimensions'
    base = materials(1)
    ! A dry fast reservoir avoids a mesh-dependent release before the first storm.
    base%params%initial_upper = 0.0_rkind
    deallocate(materials)
    allocate(materials(nmaterials))
    do i = 1, nmaterials
      read(unit) fields
      if (.not. all(ieee_is_finite(fields)) .or. minval(fields) < 0 .or. &
          max(fields(1),fields(3)) > 1) error stop 'Invalid landscape parameters'
      materials(i) = base
      associate(p => materials(i)%params)
        p%sealed = fields(1)
        p%canopy_capacity = fields(2)
        p%fast_rate = fields(3)
        p%fast_threshold = fields(4)
      end associate
    end do
    read(unit) element_material_index
    close(unit)
    if (minval(element_material_index) < 1 .or. maxval(element_material_index) > nmaterials) &
      error stop 'Invalid landscape material index'

  end subroutine read_landscape_parameters

  subroutine report_activity(activity)

    character(len=*), intent(in) :: activity

    write(output_unit,'(2A)') 'activity=', activity
    flush(output_unit)

  end subroutine report_activity

  subroutine report_hour(step, hours)

    integer(kind=ikind), intent(in) :: step, hours

    if (step == 1 .or. mod(step, 6_ikind) == 0 .or. step == hours) then
      write(output_unit,'(A,I0,A,I0)') 'simulated_hour=', step, '/', hours
      flush(output_unit)
    end if

  end subroutine

end program
