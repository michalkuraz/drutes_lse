module routing
  use typy
  use globals
  use tools
  use readtools, only: next_conf_record, require_conf_record, conf_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit, iostat_end, iostat_eor
  implicit none

  private
  public :: read_routing_config, init_flow_topology, route_step, set_unit_hydrograph_mode
  public :: open_runoff_input, close_runoff_input, unit_hydrograph_enabled, external_runoff_enabled

  public :: node_discharge_field, route_mrm, routing_storage_volume
  public :: profile_peaks

  type :: profile_peaks
    integer(kind=ikind), dimension(:), allocatable :: element
    real(kind=rkind), dimension(:), allocatable :: discharge, time_seconds
    real(kind=rkind) :: elapsed_seconds = 0.0_rkind
  end type profile_peaks

  type :: mrm_state
    logical :: enabled = .false., shared = .false.
    integer(kind=ikind), dimension(:), allocatable :: owner, reach_order
    real(kind=rkind), dimension(:), allocatable :: reach_area
    real(kind=rkind), dimension(:,:), allocatable :: reach_discharge
    real(kind=rkind) :: celerity = 1.0_rkind, step_seconds
    integer(kind=ikind) :: substeps
    real(kind=rkind), dimension(:), allocatable :: travel_time, weight
    real(kind=rkind), dimension(:,:), allocatable :: previous_in, previous_out
  end type mrm_state

  type(mrm_state) :: mrm
  ! Routing volumes are in m3; K is in seconds.
  real(kind=rkind), dimension(:,:), allocatable, private :: transit_storage_m3  ! (element, component)
  real(kind=rkind), private :: routing_K_seconds = 3600.0_rkind
  logical, private :: uh_mode = .false.
  logical, private :: csv_header_written = .false.
  real(kind=rkind), private :: uh_cumulative_outlet_m3 = 0.0_rkind
  character(len=4096), private :: routing_network_file = ''
  integer(kind=ikind), private :: runoff_input_unit = 0

contains

  function routing_storage_volume() result(volume)

    real(kind=rkind) :: volume

    volume = sum(transit_storage_m3)

  end function routing_storage_volume

  function unit_hydrograph_enabled() result(value)

    logical :: value

    value = uh_mode
  end function unit_hydrograph_enabled

  function external_runoff_enabled() result(value)

    logical :: value

    value = runoff_input_unit /= 0
  end function external_runoff_enabled

  subroutine read_routing_config()

    character(len=*), parameter :: config_file = 'drutes.conf/routing.conf'
    character(len=32) :: method
    character(len=4096) :: network_file
    character(len=512) :: message
    character(len=4096) :: line
    real(kind=rkind) :: celerity_m_s, linear_k_seconds
    integer(kind=ikind) :: unit, status, line_number
    logical :: exists

    method = 'linear'
    network_file = ''
    celerity_m_s = 1.0_rkind
    linear_k_seconds = 3600.0_rkind
    line_number = 0
    inquire(file=config_file, exist=exists, iostat=status, iomsg=message)
    if (status /= 0) call conf_error(config_file, line_number, message)
    if (exists) then
      open(newunit=unit, file=config_file, status='old', action='read', iostat=status, iomsg=message)
      if (status /= 0) call conf_error(config_file, line_number, message)
      call require_conf_record(unit, config_file, line_number, line, 'routing method')
      if (line /= 'linear' .and. line /= 'mrm' .and. line /= 'mrm_shared') &
        call conf_error(config_file, line_number, "method must be 'linear', 'mrm' or 'mrm_shared'")
      method = line
      call require_conf_record(unit, config_file, line_number, line, 'network choice (y/n)')
      select case (line)
      case ('y')
        call require_conf_record(unit, config_file, line_number, network_file, 'reach network CSV path')
      case ('n')
        if (method == 'mrm_shared') call conf_error(config_file, line_number, 'shared reaches require an imported network')
        if (method == 'mrm') then
          call require_conf_record(unit, config_file, line_number, line, 'mRM celerity', 1)
          read(line, *, iostat=status) celerity_m_s
          if (status /= 0) call conf_error(config_file, line_number, 'invalid mRM celerity')
          if (.not. ieee_is_finite(celerity_m_s) .or. celerity_m_s <= 0.0_rkind) &
            call conf_error(config_file, line_number, 'mRM celerity must be finite and positive')
        end if
      case default
        call conf_error(config_file, line_number, "network choice must be 'y' or 'n'")
      end select
      call next_conf_record(unit, line, line_number, status)
      if (status == iostat_eor .and. method == 'linear') then
        if (verify(trim(line), '0123456789.eEdD+-') /= 0) &
          call conf_error(config_file, line_number, 'invalid linear reservoir time constant')
        read(line, *, iostat=status) linear_k_seconds
        if (status /= 0) call conf_error(config_file, line_number, 'invalid linear reservoir time constant')
        if (.not. ieee_is_finite(linear_k_seconds) .or. linear_k_seconds <= 0.0_rkind) &
          call conf_error(config_file, line_number, 'linear reservoir time constant must be finite and positive')
        call next_conf_record(unit, line, line_number, status)
      end if
      if (status /= iostat_end) call conf_error(config_file, line_number, 'unexpected extra routing record')
      close(unit)
    end if

    mrm%shared = method == 'mrm_shared'
    mrm%enabled = method == 'mrm' .or. mrm%shared
    mrm%celerity = celerity_m_s
    routing_network_file = network_file
    routing_K_seconds = linear_k_seconds
    write(*,'(A,A)') 'Routing method: ', trim(method)
  end subroutine read_routing_config

  subroutine set_unit_hydrograph_mode(enabled)

    logical, intent(in) :: enabled

    uh_mode = enabled
    csv_header_written = .false.
    uh_cumulative_outlet_m3 = 0.0_rkind
    if (allocated(transit_storage_m3)) transit_storage_m3 = 0.0_rkind
  end subroutine

  subroutine init_flow_topology()

    integer(kind=ikind) :: nel, el, nb, side, first, last, i, tail, other_side, opposite, other_opposite
    integer(kind=ikind), dimension(:), allocatable :: flat_rank, flat_queue
    real(kind=rkind), dimension(:,:), allocatable :: edge_width, edge_drop
    real(kind=rkind) :: distance, drop, total

    nel = elements%kolik
    call find_neighbours(elements, nodes)
    call compute_element_slopes()
    allocate(downstream(nel), flow_order(nel), elements%outlet(nel))
    allocate(flow_share(nel,elements%sides))
    allocate(transit_storage_m3(nel,4), source=0.0_rkind)
    downstream = 0
    flow_share = 0.0_rkind
    if (len_trim(routing_network_file) /= 0) then
      call read_routing_network()
      if (mrm%enabled) call init_mrm_timing()
      call order_flow_graph()
      return
    end if
    allocate(flat_rank(nel), flat_queue(nel), edge_width(nel,elements%sides))
    allocate(edge_drop(nel,elements%sides), source=0.0_rkind)
    flat_rank = -1
    tail = 0
    do el = 1, nel
      do side = 1, elements%sides
        first = elements%data(el,side)
        last = elements%data(el,mod(side,elements%sides)+1)
        edge_width(el,side) = dist(nodes%data(first,:), nodes%data(last,:))
        nb = elements%neighbours(el,side)
        if (nb == 0) cycle
        ! Shared vertices cancel in the difference of triangle mean elevations.
        if (elements%sides == 4) then
          drop = elements%avgalt(el) - elements%avgalt(nb)
        else
          other_side = findloc(elements%neighbours(nb,:), el, dim=1, kind=ikind)
          opposite = elements%data(el,mod(side+1,3_ikind)+1)
          other_opposite = elements%data(nb,mod(other_side+1,3_ikind)+1)
          drop = (nodes%altitude(opposite) - nodes%altitude(other_opposite)) / 3.0_rkind
        end if
        edge_drop(el,side) = drop
        if (drop <= 0.0_rkind) cycle
        distance = dist(getcenter(el), getcenter(nb))
        if (distance <= 0.0_rkind) error stop 'Coincident neighbouring triangle centres'
        call add_edge(el, side, nb, drop/distance, edge_width(el,side))
        flow_share(el,side) = edge_width(el,side) * (drop/distance)
      end do
      if (any(flow_share(el,:) > 0.0_rkind) .or. any(elements%neighbours(el,:) == 0)) then
        tail = tail + 1
        flat_queue(tail) = el
        flat_rank(el) = 0
      end if
    end do

    ! Drain flats toward a downhill link or an open boundary. The integer
    ! distance across the flat provides an acyclic direction at zero slope.
    i = 1
    do while (i <= tail)
      el = flat_queue(i)
      do side = 1, elements%sides
        nb = elements%neighbours(el,side)
        if (nb == 0) cycle
        if (flat_rank(nb) >= 0) cycle
        if (edge_drop(el,side) /= 0.0_rkind) cycle
        flat_rank(nb) = flat_rank(el) + 1
        tail = tail + 1
        flat_queue(tail) = nb
      end do
      i = i + 1
    end do

    do el = 1, nel
      if (flat_rank(el) > 0) then
        do side = 1, elements%sides
          nb = elements%neighbours(el,side)
          if (nb == 0) cycle
          if (flat_rank(nb) < 0 .or. flat_rank(nb) >= flat_rank(el)) cycle
          if (edge_drop(el,side) /= 0.0_rkind) cycle
          call add_edge(el, side, nb, 0.0_rkind, edge_width(el,side))
          flow_share(el,side) = edge_width(el,side)
        end do
      end if
      total = sum(flow_share(el,:))
      elements%outlet(el) = total == 0.0_rkind .and. any(elements%neighbours(el,:) == 0)
      if (total <= 0.0_rkind) cycle
      downstream(el) = elements%downstream(el)%els(maxloc(flow_share(el,:),dim=1))
      flow_share(el,:) = flow_share(el,:) / total
    end do
    if (mrm%enabled) then
      call select_mrm_mesh_reaches()
      call init_mrm_timing()
    end if
    call order_flow_graph()
  end subroutine init_flow_topology

  subroutine order_flow_graph()

    integer(kind=ikind) :: nel, el, nb, side, slot, tail, i
    integer(kind=ikind), dimension(:), allocatable :: pending

    nel = elements%kolik
    allocate(pending(nel), source=0_ikind)
    do el = 1, nel
      do side = 1, elements%sides
        nb = elements%downstream(el)%els(side)
        if (nb > 0) pending(nb) = pending(nb) + 1
      end do
    end do
    allocate(upstream_count(nel), upstream_list(nel,maxval(pending)), upstream_share(nel,maxval(pending)))
    upstream_count = 0
    upstream_list = 0
    upstream_share = 0.0_rkind
    do el = 1, nel
      do side = 1, elements%sides
        nb = elements%downstream(el)%els(side)
        if (nb == 0) cycle
        slot = upstream_count(nb) + 1
        upstream_count(nb) = slot
        upstream_list(nb,slot) = el
        upstream_share(nb,slot) = flow_share(el,side)
        if (slot <= size(elements%upstream(nb)%els)) then
          elements%upstream(nb)%els(slot) = el
          elements%upstream(nb)%slopes(slot) = elements%downstream(el)%slopes(side)
          elements%upstream(nb)%widths(slot) = elements%downstream(el)%widths(side)
        end if
      end do
    end do

    ! Kahn's topological order includes all branches and visits each edge once.
    tail = 0
    do el = 1, nel
      if (pending(el) /= 0) cycle
      tail = tail + 1
      flow_order(tail) = el
    end do
    i = 1
    do while (i <= tail)
      el = flow_order(i)
      do side = 1, elements%sides
        nb = elements%downstream(el)%els(side)
        if (nb == 0) cycle
        pending(nb) = pending(nb) - 1
        if (pending(nb) /= 0) cycle
        tail = tail + 1
        flow_order(tail) = nb
      end do
      i = i + 1
    end do
    if (tail /= nel) error stop 'Routing graph contains a cycle'
    write(*,*) 'Open outlets:', count(elements%outlet)
    write(*,*) 'Interior closed sinks:', count(downstream == 0 .and. .not. elements%outlet)
    if (mrm%enabled) then
      if (mrm%shared) then
        mrm%reach_order = pack(flow_order, mrm%owner(flow_order) == flow_order)
      else
        mrm%reach_order = flow_order
      end if
    end if
  end subroutine order_flow_graph

  subroutine read_routing_network()

    integer(kind=ikind) :: nel, el, row_id, receiver, chosen
    integer(kind=ikind) :: network_unit, status, k
    real(kind=rkind) :: distance, speed, slope, width
    character(len=1024) :: line
    character :: extra

    nel = elements%kolik
    allocate(mrm%travel_time(nel), source=0.0_rkind)
    if (mrm%shared) then
      allocate(mrm%owner(nel), mrm%reach_area(nel))
      mrm%owner = [(el, el=1,nel)]
    end if
    open(newunit=network_unit, file=routing_network_file, status='old', action='read', iostat=status)
    if (status /= 0) error stop 'Cannot open mRM network CSV'
    read(network_unit, '(A)', advance='no', iostat=status) line
    if (status /= iostat_eor) error stop 'Cannot read mRM network CSV header'
    if (trim(line) /= 'element,downstream,length_m,celerity_m_s') error stop 'Invalid mRM network CSV header'
    do el = 1, nel
      read(network_unit, '(A)', advance='no', iostat=status) line
      if (status /= iostat_eor) call invalid_network(el)
      row_id = 0
      receiver = -2
      distance = -1.0_rkind
      speed = -1.0_rkind
      read(line, *, iostat=status) row_id, receiver, distance, speed, extra
      if (status /= iostat_end .or. count([(line(k:k) == ',', k=1,len_trim(line))]) /= 3) call invalid_network(el)
      if (row_id /= el .or. receiver < -1 .or. receiver > nel .or. receiver == el) call invalid_network(el)
      if (.not. ieee_is_finite(distance) .or. .not. ieee_is_finite(speed)) call invalid_network(el)
      if (receiver <= 0) then
        if (distance /= 0.0_rkind .or. speed /= 0.0_rkind) call invalid_network(el)
      else
        if (mrm%shared .and. distance == 0.0_rkind .and. speed == 0.0_rkind) then
          ! Lateral land element of this reach. The transfer has no channel storage or travel time.
          mrm%owner(el) = receiver
          slope = 0.0_rkind
        else
          if (distance <= 0.0_rkind .or. speed <= 0.0_rkind) call invalid_network(el)
          mrm%travel_time(el) = distance / speed
          if (.not. ieee_is_finite(mrm%travel_time(el)) .or. mrm%travel_time(el) <= 0.0_rkind) call invalid_network(el)
          slope = (elements%avgalt(el) - elements%avgalt(receiver)) / distance
        end if
        chosen = findloc(elements%neighbours(el,:), receiver, dim=1, kind=ikind)
        width = 0.0_rkind
        if (chosen == 0) then
          chosen = 1  ! Imported reach without a shared mesh side.
        else
          width = dist(nodes%data(elements%data(el,chosen),:), &
            nodes%data(elements%data(el,mod(chosen,elements%sides)+1),:))
        end if
        call add_edge(el, chosen, receiver, slope, width)
        flow_share(el,chosen) = 1.0_rkind
      end if
      downstream(el) = max(0_ikind, receiver)
      elements%outlet(el) = receiver == 0
    end do
    read(network_unit, '(A)', advance='no', iostat=status) line
    if (status /= iostat_end) error stop 'Expected exactly one mRM network row per element'
    close(network_unit)
    if (mrm%shared) then
      mrm%reach_area = 0.0_rkind
      do el = 1, nel
        receiver = downstream(el)
        if (receiver > 0) then
          if (mrm%owner(receiver) /= receiver) error stop 'Network links must terminate at a routing reach'
        end if
        receiver = mrm%owner(el)
        mrm%reach_area(receiver) = mrm%reach_area(receiver) + elements%area(el)
      end do
    end if
  end subroutine read_routing_network

  subroutine select_mrm_mesh_reaches()

    integer(kind=ikind) :: nel, el, receiver, chosen, side

    nel = elements%kolik
    allocate(mrm%travel_time(nel), source=0.0_rkind)
    do el = 1, nel
      receiver = downstream(el)
      if (receiver == 0) cycle
      chosen = maxloc(flow_share(el,:), dim=1)
      do side = 1, elements%sides
        if (side == chosen) cycle
        call add_edge(el, side, 0_ikind, 0.0_rkind, 0.0_rkind)
      end do
      flow_share(el,:) = 0.0_rkind
      flow_share(el,chosen) = 1.0_rkind
      mrm%travel_time(el) = dist(getcenter(el), getcenter(receiver)) / mrm%celerity
      if (.not. ieee_is_finite(mrm%travel_time(el)) .or. mrm%travel_time(el) <= 0.0_rkind) call invalid_network(el)
    end do
  end subroutine select_mrm_mesh_reaches

  subroutine init_mrm_timing()

    ! The published mRM schedule up to the hourly hydrology step.
    integer(kind=ikind), dimension(*), parameter :: cadence = [60, 120, 180, 240, 300, 360, 600, 720, 900, 1200, 1800, 3600]
    integer(kind=ikind) :: nel, el
    integer(kind=ikind) :: k
    real(kind=rkind) :: min_travel_time, courant

    nel = elements%kolik
    allocate(mrm%weight(nel), source=0.0_rkind)
    allocate(mrm%previous_in(4,nel), mrm%previous_out(4,nel), source=0.0_rkind)
    min_travel_time = min(dt_seconds, minval(mrm%travel_time, mask=mrm%travel_time > 0.0_rkind))
    if (min_travel_time >= cadence(1)) then
      k = count(cadence <= min_travel_time)
      mrm%substeps = nint(dt_seconds) / cadence(k)
    else
      ! Small triangles can require a shorter CFL step than the mRM schedule.
      if (min_travel_time <= dt_seconds / real(huge(0_stdikind), rkind)) error stop 'mRM travel time is too short'
      mrm%substeps = ceiling(dt_seconds / min_travel_time, kind=ikind)
    end if
    mrm%step_seconds = dt_seconds / mrm%substeps
    do el = 1, nel
      if (mrm%travel_time(el) <= 0.0_rkind) cycle
      courant = mrm%step_seconds / mrm%travel_time(el)
      mrm%weight(el) = courant / (2.0_rkind + courant)
    end do
    write(*,'(A,G0,A,I0)') 'mRM routing step [s]: ', mrm%step_seconds, ', substeps per hour: ', mrm%substeps
  end subroutine init_mrm_timing

  subroutine invalid_network(element)

    integer(kind=ikind), intent(in) :: element

    write(error_unit,'(A,I0)') 'Invalid mRM network row for element ', element
    error stop 'Check element IDs, destinations, reach lengths and celerities'
  end subroutine invalid_network

  subroutine open_runoff_input(filename, steps)

    character(len=*), intent(in) :: filename
    integer(kind=ikind), intent(out) :: steps
    integer(kind=ikind) :: records
    integer(kind=ikind) :: status
    character(len=1024) :: line

    open(newunit=runoff_input_unit, file=filename, status='old', action='read', iostat=status)
    if (status /= 0) error stop 'Cannot open routing runoff CSV'
    read(runoff_input_unit, '(A)', advance='no', iostat=status) line
    if (status /= iostat_eor) error stop 'Cannot read routing runoff CSV header'
    if (trim(line) /= 'step,element,runoff_mm') error stop 'Invalid routing runoff CSV header'
    records = 0
    do
      read(runoff_input_unit, '(A)', advance='no', iostat=status) line
      if (status == iostat_end) exit
      if (status /= iostat_eor) error stop 'Cannot read routing runoff CSV record'
      records = records + 1
    end do
    if (records == 0 .or. mod(records,elements%kolik) /= 0) error stop 'Routing runoff must cover every element per step'
    steps = records / elements%kolik
    rewind(runoff_input_unit)
    read(runoff_input_unit, '(A)') line
  end subroutine open_runoff_input

  subroutine close_runoff_input()

    if (external_runoff_enabled()) close(runoff_input_unit)
    runoff_input_unit = 0
  end subroutine close_runoff_input

  function read_runoff_volume(step, element) result(volume)

    real(kind=rkind) :: volume
    integer(kind=ikind), intent(in) :: step, element
    integer(kind=ikind) :: row_step, row_element
    integer(kind=ikind) :: status, i
    real(kind=rkind) :: depth
    character(len=1024) :: line
    character :: extra

    read(runoff_input_unit, '(A)', advance='no', iostat=status) line
    if (status /= iostat_eor) error stop 'Could not read routing runoff record'
    row_step = 0
    row_element = 0
    depth = -1.0_rkind
    read(line, *, iostat=status) row_step, row_element, depth, extra
    if (status /= iostat_end .or. count([(line(i:i) == ',', i=1,len_trim(line))]) /= 2 .or. &
        row_step /= step .or. row_element /= element .or. &
        .not. ieee_is_finite(depth) .or. depth < 0.0_rkind) then
      write(error_unit,'(A,I0,A,I0)') 'Invalid routing runoff at step ', step, ', element ', element
      error stop 'Runoff CSV requires finite nonnegative depths ordered by step and element'
    end if
    volume = (elements%area(element) / 1000.0_rkind) * depth
  end function read_runoff_volume

  subroutine add_edge(el, side, neighbour, slope, width)

    integer(kind=ikind), intent(in) :: el, side, neighbour
    real(kind=rkind), intent(in) :: slope, width

    elements%downstream(el)%els(side) = neighbour
    elements%downstream(el)%slopes(side) = slope
    elements%downstream(el)%widths(side) = width
  end subroutine add_edge

  ! All network transfers use VOLUMES (m3), never element depths.
  ! Outlet_Q is a VOLUME (m3 per timestep), not a depth.
  ! The linear-reservoir time constant must be calibrated.

  subroutine route_step(tstep)

    use model_config, only: discharge_only

    integer(kind=ikind), intent(in) :: tstep
    integer(kind=ikind) :: nel, el, ios, slot
    integer(kind=ikind), save :: unitno
    real(kind=rkind) :: area_total
    real(kind=rkind) :: storage_before, storage_after, balance_in, residual
    real(kind=rkind) :: uh_input_m3, uh_residual_m3
    real(kind=rkind), dimension(4) :: component_outlet
    real(kind=rkind), dimension(:,:), allocatable :: local_volume
    real(kind=rkind), dimension(:), allocatable :: previous_storage
    character(len=40) :: filename

    slot = merge(1_ikind, tstep, discharge_only)
    nel = elements%kolik
    if (tstep < 1 .or. tstep > n_steps) error stop 'Invalid routing timestep'
    if (nel <= 0) error stop 'No routing elements'
    if (dt_seconds <= 0.0_rkind) error stop 'Invalid dt_seconds'
    if (.not. allocated(transit_storage_m3)) error stop 'Routing topology missing'
    if (uh_mode .and. abs(dt_seconds - 3600.0_rkind) > 1.0e-6_rkind) &
      error stop 'Unit hydrograph mode requires a 1-hour timestep'
    area_total = sum(elements%area)
    allocate(local_volume(nel,4), source=0.0_rkind)
    previous_storage = sum(transit_storage_m3, dim=2)
    storage_before = sum(previous_storage)

    do el = 1, nel
      if (uh_mode) then
        if (tstep == 1) local_volume(el,1) = elements%area(el)/1000.0_rkind
      else if (external_runoff_enabled()) then
        local_volume(el,1) = read_runoff_volume(tstep, el)
      else
        local_volume(el,1) = q1(el,slot)*elements%area(el)/1000.0_rkind
        local_volume(el,2) = q2(el,slot)*elements%area(el)/1000.0_rkind
        local_volume(el,3) = q3(el,slot)*elements%area(el)/1000.0_rkind
        local_volume(el,4) = bf(el,slot)*elements%area(el)/1000.0_rkind
      end if
    end do

    if (mrm%shared) then
      call route_shared_reaches(local_volume, slot, component_outlet)
    else if (mrm%enabled) then
      call route_mrm(local_volume, Qin_result(:,slot), Qout_result(:,slot), component_outlet)
    else
      call route_linear(local_volume, Qin_result(:,slot), Qout_result(:,slot), component_outlet)
    end if

    do el = 1, nel
      Overflow_result(el,slot) = sum(local_volume(el,:))*1000.0_rkind/elements%area(el)
      Storage_result(el,slot) = sum(transit_storage_m3(el,:))
      deltas(el,slot) = previous_storage(el) + Qin_result(el,slot) + sum(local_volume(el,:)) - &
        Qout_result(el,slot) - Storage_result(el,slot)
      elements%hydrobal(el)%inflow = Qin_result(el,slot)
      elements%hydrobal(el)%outflow = Qout_result(el,slot)
      elements%hydrobal(el)%deltas = deltas(el,slot)
      elements%overflow(el) = Overflow_result(el,slot)
    end do

    outlet_Q(tstep) = sum(component_outlet)
    outlet_Q_m3s(tstep) = outlet_Q(tstep)/dt_seconds
    storage_after = sum(transit_storage_m3)
    balance_in = sum(local_volume)
    residual = balance_in+storage_before-outlet_Q(tstep)-storage_after
    if (.not. ieee_is_finite(residual) .or. abs(residual) > 1.0e-10_rkind*max(1.0_rkind,balance_in+storage_before)) then
      write(*,*) 'Routing balance failure at step:', tstep, residual
      error stop 'Routing water balance did not close'
    end if

    if (discharge_only) return

    if (uh_mode) then
      uh_cumulative_outlet_m3 = uh_cumulative_outlet_m3 + outlet_Q(tstep)
      uh_input_m3 = area_total/1000.0_rkind
      uh_residual_m3 = uh_input_m3-uh_cumulative_outlet_m3-storage_after
      filename = 'unit_hydrograph_1h.csv'
      if (.not. csv_header_written) then
        open(newunit=unitno,file=trim(filename),status='replace',action='write',iostat=ios)
        if (ios /= 0) error stop 'Cannot open UH CSV'
        write(unitno,'(A)') 'time_mid_h,outlet_volume_m3,outlet_Q_m3s,remaining_storage_m3,' // &
          'cumulative_outlet_m3,mass_balance_residual_m3'
        csv_header_written = .true.
      end if
      write(unitno,'(F14.6,5(",",ES25.16E3))') &
        (real(tstep,rkind)-0.5_rkind)*dt_seconds/3600.0_rkind, &
        outlet_Q(tstep),outlet_Q_m3s(tstep),storage_after, &
        uh_cumulative_outlet_m3,uh_residual_m3
      if (tstep == n_steps) close(unitno)
    else if (.not. external_runoff_enabled()) then
      filename = 'outlet_components.csv'
      if (tstep == 1) then
        open(newunit=unitno,file=trim(filename),status='replace',action='write',iostat=ios)
        if (ios /= 0) error stop 'Cannot open outlet components CSV'
        write(unitno,'(A)') 'time_mid_h,Q1_m3s,Q2_m3s,Q3_m3s,Qbf_m3s,' // &
          'Qtotal_m3s,generated_m3,remaining_routing_storage_m3,step_balance_residual_m3'
      end if
      write(unitno,'(F14.6,8(",",ES25.16E3))') &
        (real(tstep,rkind)-0.5_rkind)*dt_seconds/3600.0_rkind, &
        component_outlet/dt_seconds,outlet_Q_m3s(tstep),balance_in,storage_after,residual
      if (tstep == n_steps) close(unitno)
    end if
  end subroutine route_step

  subroutine route_linear(local_volume, inflows, outflows, outlet_volume)

    real(kind=rkind), dimension(:,:), intent(in) :: local_volume
    real(kind=rkind), dimension(:), intent(out) :: inflows, outflows
    real(kind=rkind), dimension(4), intent(out) :: outlet_volume
    real(kind=rkind), dimension(size(inflows), 4) :: incoming
    real(kind=rkind) :: fraction
    real(kind=rkind), dimension(4) :: available, released
    integer(kind=ikind) :: i, el, side, receiver

    incoming = 0.0_rkind
    outlet_volume = 0.0_rkind
    fraction = 1.0_rkind - exp(-dt_seconds/routing_K_seconds)
    do i = 1, elements%kolik
      el = flow_order(i)
      available = transit_storage_m3(el,:) + incoming(el,:) + local_volume(el,:)
      released = 0.0_rkind
      if (downstream(el) > 0 .or. elements%outlet(el)) released = fraction * available
      transit_storage_m3(el,:) = available - released
      if (elements%outlet(el)) outlet_volume = outlet_volume + released
      do side = 1, elements%sides
        receiver = elements%downstream(el)%els(side)
        if (receiver > 0) incoming(receiver,:) = incoming(receiver,:) + released*flow_share(el,side)
      end do
      inflows(el) = sum(incoming(el,:))
      outflows(el) = sum(released)
    end do
  end subroutine route_linear

  subroutine route_shared_reaches(local_volume, slot, outlet_volume)

    real(kind=rkind), dimension(:,:), intent(in) :: local_volume
    integer(kind=ikind), intent(in) :: slot
    real(kind=rkind), dimension(4), intent(out) :: outlet_volume
    real(kind=rkind), dimension(size(local_volume,1),4) :: reach_volume
    real(kind=rkind) :: local_depth, transfer
    integer(kind=ikind) :: el, reach, i

    if (.not. allocated(mrm%reach_discharge)) allocate(mrm%reach_discharge(size(local_volume,1),size(Qin_result,2)))
    reach_volume = 0.0_rkind
    do el = 1, elements%kolik
      reach = mrm%owner(el)
      reach_volume(reach,:) = reach_volume(reach,:) + local_volume(el,:)
    end do

    call route_mrm(reach_volume, Qin_result(:,slot), Qout_result(:,slot), outlet_volume)
    do i = 1, size(mrm%reach_order)
      reach = mrm%reach_order(i)
      local_depth = sum(reach_volume(reach,:))*1000.0_rkind / mrm%reach_area(reach)
      mrm%reach_discharge(reach,slot) = (Qin_result(reach,slot) + local_depth*mrm%reach_area(reach)/1000.0_rkind) / dt_seconds
    end do

    ! Account for each internal land-to-reach transfer once on either side of the element balances.
    do el = 1, elements%kolik
      reach = mrm%owner(el)
      if (reach == el) cycle
      transfer = sum(local_volume(el,:))
      Qout_result(el,slot) = transfer
      Qin_result(reach,slot) = Qin_result(reach,slot) + transfer
    end do
  end subroutine route_shared_reaches


  function node_discharge_field(slot) result(discharge)

    integer(kind=ikind), intent(in) :: slot
    real(kind=rkind), dimension(elements%kolik) :: discharge

    if (mrm%shared) then
      discharge = mrm%reach_discharge(mrm%owner,slot)
    else
      discharge = (Qin_result(:,slot) + Overflow_result(:,slot)*elements%area/1000.0_rkind) / dt_seconds
    end if
  end function node_discharge_field


  subroutine route_mrm(local_volume, inflows, outflows, outlet_volume, peaks)

    real(kind=rkind), dimension(:,:), intent(in) :: local_volume
    real(kind=rkind), dimension(:), intent(out) :: inflows, outflows
    real(kind=rkind), dimension(4), intent(out) :: outlet_volume
    type(profile_peaks), optional, intent(inout) :: peaks
    real(kind=rkind), dimension(4, size(inflows)) :: incoming, lateral
    real(kind=rkind), dimension(4) :: inlet, released
    real(kind=rkind) :: weight, half_step
    integer(kind=ikind) :: i, el, receiver
    integer(kind=ikind) :: substep, gauge
    real(kind=rkind) :: discharge

    inflows = 0.0_rkind
    outflows = 0.0_rkind
    outlet_volume = 0.0_rkind
    lateral = transpose(local_volume) / dt_seconds
    half_step = 0.5_rkind * mrm%step_seconds
    do substep = 1, mrm%substeps
      incoming = 0.0_rkind
      do i = 1, size(mrm%reach_order)
        el = mrm%reach_order(i)
        inlet = incoming(:,el) + lateral(:,el)
        receiver = downstream(el)
        if (receiver > 0) then
          ! mRM's zero-space-weight Muskingum recurrence, in convex-weight form.
          weight = mrm%weight(el)
          released = (1.0_rkind - 2.0_rkind*weight)*mrm%previous_out(:,el) + weight*(inlet + mrm%previous_in(:,el))
          mrm%previous_in(:,el) = inlet
          mrm%previous_out(:,el) = released
          incoming(:,receiver) = incoming(:,receiver) + released
          ! Discrete storage for current-substep discharge sums.
          if (substep == mrm%substeps) then
            transit_storage_m3(el,:) = (mrm%travel_time(el)-half_step)*released + half_step*inlet
          end if
        else if (elements%outlet(el)) then
          released = inlet
          outlet_volume = outlet_volume + released * mrm%step_seconds
        else
          released = 0.0_rkind
          transit_storage_m3(el,:) = transit_storage_m3(el,:) + inlet * mrm%step_seconds
        end if
        inflows(el) = inflows(el) + sum(incoming(:,el)) * mrm%step_seconds
        outflows(el) = outflows(el) + sum(released) * mrm%step_seconds
      end do
      if (present(peaks)) then
        do gauge = 1, size(peaks%element)
          el = peaks%element(gauge)
          discharge = sum(incoming(:,el) + lateral(:,el))
          if (.not. ieee_is_finite(discharge)) error stop 'Nonfinite gauge discharge'
          if (discharge > peaks%discharge(gauge)) then
            peaks%discharge(gauge) = discharge
            peaks%time_seconds(gauge) = peaks%elapsed_seconds + substep * mrm%step_seconds
          end if
        end do
      end if
    end do
    if (present(peaks)) peaks%elapsed_seconds = peaks%elapsed_seconds + dt_seconds
  end subroutine route_mrm
end module routing
