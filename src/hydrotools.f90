
module hydrotools
  use typy
  use globals
  use tools
  use readtools, only: comment
  use hydrofnc, only: penman_monteith
  use gmsh_mesh, only: read_gmsh_v2
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor, error_unit
  implicit none

contains

  subroutine read_mesh(filename)

    character(len=*), intent(in) :: filename

    integer(kind=stdikind) :: fileid, ios
    integer(kind=ikind) :: i
    integer(kind=ikind) :: node_id, element_id, material_id, extra
    integer(kind=ikind), dimension(:,:), allocatable :: cells
    character(len=1024) :: element_row

    open(newunit=fileid, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'Error: could not open mesh file.'

    call comment(fileid)
    read(fileid, '(A)', iostat=ios) element_row
    if (ios /= 0) error stop 'Cannot read mesh header'
    if (trim(adjustl(element_row)) == '$MeshFormat') then
      call read_gmsh_v2(fileid, filename, nodes, cells, elements%kolik)
      if (cells(4,1) /= 0) elements%sides = 4
      call mesh_allocater()
      do i = 1, elements%kolik
        elements%data(i,:) = cells(:4,i)
        elements%material(i) = cells(5,i)
      end do
      close(fileid)
      return
    end if
    backspace(fileid)
    read(fileid, *, iostat=ios) nodes%kolik
    if (ios /= 0) error stop 'Error: failed to read number of nodes.'

    if (nodes%kolik < 3) error stop 'Mesh must have at least three nodes'

    allocate(nodes%data(nodes%kolik, 2))
    allocate(nodes%altitude(nodes%kolik))
    allocate(nodes%edge(nodes%kolik), source=0_ikind)

    do i = 1, nodes%kolik
      node_id = 0
      nodes%data(i,:) = ieee_value(0.0_rkind, ieee_quiet_nan)
      nodes%altitude(i) = ieee_value(0.0_rkind, ieee_quiet_nan)
      call comment(fileid)
      read(fileid, *, iostat=ios) node_id, nodes%data(i,1), nodes%data(i,2), nodes%altitude(i)
      if (ios /= 0) error stop 'Error: failed to read node data.'
      if (node_id /= i) error stop 'Mesh node IDs must match their 1-based row numbers'
      if (.not. all(ieee_is_finite([nodes%data(i,:), nodes%altitude(i)]))) error stop 'Nonfinite mesh coordinate'
    end do

    call comment(fileid)
    read(fileid, *, iostat=ios) elements%kolik
    if (ios /= 0) error stop 'Error: failed to read number of elements.'

    if (elements%kolik < 1) error stop 'Mesh must have at least one element'
    call mesh_allocater()

    do i = 1, elements%kolik
      element_id = 0
      call comment(fileid)
      read(fileid, '(A)', advance='no', iostat=ios) element_row
      if (ios /= iostat_eor) error stop 'Could not read mesh element row'
      read(element_row, *, iostat=ios) element_id, elements%data(i,:3)
      if (ios /= 0) error stop 'Error: failed to read element data.'
      if (element_id /= i) error stop 'Mesh element IDs must match their 1-based row numbers'
      if (any(elements%data(i,:3) < 1) .or. any(elements%data(i,:3) > nodes%kolik)) error stop 'Unknown mesh node ID'
      material_id = 0
      read(element_row, *, iostat=ios) element_id, elements%data(i,:3), material_id, extra
      if (ios /= iostat_end .or. material_id < 0) error stop 'Invalid mesh material ID or extra element field'
      elements%material(i) = material_id
    end do

    close(fileid)
  end subroutine read_mesh


  !==============================================================
  ! ALLOCATE MESH ARRAYS
  !==============================================================

  subroutine mesh_allocater()

    integer(kind=ikind) :: el

    ! Triangles leave the fourth vertex slot at zero.
    if (.not. allocated(elements%data))       allocate(elements%data(elements%kolik, 4))
    if (.not. allocated(elements%area))       allocate(elements%area(elements%kolik))
    if (.not. allocated(elements%material))   allocate(elements%material(elements%kolik))
    if (.not. allocated(elements%avgalt))     allocate(elements%avgalt(elements%kolik))
    if (.not. allocated(elements%slope))      allocate(elements%slope(elements%kolik))
    if (.not. allocated(elements%overflow))   allocate(elements%overflow(elements%kolik))
    if (.not. allocated(elements%neighbours)) allocate(elements%neighbours(elements%kolik, elements%sides))
    if (.not. allocated(elements%upstream))   allocate(elements%upstream(elements%kolik))
    if (.not. allocated(elements%downstream)) allocate(elements%downstream(elements%kolik))
    if (.not. allocated(elements%hydrobal))   allocate(elements%hydrobal(elements%kolik))

    elements%data       = 0
    elements%area       = 0.0
    elements%material   = 0
    elements%avgalt     = 0.0
    elements%slope      = 0.0
    elements%overflow   = 0.0
    elements%neighbours = 0

    do el = 1, elements%kolik
      elements%upstream(el)%els    = 0
      elements%upstream(el)%slopes = 0.0
      elements%upstream(el)%widths = 0.0

      elements%downstream(el)%els    = 0
      elements%downstream(el)%slopes = 0.0
      elements%downstream(el)%widths = 0.0

      elements%hydrobal(el)%inflow  = 0.0
      elements%hydrobal(el)%outflow = 0.0
      elements%hydrobal(el)%ET      = 0.0
      elements%hydrobal(el)%q1      = 0.0
      elements%hydrobal(el)%q2      = 0.0
      elements%hydrobal(el)%q3      = 0.0
      elements%hydrobal(el)%pc      = 0.0
      elements%hydrobal(el)%bf      = 0.0
      elements%hydrobal(el)%deltas  = 0.0
      elements%hydrobal(el)%storage = 0.0
    end do
  end subroutine mesh_allocater

  subroutine read_meteodata_csv(filename)

    character(len=*), intent(in) :: filename
    integer(kind=ikind) :: unit, ios, line_no, field, start, comma, last, left, right
    integer(kind=ikind) :: day, previous_day
    character(len=1024) :: line
    character(len=*), parameter :: whitespace = ' ' // achar(9)
    character(len=*), parameter :: numeric = '0123456789+-.eEdD'
    real(kind=rkind), dimension(8) :: row


    open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'Cannot open meteorological CSV'
    ! Require end-of-record so a line longer than the buffer cannot be truncated.
    read(unit, '(A)', advance='no', iostat=ios) line
    if (ios /= iostat_eor) error stop 'Cannot read meteorological CSV header'
    if (trim(line) == 'day,element,rain_mm,tmean_c,pet_mm') then
      call read_cell_weather(unit)
      close(unit)
      return
    end if
    allocate(meteodata(1))
    line_no = 1
    previous_day = 0
    do
      read(unit, '(A)', advance='no', iostat=ios) line
      if (ios == iostat_end) exit
      line_no = line_no + 1
      if (ios /= iostat_eor) call invalid_forcing(line_no)
      if (verify(line, whitespace) == 0) cycle
      last = len_trim(line)
      start = 1
      do field = 1, size(row)
        comma = index(line(start:last), ',')
        if ((field < size(row)) .neqv. (comma > 0)) call invalid_forcing(line_no)
        if (comma == 0) comma = last - start + 2
        left = verify(line(start:start+comma-2), whitespace)
        if (left == 0) call invalid_forcing(line_no)
        right = verify(line(start:start+comma-2), whitespace, back=.true.)
        if (verify(line(start+left-1:start+right-1), numeric) /= 0) call invalid_forcing(line_no)
        read(line(start+left-1:start+right-1), *, iostat=ios) row(field)
        if (ios /= 0) call invalid_forcing(line_no)
        start = start + comma
      end do
      if (.not. all(ieee_is_finite(row))) call invalid_forcing(line_no)
      if (row(1) < 1 .or. row(1) > 100000000 .or. row(1) /= aint(row(1))) call invalid_forcing(line_no)
      if (row(2) < 0 .or. row(3) < row(4) .or. row(4) <= -100 .or. row(3) > 100 .or. row(5) < 0) &
        call invalid_forcing(line_no)
      if (row(6) > 100 .or. row(6) < row(7) .or. row(7) < 0 .or. row(8) < 0 .or. row(8) > 1) &
        call invalid_forcing(line_no)
      day = int(row(1), ikind)
      if (previous_day == 0) then
        first_forcing_day = day
        if (.not. configured_materials .and. row(8) > theta_sat) call invalid_forcing(line_no)
      else if (day /= previous_day + 1) then
        call invalid_forcing(line_no)
      end if
      previous_day = day

      call meteodata(1)%time%fill(row(1))
      call meteodata(1)%rainfall%fill(row(2))
      call meteodata(1)%Tmax%fill(row(3))
      call meteodata(1)%Tmin%fill(row(4))
      call meteodata(1)%wind%fill(row(5))
      call meteodata(1)%RHmax%fill(row(6))
      call meteodata(1)%RHmin%fill(row(7))
      call meteodata(1)%soilcontent%fill(row(8))
    end do
    close(unit)
    n_meteo_days = meteodata(1)%time%pos
    if (n_meteo_days < 1) error stop 'Meteorological CSV contains no data'
  end subroutine read_meteodata_csv

  subroutine read_cell_weather(unit)

    integer(kind=ikind), intent(in) :: unit
    integer(kind=ikind) :: day, el, ncell, d, e, status
    real(kind=rkind), dimension(3) :: weather
    character(len=512) :: record
    character(len=1) :: extra

    read(unit, '(A)', iostat=status) record
    if (status /= 0) error stop 'Missing gridded weather dimensions'
    read(record, *, iostat=status) n_meteo_days, ncell
    if (status /= 0) error stop 'Malformed gridded weather dimensions'
    if (ncell /= elements%kolik .or. n_meteo_days < 1) error stop 'Invalid gridded weather dimensions'
    allocate(cell_rain(ncell,n_meteo_days), cell_temperature(ncell,n_meteo_days), pet_daily(ncell,n_meteo_days))
    do day = 1, n_meteo_days
      do el = 1, ncell
        read(unit, '(A)', advance='no', iostat=status) record
        if (status /= iostat_eor) error stop 'Incomplete gridded weather record'
        if (count([(record(d:d) == ',', d=1,len_trim(record))]) /= 4) error stop 'Invalid gridded weather columns'
        d = 0
        e = 0
        weather = ieee_value(0.0_rkind, ieee_quiet_nan)
        read(record, *, iostat=status) d, e, weather, extra
        if (status /= iostat_end .or. d /= day .or. e /= el) error stop 'Invalid gridded weather order'
        if (.not. all(ieee_is_finite(weather))) error stop 'Missing gridded weather value'
        if (weather(1) < 0 .or. weather(3) < 0) error stop 'Negative rain or PET'
        cell_rain(el,day) = weather(1)
        cell_temperature(el,day) = weather(2)
        pet_daily(el,day) = weather(3)
      end do
    end do
    do
      read(unit, '(A)', iostat=status) record
      if (status == iostat_end) exit
      if (status /= 0 .or. len_trim(record) /= 0) error stop 'Unexpected trailing gridded weather'
    end do
  end subroutine read_cell_weather

  subroutine invalid_forcing(line_no)

    integer(kind=ikind), intent(in) :: line_no

    write(error_unit, '(A,I0)') 'Invalid daily forcing on CSV line ', line_no
    error stop 'Check dates, missing fields and meteorological values'
  end subroutine invalid_forcing

  subroutine init_hydro(uh_run, runoff_steps, meteo_file)

    use model_config, only: discharge_only

    logical, intent(in) :: uh_run
    integer(kind=ikind), intent(in) :: runoff_steps
    character(len=*), intent(in) :: meteo_file
    integer(kind=ikind) :: el, day, ne, history_steps
    integer(kind=ikind), parameter :: uh_response_days = 355_ikind
    integer(kind=ikind) :: layer, mat
    real(kind=rkind) :: initial_theta
    logical :: routing_only

    ne = elements%kolik
    n_steps = runoff_steps
    routing_only = n_steps > 0
    if (.not. routing_only) then
      if (uh_run) then
        ! Effective rainfall at step 1, followed by a routing-only recession.
        n_meteo_days = uh_response_days
      else
        call read_meteodata_csv(meteo_file)
      end if
      n_steps = n_meteo_days * steps_per_day
    end if
    ntot_days = real(n_steps, rkind) * dt_days

    history_steps = merge(1_ikind, n_steps, discharge_only)
    allocate(Qin_result(ne,history_steps), Qout_result(ne,history_steps), Overflow_result(ne,history_steps))
    allocate(Storage_result(ne,history_steps), deltas(ne,history_steps), outlet_Q_m3s(n_steps), outlet_Q(n_steps))
    if (uh_run .or. routing_only) return

    if (.not. allocated(cell_rain)) then
      allocate(precip(n_meteo_days), G(ne), source=0.0_rkind)
      allocate(pet_daily(ne,n_meteo_days))
      allocate(Tmax(n_meteo_days), Tmin(n_meteo_days), Tmean(n_meteo_days))
      allocate(RHmax(n_meteo_days), RHmin(n_meteo_days), uz(n_meteo_days))
      precip = meteodata(1)%rainfall%data(:n_meteo_days)
      Tmax = meteodata(1)%Tmax%data(:n_meteo_days)
      Tmin = meteodata(1)%Tmin%data(:n_meteo_days)
      Tmean = 0.5_rkind * (Tmax + Tmin)
      RHmax = meteodata(1)%RHmax%data(:n_meteo_days)
      RHmin = meteodata(1)%RHmin%data(:n_meteo_days)
      uz = meteodata(1)%wind%data(:n_meteo_days)
      do day = 1, n_meteo_days
        do el = 1, ne
          pet_daily(el,day) = penman_monteith(el,day)
        end do
      end do
      allocate(cell_rain(1,n_meteo_days), cell_temperature(1,n_meteo_days))
      cell_rain(1,:) = precip
      cell_temperature(1,:) = Tmean
    end if

    allocate(soil_profiles(ne), Ssoil(ne), canopy_water(ne), snow_water(ne))
    do el = 1, ne
      mat = element_material_index(el)
      canopy_water(el) = materials(mat)%params%initial_canopy
      snow_water(el) = materials(mat)%params%initial_swe
      allocate(soil_profiles(el)%layers(size(materials(mat)%layers)))
      Ssoil(el) = 0.0_rkind
      do layer = 1, size(materials(mat)%layers)
        associate(params => materials(mat)%layers(layer))
          initial_theta = params%initial_theta
          if (initial_theta < 0.0_rkind) then
            if (.not. allocated(meteodata)) error stop 'Gridded weather requires explicit initial soil moisture'
            initial_theta = meteodata(1)%soilcontent%data(1)
          end if
          if (initial_theta > params%saturation .and. materials(mat)%params%sealed < 1.0_rkind) then
            write(error_unit, '(A,I0,A,I0)') 'Initial soil water exceeds saturation for material ', &
              materials(mat)%params%id, ', soil layer ', layer
            error stop 'Set initial_theta or adjust the initial forcing soil content'
          end if
          soil_profiles(el)%layers(layer)%water = &
            (1.0_rkind - materials(mat)%params%sealed) * params%thickness_mm * initial_theta
          Ssoil(el) = Ssoil(el) + soil_profiles(el)%layers(layer)%water
        end associate
      end do
    end do
    allocate(Ssurf(ne), Ssub(ne), Sgw(ne), source=0.0_rkind)
    do el = 1, ne
      mat = element_material_index(el)
      Ssub(el) = materials(mat)%params%initial_upper
      Sgw(el) = materials(mat)%params%initial_ground
    end do
    allocate(Pm(ne,history_steps), E_m(ne,history_steps), If_m(ne,history_steps))
    allocate(recharge(ne,history_steps), E_soil(ne,history_steps), E_surf(ne,history_steps), local_residual(ne,history_steps))
    allocate(q1(ne,history_steps), q2(ne,history_steps), q3(ne,history_steps), pc(ne,history_steps), bf(ne,history_steps))
    allocate(dSsurf(ne,history_steps), dSsoil(ne,history_steps), dSsub(ne,history_steps), &
      dSgw(ne,history_steps), total_deltaS(ne,history_steps))
    allocate(Ssurf_hist(ne,history_steps), Ssoil_hist(ne,history_steps), &
      Ssub_hist(ne,history_steps), Sgw_hist(ne,history_steps))
    allocate(canopy_hist(ne,history_steps), swe_hist(ne,history_steps), dCanopy(ne,history_steps), dSnow(ne,history_steps))
    allocate(canopy_et(ne,history_steps), snowfall(ne,history_steps), snowmelt(ne,history_steps), &
      liquid_input(ne,history_steps), throughfall(ne,history_steps))
  end subroutine init_hydro
end module hydrotools
