module material_config
  use typy
  use globals, only: elements, materials, material_parameters, soil_layer_parameters, &
    element_material_index, configured_materials, sealed_fraction
  use readtools, only: next_conf_record, require_conf_record, conf_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit, iostat_end
  implicit none
  private
  public :: init_materials
contains

  subroutine init_materials(filename)

    character(len=*), intent(in) :: filename
    integer(kind=ikind) :: unit, status, count, layer_count, region, horizon, i, index
    integer(kind=ikind) :: line_number, snow_switch
    integer(kind=ikind) :: default_id
    type(material_parameters) :: params
    type(soil_layer_parameters) :: layer
    character(len=512) :: message
    character(len=1024) :: line

    default_id = 1
    configured_materials = len_trim(filename) > 0
    if (configured_materials) then
      line_number = 0
      open(newunit=unit, file=filename, status='old', action='read', iostat=status, iomsg=message)
      if (status /= 0) call conf_error(filename, line_number, message)
      call require_conf_record(unit, filename, line_number, line, 'material count and default ID', 2)
      read(line, *, iostat=status) count, default_id
      if (status /= 0) call conf_error(filename, line_number, 'invalid material count or default ID')
      if (count < 1 .or. default_id < 1) call invalid_config('count and default_id must be positive')
      allocate(materials(count))
      do region = 1, count
        call require_conf_record(unit, filename, line_number, line, 'material ID, layer count and sealed surface', 5)
        read(line, *, iostat=status) params%id, layer_count, params%sealed, params%surface_capacity, params%sealed_evap_coeff
        if (status /= 0) call conf_error(filename, line_number, 'invalid material ID, layer count or sealed surface')
        call require_conf_record(unit, filename, line_number, line, 'canopy parameters', 2)
        read(line, *, iostat=status) params%canopy_capacity, params%initial_canopy
        if (status /= 0) call conf_error(filename, line_number, 'invalid canopy parameters')
        call require_conf_record(unit, filename, line_number, line, 'snow parameters', 6)
        read(line, *, iostat=status) snow_switch, params%snow_threshold, params%initial_swe, &
          params%melt_dry, params%melt_max, params%melt_increment
        if (status /= 0) call conf_error(filename, line_number, 'invalid snow parameters')
        if (snow_switch < 0 .or. snow_switch > 1) call conf_error(filename, line_number, 'snow switch must be 0 or 1')
        params%snow_enabled = snow_switch == 1
        call require_conf_record(unit, filename, line_number, line, 'runoff parameters', 6, 8)
        read(line, *, iostat=status) params%fast_threshold, params%fast_rate, params%slow_rate, params%slow_power, &
          params%percolation_rate, params%baseflow_rate, params%initial_upper, params%initial_ground
        if (status == iostat_end) then
          params%initial_upper = 0.0_rkind
          params%initial_ground = 0.0_rkind
          read(line, *, iostat=status) params%fast_threshold, params%fast_rate, params%slow_rate, params%slow_power, &
            params%percolation_rate, params%baseflow_rate
        end if
        if (status /= 0) call conf_error(filename, line_number, 'invalid runoff parameters')
        if (.not. all(ieee_is_finite([params%initial_upper, params%initial_ground])) .or. &
          min(params%initial_upper, params%initial_ground) < 0) call invalid_config('invalid initial reservoir storage')
        call validate_material(params)
        if (any(materials(:region-1)%params%id == params%id)) call invalid_config('duplicate material ID')
        if (layer_count < 0 .or. (layer_count == 0 .and. params%sealed < 1.0_rkind)) then
          call invalid_config('layer_count must be positive, or zero for a fully sealed region')
        end if
        materials(region)%params = params
        allocate(materials(region)%layers(layer_count))
        do horizon = 1, layer_count
          call require_conf_record(unit, filename, line_number, line, 'soil layer parameters', 7)
          read(line, *, iostat=status) layer%thickness_mm, layer%saturation, layer%field_capacity, layer%wilt, &
            layer%exponent, layer%root_fraction, layer%initial_theta
          if (status /= 0) call conf_error(filename, line_number, 'invalid soil layer parameters')
          call validate_layer(layer)
          materials(region)%layers(horizon) = layer
        end do
        if (layer_count > 0) then
          if (abs(sum(materials(region)%layers%root_fraction) - 1.0_rkind) > 1.0e-10_rkind) then
            call invalid_config('soil layer root fractions must sum to one for each material')
          end if
        end if
      end do
      call next_conf_record(unit, line, line_number, status)
      if (status /= iostat_end) call conf_error(filename, line_number, 'unexpected extra material record')
      close(unit)
      if (.not. any(materials%params%id == default_id)) call invalid_config('default_id must name a listed material')
    else
      allocate(materials(1))
      materials(1)%params%sealed = sealed_fraction
      allocate(materials(1)%layers(1))
    end if

    allocate(element_material_index(elements%kolik))
    do i = 1, elements%kolik
      if (elements%material(i) == 0) elements%material(i) = default_id
      index = findloc(materials%params%id, elements%material(i), dim=1)
      if (index == 0) then
        write(error_unit, '(A,I0,A,I0)') 'Unknown material ', elements%material(i), ' on mesh element ', i
        error stop 'Material IDs must exist in the material configuration'
      end if
      element_material_index(i) = index
    end do
  end subroutine

  subroutine validate_material(p)

    type(material_parameters), intent(in) :: p

    if (p%id < 1) call invalid_config('material IDs must be positive')
    if (.not. all(ieee_is_finite([p%sealed, p%surface_capacity, p%sealed_evap_coeff, p%canopy_capacity, &
      p%initial_canopy, p%snow_threshold, p%initial_swe, p%melt_dry, p%melt_max, p%melt_increment, &
      p%fast_threshold, p%fast_rate, p%slow_rate, p%slow_power, p%percolation_rate, p%baseflow_rate]))) &
      call invalid_config('material parameters must be finite')
    if (p%sealed < 0 .or. p%sealed > 1 .or. p%surface_capacity < 0 .or. p%sealed_evap_coeff <= 0 .or. &
      p%canopy_capacity < 0 .or. p%initial_canopy < 0 .or. p%initial_canopy > p%canopy_capacity) &
      call invalid_config('invalid canopy or sealed-surface parameters')
    if (p%initial_swe < 0 .or. (.not. p%snow_enabled .and. p%initial_swe > 0) .or. &
      p%melt_dry < 0 .or. p%melt_max < p%melt_dry .or. p%melt_increment < 0) &
      call invalid_config('invalid snow parameters')
    if (p%fast_threshold < 0 .or. p%slow_power < 1 .or. min(p%fast_rate, p%slow_rate, &
      p%percolation_rate, p%baseflow_rate) < 0 .or. max(p%fast_rate, p%percolation_rate, p%baseflow_rate) > 1) &
      call invalid_config('invalid runoff parameters')
  end subroutine

  subroutine validate_layer(p)

    type(soil_layer_parameters), intent(in) :: p

    if (.not. all(ieee_is_finite([p%thickness_mm, p%wilt, p%field_capacity, p%saturation, &
      p%exponent, p%root_fraction, p%initial_theta]))) call invalid_config('soil parameters must be finite')
    if (p%thickness_mm <= 0 .or. p%wilt < 0 .or. p%wilt >= p%field_capacity .or. &
      p%field_capacity > p%saturation .or. p%saturation > 1 .or. p%exponent <= 0 .or. &
      p%root_fraction < 0 .or. p%root_fraction > 1) call invalid_config('invalid soil layer parameters')
    if (p%initial_theta /= -1.0_rkind .and. &
      (p%initial_theta < 0 .or. p%initial_theta > p%saturation)) call invalid_config('invalid initial_theta')
  end subroutine

  subroutine invalid_config(message)

    character(len=*), intent(in) :: message

    write(error_unit, '(A)') 'Invalid material configuration: '//message
    error stop 1
  end subroutine
end module material_config
