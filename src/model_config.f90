module model_config
  use typy, only: ikind, rkind
  use readtools, only: next_conf_record, require_conf_record, conf_error
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: run_configuration, read_run_config
  logical, protected, public :: discharge_only = .false.
  integer(kind=ikind), dimension(:), allocatable, protected, public :: profile_elements

  character(len=*), parameter :: global_file = 'drutes.conf/global.conf'
  character(len=*), parameter :: terrain_file = 'drutes.conf/terrain.conf'
  character(len=*), parameter :: default_materials = 'drutes.conf/materials.conf'

  type :: run_configuration
    character(len=4096) :: mesh_file = 'mesh.txt', meteo_file = 'meteo.csv'
    character(len=4096) :: material_file = '', runoff_file = '', dem_file = ''
    real(kind=rkind) :: sealed_fraction = 0.0_rkind
    logical :: unit_hydrograph = .false.
  end type run_configuration

contains

  subroutine read_output_config()
    character(len=*), parameter :: path = 'drutes.conf/output.conf'
    character(len=4096) :: line
    integer(kind=ikind) :: unit, status, line_number, element
    logical :: exists

    discharge_only = .false.
    inquire(file=path, exist=exists)
    if (.not. exists) return
    line_number = 0
    open(newunit=unit, file=path, status='old', action='read')
    call require_conf_record(unit, path, line_number, line, 'output mode')
    select case (line)
    case ('profiles_daily')
      discharge_only = .true.
      if (allocated(profile_elements)) deallocate(profile_elements)
      allocate(profile_elements(0))
      do
        call next_conf_record(unit, line, line_number, status)
        if (status == iostat_end) exit
        if (status /= iostat_eor .or. verify(trim(adjustl(line)), '0123456789') /= 0) &
          call conf_error(path, line_number, 'expected a positive closure-profile element ID')
        read(line,*,iostat=status) element
        if (status /= 0) call conf_error(path, line_number, 'invalid profile element')
        if (element < 1 .or. any(profile_elements == element)) call conf_error(path, line_number, 'invalid or duplicate profile')
        profile_elements = [profile_elements, element]
      end do
      if (size(profile_elements) == 0) call conf_error(path, line_number, 'at least one closure profile is required')
      close(unit)
      return
    case ('detailed')
      discharge_only = .false.
    case default
      call conf_error(path, line_number, "output mode must be 'profiles_daily' or 'detailed'")
    end select
    call next_conf_record(unit, line, line_number, status)
    if (status /= iostat_end) call conf_error(path, line_number, 'unexpected extra output setting')
    close(unit)
  end subroutine read_output_config

  subroutine read_terrain_config(dem_file)

    character(len=*), intent(out) :: dem_file
    character(len=4096) :: line
    character(len=512) :: message
    integer(kind=ikind) :: unit, status, line_number
    logical :: exists

    dem_file = ''
    line_number = 0
    inquire(file=terrain_file, exist=exists, iostat=status, iomsg=message)
    if (status /= 0) call conf_error(terrain_file, line_number, message)
    if (.not. exists) return
    open(newunit=unit, file=terrain_file, status='old', action='read', iostat=status, iomsg=message)
    if (status /= 0) call conf_error(terrain_file, line_number, message)
    call require_conf_record(unit, terrain_file, line_number, line, 'elevation source')
    select case (line)
    case ('mesh_z')
      continue
    case ('dem')
      call require_conf_record(unit, terrain_file, line_number, dem_file, 'DEM file path')
    case default
      call conf_error(terrain_file, line_number, "elevation source must be 'mesh_z' or 'dem'")
    end select
    call next_conf_record(unit, line, line_number, status)
    if (status /= iostat_end) call conf_error(terrain_file, line_number, 'unexpected extra terrain setting')
    close(unit)
  end subroutine

  subroutine read_run_config(config)

    type(run_configuration), intent(out) :: config
    character(len=4096) :: line
    character(len=512) :: message
    character(len=16) :: mode
    integer(kind=ikind) :: unit, status, line_number
    logical :: exists

    config = run_configuration()
    call read_output_config()
    call read_terrain_config(config%dem_file)
    line_number = 0
    inquire(file=global_file, exist=exists, iostat=status, iomsg=message)
    if (status /= 0) call conf_error(global_file, line_number, message)
    if (.not. exists) then
      inquire(file='mesh.msh', exist=exists, iostat=status, iomsg=message)
      if (status /= 0) call conf_error('mesh.msh', line_number, message)
      if (exists) config%mesh_file = 'mesh.msh'
      inquire(file=default_materials, exist=exists, iostat=status, iomsg=message)
      if (status /= 0) call conf_error(default_materials, line_number, message)
      if (exists) config%material_file = default_materials
      return
    end if

    open(newunit=unit, file=global_file, status='old', action='read', iostat=status, iomsg=message)
    if (status /= 0) call conf_error(global_file, line_number, message)
    call require_conf_record(unit, global_file, line_number, line, 'run mode')
    select case (line)
    case ('hydrology', 'impulse', 'replay')
      mode = line
    case default
      call conf_error(global_file, line_number, "run mode must be 'hydrology', 'impulse' or 'replay'")
    end select
    call require_conf_record(unit, global_file, line_number, config%mesh_file, 'mesh file path')
    select case (mode)
    case ('hydrology')
      call require_conf_record(unit, global_file, line_number, config%meteo_file, 'meteorological CSV path')
      call require_conf_record(unit, global_file, line_number, line, 'material mode')
      select case (line)
      case ('single')
        call require_conf_record(unit, global_file, line_number, line, 'sealed fraction', 1)
        read(line, *, iostat=status) config%sealed_fraction
        if (status /= 0) call conf_error(global_file, line_number, 'invalid sealed fraction')
        if (.not. ieee_is_finite(config%sealed_fraction)) &
          call conf_error(global_file, line_number, 'sealed fraction must be finite')
        if (config%sealed_fraction < 0.0_rkind .or. config%sealed_fraction > 1.0_rkind) &
          call conf_error(global_file, line_number, 'sealed fraction must be in [0,1]')
      case ('regions')
        call require_conf_record(unit, global_file, line_number, config%material_file, 'material configuration path')
      case default
        call conf_error(global_file, line_number, "material mode must be 'single' or 'regions'")
      end select
    case ('impulse')
      config%unit_hydrograph = .true.
      call next_conf_record(unit, line, line_number, status)
      if (status == iostat_end) then
        close(unit)
        return
      end if
      if (status /= iostat_eor) call conf_error(global_file, line_number, 'invalid material configuration path')
      config%material_file = line
    case ('replay')
      call require_conf_record(unit, global_file, line_number, config%runoff_file, 'runoff CSV path')
    end select
    call next_conf_record(unit, line, line_number, status)
    if (status /= iostat_end) call conf_error(global_file, line_number, 'unexpected extra model setting')
    close(unit)
  end subroutine read_run_config
end module model_config
