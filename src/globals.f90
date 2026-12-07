! globals.f90
module globals
  use typy
  use smartarray
  implicit none

 ! ============================================================
     ! hydrobal_str
     !elements_str
     ! SIMULATION TIME CONTROL
     !ODE water balance variables, all in depth units [mm]

! ============================================================


  real(kind=rkind) :: tmp, tmp1, sim_time, start_time, end_time, time, time_step
  logical :: www

  type :: nodes_str
     real(kind=rkind), dimension(:,:), allocatable :: data
     integer(kind=ikind), dimension(:), allocatable :: edge  ! Physical curve at each Gmsh boundary node
     logical, dimension(:), allocatable :: watershed
     integer(kind=ikind) :: kolik = 0
     real(kind=rkind), dimension(:), allocatable :: altitude
  end type nodes_str

  type, public :: stream_str
    integer(kind=ikind), dimension(4) :: els = 0
    real(kind=rkind), dimension(4) :: slopes = 0.0_rkind
    real(kind=rkind), dimension(4) :: widths = 0.0_rkind
  end type stream_str

  type, public :: hydrobal_str
     real(kind=rkind) :: deltas  = 0.0_rkind
     real(kind=rkind) :: inflow  = 0.0_rkind
     real(kind=rkind) :: outflow = 0.0_rkind
     real(kind=rkind) :: ET      = 0.0_rkind
     real(kind=rkind) :: q1      = 0.0_rkind
     real(kind=rkind) :: q2      = 0.0_rkind
     real(kind=rkind) :: q3      = 0.0_rkind
     real(kind=rkind) :: pc      = 0.0_rkind
     real(kind=rkind) :: bf      = 0.0_rkind
     real(kind=rkind) :: storage = 0.0_rkind
  end type hydrobal_str

  type :: elements_str
     integer(kind=ikind) :: sides = 3
     integer(kind=ikind), dimension(:,:), allocatable :: data
     real(kind=rkind), dimension(:), allocatable :: area
     integer(kind=ikind), dimension(:), allocatable :: material
     type(hydrobal_str), dimension(:), allocatable :: hydrobal
     integer(kind=ikind) :: kolik = 0
     integer(kind=ikind), dimension(:,:), allocatable :: neighbours
     real(kind=rkind), dimension(:), allocatable :: avgalt
     real(kind=rkind), dimension(:), allocatable :: slope
     real(kind=rkind), dimension(:), allocatable :: overflow
     type(stream_str), dimension(:), allocatable :: downstream
     type(stream_str), dimension(:), allocatable :: upstream
     logical, dimension(:), allocatable :: outlet, watershed
     integer(kind=ikind), dimension(:,:), allocatable :: ndwatershed, ndoutlet
  end type elements_str

  type(nodes_str) :: nodes
  type(elements_str) :: elements

   ! ============================================================
! SIMULATION TIME CONTROL
! ============================================================

  integer(kind=ikind), parameter :: steps_per_day = 24_ikind
  integer(kind=ikind) :: n_meteo_days, n_steps
  real(kind=rkind) :: ntot_days
  real(kind=rkind), parameter :: dt_hours = 24.0_rkind / steps_per_day
  real(kind=rkind), parameter :: dt_days = 1.0_rkind / steps_per_day
  real(kind=rkind), parameter :: dt_seconds = dt_hours * 3600.0_rkind

  ! Forcing has relative day numbers and no wind measurement height.
  integer(kind=ikind), parameter :: first_day_of_year = 172_ikind
  integer(kind=ikind) :: first_forcing_day
  real(kind=rkind), parameter :: phi = 0.614_rkind, wind_height_m = 2.0_rkind
  real(kind=rkind), parameter :: alpha = 0.23_rkind, sigma = 4.903e-9_rkind, gsc = 0.0820_rkind

  ! One soil horizon, with provisional parameters for the supplied example.
  real(kind=rkind), parameter :: soil_depth_mm = 1000.0_rkind
  real(kind=rkind), parameter :: theta_wilt = 0.08_rkind, theta_fc = 0.30_rkind, theta_sat = 0.42_rkind
  real(kind=rkind), parameter :: soil_exponent = 3.0_rkind, surface_capacity_mm = 2.0_rkind
  real(kind=rkind) :: sealed_fraction = 0.0_rkind
  real(kind=rkind), parameter :: fast_threshold_mm = 20.0_rkind, fast_recession = 0.1_rkind
  real(kind=rkind), parameter :: slow_recession = 0.05_rkind, slow_exponent = 1.0_rkind
  real(kind=rkind), parameter :: percolation_fraction = 0.03_rkind, baseflow_recession = 0.02_rkind

  type :: soil_layer_parameters
    real(kind=rkind) :: thickness_mm = soil_depth_mm
    real(kind=rkind) :: wilt = theta_wilt, field_capacity = theta_fc, saturation = theta_sat
    real(kind=rkind) :: exponent = soil_exponent, root_fraction = 1.0_rkind
    real(kind=rkind) :: initial_theta = -1.0_rkind
  end type

  type :: material_parameters
    integer(kind=ikind) :: id = 1
    real(kind=rkind) :: sealed = 0.0_rkind, surface_capacity = surface_capacity_mm, sealed_evap_coeff = 1.0_rkind
    real(kind=rkind) :: canopy_capacity = 0.0_rkind, initial_canopy = 0.0_rkind
    logical :: snow_enabled = .false.
    real(kind=rkind) :: snow_threshold = 0.0_rkind, initial_swe = 0.0_rkind
    real(kind=rkind) :: melt_dry = 2.0_rkind, melt_max = 5.0_rkind, melt_increment = 0.5_rkind
    real(kind=rkind) :: initial_upper = 0.0_rkind, initial_ground = 0.0_rkind
    real(kind=rkind) :: fast_threshold = fast_threshold_mm, fast_rate = fast_recession
    real(kind=rkind) :: slow_rate = slow_recession, slow_power = slow_exponent
    real(kind=rkind) :: percolation_rate = percolation_fraction, baseflow_rate = baseflow_recession
  end type

  type :: material_region
    type(material_parameters) :: params
    type(soil_layer_parameters), dimension(:), allocatable :: layers
  end type

  type :: soil_layer_state
    real(kind=rkind) :: water = 0.0_rkind, input, drainage, evaporation, change
  end type

  type :: soil_profile_state
    type(soil_layer_state), dimension(:), allocatable :: layers
  end type

  type(material_region), dimension(:), allocatable :: materials
  type(soil_profile_state), dimension(:), allocatable :: soil_profiles
  integer(kind=ikind), dimension(:), allocatable :: element_material_index
  logical :: configured_materials = .false.
  real(kind=rkind), dimension(:), allocatable :: canopy_water, snow_water
  real(kind=rkind), dimension(:,:), allocatable :: canopy_hist, swe_hist, dCanopy, dSnow
  real(kind=rkind), dimension(:,:), allocatable :: canopy_et, snowfall, snowmelt, liquid_input, throughfall

  real(kind=rkind), dimension(:,:), allocatable :: cell_rain, cell_temperature
  real(kind=rkind), dimension(:), allocatable :: precip
  real(kind=rkind), dimension(:,:), allocatable :: qinter, qout
  real(kind=rkind), dimension(:), allocatable :: conduct, G
  real(kind=rkind), dimension(:), allocatable :: Tmax, Tmin, Tmean
  real(kind=rkind), dimension(:), allocatable :: RHmax, RHmin, uz
  real(kind=rkind), dimension(:,:), allocatable :: pet_daily

  real(kind=rkind), dimension(:,:), allocatable :: Qin_result, Qout_result
  real(kind=rkind), dimension(:,:), allocatable :: Overflow_result, Storage_result
  real(kind=rkind), dimension(:), allocatable :: outlet_Q_m3s
  real(kind=rkind), dimension(:,:), allocatable :: deltas
  real(kind=rkind), dimension(:,:), allocatable :: total_deltaS

  integer(kind=ikind), parameter :: terminal = 6

  type(smartarray_real) :: timestamps

  integer(kind=ikind), dimension(:), allocatable :: upstream_count
  integer(kind=ikind), dimension(:,:), allocatable :: upstream_list
  real(kind=rkind), dimension(:,:), allocatable :: upstream_share, flow_share

  type, public :: configuration
    character(len=1) :: run_dual
    character(len=1) :: damped_newton
    integer(kind=1) :: dimen = 2
    integer(kind=ikind) :: mesh_type
    logical :: adapt_observe
    logical :: run_from_backup
    integer(kind=ikind) :: fnc_method
    real(kind=rkind) :: fnc_discr_length
    integer(kind=ikind) :: it_method
    character(len=256) :: name
    character(len=4096) :: fullname
    logical :: rotsym = .false.
    logical :: check4mass = .false.
  end type configuration

  type(configuration), public :: drutes_config

  real(kind=rkind), dimension(:), allocatable :: storage
  real(kind=rkind), dimension(:), allocatable :: capacity
  real(kind=rkind), dimension(:), allocatable :: outlet_Q

  integer(kind=ikind), dimension(:), allocatable :: downstream
  integer(kind=ikind), dimension(:), allocatable :: flow_order

  integer(kind=ikind) :: nsteps = 0

  ! ============================================================
  ! ODE water balance variables, all in depth units [mm]
  ! ============================================================

  ! Storages [mm]
  real(kind=rkind), dimension(:), allocatable :: Ssurf, Ssoil, Ssub, Sgw

  ! Fluxes [mm/timestep]
  real(kind=rkind), dimension(:,:), allocatable :: Pm, E_m, If_m
  real(kind=rkind), dimension(:,:), allocatable :: q1, q2, q3, pc, bf

  real(kind=rkind), dimension(:,:), allocatable :: recharge, E_soil, E_surf, local_residual

  ! ODE increments [mm/timestep]
  real(kind=rkind), dimension(:,:), allocatable :: dSsurf, dSsoil, dSsub, dSgw

  ! Storage histories [mm]
  real(kind=rkind), dimension(:,:), allocatable :: Ssurf_hist, Ssoil_hist, Ssub_hist, Sgw_hist

  type :: meteodata_str
  type(smartarray_real) :: time
  type(smartarray_real) :: rainfall
  type(smartarray_real) :: Tmax
  type(smartarray_real) :: Tmin
  type(smartarray_real) :: wind
  type(smartarray_real) :: RHmax
  type(smartarray_real) :: RHmin
  type(smartarray_real) :: soilcontent
end type meteodata_str

type(meteodata_str), dimension(:), allocatable :: meteodata

end module globals
