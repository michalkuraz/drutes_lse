module hydrofnc
  use typy
  use globals
  implicit none
  private
  public :: penman_monteith, update_land_fluxes

  real(kind=rkind), parameter :: PI_RKIND = 4.0_rkind * atan(1.0_rkind)

contains

  !==============================================================
  ! Saturation vapor pressure [kPa]
  !==============================================================

  pure function esat(T) result(value)

    real(kind=rkind) :: value
    real(kind=rkind), intent(in) :: T

    value = 0.6108_rkind * exp(17.27_rkind * T / (T + 237.3_rkind))
  end function esat


  !==============================================================
  ! Slope of saturation vapor pressure curve [kPa/degC]
  !==============================================================

  pure function slope_vp(T) result(value)

    real(kind=rkind) :: value
    real(kind=rkind), intent(in) :: T

    value = 4098.0_rkind * esat(T) / ((T + 237.3_rkind)**2)
  end function slope_vp


  !==============================================================
  ! Psychrometric constant [kPa/degC]
  !==============================================================

  pure function psychro_const(z_elev) result(value)

    real(kind=rkind) :: value
    real(kind=rkind), intent(in) :: z_elev
    real(kind=rkind) :: P

    P = 101.3_rkind * ((293.0_rkind - 0.0065_rkind * z_elev) / 293.0_rkind)**5.26_rkind
    value = 0.000665_rkind * P
  end function psychro_const


  !==============================================================
  ! Convert measured wind speed to wind speed at 2 m [m/s]
  !==============================================================

  pure function wind2m(uz_meas, z_meas) result(value)

    real(kind=rkind) :: value
    real(kind=rkind), intent(in) :: uz_meas, z_meas

    value = uz_meas * 4.87_rkind / log(67.8_rkind * z_meas - 5.42_rkind)
  end function wind2m


  !==============================================================
  ! Extraterrestrial radiation Ra [MJ m-2 day-1]
  !==============================================================

  pure function Ra_daily(phi_loc, jday) result(value)

    real(kind=rkind) :: value
    real(kind=rkind), intent(in) :: phi_loc
    integer(kind=ikind), intent(in) :: jday
    real(kind=rkind) :: dr, delta, ws

    dr = 1.0_rkind + 0.033_rkind * cos(2.0_rkind * PI_RKIND * real(jday, rkind) / 365.0_rkind)

    delta = 0.409_rkind * sin(2.0_rkind * PI_RKIND * real(jday, rkind) / 365.0_rkind - 1.39_rkind)

    ws = acos(max(-1.0_rkind, min(1.0_rkind, -tan(phi_loc) * tan(delta))))

    value = (24.0_rkind * 60.0_rkind / PI_RKIND) * gsc * dr * &
               (ws * sin(phi_loc) * sin(delta) + &
                cos(phi_loc) * cos(delta) * sin(ws))
  end function Ra_daily


  !==============================================================
  ! Net longwave radiation Rnl [MJ m-2 day-1]
  !==============================================================

  pure function Rnl_daily(TmaxK, TminK, ea, Rs, Rso) result(value)

    real(kind=rkind) :: value
    real(kind=rkind), intent(in) :: TmaxK, TminK, ea, Rs, Rso
    real(kind=rkind) :: tmp, ratio

    tmp = 0.5_rkind * (TmaxK**4 + TminK**4)

    if (Rso > 0.0_rkind) then
      ratio = max(0.3_rkind, min(Rs / Rso, 1.0_rkind))
    else
      ratio = 0.3_rkind
    end if

    value = sigma * tmp * &
                (0.34_rkind - 0.14_rkind * sqrt(max(ea, 0.0_rkind))) * &
                (1.35_rkind * ratio - 0.35_rkind)
  end function Rnl_daily


  !==============================================================
  ! Penman-Monteith reference evapotranspiration ETo [mm/day]
  !==============================================================

  function penman_monteith(element, day) result(value)

    real(kind=rkind) :: value
    integer(kind=ikind), intent(in) :: element, day

    integer(kind=ikind) :: jday
    real(kind=rkind) :: es_Tmax, es_Tmin, es, ea
    real(kind=rkind) :: delta, gamma, u2, Ra, Rs, Rso
    real(kind=rkind) :: Rns, Rnl, Rn, G0
    real(kind=rkind) :: L1, L2, L3, L4, elevation
    real(kind=rkind), parameter :: radiation_coefficient = 0.16_rkind  ! Inland station

    jday = 1_ikind + modulo(first_day_of_year + first_forcing_day + day - 3_ikind, 365_ikind)
    elevation = elements%avgalt(element)

    es_Tmax = esat(Tmax(day))
    es_Tmin = esat(Tmin(day))
    es      = 0.5_rkind * (es_Tmax + es_Tmin)

    ea = (es_Tmin * RHmax(day) + &
          es_Tmax * RHmin(day)) / 200.0_rkind

    delta = slope_vp(Tmean(day))
    gamma = psychro_const(elevation)
    u2    = wind2m(uz(day), wind_height_m)

    Ra = Ra_daily(phi, jday)

    Rso = (0.75_rkind + 2.0e-5_rkind * elevation) * Ra
    ! FAO-56 Eq. 50 estimates daily solar radiation when it is unmeasured.
    Rs = min(Rso, radiation_coefficient * sqrt(Tmax(day) - Tmin(day)) * Ra)

    Rns = (1.0_rkind - alpha) * Rs

    Rnl = Rnl_daily(Tmax(day) + 273.15_rkind, &
                    Tmin(day) + 273.15_rkind, &
                    ea, Rs, Rso)

    Rn = Rns - Rnl
    G0 = G(element)

    L1 = 0.408_rkind * delta * (Rn - G0)

    L2 = gamma * (900.0_rkind / (Tmean(day) + 273.0_rkind)) * &
         u2 * (es - ea)

    L3 = L1 + L2
    L4 = delta + gamma * (1.0_rkind + 0.34_rkind * u2)

    if (L4 > 0.0_rkind) then
      value = max(L3 / L4, 0.0_rkind)
    else
      value = 0.0_rkind
    end if
  end function penman_monteith


  ! Land-process equations follow mHM canopy interception, snow, soil moisture and runoff.
  subroutine update_land_fluxes(el, step, day)

    integer(kind=ikind), intent(in) :: el, step, day
    real(kind=rkind) :: pet
    integer(kind=ikind) :: mat

    mat = element_material_index(el)
    pet = pet_daily(el, day) * dt_days
    call canopy_snow_fluxes()
    call surface_soil_fluxes()
    call reservoir_fluxes()

  contains

    ! mHM applies interception before separating throughfall into rain and snow.

    subroutine canopy_snow_fluxes()

      real(kind=rkind) :: water, degree_factor

      associate(p => materials(mat)%params, &
                precipitation => Pm(el,step), &
                temperature => cell_temperature(min(el,size(cell_temperature,1,kind=ikind)),day), &
                canopy => canopy_water(el), &
                swe => snow_water(el), &
                ecanopy => canopy_et(el,step), &
                through => throughfall(el,step), &
                snow => snowfall(el,step), &
                melt => snowmelt(el,step), &
                effective => liquid_input(el,step))
        water = canopy + precipitation
        through = max(0.0_rkind, water - p%canopy_capacity)
        canopy = min(p%canopy_capacity, water)
        ecanopy = 0.0_rkind
        if (p%canopy_capacity > epsilon(1.0_rkind)) then
          ecanopy = min(canopy, pet * (canopy / p%canopy_capacity)**(2.0_rkind/3.0_rkind))
        end if
        canopy = canopy - ecanopy

        snow = 0.0_rkind
        melt = 0.0_rkind
        effective = through
        if (.not. p%snow_enabled) return
        if (temperature <= p%snow_threshold) then
          snow = through
          swe = swe + snow
          effective = 0.0_rkind
        else if (swe > 0.0_rkind) then
          degree_factor = min(p%melt_max * dt_days, p%melt_dry * dt_days + p%melt_increment * precipitation)
          melt = min(swe, degree_factor * (temperature - p%snow_threshold))
          swe = swe - melt
          effective = effective + melt
        end if
      end associate
    end subroutine canopy_snow_fluxes

    ! Storages and fluxes are whole-cell equivalent depths in mm.

    subroutine surface_soil_fluxes()

      real(kind=rkind) :: capacity_sealed, pervious, sat, wilt, fc, retained, stress, old_storage, remaining_pet
      integer(kind=ikind) :: h

      associate(p => materials(mat)%params, &
                layers => materials(mat)%layers, &
                rain => liquid_input(el,step), &
                ecanopy => canopy_et(el,step), &
                surface => Ssurf(el), &
                soil => soil_profiles(el)%layers, &
                direct => q1(el,step), &
                infiltration => If_m(el,step), &
                drainage => recharge(el,step), &
                esurf => E_surf(el,step), &
                esoil => E_soil(el,step))
        capacity_sealed = p%sealed * p%surface_capacity
        surface = surface + p%sealed * rain
        direct = max(0.0_rkind, surface - capacity_sealed)
        surface = min(surface, capacity_sealed)
        esurf = 0.0_rkind
        if (capacity_sealed > 0.0_rkind) then
          esurf = min(surface, p%sealed * max(0.0_rkind, pet / p%sealed_evap_coeff - ecanopy) * (surface / capacity_sealed))
        end if
        surface = surface - esurf

        pervious = 1.0_rkind - p%sealed
        infiltration = pervious * rain
        drainage = 0.0_rkind
        esoil = 0.0_rkind
        remaining_pet = pervious * max(0.0_rkind, pet - ecanopy)
        drainage = infiltration
        do h = 1, size(layers)
          associate(state => soil(h), layer => layers(h))
            old_storage = state%water
            state%input = drainage
            state%evaporation = 0.0_rkind
            if (pervious > 0.0_rkind) then
              sat = pervious * layer%thickness_mm * layer%saturation
              wilt = pervious * layer%thickness_mm * layer%wilt
              fc = pervious * layer%thickness_mm * layer%field_capacity
              retained = min(sat - old_storage, drainage * (1.0_rkind - (old_storage / sat)**layer%exponent))
              drainage = drainage - retained
              state%water = min(sat, old_storage + retained)
              stress = max(0.0_rkind, min(1.0_rkind, (state%water - wilt) / (fc - wilt)))
              state%evaporation = min(state%water, remaining_pet * layer%root_fraction * stress)
              state%water = state%water - state%evaporation
              remaining_pet = max(0.0_rkind, remaining_pet - state%evaporation)
              esoil = esoil + state%evaporation
            end if
            state%drainage = drainage
            state%change = state%water - old_storage
          end associate
        end do
      end associate
    end subroutine surface_soil_fluxes

    ! One-hour recession coefficients. The threshold applies to depth
    ! on the pervious area; the stores and reported fluxes use whole-cell depth.

    subroutine reservoir_fluxes()

      real(kind=rkind) :: pervious

      associate(p => materials(mat)%params, &
                drainage => recharge(el,step), &
                upper => Ssub(el), &
                ground => Sgw(el), &
                fast => q2(el,step), &
                slow => q3(el,step), &
                percolation => pc(el,step), &
                baseflow => bf(el,step))
        pervious = 1.0_rkind - p%sealed
        upper = upper + drainage
        fast = min(upper, p%fast_rate * max(0.0_rkind, upper - pervious * p%fast_threshold))
        upper = upper - fast
        slow = 0.0_rkind
        if (pervious > 0.0_rkind) slow = min(upper, p%slow_rate * upper * (upper / pervious)**(p%slow_power - 1))
        upper = upper - slow
        percolation = min(upper, p%percolation_rate * upper)
        upper = upper - percolation
        ground = ground + percolation
        baseflow = min(ground, p%baseflow_rate * ground)
        ground = ground - baseflow
      end associate
    end subroutine reservoir_fluxes
  end subroutine update_land_fluxes

end module hydrofnc
