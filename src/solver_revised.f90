module solver
  use typy
  use globals
  use hydrofnc, only: canopy_snow_fluxes, surface_soil_fluxes, reservoir_fluxes
  use routing, only: route_step, unit_hydrograph_enabled, external_runoff_enabled
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

contains

  subroutine update_storage_odes(tstep, layer_unit)
    integer(kind=ikind), intent(in) :: tstep
    integer, intent(in) :: layer_unit
    integer(kind=ikind) :: el, day
    integer :: mat, h
    real(kind=rkind) :: old_surface, old_soil, old_upper, old_ground, old_canopy, old_snow, pet, residual, scale

    day = (tstep - 1) / steps_per_day + 1
    do el = 1, elements%kolik
      old_surface = Ssurf(el)
      old_soil = Ssoil(el)
      old_upper = Ssub(el)
      old_ground = Sgw(el)
      old_canopy = canopy_water(el)
      old_snow = snow_water(el)
      mat = element_material_index(el)
      pet = pet_daily(el,day) * dt_days

      Pm(el,tstep) = precip(day) * dt_days
      associate(region => materials(mat), layers => soil_profiles(el)%layers)
        call canopy_snow_fluxes(region%params, Pm(el,tstep), Tmean(day), pet, canopy_water(el), snow_water(el), &
          canopy_et(el,tstep), throughfall(el,tstep), snowfall(el,tstep), snowmelt(el,tstep), liquid_input(el,tstep))
        call surface_soil_fluxes(region%params, region%layers, liquid_input(el,tstep), pet, canopy_et(el,tstep), &
          Ssurf(el), layers, q1(el,tstep), If_m(el,tstep), recharge(el,tstep), E_surf(el,tstep), E_soil(el,tstep))
        call reservoir_fluxes(region%params, recharge(el,tstep), Ssub(el), Sgw(el), &
          q2(el,tstep), q3(el,tstep), pc(el,tstep), bf(el,tstep))
        Ssoil(el) = sum(layers%water)
        do h = 1, size(layers)
          associate(state => layers(h))
            residual = state%input - state%drainage - state%evaporation - state%change
            scale = max(1.0_rkind, state%input + state%water)
            if (.not. ieee_is_finite(residual) .or. abs(residual) > 1.0e-11_rkind * scale) then
              write(*,*) 'Soil-layer balance failure at element, step, layer:', el, tstep, h
              error stop 'Soil-layer water balance did not close'
            end if
            if (layer_unit /= 0) then
              write(layer_unit,'(4(I0,","),5(ES24.16E3,","),ES24.16E3)') &
                tstep, el, elements%material(el), h, state%input, state%drainage, state%evaporation, &
                state%water, state%change, residual
            end if
          end associate
        end do
      end associate
      E_m(el,tstep) = canopy_et(el,tstep) + E_surf(el,tstep) + E_soil(el,tstep)

      dSsurf(el,tstep) = Ssurf(el) - old_surface
      dSsoil(el,tstep) = Ssoil(el) - old_soil
      dSsub(el,tstep) = Ssub(el) - old_upper
      dSgw(el,tstep) = Sgw(el) - old_ground
      dCanopy(el,tstep) = canopy_water(el) - old_canopy
      dSnow(el,tstep) = snow_water(el) - old_snow
      total_deltaS(el,tstep) = dSsurf(el,tstep) + dSsoil(el,tstep) + dSsub(el,tstep) + dSgw(el,tstep) + &
        dCanopy(el,tstep) + dSnow(el,tstep)
      local_residual(el,tstep) = Pm(el,tstep) - E_m(el,tstep) - q1(el,tstep) - q2(el,tstep) - &
        q3(el,tstep) - bf(el,tstep) - total_deltaS(el,tstep)
      scale = max(1.0_rkind, old_surface + old_soil + old_upper + old_ground + old_canopy + old_snow + Pm(el,tstep))
      if (.not. ieee_is_finite(local_residual(el,tstep)) .or. abs(local_residual(el,tstep)) > 1.0e-11_rkind * scale) then
        write(*,*) 'Local water balance failure at element, step:', el, tstep
        error stop 'Local water balance did not close'
      end if

      Ssurf_hist(el,tstep) = Ssurf(el)
      Ssoil_hist(el,tstep) = Ssoil(el)
      Ssub_hist(el,tstep) = Ssub(el)
      Sgw_hist(el,tstep) = Sgw(el)
      canopy_hist(el,tstep) = canopy_water(el)
      swe_hist(el,tstep) = snow_water(el)

      elements%hydrobal(el)%ET = E_m(el,tstep)
      elements%hydrobal(el)%q1 = q1(el,tstep)
      elements%hydrobal(el)%q2 = q2(el,tstep)
      elements%hydrobal(el)%q3 = q3(el,tstep)
      elements%hydrobal(el)%pc = pc(el,tstep)
      elements%hydrobal(el)%bf = bf(el,tstep)
      elements%hydrobal(el)%storage = Ssurf(el) + Ssoil(el) + Ssub(el) + Sgw(el) + canopy_water(el) + snow_water(el)
    end do
  end subroutine update_storage_odes

  subroutine compute_all()
    integer(kind=ikind) :: t
    integer :: layer_unit, status
    logical :: run_hydrology

    time = 0.0_rkind
    time_step = dt_seconds
    end_time = ntot_days * 86400.0_rkind
    call timestamps%clear(.true.)
    run_hydrology = .not. (unit_hydrograph_enabled() .or. external_runoff_enabled())
    layer_unit = 0
    if (configured_materials .and. run_hydrology) then
      open(newunit=layer_unit, file='soil_layer_balance.csv', status='replace', action='write', iostat=status)
      if (status /= 0) error stop 'Cannot open soil layer balance CSV'
      write(layer_unit,'(A)') 'step,element,material_id,layer,input_mm,drainage_mm,evap_mm,storage_mm,change_mm,residual_mm'
    end if
    do t = 1, n_steps
      time = real(t, rkind) * time_step
      call timestamps%fill(time)
      if (run_hydrology) call update_storage_odes(t, layer_unit)
      call route_step(t)
    end do
    if (layer_unit /= 0) close(layer_unit)
  end subroutine compute_all
end module solver
