module solver
  use typy
  use globals
  use model_config, only: discharge_only
  use hydrofnc, only: update_land_fluxes
  use routing, only: route_step, unit_hydrograph_enabled, external_runoff_enabled
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: compute_all, update_storage_odes

contains

  subroutine update_storage_odes(tstep, slot, layer_unit)

    integer(kind=ikind), intent(in) :: tstep, slot
    integer(kind=ikind), intent(in) :: layer_unit
    integer(kind=ikind) :: el, day
    integer(kind=ikind) :: h
    real(kind=rkind) :: old_surface, old_soil, old_upper, old_ground, old_canopy, old_snow, residual, scale

    day = (tstep - 1) / steps_per_day + 1
    do el = 1, elements%kolik
      old_surface = Ssurf(el)
      old_soil = Ssoil(el)
      old_upper = Ssub(el)
      old_ground = Sgw(el)
      old_canopy = canopy_water(el)
      old_snow = snow_water(el)

      Pm(el,slot) = cell_rain(min(el,size(cell_rain,1,kind=ikind)),day) * dt_days
      call update_land_fluxes(el, slot, day)
      associate(layers => soil_profiles(el)%layers)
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
      E_m(el,slot) = canopy_et(el,slot) + E_surf(el,slot) + E_soil(el,slot)

      dSsurf(el,slot) = Ssurf(el) - old_surface
      dSsoil(el,slot) = Ssoil(el) - old_soil
      dSsub(el,slot) = Ssub(el) - old_upper
      dSgw(el,slot) = Sgw(el) - old_ground
      dCanopy(el,slot) = canopy_water(el) - old_canopy
      dSnow(el,slot) = snow_water(el) - old_snow
      total_deltaS(el,slot) = dSsurf(el,slot) + dSsoil(el,slot) + dSsub(el,slot) + dSgw(el,slot) + &
        dCanopy(el,slot) + dSnow(el,slot)
      local_residual(el,slot) = Pm(el,slot) - E_m(el,slot) - q1(el,slot) - q2(el,slot) - &
        q3(el,slot) - bf(el,slot) - total_deltaS(el,slot)
      scale = max(1.0_rkind, old_surface + old_soil + old_upper + old_ground + old_canopy + old_snow + Pm(el,slot))
      if (.not. ieee_is_finite(local_residual(el,slot)) .or. abs(local_residual(el,slot)) > 1.0e-11_rkind * scale) then
        write(*,*) 'Local water balance failure at element, step:', el, tstep
        error stop 'Local water balance did not close'
      end if

      Ssurf_hist(el,slot) = Ssurf(el)
      Ssoil_hist(el,slot) = Ssoil(el)
      Ssub_hist(el,slot) = Ssub(el)
      Sgw_hist(el,slot) = Sgw(el)
      canopy_hist(el,slot) = canopy_water(el)
      swe_hist(el,slot) = snow_water(el)

      elements%hydrobal(el)%ET = E_m(el,slot)
      elements%hydrobal(el)%q1 = q1(el,slot)
      elements%hydrobal(el)%q2 = q2(el,slot)
      elements%hydrobal(el)%q3 = q3(el,slot)
      elements%hydrobal(el)%pc = pc(el,slot)
      elements%hydrobal(el)%bf = bf(el,slot)
      elements%hydrobal(el)%storage = Ssurf(el) + Ssoil(el) + Ssub(el) + Sgw(el) + canopy_water(el) + snow_water(el)
    end do
  end subroutine update_storage_odes

  subroutine compute_all()
    use printtools, only: start_solve_log, report_solve_progress
    use discharge_output, only: open_discharge_output, record_discharge, close_discharge_output

    integer(kind=ikind) :: t
    integer(kind=ikind) :: layer_unit, status, slot
    logical :: run_hydrology

    time = 0.0_rkind
    time_step = dt_seconds
    end_time = ntot_days * 86400.0_rkind
    call timestamps%clear(.true.)
    run_hydrology = .not. (unit_hydrograph_enabled() .or. external_runoff_enabled())
    layer_unit = 0
    if (configured_materials .and. run_hydrology .and. .not. discharge_only) then
      open(newunit=layer_unit, file='soil_layer_balance.csv', status='replace', action='write', iostat=status)
      if (status /= 0) error stop 'Cannot open soil layer balance CSV'
      write(layer_unit,'(A)') 'step,element,material_id,layer,input_mm,drainage_mm,evap_mm,storage_mm,change_mm,residual_mm'
    end if
    if (discharge_only) call open_discharge_output()
    call start_solve_log()
    do t = 1, n_steps
      time = real(t, rkind) * time_step
      call timestamps%fill(time)
      slot = merge(1_ikind, t, discharge_only)
      if (run_hydrology) call update_storage_odes(t, slot, layer_unit)
      call route_step(t)
      if (discharge_only) call record_discharge(t)
      call report_solve_progress(t)
    end do
    if (discharge_only) call close_discharge_output()
    if (layer_unit /= 0) close(layer_unit)
  end subroutine compute_all
end module solver
