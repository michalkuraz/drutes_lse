
module solver
  use typy
  use globals
  use hydrotools
  use tools
  use hydrofnc
  use routing, only: route_step, unit_hydrograph_enabled
  implicit none

  ! Conceptual surface drainage parameters.
  ! IMPORTANT: These assume surface storage is in metres.
  ! Verify units before calibration.
  real(kind=rkind), parameter :: surface_threshold_m = 0.002_rkind
  real(kind=rkind), parameter :: surface_drainage_K_s = 3600.0_rkind

contains

  subroutine update_storage_odes(tstep)

    integer(kind=ikind), intent(in) :: tstep
    integer(kind=ikind) :: el

    real(kind=rkind) :: surface_available
    real(kind=rkind) :: sub_available
    real(kind=rkind) :: gw_available
    real(kind=rkind) :: requested
    real(kind=rkind) :: drainage_fraction
    real(kind=rkind) :: drainage_request

    if (dt_seconds <= 0.0_rkind) then
      error stop 'dt_seconds must be positive'
    end if

    if (surface_drainage_K_s <= 0.0_rkind) then
      error stop 'surface_drainage_K_s must be positive'
    end if

    drainage_fraction = 1.0_rkind - &
      exp(-dt_seconds / surface_drainage_K_s)

    do el = 1, elements%kolik

      ! ============================================================
      ! 1. SURFACE WATER BALANCE
      ! ============================================================

      Pm(el,tstep) = max(0.0_rkind, precip_m_step(el,tstep))

      surface_available = max(0.0_rkind, Ssurf(el)) + Pm(el,tstep)

      ! Evapotranspiration cannot exceed available surface water.
      E_m(el,tstep) = min( &
        surface_available, &
        max(0.0_rkind, evap_m_step(el,tstep)) &
      )

      surface_available = surface_available - E_m(el,tstep)

      ! Infiltration cannot exceed remaining surface water.
      If_m(el,tstep) = min( &
        surface_available, &
        max(0.0_rkind, infil_m_step(el,tstep)) &
      )

      surface_available = surface_available - If_m(el,tstep)

      ! Conceptual drainage above the retention threshold.
      drainage_request = drainage_fraction * &
        max(0.0_rkind, surface_available - surface_threshold_m)

      ! Use the larger of the original runoff request and
      ! the conceptual drainage request.
      ! Do not add them, to avoid double counting.
      q1(el,tstep) = min( &
        surface_available, &
        max( &
          max(0.0_rkind, q1_m_step(el,tstep)), &
          drainage_request &
        ) &
      )

      ! Diagnostic output for the first and final time steps.
      if (el == 1 .and. &
          (tstep == 1 .or. tstep == 8520)) then

        print *, '=========================================='
        print *, 'DRAINAGE DEBUG'
        print *, 'step = ', tstep
        print *, 'element = ', el
        print *, 'Ssurf before update = ', Ssurf(el)
        print *, 'precipitation = ', Pm(el,tstep)
        print *, 'evaporation = ', E_m(el,tstep)
        print *, 'infiltration = ', If_m(el,tstep)
        print *, 'surface_available = ', surface_available
        print *, 'drainage_fraction = ', drainage_fraction
        print *, 'drainage_request = ', drainage_request
        print *, 'original q1 request = ', q1_m_step(el,tstep)
        print *, 'actual q1 = ', q1(el,tstep)
        print *, '=========================================='

      end if

      dSsurf(el,tstep) = &
        Pm(el,tstep) - &
        E_m(el,tstep) - &
        If_m(el,tstep) - &
        q1(el,tstep)

      ! ============================================================
      ! 2. SUBSURFACE WATER BALANCE
      ! ============================================================

      sub_available = max(0.0_rkind, Ssub(el)) + If_m(el,tstep)

      q2(el,tstep) = max(0.0_rkind, q2_m_step(el,tstep))
      q3(el,tstep) = max(0.0_rkind, q3_m_step(el,tstep))
      pc(el,tstep) = max(0.0_rkind, pc_m_step(el,tstep))

      requested = &
        q2(el,tstep) + &
        q3(el,tstep) + &
        pc(el,tstep)

      ! Limit subsurface outflows to available water.
      if (requested > sub_available .and. &
          requested > 0.0_rkind) then

        q2(el,tstep) = q2(el,tstep) * sub_available / requested
        q3(el,tstep) = q3(el,tstep) * sub_available / requested
        pc(el,tstep) = pc(el,tstep) * sub_available / requested

      end if

      dSsub(el,tstep) = &
        If_m(el,tstep) - &
        q2(el,tstep) - &
        q3(el,tstep) - &
        pc(el,tstep)

      ! ============================================================
      ! 3. GROUNDWATER BALANCE
      ! ============================================================

      gw_available = max(0.0_rkind, Sgw(el)) + pc(el,tstep)

      bf(el,tstep) = min( &
        gw_available, &
        max(0.0_rkind, bf_m_step(el,tstep)) &
      )

      dSgw(el,tstep) = pc(el,tstep) - bf(el,tstep)

      ! ============================================================
      ! 4. TOTAL STORAGE CHANGE
      ! ============================================================

      total_deltaS(el,tstep) = &
        dSsurf(el,tstep) + &
        dSsub(el,tstep) + &
        dSgw(el,tstep)

      Ssurf(el) = max( &
        0.0_rkind, Ssurf(el) + dSsurf(el,tstep) &
      )

      Ssub(el) = max( &
        0.0_rkind, Ssub(el) + dSsub(el,tstep) &
      )

      Sgw(el) = max( &
        0.0_rkind, Sgw(el) + dSgw(el,tstep) &
      )

      ! ============================================================
      ! 5. STORAGE HISTORY
      ! ============================================================

      Ssurf_hist(el,tstep) = Ssurf(el)
      Ssub_hist(el,tstep)  = Ssub(el)
      Sgw_hist(el,tstep)   = Sgw(el)

      ! ============================================================
      ! 6. ELEMENT HYDROLOGICAL OUTPUT
      ! ============================================================

      elements%hydrobal(el)%ET = E_m(el,tstep)
      elements%hydrobal(el)%q1 = q1(el,tstep)
      elements%hydrobal(el)%q2 = q2(el,tstep)
      elements%hydrobal(el)%q3 = q3(el,tstep)
      elements%hydrobal(el)%pc = pc(el,tstep)
      elements%hydrobal(el)%bf = bf(el,tstep)

      elements%hydrobal(el)%storage = Ssurf(el)
      elements%hydrobal(el)%inflow = 0.0_rkind
      elements%hydrobal(el)%outflow = 0.0_rkind
      elements%hydrobal(el)%deltas = 0.0_rkind

    end do

  end subroutine update_storage_odes


  subroutine compute_all()

    integer(kind=ikind) :: t

    time = 0.0_rkind
    time_step = dt_seconds
    end_time = ntot_days * 86400.0_rkind

    call timestamps%clear(.true.)

    do t = 1, n_steps

      time = time + time_step
      call timestamps%fill(time)

      ! Unit hydrograph mode is an effective-rainfall
      ! routing experiment, not a full rainfall-runoff run.
      if (.not. unit_hydrograph_enabled()) then
        call update_storage_odes(t)
      end if

      call route_step(t)

      if (time >= end_time) exit

    end do

  end subroutine compute_all

end module solver
