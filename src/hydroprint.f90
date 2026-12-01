module hydroprint
  use typy
  use globals
  use hydrotools
  use tools
  use hydrofnc
  use solver
  use routing
  implicit none

contains

  subroutine write_routing_results()

    integer(kind=ikind) :: el, step
    integer(kind=ikind) :: unit, status
    real(kind=rkind) :: node_discharge

    open(newunit=unit, file='routing_results.csv', status='replace', action='write', iostat=status)
    if (status /= 0) error stop 'Cannot write routing_results.csv'
    write(unit,'(A)') 'step,element,Qin_m3,Qout_m3,LocalRunoff_mm,RoutingStorage_m3,RoutingResidual_m3,NodeDischarge_m3s'
    do step = 1, n_steps
      do el = 1, elements%kolik
        node_discharge = (Qin_result(el,step) + Overflow_result(el,step)*elements%area(el)/1000.0_rkind) / dt_seconds
        write(unit,'(2(I0,","),5(ES24.16E3,","),ES24.16E3)') step, el, Qin_result(el,step), Qout_result(el,step), &
          Overflow_result(el,step), Storage_result(el,step), deltas(el,step), node_discharge
      end do
    end do
    close(unit)
    print *, 'routing_results.csv written.'
  end subroutine write_routing_results

  subroutine write_outlet_hydrograph(catchment_area)

    real(kind=rkind), intent(in) :: catchment_area
    integer(kind=ikind) :: step
    integer(kind=ikind) :: unit, status

    open(newunit=unit, file='outlet_hydrograph.csv', status='replace', action='write', iostat=status)
    if (status /= 0) error stop 'Cannot write outlet_hydrograph.csv'
    write(unit,'(A)') 'step,time_hours,time_days,outlet_depth_mm,outlet_Q_m3s,outlet_volume_m3'
    do step = 1, n_steps
      write(unit,'(I0,",",4(ES24.16E3,","),ES24.16E3)') step, real(step,rkind)*dt_hours, real(step,rkind)*dt_days, &
        outlet_Q(step)*1000.0_rkind/catchment_area, outlet_Q_m3s(step), outlet_Q(step)
    end do
    close(unit)
    print *, 'outlet_hydrograph.csv written.'
  end subroutine write_outlet_hydrograph

  subroutine print_upstream_flows(tstep)

    integer(kind=ikind), intent(in) :: tstep
    integer(kind=ikind) :: nel, e, k
    real(kind=rkind) :: Qin_from_up

    nel = elements%kolik

    if (.not. allocated(Qin_result)) return
    if (.not. allocated(Qout_result)) return
    if (.not. allocated(upstream_count)) return

    print *, "---------------------------------------------------------------"
    print *, " Time step = ", tstep
    print *, " el | n_up | Qin_from_up    Qin(field)     Qout_elem"
    print *, "---------------------------------------------------------------"

    do e = 1, nel
      Qin_from_up = 0.0_rkind

      do k = 1, upstream_count(e)
        Qin_from_up = Qin_from_up + upstream_share(e,k) * Qout_result(upstream_list(e,k), tstep)
      end do

      print *, e, upstream_count(e), Qin_from_up, Qin_result(e,tstep), Qout_result(e,tstep)
    end do
  end subroutine print_upstream_flows


  subroutine print_graph_diagnostics()

    integer(kind=ikind) :: el, i, nb, side
    real(kind=rkind) :: width, slope, nalt

    print *, "--------------------------------------------------------------------------"
    print *, " el   nb   dir      z_el        z_nb        slope        edge_width"
    print *, "--------------------------------------------------------------------------"

    do el = 1, elements%kolik
      do i = 1, 3
        nb = elements%downstream(el)%els(i)

        if (nb > 0) then
          width = elements%downstream(el)%widths(i)
          slope = elements%downstream(el)%slopes(i)
          nalt  = elements%avgalt(nb)
          print *, el, nb, "down", elements%avgalt(el), nalt, slope, width
        end if

      end do
      do i = 1, upstream_count(el)
        nb = upstream_list(el,i)
        side = findloc(elements%downstream(nb)%els, el, dim=1, kind=ikind)
        width = elements%downstream(nb)%widths(side)
        slope = elements%downstream(nb)%slopes(side)
        print *, el, nb, "up", elements%avgalt(el), elements%avgalt(nb), slope, width
      end do
    end do

    print *, "--------------------------------------------------------------------------"
  end subroutine print_graph_diagnostics


  subroutine print_water_balance(tstep)

    integer(kind=ikind), intent(in) :: tstep
    integer(kind=ikind) :: i

    print *
    print *, "================================================================================================="
    write(*,'(A,I6)') "WATER BALANCE AT TIME STEP = ", tstep
    print *, "================================================================================================="
    print *, "Elem        P          E          If         q1         q2         q3         pc         bf" // &
         "       dSsurf      dSsub       dSgw       total_dS    Ssurf      Ssub       Sgw       dSsoil     Ssoil      residual" // &
         "     dCanopy       dSnow"
    print *, "================================================================================================="

    do i = 1, elements%kolik
      print*,  i, &
        Pm(i,tstep), E_m(i,tstep), If_m(i,tstep), &
        q1(i,tstep), q2(i,tstep), q3(i,tstep), pc(i,tstep), bf(i,tstep), &
        dSsurf(i,tstep), dSsub(i,tstep), dSgw(i,tstep), total_deltaS(i,tstep), &
        Ssurf_hist(i,tstep), Ssub_hist(i,tstep), Sgw_hist(i,tstep), &
        dSsoil(i,tstep), Ssoil_hist(i,tstep), local_residual(i,tstep), dCanopy(i,tstep), dSnow(i,tstep)
    end do

    print *, "================================================================================================="
  end subroutine print_water_balance


  subroutine export_element_balance(filename)

    character(len=*), intent(in) :: filename
    integer(kind=ikind) :: i, t
    integer(kind=ikind) :: unit, ios

    open(newunit=unit, file=filename, status="replace", action="write", iostat=ios)

    if (ios /= 0) error stop 'Cannot open element balance CSV'

    write(unit,'(A)') "step,element,area,z_avg,downstream,P,E,If,q1,q2,q3,pc,bf," // &
      "dSsurf,dSsub,dSgw,total_dS,Ssurf,Ssub,Sgw,Qin,Qout,Overflow,Storage,deltas," // &
      "soil_drainage,E_surface,E_soil,dSsoil,Ssoil,local_residual_mm,canopy_storage_mm,swe_mm,change_canopy_mm,change_swe_mm"

    do t = 1, n_steps
      do i = 1, elements%kolik
        write(unit,'(2(I0,","),2(ES24.16E3,","),I0,",",29(ES24.16E3,","),ES24.16E3)') &
          t, i, elements%area(i), elements%avgalt(i), downstream(i), &
          Pm(i,t), E_m(i,t), If_m(i,t), q1(i,t), q2(i,t), q3(i,t), pc(i,t), bf(i,t), &
          dSsurf(i,t), dSsub(i,t), dSgw(i,t), total_deltaS(i,t), &
          Ssurf_hist(i,t), Ssub_hist(i,t), Sgw_hist(i,t), &
          Qin_result(i,t), Qout_result(i,t), Overflow_result(i,t), Storage_result(i,t), deltas(i,t), &
          recharge(i,t), E_surf(i,t), E_soil(i,t), dSsoil(i,t), Ssoil_hist(i,t), local_residual(i,t), &
          canopy_hist(i,t), swe_hist(i,t), dCanopy(i,t), dSnow(i,t)
      end do
    end do

    close(unit)
    print *, "Element balances saved to: ", trim(filename)
  end subroutine export_element_balance

end module hydroprint
