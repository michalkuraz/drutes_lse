program nour

  use typy
  use globals
  use hydrofnc
  use tools
  use routing
  use hydrotools
  use hydroprint
  use solver
  use material_config, only: init_materials
  use model_config, only: run_configuration, read_run_config
  use terrain_dem, only: sample_dem

  implicit none


  !==============================================================
  ! MAIN PROGRAM
  !
  ! 1. Read mesh
  ! 2. Compute mesh properties
  ! 3. Print mesh diagnostics
  ! 4. Initialize flow topology
  ! 5. Write element properties
  ! 6. Write flow graph
  ! 7. Print time configuration
  ! 8. Initialize hydrology
  ! 9. Run hydrological model
  ! 10. Print upstream-flow diagnostics
  ! 11. Write detailed water balance
  ! 12. Write routing results
  ! 13. Write storage balance
  ! 14. Write element balance
  ! 15. Print water-balance diagnostics
  ! 16. Write outlet hydrograph
  !==============================================================


  integer(kind=ikind) :: i
  integer(kind=ikind) :: t
  integer(kind=ikind) :: side
  integer(kind=ikind) :: runoff_steps

  integer(kind=ikind) :: unit
  integer(kind=ikind) :: ios
  type(run_configuration) :: config
  real(kind=rkind) :: total_catchment_area

  if (command_argument_count() /= 0) error stop 'Set model options in drutes.conf and run nour_model without arguments'
  call read_run_config(config)
  call read_routing_config()

  call read_mesh(config%mesh_file)
  if (len_trim(config%dem_file) > 0) call sample_dem(config%dem_file, nodes)
  runoff_steps = 0
  if (len_trim(config%runoff_file) /= 0) call open_runoff_input(config%runoff_file, runoff_steps)
  sealed_fraction = config%sealed_fraction
  if ((.not. config%unit_hydrograph .and. runoff_steps == 0) .or. len_trim(config%material_file) /= 0) then
    call init_materials(config%material_file)
  end if


  !==============================================================
  ! COMPUTE MESH PROPERTIES
  !==============================================================

  call compute_areas()
  total_catchment_area = sum(elements%area)

  call compute_avgalt()


  !==============================================================
  ! MESH DIAGNOSTICS
  !==============================================================

  print *, "-----------------------------------------------"
  print *, "Mesh diagnostics"
  print *, "nodes%kolik    = ", nodes%kolik
  print *, "elements%kolik = ", elements%kolik
  print *, "-----------------------------------------------"


  !--------------------------------------------------------------
  ! Print node coordinates and altitude
  !--------------------------------------------------------------

  do i = 1, nodes%kolik

    print *, "Node", i, &
             " x=", nodes%data(i,1), &
             " y=", nodes%data(i,2), &
             " z=", nodes%altitude(i)

  end do


  !--------------------------------------------------------------
  ! Print element area and average altitude
  !--------------------------------------------------------------

  print *, "-----------------------------------------------"
  print *, "Element Areas and Average Altitude"
  print *, "-----------------------------------------------"


  do i = 1, elements%kolik

    print *, "Element", i, &
             " area=", elements%area(i), &
             " avg z=", elements%avgalt(i)

  end do


  !==============================================================
  ! FLOW TOPOLOGY
  !==============================================================

  drutes_config%dimen = 2


  call init_flow_topology()


  !--------------------------------------------------------------
  ! Print graph diagnostics to terminal
  !--------------------------------------------------------------

  call print_graph_diagnostics()


  !==============================================================
  ! WRITE ELEMENT PROPERTIES CSV
  !
  ! Topology is initialized before this file is written so that
  ! elements%slope is available.
  !==============================================================

  open(newunit=unit, &
       file="element_properties.csv", &
       status="replace", &
       action="write", &
       iostat=ios)


  if (ios /= 0) then

    print *, "ERROR: cannot open element_properties.csv."
    print *, "IOSTAT = ", ios

    error stop "Could not write model outputs"

  end if


  !--------------------------------------------------------------
  ! CSV HEADER
  !--------------------------------------------------------------

  write(unit,'(A)') &
       "element,area,average_altitude,slope,material_id"


  !--------------------------------------------------------------
  ! CSV DATA
  !--------------------------------------------------------------

  do i = 1, elements%kolik

    write(unit,'(I0,",",3(ES16.8,","),I0)') &
         i, &
         elements%area(i), &
         elements%avgalt(i), &
         elements%slope(i), elements%material(i)

  end do


  close(unit)


  print *, "element_properties.csv written."
  print *, "Records written = ", elements%kolik


  !==============================================================
  ! WRITE FLOW GRAPH CSV
  !
  ! For each element and each of its three sides:
  !
  ! element
  ! side
  ! downstream element
  ! downstream slope
  ! edge width
  !==============================================================

  open(newunit=unit, &
       file="flow_graph.csv", &
       status="replace", &
       action="write", &
       iostat=ios)


  if (ios /= 0) then

    print *, "ERROR: cannot open flow_graph.csv."
    print *, "IOSTAT = ", ios

    error stop "Could not write model outputs"

  end if


  !--------------------------------------------------------------
  ! CSV HEADER
  !--------------------------------------------------------------

  write(unit,'(A)') &
       "element,side,downstream_element,slope,width,fraction,is_open_outlet"


  !--------------------------------------------------------------
  ! CSV DATA
  !--------------------------------------------------------------

  do i = 1, elements%kolik

    do side = 1, 3

      write(unit, &
           '(3(I0,","),3(ES24.16E3,","),I0)') &
           i, &
           side, &
           elements%downstream(i)%els(side), &
           elements%downstream(i)%slopes(side), &
           elements%downstream(i)%widths(side), &
           flow_share(i,side), merge(1,0,elements%outlet(i))

    end do

  end do


  close(unit)


  print *, "flow_graph.csv written."
  print *, "Records written = ", 3 * elements%kolik


  !==============================================================
  ! INITIALIZE HYDROLOGY AND PRINT TIME-STEP INFORMATION
  !==============================================================

  call init_hydro(config%unit_hydrograph, runoff_steps, config%meteo_file)

  print *, "-----------------------------------------------"
  print *, "Time configuration"
  print *, "n_steps    = ", n_steps
  print *, "dt_hours   = ", dt_hours
  print *, "dt_days    = ", dt_days
  print *, "dt_seconds = ", dt_seconds
  print *, "ntot_days  = ", ntot_days
  print *, "-----------------------------------------------"


  ! Keep the original one-hour time step. The UH run bypasses
  ! nonlinear runoff generation and injects 1 mm effective rainfall.
  call set_unit_hydrograph_mode(config%unit_hydrograph)


  !==============================================================
  ! RUN HYDROLOGICAL MODEL
  !==============================================================

  print *, "-----------------------------------------------"
  print *, "Starting hydrological simulation..."
  print *, "-----------------------------------------------"


  call compute_all()

  if (runoff_steps > 0) then
    call close_runoff_input()
    call write_routing_results()
    call write_outlet_hydrograph(total_catchment_area)
    stop
  end if

  if (config%unit_hydrograph) then
    print *, "UH experiment written to unit_hydrograph_1h.csv"
    print *, "Expected total runoff volume [m3] = ", &
      total_catchment_area / 1000.0_rkind
    print *, "Simulated outlet volume [m3] = ", sum(outlet_Q)
    print *, "Remaining routing storage [m3] = ", &
      sum(Storage_result(:,n_steps))
    stop
  end if


  print *, "-----------------------------------------------"
  print *, "Hydrological simulation completed."
  print *, "-----------------------------------------------"


  !==============================================================
  ! UPSTREAM FLOW DIAGNOSTICS
  !
  ! Current timestep is one hour, therefore every 24 steps
  ! corresponds to one simulation day.
  !==============================================================

  do t = 1, n_steps

    if (mod(t, steps_per_day) == 0) then

      call print_upstream_flows(t)

    end if

  end do


  !==============================================================
  ! WRITE DETAILED WATER BALANCE CSV
  !==============================================================

  open(newunit=unit, &
       file="water_balance_detailed.csv", &
       status="replace", &
       action="write", &
       iostat=ios)


  if (ios /= 0) then

    print *, "ERROR: cannot open water_balance_detailed.csv."
    print *, "IOSTAT = ", ios

    error stop "Could not write model outputs"

  end if


  !--------------------------------------------------------------
  ! CSV HEADER
  !--------------------------------------------------------------

  write(unit,'(A)') &
       "step,element,P,E,If,q1,q2,q3,pc,bf," // &
       "dSsurf,dSsub,dSgw,total_dS,Ssurf,Ssub,Sgw,soil_drainage,E_surface,E_soil,dSsoil,Ssoil,local_residual_mm," // &
       "canopy_storage_mm,swe_mm,change_canopy_mm,change_swe_mm,E_canopy,throughfall_mm," // &
       "snowfall_mm,snowmelt_mm,liquid_input_mm,pet_mm"


  !--------------------------------------------------------------
  ! CSV DATA
  !
  !--------------------------------------------------------------

  do t = 1, n_steps

    do i = 1, elements%kolik

      write(unit, &
           '(2(I0,","),30(ES24.16E3,","),ES24.16E3)') &
           t, &
           i, &
           Pm(i,t), &
           E_m(i,t), &
           If_m(i,t), &
           q1(i,t), &
           q2(i,t), &
           q3(i,t), &
           pc(i,t), &
           bf(i,t), &
           dSsurf(i,t), &
           dSsub(i,t), &
           dSgw(i,t), &
           total_deltaS(i,t), &
           Ssurf_hist(i,t), &
           Ssub_hist(i,t), &
           Sgw_hist(i,t), recharge(i,t), E_surf(i,t), E_soil(i,t), dSsoil(i,t), Ssoil_hist(i,t), local_residual(i,t), &
           canopy_hist(i,t), swe_hist(i,t), dCanopy(i,t), dSnow(i,t), canopy_et(i,t), throughfall(i,t), &
           snowfall(i,t), snowmelt(i,t), liquid_input(i,t), pet_daily(i,(t-1)/steps_per_day+1) * dt_days

    end do

  end do


  close(unit)


  print *, "water_balance_detailed.csv written."
  print *, "Records written = ", n_steps * elements%kolik


  call write_routing_results()


  !==============================================================
  ! WRITE STORAGE BALANCE CSV
  !==============================================================

  open(newunit=unit, &
       file="storage_balance.csv", &
       status="replace", &
       action="write", &
       iostat=ios)


  if (ios /= 0) then

    print *, "ERROR: cannot open storage_balance.csv."
    print *, "IOSTAT = ", ios

    error stop "Could not write model outputs"

  end if


  !--------------------------------------------------------------
  ! CSV HEADER
  !--------------------------------------------------------------

  write(unit,'(A)') &
       "step,element,Ssurf,Ssub,Sgw,Ssoil,canopy_storage_mm,swe_mm"


  !--------------------------------------------------------------
  ! CSV DATA
  !--------------------------------------------------------------

  do t = 1, n_steps

    do i = 1, elements%kolik

      write(unit, &
           '(2(I0,","),5(ES24.16E3,","),ES24.16E3)') &
           t, &
           i, &
           Ssurf_hist(i,t), &
           Ssub_hist(i,t), &
           Sgw_hist(i,t), Ssoil_hist(i,t), canopy_hist(i,t), swe_hist(i,t)

    end do

  end do


  close(unit)


  print *, "storage_balance.csv written."
  print *, "Records written = ", n_steps * elements%kolik


  !==============================================================
  ! WRITE ELEMENT BALANCE
  !==============================================================

  call export_element_balance("element_balance.csv")


  print *, "element_balance.csv written."


  !==============================================================
  ! WATER BALANCE DIAGNOSTICS
  !
  ! Print once per day for the current one-hour timestep.
  !==============================================================

  do t = 1, n_steps

    if (mod(t, steps_per_day) == 0) then

      call print_water_balance(t)

    end if

  end do


  call write_outlet_hydrograph(total_catchment_area)


  !==============================================================
  ! FINAL MESSAGE
  !==============================================================

  print *, "-----------------------------------------------"
  print *, "Model run completed successfully."
  print *, "-----------------------------------------------"

  print *, "Time step [hours]  = ", dt_hours
  print *, "Number of steps    = ", n_steps
  print *, "Number of elements = ", elements%kolik

  print *, "-----------------------------------------------"
  print *, "Results saved to:"
  print *, "  element_properties.csv"
  print *, "  flow_graph.csv"
  print *, "  water_balance_detailed.csv"
  print *, "  routing_results.csv"
  print *, "  outlet_hydrograph.csv"
  print *, "  storage_balance.csv"
  print *, "  element_balance.csv"
  if (configured_materials) print *, "  soil_layer_balance.csv"
  print *, "-----------------------------------------------"


end program nour
