! Independent single-cell reference. Only forcing crosses over from the DRUtES run.
program mhm_land_reference
  use mo_kind, only: dp, i4
  use mo_canopy_interc
  use mo_snow_accum_melt
  use mo_soil_moisture
  use mo_runoff
  implicit none
  integer(kind=i4) :: layers, snow_on, hours, h, t, material
  real(kind=dp) :: sealed, capacity, evap_coeff, canopy_max, canopy, threshold, swe, dry, maximum, increment
  real(kind=dp) :: fast_threshold, kfast, kslow, power, kperc, kbase, pervious, thickness
  real(kind=dp) :: prec, temperature, pet, ecanopy, throughfall, melt, liquid, rain, snow, degree
  real(kind=dp) :: surface, esurface, direct, upper, ground, fast, slow, perc, base, total, recharge
  real(kind=dp), dimension(:), allocatable :: sat, fc, wilt, roots, exponent, soil, drain, aet

  read(*,*) material, layers, sealed, capacity, evap_coeff
  read(*,*) canopy_max, canopy
  read(*,*) snow_on, threshold, swe, dry, maximum, increment
  read(*,*) fast_threshold, kfast, kslow, power, kperc, kbase
  allocate(sat(layers), fc(layers), wilt(layers), roots(layers), exponent(layers), soil(layers), drain(layers), aet(layers))
  do h = 1, layers
    read(*,*) thickness, sat(h), fc(h), wilt(h), exponent(h), roots(h), soil(h)
    sat(h) = thickness * sat(h)
    fc(h) = thickness * fc(h)
    wilt(h) = thickness * wilt(h)
    soil(h) = thickness * soil(h)
  end do
  pervious = 1._dp - sealed
  surface = 0._dp
  upper = 0._dp
  ground = 0._dp
  read(*,*) hours
  do t = 1, hours
    read(*,*) prec, temperature, pet
    call canopy_interc(pet, canopy_max, prec, canopy, throughfall, ecanopy)
    liquid = throughfall
    snow = 0._dp
    melt = 0._dp
    if (snow_on == 1) call snow_accum_melt(increment, maximum/24, dry/24, prec, temperature, threshold, &
      throughfall, swe, degree, melt, liquid, rain, snow)
    call soil_moisture_direct_runoff(sealed, capacity, pet, evap_coeff, ecanopy, liquid, direct, surface, esurface)
    recharge = 0._dp
    if (layers > 0) then
      call soil_moisture_pervious(1, pet, sat, roots, fc, wilt, exponent, 0._dp, ecanopy, liquid, drain, soil, aet)
      recharge = drain(layers)
    end if
    call runoff_unsat_zone(kslow, kperc, kfast, power-1, 1._dp, recharge, fast_threshold, ground, upper, slow, fast, perc)
    call runoff_sat_zone(kbase, ground, base)
    call L1_total_runoff(sealed, fast, slow, base, direct, total)
    write(*,'(*(ES24.16E3,1X))') canopy, ecanopy, throughfall, swe, snow, melt, liquid, &
      sealed*surface, sealed*esurface, sealed*direct, pervious*sum(soil), pervious*sum(aet), pervious*recharge, &
      pervious*upper, pervious*ground, pervious*fast, pervious*slow, pervious*perc, pervious*base, total, &
      (pervious*soil(h), pervious*drain(h), pervious*aet(h), h=1,layers)
  end do
end program
