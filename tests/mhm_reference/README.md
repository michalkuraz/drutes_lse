# DRUtES and mHM process benchmarks

Five of six scenarios met the hourly equivalence tolerances on 2026-11-30. Across the four land-process runs the largest absolute difference was 1.35 × 10⁻¹³ mm in woodland soil storage. The sixth scenario exposed a routing time-step difference on short reaches.

| Scenario | Hours | Physical response checked | Max land difference (mm) | Max discharge difference (m³/s) |
| --- | ---: | --- | ---: | ---: |
| Canopy wetting and drying | 96 | The woodland canopy intercepts a 0.6 mm shower. A subsequent 12 mm rain produces throughfall, and the canopy dries during the next two days. | 3.55 × 10⁻¹⁴ | 3.18 × 10⁻²² |
| Threshold snow and rain-on-snow | 120 | At 0 °C woodland throughfall accumulates as snow. At 1 °C woodland melts while meadow stays at its threshold. Warm rain accelerates melt and the pack empties. | 1.42 × 10⁻¹⁴ | 6.78 × 10⁻²¹ |
| Soil drought and rewetting | 624 | Ten dry days, a 72 mm storm, then fifteen dry days exercise wilting-point stress, drainage through three horizons, and renewed evaporation. | 1.35 × 10⁻¹³ | 2.71 × 10⁻²⁰ |
| Sealed storm and recession | 240 | Two storms of 96 and 72 mm activate paved overflow, woodland fast and slow interflow, percolation, and groundwater recession. | 5.68 × 10⁻¹⁴ | 1.36 × 10⁻²⁰ |
| Confluence impulse | 24 | Both tributaries receive 12 mm in hour one, followed by 23 dry hours. Travel times are 1,800 s and 1,400 s. | — | 6.78 × 10⁻²¹ |
| Short reach impulse | 24 | Same pulse and graph, with the first travel time reduced to 45 s. | — | **3.78 × 10⁻¹⁰** |

The short reach sets the numerical step for both tributaries. DRUtES selected 45 s and the mRM reference selected its 60 s minimum. The largest difference occurred at the outlet in hour two. The signed difference in discharge volume integrated over 24 hours was 2.06 × 10⁻¹⁶ m³ for a 0.288 m³ pulse. Running the reference recurrence again with the DRUtES 45 s step reduced the largest hourly difference across the network to 6.78 × 10⁻²⁰ m³/s.

## What was compared

DRUtES reads ordinary `.conf` files and runs its normal executable on the three triangles in the material-regions example. The benchmark materials define one meadow horizon, three woodland horizons on a 75% pervious element, and a fully paved element. Both sides start with the specified horizon water contents and zero canopy, snow, sealed-surface, reservoir, and routing stores.

The reference compiles the checkout's complete `mo_canopy_interc`, `mo_snow_accum_melt`, `mo_soil_moisture`, and `mo_runoff` modules. Each reference cell evolves its own states from the prescribed inputs. It receives the same hourly precipitation, daily mean temperature, and hourly potential evapotranspiration (PET) used by DRUtES. The DRUtES water-balance CSV includes `pet_mm` for this purpose. Soil uses the Feddes formulation. The runoff reference uses an upper-reservoir exponent of `slow_power - 1` in the mHM interface and transfers all percolation to groundwater. Sealed and pervious depths are converted to whole-element millimetres before comparison.

Each land run compares 20 quantities per element per hour, including total generated runoff, and three quantities per soil horizon (water storage, drainage and evaporation). This gives 77,760 paired land values. The routing reference uses runoff generated independently by mHM in the four coupled cases and prescribed runoff in the two impulse cases. Two unequal tributaries feed one outlet. The driver compiles the cadence table, Muskingum coefficients and link-update expressions directly from the checkout's mRM files. It supplies the three-node topology, hourly averaging and depth-to-flow conversion. Each hour compares three node discharges and the separately exported outlet record.

These results cover hourly process equivalence under matched forcing, effective parameters, and prescribed connectivity. Independent PET estimation, mHM parameter regionalization, raster-to-mesh remapping, and a full catchment run with the mHM executable remain untested.

## Reproduce

From the DRUtES repository root, with Python 3.10 or later, GNU Make, GNU Fortran, and the mHM source checkout available, run

```powershell
python -B tests/benchmark_mhm.py "D:\phd file\mHM"
```

The runner builds DRUtES and the two reference drivers in a temporary directory and writes all simulation outputs there. The report identifies the worst variable, hour, and element for each comparison. Absolute tolerances are 10⁻¹⁰ mm for land states and fluxes and 10⁻¹⁴ m³/s for discharge. The command exits with status 1 whenever a scenario exceeds tolerance, including the observed short-reach difference.

This run used GNU Fortran 12.3.0, Python 3.11.5, and mHM `6.0.0-alpha.dev0` from the local checkout at HEAD `8dddf639f065394fb79a88de925522779119aee8`. The combined SHA-256 of the six reference source files as read was `287ef75237ec643023446963c45f25c47fc2b37e6dddfeaa09f9ed104d49cec5`. The runner prints this digest on each build. Its small FORCES compatibility module supplies only numeric kinds, machine epsilon and the two-thirds constant.
