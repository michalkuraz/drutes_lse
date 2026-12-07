# Synthetic Šumava-inspired headwaters comparison

The idealized basin covers 25 × 24 km in UTM zone 33N (EPSG:32633). Elevations, stream positions and weather are synthetic. Each mHM raster cell corresponds to one 1 km² Gmsh quadrilateral. IDs increase eastward from the northwest corner. Element 13 is the northern outlet at E 407500 m, N 5429500 m. All 600 cells contribute to it.

## Terrain and weather

The southern six rows have a mean slope of 11.33%. The lower 18 rows average 0.50%. The terrain figure shows selected drainage links and the elevation range across each row. The weather figure shows daily zonal means for June and July 2001. Four storms have enhanced mountain rainfall. Both models distribute daily rainfall and PET uniformly across the 24 model hours. Temperature is held at the daily mean.

## Reproducible inputs

- The drutes directory contains the quadrilateral mesh, explicit downstream network, cell-specific weather and material configuration. Use the updated workspace sources.
- The mhm directory contains mHM v6 namelists, meteorological NetCDF files, terrain, D8 drainage and soil and land-cover tables. The effective.nc file uses the native MPR restart layout to prescribe the same effective parameters used by DRUtES.
- To regenerate both input sets and figures, run prepare.py with the root of the local mHM v6 checkout as its argument. Dependencies are NumPy, Matplotlib, netCDF4 and either pyproj or PROJ's cs2cs. The random seed is 907.

## Outlet comparison

Both models use hourly hydrology, 200 and 800 mm soil layers, a common drainage network, and adaptive Muskingum routing with 1 m/s celerity. Soil starts at half field capacity (30 and 120 mm). Both start with 15 mm snow water equivalent, 10 mm upper storage and 75 mm groundwater to match the local mHM initialization. The basin-wide June snowpack is an imposed experimental condition. Routing and canopy stores start empty.

Compare all 1,464 hourly mean discharges at the northern outlet. Align elapsed hours and outlet coordinates before comparing maximum absolute difference, peak discharge and timing, and integrated volume (hourly discharge × 3,600 s). A proposed numerical agreement criterion is an absolute difference at each hour of at most 1e-8 m³/s + 1e-9 × absolute reference discharge. Report actual discrepancies alongside this criterion.

The generator reads back both weather formats and compares every cell and day. The full mHM/mRM run matched the original DRUtES outlet series within the stated tolerance for all 1,464 hourly means. The largest absolute difference was 2.13 × 10⁻¹⁴ m³/s. Both peaked at 63.2646874575 m³/s for the hour ending 24 July 2001 at 06:00. The hourly records and metrics are in `comparison/`.

`plot_catchment.py` plots the watershed and quadrilateral grid from the simulation files. It checks mesh cell centres and elevations against the mHM raster and verifies contributing area against the routed network.

The `sumava-linux.tgz` server archive includes the Linux executables, both sets of inputs, source snapshots, rebuild scripts, figures and reference results. Its README gives extraction and run commands.
