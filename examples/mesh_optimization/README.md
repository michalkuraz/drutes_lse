# Šumava hydrological mesh optimization

Extract the ZIP on a Linux server and run this command from the extracted directory.

```sh
sh initialize.sh
```

The launcher first builds DRUtES and its mesh experiment driver from the supplied Fortran sources using GNU Fortran with `-O3 -ffp-contract=off`. Each trial calls the server's `gmsh` executable to mesh the catchment. The server needs GNU Make, GNU Fortran, Gmsh with MSH 2 support, Python 3.10 or later, NumPy, SciPy, Shapely 2 and Matplotlib. The experiment runs offline. On Debian or Ubuntu systems with Shapely 2 available, the corresponding packages are `make gfortran gmsh python3-numpy python3-scipy python3-shapely python3-matplotlib`. Use a filesystem with at least 2 GB of free space. For a three-day installation check use `sh initialize.sh smoke`. Set `RUN_DIR` to a new directory to choose an output location, `PYTHON` to choose an interpreter, and `JOBS` to change the number of compilation jobs.

## What is optimized

Minimize the number of triangular **land cells** subject to four limits at **every** station. The six stations are W1, W2, E1, E2, the main confluence J and the outlet O. Defaults are a maximum hourly discharge error of 1% of the reference station peak, a peak magnitude error of 1%, a total volume error of 0.5%, and a peak timing error of one hour. All limits are inclusive. Tied peaks use the first occurrence. The tolerances are in `examples/mesh_optimization/optimize.py`.

The reference is a fresh DRUtES run on the 38,400 original 125 m quadrilaterals, for all 1,464 hours of June and July 2001. Before scoring candidates the program checks every reference station-hour against the included DRUtES and mHM/mRM benchmark hydrographs. These are synthetic benchmark discharges. The 38,400 routing reaches, their travel times, the celerities, the initial conditions and the six geographic gauges are fixed. The optimization measures savings in land cells. Channel routing cost persists.

## How the optimizer finds boundaries

The full run enumerates three uniform target lengths, 24 locally refined designs and one forcing-aligned control. The local designs combine coarse/fine target lengths of 6,000/1,000 m, 6,000/500 m and 3,000/750 m with two upper-zone boundaries (highest 15% or 35% of 1 km tiles by mean elevation). Each boundary is tested with four headwater choices: no additional tiles, tiles intersecting W1 drainage, tiles intersecting E1 drainage, or both. Gauge drainage is traced on the original channel network. Tile edges mark the fine cores. Outside each core the target edge length grows with distance, up to the coarse target. Short watershed segments also constrain the local size. Gmsh reads a continuous, piecewise-linear size field with one value per shared background vertex. The gradient magnitude is limited to 0.20 m per metre and checked on every background triangle. The Gmsh element count is measured for each trial. The search ranks feasible meshes by actual count and breaks equal-count ties by worst hourly error and name. The winner is optimal within this finite family for this forcing period.

Each generated mesh is checked for conforming shared edges. Triangle size is the edge length of an equilateral triangle of the same projected area. Across every interior edge the larger-to-smaller size ratio must be at most 1.50. Violations trigger local size reductions with the same continuous grading and a new Gmsh run. After at most eight passes, any mesh exceeding the limit is ineligible for selection. The forcing-aligned control undergoes the same edge checks. The uniform controls have a spatially uniform nominal target, with local reductions where the watershed geometry or grading requires them.

The model uses identical land parameters everywhere and prescribes potential evapotranspiration. Polygon intersections transfer daily precipitation, temperature and PET onto each triangle by area. DRUtES computes hourly runoff there. The same intersections distribute the resulting runoff volume to the original channel cells. Every triangle and channel footprint must have its full horizontal area accounted for. The existing DRUtES mRM routine routes the volumes and checks channel mass balance hourly. This keeps the gauge catchments fixed while cells change shape. Terrain heights are bilinearly interpolated from the original mesh. The forcing-aligned control splits the 600 original weather tiles into 1,200 triangles. Since the weather is constant within each tile, the control must reproduce the rectangular hydrographs to numerical tolerance.

## Outputs

- `selection.json` identifies the lowest-cell feasible design and the best feasible locally refined design. A smoke result covers only three days and three candidates.
- `candidates.csv` records count, maximum neighbouring size ratio, number of edges above the limit, feasibility and worst-station error for every completed trial. Each trial has six rows in `gauge_metrics.csv`. Each trial’s `grading.json` reports the number of interior edges, maximum and 95th-percentile ratios and the number of meshing passes.
- `selected_mesh.png` and `selected_profiles.png` show the winner and its hourly hydrographs. Mesh colours show actual triangle size. White dashes outline the fine core when present. Separate `best_zoned_*.png` plots are produced when the best locally refined mesh differs from the overall winner.
- Each trial directory contains the Gmsh 2.2 ASCII terrain mesh `mesh.msh`, Gmsh inputs, prescribed weather, `zones.json` with refinement polygons and target sizes in EPSG:32633, and `channel/closure_profiles.csv`. The two stages form one simulation and are run together by the launcher.
