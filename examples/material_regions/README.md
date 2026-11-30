# Material regions and soil layers

Build with `make` in the repository root. To run the four-day example without replacing the root mesh, forcing, or results, run these PowerShell commands from the root.

```powershell
Set-Location examples/material_regions
..\..\nour_model.exe
```

The same example on Linux uses `../../nour_model`. The working directory's `drutes.conf/global.conf` selects the run mode, mesh, meteorological input, and material configuration. For a hydrology run, place the meteorological CSV after the mesh file, then choose `regions` and give the material configuration path, or choose `single` and give the sealed fraction. Relative paths and output files use the working directory.

The example reads a Gmsh MSH2 ASCII mesh. To export a catchment from Gmsh, generate first-order triangles and save the file in MSH version 2 ASCII format. For example, run `gmsh catchment.geo -2 -order 1 -format msh2 -o catchment.msh` with binary output disabled. Set the mesh path on the second data line of `drutes.conf/global.conf`.

Choose the elevation source in `drutes.conf/terrain.conf`. Use `mesh_z` as the only data line to take elevations in metres from the Gmsh node coordinates. Existing cases without this file default to `mesh_z`. To use a DEM, put `dem` on the first data line and the raster path on the second. This example uses a planar Gmsh mesh and the following settings.

```text
dem
terrain.asc
```

Supply an ESRI ASCII Grid DEM with horizontal coordinates in the same projected coordinate system as the mesh and elevations in metres. DRUtES bilinearly interpolates the raster cell-centre elevations at each mesh node before computing triangle elevations, slopes, mesh-derived routing and elevation-dependent evapotranspiration. Within the outer half-cell, it extends the nearest centre value along that axis. Nodes outside the raster or with a positively weighted NoData cell produce an error identifying the node. Both centre and corner origins are supported. [ESRI ASCII raster format](https://help.arcgis.com/en/arcgisdesktop/10.0/help/009t/009t0000000z000000.htm)

Assign the numeric **Physical Surface** ID to the corresponding material in `materials.conf`. An absent physical tag or a tag of zero selects the configured default. This mesh uses surface 205 for three-layer woodland, 101 for one-layer meadow, and 310 for pavement. When using physical groups in Gmsh, include every simulated surface in a group so that it is exported.

DRUtES numbers the type-2 triangles consecutively from 1 in file order. Use those numbers in runoff and reach CSVs. For example, the Gmsh elements 6, 7, and 8 in this mesh are DRUtES elements 1, 2, and 3. Node tags can be sparse or out of order. Physical curve tags are retained on boundary nodes, with the last incident line in file order supplying the tag at a shared corner. Routing derives outlets from mesh geometry or the configured reach network. The legacy `mesh.txt` format is also accepted. [Upstream DRUtES mesh reader](https://github.com/michalkuraz/drutes-dev/blob/bbb595363bc5245f08ba38259f9ae4f1abeddf68/src/tools/read_inputs.f90#L758-L926)

The first data row contains the number of material regions and the default material ID. Each region then has four parameter rows for sealed surface, canopy, snow, and runoff, followed by its soil layers in surface-to-bottom order. The example labels each column with a `#` comment. Blank lines and comment lines are ignored. Zero layers require a fully sealed region. Root fractions sum to one per profile. Set the initial moisture column to `-1` to take the first soil-moisture value from the forcing file. Moisture parameters and root fractions are fractions from zero to one. Layer thickness is in mm.

Canopy capacity, sealed-surface capacity, initial canopy storage, initial snow water equivalent, and the fast interflow threshold are in mm. Melt factors `melt_dry` and `melt_max` are in mm per degree Celsius per day. `melt_increment` is the increase in the step melt factor per mm of step precipitation. `snow_threshold` is in degrees Celsius. The model uses the forcing day’s mean temperature for its hourly snow calculations. The reservoir recession and percolation parameters are hourly coefficients. For the nonlinear slow reservoir, `slow_power` is the full storage exponent.

Canopy interception uses the mHM storage cap and two-thirds-power evaporation equation. Capacity is fixed per material. The model partitions canopy throughfall into rain or snowfall at each material’s threshold and limits degree-day melt to the snowpack. Pervious layers pass drainage downward in sequence and draw evapotranspiration from the remaining potential demand. The configuration supplies material parameters directly. [mHM canopy](https://github.com/mhm-ufz/mHM/blob/main/src/mHM/mo_canopy_interc.f90) · [mHM snow](https://github.com/mhm-ufz/mHM/blob/main/src/mHM/mo_snow_accum_melt.f90) · [mHM soil moisture](https://github.com/mhm-ufz/mHM/blob/main/src/mHM/mo_soil_moisture.f90)

`element_properties.csv` shows the assigned material ID. `soil_layer_balance.csv` shows input, drainage, evapotranspiration, storage, and residual for each active layer. `water_balance_detailed.csv` also shows canopy storage, throughfall, snowfall, melt, and snow water equivalent. Reported fluxes and stores are whole-element equivalent depths in mm.

The repository-root example uses the single-layer setup and sets its sealed fraction in `drutes.conf/global.conf`.
