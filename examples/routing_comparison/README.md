# Compare linear and mRM routing

Select the run mode and input files in `drutes.conf/global.conf` and the routing method in `drutes.conf/routing.conf`. Paths are relative to the working directory. Configuration files follow the DRUtES convention of positional values, blank lines, and `#` comments. [Upstream DRUtES configuration](https://github.com/michalkuraz/drutes-dev/blob/master/drutes.conf/global.conf)

The first two data lines in `global.conf` give the run mode and mesh file. Use `hydrology` for a simulation driven by meteorological data, `replay` followed by the hourly runoff CSV, or `impulse` for a 1 mm pulse in every element. In impulse mode, an optional third line points to a material configuration for reporting material IDs.

The mRM mode implements the zero-space-weight Muskingum update used by the adaptive-time-step mRM river router. Each element has one downstream reach. Travel time is reach length divided by celerity. The router chooses the largest published substep that meets the Courant limit, capped at one hour. For reaches with travel times below 60 seconds, it splits the hour into enough equal substeps to meet that limit. Local hourly runoff is held uniform over the substeps. Open outlets pass their arriving flow through. Closed sinks retain it. [mRM documentation](https://mhm.pages.ufz.de/mhm/stable/m_r_m.html) Â· [Thober et al. 2019](https://gmd.copernicus.org/articles/12/2501/2019/)

Use `linear` or `mrm` on the first data line of `routing.conf`. The model defaults to linear routing if the file is absent. Use `y` on the second data line to load a reach network, then put its path on the third line. Both routers accept the same network file, so a change in routing method can be tested on identical links. In mRM mode the reach lengths and celerities set the travel times.

Use `n` on the second data line to derive the graph from the mesh. For mRM, put a positive constant celerity in m/s on the third line. This mode chooses the largest downstream flow share and takes reach length from centroid separation. For linear routing, an optional last line sets the reservoir time constant in seconds, after the network path if one is supplied. It defaults to 3600 s.

## Run the example

Both cases use the planar material-regions mesh and select its DEM in `drutes.conf/terrain.conf`. Use `mesh_z` as the only data line of that file for a mesh whose node elevations are already supplied. The explicit reach network in these examples determines the downstream links.

Build with `make`. From the repository root in PowerShell, run the two prepared cases. Each reads its own configuration and writes outputs in its case directory.

```powershell
Push-Location examples/routing_comparison/linear
..\..\..\nour_model.exe
Pop-Location
Push-Location examples/routing_comparison/mrm
..\..\..\nour_model.exe
Pop-Location
```

The runoff CSV holds one row per hour and element, sorted by step and element ID, with the columns `step,element,runoff_mm`. Depth refers to the full element area. The reach CSV lists each element in order with the columns `element,downstream,length_m,celerity_m_s`. Downstream IDs `0` and `-1` mark an open outlet and a closed sink, respectively. Set length and celerity to zero at either terminal. Imported reaches can connect nonadjacent elements. In `flow_graph.csv`, such a connection uses side slot 1 with a width of zero.

## Check against mHM/mRM

For a routing comparison, export the reference network and generated runoff. Map reference runoff to mesh elements conserving volume, align timestamps to the same hourly intervals, and use the same reach connectivity, travel times, and starting discharge. Set the mRM reference to zero initial flows and a maximum routing substep of one hour. The DRUtES_lse replay starts from zero. Use inputs with shortest travel times of at least 60 seconds for the same published substep schedule in both programs.

Convert the hourly mRM node discharge to a CSV with columns `step,element,discharge_m3s`, using the corresponding DRUtES_lse element IDs. Then run the comparison below. It reports maximum absolute error, RMSE, and volume bias at each matched node. An optional `--tolerance` in mÂ³/s returns a failing status for differences above that threshold.

```powershell
python tests/compare_routing.py examples/routing_comparison/mrm/routing_results.csv reference_discharge.csv --tolerance 1e-9
```

Use `NodeDischarge_m3s` for mRMâ€™s reported node flow, which includes local runoff and routed upstream inflow. `Qout_m3` is the volume released from the element during the hour. `RoutingStorage_m3` is the discrete storage that closes the balance with the reported hourly volumes. `outlet_hydrograph.csv` sums the open-outlet flows.

For a whole-model comparison, also align catchment boundaries, meteorological inputs including potential evapotranspiration, material parameters, initial water stores, and discharge locations. Compare generated runoff first, then compare routed flow. The separate runoff replay isolates differences in the routing step.
