# Šumava triangular mesh experiment

The reference is the verified DRUtES and mHM/mRM server run for June and July 2001. Each of its 38,400 square cells is split along a checkerboard of alternating diagonals. The 76,800 congruent right triangles have 125 m legs and 7,812.5 m² projected area. They reuse the original terrain vertices and material tags. Each half receives its parent cell’s precipitation, temperature and potential evapotranspiration. This preserves daily forcing volume and the basin area of 600 km².

Both experiments use the same DRUtES executable, material and initial storage settings, hourly hydrology, mRM routing formulation, and reach celerity of 1 m/s as the reference. The server archive’s DRUtES manifest was checked against the baseline inputs and executable for the recorded runs.

## What the two runs measure

- **Control.** Each half-cell follows a separate copy of the original reach network with the original reach lengths. Two half-area outlet hydrographs are summed at the same physical outlet. The two lanes are artificial. They hold routing constant to isolate the land-element subdivision. Each original square’s daily discharge is the sum of its two parallel reaches.
- **Shared-edge routing.** Each triangle has one receiver across a common edge. A priority flood seeded at the southern outlet establishes a connected drainage surface on triangle-centroid elevations. Flow follows the steepest descending neighbour on that surface and the flood predecessor across flats. The routing length is the distance between triangle centroids. The input mesh retains its original synthetic vertex elevations. The algorithm reports the adjustments used to drain local depressions in `routing_checks.json`. DRUtES advances the imported reach network, using 62 routing substeps per hour versus 30 for the control and original square grid.

For the shared-edge run each fixed gauge uses the triangle with the largest upstream area in the original gauge cell. The station table includes both upstream areas to identify any change in what a gauge samples. The separate confluence comparison follows the W2 and E2 reaches to their first common receiver on each mesh, then compares daily discharge there. For daily maps, each square contains the sum of the last triangle discharges on distinct branches exiting that square. A path that re-enters the square is counted at its last visit. These are through-flows in m³/s. Summing every triangle indiscriminately would count an internal serial reach twice.

## Reproduce on Linux

From the repository root, with NumPy, netCDF4 and Matplotlib available, run

```sh
sh examples/sumava_triangles/run.sh /path/to/fresh/triangle-run
```

The script reads the neighbouring `sumava_pear_fine` inputs. It uses the Linux binary in `sumava_comparison/server/bin` and the verified server files under `sumava_pear_fine/server-results-20261204/verified`. Set `DRUTES_EXE` or `REFERENCE` to an absolute path to use another copy. The work directory must have room for the forcing, both runs and figures. Both generated cases use a hard link to share the same mesh and weather file on one filesystem.

Each DRUtES run writes hourly `closure_profiles.csv`, a 61-frame Gmsh 2.2 `daily_routed_runoff.msh`, and `DRUtES.log`. The comparison writes `station_comparison.csv`, `daily_comparison.csv`, `confluence_daily.csv`, six dated maps, station hydrographs and a mesh detail. The quadrilateral DRUtES and mHM/mRM time series are the independently verified server outputs.

## One physical channel per original reach

For a mesh-only comparison use `sh examples/sumava_triangles/run-shared.sh /path/to/fresh/case` on Linux. It builds DRUtES, generates the triangle inputs, runs the model and checks every station hour and every daily field against the rectangular DRUtES and mHM/mRM outputs. To include the earlier shared-edge hydrographs in the plot, run `verify_shared.py REFERENCE CASE --previous PREVIOUS_TRIANGLE_RUN`.

The `mrm_shared` method keeps the soil and land water balance on each triangle. It adds their four locally generated runoff volumes within each original reach before applying the existing mRM recurrence once to that reach. This preserves the physical drainage area, the rectangular channel graph, lengths, celerities, time step and gauge definition. The experiment has one basin outlet. Each gauge reports the full reach discharge. Both triangles display that same reach value in the daily Gmsh view. Use one value per reach for comparisons and volume integration.

For this method the imported network lists one row per land element. An element with a positive receiver and zero length and celerity contributes lateral runoff directly to that receiver. Its receiver must represent a routing reach and cannot itself be a lateral contributor. Positive-length reach links and terminal rows retain their existing interpretation. Local diagnostics account for the donor-to-reach transfer and preserve the original runoff depths on both triangles.

Recomputing receivers from triangle edges tests a different drainage network. In the previous fixed-location comparison the western headwater's drainage area grew from 23.078 to 31.664 km² and the confluence moved 230 m. The original shared-edge experiment remains available through `run.sh`.
