# Synthetic headwater discretization benchmark

Find the fewest triangular land cells that reproduce six hourly hydrographs in a 600 km² synthetic watershed. The 61-day experiment uses the same weather, gauge locations and 38,400 routing reaches on every mesh. A fixed synthetic landscape changes land runoff independently of the trial mesh.

## Run on Linux

Extract the ZIP in a fresh directory. Run `sh initialize.sh smoke` for an eight-day installation test including the first major storm. Use `sh initialize.sh start` for the detached full run. The latter prints a unique job directory and redirects input, output and errors before the SSH session returns. Reconnect and inspect `status`, `console.log` and `run/progress.log` there. A completed job has `exit_code=0` and `run/selection.json`. A failure retains the logs and intermediate comparisons. SSH can disconnect after launch. A server reboot or scheduler eviction can interrupt the job.

The launcher builds DRUtES and its experiment driver with GNU Fortran at -O3. It needs GNU Make, Gmsh with MSH 2 support, Python 3.10+, NumPy, SciPy, Shapely 2 and Matplotlib. The default worker maximum is ten, with Linux assigning CPUs. Set MESH_WORKERS to limit memory use for concurrent trials. Each uniform halving quadruples land cells. MAX_UNIFORM_LEVELS can cap the search. Exhausting it without agreement produces an explicit failure before optimization.

## Landscape and transfer

The upstream region includes all 1 km tiles intersecting the western and eastern headwater drainage areas. The remaining upstream tiles are selected by elevation to cover 150 of 600 tiles in this basin. The 50 m source atlas gives these tiles ridges and hollows plus three cover classes (forest, meadow and exposed bedrock). Terrain perturbations taper to zero at tile edges. A bounded slope response increases fast-reservoir release and lowers the threshold for fast runoff on steep slopes. Exposed bedrock has a larger effective impermeable fraction and smaller canopy storage than forest. These are synthetic constitutive parameters, independent of mesh size. The fast reservoir starts empty to avoid an artificial initial runoff pulse.

Each triangle receives area-weighted means of effective impermeable fraction, canopy storage, fast-reservoir rate and threshold. Polygon intersections use the same fixed atlas on every trial. The remaining lowland uses one cover and one parameter set. Source area and integrated parameter totals are checked after transfer. Elevations enter the generated terrain mesh. Channel topology and travel times are fixed to isolate differences in land response. The separate historical control still uses the original homogeneous landscape and checks DRUtES against archived hourly DRUtES and mHM/mRM series.

## I. Reference search

Start with uniform targets of 250 and 125 m. At every gauge, compare the first peak at the native two-minute routing step. Accept the finer mesh after one successive halving when both conditions hold at all six gauges:

- Absolute peak change is at most 0.25 m³/s plus 1% of the finer-grid peak.
- Absolute peak-time change is at most 15 minutes.

The first eligible target is 125 m. A failed comparison triggers another uniform halving. Set REFERENCE_MAX_H_M to require a finer first eligible target. This is a practical peak-stability rule for this benchmark. The original homogeneous catchment passes at 125 m, including the outlet (0.715 m³/s change against a 0.825 m³/s allowance). The new heterogeneous landscape is evaluated independently.

## II. Coarsening search

For each candidate, minimize actual triangle count subject to agreement at every gauge with the accepted reference: maximum hourly discharge error and peak error each at most 1% of reference peak, volume error at most 0.5%, and hourly peak shift at most one hour. Gmsh uses a continuous size field. Adjacent area-equivalent edge lengths may differ by at most a factor of 1.50, and each cell touching the fine core must have equivalent edge no larger than twice the requested fine target. Feasible candidates must improve on the reference cell count. If none qualifies, retain the reference and report that outcome.

The full run directly simulates four pairs of lowland/headwater targets: 500/500, 500/50, 500/125 and 1000/50 m. The 500/500 control shows the effect of refining the two headwaters. The 1000/50 control tests whether the lowland can be coarsened further. These controls participate in selection. Seeded NumPy differential evolution explores coarse targets from 250 to 1250 m, fine targets from 25 to the smaller of 250 m and 80% of the coarse target, 0–40% high-elevation tiles and four choices of headwater area. At least one tile forms a fine core. The full run uses 20 population members and up to ten generations, with early stopping after four stagnant generations with a feasible incumbent. The result is the best feasible mesh tested. A 500/50 m design is a hypothesis.

## Outputs

- landscape.npz stores 50 m atlas centers in EPSG:32633, terrain height in m, slope in m/m, cover IDs (0 forest, 1 meadow, 2 bedrock), effective parameter fields, upper tile origins and the lowland parameters.
- uniform_convergence.csv, reference.json and each trial’s change_from_previous.csv and channel/profile_peaks.csv show the reference decision.
- mesh_controls.csv and candidates.csv report actual cell counts, regional median equivalent edges, feasibility and hourly errors. Per-gauge errors are in each candidate's gauge_metrics.csv.
- de_history.csv and selection.json record the search and selected mesh. selected_mesh.png and selected_profiles.png visualize the selected mesh and hydrographs. Each simulated case retains its terrain mesh, mesh statistics, hourly profile output and stage logs. Temporary hourly land runoff is removed after successful routing.
