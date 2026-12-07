# Šumava 125 m Linux comparison

The two cases cover the same synthetic pear-shaped watershed. Each original 1 km² cell contains 64 square quadrilaterals, for 38,400 active 125 m × 125 m cells. The mountain zone covers 150 km² and the lower basin 450 km². Each fine cell inherits its parent’s daily precipitation, temperature and PET for June and July 2001. Terrain heights use bilinear interpolation and local corrections to drain depressions. Both model inputs encode the same downhill D8 network and effective hydrological parameters.

## Launch on the server

Extract the transfer ZIP and run its single script, `sumava-125m-linux.sh`. It includes both executables, inputs, source archives and the complete analysis. The Linux x86-64 binaries were compiled on Ubuntu 24.04. mHM uses the system NetCDF C library and both executables use the GNU Fortran runtime. Each model pack contains its own executable, inputs, source and rebuild script.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy netCDF4 matplotlib
sh sumava-125m-linux.sh
```

The launcher verifies both extracted packs, runs mHM/mRM and DRUtES sequentially, then compares hourly station discharge and daily mean cell discharge. Each execution creates a fresh run directory. Set `RUN_PARENT=/path/to/scratch` to select a filesystem and `PYTHON=/path/to/python` to select an interpreter.

DRUtES reports initialization, mesh size, simulation hours and percentage complete on the terminal. The time estimate covers the solve phase. The launcher captures the terminal and error messages in `logs/drutes.log`. The application writes timestamped milestones to `drutes/DRUtES.log`, including elapsed wall time and peak resident memory when available on Linux. A successful run ends with `Model run completed successfully.`

The packaged DRUtES executable uses a portable optimized build. The supplied `profiles_daily` mode keeps only the current cell diagnostics and a running daily discharge sum in memory. It writes two numerical result files and a short run log. To enable the detailed diagnostic CSVs for a separate experiment, set `drutes/drutes.conf/output.conf` to `detailed` in a fresh extracted case. The mHM/mRM reference pack retains its NetCDF outputs, including hourly gridded discharge for independent comparison.

Use `sh sumava-125m-linux.sh --prepare-only` to extract and verify the cases. For a server with a different architecture or runtime, enter that extracted directory, run `sh rebuild-mhm.sh` and `sh rebuild-drutes.sh`, then use the original launcher with `--run-prepared /path/to/run`. The builds require Make, CMake, GCC, GNU Fortran and NetCDF C development files.

## Observations and output

`stations.csv` identifies the six closure profiles by UTM zone 33N coordinates, mesh element ID and drainage area. They cover the headwater and lower reach of each of two tributaries, their confluence and the outlet. To change stations, select the element IDs in `drutes/drutes.conf/output.conf` and update `stations.csv` before running DRUtES.

- `drutes/closure_profiles.csv` contains hourly mean routed discharge in m³/s at the six profiles. Hour 1 is the interval from midnight to 01:00 on June 1.
- `drutes/daily_routed_runoff.msh` contains the terrain mesh and one scalar Gmsh 2.2 ASCII `$ElementData` field per day. Each value is the arithmetic mean of 24 hourly routed discharges at that element, in m³/s. Open it with `gmsh drutes/daily_routed_runoff.msh` and use the time-step controls to move between days. The first frame covers June 1, the last covers July 31.

The analyzer compares all 8,784 hourly profile values and 2,342,400 daily cell means against mRM’s hourly discharge at matching cell centres. The tolerance is 10⁻⁸ m³/s plus 10⁻⁹ times the absolute mRM reference value. Exit code 0 indicates agreement and exit code 2 reports a numerical mismatch. Missing output or misaligned coordinates or times fail validation.

The `analysis` directory contains the station map, paired hourly hydrographs and CSV records, station metrics (peak and timing, volume, RMSE and maximum error), and `summary.txt` with the results of both comparisons. The dates in `observation_times.txt` select six three-panel maps of daily mean discharge from each model and their signed difference. The two discharge panels share a scale across all selected days. To plot other dates, edit the extracted file and run `sh sumava-125m-linux.sh --analyze-only /path/to/run`. Repeating the analysis preserves earlier results in separate directories.
