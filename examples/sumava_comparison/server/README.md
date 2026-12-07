# Synthetic Šumava simulation

The case covers June and July 2001 with 1,464 hourly intervals on a 25 × 24 grid. Each 1 km² raster cell corresponds to one quadrilateral. Cell 13 is the northern outlet at UTM 33N easting 407500 m and northing 5429500 m.

## Run on Linux

Extract the archive into a writable directory and enter the extracted folder.

```sh
tar -xzf sumava-linux.tgz
cd sumava-linux
./run-mhm.sh > mhm.log 2>&1
./run-drutes.sh > drutes.log 2>&1
```

The packaged programs were built on x86-64 Ubuntu 24.04 with GNU Fortran 13. mHM includes the mRM router and uses the system NetCDF C library. Check both executables with `ldd bin/mhm` and `ldd bin/drutes_lse`. On Ubuntu 24.04, the runtime packages include `libnetcdf19t64` and `libgfortran5`. For another architecture or an incompatible system runtime, rebuild from the enclosed sources on the server.

```sh
# Debian/Ubuntu build dependencies
sudo apt-get install build-essential gfortran cmake libnetcdf-dev
./rebuild-mhm.sh
./rebuild-drutes.sh
```

The mHM build uses two compiler jobs by default. Set `BUILD_JOBS=1` to compile sequentially. Both rebuild scripts use a temporary build directory and install into the extracted `bin` directory.

## Outputs

mHM writes hourly NetCDF files under `mhm/output/`. DRUtES writes CSV files in `drutes/`, including `outlet_hydrograph.csv`. Allow at least 3 GB of free disk space for the detailed DRUtES output. Each run writes to the same filenames. Use a fresh extraction to preserve earlier outputs.

After both runs finish, execute `python3 compare_outlet.py` from the extracted directory to compare the outlet series. The comparison uses NumPy, Matplotlib and netCDF4. It writes the aligned hourly discharges, metrics and hydrograph to `comparison/`.

The `figures/` directory contains the watershed, grid and forcing previews. Upstream mHM and FORCES notices are under `licenses/`.
