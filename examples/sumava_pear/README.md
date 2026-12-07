# Pear-shaped synthetic Šumava catchment

The broad northern headwaters taper toward a single outlet at the southeastern tip, UTM 33N E 419500 m, N 5403500 m. The 600 active 1 km² cells have identical footprints in mHM and DRUtES. Downstream connections follow the steepest drop per metre to an active D8 neighbour. The highest 150 cells by drainage potential receive the mountain storm forcing. The 61 days of precipitation, temperature and PET cover June and July 2001.

The profile follows the model-cell elevations from the highest cell (1,344 m) to the outlet (481 m) over 46.5 km. The average terrain slopes are 11.9% in the mountain zone and 1.2% in the lower catchment. The synthetic tributaries are shown from 3 km² of contributing area. Model discharge for this revised domain awaits the terrain review.

## Linux server

Extract the archive into a writable directory. Both binaries target x86-64 Ubuntu 24.04. Each simulation writes its outputs inside its own case directory. Allow at least 3 GB for the DRUtES detailed output.

```sh
tar -xzf sumava-pear-linux.tgz
cd sumava-pear-linux
./run-mhm.sh > mhm.log 2>&1
./run-drutes.sh > drutes.log 2>&1
python3 compare_outlet.py
```

The comparison requires NumPy, netCDF4 and Matplotlib. For a different architecture or an incompatible system runtime, install a C and GNU Fortran toolchain, Make, CMake and the NetCDF C development library. Then run `./rebuild-mhm.sh` and `./rebuild-drutes.sh` before starting the simulations.

## Reproduce the inputs

In the project workspace, `python prepare.py` uses the sibling `sumava_comparison` case for the original NetCDF schema, uniform parameters and model configuration. It requires NumPy, netCDF4 and either pyproj or PROJ's cs2cs. Run `python plot.py` to recreate the previews from the prepared input files. Mesh, network, forcing, and restart files in the server archive are ready to use.
