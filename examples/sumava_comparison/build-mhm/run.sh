set -eu
cd "$(dirname "$0")"
export MHM_BUILD_FORCES_PATH="$PWD/forces"
cmake -S "/mnt/d/phd file/mHM" -B native -DMHM_WITH_OpenMP=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS_RELEASE=-O1 > configure.log 2>&1 || { tail -50 configure.log; exit 1; }
cmake --build native --target mhm --parallel 4 > compile.log 2>&1 || { tail -50 compile.log; exit 1; }
exe="$PWD/native/app/mhm"
cd ../mhm
"$exe" > simulation.log 2>&1 || { tail -60 simulation.log; exit 1; }
tail -12 simulation.log