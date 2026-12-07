set -eu
dest=$(cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d)
mkdir "$scratch/src" "$scratch/forces"
tar -xf "$dest/mhm-src.tar" -C "$scratch/src"
tar -xf "$dest/forces-src.tar" -C "$scratch/forces"
export MHM_BUILD_FORCES_PATH="$scratch/forces"
cmake -S "$scratch/src" -B "$scratch/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS_RELEASE=-O1 -DMHM_WITH_OpenMP=OFF > "$dest/fast-config.log" 2>&1 || { tail -30 "$dest/fast-config.log"; exit 1; }
cmake --build "$scratch/build" --parallel 3 --target mhm > "$dest/fast-build.log" 2>&1 || { tail -40 "$dest/fast-build.log"; exit 1; }
cp "$scratch/build/app/mhm" "$dest/mhm-local"
echo "Local binary ready."