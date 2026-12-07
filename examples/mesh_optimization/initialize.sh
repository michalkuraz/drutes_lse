#!/bin/sh
set -eu

# The optional smoke mode uses three days and a shorter coarsening search.
mode=${1:-full}
case "$mode" in full|smoke) ;; *) echo "Usage: sh initialize.sh [full|smoke]" >&2; exit 2 ;; esac
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ -d "$script_dir/src" ]; then root=$script_dir; else root=$(cd "$script_dir/../.." && pwd); fi
here=$root/examples/mesh_optimization
out=${RUN_DIR:-"$PWD/mesh-$mode-$(date +%Y%m%d-%H%M%S)"}
mkdir "$out"
out=$(cd "$out" && pwd)
python=${PYTHON:-python3}
export MESH_WORKERS=${MESH_WORKERS:-10}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "Progress log: $out/progress.log"

# Compile both DRUtES entry points from source in a fresh directory.
mkdir -p "$out/build/examples/mesh_optimization"
cp -R "$root/src" "$root/makefile" "$out/build/"
cp "$here/mesh_experiment.f90" "$out/build/examples/mesh_optimization/"
"$python" "$here/progress.py" "$out" make -C "$out/build" -j "${JOBS:-$MESH_WORKERS}" FC=gfortran BUILD=release all mesh_experiment

# Use the server's Gmsh executable and Python scientific packages.
"$python" "$here/progress.py" "$out" --check
echo "Experiment directory: $out"
exec "$python" "$here/optimize.py" "$mode" "$out"
