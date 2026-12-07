#!/bin/sh
set -eu

# Run from anywhere. An optional "smoke" argument checks three meshes on three days.
mode=${1:-full}
case "$mode" in full|smoke) ;; *) echo "Usage: sh initialize.sh [full|smoke]" >&2; exit 2 ;; esac
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ -d "$script_dir/src" ]; then root=$script_dir; else root=$(cd "$script_dir/../.." && pwd); fi
here=$root/examples/mesh_optimization
out=${RUN_DIR:-"$PWD/mesh-$mode-$(date +%Y%m%d-%H%M%S)"}
mkdir "$out"
out=$(cd "$out" && pwd)

# Compile both DRUtES entry points from source in a fresh directory.
mkdir -p "$out/build/examples/mesh_optimization"
cp -R "$root/src" "$root/makefile" "$out/build/"
cp "$here/mesh_experiment.f90" "$out/build/examples/mesh_optimization/"
make -C "$out/build" -j "${JOBS:-2}" FC=gfortran BUILD=release all mesh_experiment

# Use the server's Gmsh executable and Python scientific packages.
gmsh -version
python=${PYTHON:-python3}
"$python" -c 'import numpy, scipy, matplotlib, shapely; assert int(shapely.__version__.split(".")[0]) >= 2, "Shapely >= 2 required"'
echo "Experiment directory: $out"
exec "$python" "$here/optimize.py" "$mode" "$out"
