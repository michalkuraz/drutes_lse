#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/mhm" "$work/forces" "$root/bin"
tar -xf "$root/source/mhm-src.tar" -C "$work/mhm"
tar -xf "$root/source/forces-src.tar" -C "$work/forces"
export MHM_BUILD_FORCES_PATH="$work/forces"
cmake -S "$work/mhm" -B "$work/build" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_Fortran_FLAGS_RELEASE=-O1 -DMHM_WITH_OpenMP=OFF -DMHM_ENABLE_NATIVE=OFF
cmake --build "$work/build" --target mhm --parallel "${BUILD_JOBS:-2}"
install -m 755 "$work/build/app/mhm" "$root/bin/mhm"
