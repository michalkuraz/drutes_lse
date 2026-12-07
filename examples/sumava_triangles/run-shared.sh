#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo=$(CDPATH= cd -- "$here/../.." && pwd)
baseline="$here/../sumava_pear_fine"
reference=${REFERENCE:-"$baseline/server-results-20261204/verified"}
python=${PYTHON:-python3}
work=${1:-"$PWD/shared-reach-run"}
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
cp "$repo/makefile" "$build/"
cp -R "$repo/src" "$build/"
make -C "$build" OS=Linux BUILD=release
"$python" "$here/prepare_shared.py" "$baseline" "$work"
(cd "$work" && "$build/nour_model" > console.log 2>&1) || {
    tail -n 25 "$work/console.log" >&2
    exit 1
}
"$python" "$here/verify_shared.py" "$reference" "$work"
