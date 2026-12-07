#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
fine="$here/../sumava_pear_fine"
reference=${REFERENCE:-"$fine/server-results-20261204/verified"}
exe=${DRUTES_EXE:-"$here/../sumava_comparison/server/bin/drutes_lse"}
python=${PYTHON:-python3}
work=${1:-"$PWD/triangle-run"}
"$python" "$here/prepare.py" "$fine" "$work"
for mode in control edge; do
    (cd "$work/$mode" && "$exe" > console.log 2>&1) || {
        tail -n 25 "$work/$mode/console.log" >&2
        exit 1
    }
done
"$python" "$here/compare.py" "$reference" "$work"
