#!/bin/sh
set -eu
python=${PYTHON:-python3}
packages=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)

unpack_models() {
    for model in drutes mhm; do
        tar -xzf "$packages/sumava-125m-$model-linux.tgz" -C "$1"
    done
}

analyze() {
    "$python" "$packages/analyze.py" "$1"
}

# Dispatch after defining the packaged model inputs and analysis.
usage() {
    echo "Usage: sh $0 [--prepare-only | --run-prepared DIRECTORY | --analyze-only DIRECTORY]"
}
mode=${1:-run}
case "$mode" in
    --help|-h) usage; exit 0 ;;
    run|--prepare-only) test "$#" -le 1 || { usage >&2; exit 1; } ;;
    --analyze-only|--run-prepared)
        test "$#" -eq 2 || { usage >&2; exit 1; }
        run=$(CDPATH= cd -- "$2" && pwd)
        ;;
    *) usage >&2; exit 1 ;;
esac
if [ "$mode" != --prepare-only ]; then
    "$python" -c 'import numpy, netCDF4, matplotlib' || {
        echo "Install the analysis libraries with: $python -m pip install numpy netCDF4 matplotlib" >&2
        exit 1
    }
fi
if [ "$mode" = --analyze-only ]; then
    analyze "$run"
    exit 0
fi
if [ "$mode" != --run-prepared ]; then
    parent=${RUN_PARENT:-"$PWD"}
    mkdir -p "$parent"
    parent=$(CDPATH= cd -- "$parent" && pwd)
    run=$(mktemp -d "$parent/sumava-125m-XXXXXXXX")
    echo "Run directory: $run"
    unpack_models "$run"
    (cd "$run" && sha256sum --quiet -c drutes.sha256 && sha256sum --quiet -c mhm.sha256)
    if [ "$mode" = --prepare-only ]; then
        echo "Both packs extracted and verified."
        exit 0
    fi
fi
cd "$run"
mkdir -p logs mhm/output
echo "Running mHM/mRM. Log: $run/logs/mhm.log"
if ! (cd mhm && "$run/bin/mhm" -n mhm.nml -p parameters.nml -o outputs.nml) > logs/mhm.log 2>&1; then
    tail -n 25 logs/mhm.log >&2
    exit 1
fi
echo "Running DRUtES. Timestamped run log: $run/drutes/DRUtES.log"
bash -o pipefail -c '(cd drutes && ../bin/drutes_lse) 2>&1 | tee logs/drutes.log'
analyze "$run"
exit 0
