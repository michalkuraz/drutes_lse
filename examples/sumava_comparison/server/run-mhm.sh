#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$root/mhm"
mkdir -p output
exec "$root/bin/mhm" -n mhm.nml -p parameters.nml -o outputs.nml
