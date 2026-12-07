#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
tar -xf "$root/source/drutes-src.tar" -C "$work"
make -C "$work" OS=Linux BUILD=release
mkdir -p "$root/bin"
install -m 755 "$work/nour_model" "$root/bin/drutes_lse"
