#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$base/alderweft" ]; then
    "$base/build.sh"
fi
export OMP_DYNAMIC=FALSE
exec "$base/alderweft" "$@"
