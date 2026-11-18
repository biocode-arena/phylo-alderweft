#!/bin/sh
set -eu
cd "$(dirname "$0")"
target="./.alderweft-build.$$"
trap 'rm -f "$target"' EXIT HUP INT TERM
g++ -std=c++17 -O3 -march=native -fopenmp -ffp-contract=fast -DNDEBUG main.cpp -o "$target"
mv -f "$target" alderweft
