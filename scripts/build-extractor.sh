#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$repo/build"
cflags=$(pkg-config --cflags htslib)
libs=$(pkg-config --libs htslib)
# pkg-config emits separate compiler and linker flags.
read -r -a include_flags <<< "$cflags"
read -r -a library_flags <<< "$libs"
cxx=${CXX:-c++}
"$cxx" -std=c++17 -O3 "${include_flags[@]}" "$repo/src/fragment_coords_v2.cpp" "${library_flags[@]}" -o "$repo/build/fragment_coords"
