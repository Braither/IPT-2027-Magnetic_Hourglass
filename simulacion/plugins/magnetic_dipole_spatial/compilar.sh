#!/usr/bin/env bash
set -euo pipefail
plugin_dir="$(cd "$(dirname "$0")" && pwd)"
source_dir="${1:?Usage: compilar.sh /absolute/path/to/lammps-source-root}"
test -f "$source_dir/src/version.h"
cmake_bin="${CMAKE:-cmake}"
cxx_bin="${CXX:-clang++}"
"$cmake_bin" -S "$plugin_dir" -B "$plugin_dir/build-release" \
  -DLAMMPS_SOURCE_DIR="$source_dir" -DCMAKE_CXX_COMPILER="$cxx_bin" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG"
"$cmake_bin" --build "$plugin_dir/build-release" -j 2
