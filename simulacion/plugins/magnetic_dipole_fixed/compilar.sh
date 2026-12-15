#!/usr/bin/env bash
set -euo pipefail
plugin_dir="$(cd "$(dirname "$0")" && pwd)"
source_dir="${1:?Usage: compilar.sh /absolute/path/to/lammps-source-root}"
if [[ ! -f "$source_dir/src/version.h" ]]; then
  echo "No se encontró src/version.h en $source_dir" >&2
  exit 2
fi
cmake_bin="${CMAKE:-cmake}"
cxx_bin="${CXX:-clang++}"
"$cmake_bin" -S "$plugin_dir" -B "$plugin_dir/build" \
  -DLAMMPS_SOURCE_DIR="$source_dir" -DCMAKE_CXX_COMPILER="$cxx_bin"
"$cmake_bin" --build "$plugin_dir/build" -j 2
echo "Plugin: $plugin_dir/build/magnetic_dipole_fixed.dylib"
