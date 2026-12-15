#!/usr/bin/env bash
# Construye los cuatro complementos contra los mismos encabezados de LAMMPS.
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
source_dir="${1:?Indica el directorio de fuentes de LAMMPS}"
source_dir="$(cd "$source_dir" && pwd)"
test -f "$source_dir/src/version.h"
for name in fixed mix spatial mix_time; do
    plugin="$base/plugins/magnetic_dipole_$name"
    build="$plugin/build-release"
    if [[ "$name" == "fixed" ]]; then build="$plugin/build"; fi
    "${CMAKE:-cmake}" -S "$plugin" -B "$build" -DLAMMPS_SOURCE_DIR="$source_dir" \
        -DCMAKE_CXX_COMPILER="${CXX:-clang++}" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG"
    "${CMAKE:-cmake}" --build "$build" --parallel 2
    test -s "$build/magnetic_dipole_$name.dylib"
done
