#!/usr/bin/env bash
# Solo lectura de tablas, validación en memoria y pruebas unitarias.
set -euo pipefail
cd "$(dirname "$0")"
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-python3}"
"$PY" analisis/comprobar.py
"$PY" campanas/ejecutar_campana.py --validate
"$PY" - <<'PY'
from pathlib import Path
import csv, sys
sys.path.insert(0, "campanas/miv")
import run_miv, analizar_miv
with Path("resultados/MIV/manifest.csv").open() as stream:
    actual = {r["run_id"]: r for r in csv.DictReader(stream)}
plan = run_miv.plan()
assert len(plan) == len(actual) == 128
for item in plan:
    saved = actual[item["run_id"]]
    for key, value in item.items():
        assert str(value) == saved[key], (item["run_id"], key, value, saved[key])
print("Los parámetros del plan M.IV coinciden con sus 128 registros.")
PY
for suite in simulacion/scripts simulacion/scripts/medicion simulacion/scripts/instrumentation; do
    "$PY" -m unittest discover -s "$suite"
done
