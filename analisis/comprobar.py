"""Verifica las tablas compartidas sin ejecutar el motor ni escribir archivos."""
import csv
import json
from collections import Counter
from math import isclose
from pathlib import Path
from statistics import median

BASE = Path(__file__).resolve().parents[1]
RESULTS = BASE / "resultados"
CASE = BASE / "ejemplos/B01_H30"


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def case_check():
    params = json.loads((CASE / "parametros.json").read_text())
    events = read(CASE / "eventos_cruce.csv")
    require(len(events) == 876 and all(e["in_opening"] == "True" for e in events), "Franja B01")
    times = [float(e["time_s"]) for e in events if e["direction"] == "descendente"]
    upward = sum(e["direction"] == "ascendente" for e in events)
    net = len(times) - upward
    remaining = params["physical"]["N_initial"] - net
    require((len(times), upward, net, remaining) == (874, 2, 872, 328), "Balance B01")
    require(remaining == params["N_above_neck_at_stop"], "Población final B01")
    require([e["direction"] for e in events if e["particle_id"] == "1151"] ==
            ["descendente", "ascendente", "descendente"], "Recorrido del grano 1151")
    print(f"B01 H30 · {len(times)} descensos, {upward} ascensos, {net} netos y {remaining} restantes.")


def field_check():
    uniform = read(RESULTS / "MI/realizations.csv")
    spatial = read(RESULTS / "MII/realizaciones.csv")
    controls = {r["block"]: float(r["active"]) for r in uniform if r["condition"] == "C0"}
    require(len(controls) == 20, "Controles de M.I")
    for item in read(RESULTS / "sintesis/comparacion_campos.csv"):
        name = item["condition"]
        source = spatial if name in ("HF_p30", "S_p30") else uniform
        group = [r for r in source if r["condition"] == name]
        require(len(group) == int(item["n"]) == 20 and
                {r["block"] for r in group} == controls.keys(), f"Emparejamiento {name}")
        ratio = median(float(r["active"]) / controls[r["block"]] for r in group)
        blocked = sum(r["blocked_at_cut"] == "True" for r in group)
        require(isclose(ratio, float(item["active_ratio_median"]), abs_tol=1e-12), name)
        require(blocked == int(item["blocked_at_cut"]), f"Bloqueo {name}")
        print(f"{name:7} · mediana relativa {ratio:.3f}, bloqueo al corte {blocked}/20.")


def campaigns_check():
    pairs = read(RESULTS / "MIII/intervenciones.csv")
    states = Counter(r["prestate_sha256"] for r in pairs)
    require(len(states) == 14 and all(k and n == 6 for k, n in states.items()),
            "Estados previos de M.III")
    manifest = read(RESULTS / "MIV/manifest.csv")
    checked = read(RESULTS / "MIV/resultados_miv/validacion_y_corridas.csv")
    require(len(manifest) == len(checked) == 128 and all(r["status"] == "VALID" for r in manifest),
            "Estado M.IV")
    ids = {r["run_id"] for r in manifest}
    require(len(ids) == 128 and ids == {r["run_id"] for r in checked}, "Identificadores M.IV")
    require(Counter(r["stage"] for r in manifest) ==
            {"poly": 24, "long": 20, "stat": 60, "time": 12, "large": 12}, "Matriz M.IV")
    for r in checked:
        require(int(r["error_balance"]) == int(r["error_cruces"]) == int(r["saltos_frames"]) == 0,
                r["run_id"])
    audit = read(RESULTS / "MIV/Auditoria_cruces_V30.csv")
    require({r["run_id"] for r in checked if int(r["cruces_fuera"]) > 0} ==
            {r["corrida"] for r in audit} and len({r["corrida"] for r in audit}) == 2,
            "Corridas auditadas V30")
    for r in audit:
        for k in ("neto", "primeros_antes_pausa", "bloqueo_terminal"):
            require(r[k + "_primario"] == r[k + "_inclusivo"], r["corrida"])
        require(r["primera_pausa_primaria_s"] == r["primera_pausa_inclusiva_s"], r["corrida"])
    print("M.III · 14 estados emparejados en seis ramas. M.IV · 128 válidas y dos V30 auditadas.")


if __name__ == "__main__":
    case_check()
    field_check()
    campaigns_check()
