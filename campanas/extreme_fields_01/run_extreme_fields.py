"""Build, inspect, or run the extreme-field screen with the campaign runner."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import tomllib

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import ejecutar_campana as campaign
from inputs.parametrizar import plugin_key, render_input

PLAN = HERE / "plan.csv"
RUNS = HERE / "runs"
PHYSICAL = "reloj_d0575_f50_extended_box_v1"
NARROW_PHYSICAL = "reloj_d0575_f50_extended_box_narrow_v2"
INSTRUMENT = "extreme_fields_fine_v1"
OBSERVATION = "h2s_zero_above_escape_v1"
INTEGRATION = "production_fast_v1"


def settings():
    config = tomllib.loads((HERE.parent / "perfiles.toml").read_text())
    design = tomllib.loads((HERE / "design.toml").read_text())
    physical = config["physical"][config["design"]["physical"]]
    config["physical"][PHYSICAL] = {
        **physical, "box_y_m": [physical["box_y_m"][0], design["upper_box_m"]],
    }
    config["physical"][NARROW_PHYSICAL] = {
        **config["physical"][PHYSICAL], "fill_min_spacing_d": design["narrow_min_spacing_d"],
        "fill_y_m": [physical["grain_diameter_m"] / 2, physical["fill_y_m"][1]],
        "fill_extra_maxtry": design["narrow_maxtries"],
    }
    config["instrument"][INSTRUMENT] = {
        **config["instrument"]["instrument_fine_v1"], "field_period_s": design["field_sampling_s"],
    }
    config["observation"][OBSERVATION] = {
        **config["observation"][config["design"]["observation"]], "upper_escape_y_m": design["upper_escape_y_m"],
    }
    return config, design


def build_plan(config, design):
    ordinary_rows = campaign.build_plan(config)
    seed = design["seed"]
    base = next(r for r in ordinary_rows if r["condition_id"] == "A01"
                and r["mechanical_seed"] == seed and r["integration_profile_id"] == INTEGRATION)
    source = (campaign.ROOT / config["resources"]["source_input"]).read_text()
    cases = design["conditions"]
    ids = {c["id"]: campaign.fmt_id(c, seed, INTEGRATION) for c in cases}
    controls = {r["planned_run_id"] for r in ordinary_rows}
    rows = []
    for priority, case in enumerate(cases, start=1):
        ident, dd, kind = case["id"], case["dd"], case["field"]
        physical_id = NARROW_PHYSICAL if dd == 4.5 else PHYSICAL
        physical = config["physical"][physical_id]
        control = case.get("control", "")
        control = ids.get(control, control)
        assert not control or control in controls or control in ids.values()
        peak, frequency = case.get("bo_max"), case.get("frequency")
        row = {
            **base, "campaign_name": HERE.name, "condition_id": ident,
            "planned_run_id": ids[ident], "campaign_stage": "EXPLORATORY",
            "consolidation_stage": "", "priority": priority, "experimental_block": "E",
            "experimental_purpose": "Explore extreme fields and visualize discharge or ejection",
            "belongs_to_consolidation": "NO", "belongs_to_production": "NO",
            "preparation_id": f"D{dd}_seed{seed}", "matched_control_id": control,
            "matched_resolution_group_id": f"{ident}_D{dd}_seed{seed}",
            "physical_profile_id": physical_id, "instrument_profile_id": INSTRUMENT,
            "observation_protocol_id": OBSERVATION, "output_profile_id": "visual",
            "opening_over_d": dd, "opening_m": dd * physical["grain_diameter_m"],
            "field_type": kind, "magnetic_Bond": case.get("bo", ""),
            "magnetic_Bond_max": peak if peak is not None else "",
            "magnetic_Bond_mean": peak / 2 if peak is not None else case.get("bo", ""),
            "field_orientation_deg": case.get("theta", ""), "gradient_G_T_m": case.get("gradient", ""),
            "field_frequency_Hz": frequency if frequency is not None else "",
            "dipolar_frequency_Hz": 2 * frequency if frequency is not None else "",
            "field_phase_rad": case.get("phase", ""), "save_full_trajectory": "YES",
            "status": "READY", "notes": "Single-preparation screen at 5 µs.",
        }
        p, _, instrument, output, observation = campaign.components(config, row)
        binary = campaign.ROOT / config["resources"][plugin_key(row)]
        if not binary.is_file():
            raise FileNotFoundError(binary)
        params = campaign.parameters(config, row, RUNS / "check", binary)
        rendered = render_input(source, row, p, instrument, output, observation)
        assert params["exhaustion"] == 1 and "variable motivo internal 3" in rendered
        rows.append(row)
    assert len(rows) == len(set(ids.values())) == 14
    assert Counter(r["field_type"] for r in rows) == {"none": 2, "uniform": 8, "spatial": 2, "periodic": 2}
    return rows


def result_report(rows):
    labels = {
        "EXHAUSTED": "Full discharge", "HORIZON": "Observation limit",
        "UPPER_ESCAPE": "Upper escape", "": "",
    }
    lines = [
        "# Extreme-field screen results", "",
        "One preparation per case at 5 µs. Discharge time is measured from opening to the last outlet crossing.",
        "An observation that ends with grains above the outlet has no measured full-discharge time.", "",
        "| Case | D/d | Treatment | Outcome | Grains above | Discharge (s) | Observed (s) | Final no-first-crossing interval (s) | Collective flow (grains/s) | Wall time (s) | Trajectory |",
        "|---|---:|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in sorted(rows, key=lambda r: r["condition_id"]):
        folder = campaign.ROOT / row["result_path"] if row["result_path"] else None
        metadata = folder / "run.json" if folder else None
        data = json.loads(metadata.read_text()) if metadata and metadata.is_file() else {}
        trajectory = folder / "dumps/granos.dump.gz" if folder else None
        link = f"[OVITO dump]({trajectory.relative_to(HERE).as_posix()})" if trajectory and trajectory.is_file() else "—"
        status = row["termination_reason"] or row["status"]
        outcome = labels.get(status, status)
        crossings_file = folder / "datos/primeros_cruces.csv" if folder else None
        crossings = None
        if row["status"] == "COMPLETED" and crossings_file.is_file():
            crossings = [float(event["time_s"]) for event in campaign.read_csv(crossings_file)]
        collective = collective_flow(folder, data, crossings) if crossings is not None else None
        tail = (float(data["observed_time_s"]) - max(crossings, default=0.0)
                if crossings is not None and status == "HORIZON" else None)
        numeric = (data.get("N_above_neck_at_stop"), data.get("discharge_time_s"), data.get("observed_time_s"),
                   tail, collective, data.get("wall_time_s"))
        formats = (".0f", ".4f", ".4f", ".4f", ".1f", ".1f")
        formatted = " | ".join(format(float(value), spec) if value not in (None, "") else "—"
                               for value, spec in zip(numeric, formats))
        kind = row["field_type"]
        if kind == "uniform":
            direction = "Horizontal" if row["field_orientation_deg"] == "90" else "Vertical"
            treatment = f"{direction}, Bo = {row['magnetic_Bond']}"
        elif kind == "spatial":
            treatment = f"G = {float(row['gradient_G_T_m']):+g} T/m"
        elif kind == "periodic":
            treatment = f"{row['field_frequency_Hz']} Hz, peak Bo = {row['magnetic_Bond_max']}"
        else:
            treatment = "No field"
        lines.append(f"| {row['condition_id']} | {row['opening_over_d']} | {treatment} | {outcome} | {formatted} | {link} |")
    lines += ["", "Collective flow uses first crossings in the interval where the measured population above the opening drops from 85% to 30%.",
              "A dash marks an unavailable value. [Field settings and observation rules](README.md).", ""]
    if (HERE / "extreme_outcomes.png").is_file():
        lines.extend(["[Snapshots of the narrow horizontal-field arrest and upper escape](extreme_outcomes.png).", ""])
    return "\n".join(lines)


def collective_flow(folder, metadata, crossings):
    population = folder / "datos/descarga.dat"
    if not population.is_file():
        return None
    initial = int(metadata["N_initial"])
    edges = iter((0.85 * initial, 0.30 * initial))
    threshold = next(edges)
    endpoints = []
    with population.open() as stream:
        for line in stream:
            if line.strip() and not line.startswith("#"):
                t, _, above, *_ = line.split()
                if int(above) <= threshold:
                    endpoints.append(float(t))
                    threshold = next(edges, None)
                    if threshold is None:
                        break
    if len(endpoints) < 2 or endpoints[0] >= endpoints[1]:
        return None
    start, stop = endpoints
    count = sum(start <= t < stop for t in crossings)
    return count / (stop - start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--prepare", action="store_true")
    actions.add_argument("--run", action="store_true")
    actions.add_argument("--report", action="store_true")
    parser.add_argument("--authorize", action="store_true")
    parser.add_argument("--id", action="append", help="Select a condition ID (E01 through E14)")
    parser.add_argument("--lammps")
    parser.add_argument("--plugin-dir")
    parser.set_defaults(operador=None, computador=None)
    args = parser.parse_args()
    config, design = settings()
    if args.prepare:
        if PLAN.exists():
            parser.error("The exploratory plan already exists.")
        campaign.write_csv(PLAN, build_plan(config, design))
        print("Prepared 14 exploratory runs.")
        return
    rows = campaign.read_csv(PLAN)
    selected = [r for r in rows if not args.id or r["condition_id"] in args.id]
    if args.id and len(selected) != len(set(args.id)):
        parser.error("At least one selected condition is unknown.")
    if args.report:
        if args.id:
            parser.error("Generate the report for the full screen.")
        (HERE / "RESULTS.md").write_text(result_report(rows))
    elif args.run:
        if not (args.authorize and args.id and selected and all(r["status"] == "READY" for r in selected)):
            parser.error("Provide --authorize and explicit READY condition IDs.")
        source = (campaign.ROOT / config["resources"]["source_input"]).read_text()
        with campaign.lock_plan():
            if campaign.read_csv(PLAN) != rows:
                parser.error("The exploratory plan changed. Review the selection.")
            for row in selected:
                campaign.run_row(config, rows, row, args, source, plan_path=PLAN, runs_directory=RUNS)
    else:
        for row in selected:
            result = ""
            if row["result_path"]:
                meta = json.loads((campaign.ROOT / row["result_path"] / "run.json").read_text())
                if meta.get("discharge_time_s") is not None:
                    result = f"last crossing {meta['discharge_time_s']:.6f} s"
                elif meta.get("N_above_neck_at_stop") is not None:
                    result = f"{meta['N_above_neck_at_stop']} grains above opening"
            print(f"{row['condition_id']} {row['status']:10} {row['planned_run_id']} {row['termination_reason']} {result}")
        print(dict(Counter(r["status"] for r in selected)))


if __name__ == "__main__":
    main()
