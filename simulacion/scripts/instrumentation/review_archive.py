"""Apply the passive-review instruments to the registered completed archives."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import time

import numpy as np

from data import CAMPAIGN, ROOT, TWO_D, Run, final_balance, read_csv, write_csv, write_json
from events import flow_series, gap_analysis, load_crossings, outlet_velocities, population_windows
from measure import field_checks, macro_rows
from review_events import aggregate_events, bridge_comparison, describe, empirical, event_products
from review_pilot import candidates
from review_sensitivity import characterize
from review_snapshots import analyze_native, read_native

RESULTS = TWO_D / "resultados"
PILOT_REVIEW = RESULTS / "passive_characterization_01"
ARCHIVE_REVIEW = RESULTS / "passive_characterization_02"
COMMON_PERIOD = .010
REGIONAL_METRICS = ("kt_star", "kr_star", "kf_star", "um_star", "mean_speed_m_s",
                    "packing_fraction", "magnetic_fraction", "largest_magnetic_n",
                    "magnetic_link_jaccard", "largest_membership_jaccard")


def common_grid(times, native_period, stop):
    """Map comparison ticks to actual saved times without interpolation."""
    by_tick = {}
    for observed in times:
        tick = round(observed / COMMON_PERIOD)
        target = tick * COMMON_PERIOD
        offset = observed - target
        if target > stop + 1e-10 or abs(offset) > native_period/2 + 1e-10:
            continue
        previous = by_tick.get(tick)
        if previous is None or (abs(offset), observed) < (abs(previous-target), previous):
            by_tick[tick] = observed
    return {t: {"comparison_time_s": k*COMMON_PERIOD, "comparison_offset_s": t-k*COMMON_PERIOD}
            for k, t in sorted(by_tick.items())}


def audited_run(record, run):
    m = run.metadata
    paths = {key: str((run.folder / name).relative_to(ROOT)) if (run.folder / name).is_file() else None
             for key, name in {
                 "metadata": "run.json", "input": "input.in", "global_log": "datos/descarga.dat",
                 "field_log": "datos/campo.dat", "crossing_events": "datos/eventos_cruce.csv",
                 "fine_strip": "datos/franja_10us.dump.gz", "neck_dump": "datos/cuello_0p2ms.dump.gz",
                 "walls": "tolva.line", "species_map": "estados/especies.csv", "final_dump": "dumps/final.dump",
             }.items()}
    role = ("numerical validation control" if m["field_type"] == "none" else "numerical validation treatment")
    if record["study"] != "N stages":
        role = "exploratory no-field control" if m["field_type"] == "none" else "exploratory treatment"
    fields = ("condition_id", "planned_run_id", "consolidation_stage", "observation_protocol_id",
              "integration_profile_id", "physical_profile_id", "preparation_id", "matched_control_id",
              "matched_resolution_group_id", "N_initial", "N_magnetic_initial", "magnetic_fraction",
              "grain_diameter_m", "opening_m", "opening_over_d", "mechanical_seed", "magnetic_assignment_seed",
              "field_type", "magnetic_Bond", "magnetic_Bond_max", "magnetic_Bond_mean",
              "field_orientation_deg", "gradient_G_T_m", "field_frequency_Hz", "dipolar_frequency_Hz",
              "field_phase_rad", "external_Bond_signed", "cutoff_ratio", "activation_step",
              "settled_sha256", "placement_sha256", "species_sha256", "discharge_time_s",
              "N_above_neck_at_stop", "discharge_completed", "discharge_right_censored",
              "discharge_population_bracket_s", "wall_time_s", "storage_bytes")
    return {**record, "role": role, **m["physical"], **{key: m.get(key) for key in fields},
            "cutoff_ratio": m["effective_lammps_vars"]["cutoff_ratio"],
            "terminates_on_upper_escape": m["observation"].get("stop_on_upper_escape"),
            "crossing_period_s": m["crossing_interval_s"], "global_period_s": m["instrument"]["global_period_s"],
            "stored_full_period_s": m["output"]["global_period_s"], "local_period_s": m["instrument"]["local_period_s"],
            "field_period_s": m["instrument"]["field_period_s"], "t_g_s": run.tg, "mgd_J": run.energy,
            "particle_mass_kg": run.mass, **paths}


def measurement_quality(run, audit, snaps, common, crossings, signals):
    spacing = np.diff([s["time"] for s in snaps])
    period = float(audit["stored_full_period_s"])
    return {"native_frames": len(snaps), "common_frames": len(common),
            "first_snapshot_s": snaps[0]["time"], "last_snapshot_s": snaps[-1]["time"],
            "native_min_spacing_s": float(spacing.min()), "native_max_spacing_s": float(spacing.max()),
            "missing_interior_native_frames": int(np.sum(np.rint(spacing / period) - 1)),
            "global_log_samples": len(signals["time_s"]), "crossing_records_all_planes": len(crossings),
            "crossings_source": "archived M1 aperture event CSV; original strip retained",
            "kinetic_global": "direct logged translation and rotation; sampled reconstruction also available",
            "regional_kinetics": "native full snapshots; common exact 10 ms frames for comparisons",
            "magnetic_energy": "reconstructed pinned kernel and recorded field parameters",
            "contact_and_wall_forces": "unavailable: overlap is recoverable; dissipative/frictional force history and wall reactions were not recorded",
            "power_ledger": "unavailable: full step-resolved force/work ledger was not recorded",
            "local_neck_dump_use": "archived; full-snapshot conventions used for structural comparison",
            "species_absence": "normal species absent from preparation" if run.initial == int(audit["N_magnetic_initial"]) else "",
            **field_checks(run)}


def species_flow(crossings, rates, gap_summary, run):
    reference = next(row for row in gap_summary if row["basis"] == "downward" and row["threshold_tg"] == 50)
    end = reference["observation_s"]
    valid = [e for e in crossings if e["in_opening"] == "True" and float(e["time_s"]) <= end+1e-12]
    out = []
    for threshold in (.5, 1., 2., 5., 10., 50.):
        intervals = [r for r in rates if r["basis"] == "downward" and r["threshold_tg"] == threshold]
        exposure = sum(r["exposure_s"] for r in intervals)
        for species in ("all", "magnetic", "normal"):
            selection = [e for e in valid if species == "all" or species == e["species"]]
            down = np.array([float(e["time_s"]) for e in selection if e["direction"] == "descendente"])
            up = np.array([float(e["time_s"]) for e in selection if e["direction"] == "ascendente"])
            def within(values):
                return sum(int(np.searchsorted(values, r["end_s"], side="right") -
                               np.searchsorted(values, r["start_s"], side="left")) for r in intervals)
            active_down, active_up = within(down), within(up)
            out.append({"species": species, "threshold_tg": threshold, "exposure_s": end,
                        "active_exposure_s": exposure, "active_fraction": exposure/end,
                        "first_count": sum(e["first_crossing"] == "True" for e in selection),
                        "downward_count": len(down), "upward_count": len(up), "net_count": len(down)-len(up),
                        "active_downward_count": active_down, "active_net_count": active_down-active_up,
                        "downward_without_active_exposure": len(down)-active_down,
                        "total_net_grains_s": (len(down)-len(up))/end,
                        "total_net_kg_s": (len(down)-len(up))*run.mass/end,
                        "active_gross_grains_s": active_down/exposure if exposure > 0 else None,
                        "active_net_grains_s": (active_down-active_up)/exposure if exposure > 0 else None,
                        "active_net_kg_s": (active_down-active_up)*run.mass/exposure if exposure > 0 else None})
    return out


def regional_stats(regional):
    grouped = defaultdict(list)
    for row in regional:
        grouped[(row["region"], row["species"])].append(row)
    return [{"region": region, "species": species, "quantity": key,
             **describe([r.get(key) for r in subset])}
            for (region, species), subset in grouped.items() for key in REGIONAL_METRICS]


def process(run, audit, prefix):
    snaps = read_native(run)
    cadence_ms = 1000*float(audit["stored_full_period_s"])
    grid = common_grid((s["time"] for s in snaps),cadence_ms/1000,run.stop)
    common = [s for s in snaps if s["time"] in grid]
    native, sizes, bridge = analyze_native(run, snaps, extended=True)
    if len(common) == len(snaps):
        common_regional, common_bridge = native, bridge
    else:
        common_regional, _, common_bridge = analyze_native(run, common, extended=True)
    crossings = load_crossings(run)
    signals = run.measurements()
    gaps, gap_summary, avalanches = gap_analysis(run, crossings)
    selected_gaps = [g for g in gaps if g["is_pause"]]
    events, micro, macro, phases, paired = event_products(run, selected_gaps, native, signals, crossings, prefix)
    distributions, summary, rates, risk, counts = empirical(run, None, selected_gaps, native, sizes, crossings, avalanches)
    cells, occupancy = characterize(run, snaps, cadence_ms, tuple(s for s in (2, 5, 10, 20) if s >= cadence_ms))
    whole = species_flow(crossings, rates, gap_summary, run)
    first, outlet = outlet_velocities(run, crossings)
    matches = {e["event_id"]: e for e in events}
    bridge_events = []
    for e in events:
        e.update(field_type=audit["field_type"], gradient_T_m=audit["gradient_G_T_m"],
                 orientation_deg=audit["field_orientation_deg"], frequency_Hz=audit["field_frequency_Hz"],
                 crossing_period_s=audit["crossing_period_s"], match_reason=("same-run active control" if e["matched_active"]
                                                                           else "no saved active sample meeting tolerances"),
                 microscopic_quality=("saved samples inside interval" if e["n_during_native"] else "pause between native snapshots"))
        if e["duration_tg"] >= 5:
            grids = [(cadence_ms/1000, bridge)]
            if common_bridge is not bridge:
                grids.append((COMMON_PERIOD, common_bridge))
            for period, series in grids:
                _, comparable = bridge_comparison(run, series, events, target=e, period=period)
                bridge_events.extend({**r, "sampling_period_s": period, "end_state": e["end_state"]} for r in comparable)
    for row in (*micro, *macro, *phases, *paired):
        row["end_state"] = matches[row["event_id"]]["end_state"]
    common_occupancy = [r for r in occupancy if r["time_s"] in grid]
    counts_by = Counter(e["end_state"] for e in events)
    balance = final_balance(run)
    audit.update(**balance, snapshots=len(snaps), common_snapshots=len(common), outlet_events=len(crossings),
                 phases_with_native=len(phases), distinct_pauses=len(events),
                 events_resumed=counts_by["resumed"], events_right_censored=counts_by["right_censored"],
                 events_competing=counts_by["competing"], event_controls=sum(e["matched_active"] for e in events))
    marker = next(r for r in whole if r["species"] == "all" and r["threshold_tg"] == 50)
    audit.update({key: marker[key] for key in ("first_count", "downward_count", "upward_count", "net_count")})
    # Only actual saved samples populate microscopic tables.
    quality=measurement_quality(run,audit,snaps,common,crossings,signals)
    quality["common_max_abs_offset_s"]=max((abs(r["comparison_offset_s"]) for r in grid.values()),default=None)
    quality["common_snapshots_off_target"]=sum(abs(r["comparison_offset_s"])>1e-9 for r in grid.values())
    quality["regional_kinetics"]="native full snapshots; nearest saved frame by 10 ms tick with measured offset"
    tables = {
        "run_inventory": [audit], "data_quality": [quality],
        "crossings": crossings, "flow_by_species": flow_series(run, crossings, .010),
        "run_flow": whole, "outlet_kinematics": outlet, "population_windows": population_windows(run, signals, first),
        "macro": macro_rows(run, signals), "native_regional": native, "common_regional": common_regional,
        "native_bridge": bridge, "common_bridge": common_bridge, "common_regional_summary": regional_stats(common_regional),
        "aggregate_sizes": sizes, "sensitivity": cells, "cell_occupancy": occupancy,
        "common_cell_occupancy": common_occupancy, "gap_summary": gap_summary, "avalanches": avalanches,
        "events": events, "event_micro": micro, "event_macro": macro, "event_phases": phases, "event_paired": paired,
        "event_aggregates": aggregate_events(phases, events), "bridge_event_phases": bridge_events,
        "empirical_distributions": distributions, "empirical_summary": summary, "active_intervals": rates,
        "pause_risk": risk, "pause_counts": counts,
    }
    return {name: [{**row, "run": prefix, "run_id": run.ident,
                    **(grid[row["time_s"]] if name.startswith("common_") and "time_s" in row else {})}
                   for row in rows] for name, rows in tables.items()}


def run_archive(args):
    pilot_events = read_csv(PILOT_REVIEW/"simulations.csv")
    pilot_ids = {r["run_id"] for r in pilot_events}
    entries = candidates(pilot_ids)
    allowed = set(args.run_id)
    if allowed - {entry["run_id"] for entry in entries}:
        raise ValueError("A selected run ID is absent from the completed campaign manifests")
    audits = []
    for record in entries:
        if allowed and record["run_id"] not in allowed:
            continue
        run = Run.load(ROOT/record["source"])
        audit = audited_run(record, run)
        prefix = run.ident if record["study"] == "N stages" else run.ident.split("_")[0]
        audits.append((run, audit, prefix))
    output = args.output.resolve()
    if output.is_relative_to(CAMPAIGN) or output.is_relative_to(PILOT_REVIEW):
        raise ValueError("Write only to a separate derived-results directory")
    output.mkdir(parents=True, exist_ok=True)
    sub = output/"runs"
    sub.mkdir(exist_ok=True)
    scope = output/("selected_scope.csv" if allowed else "archive_scope.csv")
    if not scope.exists():
        write_csv(scope, [audit for _, audit, _ in audits])
    elif {row["run_id"] for row in read_csv(scope)} != {run.ident for run, _, _ in audits}:
        raise ValueError("Use a new output directory for a changed run selection")
    for run, audit, prefix in audits:
        dest = sub/run.ident
        if (dest/"manifest.json").exists():
            continue
        print(f"Processing {run.ident}", flush=True)
        start = time.perf_counter()
        tables = process(run, audit, prefix)
        dest.mkdir(exist_ok=True)
        for name, rows in tables.items():
            write_csv(dest/f"{name}.csv", rows)
        manifest = {"run_id": run.ident, "source": audit["source"], "wall_s": time.perf_counter()-start,
                    "row_counts": {name: len(rows) for name, rows in tables.items()}}
        write_json(dest/"manifest.json", manifest)
        print(f"  {audit['snapshots']} native frames, {audit['distinct_pauses']} pauses, {manifest['wall_s']:.1f} s", flush=True)
    replay_path = output/"n1_crossing_resolution.csv"
    if args.replay_n1 and not replay_path.exists():
        from check_resolution import compare
        rows = [row for run, audit, _ in audits if audit["consolidation_stage"] == "N1" for row in compare(run)]
        write_csv(replay_path, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ARCHIVE_REVIEW)
    parser.add_argument("--run-id", action="append", default=[])
    parser.add_argument("--replay-n1", action="store_true", help="Replay the saved N1 crossing strips at three cadences")
    run_archive(parser.parse_args())


if __name__ == "__main__":
    main()
