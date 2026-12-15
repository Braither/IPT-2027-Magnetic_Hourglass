"""Apply the predeclared numerical limits to the completed N4 tables."""
from collections import defaultdict
from pathlib import Path
import sys

from data import CAMPAIGN, read_csv, write_csv


def main(out):
    integration = read_csv(out / "timestep_comparisons.csv")
    comparisons = read_csv(out / "contrasts.csv")
    runs = read_csv(out / "runs.csv")
    ids = {(r["condition"],r["seed"],float(r["dt_us"])):r["run_id"] for r in runs}
    horizons = read_csv(out / "horizons.csv")
    by_horizon = {(r["run_id"],r["species"],r["horizon_s"]):r for r in horizons}
    population_changes = []
    for case in runs:
        if float(case["dt_us"])==.2:
            continue
        baseline = ids[case["condition"],case["seed"],.2]
        for row in horizons:
            if row["run_id"]!=case["run_id"]:
                continue
            ref = by_horizon[baseline,row["species"],row["horizon_s"]]
            population_changes.append({**row,"reference_run_id":baseline,**{
                f"{k}_delta":int(row[k])-int(ref[k]) if row.get(k) and ref.get(k) else None
                for k in ("first","net","above")}})
    write_csv(out / "population_changes.csv",population_changes)
    decisions = []
    metrics = {"full_rate_delta_pct": (2., 1.), "collective_rate_delta_pct": (2., 1.),
               "harmonic_v_delta_pct": (2., 1.), "effective_occupancy_delta_pct": (2., 1.),
               "pause_delta_pp": (2., 2.), "common_net_count_delta": (6., 6.)}
    for row in integration:
        keys = {key: row[key] for key in ("condition", "seed", "dt_us")}
        for key, limits in metrics.items():
            value = float(row[key]) if row.get(key) else None
            if value is None:
                decision = "PENDING"
            elif abs(value) <= limits[1]:
                decision = "ACCEPTED_FOR_OBSERVABLES"
            elif abs(value) <= limits[0]:
                decision = "ACCEPTED_EXPLORATORY"
            else:
                decision = "RESTRICTED"
            decisions.append({**keys, "observable": key, "difference": value, "status": decision})
        for key in ("same_outcome", "same_long_pause"):
            decisions.append({**keys, "observable": key, "agreement": row[key],
                              "status": "ACCEPTED_FOR_OBSERVABLES" if row[key]=="True" else "RESTRICTED"})
    lookup = {(r["treatment"],r["control"],r["seed"]):r for r in comparisons if float(r["dt_us"])==.2}
    for row in comparisons:
        if float(row["dt_us"])==.2:
            continue
        value = float(row["delta_vs_reference_pp"]) if row["delta_vs_reference_pp"] else None
        ref = lookup[row["treatment"],row["control"],row["seed"]]["eta_pct"]
        sign = bool(ref) and (abs(float(ref))<=1+1e-9 or float(ref)*float(row["eta_pct"] or 0)>0)
        status = "PENDING" if value is None else "ACCEPTED_FOR_OBSERVABLES" if abs(value)<=1 and sign else "RESTRICTED"
        decisions.append(dict(condition=row["treatment"],control=row["control"],seed=row["seed"],dt_us=row["dt_us"],
                              observable="matched_contrast_pp",difference=value,status=status))
    write_csv(out / "decisions_integration.csv",decisions)

    replay = read_csv(out / "sampling_comparison.csv")
    pauses = read_csv(out / "sampling_pauses.csv")
    windows = read_csv(out / "sampling_windows.csv")
    ref = {row["run_id"]:row for row in replay if float(row["sample_s"])==1e-5}
    base_pause = {(r["run_id"],r["basis"],r["threshold_tg"]):r for r in pauses if float(r["sample_s"])==1e-5}
    base_window = {r["run_id"]:r for r in windows if float(r["sample_s"])==1e-5 and r["species"]=="all"
                   and r["fraction_start"]=="0.85" and r["fraction_end"]=="0.3"}
    pause_changes = defaultdict(list)
    for row in pauses:
        prior = base_pause[row["run_id"],row["basis"],row["threshold_tg"]]
        if float(row["sample_s"])==1e-5:
            continue
        pause_changes[row["run_id"],row["sample_s"]].append(dict(
            **row,pause_count_change=int(row["pauses"])-int(prior["pauses"]),
            pause_time_change_pp=100*(float(prior["active_fraction"])-float(row["active_fraction"])),
            terminal_changed=row["terminal_pauses"]!=prior["terminal_pauses"],
            resumption_changed=row["resolved_pauses"]!=prior["resolved_pauses"]))
    write_csv(out / "sampling_pause_changes.csv",[row for rows in pause_changes.values() for row in rows])
    result = []
    for row in replay:
        if float(row["sample_s"])==1e-5:
            continue
        key = row["run_id"],row["sample_s"]
        matched = not int(row["missing_first"]) and not int(row["extra_first"])
        all_crossings = all(row[k]==ref[key[0]][k] for k in ("downward","upward"))
        long_gaps = [p for p in pause_changes[key] if float(p["threshold_tg"])==50]
        result.append(dict(run_id=key[0],sample_s=key[1],first_IDs_match=matched,
                           gross_crossing_counts_match=all_crossings,first_rank_changes=row["first_rank_changes"],
                           any_pause_count_change=any(p["pause_count_change"] for p in pause_changes[key]),
                           long_pause_classification_changes=sum(p["terminal_changed"] or p["resumption_changed"] for p in long_gaps),
                           max_pause_time_error_pp=max(abs(p["pause_time_change_pp"]) for p in pause_changes[key])))
    write_csv(out / "decisions_sampling.csv",result)

    changes = []
    for row in windows:
        if float(row["sample_s"])==1e-5 or row["species"]!="all" or row["fraction_start"]!="0.85" or row["fraction_end"]!="0.3":
            continue
        base = base_window[row["run_id"]]
        changes.append(dict(run_id=row["run_id"],sample_s=row["sample_s"],**{
            f"{name}_delta_pct":100*(float(row[name])/float(base[name])-1)
            if row.get(name) and base.get(name) and float(base[name]) else None
            for name in ("Q_count","v_h","lambda_eff")}))
    write_csv(out / "sampling_collective_changes.csv",changes)


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else CAMPAIGN/"analisis/N4")
