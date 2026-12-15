"""Summarize the sweep and propose matched independent follow-up runs."""
from collections import Counter, defaultdict
from pathlib import Path

from data import read_csv, write_csv


def write_handoff(work, manifest, summary, events):
    by_code={r["condition_id"]:r for r in summary}
    by_run={r["run_id"]:r for r in summary}
    recovery=Counter(e["run_id"] for e in events if e["recovery_class"]=="sustained under the exploratory threshold")
    cohorts=defaultdict(list)
    for r in summary:
        cohorts[r["opening_over_d"],r["physical_profile_id"]].append(r)
    choices=[]
    for key,cohort in cohorts.items():
        baseline=[r for r in cohort if r["field_type"]=="none"]
        static=[r for r in cohort if r["field_type"]=="uniform"]
        periodic=[r for r in cohort if r["field_type"]=="periodic"]
        if not (baseline and len(static)>=2 and periodic):
            continue
        blocked=max(static,key=lambda r:(int(r["final_above"]),int(r["terminal_50tg"]),int(r["pause_count_1tg"])))
        intermittent=max((r for r in static if r is not blocked),
                         key=lambda r:(int(r["resumed_50tg"]),int(r["pause_count_1tg"]),-int(r["final_above"])))
        oscillating=max(periodic,key=lambda r:(recovery[r["run_id"]],-int(r["final_above"]),int(r["resumed_50tg"])))
        score=(recovery[oscillating["run_id"]]>0,int(blocked["final_above"])>0,
               int(intermittent["resumed_50tg"])>0,int(intermittent["pause_count_1tg"]))
        choices.append((score,(baseline[0],intermittent,blocked,oscillating)))
    _,selected=max(choices,key=lambda item:item[0])
    roles=("Zero-field baseline","Static intermittent candidate","Static arrest candidate","Periodic recovery candidate")
    archive=read_csv(work/"archive_inventory.csv")
    used={int(r["mechanical_seed"]) for r in archive}
    new_seeds=[seed for seed in range(2040,2100) if seed not in used][:10]
    proposed=[]
    for role,r in zip(roles,selected):
        for replica,seed in enumerate(new_seeds,1):
            proposed.append({"role":role,"prototype":r["run_id"],"replica":replica,"mechanical_seed":seed,
                             "magnetic_assignment_seed":73000+seed-2000,"dt_us":5,
                             "opening_over_d":r["opening_over_d"],"physical_profile_id":r["physical_profile_id"],
                             "field_type":r["field_type"],"Bo":r["magnetic_Bond"],"Bo_peak":r["magnetic_Bond_max"],
                             "orientation_deg":r["field_orientation_deg"],"frequency_Hz":r["field_frequency_Hz"],
                             "status":"PROPOSED"})
    write_csv(work/"proposed_replicates.csv",proposed)

    candidates=[]
    for role,r in zip(roles,selected):
        run_events=[e for e in events if e["run_id"]==r["run_id"]]
        if run_events:
            event=max(run_events,key=lambda e:float(e["duration_s"]))
            candidates.append(dict(role=role,run_id=r["run_id"],event_id=event["event_id"],
                                   start_s=event["start_s"],end_s=event["end_s"],
                                   endpoint=event["end_state"],status="PROPOSED"))
        else:
            candidates.append(dict(role=role,run_id=r["run_id"],event_id="",start_s=0,
                                   end_s=r["exposure_s"],endpoint=r["end_state"],status="PROPOSED"))
    for code,role in (("F13","Long recovery reference"),("F14","Periodic sustained arrest reference"),
                      ("E04","Vertical static arrest reference"),("C05","Oscillating narrow-outlet reference")):
        r=by_code.get(code)
        if r:
            available=[e for e in events if e["run_id"]==r["run_id"]]
            if available:
                event=max(available,key=lambda e:float(e["duration_s"]))
                candidates.append(dict(role=role,run_id=r["run_id"],event_id=event["event_id"],start_s=event["start_s"],
                                       end_s=event["end_s"],endpoint=event["end_state"],status="PROPOSED"))
    write_csv(work/"microscopy_candidates.csv",candidates)

    ids={r["actual_run_id"] for r in manifest}
    production=[r for r in summary if r["run_id"] in ids]
    counts=Counter(r["end_state"] for r in production)
    hours=sum(float(r["wall_time_s"]) for r in production)/3600
    storage=sum(int(r["storage_bytes"]) for r in production)/1e9
    report=["# P1.1 production sweep", "",
            f"All **{len(production)} authorized simulations** ran at 5 µs and used seed 2026 and species assignment 73026. "
            f"The sweep reused {len(summary)-len(production)} archived 5 µs comparison cases. "
            f"The new numerical runs took **{hours:.2f} wall-clock hours in total** and occupied **{storage:.2f} GB** before derived exports.",
            "",
            "## Observed discharge outcomes","",
            f"- Full discharge occurred in **{counts['EXHAUSTED']}** runs.",
            f"- The 2 s observation horizon censored **{counts['HORIZON']}** runs.",
            f"- Upper escape ended **{counts['UPPER_ESCAPE']}** runs.",
            f"- The catalogue contains **{sum(e['run_id'] in ids for e in events)}** distinct intervals from new runs. "
            "The sustained-recovery screening definition requires a resolved interior downward gap of at least 50 gravitational time scales "
            "followed by at least ten additional crossings within 100 ms. This is a descriptive screen and depends on observed follow-up.",
            "", "## Matched follow-up proposal","",
            "| Role | Prototype | D/d | Net grains/s | Grains above at endpoint | Observed sustained recoveries |",
            "|---|---|---:|---:|---:|---:|"]
    for role,r in zip(roles,selected):
        report.append(f"| {role} | {r['condition_id']} | {r['opening_over_d']} | {float(r['total_net_grains_s']):.1f} | {r['final_above']} | {recovery[r['run_id']]} |")
    report+=["","The four prototype conditions share aperture and preparation method. The proposal keeps the zero-field comparator and both static and periodic treatments. "
             "The replicate table proposes ten new preparation and species-seed pairs shared across conditions. "
             "The D/d = 4 lattice-prepared prototype group requires generating an independent nonoverlapping placement for each new seed before any statistical batch. "
             "Ten pairs provide an initial estimate of between-run variability and censoring; tail estimates will be governed by the number of observed arrests and recoveries.",
             "", "## Acquisition and numerical scope","",
             "The field log interval was 50 µs. The 10 ms comparison grid can lock to a phase of rapid forcing. The 50 and 200 Hz runs have 2 ms native full snapshots. "
             "High-frequency microscopic estimates use native phases or remain explicitly flagged for phase locking. In a 2 s observation, the 0.1 Hz trace covers at most 0.2 drive cycles. "
             "Treat these records as transient exposure. N4 comparisons remain the numerical reference for velocity, rate and pause sensitivity at 5 µs. "
             "Forces and wall reactions needed to classify a mechanically load-bearing arch remain pending.","",
             "[Run summary](run_summary.csv) · [Control verification](control_checks.csv) · [Event catalogue](unified_events.csv) · "
             "[Survival tables](pause_survival.csv) · [Static sweep](figures/static_sweep.png) · [Gradient sweep](figures/gradient_sweep.png) · "
             "[Frequency sweep](figures/frequency_sweep.png) · [Independent seed pairs](proposed_replicates.csv) · "
             "[Microscopy candidates](microscopy_candidates.csv) · [Database](derived/observables.sqlite)"]
    (work/"REPORT.md").write_text("\n".join(report)+"\n")
