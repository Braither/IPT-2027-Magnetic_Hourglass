"""Evaluate the matched N1–N3 simulations without running DEM."""
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

from data import CAMPAIGN, ROOT, TWO_D, Run, final_balance, frames, read_csv, write_csv
from events import gap_analysis, load_crossings, outlet_velocities, population_windows
from measure import field_checks

sys.path.insert(0, str(TWO_D / "scripts"))
import analizar_referencia as grains
import analizar_superficies as surfaces

DEST = CAMPAIGN / "analisis/N4"
HORIZONS = (.1, .2, .3, .5, 1., 2.)


def overlaps(run):
    grains.D = surfaces.D = run.diameter
    walls = surfaces.segments(run.folder / "tolva.line")
    values = defaultdict(list)
    count = defaultdict(int)
    field_step = run.opening_step
    for step, particles in frames(run.trajectory()):
        phase = "settling" if step < field_step else "discharge"
        if not len(particles["x"]):
            continue
        count[phase] += 1
        values[phase, "grain_grain"].append(grains.overlap(particles)[0])
        values[phase, "hopper_segment"].append(surfaces.wall_overlap(particles, walls))
    return [{"run_id":run.ident,"phase":phase,"pair":kind,"frames":count[phase],
             "cadence_s":run.metadata["output"]["global_period_s"],"n":len(a),
             "p95_over_d":float(np.percentile(a,95)) if len(a) else None,
             "max_over_d":float(a.max()) if len(a) else None}
            for (phase,kind),parts in values.items() for a in (np.concatenate(parts),)]


def main():
    out = Path(sys.argv[1]) if len(sys.argv)>1 else DEST
    out.mkdir(parents=True,exist_ok=True)
    tables = defaultdict(list)
    grouped = {}
    events = {}
    choice = [r for r in read_csv(CAMPAIGN/"plan_simulaciones.csv") if r["consolidation_stage"] in {"N1","N2","N3"}]
    assert len(choice)==48
    for row in choice:
        run=Run.load(ROOT/row["result_path"])
        crossings=load_crossings(run)
        first,outlet=outlet_velocities(run,crossings)
        signals=run.measurements()
        _,gaps,avalanches=gap_analysis(run,crossings)
        full=run.metadata.get("discharge_time_s")
        valid=[c for c in crossings if c["in_opening"]=="True"]
        net=sum(1 if c["direction"]=="descendente" else -1 for c in valid)
        balance=final_balance(run)
        species_rows=[]
        for species,kind in (("all",None),("magnetic",1),("normal",2)):
            selected=[c for c in valid if kind is None or c["species"]==species]
            for horizon in HORIZONS:
                exposure=horizon<=run.stop+1e-9
                carried=exposure or run.outcome=="EXHAUSTED"
                xs=[c for c in selected if float(c["time_s"])<=horizon]
                signed=sum(1 if c["direction"]=="descendente" else -1 for c in xs)
                species_rows.append(dict(species=species,horizon_s=horizon,observed=exposure,
                    carried_after_discharge=carried and not exposure,first=sum(c["first_crossing"]=="True" for c in xs) if carried else None,
                    net=signed if carried else None,
                    above=int(signals["above"][max(0,np.searchsorted(signals["time_s"],horizon+1e-10,side="right")-1)])
                    if kind is None and carried else None))
        collective=population_windows(run,signals,first)
        window=next(r for r in collective if r["species"]=="all" and r["fraction_start"]==.85 and r["fraction_end"]==.30)
        longest=next(r for r in gaps if r["basis"]=="downward" and r["threshold_tg"]==50)
        record=dict(run_id=run.ident,condition=row["condition_id"],seed=int(row["mechanical_seed"]),
            dt_us=round(run.dt*1e6,3),stage=row["consolidation_stage"],outcome=run.outcome,
            settled_sha256=run.metadata.get("settled_sha256"),wall_s=float(row["wall_time_s"]),bytes=int(row["storage_bytes"]),
            stop_s=run.stop,settling_s=run.t0,wall_s_per_discharge_s=float(row["wall_time_s"])/run.stop,
            full_s=full,net=net,global_rate=net/(full or run.stop),first=len(first),
            collective_rate=window.get("Q_count"),harmonic_v=window.get("v_h"),effective_occupancy=window.get("lambda_eff"),
            pause_fraction_50=1-longest["active_fraction"],resumptions_50=longest["resolved_pauses"],
            terminal_50=longest["terminal_pauses"],**balance,**field_checks(run))
        for key in ("kt_J","kr_J"):
            if key in signals:
                record[f"{key}_p95"]=np.percentile(signals[key],95)
                record[f"{key}_max"]=np.max(signals[key])
        record["max_outlet_speed_m_s"]=max((np.hypot(float(c["vx_m_s"]),float(c["vy_m_s"])) for c in first),default=None)
        for name in ("datos","dumps","estados","logs","analysis"):
            record[f"{name}_bytes"]=sum(f.stat().st_size for f in (run.folder/name).rglob("*") if f.is_file())
        record["crossing_strip_bytes"]=(run.folder/"datos/franja_10us.dump.gz").stat().st_size
        grouped[record["condition"],record["seed"],record["dt_us"]]=record
        events[record["condition"],record["seed"],record["dt_us"]]=valid
        tables["runs"].append(record)
        tables["overlaps"].extend(overlaps(run))
        for name,rows in (("collective_windows",collective),("horizons",species_rows),("pause_summary",gaps),
                          ("avalanches",avalanches),("outlet_velocity",outlet)):
            tables[name].extend({"run_id":run.ident,**r} for r in rows)
        print(run.ident,flush=True)

    for (condition,seed,dt),current in grouped.items():
        baseline=grouped[condition,seed,.2]
        if dt==.2:
            continue
        result=dict(condition=condition,seed=seed,dt_us=dt,run_id=current["run_id"],reference=baseline["run_id"],
                    same_outcome=current["outcome"]==baseline["outcome"],
                    same_long_pause=(current["terminal_50"],current["resumptions_50"])==(baseline["terminal_50"],baseline["resumptions_50"]),
                    speedup=baseline["wall_s"]/current["wall_s"],
                    pause_delta_pp=100*(current["pause_fraction_50"]-baseline["pause_fraction_50"]))
        common=min(current["full_s"] or current["stop_s"],baseline["full_s"] or baseline["stop_s"])
        for label,metric in (("common_net_rate","global_rate"),("collective_rate","collective_rate"),
                             ("harmonic_v","harmonic_v"),("effective_occupancy","effective_occupancy")):
            a,b=current[metric],baseline[metric]
            if label=="common_net_rate":
                def count_at(step):
                    return sum(1 if c["direction"]=="descendente" else -1 for c in events[condition,seed,step]
                               if float(c["time_s"])<=common+1e-12)
                actual_n,reference_n=count_at(dt),count_at(.2)
                result.update(common_s=common,common_net_count=actual_n,common_reference_count=reference_n,
                              common_net_count_delta=actual_n-reference_n,
                              common_net_rate_delta_grains_s=(actual_n-reference_n)/common)
                a,b=(actual_n/common,reference_n/common) if reference_n>=30 else (None,None)
            result[f"{label}_delta_pct"]=100*(a/b-1) if a is not None and b else None
        if current["full_s"] and baseline["full_s"]:
            result["full_discharge_delta_s"]=current["full_s"]-baseline["full_s"]
            result["full_rate_delta_pct"]=100*(current["global_rate"]/baseline["global_rate"]-1)
        tables["timestep_comparisons"].append(result)

    pairs=(("A03","A01"),("A06","A05"),("B05","A03"),("B06","A03"),("C02","A03"),("C05","A06"))
    eta={}
    for treatment,control in pairs:
        for seed in (2026,2027):
            for dt in (.2,1.,5.):
                a,b=(grouped[c,seed,dt] for c in (treatment,control))
                keys=(treatment,control,seed,dt)
                exposure=min(a["full_s"] or a["stop_s"],b["full_s"] or b["stop_s"])
                def rate(case):
                    return sum(1 if c["direction"]=="descendente" else -1 for c in events[case,seed,dt]
                               if float(c["time_s"])<=exposure+1e-12)/exposure
                qa,qb=rate(treatment),rate(control)
                eta[keys]=100*(1-qa/qb) if qb*exposure>=30 else None
                ref=eta[treatment,control,seed,.2]
                tables["contrasts"].append(dict(treatment=treatment,control=control,seed=seed,dt_us=dt,common_s=exposure,
                    treatment_net=round(qa*exposure),control_net=round(qb*exposure),rate_difference_grains_s=qa-qb,
                    eta_pct=eta[keys],delta_vs_reference_pp=eta[keys]-ref if eta[keys] is not None and ref is not None else None,
                    matched_settled_dump=a["settled_sha256"]==b["settled_sha256"],
                    collective_eta_pct=100*(1-a["collective_rate"]/b["collective_rate"])
                    if a["collective_rate"] is not None and b["collective_rate"] else None))
    for seed in (2026,2027):
        values={dt:eta["A06","A05",seed,dt]-eta["A03","A01",seed,dt] for dt in (.2,1.,5.)}
        tables["aperture_contrast"].extend(dict(seed=seed,dt_us=dt,eta_difference_pp=value,
            delta_vs_reference_pp=value-values[.2]) for dt,value in values.items())
    for name,rows in tables.items():
        write_csv(out/f"{name}.csv",rows)


if __name__=="__main__":
    main()
