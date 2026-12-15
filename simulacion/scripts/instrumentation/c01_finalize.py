"""Consolidate C0.1 with run-level inference and empirical censor-aware tables."""
from collections import defaultdict
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import beta

from c01_analysis import THRESHOLDS, FOLLOWUP
from data import read_csv, write_csv, write_json
from events import survival
from summarize_archive import database, load


def as_number(value):
    return float(value) if value not in ("",None) else np.nan


def exact_interval(k,n,alpha=.05):
    return (float(beta.ppf(alpha/2,k,n-k+1)) if k else 0.,
            float(beta.ppf(1-alpha/2,k+1,n-k)) if k<n else 1.)


def empirical_survival(samples, grid):
    sort=np.sort(samples)
    return (len(sort)-np.searchsorted(sort,grid,side="right"))/len(sort)


def weighted_survival(samples, grid):
    rows=np.array([empirical_survival(values,grid) for values in samples if len(values)])
    return np.mean(rows,axis=0)


def restricted_mean(curve, limit):
    area,left,s=0.,0.,1.
    for row in curve:
        t=float(row["duration_s"])
        area+=max(0,min(t,limit)-left)*s
        if t>=limit:
            return area
        left,s=t,float(row["survival"])
    return area if s<1e-12 else None


def risk_rows(records, quantity, status, **labels):
    pairs=[(float(row[quantity]),status(row)) for row in records]
    curve=survival(pairs)
    for previous,current in zip(curve,curve[1:]):
        assert current["survival"]<=previous["survival"]+1e-12
    for r in curve:
        n=r["at_risk"]
        yield {**labels,**r,"n_events":len(pairs),"n_runs":len({row["run_id"] for row in records}),
               "hazard_at_event":r["resolved"]/n}


def scalar(rows,key):
    values=np.asarray([as_number(r.get(key)) for r in rows])
    values=values[np.isfinite(values)]
    return float(values.mean()) if len(values) else None


def group_distribution(intervals, runs):
    samples=defaultdict(list)
    labels={r["run_id"]:r for r in runs}
    for row in intervals:
        if row["basis"]=="downward" and row["boundary"]=="interior":
            samples[row["run_id"]].append(float(row["duration_s"]))
    outputs=[]
    for dd in sorted({float(r["D_over_d"]) for r in runs}):
        group={k:v for k,v in samples.items() if float(labels[k]["D_over_d"])==dd}
        if not group:
            continue
        values=np.concatenate(list(group.values()))
        grid=np.unique(np.r_[0,values])
        count=len(group)
        weighted=weighted_survival(list(group.values()),grid)
        pooled=empirical_survival(values,grid)
        available=np.asarray([empirical_survival(v,grid) for v in group.values()])
        rng=np.random.default_rng(2026)
        indices=rng.integers(0,count,size=(800,count))
        weights=np.stack([np.bincount(i,minlength=count)/count for i in indices])
        lower,upper=np.quantile(weights@available,[.025,.975],axis=0) if count>=3 else (np.full(len(grid),np.nan),)*2
        for x,s,p,lo,hi in zip(grid,weighted,pooled,lower,upper):
            outputs.append(dict(D_over_d=dd,dt_s=x,dt_tg=x/float(next(iter(labels.values()))["tg_s"]),n_runs=count,n_intervals=len(values),
                                equal_run_survival=s,event_weighted_survival=p,cluster_lo=lo if np.isfinite(lo) else None,
                                cluster_hi=hi if np.isfinite(hi) else None))
    return outputs


def aggregate(runs, pauses, metrics, avalanches, velocity, autocorr):
    risk,counts,results,energy=[],[],[],[]
    groups=defaultdict(list)
    for r in runs:
        groups[float(r["D_over_d"])].append(r)
    v={r["run_id"]:r for r in velocity if r["species"]=="all"}
    ac={r["run_id"]:r for r in autocorr if r["scope"]=="collective_interior" and r["estimator"]=="rectangular"
        and float(r["window_s"])==.1 and not r["lag_s"]}
    for dd,group in sorted(groups.items()):
        n=len(group)
        full=sum(r["outcome"]=="EXHAUSTED" for r in group)
        k_full_l,k_full_u=exact_interval(full,n)
        discharge=[{**r,"duration_s":float(r["full_s"] or r["observed_s"])} for r in group]
        risk.extend(risk_rows(discharge,"duration_s",lambda r:"resumed" if r["outcome"]=="EXHAUSTED" else
                              "competing" if r["outcome"]=="UPPER_ESCAPE" else "right_censored",
                              D_over_d=dd,basis="run",threshold_tg=None,kind="full_discharge"))
        for basis in ("downward","first"):
            for threshold in THRESHOLDS:
                local=[r for r in pauses if float(r["D_over_d"])==dd and r["basis"]==basis and float(r["threshold_tg"])==threshold]
                by_run=[r for r in metrics if float(r["D_over_d"])==dd and r["basis"]==basis and float(r["threshold_tg"])==threshold]
                post=[r for r in local if r["boundary"] in ("interior","terminal")]
                onset=[r for r in local if r["boundary"] in ("opening","whole")]
                pause_status=lambda r:r["end_state"]
                main=list(risk_rows(post,"duration_s",pause_status,D_over_d=dd,basis=basis,threshold_tg=threshold,kind="pause_post_flow"))
                risk.extend(main)
                risk.extend(risk_rows(onset,"duration_s",pause_status,D_over_d=dd,basis=basis,threshold_tg=threshold,kind="pause_opening"))
                risk.extend(risk_rows([p for p in post if p["end_state"]=="resumed"],"duration_s",pause_status,
                                      D_over_d=dd,basis=basis,threshold_tg=threshold,kind="pause_resolved_only"))
                av=[r for r in avalanches if float(r["D_over_d"])==dd and r["basis"]==basis and float(r["threshold_tg"])==threshold]
                av_status=lambda r:"right_censored" if r["right_censored"]=="True" else "resumed"
                av_curve=list(risk_rows(av,"size",av_status,D_over_d=dd,basis=basis,threshold_tg=threshold,kind="avalanche_all"))
                risk.extend(av_curve)
                risk.extend(risk_rows([a for a in av if a["opening_avalanche"]=="True"],"size",av_status,
                                      D_over_d=dd,basis=basis,threshold_tg=threshold,kind="avalanche_opening"))
                run_counts=[int(r["pauses"]) for r in by_run]
                for k in range(max(run_counts,default=0)+2):
                    observed=sum(c>=k for c in run_counts)
                    lo,hi=exact_interval(observed,n)
                    counts.append(dict(D_over_d=dd,basis=basis,threshold_tg=threshold,k=k,probability=observed/n,
                                       interval_lo=lo,interval_hi=hi,n_runs=n))
                arrest=sum(r["operational_arrest"]=="True" for r in by_run)
                arrest_lo,arrest_hi=exact_interval(arrest,n)
                any_pause=sum(c>0 for c in run_counts)
                any_lo,any_hi=exact_interval(any_pause,n)
                completed=[a for a in av if a["right_censored"]=="False"]
                cap=200
                known=[min(cap,int(a["size"])) for a in av]
                compatible=[cap if a["right_censored"]=="True" else min(cap,int(a["size"])) for a in av]
                med=next((v["duration_s"] for v in main if v["survival"]<=.5),None)
                row=dict(D_over_d=dd,basis=basis,threshold_tg=threshold,n_runs=n,n_full=full,full_probability=full/n,
                        full_lo=k_full_l,full_hi=k_full_u,full_time_mean_s=scalar(group,"full_s"),
                        total_flow_grains_s=scalar(group,"mean_flow_grains_s"),
                        active_flow_grains_s=scalar(group,"active_gross_flow_grains_s"),
                        collective_flow_grains_s=scalar(group,"collective_flow_grains_s"),
                        mean_outlet_speed_m_s=scalar([v[r["run_id"]] for r in group],"mean_speed_m_s"),
                        collective_cv_100ms=scalar([ac[r["run_id"]] for r in group if r["run_id"] in ac],"cv"),
                        pauses_per_1000=scalar(by_run,"pauses_per_1000"),pause_fraction=scalar(by_run,"pause_fraction"),
                        any_pause=any_pause/n,any_lo=any_lo,any_hi=any_hi,
                        operational_arrest=arrest/n,arrest_lo=arrest_lo,arrest_hi=arrest_hi,n_arrest=arrest,
                        n_postflow_pauses=len(post),n_resolved=sum(r["end_state"]=="resumed" for r in post),
                        n_censored=sum(r["end_state"]=="right_censored" for r in post),
                        duration_median_km_s=med,mean_pause_restricted_200ms_s=restricted_mean(main,.2) if main else None,
                        n_avalanches=len(av),n_avalanche_observed=len(completed),avalanche_mean_resolved=scalar(completed,"size"),
                        avalanche_mean_restricted=restricted_mean(av_curve,cap) if av_curve else None,
                        avalanche_mean_cap_lower=float(np.mean(known)) if known else None,
                        avalanche_mean_cap_upper=float(np.mean(compatible)) if compatible else None,
                        interruptions_per_grain=len(completed)/sum(int(a["size"]) for a in av) if av else None,
                        population_at_end=scalar(group,"final_above"))
                for horizon in FOLLOWUP:
                    # Aalen–Johansen incidence uses the recorded follow-up and right censoring.
                    candidate=[r for r in main if r["duration_s"]<=horizon]
                    row[f"recovery_incidence_{round(horizon*1000)}ms"]=candidate[-1]["resolution_incidence"] if candidate else (0. if main else None)
                results.append(row)
    return results,counts,risk


def energy_relations(work,runs, aperture):
    rows=[]
    for r in runs:
        folder=work/"derived/runs"/r["run_id"]
        energy=read_csv(folder/"energy_summary.csv")
        pauses=[p for p in read_csv(folder/"pauses.csv") if p["basis"]=="downward" and float(p["threshold_tg"])==50] if (folder/"pauses.csv").exists() else []
        candidates=[z for z in energy if float(z["time_s"])<=float(r["flow_exposure_s"])
                    and not any(float(p["start_s"])<float(z["time_s"])<float(p["end_s"]) for p in pauses)]
        tg=float(r["tg_s"])
        for region in ("system","above","neck","R1"):
            s=[z for z in candidates if z["region"]==region and abs(float(z["time_s"])*100-round(float(z["time_s"])*100))<1e-7]
            if not s:
                # Preserve actual phase-offset native points at 10 ms for the rare shifted trajectory.
                s=[z for z in candidates if z["region"]==region]
            for label,k in (("kinetic","per_grain_mgd"),("fluctuation","fluctuation_per_grain_mgd")):
                m=scalar(s,k)
                mean=next(x["avalanche_mean_restricted"] for x in aperture if x["D_over_d"]==float(r["D_over_d"])
                          and x["basis"]=="downward" and x["threshold_tg"]==50)
                rows.append(dict(run_id=r["run_id"],D_over_d=float(r["D_over_d"]),region=region,energy_definition=label,
                                 active_snapshots=len(s),energy_per_grain_mgd=m,sqrt_energy_mgd=math.sqrt(m) if m is not None else None,
                                 ln_restricted_avalanche_mean=math.log(mean) if mean and mean>0 else None,tg_s=tg))
    return rows


def run_level_summary(runs, metrics, velocity, autocorr):
    opens=sorted({float(r["D_over_d"]) for r in runs})
    values=defaultdict(dict)
    def include(record, names):
        for metric in names:
            val=as_number(record.get(metric))
            if np.isfinite(val):
                values[float(record["D_over_d"]),metric][int(record["seed"])]=val
    for row in runs:
        include(row,("full_s","mean_flow_grains_s","active_gross_flow_grains_s","collective_flow_grains_s",
                     "final_above","active_neck_kinetic_per_grain_mgd"))
    for row in metrics:
        if row["basis"]=="downward" and float(row["threshold_tg"])==50:
            include(row,("pause_fraction","pauses_per_1000","maximum_pause_s"))
    for row in velocity:
        if row["species"]=="all":
            include(row,("mean_speed_m_s","v_h","rms_vertical"))
    for row in autocorr:
        if row["scope"]=="collective_interior" and row["estimator"]=="rectangular" and float(row["window_s"])==.10 and not row["lag_s"]:
            include(row,("cv",))
    rows,paired=[],[]
    rng=np.random.default_rng(20261209)
    for (dd,key),group in sorted(values.items()):
        sample=np.array(list(group.values()))
        q25,median,q75=np.quantile(sample,[.25,.5,.75])
        rows.append(dict(D_over_d=dd,observable=key,n_runs=len(sample),mean=float(sample.mean()),
                         median=median,q25=q25,q75=q75,minimum=sample.min(),maximum=sample.max()))
        reference=values.get((opens[-1],key),{})
        common=sorted(group.keys()&reference.keys())
        if dd==opens[-1] or not common:
            continue
        delta=np.array([group[s]-reference[s] for s in common])
        interval=np.quantile(rng.choice(delta,size=(2000,len(delta)),replace=True).mean(axis=1),[.025,.975]) if len(delta)>=3 else (None,None)
        paired.append(dict(D_over_d=dd,reference_D_over_d=opens[-1],observable=key,n_pairs=len(common),
                           mean_paired_difference=float(delta.mean()),interval_lo=interval[0],interval_hi=interval[1],
                           pairs=" ".join(map(str,common)),conditional_on_full_discharge=key=="full_s"))
    return rows,paired


def build(work):
    derived=work/"derived"
    tables={name:load(derived,name) for name in ("run_summary","intervals","pauses","avalanches","pause_metrics","velocity","flow_acf","pause_energy")}
    runs=tables["run_summary"]
    manifest=read_csv(work/"campaign_manifest.csv")
    assert len(manifest)==len(runs)==50 and all(r["quality_status"]=="VERIFIED" for r in manifest)
    assert len({r["settled_sha256"] for r in runs})==50
    assert all(sum(r["D_over_d"]==dd for r in runs)==5 for dd in {r["D_over_d"] for r in runs})
    aperture,counts,risk=aggregate(runs,tables["pauses"],tables["pause_metrics"],tables["avalanches"],tables["velocity"],tables["flow_acf"])
    gaps=group_distribution(tables["intervals"],runs)
    energy=energy_relations(work,runs,aperture)
    descriptive,paired=run_level_summary(runs,tables["pause_metrics"],tables["velocity"],tables["flow_acf"])
    products={**tables,"aperture_summary":aperture,"pause_count_survival":counts,"survival":risk,
              "intercrossing_survival":gaps,"energy_summary":energy,"run_level_distribution":descriptive,
              "paired_bootstrap":paired}
    for name,rows in products.items():
        write_csv(derived/f"{name}.csv",rows)
    from c01_figures import render
    from c01_report import report
    figure_paths=render(work,runs,products)
    report(work,runs,products,figure_paths)
    extras={n:derived/f"{n}.csv" for n in products if n!="energy_summary"}
    extras["energy_relations"]=derived/"energy_summary.csv"
    extras["campaign_manifest"]=work/"campaign_manifest.csv"
    extras["reuse_audit"]=work/"reuse_audit.csv"
    for name in ("legacy_control_inventory","proposal_C02"):
        if (work/f"{name}.csv").is_file():
            extras[name]=work/f"{name}.csv"
    with TemporaryDirectory(prefix=".database-build-",dir=derived) as folder:
        staging=Path(folder)
        (staging/"runs").symlink_to((derived/"runs").resolve(),target_is_directory=True)
        sizes=database(staging,extras)
        (staging/"observables.sqlite").replace(derived/"observables.sqlite")
    write_json(work/"database_tables.json",sizes)
    print("C0.1 ANALYSIS COMPLETE",flush=True)


if __name__=="__main__":
    build(Path(sys.argv[1]))
