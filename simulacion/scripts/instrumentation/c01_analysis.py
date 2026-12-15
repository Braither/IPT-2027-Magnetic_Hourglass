"""Per-run C0.1 analysis using the existing detector, M1–M3 and energy definitions."""
from pathlib import Path

import numpy as np
from scipy.signal import correlate
from scipy.special import ndtr

from check_resolution import m1
from data import ROOT, Run, final_balance, read_csv, write_csv, write_json
from events import interval_catalog, load_crossings, outlet_velocities, population_windows
from review_snapshots import read_native
from review_sensitivity import characterize
from spatial import add_pair_values, cell_velocity, contact_state

THRESHOLDS=(.25,.5,1,2,5,10,50)
WINDOWS=(.005,.010,.020,.050,.100,.200)
FOLLOWUP=(.05,.1,.2,.5)
REGIONS=("system","above","neck","R1","R2","R3")


def crossings_at_campaign_resolution(run, reused):
    original=load_crossings(run)
    if not reused:
        return original
    native=float(run.metadata["crossing_interval_s"])
    m1.DT,m1.OPENING=run.dt,run.opening
    replay,_=m1.detect(run.folder/"datos/franja_10us.dump.gz",run.t0,round(native/run.dt),round(.0001/native))
    ids=lambda events: {int(e["particle_id"]) for e in events if str(e["first_crossing"])=="True"}
    if ids(original)!=ids(replay):
        raise ValueError("The archived control changed first crossing IDs at the campaign cadence")
    return [{**e,"first_crossing":str(e["first_crossing"]),"in_opening":str(e["in_opening"]),
             "species":"magnetic" if run.species[e["particle_id"]]==1 else "normal"}
            for e in replay if -1e-10<=e["time_s"]<=run.stop+1e-10]


def flow_estimates(grid, times, sign, width, stop):
    """Use equal nominal widths for a box and a Gaussian with sigma = width/2."""
    left=np.maximum(0,grid-width/2)
    right=np.minimum(stop,grid+width/2)
    prefix=np.r_[0,np.cumsum(sign)]
    rect=(prefix[np.searchsorted(times,right,side="right")]-prefix[np.searchsorted(times,left)])/np.maximum(right-left,1e-15)
    sigma=width/2
    relative=(grid[:,None]-times[None,:])/sigma
    area=ndtr((stop-grid)/sigma)-ndtr(-grid/sigma)
    gauss=np.sum(np.exp(-.5*relative**2)*sign,axis=1)/(np.sqrt(2*np.pi)*sigma*area)
    return rect,gauss


def population_context(signals, times):
    look=np.clip(np.searchsorted(signals["time_s"],np.asarray(times)+1e-10,side="right")-1,0,len(signals["above"])-1)
    return signals["above"][look].astype(int)


def flow_products(times, sign, stop, signals, window):
    grid=np.arange(0,stop+1e-10,.001)
    remaining=population_context(signals,grid)
    prefix=np.r_[0,np.cumsum(sign)]
    net=prefix[np.searchsorted(times,grid+1e-12,side="right")]
    series=[{"time_s":float(t),"remaining":int(n),"cumulative_net":int(k)} for t,n,k in zip(grid,remaining,net)]
    estimates,autocorr=[],[]
    for width in WINDOWS:
        for label,values in zip(("rectangular","gaussian"),flow_estimates(grid,times,sign,width,stop)):
            estimates.extend(dict(time_s=float(t),window_s=width,estimator=label,q_grains_s=float(q),remaining=int(n))
                             for t,q,n in zip(grid,values,remaining))
            periods=[("whole",values)]
            if window["window_complete"]:
                lower=window["start_s"]+width/2
                upper=window["end_s"]-width/2
                periods.append(("collective_interior",values[(grid>=lower)&(grid<=upper)]))
            for scope,scope_values in periods:
                n=len(scope_values)
                if not n:
                    continue
                mean=float(np.mean(scope_values))
                sd=float(np.std(scope_values))
                autocorr.append(dict(window_s=width,estimator=label,scope=scope,n=n,lag_s=None,
                                     mean=mean,sd=sd,cv=sd/mean if mean>0 else None))
                if n<3 or sd==0:
                    continue
                yy=scope_values-mean
                ac=correlate(yy,yy,mode="full",method="fft")[n-1:]
                ac=ac/ac[0]
                autocorr.extend(dict(window_s=width,estimator=label,scope=scope,n=n,lag_s=k*.001,acf=float(ac[k]))
                                for k in range(min(n,501)))
    return series,estimates,autocorr


def regional_energy(run, snapshots):
    rows=[]
    for snap in snapshots:
        p,v,m,rad=(snap[k] for k in ("pos","vel","mass","radius"))
        mean,*_=cell_velocity(p,v,m,3*run.diameter)
        pairs,_,_,elastic=contact_state(p,rad,run.metadata["physical"]["young_Pa"],run.metadata["physical"]["poisson"])
        terms={"kt_J":.5*m*np.sum(v*v,axis=1),
               "kr_J":.2*m*rad**2*np.sum(snap["omega"]**2,axis=1),
               "kf_J":.5*m*np.sum((v-mean)**2,axis=1),
               "ug_J":m*run.gravity*p[:,1],"hertz_elastic_J":add_pair_values(len(p),pairs,elastic)}
        for region in REGIONS:
            mask=snap["masks"][region]
            n=int(mask.sum())
            values={k:float(x[mask].sum()) for k,x in terms.items()}
            kinetic=values["kt_J"]+values["kr_J"]
            rows.append(dict(time_s=snap["time"],region=region,n=n,**values,ktotal_J=kinetic,
                             per_grain_mgd=kinetic/(n*run.energy) if n else None,
                             fluctuation_per_grain_mgd=values["kf_J"]/(n*run.energy) if n else None,
                             speed_m_s=float(np.linalg.norm(v[mask],axis=1).mean()) if n else None))
    return rows


def event_catalog(times, net_times, net_sign, stop, outcome, tg, signals, raw_energy, basis):
    segments=interval_catalog(times.tolist(),stop,outcome)
    intervals=[dict(start_s=a,end_s=b,duration_s=length,duration_tg=length/tg,boundary=boundary,
                    end_state=ending,basis=basis,remaining=int(population_context(signals,[a])[0]))
               for a,b,length,boundary,ending in segments]
    energy={name:[r for r in raw_energy if r["region"]==name] for name in REGIONS}
    phase_energy={key:(np.array([r["time_s"] for r in seq]),
                       np.array([r["per_grain_mgd"] if r["per_grain_mgd"] is not None else np.nan for r in seq]))
                  for key,seq in energy.items()}
    prefix=np.r_[0,np.cumsum(net_sign)]
    net_count=lambda a,b:int(prefix[np.searchsorted(net_times,b,side="right")]-prefix[np.searchsorted(net_times,a,side="left")])
    pauses,avalanches,summaries,phases=[],[],[],[]
    for threshold in THRESHOLDS:
        marked=[p for p in intervals if p["duration_s"]>=threshold*tg-1e-12]
        duration=sum(p["duration_s"] for p in marked)
        active=max(0,stop-duration)
        boundaries=[]
        for index,p in enumerate(marked):
            a,b=p["start_s"],p["end_s"]
            use=p["end_state"]=="resumed"
            follow=min(.1,max(0,stop-b)) if use else 0.
            after=int(np.searchsorted(times,b+follow,side="right")-np.searchsorted(times,b+1e-10,side="right")) if use else None
            next_pause=marked[index+1]["start_s"] if index+1<len(marked) else None
            record={**p,"threshold_tg":threshold,"event_n":index,"descents_at_start":int(np.searchsorted(times,a,side="right")),
                    "followup_s":follow,"extra_descents_100ms":after,
                    "sustained":after>=10 if use and (follow>=.1-1e-10 or after>=10) else None,
                    "next_pause_after_end_s":next_pause-b if next_pause is not None else None}
            for phase,lo,hi in (("before",max(0,a-.02),a),("pause",a,b),
                                ("recovery",b,min(stop,b+.01) if use else b),
                                ("after",min(stop,b+.01) if use else b,min(stop,b+.04) if use else b)):
                if hi<=lo:
                    continue
                record[f"net_rate_{phase}"]=net_count(lo,hi)/(hi-lo)
                for region,(tt,ee) in phase_energy.items():
                    picked=ee[(tt>=lo)&(tt<hi)&np.isfinite(ee)]
                    phases.append(dict(basis=basis,threshold_tg=threshold,event_n=index,phase=phase,region=region,
                                       n=len(picked),kinetic_per_grain_mgd=float(np.mean(picked)) if len(picked) else None,
                                       start_s=lo,end_s=hi))
            pauses.append(record)
            if p["boundary"]=="interior":
                boundaries.append(int(np.searchsorted(times,a,side="right")))
        if len(times):
            ends=[*boundaries,len(times)]
            for j,(lo,hi) in enumerate(zip([0,*boundaries],ends)):
                a,b=float(times[lo]),float(times[hi-1])
                terminal_after=j==len(ends)-1
                terminal_pause=terminal_after and bool(marked and marked[-1]["boundary"]=="terminal")
                reason="pause_observed" if not terminal_after or terminal_pause else outcome
                tt,ee=phase_energy["neck"]
                inside=ee[(tt>=a)&(tt<=b)&np.isfinite(ee)]
                avalanches.append(dict(basis=basis,threshold_tg=threshold,sequence=j,opening_avalanche=j==0,
                    start_s=a,end_s=b,duration_s=b-a,size=hi-lo,net_size=net_count(a,b),
                    remaining_at_start=int(population_context(signals,[a])[0]),right_censored=reason!="pause_observed",
                    end_reason=reason,mean_grains_s=(hi-lo)/(b-a) if hi-lo>1 and b>a else None,
                    neck_kinetic_per_grain_mgd=float(np.mean(inside)) if len(inside) else None))
        summaries.append(dict(basis=basis,threshold_tg=threshold,pauses=len(marked),
                    active_s=active,pause_fraction=duration/stop,
                    pauses_per_1000=len(marked)*1000/len(times) if len(times) else None,
                    pauses_per_active_s=len(marked)/active if active>0 else None,
                    maximum_pause_s=max((p["duration_s"] for p in marked),default=0.),
                    recoveries=sum(p["end_state"]=="resumed" for p in marked),
                    end_censored=sum(p["end_state"]=="right_censored" for p in marked),
                    operational_arrest=any(p["end_state"]=="right_censored" for p in marked),
                    resolved_median_s=float(np.median([p["duration_s"] for p in marked if p["end_state"]=="resumed"]))
                    if any(p["end_state"]=="resumed" for p in marked) else None))
    return intervals,pauses,avalanches,summaries,phases


def analyze(row, work):
    run=Run.load(ROOT/row["result_path"])
    dest=work/"derived/runs"/run.ident
    if (dest/"manifest.json").exists():
        return
    events=crossings_at_campaign_resolution(run,row["status"]=="REUSED")
    accepted=[e for e in events if e["in_opening"]=="True"]
    first,velocity=outlet_velocities(run,events)
    downs=np.array([float(e["time_s"]) for e in accepted if e["direction"]=="descendente"])
    ts=np.array([float(e["time_s"]) for e in accepted])
    signs=np.array([1 if e["direction"]=="descendente" else -1 for e in accepted],dtype=int)
    signals=run.measurements()
    full=run.metadata.get("discharge_time_s")
    stop=max(float(full),float(ts[-1]) if len(ts) else 0.) if full is not None else run.stop
    windows=population_windows(run,signals,first)
    collective=next(w for w in windows if w["species"]=="all" and w["fraction_start"]==.85 and w["fraction_end"]==.30)
    series,flow,acf=flow_products(ts,signs,stop,signals,collective)
    snaps=read_native(run)
    energy=regional_energy(run,snaps)
    catalog={name:event_catalog(time,ts,signs,stop,run.outcome,run.tg,signals,energy,name)
             for name,time in (("downward",downs),("first",np.asarray([float(e["time_s"]) for e in first])))}
    intervals,pauses,avalanches,pause_metrics,phases=([
        r for parts in catalog.values() for r in parts[index]] for index in range(5))
    assert len([e for e in catalog["downward"][0] if e["boundary"]=="interior"])==max(0,len(downs)-1)
    assert all(x["duration_s"]>=-1e-9 for x in intervals)
    for name,times in (("downward",downs),("first",first)):
        for threshold in THRESHOLDS:
            assert sum(a["size"] for a in avalanches if a["basis"]==name and a["threshold_tg"]==threshold)==len(times)
    for row_e in energy:
        assert all(row_e[k]>=0 for k in ("kt_J","kr_J","kf_J","hertz_elastic_J"))
    exposure=max(stop,1e-12)
    reference=next(x for x in pause_metrics if x["basis"]=="downward" and x["threshold_tg"]==50)
    gaps=[p for p in pauses if p["basis"]=="downward" and p["threshold_tg"]==50]
    active=reference["active_s"]
    # A crossing at either side of a pause belongs to active flow.
    inside_pause=sum(int(np.searchsorted(downs,p["end_s"],side="left")-
                         np.searchsorted(downs,p["start_s"],side="right")) for p in gaps)
    active_kn=[x["per_grain_mgd"] for x in energy if x["region"]=="neck" and x["per_grain_mgd"] is not None
               and x["time_s"]<stop and not any(p["start_s"]<x["time_s"]<p["end_s"] for p in gaps)]
    runinfo=dict(condition=row["condition_id"],seed=row["mechanical_seed"],D_over_d=float(row["opening_over_d"]),
                 D_m=run.opening,tg_s=run.tg,source=row["result_path"],outcome=run.outcome,full_s=full,
                 observed_s=run.stop,flow_exposure_s=stop,first=len(first),down=len(downs),up=int((signs<0).sum()),
                 net=int(signs.sum()),mean_flow_grains_s=int(signs.sum())/exposure,
                 active_gross_flow_grains_s=(len(downs)-inside_pause)/active if active>1e-12 else None,
                 collective_flow_grains_s=collective.get("Q_count"),active_neck_kinetic_per_grain_mgd=float(np.mean(active_kn)) if active_kn else None,
                 wall_s=float(row["wall_time_s"]) if row["wall_time_s"] else None,
                 storage_bytes=int(row["storage_bytes"]) if row["storage_bytes"] else None,
                 initial_sha256=row["initial_sha256"],settled_sha256=row["verified_settled_sha256"],
                 species_sha256=row["species_sha256"],**final_balance(run))
    tables=dict(run_summary=[runinfo],crossings=events,flow_series=series,flow_windows=flow,flow_acf=acf,
                intervals=intervals,pauses=pauses,avalanches=avalanches,pause_metrics=pause_metrics,
                energy_summary=energy,pause_energy=phases,population_windows=windows,velocity=velocity,
                global_signals=[dict(zip(signals,values)) for values in zip(*signals.values())])
    if row["validation_run"]=="True" and len(snaps)>=12:
        cadence=float(run.metadata["output"]["global_period_s"])*1e3
        matrix,occupancy=characterize(run,snaps,cadence,tuple(s for s in (2,5,10,20) if s>=cadence))
        tables.update(sensitivity=matrix,cell_occupancy=occupancy)
    dest.mkdir(parents=True,exist_ok=True)
    for name,records in tables.items():
        write_csv(dest/f"{name}.csv",[{**r,"run_id":run.ident,"D_over_d":runinfo["D_over_d"],"seed":row["mechanical_seed"]} for r in records])
    write_json(dest/"manifest.json",{"run_id":run.ident,"rows":{k:len(v) for k,v in tables.items()}})
    print(f"ANALYZED {run.ident} intervals={len(intervals)}",flush=True)


def finalize(work):
    from c01_finalize import build
    build(work)
