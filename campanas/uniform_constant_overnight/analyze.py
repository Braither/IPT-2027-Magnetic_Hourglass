"""Analyze the available matched blocks without changing or running DEM."""
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
import gzip
import json
import math
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from launch import CONDITIONS, D, DT, HERE, OPENING, PLAN, campaign, csv_out

TG = math.sqrt(D/9.81)
EPS = 1e-9
THRESHOLDS = (1, 10, 50)


def summarize(row, output):
    folder = Path(row["result_path"])
    meta = json.loads((folder/"run.json").read_text())
    series = [list(map(float,line.split())) for line in (folder/"datos/descarga.dat").read_text().splitlines()
              if line.strip() and not line.startswith("#")]
    stop = min(2.,float(meta["observed_time_s"]))
    end = float(meta["observed_time_s"])
    times = [r[0] for r in series]
    above = int(series[max(0,bisect_right(times,stop+EPS)-1)][2])
    complete = meta["termination_reason"]=="EXHAUSTED" and (end<=2+EPS or above==0)
    species = {int(r["id"]):r["type"] for r in campaign.read_csv(folder/"estados/especies.csv")}
    ident = row["planned_run_id"]
    events = [dict(run_id=ident, species=species[int(r["particle_id"])],
                   phase="primary" if float(r["time_s"])<=stop+EPS else "followup", **r)
              for r in campaign.read_csv(folder/"datos/eventos_cruce.csv")]
    event_columns=("run_id","species","phase","event_id","time_s","particle_id","direction","first_crossing",
                   "x_cross_m","vx_m_s","vy_m_s","in_opening")
    if events or (folder/"datos/eventos_cruce.csv").exists():
        csv_out(output/"events"/f"{ident}.csv", events,event_columns)
    physical = [r for r in events if r["in_opening"]=="True" and float(r["time_s"])>=-EPS]
    down = [max(0.,float(r["time_s"])) for r in physical if r["direction"]=="descendente"]
    main = [t for t in down if t<=stop+EPS]
    primary_events = [r for r in physical if float(r["time_s"])<=stop+EPS]
    first = [float(r["time_s"]) for r in primary_events if r["first_crossing"]=="True"]
    gap_data = []
    primary_gaps = []
    landmark = next((t for t in down if t>stop+EPS),None)
    follow_start = main[-1] if main else 0.
    follow_end = min(end, landmark+.1 if landmark is not None and landmark<=follow_start+1+EPS else max(stop,follow_start+1))
    if complete:
        follow_end = stop
    intervals = [(a,b,False,"between") for a,b in zip(down,down[1:])]
    if down and not (meta["termination_reason"]=="EXHAUSTED"):
        intervals.append((down[-1],end,True,"terminal"))
    if not down:
        intervals.append((0.,end,True,"arrest_from_opening"))
    pause_union = []
    for a,b,censored,kind in intervals:
        if a>follow_end+EPS:
            continue
        measured_end = min(b,follow_end)
        duration = measured_end-a
        if duration<=EPS:
            continue
        primary_age = min(stop,measured_end)-a if a<stop else 0.
        primary_censored = censored or b>stop+EPS
        gap = dict(run_id=ident,condition=row["condition_id"],start_s=a,end_s=measured_end,duration_s=duration,
                   duration_tg=duration/TG,primary_age_s=primary_age,origin="primary" if a<stop else "followup",
                   kind=kind,censored=censored or b>follow_end+EPS,primary_censored=primary_censored,
                   first_descents_before=bisect_right(first,a+EPS),
                   grains_above_at_start=int(series[max(0,bisect_right(times,a+EPS)-1)][2]),
                   reached_1s=duration>=1-EPS)
        gap_data.append(gap)
        if primary_age>EPS:
            primary_gaps.append(gap)
            if primary_age>=10*TG-EPS:
                pause_union.append((a,min(stop,measured_end)))
    def rate(start, finish):
        exposure = finish-start-sum(max(0,min(finish,b)-max(start,a)) for a,b in pause_union)
        net = 0
        for e in primary_events:
            t = float(e["time_s"])
            if start-EPS<=t<=finish+EPS and not any(a+EPS<t<b-EPS for a,b in pause_union):
                net += 1 if e["direction"]=="descendente" else -1
        return net/exposure if exposure>EPS else None

    net = sum(1 if e["direction"]=="descendente" else -1 for e in primary_events)
    if main:
        first_delay = main[0]
    else:
        first_delay = None
    w85 = next((r[0] for r in series if r[0]<=stop+EPS and r[2]<=1020),None)
    w30 = next((r[0] for r in series if r[0]<=stop+EPS and r[2]<=360),None)
    long_primary = [g for g in primary_gaps if g["primary_age_s"]>=50*TG-EPS]
    shared = dict(run_id=ident,block=int(row["block"]),condition=row["condition_id"],outcome=meta["termination_reason"],
                  primary_stop_s=stop,engine_end_s=end,primary_above=above,complete=complete,
                  discharge_s=(main[-1] if complete and net==1200 else stop),discharge_censored=not complete,
                  first_delay_s=first_delay,first_delay_censored=not main,arrest_at_opening=not main and above>0,
                  net=net,gross_descents=len(main),first_descents=len(first),net_mean=net/stop,active=rate(0.,stop),
                  active_85_30=rate(w85,w30) if w85 is not None and w30 is not None else None,
                  pause_fraction_10=sum(b-a for a,b in pause_union)/stop,
                  blocked_at_cut=above>0 and stop-follow_start>=50*TG-EPS,
                  primary_open_age_s=stop-follow_start if above>0 else None,
                  followup_end_s=follow_end if not complete and stop>=2-EPS else None,
                  followup_first_descent_s=landmark if not complete and follow_start+1+EPS>=(landmark or math.inf) else None,
                  followup_additional_100ms=None,followup_sustained=None,followup_classification_limited=None,
                  recovered_long=sum(g["duration_s"]<1-EPS and not g["censored"] for g in long_primary),
                  exposed_first_descents=len(first))
    if shared["followup_first_descent_s"] is not None:
        t = landmark
        extra = sum(t+EPS<x<=t+.1+EPS for x in down)
        sustained = extra>=10
        limited = not sustained and (end<t+.1-EPS or above<11)
        shared.update(followup_additional_100ms=extra,followup_sustained=sustained if not limited else None,
                      followup_classification_limited=limited)
    for threshold in THRESHOLDS:
        count=sum(g["primary_age_s"]>=threshold*TG-EPS for g in primary_gaps)
        shared[f"pauses_{threshold}tg"]=count
        shared[f"pauses_{threshold}tg_per_1000_descents"]=1000*count/len(main) if main else None
    first_pause = long_primary[0]["first_descents_before"] if long_primary else None
    for n in (200,600,1200):
        shared[f"J{n}"] = (int(first_pause<n) if first_pause is not None
                           else 0 if len(first)>=n or complete else None)
    return shared, gap_data


def median(values):
    result = [x for x in values if x is not None]
    return statistics.median(result) if result else None


def survival(values):
    groups=defaultdict(lambda:[0,0])
    for duration, censored in values:
        groups[duration][int(censored)]+=1
    risk,prob=len(values),1.
    xs,ys=[0.],[1.]
    for duration,(events,censored) in sorted(groups.items()):
        prob *= 1-events/risk
        xs.append(duration)
        ys.append(prob)
        risk-=events+censored
    return xs,ys


def plot(out, tables, pairs, gaps):
    conds=[c for c,_,_ in CONDITIONS]
    colors=dict(H="#175a91",V="#bd5527",C="#535353")
    fig,axs=plt.subplots(1,3,figsize=(13,4),sharey=True,layout="constrained")
    for ax,key,title in zip(axs,("relative_mean","relative_active","relative_window"),("Whole-discharge net","Active net","Active net, 85–30%")):
        ax.axhline(1,color=".55",lw=1)
        for sign in ("H","V"):
            for bo in (10,20,30):
                vals=[p[key] for p in pairs if p["condition"]==f"{sign}{bo}" and p[key] is not None]
                x=bo+(-.65 if sign=="H" else .65)
                if vals:
                    ax.scatter([x]*len(vals),vals,s=15,alpha=.25,color=colors[sign])
                    ax.scatter(x,statistics.median(vals),s=36,color=colors[sign])
                    ax.annotate(f"{sign} n={len(vals)}",(x,statistics.median(vals)),xytext=(0,7),textcoords="offset points",
                                ha="center",fontsize=7,color=colors[sign])
        ax.set(title=title,xlabel="Magnetic Bond",xticks=[10,20,30])
    axs[0].set_ylabel("Ratio to matched control")
    fig.savefig(out/"01_relative_flow.png",dpi=180)
    plt.close(fig)

    fig,axs=plt.subplots(1,2,figsize=(13,4.8),layout="constrained")
    x=np.arange(len(conds))
    for i,(key,label) in enumerate([*((f"preps_{t}tg",f"{t} tg") for t in THRESHOLDS),("blocked_at_cut","Blocked at cutoff")]):
        den=[r["valid"] for r in tables]
        vals=[r[key] for r in tables]
        pos=x+(i-1.5)*.19
        heights=[y/n if n else 0 for y,n in zip(vals,den)]
        axs[0].bar(pos,heights,.18,label=label)
        for a,b,y,n in zip(pos,heights,vals,den):
            if n: axs[0].text(a,b+.025,f"{y}/{n}",ha="center",fontsize=7,rotation=45)
    width=.34
    for offset,key,label,color in ((-width/2,"at_least_1s","Reached 1 s","#603e88"),
                                  (width/2,"recovered_before_1s","Recovered before 1 s","#3c8875")):
        ratios=[r[key]/r["long_classified"] if r["long_classified"] else 0 for r in tables]
        axs[1].bar(x+offset,ratios,width,label=label,color=color)
        for a,b,r in zip(x+offset,ratios,tables):
            if r["long_classified"]:
                axs[1].text(a,b+.025,f"{r[key]}/{r['long_classified']}",ha="center",fontsize=7,rotation=45)
    for ax,title in zip(axs,("Preparations with a pause by 2 s","Long pauses with classified persistence")):
        ax.set(title=title,xticks=x,xticklabels=conds,ylim=(0,1.18),ylabel="Observed fraction")
        ax.legend(fontsize=8,loc="upper left")
    fig.savefig(out/"02_interruptions.png",dpi=180)
    plt.close(fig)

    fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout="constrained")
    cmap=plt.get_cmap("tab10")
    curve=[]
    for i,condition in enumerate(conds):
        subset=[g for g in gaps if g["condition"]==condition and g["primary_age_s"]>0 and g["kind"]!="arrest_from_opening"]
        means={}
        for run in {g["run_id"] for g in subset}:
            resolved=[g["primary_age_s"] for g in subset if g["run_id"]==run and not g["primary_censored"]]
            if resolved:
                means[run]=statistics.mean(resolved)
        for ax,norm in zip(axs,(False,True)):
            samples=[(g["primary_age_s"]/(means[g["run_id"]] if norm else TG),g["primary_censored"])
                     for g in subset if not norm or g["run_id"] in means]
            if samples:
                xx,yy=survival(samples)
                curve.extend(dict(condition=condition,scale="run_mean" if norm else "gravity_time",
                                  duration=x,survival=y) for x,y in zip(xx,yy))
                color=".25" if i==0 else cmap(i-1)
                ax.step(xx[1:],np.where(np.array(yy[1:])>0,yy[1:],np.nan),where="post",label=condition,color=color)
                censored_times=sorted({duration for duration,censored in samples if censored})
                heights=[yy[bisect_right(xx,t)-1] for t in censored_times]
                ax.scatter(censored_times,heights,color=color,marker="+",s=20)
    for ax,title in zip(axs,("Interval / gravity time","Interval / run mean of resolved intervals")):
        ax.set(xscale="log",yscale="log",xlabel=title,ylabel="Empirical survival")
        if ax.lines: ax.legend(ncol=2,fontsize=8)
    csv_out(out/"survival_curves.csv",curve)
    fig.savefig(out/"03_interval_survival.png",dpi=180)
    plt.close(fig)


def microscopy(out, rows, summaries, gaps):
    candidates=[]
    valid={r["planned_run_id"]:r for r in rows if r["status"] in {"VALID","REUSED"}}
    summaries={r["run_id"]:r for r in summaries}
    chosen=set()
    for g in sorted(gaps,key=lambda g:g["duration_s"],reverse=True):
        ident=g["run_id"]
        if g["condition"] in chosen or g["primary_age_s"]<50*TG or g["kind"]=="arrest_from_opening":
            continue
        chosen.add(g["condition"])
        candidates.append((g, valid[ident]))
        if len(candidates)>=4:
            break
    records=[]
    from data import frames
    for g,row in candidates:
        folder=Path(row["result_path"])
        path=folder/"datos/cuello_0p2ms.dump.gz"
        if not path.exists():
            continue
        meta=json.loads((folder/"run.json").read_text())
        cadence=float(meta["instrument"]["local_period_s"])
        launch=int(meta["activation_step"])
        species={int(r["id"]):int(r["type"]) for r in campaign.read_csv(folder/"estados/especies.csv")}
        start,end=g["start_s"],g["end_s"]
        targets={"before_pause": max(0,start-.02), "during_pause":start+min(.1,(end-start)/2)}
        if not g["censored"]:
            targets["after_pause"]=end+.02
        state=[list(map(float,l.split())) for l in (folder/"datos/descarga.dat").read_text().splitlines() if l and not l.startswith("#")]
        around=min(state,key=lambda r:abs(r[0]-start))[2]
        short=[q for q in gaps if q["run_id"]==g["run_id"] and q["duration_s"]<TG and q["start_s"]<start-.025]
        if short:
            q=min(short,key=lambda q:abs(min(state,key=lambda r:abs(r[0]-q["start_s"]))[2]-around))
            targets["population_matched_active"]=q["start_s"]
        wanted={phase:round((launch+moment/DT)/(cadence/DT))*round(cadence/DT) for phase,moment in targets.items()}
        for step,p in frames(path,accept=lambda step:step in wanted.values()):
            xy=np.c_[p["x"],p["y"]]
            inside=(np.abs(xy[:,0])<=OPENING/2+D)&(xy[:,1]>=-D)&(xy[:,1]<=4*D)
            xy=xy[inside & np.array([species[int(i)]==1 for i in p["id"]],dtype=bool)]
            links=np.linalg.norm(xy[:,None,:]-xy[None,:,:],axis=2)<=1.05*D
            seen=set()
            groups=[]
            for i in range(len(xy)):
                if i in seen: continue
                group={i}
                queue=[i]
                while queue:
                    j=queue.pop()
                    for k in map(int,np.flatnonzero(links[j])):
                        if k not in group:
                            queue.append(k)
                            group.add(k)
                seen.update(group)
                groups.append(xy[sorted(group)])
            largest=max(groups,key=len,default=np.empty((0,2)))
            angle=span=None
            if len(largest)>1:
                _,_,axis=np.linalg.svd(largest-largest.mean(axis=0),full_matrices=False)
                ref=np.array([1,0]) if row["condition_id"].startswith("H") else np.array([0,1])
                angle=math.degrees(math.acos(min(1.,abs(axis[0]@ref)))) if row["condition_id"]!="C0" else None
                span=min(1.,max(0., min(OPENING/2,max(largest[:,0])+D/2)-max(-OPENING/2,min(largest[:,0])-D/2))/OPENING)
            for phase,target in wanted.items():
                if target==step:
                    moment=(step-launch)*DT
                    records.append(dict(run_id=g["run_id"],condition=g["condition"],phase=phase,time_s=moment,
                                        neck_sample_s=cadence,remaining_above=int(min(state,key=lambda r:abs(r[0]-moment))[2]),
                                        cluster_grains=len(largest),axis_angle_to_field_deg=angle,
                                        projected_aperture_coverage=span,link_radius_d=1.05))
            # Retain the regional snapshots separately for convenient review.
            for phase,target in wanted.items():
                if target==step:
                    csv_out(out/f'{g["run_id"]}_{phase}_neck.csv',
                            [dict(id=int(i),species=species[int(i)],x_m=x,y_m=y,vx_m_s=vx,vy_m_s=vy)
                             for i,x,y,vx,vy in zip(p["id"],p["x"],p["y"],p["vx"],p["vy"])])
    csv_out(out/"microscopy.csv",records)
    return records


def analyze(here=HERE,rows=None):
    rows=rows if rows is not None else campaign.read_csv(PLAN)
    out=here/("report" if all(r["status"] in {"VALID","REUSED","FAILED","ESCAPE","BUDGET","READY"} for r in rows)
              and "--preview" not in sys.argv else "preview")
    out.mkdir(exist_ok=True)
    (out/"events").mkdir(exist_ok=True)
    summaries,gaps,errors=[],[],[]
    for r in rows:
        if r["status"] not in {"VALID","REUSED","ESCAPE"}:
            continue
        try:
            m,g=summarize(r,out)
            summaries.append(m)
            gaps.extend(g)
        except (ValueError,KeyError,OSError,ZeroDivisionError) as exc:
            errors.append(dict(run_id=r["planned_run_id"],error=str(exc)))
    csv_out(out/"analysis_errors.csv",errors)
    csv_out(out/"realizations.csv",summaries)
    csv_out(out/"intervals.csv",gaps)
    valid=[r for r in summaries if r["outcome"]!="UPPER_ESCAPE"]
    lookup={(r["block"],r["condition"]):r for r in valid}
    pairs=[]
    for r in valid:
        c=lookup.get((r["block"],"C0"))
        if not c or r["condition"]=="C0":
            continue
        rec=dict(block=r["block"],condition=r["condition"])
        for label,key in (("mean","net_mean"),("active","active"),("window","active_85_30")):
            rec[f"relative_{label}"]=r[key]/c[key] if r[key] is not None and c[key] else None
        pairs.append(rec)
    csv_out(out/"matched_pairs.csv",pairs)
    tables=[]
    for condition,*_ in CONDITIONS:
        rr=[r for r in valid if r["condition"]==condition]
        ids={r["run_id"] for r in rr}
        long=[g for g in gaps if g["run_id"] in ids and g["primary_age_s"]>=50*TG-EPS]
        qualified=[g for g in long if g["reached_1s"] or not g["censored"]]
        ratios=[p for p in pairs if p["condition"]==condition]
        result=dict(condition=condition,valid=len(rr),complete=sum(r["complete"] for r in rr),
                    median_complete_s=median([r["discharge_s"] for r in rr if r["complete"]]),
                    censored=sum(r["discharge_censored"] for r in rr),blocked_at_cut=sum(r["blocked_at_cut"] for r in rr),
                    arrest_at_opening=sum(r["arrest_at_opening"] for r in rr),
                    long_pauses=len(long),long_preparations=len({g["run_id"] for g in long}),
                    long_classified=len(qualified),long_censored=len(long)-len(qualified),
                    at_least_1s=sum(g["reached_1s"] for g in qualified),
                    recovered_before_1s=sum(not g["reached_1s"] for g in qualified),
                    recovery_100ms_classified=sum(r["followup_sustained"] is not None for r in rr),
                    sustained_100ms=sum(r["followup_sustained"] is True for r in rr),
                    exposed_first_descents=sum(r["exposed_first_descents"] for r in rr),
                    gross_descent_exposure=sum(r["gross_descents"] for r in rr),
                    upper_escape=sum(r["condition"]==condition and r["outcome"]=="UPPER_ESCAPE" for r in summaries))
        for t in THRESHOLDS:
            result[f"preps_{t}tg"]=sum(r[f"pauses_{t}tg"]>0 for r in rr)
            count=sum(r[f"pauses_{t}tg"] for r in rr)
            result[f"pauses_{t}tg"]=count
            result[f"pauses_{t}tg_per_1000_descents"]=1000*count/result["gross_descent_exposure"] if result["gross_descent_exposure"] else None
        for n in (200,600,1200):
            observed=[r[f"J{n}"] for r in rr if r[f"J{n}"] is not None]
            result[f"J{n}_events"],result[f"J{n}_classified"],result[f"J{n}_censored"]=sum(observed),len(observed),len(rr)-len(observed)
            result[f"J{n}_classified_fraction"]=sum(observed)/len(observed) if observed else None
            result[f"J{n}_lower_bound"]=sum(observed)/len(rr) if rr else None
            result[f"J{n}_upper_bound"]=(sum(observed)+len(rr)-len(observed))/len(rr) if rr else None
        result["persist_1s_classified_fraction"]=result["at_least_1s"]/len(qualified) if qualified else None
        for key in ("mean","active","window"):
            x=[p[f"relative_{key}"] for p in ratios if p[f"relative_{key}"] is not None]
            result[f"pairs_{key}"],result[f"relative_{key}_median"]=len(x),median(x)
            result[f"relative_{key}_q25"],result[f"relative_{key}_q75"]=np.quantile(x,[.25,.75]) if x else (None,None)
        tables.append(result)
    csv_out(out/"condition_summary.csv",tables)
    selected=[g for g in gaps if g["run_id"] in {r["run_id"] for r in valid}]
    plot(out,tables,pairs,selected)
    micro=microscopy(out,rows,summaries,selected)
    contrasts=[]
    for bo in (10,20,30):
        diffs=[v["active"]/h["active"]-1 for (block,c),v in lookup.items() if c==f"V{bo}" and v["active"] is not None
               and (h:=lookup.get((block,f"H{bo}"))) and h["active"]]
        contrasts.append((bo,diffs))
    complete_blocks=sum(all((block,c) in lookup for c,_,_ in CONDITIONS) for block in range(1,21))
    def value(x):
        return "—" if x is None else f"{x:.3f}"
    lines=["# Constant uniform magnetic fields", "", f"Valid realizations **{len(valid)}/140** across **{complete_blocks}/20** complete matched blocks. "
           f"Archive controls reused **{sum(r['status']=='REUSED' for r in rows)}**. "
           f"Technical failures **{sum(r['status']=='FAILED' for r in rows)}**. "
           f"Upper escapes **{sum(r['status']=='ESCAPE' for r in rows)}**. "
           f"Budget-truncated cases **{sum(r['status']=='BUDGET' for r in rows)}**. Analysis errors **{len(errors)}**.", "",
           "## Results by condition","",
           "| Condition | Valid | Empty by 2 s | Complete median (s) | Time censored | Mean flux ratio (pairs) | Active ratio (pairs) | Long pauses recovered before 1 s | Blocked at 2 s |",
           "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in tables:
        lines.append(f"| {r['condition']} | {r['valid']} | {r['complete']} | {value(r['median_complete_s'])} | {r['censored']} | "
                     f"{value(r['relative_mean_median'])} ({r['pairs_mean']}) | {value(r['relative_active_median'])} ({r['pairs_active']}) | "
                     f"{r['recovered_before_1s']} | {r['blocked_at_cut']} |")
    lines += ["","[Relative flow](01_relative_flow.png) · [Interruption formation and persistence](02_interruptions.png) · [Inter-descent survival](03_interval_survival.png)",
              "",f"The gravity time is {TG*1000:.3f} ms. Active flux excludes intervals of at least 10 gravity times and retains crossings at interval boundaries. "
              "The paired ratios compare the magnetic and control realizations over their own primary observation windows. "
              "The 85–30% comparison requires both trajectories to span that population window. Whole-discharge times show completed medians and separate censored counts.",
              "",
              "The condition table CSV records J200, J600 and J1200 with observed denominators and censored counts. A pause is classified for J when it reaches 50 gravity times within the primary observation. "
              "The persistence denominator includes primary long pauses that reached 1 s or recovered before it. Unresolved shorter follow-up is reported separately. "
              "The survival panels pool primary inter-descent intervals. Plus signs mark right-censored endpoints. Run normalization uses that run’s resolved mean. Initial delay and arrests from opening are reported separately.",
              "",f"Microscopy retained {len(micro)} regional snapshots. The link radius is 1.05 grain diameters. "
              "Clusters describe geometric connectivity, and the aperture fraction is the horizontal projection of the largest ferromagnetic component clipped to the aperture. "
              "The principal-axis angle is descriptive for the selected frames.","","## Answers",""]
    for r in tables[1:]:
        m=r["relative_active_median"]
        if m is not None:
            lo,hi=r["relative_active_q25"],r["relative_active_q75"]
            lines.append(f"- **{r['condition']} active flow.** Median {m:.3f}× control in {r['pairs_active']} pairs, with interquartile range {lo:.3f}–{hi:.3f}×. "
                         + ("The middle half of paired results includes parity." if lo<=1<=hi else
                            "The median difference is within the roughly 2% prior step-size flow sensitivity." if abs(m-1)<=.02 else
                            "The median difference exceeds the prior reference flow sensitivity of roughly 2%, measured under other conditions."))
    for r in tables:
        if r["valid"]:
            text=f"{r['at_least_1s']}/{r['long_classified']} reached 1 s, {r['long_censored']} censored" if r["long_classified"] else "no classified long-pause persistence observations"
            lines.append(f"- **{r['condition']} interruptions.** {r['preps_50tg']}/{r['valid']} preparations had a pause of at least 50 gravity times. {text}.")
    for bo,diffs in contrasts:
        if diffs:
            more,less=sum(v>0 for v in diffs),sum(v<0 for v in diffs)
            lines.append(f"- **Bo {bo}, V versus H.** V had higher active flux in {more}/{len(diffs)} paired preparations and lower in {less}/{len(diffs)}. "
                         f"The median V/H change was {100*statistics.median(diffs):+.1f}%.")
        else:
            lines.append(f"- **Bo {bo}, V versus H.** No preparations with measurable active flow in both orientations.")
    (out/"REPORT.md").write_text("\n".join(lines)+"\n")
    print(f"REPORT {out/'REPORT.md'} | {len(valid)} valid | {complete_blocks} complete blocks",flush=True)


if __name__=="__main__":
    analyze()
