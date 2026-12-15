"""Review all pilot pause episodes, their real samples, and matched controls."""

from collections import defaultdict
import math

import numpy as np

from data import read_csv
from events import survival
from join import probe_steps
from magnetic import field_at

CONTEXT=.04
ACTIVE_CONTEXT=.01
EVIDENCE_FIELDS=("N","Bond","kt_star","kr_star","kf_star","um_star","mean_speed_m_s",
                 "packing_fraction","magnetic_fraction","largest_magnetic_n","largest_axis_deg",
                 "largest_S2","magnetic_link_jaccard","largest_membership_jaccard")
BRIDGE_FIELDS=("bridge_n","geometric_coordination","bridge_magnetic_fraction","anchor_left_n","anchor_right_n",
               "axis_deg_mod180","Rg_d","span_x_d","span_y_d","velocity_rms_m_s","displacement_d",
               "magnetic_links_internal","members_jaccard_previous","edges_jaccard_previous")


def deduplicate(rows):
    merged={}
    for original in rows:
        start,end=map(float,(original["start_s"],original["end_s"]))
        key=(start,end,original["boundary"],original["end_state"])
        if key not in merged:
            merged[key]={"start_s":start,"end_s":end,"duration_s":end-start,
                         "boundary":original["boundary"],"end_state":original["end_state"],
                         "source_rows":[],"by_basis":defaultdict(set)}
        event=merged[key]
        event["source_rows"].append(original["event_id"])
        event["by_basis"][original["basis"]].add(float(original["threshold_tg"]))
    return sorted(merged.values(),key=lambda e:(e["start_s"],e["end_s"],e["boundary"]))


def describe(values):
    values=np.array([v for v in values if v is not None and np.isfinite(v)],float)
    if not len(values):
        return {"n":0}
    q=np.quantile(values,[.25,.5,.75])
    return {"n":len(values),"q25":float(q[0]),"median":float(q[1]),"q75":float(q[2]),
            "min":float(values.min()),"max":float(values.max())}


def axial_summary(values):
    angles=np.asarray([v for v in values if v is not None and np.isfinite(v)])
    if not len(angles):
        return {}
    mean=np.exp(2j*np.deg2rad(angles)).mean()
    return {"axial_mean_deg":(np.angle(mean)*90/np.pi)%180 if abs(mean)>1.e-12 else None,
            "axial_resultant":abs(mean),"n":len(angles)}


def phase(time, a, b, outcome):
    if time<a-1e-12:
        return "before"
    if time<b-1e-12:
        return "during"
    return "after" if outcome=="resumed" else "observed_end"


def event_products(run,legacy,regional,signals,crossings,event_prefix=None):
    short=event_prefix or run.ident.split("_")[0]
    unique=deduplicate(legacy)
    frames=[r for r in regional if r["region"]=="neck" and r.get("species","all")=="all"]
    steps=[r["step"] for r in frames]
    values={r["step"]:r for r in frames}
    times=np.asarray([r["time_s"] for r in frames])
    native=round(float(run.metadata["output"]["global_period_s"])/run.dt)
    downs=sorted(float(e["time_s"]) for e in crossings if e["direction"]=="descendente" and e["in_opening"]=="True")
    ups=sorted(float(e["time_s"]) for e in crossings if e["direction"]=="ascendente" and e["in_opening"]=="True")
    for seq,event in enumerate(unique,1):
        event["event_id"]=f"{short}-P{seq:03d}"
    # Reuse the existing matcher without collapsing the real threshold labels.
    probes=[{**e,"basis":"downward","threshold_tg":50.,"is_pause":True} for e in unique]
    long_gaps=[(float(e["start_s"]),float(e["end_s"])) for e in legacy
               if e["basis"]=="downward" and float(e["threshold_tg"])==50.]
    eligible=[k for k,t in zip(steps,times) if not any(a<=t<b for a,b in long_gaps)]
    matched=probe_steps(run,probes,signals,eligible,native,50.,len(probes),downs)
    catalogue,micro,macro,metrics,aligned=[],[],[],[],[]
    signal_times=signals["time_s"]
    for event in unique:
        a,b=event["start_s"],event["end_s"]
        mid=.5*(a+b)
        recovered=event["end_state"]=="resumed"
        ident=event["event_id"]
        control_step=matched.get(ident,{}).get("matched_active")
        control=values.get(control_step)
        ctl_t=control["time_s"] if control else None
        lo=max(0.,a-CONTEXT)
        hi=min(run.stop,b+CONTEXT) if recovered else b
        contexts=[("event",lo,hi,None)]
        if control:
            contexts.append(("matched_active",max(0.,ctl_t-ACTIVE_CONTEXT),min(run.stop,ctl_t+ACTIVE_CONTEXT),ctl_t))
        row={"run":short,"run_id":run.ident,"event_id":ident,"start_s":a,"end_s":b,
             "duration_s":b-a,"duration_tg":(b-a)/run.tg,"boundary":event["boundary"],"end_state":event["end_state"],
             "basis_thresholds":"; ".join(f"{k}="+" ".join(f"{t:g}" for t in sorted(v))
                                          for k,v in sorted(event["by_basis"].items())),
             "source_event_ids":";".join(event["source_rows"]),"matched_active":bool(control),
             "matched_active_time_s":ctl_t,"matched_active_step":control_step,
             "native_snapshot_period_s":native*run.dt}
        if event_prefix is not None:
            for label,target in (("start",a),("midpoint",mid),("end",b)):
                i=max(0,int(np.searchsorted(signal_times,target+1e-12,side="right"))-1)
                row[f"pause_{label}_above"]=int(signals["above"][i])
                row[f"pause_{label}_above_sample_s"]=float(signal_times[i])
                row[f"pause_{label}_bond"]=field_at(run.metadata,target).bond
        for label,c0,c1,anchor in contexts:
            left=np.searchsorted(times,c0-1e-12)
            right=np.searchsorted(times,c1+1e-12,side="right")
            phases=defaultdict(list)
            for r in frames[left:right]:
                t=r["time_s"]
                segment=label if anchor is not None else phase(t,a,b,event["end_state"])
                phases[segment].append(r)
                # Limit the paired comparison to the same nominal window at both centers.
                if anchor is None and segment=="during" and abs(t-mid)<=ACTIVE_CONTEXT+1e-12:
                    phases["during_midpoint"].append(r)
                micro.append({"run":short,"event_id":ident,"phase":segment,"time_s":t,
                              "from_start_s":t-a if anchor is None else None,
                              "from_end_s":t-b if anchor is None else None,
                              "from_active_center_s":t-anchor if anchor is not None else None,
                              "step":r["step"],**{key:r.get(key) for key in EVIDENCE_FIELDS}})
            for segment,samples in phases.items():
                count=len(samples)
                values_by_key={"run":short,"event_id":ident,"end_state":event["end_state"],"phase":segment,
                               "n_native_samples":count}
                for k in EVIDENCE_FIELDS:
                    cells=[item.get(k) for item in samples if item.get(k) is not None]
                    if k=="largest_axis_deg":
                        values_by_key.update({f"{k}_{key}":v for key,v in axial_summary(cells).items()})
                    else:
                        values_by_key[k]=float(np.median(cells)) if cells else None
                metrics.append(values_by_key)
            for i in np.flatnonzero((signals["time_s"]>=c0-1.e-12)&(signals["time_s"]<=c1+1.e-12)):
                t=max(0.,float(signals["time_s"][i]))
                f=field_at(run.metadata,t)
                lo2,hi2=max(0,t-.001),min(run.stop,t+.001)
                count=lambda z:int(np.searchsorted(z,hi2,side="left")-np.searchsorted(z,lo2,side="left"))
                macro.append({"run":short,"event_id":ident,"phase":label if anchor is not None else phase(t,a,b,event["end_state"]),
                              "time_s":t,"from_start_s":t-a if anchor is None else None,
                              "from_end_s":t-b if anchor is None else None,
                              "from_active_center_s":t-anchor if anchor is not None else None,
                              "N_above":int(signals["above"][i]),"Bond":f.bond,"kt_J":signals["kt_J"][i],
                              "kr_J":signals["kr_J"][i],"kt_star":signals["kt_J"][i]/run.energy,
                              "kr_star":signals["kr_J"][i]/run.energy,"net_2ms_grains_s":(count(downs)-count(ups))/(hi2-lo2)})
        local=[r for r in metrics if r["event_id"]==ident]
        indexed={r["phase"]:r for r in local}
        row["n_before_native"]=indexed.get("before",{}).get("n_native_samples",0)
        row["n_during_native"]=indexed.get("during",{}).get("n_native_samples",0)
        row["n_after_native"]=indexed.get("after",{}).get("n_native_samples",0)
        row["n_active_native"]=indexed.get("matched_active",{}).get("n_native_samples",0)
        if control:
            row["matched_active_bond"]=control["Bond"]
            row["matched_active_above"]=int(round(np.interp(ctl_t,signals["time_s"],signals["above"])))
            if event_prefix is None:
                row["pause_midpoint_above"]=int(round(np.interp(mid,signals["time_s"],signals["above"])))
                row["pause_midpoint_bond"]=field_at(run.metadata,mid).bond
        catalogue.append(row)
        on=indexed.get("during_midpoint",{})
        off=indexed.get("matched_active",{})
        for key in EVIDENCE_FIELDS:
            if key=="largest_axis_deg":
                continue
            v,w=on.get(key),off.get(key)
            aligned.append({"run":short,"event_id":ident,"end_state":event["end_state"],"quantity":key,
                            "during_midpoint":v,"matched_active":w,"match_status":"matched" if control else "unmatched",
                            "n_during":on.get("n_native_samples",0),"n_active":off.get("n_native_samples",0),
                            "difference":v-w if v is not None and w is not None else None})
    return catalogue,micro,macro,metrics,aligned


def aggregate_events(metrics, catalogue):
    grouping=defaultdict(list)
    c={e["event_id"]:e for e in catalogue}
    for row in metrics:
        event=c[row["event_id"]]
        key=(row["run"],row["end_state"],row["phase"],"matched" if event["matched_active"] else "unmatched")
        grouping[key].append(row)
    rows=[]
    for (run,end,phase_name,matched),events in sorted(grouping.items()):
        for name in EVIDENCE_FIELDS:
            if name=="largest_axis_deg":
                continue
            rows.append({"run":run,"end_state":end,"phase":phase_name,"matching":matched,"quantity":name,
                         "episodes_with_phase":len(events),**describe([e.get(name) for e in events])})
    return rows


def longest_bridge_period(times,flags,dt):
    longest=current=0.
    past=None
    for time,flag in zip(times,flags):
        if flag and past is not None and time-past<=dt+1e-9:
            current+=time-past
        else:
            current=0.
        longest=max(longest,current)
        past=time if flag else None
    return longest


def bridge_comparison(run, rows, catalogue, target=None, period=None):
    short=run.ident.split("_")[0]
    if target is None:
        target=max((e for e in catalogue if e["end_state"]=="right_censored"),key=lambda e:e["duration_s"])
    a,b=target["start_s"],target["end_s"]
    mid=(a+b)/2
    c=target["matched_active_time_s"]
    phases={"before":[r for r in rows if a-CONTEXT<=r["time_s"]<a],
            "during":[r for r in rows if a<=r["time_s"]<=b+1e-10],
            "after":[r for r in rows if target["end_state"]=="resumed" and b<r["time_s"]<=b+CONTEXT],
            "during_midpoint":[r for r in rows if a<=r["time_s"]<b
                               and abs(r["time_s"]-mid)<=ACTIVE_CONTEXT+1e-12],
            "matched_active":[r for r in rows if c is not None and abs(r["time_s"]-c)<=ACTIVE_CONTEXT+1e-12]}
    output=[]
    for phase_name,samples in phases.items():
        positive=[r for r in samples if r["geometric_bridge"]]
        record={"run":short,"event_id":target["event_id"],"phase":phase_name,
                "snapshots":len(samples),"bridge_frames":len(positive),
                "spanning_fraction":len(positive)/len(samples) if samples else None,
                "magnetic_spanning_fraction":sum(r["magnetic_bridge"] for r in samples)/len(samples) if samples else None,
                "longest_sampled_bridge_span_s":longest_bridge_period([r["time_s"] for r in samples],
                    [r["geometric_bridge"] for r in samples],period or float(run.metadata["output"]["global_period_s"])) if samples else None}
        extended=bool(rows and "combined_bridge" in rows[0])
        if extended:
            record["combined_spanning_fraction"]=sum(r["combined_bridge"] for r in samples)/len(samples) if samples else None
        output.append({**record,"quantity":"coverage"})
        succession={"members_jaccard_previous","edges_jaccard_previous","displacement_d",
                    "members_retained_fraction","edges_retained_fraction"}
        for name in (*BRIDGE_FIELDS,*(('members_retained_fraction','edges_retained_fraction') if extended else ())):
            # Pairwise persistence/desplacement only when the preceding frame is within the same interval.
            chosen=positive if name not in succession else [
                r for i,r in enumerate(samples) if i and r["geometric_bridge"] and samples[i-1]["geometric_bridge"]
                and r["time_s"]-samples[i-1]["time_s"]<=(period or float(run.metadata["output"]["global_period_s"]))+1e-9]
            vals=[r.get(name) for r in chosen]
            stats=axial_summary(vals) if name=="axis_deg_mod180" else describe(vals)
            output.append({**record,"quantity":name,**stats})
    return target,output


def active_rates(run, pauses, downs, threshold, basis):
    stop=run.stop
    if run.outcome=="EXHAUSTED" and run.metadata.get("discharge_time_s") is not None:
        stop=max(float(run.metadata["discharge_time_s"]),max(downs,default=0.))
    cursor=0.
    intervals=[]
    for row in sorted(pauses,key=lambda r:float(r["start_s"])):
        a,b=float(row["start_s"]),float(row["end_s"])
        if a>cursor:
            intervals.append((cursor,a))
        cursor=max(cursor,b)
    if stop>cursor:
        intervals.append((cursor,stop))
    times=np.asarray(downs)
    result=[]
    for a,b in intervals:
        count=int(np.searchsorted(times,b,side="right")-np.searchsorted(times,a,side="left"))
        result.append({"run":run.ident.split("_")[0],"threshold_tg":threshold,"basis":basis,"start_s":a,"end_s":b,
                       "exposure_s":b-a,"crossings":count,"active_grains_per_s":count/(b-a)})
    return result


def empirical(run, old, legacy, regional, size_counts, crossings, avalanches=None):
    short=run.ident.split("_")[0]
    groups=defaultdict(list)
    raw_rates,risk,tally=[],[],[]
    for basis in ("downward","first"):
        times=[float(e["time_s"]) for e in crossings if e["in_opening"]=="True" and e["direction"]=="descendente"
               and (basis=="downward" or e["first_crossing"]=="True")]
        groups[("intercrossing_s",basis,"")].extend(np.diff(times))
        for cutoff in (.5,1,2,5,10,50):
            cohort=[r for r in legacy if r["basis"]==basis and float(r["threshold_tg"])==cutoff]
            episodes=[(float(s["duration_s"]),s["end_state"]) for s in cohort if s["boundary"] in {"interior","terminal"}]
            for val in survival(episodes):
                risk.append({"run":short,"basis":basis,"threshold_tg":cutoff,**val})
            avail=active_rates(run,cohort,times,cutoff,basis)
            tally.append({"run":short,"basis":basis,"threshold_tg":cutoff,"reported_pauses":len(cohort),
                          "eligible_for_risk":len(episodes),"resolved":sum(s=="resumed" for _,s in episodes),
                          "right_censored":sum(s=="right_censored" for _,s in episodes),
                          "competing":sum(s=="competing" for _,s in episodes),
                          "outside_risk_opening_or_whole":len(cohort)-len(episodes),"active_intervals":len(avail),
                          "crossings_without_positive_active_interval":len(times)-sum(r["crossings"] for r in avail)})
            raw_rates.extend(avail)
            groups[("active_grains_per_s",basis,cutoff)].extend(r["active_grains_per_s"] for r in avail)
    if avalanches is None:
        av=old/"avalanches.csv"
        avalanches=read_csv(av) if av.exists() else ()
    for row in avalanches:
        if row["end_state"]=="resolved" and row["starts_at_opening_segment"] in (False,"False"):
            groups[("avalanche_size",row["basis"],float(row["threshold_tg"]))].append(float(row["size"]))
    for row in crossings:
        if row["first_crossing"]=="True":
            groups[("outlet_vy_m_s",row["species"],"")].append(float(row["vy_m_s"]))
    for row in regional:
        if row["region"] in {"neck","R1","above"} and row.get("species","all")=="all":
            region=row["region"]
            for quantity in ("kt_star","kr_star","kf_star","um_star","magnetic_link_jaccard","largest_membership_jaccard"):
                if row.get(quantity) is not None:
                    groups[(quantity,region,"")].append(row[quantity])
    for row in size_counts:
        groups[("aggregate_size",row["region"],"")].extend([row["size"]]*row["frequency"])
    output,summary=[],[]
    for (q,group,threshold),values in groups.items():
        if not len(values):
            continue
        ordered,counts=np.unique(values,return_counts=True)
        frac=np.cumsum(counts)/len(values)
        for v,n,p in zip(ordered,counts,frac):
            output.append({"run":short,"quantity":q,"group":group,"threshold_tg":threshold,
                           "value":v,"frequency":int(n),"ecdf":p,"sample_n":len(values)})
        summary.append({"run":short,"quantity":q,"group":group,"threshold_tg":threshold,**describe(values)})
    return output,summary,raw_rates,risk,tally
