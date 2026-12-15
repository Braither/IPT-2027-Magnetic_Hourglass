"""Whole-exposure flow, gap and avalanche catalogues, and competing outcomes."""

from collections import Counter
import math

import numpy as np

import flujo
from data import read_csv
from whole_flow import binned_flow

DEFAULT_THRESHOLDS = (.5, 1, 2, 5, 10, 50)


def load_crossings(run):
    """Reuse M1's aperture and first-crossing flags, preserving all directions."""
    rows = read_csv(run.folder/"datos/eventos_cruce.csv")
    last = -math.inf
    seen = set()
    for row in rows:
        time = float(row["time_s"])
        ident = int(row["particle_id"])
        if not -1e-8<=time<=run.stop+1e-8 or time<last:
            raise ValueError(f"{run.ident}: crossing times are unordered or outside observation")
        last=time
        if not 0<=time<=run.stop:
            row["source_time_s"]=row["time_s"]
            row["time_s"]=str(max(0.,min(run.stop,time)))
        if ident not in run.species:
            raise ValueError(f"{run.ident}: crossing ID absent from initial species map")
        row["species"]="magnetic" if run.species[ident]==1 else "normal"
        if row["first_crossing"]=="True":
            if ident in seen or row["direction"]!="descendente" or row["in_opening"]!="True":
                raise ValueError(f"{run.ident}: inconsistent M1 first crossing")
            seen.add(ident)
    return rows


def flow_series(run, crossings, bin_s):
    valid=[e for e in crossings if e["in_opening"]=="True"]
    data=[]
    for name in ("all","magnetic","normal"):
        subset=[e for e in valid if name=="all" or e["species"]==name]
        for row in binned_flow(subset,run.stop,bin_s):
            row.update(species=name,net_kg_s=row["net_grains_per_s"]*run.mass,
                       cumulative_net_kg=row["cumulative_net"]*run.mass,
                       cumulative_first_kg=row["cumulative_first"]*run.mass,
                       time_star=(row["start_s"]+row["end_s"])/(2*run.tg),
                       net_flow_star=row["net_grains_per_s"]*run.tg)
            data.append(row)
    whole=[r for r in data if r["species"]=="all"]
    mag=[r for r in data if r["species"]=="magnetic"]
    for a,b,c in zip(whole,mag,[r for r in data if r["species"]=="normal"]):
        if any(a[key]!=b[key]+c[key] for key in ("downward_crossings","upward_crossings","first_crossings","net_crossings")):
            raise AssertionError("Species bins do not sum to the total")
        a["magnetic_fraction_of_downward_crossings"]=(b["downward_crossings"]/a["downward_crossings"]
                                                      if a["downward_crossings"] else None)
    return data


def outlet_velocities(run, crossings):
    first=[e for e in crossings if e["first_crossing"]=="True"]
    summary=[]
    for species in ("all","magnetic","normal"):
        events=[{**e,"first_crossing":True,"time_s":float(e["time_s"]),
                 "vx_m_s":float(e["vx_m_s"]),"vy_m_s":float(e["vy_m_s"])}
                for e in first if species=="all" or e["species"]==species]
        values=flujo.cinemática(events,0,math.nextafter(run.stop,math.inf))
        vx=np.asarray([e["vx_m_s"] for e in events])
        vy=np.asarray([e["vy_m_s"] for e in events])
        summary.append({"species":species,**values,
                        "mean_vx_m_s":float(vx.mean()) if len(vx) else None,
                        "mean_vy_m_s":float(vy.mean()) if len(vy) else None,
                        "mean_speed_m_s":float(np.hypot(vx,vy).mean()) if len(vx) else None})
    return first,summary


def population_windows(run, signals, first):
    fractions=(.85,.75,.65,.60,.55,.45,.35,.30)
    threshold_times={}
    for fraction in fractions:
        hits=np.flatnonzero(signals["above"]<=fraction*run.initial)
        threshold_times[fraction]=max(0.,float(signals["time_s"][hits[0]])) if len(hits) else None
    ranges=[(.85,.30),(.85,.60),(.85,.75),(.75,.65),(.65,.55),(.55,.45),(.45,.35),(.35,.30)]
    out=[]
    for high,low in ranges:
        start,end=threshold_times[high],threshold_times[low]
        valid=start is not None and end is not None and start<end
        for species in ("all","magnetic","normal"):
            events=[{**e,"first_crossing":True,"time_s":float(e["time_s"]),
                     "vx_m_s":float(e["vx_m_s"]),"vy_m_s":float(e["vy_m_s"])}
                    for e in first if species=="all" or e["species"]==species]
            values=flujo.cinemática(events,start,end) if valid else {}
            out.append({"fraction_start":high,"fraction_end":low,"start_s":start,"end_s":end,
                        "species":species,"window_complete":valid,**values})
    return out


def interval_catalog(times, stop, outcome):
    """Intervals retain opening/ending boundaries and their observation outcome."""
    pairs=flujo.intervalos(times)
    if not times:
        return [(0.,stop,stop,"whole","right_censored" if outcome=="HORIZON" else "competing")]
    result=[(0.,times[0],times[0],"opening","resumed")]
    result.extend((a,b,gap,"interior","resumed") for a,b,gap in pairs)
    result.append((times[-1],stop,stop-times[-1],"terminal",
                   "right_censored" if outcome=="HORIZON" else "competing"))
    return result


def gap_analysis(run, crossings, thresholds=DEFAULT_THRESHOLDS):
    first=sorted(float(e["time_s"]) for e in crossings if e["first_crossing"]=="True")
    downs=sorted(float(e["time_s"]) for e in crossings if e["direction"]=="descendente" and e["in_opening"]=="True")
    stop=run.stop
    # A full discharge brackets the physics endpoint, excluding solver overrun.
    if run.outcome=="EXHAUSTED" and run.metadata.get("discharge_time_s") is not None:
        stop=max(float(run.metadata["discharge_time_s"]),max(downs,default=0))
    rows=[]
    summary=[]
    avalanches=[]
    for basis,times in (("downward",downs),("first",first)):
        intervals=interval_catalog(times,stop,run.outcome)
        for threshold in thresholds:
            cut=threshold*run.tg
            pauses=[]
            for i,(a,b,duration,boundary,end) in enumerate(intervals):
                pause=duration>=cut
                classification="ordinary_spacing"
                if pause:
                    classification="terminal_pause" if end=="right_censored" else "kinematic_pause"
                    if end=="competing":
                        classification="observation_ended"
                row={"event_id":f"{run.ident}:{basis}:{threshold:g}:{i}",
                     "basis":basis,"threshold_tg":threshold,"start_s":a,"end_s":b,
                     "duration_s":duration,"duration_star":duration/run.tg,"boundary":boundary,
                     "end_state":end,"termination":run.outcome if end!="resumed" else "",
                     "is_pause":pause,"classification":classification,
                     "first_crossings_before":int(np.searchsorted(first,a,side="right"))}
                rows.append(row)
                if pause:
                    pauses.append(row)
            active=stop-sum(row["duration_s"] for row in pauses)
            summary.append({"basis":basis,"threshold_tg":threshold,"observation_s":stop,
                            "crossings":len(times),"pauses":len(pauses),"resolved_pauses":sum(r["end_state"]=="resumed" for r in pauses),
                            "terminal_pauses":sum(r["end_state"]=="right_censored" for r in pauses),
                            "active_s":active,"active_fraction":active/stop,
                            "flow_per_s":len(times)/stop,"active_flow_per_s":len(times)/active if active>1e-12 else None,
                            "pauses_per_s":len(pauses)/stop,"pauses_per_crossing":len(pauses)/len(times) if times else None,
                            "empirical_gap_fraction":sum(r["boundary"]=="interior" for r in pauses)/(len(times)-1) if len(times)>1 else None,
                            "first_crossings_before_first_pause":pauses[0]["first_crossings_before"] if pauses else None,
                            "first_crossings_before_terminal_pause":next((r["first_crossings_before"] for r in pauses
                                                                         if r["end_state"]=="right_censored"),None)})
            if times:
                bounds=[i for i,(a,b) in enumerate(zip(times,times[1:]),1) if b-a>=cut]
                stop_from_pause=bool(pauses and pauses[-1]["boundary"]=="terminal")
                for j,(lo,hi) in enumerate(zip([0,*bounds],[*bounds,len(times)])):
                    avalanches.append({"basis":basis,"threshold_tg":threshold,
                                       "avalanche":j,"first_time_s":times[lo],"last_time_s":times[hi-1],
                                       "size":hi-lo,"duration_s":times[hi-1]-times[lo],
                                       "starts_at_opening_segment":lo==0,
                                       "end_state":"resolved" if hi<len(times) or stop_from_pause else
                                       "right_censored" if run.outcome=="HORIZON" else "competing"})
    return rows,summary,avalanches


def survival(rows):
    """Unweighted empirical product-limit/CIF risk table with tied outcomes."""
    groups={}
    for time,outcome in rows:
        if outcome not in {"resumed","competing","right_censored"}:
            raise ValueError(outcome)
        groups.setdefault(time,Counter())[outcome]+=1
    n=len(rows)
    still=1.
    resumes=competing=0.
    result=[]
    for t,counts in sorted(groups.items()):
        r,c,z=(counts[k] for k in ("resumed","competing","right_censored"))
        resumes+=still*r/n
        competing+=still*c/n
        still*=1-(r+c)/n
        result.append({"duration_s":t,"at_risk":n,"resolved":r,"competing":c,"censored":z,
                       "survival":still,"resolution_incidence":resumes,"competing_incidence":competing})
        n-=r+c+z
    return result


def avalanche_distribution(rows):
    groups={}
    for row in rows:
        if row["starts_at_opening_segment"] or row["end_state"]!="resolved":
            continue
        groups.setdefault((row["basis"],row["threshold_tg"]),Counter())[row["size"]]+=1
    result=[]
    for (basis,threshold),counts in sorted(groups.items()):
        cumulative=0
        total=sum(counts.values())
        for size,count in sorted(counts.items()):
            cumulative+=count
            result.append({"basis":basis,"threshold_tg":threshold,"size":size,"count":count,"ecdf":cumulative/total})
    return result
