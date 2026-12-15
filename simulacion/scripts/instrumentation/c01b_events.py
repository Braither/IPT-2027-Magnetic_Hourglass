"""Event-aligned archive measurements and high-cadence review of C008."""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from c01b import OUT, load_data
from c01_analysis import regional_energy
from data import ROOT,Run,frames
from review_snapshots import bridge_state,read_native
from spatial import cell_velocity,contact_state,indexed_edges


def align(base):
    out=[]; controls=[]
    for r in base["run_summary"].itertuples():
        energy=base["energy_summary"].query("run_id==@r.run_id and region in ['system','neck','R1']")
        global_=base["global_signals"].query("run_id==@r.run_id").copy()
        flow=base["flow_series"].query("run_id==@r.run_id")
        gaps=base["pauses"].query("run_id==@r.run_id and basis=='downward'")
        time=flow.time_s.to_numpy()
        cumulative=flow.cumulative_net.to_numpy()
        width=.010
        rate=(np.interp(np.minimum(r.flow_exposure_s,time+width/2),time,cumulative)-
              np.interp(np.maximum(0,time-width/2),time,cumulative))/np.maximum(
                  1e-12,np.minimum(r.flow_exposure_s,time+width/2)-np.maximum(0,time-width/2))
        flow=flow.assign(net_grains_s=rate)
        global_["region"]="global_engine"
        global_["n"]=global_.present
        global_["ktotal_J"]=global_.kt_J+global_.kr_J
        mgd=r.initial_mass_kg/1200*9.81*r.D_m/r.D_over_d
        global_["per_grain_mgd"]=global_.ktotal_J/global_.n.replace(0,np.nan)/mgd
        observables=("n","kt_J","kr_J","kf_J","ktotal_J","per_grain_mgd","hertz_elastic_J","speed_m_s")
        all_energy=pd.concat([energy,global_],ignore_index=True)
        all_energy=all_energy[(all_energy.time_s>=0)&(all_energy.time_s<=r.flow_exposure_s+1e-10)]
        for cut in (1,10,50):
            cohort=gaps[gaps.threshold_tg==cut]
            blocked=np.zeros(len(flow),bool)
            for p in cohort.itertuples():
                blocked|=(time>=p.start_s-.02)&(time<=p.end_s+.02)
            candidates=flow[~blocked & (flow.net_grains_s>0)]
            for p in cohort.itertuples():
                eid=f"{r.run_id}:{cut}:{p.event_n}"
                marks=[("onset",p.start_s,50)]
                if p.end_state=="resumed":
                    marks.append(("recovery",p.end_s,20))
                c=candidates[(abs(candidates.remaining-p.remaining)<=60)&(abs(candidates.time_s-p.start_s)>.04)]
                if not c.empty:
                    ranked=c.assign(score=abs(c.remaining-p.remaining)+.01*abs(c.time_s-p.start_s))
                    active=ranked.loc[ranked.score.idxmin()]
                    controls.append(dict(event_id=eid,run_id=r.run_id,D_over_d=r.D_over_d,
                                         difference_grains=active.remaining-p.remaining,control_s=active.time_s))
                    marks.append(("matched_active",float(active.time_s),20))
                for anchor,t,hi in marks:
                    low=max(0,t-20*r.tg_s); upper=min(r.flow_exposure_s,t+hi*r.tg_s)
                    local=all_energy[(all_energy.time_s>=low)&(all_energy.time_s<=upper)]
                    # Native samples and actual timestamps are retained.
                    for row in local[["time_s","region",*observables]].to_dict("records"):
                        out.append(dict(event_id=eid,run_id=r.run_id,D_over_d=r.D_over_d,seed=r.seed,
                            threshold_tg=cut,anchor=anchor,outcome=p.end_state,boundary=p.boundary,duration_s=p.duration_s,
                            time_relative_s=row["time_s"]-t,time_relative_tg=(row["time_s"]-t)/r.tg_s,**row))
                    for row in flow[(flow.time_s>=low)&(flow.time_s<=upper)][["time_s","net_grains_s","remaining"]].to_dict("records"):
                        out.append(dict(event_id=eid,run_id=r.run_id,D_over_d=r.D_over_d,seed=r.seed,threshold_tg=cut,
                            anchor=anchor,outcome=p.end_state,boundary=p.boundary,duration_s=p.duration_s,
                            region="outlet",time_relative_s=row["time_s"]-t,time_relative_tg=(row["time_s"]-t)/r.tg_s,**row))
    df=pd.DataFrame(out)
    df["bin_center_s"]=np.round(df.time_relative_s/.01)*.01
    variables=["kt_J","kr_J","kf_J","per_grain_mgd","hertz_elastic_J","speed_m_s","net_grains_s","remaining"]
    key=["D_over_d","threshold_tg","anchor","outcome","boundary","region","bin_center_s"]
    per_event=df.groupby([*key,"run_id","event_id"],as_index=False)[variables].mean()
    summary=per_event.groupby(key,as_index=False)[variables].median()
    counts=per_event.groupby(key).agg(n_events=("event_id","nunique"),n_runs=("run_id","nunique")).reset_index()
    return df,pd.DataFrame(controls),summary.merge(counts,on=key)


def micro(base):
    target="C008_D4p75_seed2054_dt5us_try01"
    r=base["run_summary"].set_index("run_id").loc[target]
    pause=base["pauses"].query("run_id==@target and threshold_tg==10 and basis=='downward' and boundary=='interior'").iloc[0]
    a,b=pause.start_s,pause.end_s
    assert abs(b-a-.089731814)<1e-8 and pause.remaining==574 and pause.extra_descents_100ms==106
    run=Run.load(ROOT/r.source)
    dest=OUT/"event_89ms";dest.mkdir(exist_ok=True)
    low,hi=a-.1,b+.1
    neck=run.folder/"datos/cuello_0p2ms.dump.gz"
    walls=sorted(run.geometry(),key=lambda o:o[:,0].mean())
    xs=[]; links=[]; ticks=[]; prior=None; neighbors=None; positions={}
    def keep(step):
        t=(step-run.opening_step)*run.dt
        return low<=t<=hi
    with gzip.open(dest/"neck_excerpt.lammpstrj.gz","wt") as out:
        for step,f in frames(neck,keep):
            t=(step-run.opening_step)*run.dt
            pos=np.column_stack((f["x"],f["y"]))
            vel=np.column_stack((f["vx"],f["vy"]))
            ids=f["id"].astype(int)
            n=len(ids)
            rad=np.full(n,run.diameter/2)
            snap=dict(pos=pos,vel=vel,radius=rad,ids=ids,types=np.array([run.species[k] for k in ids]),step=step,time=t)
            contact,*_=contact_state(pos,rad,run.metadata["physical"]["young_Pa"],run.metadata["physical"]["poisson"])
            geom,prior=bridge_state(run,snap,contact,np.empty((0,2),int),walls,prior,extended=True)
            edges=indexed_edges(ids,contact)
            ticks.append({**geom,"N":n,"geometric_contacts":len(edges),
                "coordination":2*len(edges)/n if n else np.nan,
                "neighbor_link_jaccard":len(edges&neighbors)/len(edges|neighbors) if neighbors is not None and edges|neighbors else np.nan})
            neighbors=edges
            links.extend(dict(time_s=t,id1=x,id2=y) for x,y in edges)
            xs.extend(dict(time_s=t,id=id_,x_m=x,y_m=y,vx=u,vy=v,omegaz=w,
                           displacement_d=np.linalg.norm(np.array([x,y])-positions[id_])/run.diameter if id_ in positions else np.nan)
                      for id_,(x,y),(u,v),w in zip(ids,pos,vel,f["omegaz"]))
            positions=dict(zip(ids,pos))
            out.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS ff ff pp\n")
            for name in ("box_x_m","box_y_m","box_z_m"):
                out.write(" ".join(map(str,run.metadata["physical"][name]))+"\n")
            out.write("ITEM: ATOMS id type x y z radius vx vy omegaz\n")
            for ident,kind,(x,y),(u,v),omega in zip(ids,snap["types"],pos,vel,f["omegaz"]):
                out.write(f"{ident} {kind} {x:.17g} {y:.17g} 0 {run.diameter/2:.17g} {u:.17g} {v:.17g} {omega:.17g}\n")
    pd.DataFrame(xs).to_csv(dest/"particles.csv",index=False)
    pd.DataFrame(links).to_csv(dest/"candidate_contacts.csv",index=False)
    pd.DataFrame(ticks).to_csv(dest/"structures.csv",index=False)
    np.savetxt(dest/"wall_segments_m.csv",np.asarray(walls).reshape(-1,4),delimiter=",",header="x1,y1,x2,y2",comments="")
    group=base["run_summary"].query("D_over_d==4.75").copy()
    group["mean_speed_m_s"]=group.run_id.map(base["velocity"].query("species=='all'").set_index("run_id").mean_speed_m_s)
    group["comparison_exposure_s"]=group.full_s-np.where(group.run_id==target,b-a,0)
    group["comparison_rate"]=group.net/group.comparison_exposure_s
    cross=base["crossings"]
    pop_series=base["flow_series"]
    population=[]
    for item in group.itertuples():
        series=pop_series[pop_series.run_id==item.run_id]
        e=cross[(cross.run_id==item.run_id)&(cross.direction=="descendente")]
        # Last recorded population at each crossing, constrained near 574.
        pop=np.interp(e.time_s,series.time_s,series.remaining)
        focus=e[(pop>=514)&(pop<=634)]
        comparison=focus[~focus.time_s.between(a,b)] if item.run_id==target else focus
        span=float(focus.time_s.max()-focus.time_s.min())
        if item.run_id==target:
            span-=max(0,min(b,focus.time_s.max())-max(a,focus.time_s.min()))
        population.append(dict(run_id=item.run_id,n=len(comparison),exposure_s=span,down_rate=len(comparison)/span if span>0 else np.nan,
                                mean_vy_m_s=comparison.vy_m_s.mean()))
    group.to_csv(dest/"matched_discharge.csv",index=False)
    pd.DataFrame(population).to_csv(dest/"matched_population_flow.csv",index=False)
    (dest/"timing.json").write_text(json.dumps(dict(start_s=float(a),end_s=float(b),duration_s=float(b-a),
        remaining=int(pause.remaining),over_next_100ms=int(pause.extra_descents_100ms),full_s=float(r.full_s),
        others_mean_s=float(group[group.run_id!=target].full_s.mean())),indent=2)+"\n")


def cells(base):
    picked=base["run_summary"].query("seed==2026 or (D_over_d==4.75 and seed==2054)")
    values=[]
    for r in picked.itertuples():
        run=Run.load(ROOT/r.source)
        gaps=base["pauses"].query("run_id==@r.run_id and basis=='downward' and threshold_tg==50")
        for snap in read_native(run):
            p,v,m=snap["pos"],snap["vel"],snap["mass"]
            t=snap["time"]
            if t>r.flow_exposure_s:continue
            active=not np.any((gaps.start_s<t)&(gaps.end_s>t))
            for size in (2,3):
                local,*_=cell_velocity(p,v,m,size*run.diameter)
                e=.5*m*np.sum((v-local)**2,axis=1)
                for region in ("system","neck","R1"):
                    mask=snap["masks"][region]
                    n=int(mask.sum())
                    values.append(dict(run_id=r.run_id,D_over_d=r.D_over_d,time_s=t,cell_d=size,region=region,
                                       active=active,n=n,fluct_per_grain_mgd=e[mask].sum()/n/run.energy if n else np.nan))
    pd.DataFrame(values).to_csv(OUT/"derived/cell_sensitivity.csv",index=False)


if __name__=="__main__":
    (OUT/"derived").mkdir(parents=True,exist_ok=True)
    data=load_data()
    micro(data)
    cells(data)
    t,c,s=align(data)
    for key,a in (("aligned_events",t),("matched_active",c),("aligned_summary",s)):
        a.to_csv(OUT/f"derived/{key}.csv",index=False)
    print("EVENT TABLES COMPLETE")
