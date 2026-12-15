"""Stratified interruption exposures at archived crossing times."""
import numpy as np
import pandas as pd
from c01b import OUT,load_data


def contexts(b):
    rows=[]
    for r in b["run_summary"].itertuples():
        ident=r.run_id
        x=b["crossings"].query("run_id==@ident and direction=='descendente'").time_s.to_numpy()
        energy=b["energy_summary"].query("run_id==@ident and region=='neck' and n>0")
        pop=b["flow_series"].query("run_id==@ident")
        if not len(x):
            continue
        z=np.searchsorted(energy.time_s.to_numpy(),x,side="left")-1
        valid=z>=0
        em=np.full(len(x),np.nan)
        em[valid]=energy.per_grain_mgd.to_numpy()[z[valid]]
        age=np.full(len(x),np.nan)
        age[valid]=x[valid]-energy.time_s.to_numpy()[z[valid]]
        nn=pop.remaining.to_numpy()[np.clip(np.searchsorted(pop.time_s.to_numpy(),x,side="left")-1,0,len(pop)-1)]
        for threshold in (1,10,50):
            a=b["avalanches"].query("run_id==@ident and basis=='downward' and threshold_tg==@threshold").sort_values("sequence")
            stop=a.end_s.to_numpy();start=a.start_s.to_numpy()
            k=np.clip(np.searchsorted(stop,x-1e-10,side="left"),0,len(a)-1)
            first=np.searchsorted(x,start,side="left")
            size=np.arange(len(x))-first[k]+1
            event=(a.right_censored.to_numpy()[k]==0)&np.isclose(x,stop[k],rtol=0,atol=1e-10)
            assert event.sum()==int((a.right_censored==0).sum())
            rows.append(pd.DataFrame(dict(run_id=ident,seed=r.seed,D_over_d=r.D_over_d,threshold_tg=threshold,time_s=x,
                size=size,remaining=nn,preceding_neck_eps=em,snapshot_age_s=age,interruption=event.astype(int))))
    crossings=pd.concat(rows,ignore_index=True)
    selections=[]
    bins={"size":[0,50,100,200,400,800,1201],"remaining":[-1,200,400,600,800,1000,1201],
          "preceding_neck_eps":[-1,0.05,.2,.5,1,2,4,8,np.inf]}
    for key,edges in bins.items():
        z=crossings.assign(stratum=pd.cut(crossings[key],edges,include_lowest=True).astype("string"))
        a=z.groupby(["D_over_d","threshold_tg","stratum"],as_index=False).agg(
            grains_exposed=("interruption","size"),interruptions=("interruption","sum"),n_runs=("run_id","nunique"),
            maximum_preceding_snapshot_age_s=("snapshot_age_s","max"))
        a["p_per_grain"]=a.interruptions/a.grains_exposed
        a["stratifier"]=key
        selections.append(a)
    return pd.concat(selections,ignore_index=True)


if __name__=="__main__":
    contexts(load_data()).to_csv(OUT/"derived/hazard_context.csv",index=False)
