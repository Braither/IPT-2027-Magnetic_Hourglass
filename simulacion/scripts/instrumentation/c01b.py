"""Read-only C0.1 analysis, with separate derived products."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import ks_2samp, wasserstein_distance, beta

from data import CAMPAIGN
from events import survival
from c01_analysis import THRESHOLDS

SOURCE=CAMPAIGN/"control_estadistico_C01"
OUT=CAMPAIGN/"control_estadistico_C01b"
LIMITS=(50,100,200,400,600,800,1000,1200)
QUANTILES=(.5,.75,.90,.95,.99,.999)


def decomposition(runs, gaps, crossings):
    rows=[]
    for rec in runs.itertuples(index=False):
        own=gaps[gaps.run_id==rec.run_id]
        events=crossings[crossings.run_id==rec.run_id]
        down=events.direction.eq("descendente")
        for basis,n in (("first",rec.first),("downward",rec.down),("net",rec.net)):
            sub=own[own.basis==("first" if basis=="first" else "downward")]
            evt=events[events.first_crossing==1] if basis=="first" else events[down] if basis=="downward" else events
            te=evt.time_s.to_numpy()
            signs=np.where(evt.direction=="descendente",1,-1)
            for cut in THRESHOLDS:
                group=sub[sub.threshold_tg==cut]
                for rule in ("full","excess"):
                    # Full pauses exclude open interiors. Excess retains the time
                    # up to the threshold before the interruption is declared.
                    aa=group.start_s.to_numpy()+(0 if rule=="full" else cut*rec.tg_s)
                    bb=group.end_s.to_numpy()
                    keep=bb>aa
                    aa,bb=aa[keep],bb[keep]
                    stop=rec.flow_exposure_s
                    paused=np.sum(bb-aa)
                    active=max(0,stop-paused)
                    f=active/stop
                    q=n/stop
                    qa=n/active if active>1e-12 else np.nan
                    inside=np.any((te[:,None]>aa)&(te[:,None]<bb),axis=1)
                    actual_active=np.sum(signs[~inside])
                    endpoints=sorted([(0.,0.)]+list(zip(aa,bb))+[(stop,stop)])
                    long=[(x[1],y[0]) for x,y in zip(endpoints,endpoints[1:]) if y[0]-x[1]>=.1]
                    # Assign a boundary timestamp to a single adjacent active segment.
                    choose=np.any([(te>=a)&(te<=b) for a,b in long],axis=0) if long else np.zeros(len(te),bool)
                    long_time=sum(b-a for a,b in long)
                    if np.isfinite(qa):
                        assert np.isclose(q,qa*f,atol=1e-10)
                    rows.append(dict(run_id=rec.run_id,D_over_d=rec.D_over_d,seed=rec.seed,basis=basis,threshold_tg=cut,rule=rule,
                        N=n,exposure_s=stop,pause_s=paused,active_s=active,active_fraction=f,total=q,active=qa,
                        ratio=q/qa if np.isfinite(qa) and qa else np.nan,
                        active_segment_rate=np.sum(signs[choose])/long_time if long_time else np.nan,
                        active_segment_crossings=int(np.sum(signs[choose])),
                        active_location_rate=actual_active/active if active>1e-12 else np.nan,
                        paused_signed_crossings=n-actual_active,closure=q-qa*f))
    return pd.DataFrame(rows)


def beverloo(x,C,k,tg):
    return C/tg*np.maximum(x-k,0)**1.5


def fit_model(x,y,tg,method):
    if method=="linearized":
        a,b=np.polyfit(x,(y*tg)**(2/3),1)
        return (a**1.5,-b/a) if a>0 else (np.nan,np.nan)
    return tuple(curve_fit(lambda x,C,k: beverloo(x,C,k,tg),x,y,p0=(.6,1.5),bounds=((0,-20),(50,min(x)-1e-7)),maxfev=1500)[0])


def fits(flow,runs,windows):
    tg=runs.tg_s.iloc[0]
    net=flow[(flow.basis=="net")&(flow.rule=="full")]
    stats=[]; errors=[]
    window=windows[(windows.species=="all")&(windows.fraction_start==.85)&(windows.fraction_end==.3)][["run_id","Q_count","n"]]
    rng=np.random.default_rng(312)
    for cut in (1,50):
        base=net[net.threshold_tg==cut].merge(runs[["run_id","down"]],on="run_id").merge(window,on="run_id",how="left")
        for q,ncol in (("total","down"),("active","down"),("Q_count","n"),("active_segment_rate","active_segment_crossings")):
            for min_n in (30,100,200):
                for low in (3.5,4.,4.5):
                    r=base[(base[ncol]>=min_n)&(base.D_over_d>=low)&(base[q]>0)]
                    if r.D_over_d.nunique()<3: continue
                    x,y=r.D_over_d.to_numpy(),r[q].to_numpy()
                    for method in ("linearized","direct"):
                        C,k=fit_model(x,y,tg,method)
                        if not np.isfinite(C):continue
                        pred=beverloo(x,C,k,tg)
                        label=dict(threshold_tg=cut,observable=q,min_descents=min_n,min_aperture=low,method=method)
                        loo=[]; boot=[]; seeds=sorted(r.seed.unique())
                        for seed in seeds:
                            j=r.seed!=seed
                            if r[j].D_over_d.nunique()>=3:
                                loo.append(fit_model(x[j],y[j],tg,method))
                        if low==3.5 and min_n==100:
                            for selection in rng.choice(seeds,(200,len(seeds)),replace=True):
                                idx=np.concatenate([np.flatnonzero(r.seed.to_numpy()==s) for s in selection])
                                if np.unique(x[idx]).size>=3:
                                    boot.append(fit_model(x[idx],y[idx],tg,method))
                        ci=np.nanquantile(boot,[.025,.975],axis=0).ravel() if boot else [np.nan]*4
                        stats.append(dict(**label,n_runs=len(r),excluded=len(base)-len(r),n_openings=r.D_over_d.nunique(),C=C,k=k,
                            rmse=np.sqrt(np.mean((y-pred)**2)),relative_rmse=np.sqrt(np.mean(((y-pred)/y)**2)),
                            loo_C_min=min(z[0] for z in loo),loo_C_max=max(z[0] for z in loo),
                            loo_k_min=min(z[1] for z in loo),loo_k_max=max(z[1] for z in loo),
                            C_lo=ci[0],k_lo=ci[1],C_hi=ci[2],k_hi=ci[3]))
                        errors.extend(dict(**label,run_id=row.run_id,D_over_d=row.D_over_d,down=row.down,
                            active_fraction=row.active_fraction,observed=actual,predicted=p,residual=actual-p)
                            for row,actual,p in zip(r.itertuples(),y,pred))
    return pd.DataFrame(stats),pd.DataFrame(errors)


def interval_analysis(intervals,flow,windows):
    i=intervals[(intervals.basis=="downward")&(intervals.boundary=="interior")].copy()
    w=windows[(windows.species=="all")&(windows.fraction_start==.85)&(windows.fraction_end==.3)]
    i=i.merge(w[["run_id","start_s","end_s"]],on="run_id",suffixes=("","_collect"))
    outputs=[]; distances=[]; quantiles=[]
    for threshold in (1,50):
        q=flow[(flow.basis=="downward")&(flow.rule=="full")&(flow.threshold_tg==threshold)]
        d=i.merge(q[["run_id","active"]],on="run_id")
        for scope,z in (("all",d),("active",d[d.duration_tg<threshold]),
                        ("collective",d[(d.start_s>=d.start_s_collect)&(d.end_s<=d.end_s_collect)])):
            for scale,keys in (("run",["run_id"]),("opening",["D_over_d"])):
                m=z.copy()
                g=m.groupby(keys)
                m["by_mean"]=m.duration_s/g.duration_s.transform("mean")
                m["by_median"]=m.duration_s/g.duration_s.transform("median")
                rate=g.active.transform("first") if scale=="run" else m.D_over_d.map(q.groupby("D_over_d").active.mean())
                m["by_rate"]=m.duration_s*rate
                m["threshold_tg"],m["scope"],m["scale"]=threshold,scope,scale
                outputs.append(m[["run_id","seed","D_over_d","start_s","end_s","duration_s","duration_tg",
                                  "threshold_tg","scope","scale","by_mean","by_median","by_rate"]])
                for key in ("duration_tg","by_mean","by_median","by_rate"):
                    byrun=[(name,float(j.D_over_d.iloc[0]),np.sort(j[key].dropna().to_numpy())) for name,j in m.groupby("run_id")]
                    for name,dd,s in byrun:
                        for prob in QUANTILES:
                            quantiles.append(dict(run_id=name,D_over_d=dd,threshold_tg=threshold,scope=scope,scale=scale,
                                                  variable=key,n=len(s),quantile=prob,value=np.quantile(s,prob)
                                                  if len(s)*(1-prob)>=5 else np.nan,
                                                  exceed_3=np.mean(s>3) if len(s) else np.nan,
                                                  exceed_10=np.mean(s>10) if len(s) else np.nan))
                    for (left,a,x),(right,b,y) in combinations(byrun,2):
                        if min(len(x),len(y))<10:continue
                        dquant={f"q{p*100:g}_delta":np.quantile(x,p)-np.quantile(y,p) if min(len(x),len(y))*(1-p)>=5 else np.nan
                                for p in QUANTILES}
                        distances.append(dict(left=left,right=right,D1=a,D2=b,within=a==b,n1=len(x),n2=len(y),scope=scope,
                            threshold_tg=threshold,scale=scale,variable=key,KS=ks_2samp(x,y).statistic,
                            wasserstein=wasserstein_distance(x,y),exceed_3_diff=np.mean(x>3)-np.mean(y>3),
                            exceed_10_diff=np.mean(x>10)-np.mean(y>10),**dquant))
    return pd.concat(outputs,ignore_index=True),pd.DataFrame(distances),pd.DataFrame(quantiles)


def capped_mean(values,censored,cap):
    km=survival([(float(v),"right_censored" if c else "resumed") for v,c in zip(values,censored)])
    grid=np.arange(cap)
    steps=np.asarray([r["duration_s"] for r in km])
    s=np.r_[1.,[r["survival"] for r in km]]
    integral=np.sum(s[np.searchsorted(steps,grid,side="right")])
    lower=float(np.minimum(values,cap).mean())
    upper=float(np.where(censored,cap,np.minimum(values,cap)).mean())
    identified=bool(steps[-1]>=cap or s[-1]==0)
    return float(integral) if identified else np.nan,lower,upper,km


def avalanches(av,runs,gaps):
    means=[]; risk=[]; exposure=[]
    seedmap=runs.set_index("run_id").seed
    for (dd,basis,threshold),group in av.groupby(["D_over_d","basis","threshold_tg"]):
        labels=dict(D_over_d=dd,basis=basis,threshold_tg=threshold)
        for scope,j in (("all",group),("first",group[group.opening_avalanche==1]),("later",group[group.opening_avalanche==0])):
            if j.empty:continue
            x=j["size"].to_numpy(int); c=j.right_censored.to_numpy(bool)
            seeds=j.run_id.map(seedmap).to_numpy()
            keys=dict(**labels,scope=scope,n_avalanches=len(x),n_runs=len(np.unique(seeds)),n_censored=int(c.sum()))
            def capped(cap):
                return capped_mean(x,c,cap)
            for cap in LIMITS:
                mean,lo,hi,curve=capped(cap)
                loo=[capped_mean(x[seeds!=s],c[seeds!=s],cap)[0] for s in np.unique(seeds) if np.any(seeds!=s)]
                means.append(dict(**keys,cap=cap,estimate=mean,lower=lo,upper=hi,
                                  loo_min=min((v for v in loo if np.isfinite(v)),default=np.nan),
                                  loo_max=max((v for v in loo if np.isfinite(v)),default=np.nan),
                                  all_observed_at_or_above_cap=bool(np.min(x)>=cap)))
            k=int((~c).sum()); n=int(x.sum()); rate=k/n
            exposure.append(dict(**keys,interruptions=k,grains_exposed=n,p=rate,
                log_inverse=-np.log(rate) if rate else np.nan,binomial_lo=beta.ppf(.025,k,n-k+1) if k else 0.,
                binomial_hi=beta.ppf(.975,k+1,n-k) if k<n else 1.,
                model_only=True,run_arrest_fraction=gaps[(gaps.D_over_d==dd)&(gaps.basis==basis)&
                    (gaps.threshold_tg==threshold)&(gaps.end_state=="right_censored")].run_id.nunique()/5))
            for row in curve:
                hazard=row["resolved"]/row["at_risk"]
                risk.append(dict(**keys,**row,size=row["duration_s"],hazard=hazard,
                                 geometric=(1-rate)**int(row["duration_s"])))
    return pd.DataFrame(means),pd.DataFrame(risk),pd.DataFrame(exposure)


def energy_relations(energy,gaps,runs,means,hazard):
    pop=runs.set_index("run_id")
    rows=[]
    for (ident,region),z in energy.groupby(["run_id","region"]):
        if region not in {"system","neck","R1"}:continue
        r=pop.loc[ident]
        z=z[(z.n>0)&(z.time_s<=r.flow_exposure_s)].copy()
        # One saved frame per nominal 10 ms. Keep the real timestamp.
        z["tick"]=np.rint(z.time_s/.01)
        z["offset"]=np.abs(z.time_s-.01*z.tick)
        z=z.sort_values("offset").drop_duplicates("tick")
        scale=r.initial_mass_kg/1200*9.81*(r.D_m/r.D_over_d)
        for threshold in (1,50):
            pg=gaps[(gaps.run_id==ident)&(gaps.basis=="downward")&(gaps.threshold_tg==threshold)]
            active=~np.any((z.time_s.to_numpy()[:,None]>pg.start_s.to_numpy())&
                           (z.time_s.to_numpy()[:,None]<pg.end_s.to_numpy()),axis=1)
            for scope,j in (("active",z[active]),("whole",z)):
                for metric in ("kt_J","kr_J","ktotal_J","kf_J"):
                    rows.append(dict(run_id=ident,seed=r.seed,D_over_d=r.D_over_d,region=region,scope=scope,
                                     threshold_tg=threshold,metric=metric,n=len(j),eps=(j[metric]/j.n/scale).mean()))
    df=pd.DataFrame(rows)
    summary=df.groupby(["D_over_d","region","scope","threshold_tg","metric"],as_index=False).eps.agg(["mean","count"]).reset_index()
    b=means[(means.basis=="downward")&(means.scope=="all")].drop(columns=["scope"])
    h=hazard[(hazard.basis=="downward")&(hazard.scope=="all")]
    t=summary.merge(b,on=["D_over_d","threshold_tg"]).merge(
        h[["D_over_d","threshold_tg","p","log_inverse","grains_exposed"]],on=["D_over_d","threshold_tg"])
    t["ln_restricted"]=np.log(t.estimate)
    t["sqrt_eps"]=np.sqrt(t["mean"])
    return df,t


def load_data():
    with sqlite3.connect((SOURCE/"derived/observables.sqlite").resolve().as_uri()+"?mode=ro",uri=True) as conn:
        tables={t:pd.read_sql_query(f"select * from {t}",conn) for t in
            ("run_summary","intervals","pauses","avalanches","crossings","population_windows","energy_summary","flow_series","global_signals","velocity")}
    tables["crossings"]=tables["crossings"][tables["crossings"].in_opening==1]
    return tables


def main():
    base=load_data()
    dest=OUT/"derived"
    dest.mkdir(exist_ok=True,parents=True)
    r,p,w=base["run_summary"],base["pauses"],base["population_windows"]
    flow=decomposition(r,p,base["crossings"])
    fit,resid=fits(flow,r,w)
    normalized,dist,q=interval_analysis(base["intervals"],flow,w)
    means,risk,hazard=avalanches(base["avalanches"],r,p)
    en,relation=energy_relations(base["energy_summary"],p,r,means,hazard)
    ref=means[(means.D_over_d==4)&(means.basis=="downward")&(means.threshold_tg==50)&(means.scope=="all")]
    counts=base["avalanches"].query("D_over_d==4 and basis=='downward' and threshold_tg==50")["size"]
    assert sorted(counts)==[306,363,784,1200,1200] and np.isclose(ref[ref.cap==1200].estimate.iloc[0],770.6)
    covariance=[]
    for keys,j in flow.groupby(["D_over_d","basis","threshold_tg","rule"]):
        j=j.dropna(subset=["active"])
        if not len(j):continue
        cov=np.mean((j.active-j.active.mean())*(j.active_fraction-j.active_fraction.mean()))
        covariance.append(dict(zip(("D_over_d","basis","threshold_tg","rule"),keys),
            n=len(j),total_mean=j.total.mean(),active_mean=j.active.mean(),fraction_mean=j.active_fraction.mean(),
            covariance=cov,mean_ratio=j.ratio.mean(),ratio_of_means=j.total.mean()/j.active.mean() if j.active.mean() else np.nan))
        assert np.isclose(j.total.mean(),j.active.mean()*j.active_fraction.mean()+cov)
    tables=dict(flow_decomposition=flow,flow_covariance=pd.DataFrame(covariance),beverloo_fits=fit,beverloo_residuals=resid,
                normalized_intervals=normalized,distribution_distances=dist,interval_quantiles=q,
                avalanche_restricted_means=means,avalanche_survival=risk,clogging_hazard=hazard,
                energy_by_run=en,energy_avalanche=relation)
    for name,t in tables.items():
        t.to_csv(dest/f"{name}.csv",index=False)
    print("BASIC TABLES COMPLETE",flush=True)


if __name__=="__main__":
    main()
