"""Análisis de formación, intervención y sincronización de M.III."""
from bisect import bisect_right
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import statistics
import sys

from run_miii import HERE,U,PLAN,D,DT,OPENING,INTERVENTIONS,campaign,csv_out
from analyze import summarize, survival, TG, EPS
from temporal import spectra, correlations
from data import frames
import matplotlib.pyplot as plt
import numpy as np

FREQ=(1,5,10,25)
PEAKS=(20,30)
COLORS={20:"#28658e",30:"#b85432"}
PHASE_BINS=12


def middle(values):
    x=[v for v in values if v is not None]
    return statistics.median(x) if x else None


def ratio(a,b):
    return a/b if a is not None and b else None


def pct(a):
    return "—" if a is None else f"{100*(a-1):+.1f} %"


def crossing_file(folder,ident,out,intervention=False):
    kinds={int(r["id"]):r["type"] for r in campaign.read_csv(folder/"estados/especies.csv")}
    rows=[dict(run_id=ident,species=kinds[int(r["particle_id"])],
               phase="pre_intervention" if float(r["time_s"])<=2+EPS else "intervention",**r)
          for r in campaign.read_csv(folder/"datos/eventos_cruce.csv")]
    if intervention:
        cols=("run_id","species","phase","event_id","time_s","particle_id","direction","first_crossing",
              "x_cross_m","vx_m_s","vy_m_s","in_opening")
        csv_out(out/"events"/f"{ident}.csv",rows,cols)
    return [r for r in rows if r["in_opening"]=="True" and float(r["time_s"])>=-EPS]


def intervals(downs,start,stop,complete):
    points=[start,*downs,stop]
    return [(a,b,i==len(points)-2 and not complete) for i,(a,b) in enumerate(zip(points,points[1:])) if b-a>EPS]


def intervention(row,out):
    ident=row["planned_run_id"]
    folder=Path(row["result_path"])
    m=json.loads((folder/"run.json").read_text())
    pre=m.get("prestate",{})
    end=max(0.,float(m["observed_time_s"])-2)
    valid=m.get("intervention_absolute_s") is not None
    events=crossing_file(folder,ident,out,True)
    downs=[float(e["time_s"])-2 for e in events if e["direction"]=="descendente" and float(e["time_s"])>2+EPS]
    hz=float(row["field_frequency_Hz"])
    peak=float(row["post_Bo"])
    first=downs[0] if downs else None
    extra=sum(t<=first+.1+EPS for t in downs[1:]) if first is not None else 0
    empty=m["termination_reason"]=="EXHAUSTED" and valid
    closes_fast=empty and first is not None and end<=first+.1+EPS
    sustained=(extra>=10 or closes_fast) if first is not None else False
    limited=first is not None and not sustained and end<first+.1-EPS
    later=intervals(downs,0.,end,empty)[1:] if downs else []
    recurrences=[(a,b,c) for a,b,c in later if b-a>=50*TG-EPS]
    phase=2*np.pi*hz*first if hz and first is not None else None
    return dict(run_id=ident,block=int(row["block"]),condition=row["condition_id"],frequency_Hz=hz,post_peak=peak,
                outcome=m["termination_reason"],valid_intervention=valid,archive_snapshot_exact=pre.get("archive_snapshot_exact"),
                case_matched=pre.get("paired"),prestate_sha256=pre.get("sha256"),
                archived_above=row["archived_above_2s"],above_before=pre.get("above"),age_before_s=pre.get("age_s"),
                above_after=m["N_above_neck_at_stop"],followup_s=end,first_recovery_s=first,first_censored=first is None and valid,
                first_field_Bo=peak*math.cos(phase)**2 if phase is not None else peak if first is not None else None,
                first_field_phase_rad=phase%(2*np.pi) if phase is not None else None,
                first_interaction_phase_rad=(2*phase)%(2*np.pi) if phase is not None else None,
                additional_descents_100ms=extra if first is not None else None,
                sustained=sustained if not limited and valid else None,sustained_limited=limited,
                depleted_within_100ms=closes_fast,complete=empty,recurrences_50tg=len(recurrences),
                terminal_recurrence=any(c for _,_,c in recurrences)), downs



def neck_metrics(path, ident, kinds, stage, selection):
    from scipy.spatial import cKDTree
    result=[]
    for step,state in frames(path,accept=lambda n:n in selection):
        q=np.c_[state["x"],state["y"]]
        magnetic=np.array([kinds[int(ident)]==1 for ident in state["id"]],dtype=bool)
        within=np.abs(q[:,0])<=OPENING/2+2*D
        xyz=q[magnetic&within]
        neighbors=[[] for _ in xyz]
        for a,b in cKDTree(xyz).query_pairs(1.05*D):
            neighbors[a].append(b)
            neighbors[b].append(a)
        unvisited=set(range(len(xyz)))
        components=[]
        while unvisited:
            pending=[unvisited.pop()]
            current=[]
            while pending:
                point=pending.pop()
                current.append(point)
                for n in neighbors[point]:
                    if n in unvisited:
                        unvisited.remove(n)
                        pending.append(n)
            components.append(current)
        largest=max(components,key=len,default=[])
        angle=coverage=None
        if len(largest)>1:
            points=xyz[largest]
            _,_,axes=np.linalg.svd(points-points.mean(axis=0),full_matrices=False)
            angle=math.degrees(math.acos(min(1,abs(axes[0,0]))))
            lo,hi=points[:,0].min()-D/2,points[:,0].max()+D/2
            coverage=max(0.,min(OPENING/2,hi)-max(-OPENING/2,lo))/OPENING
        result.append(dict(run_id=ident,stage=stage,step=step,selection=selection[step],neck_n=len(q),
                           neck_magnetic_n=int(magnetic.sum()),largest_magnetic_component=len(largest),
                           aperture_projected_fraction=coverage,angle_to_horizontal_deg=angle,geometric_link_radius_d=1.05))
    return result


def microscopy(manifest,recoveries):
    candidates={r["planned_run_id"]:r for r in manifest}
    extracted=[]
    post_selected=set()
    for r in recoveries:
        if not r["valid_intervention"]:
            continue
        f=Path(candidates[r["run_id"]]["result_path"])
        meta=json.loads((f/"run.json").read_text())
        step=meta["intervention_step"]
        mapping={int(e["id"]):int(e["type"]) for e in campaign.read_csv(f/"estados/especies.csv")}
        extracted.extend(neck_metrics(f/"estados/pre_neck.dump",r["run_id"],mapping,"intervención",{step:"antes"}))
        key=r["condition"],r["first_recovery_s"] is not None
        if key in post_selected or r["first_recovery_s"] is None:
            continue
        post_selected.add(key)
        period=meta["instrument"]["local_period_s"]
        stride=round(period/DT)
        at=r["first_recovery_s"]
        moments=(("previo_descenso",max(0,at-.02)),("primer_descenso",at),("posterior_descenso",at+.03))
        requested={round((step+t/DT)/stride)*stride:label for label,t in moments}
        p=f/"datos/cuello_0p2ms.dump.gz"
        if p.exists():
            extracted.extend(neck_metrics(p,r["run_id"],mapping,"intervención",requested))
    return extracted

def phase_exposure(start,end,period):
    ticks=np.arange(PHASE_BINS+1)/PHASE_BINS*period
    def accum(s):
        cycles=math.floor(s/period)
        return cycles*np.diff(ticks)+np.clip(s-cycles*period-ticks[:-1],0,np.diff(ticks))
    return accum(end)-accum(start)


def phase_table(ident,block,cond,experiment,hz,start,stop,down,up,gaps):
    if stop<=start or hz<=0:
        return []
    period=1/(2*hz)
    reg=phase_exposure(start,stop,period)
    at_risk=np.zeros(PHASE_BINS)
    starts={t:np.zeros(PHASE_BINS,dtype=int) for t in (1,10,50)}
    resumed=np.zeros(PHASE_BINS,dtype=int)
    def bin(t):
        return min(PHASE_BINS-1,int((t%period)/period*PHASE_BINS))
    gross=np.bincount([bin(t) for t in down],minlength=PHASE_BINS)
    rising=np.bincount([bin(t) for t in up],minlength=PHASE_BINS)
    for a,b,censored,already_eligible in gaps:
        if not already_eligible:
            for t in starts:
                if b-a>=t*TG-EPS:
                    starts[t][bin(a)]+=1
        lo=max(start,a if already_eligible else a+50*TG)
        hi=min(stop,b)
        if hi>lo+EPS:
            at_risk+=phase_exposure(lo,hi,period)
        if (already_eligible or b-a>=50*TG-EPS) and not censored and b<=stop+EPS:
            resumed[bin(b)]+=1
    return [dict(run_id=ident,block=block,condition=cond,experiment=experiment,frequency_Hz=hz,
                 phase_bin=j,phase_rad=2*np.pi*(j+.5)/PHASE_BINS,exposure_s=e,
                 net=int(gross[j]-rising[j]),descents=int(gross[j]),ascents=int(rising[j]),
                 pause_starts_1tg=int(starts[1][j]),pause_starts_10tg=int(starts[10][j]),
                 pause_starts_50tg=int(starts[50][j]),recovery_risk_s=float(at_risk[j]),recoveries=int(resumed[j]),
                 phase_net_flux=float((gross[j]-rising[j])/e) if e>EPS else None,
                 recovery_rate_s=float(resumed[j]/at_risk[j]) if at_risk[j]>EPS else None)
            for j,e in enumerate(reg)]


def blind_frequency(downs,span,dt=.001):
    """Use only crossing times and exposure; the applied frequency is scored later."""
    n=int((span+EPS)/dt)
    if n<250 or len(downs)<50:
        return None,[],[],np.empty(0),np.empty(0)
    edges=np.linspace(0,n*dt,n+1)
    counts=np.histogram(downs,bins=edges)[0]/dt
    times=edges[:-1]+dt/2
    ps=spectra(times,counts,"downward_flux")
    fr=np.array([p["frequency_Hz"] for p in ps])
    power=np.array([p["power_density"] for p in ps])
    possible=(fr>=max(1.5,3/(n*dt)))&(fr<=125)
    if not possible.any():
        return None,ps,[],times,counts
    index=np.flatnonzero(possible)[np.argmax(power[possible])]
    background=float(np.median(power[possible]))
    score=float(power[index]/background) if background>0 else 0.
    prediction=float(fr[index]/2) if score>=15 else None
    ac=correlations(times,counts,counts,"caudal","caudal",min(.5,n*dt/2))
    return (prediction,float(fr[index]),score,1/(n*dt)),ps,ac,times,counts


def condition_table(rows,gaps):
    labels=["C0","H10","H15","H20","H30"]+[f"P{p}_f{f}" for p in PEAKS for f in FREQ]
    lookup={(r["block"],r["condition"]):r for r in rows}
    result=[]
    pairs=[]
    grouped_gaps=defaultdict(list)
    for g in gaps:
        grouped_gaps[g["run_id"]].append(g)
    for label in labels:
        records=[r for r in rows if r["condition"]==label]
        long=[g for r in records for g in grouped_gaps[r["run_id"]] if g["primary_age_s"]>=50*TG-EPS]
        classified=[g for g in long if g["reached_1s"] or not g["censored"]]
        rec=dict(condition=label,n=len(records),empty=sum(r["complete"] for r in records),
                 censored=sum(r["discharge_censored"] for r in records),median_empty_s=middle([r["discharge_s"] for r in records if r["complete"]]),
                 blocked=sum(r["blocked_at_cut"] for r in records),persistent_1s=sum(g["reached_1s"] for g in classified),
                 long_classified=len(classified),long_censored=len(long)-len(classified),
                 median_effective_Bo=middle([r["effective_Bo"] for r in records]))
        for t in (1,10,50):
            rec[f"with_pause_{t}tg"]=sum(r[f"pauses_{t}tg"]>0 for r in records)
        for n in (200,600,1200):
            x=[r[f"J{n}"] for r in records if r[f"J{n}"] is not None]
            rec.update({f"J{n}_count":sum(x),f"J{n}_classified":len(x),f"J{n}_censored":len(records)-len(x)})
        result.append(rec)
        if not label.startswith("P"):
            continue
        peak=int(label[1:].split("_")[0])
        f=int(label.split("_f")[1])
        for r in records:
            for basis,c in (("pico",f"H{peak}"),("media",f"H{peak//2}")):
                ctrl=lookup.get((r["block"],c))
                if ctrl:
                    pairs.append(dict(block=r["block"],condition=label,reference=c,basis=basis,peak=peak,f=f,
                        active_ratio=ratio(r["active"],ctrl["active"]),total_ratio=ratio(r["net_mean"],ctrl["net_mean"]),
                        window_ratio=ratio(r["active_85_30"],ctrl["active_85_30"]),
                        block_delta=int(r["blocked_at_cut"])-int(ctrl["blocked_at_cut"]),
                        pause50_delta=int(r["pauses_50tg"]>0)-int(ctrl["pauses_50tg"]>0)))
    return result,pairs


def aggregate_phase(rows):
    grouped=defaultdict(list)
    for r in rows: grouped[(r["experiment"],r["condition"],r["frequency_Hz"],r["phase_bin"])].append(r)
    result=[]
    for (exp,cond,f,j),r in sorted(grouped.items()):
        sums={k:sum(s[k] for s in r) for k in ("exposure_s","net","pause_starts_1tg","pause_starts_10tg","pause_starts_50tg","recovery_risk_s","recoveries")}
        result.append(dict(experiment=exp,condition=cond,frequency_Hz=f,phase_bin=j,phase_rad=r[0]["phase_rad"],
                           n_preps=len({s["block"] for s in r}),**sums,flux=ratio(sums["net"],sums["exposure_s"]),
                           recovery_hazard=ratio(sums["recoveries"],sums["recovery_risk_s"])))
    return result


def harmonics(phases):
    by=defaultdict(list)
    for r in phases:
        if r["experiment"]=="A": by[r["run_id"]].append(r)
    data=[]
    for ident,rows in by.items():
        ordered=sorted(rows,key=lambda r:r["phase_bin"])
        exp=np.array([r["exposure_s"] for r in ordered])
        keep=exp>EPS
        if not keep.all(): continue
        count=np.array([r["net"] for r in ordered])
        phase=np.array([r["phase_rad"] for r in ordered])
        model=np.c_[np.ones(len(phase)),np.cos(phase),np.sin(phase)]
        co=np.linalg.lstsq(model*np.sqrt(exp[:,None]),count/np.sqrt(exp),rcond=None)[0]
        angle=math.atan2(co[2],co[1])%(2*math.pi)
        hz=ordered[0]["frequency_Hz"]
        data.append(dict(run_id=ident,condition=ordered[0]["condition"],block=ordered[0]["block"],frequency_Hz=hz,
                         cycles=sum(exp)*2*hz,mean_flux=co[0],amplitude=math.hypot(co[1],co[2]),
                         relative_amplitude=math.hypot(co[1],co[2])/co[0] if co[0]>0 else None,
                         phase_max_rad=angle,lag_from_magnetic_min_s=(angle-math.pi)/(4*math.pi*hz)))
    return data


def plots(out,table,pairs,recovery,phase,spectral,representative):
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(2,2,figsize=(11,7),layout="constrained",sharex=True)
    for line,basis in zip(ax,("media","pico")):
        for axis,key,title in zip(line,("active_ratio","total_ratio"),("Activo","Neto medio")):
            axis.axhline(1,color=".55",lw=1)
            for p in PEAKS:
                med=[]
                for f in FREQ:
                    val=[r[key] for r in pairs if r["peak"]==p and r["f"]==f and r["basis"]==basis and r[key] is not None]
                    if val:
                        axis.scatter([f]*len(val),val,s=12,alpha=.23,color=COLORS[p])
                        med.append((f,middle(val)))
                if med: axis.plot(*zip(*med),marker="o",color=COLORS[p],label=f"Pico {p}")
            axis.set(title=f"{title}, igual {basis}",xscale="log",xticks=FREQ,xticklabels=FREQ,ylabel="Razón al control")
            if axis.lines[1:]: axis.legend(fontsize=8)
    for axis in ax[-1]: axis.set_xlabel("Frecuencia del campo (Hz)")
    fig.savefig(out/"MIII-01.png",dpi=165)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(13,4.6),layout="constrained")
    for axis,peak in zip(ax,PEAKS):
        labels=[f"H{peak//2}",f"H{peak}",*[f"P{peak}_f{f}" for f in FREQ]]
        chosen=[next(r for r in table if r["condition"]==c) for c in labels]
        x=np.arange(len(labels))
        for i,(k,name) in enumerate((("with_pause_1tg","1 tg"),("with_pause_10tg","10 tg"),("with_pause_50tg","50 tg"),("blocked","Bloqueo a 2 s"))):
            xx=x+(i-1.5)*.19
            yy=[r[k]/r["n"] if r["n"] else 0 for r in chosen]
            axis.bar(xx,yy,.18,label=name)
            for a,b,r in zip(xx,yy,chosen):
                if r["n"]: axis.text(a,b+.02,f'{r[k]}/{r["n"]}',fontsize=6,ha="center",rotation=50)
        axis.set(title=f"Pico {peak}",xticks=x,xticklabels=labels,ylim=(0,1.22),ylabel="Fracción de preparaciones")
        axis.legend(ncol=2,fontsize=7)
    fig.savefig(out/"MIII-02.png",dpi=165)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,4.2),layout="constrained")
    labels=[n for n,_,_ in INTERVENTIONS]
    names=["Continuación","Reducción","Apagado","0,1 Hz","1 Hz","10 Hz"]
    for j,(cond,name) in enumerate(zip(labels,names)):
        q=[r for r in recovery if r["condition"]==cond]
        ok=sum(r["first_recovery_s"] is not None for r in q)
        sustained=sum(r["sustained"] is True for r in q)
        if not q: continue
        ax[0].bar(j-.15,ok/len(q),.28,color="#287895")
        ax[0].bar(j+.15,sustained/len(q),.28,color="#764a8e")
        ax[0].text(j-.15,ok/len(q)+.025,f"{ok}/{len(q)}",ha="center",fontsize=7)
        ax[0].text(j+.15,sustained/len(q)+.025,f"{sustained}/{len(q)}",ha="center",fontsize=7)
        xx,yy=survival([(r["first_recovery_s"] if r["first_recovery_s"] is not None else r["followup_s"],r["first_recovery_s"] is None) for r in q])
        ax[1].step(xx,[1-y for y in yy],where="post",label=name)
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color="#287895",label="Primer descenso"),Patch(color="#764a8e",label="Sostenida")],fontsize=8)
    ax[0].set(xticks=range(len(names)),xticklabels=names,ylim=(0,1.15),ylabel="Fracción de ramas")
    ax[0].tick_params(axis="x",rotation=24)
    ax[1].set(xlabel="Tiempo desde intervención (s)",ylabel="Probabilidad acumulada de recuperación",xlim=(0,5))
    if ax[1].lines: ax[1].legend(fontsize=8)
    fig.savefig(out/"MIII-03.png",dpi=165)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,4),layout="constrained")
    by=defaultdict(list)
    for r in phase: by[r["experiment"],r["condition"]].append(r)
    for (kind,cond),values in by.items():
        hz=values[0]["frequency_Hz"]
        if kind=="AF" or (kind=="A" and hz not in (5,25)): continue
        key="flux" if kind=="A" else "recovery_hazard"
        pairs_phase=[(r["phase_rad"]/np.pi,r[key]) for r in values if r[key] is not None]
        if pairs_phase: ax[int(kind=="B")].plot(*zip(*pairs_phase),marker="o",ms=3,label=cond)
    for a,title,y in zip(ax,("Formación","Intervención"),("Caudal neto (granos/s)","Recuperaciones por segundo en riesgo")):
        a.axvline(1,color=".6",ls="--",lw=1)
        a.set(title=title,xlabel="Fase dipolar / π",ylabel=y,xlim=(0,2))
        if len(a.lines)>1: a.legend(fontsize=8)
    fig.savefig(out/"MIII-04.png",dpi=165)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,4.2),layout="constrained")
    for c,curve in representative.items():
        if curve:
            sf=[d for d in curve if 0<d["frequency_Hz"]<=120]
            ax[0].semilogy([d["frequency_Hz"] for d in sf],[max(d["power_density"],1e-9) for d in sf],label=c,alpha=.85)
    ax[0].set(xlabel="Frecuencia (Hz)",ylabel="Densidad espectral del caudal")
    if ax[0].lines: ax[0].legend(fontsize=8)
    static=sum(r["eligible"] and r["actual_f"]==0 for r in spectral)
    false=sum(r["eligible"] and r["actual_f"]==0 and r["estimated_f"] is not None for r in spectral)
    counts=[(false,static)]+[(sum(r["hit"] is True and r["actual_f"]==f for r in spectral),sum(r["eligible"] and r["actual_f"]==f and r["cycles"]>=3 for r in spectral)) for f in FREQ]
    ax[1].bar(range(len(counts)),[a/b if b else 0 for a,b in counts],color=["#777",*[COLORS[20]]*4])
    for i,(a,b) in enumerate(counts):
        if b: ax[1].text(i,a/b+.023,f"{a}/{b}",ha="center",fontsize=8)
    ax[1].set(xticks=range(len(counts)),xticklabels=["Estático (FP)",*FREQ],
              ylabel="Fracción evaluable",ylim=(0,1.15),xlabel="Frecuencia real (Hz)")
    fig.savefig(out/"MIII-05.png",dpi=165)
    plt.close(fig)


def write_report(out,manifest,table,pairs,recoveries,phases,harmonic,estimates,errors):
    good=[r for r in recoveries if r["valid_intervention"] and r["outcome"]!="UPPER_ESCAPE"]
    statuses=Counter(r["status"] for r in manifest)
    groups=Counter((r["stage"],r["block"]) for r in manifest if r["status"]=="VALID")
    exact={r["block"]:r["archive_snapshot_exact"] for r in good}
    conditions={r["condition"]:r for r in table}
    lines=["# M.III · Campo oscilatorio y recuperación del flujo","",
           f"**{statuses['VALID']}/264** realizaciones nuevas válidas. Bloques completos de formación "
           f"**{sum(n==9 for n in groups.values())}/20** e intervención **{sum(n==6 for n in groups.values())}/14**. "
           f"Escapes superiores **{statuses['ESCAPE']}**, fallos técnicos **{statuses['FAILED']}**, "
           f"ramas sin estado bloqueado emparejable **{statuses['UNMATCHED']}**, "
           f"casos cortados por presupuesto **{statuses['BUDGET']}**, casos sin iniciar **{statuses['READY']}**, "
           f"errores de posproceso **{len(errors)}**.","",
           f"Se reutilizaron **{sum(conditions[c]['n'] for c in ('C0','H10','H20','H30'))}/80** controles. "
           f"En intervención se documentaron **{sum(v is True for v in exact.values())}/{len(exact)}** estados"
           " con archivo de partículas idéntico al de H30. Cuando el archivo difiere, se exige un bloqueo reproducible y hash idéntico entre ramas. "
           "El motor conserva los contactos al cambiar el campo en la misma sesión. El archivo de estado compara posiciones, velocidades, rotación e IDs.",
           "", "## Formación de interrupciones","",
           "| Condición | Válidas | Vaciadas a 2 s | Censuradas | Bloqueos a 2 s | Pausa ≥50 tg | Persistencia ≥1 s | Bo efectivo mediano | Activo vs. igual media |",
           "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in table:
        rel=[p["active_ratio"] for p in pairs if p["condition"]==r["condition"] and p["basis"]=="media" and p["active_ratio"] is not None]
        persistence=f'{r["persistent_1s"]}/{r["long_classified"]}' if r["long_classified"] else "—"
        effective="—" if r["median_effective_Bo"] is None else f'{r["median_effective_Bo"]:.2f}'
        lines.append(f'| {r["condition"]} | {r["n"]} | {r["empty"]} | {r["censored"]} | {r["blocked"]} | '
                     f'{r["with_pause_50tg"]} | {persistence} | {effective} | {pct(middle(rel))} ({len(rel)}) |')
    lines += ["","**Caudal y frecuencia.** Los cambios son medianas de razones dentro de cada preparación. "
              "El caudal activo excluye pausas de 10 tiempos gravitacionales o más. "
              "El Bond efectivo se integra desde la apertura hasta el vaciado o corte principal. El Bond medio por ciclo es 10 o 15.",
              ""]
    for peak in PEAKS:
        for f in FREQ:
            condition=f"P{peak}_f{f}"
            cmp=[r for r in pairs if r["condition"]==condition and r["basis"]=="media" and r["active_ratio"] is not None]
            cmp_peak=[r for r in pairs if r["condition"]==condition and r["basis"]=="pico" and r["active_ratio"] is not None]
            if cmp or cmp_peak:
                q=conditions[condition]
                lines.append(f'- Pico {peak}, {f} Hz: activo {pct(middle([r["active_ratio"] for r in cmp]))} frente a igual media '
                             f'(n={len(cmp)}) y {pct(middle([r["active_ratio"] for r in cmp_peak]))} frente a igual pico '
                             f'(n={len(cmp_peak)}); bloqueos {q["blocked"]}/{q["n"]}.')
    lines += ["","## Recuperación de bloqueos establecidos","",
              "| Intervención | Estados | Primer descenso | Sostenidas / clasificadas | Vaciadas | Mediana al primer descenso observado (s) |",
              "|---|---:|---:|---:|---:|---:|"]
    for name,_,hz in INTERVENTIONS:
        r=[e for e in good if e["condition"]==name]
        seen=[e["first_recovery_s"] for e in r if e["first_recovery_s"] is not None]
        paired={e["block"]:e for e in r}
        control={e["block"]:e for e in good if e["condition"]=="keep"}
        discord=Counter((paired[b]["first_recovery_s"] is not None,control[b]["first_recovery_s"] is not None) for b in paired.keys()&control.keys())
        css=[e for e in r if e["sustained"] is not None]
        st=f'{sum(e["sustained"] is True for e in css)}/{len(css)}'
        delay=f'{statistics.median(seen):.3f}' if seen else "—"
        lines.append(f'| {name} | {len(r)} | {len(seen)} | {st} | {sum(e["complete"] for e in r)} | {delay} |')
    lines += ["","Un primer descenso ausente al final se censura a la exposición observada. "
              "La recuperación sostenida exige diez descensos adicionales en 100 ms o que se vacíe en esa ventana. La tabla conserva los casos sin tiempo suficiente.",
              "", "**Contrastes con continuación, usando solo estados comunes.**"]
    cont={r["block"]:r for r in good if r["condition"]=="keep"}
    for name,_,_ in INTERVENTIONS[1:]:
        subset=[r for r in good if r["condition"]==name and r["block"] in cont]
        if subset:
            gains=sum(r["first_recovery_s"] is not None and cont[r["block"]]["first_recovery_s"] is None for r in subset)
            losses=sum(r["first_recovery_s"] is None and cont[r["block"]]["first_recovery_s"] is not None for r in subset)
            lines.append(f"- {name}: {gains} recuperaciones exclusivas de la intervención y {losses} exclusivas de continuación, en {len(subset)} pares.")
    lines += ["","## Fase y reconstrucción de frecuencia","",
              "La fase dipolar es (4πft) con el cero en el máximo de Bond. El mínimo ocurre en π. "
              "La tasa de recuperación divide el número de eventos por el tiempo disponible en cada fase con una pausa en riesgo."]
    for name,_,hz in INTERVENTIONS:
        if not hz: continue
        sub=[r for r in good if r["condition"]==name and r["first_field_Bo"] is not None]
        if sub:
            bins=[r for r in phases if r["experiment"]=="B" and r["condition"]==name]
            low=[r for r in bins if math.cos(r["phase_rad"])<=0]
            risk=sum(r["recovery_risk_s"] for r in bins)
            fraction=sum(r["recovery_risk_s"] for r in low)/risk if risk else math.nan
            med=statistics.median(r["first_field_Bo"] for r in sub)
            low_count=sum(r["first_field_Bo"]<=15 for r in sub)
            lines.append(f"- {hz:g} Hz: **{low_count}/{len(sub)}** primeros descensos en la mitad de Bond bajo. "
                         f"Esa mitad representó **{100*fraction:.1f} %** de la exposición total en riesgo. Bond mediano al recuperar **{med:.2f}**.")
    lines += ["","El estimador ciego usa el pico de mayor potencia entre 1,5 y 125 Hz con al menos tres ciclos del pico y una razón de potencia a fondo de 15. "
              "Infiere (f) como la mitad de esa frecuencia y se puntúa dentro de media separación de Fourier para (2f). "
              "Los ensayos con menos de tres ciclos dipolares informan la respuesta transitoria. La prueba se aplica igual a controles estáticos.",
              ""]
    n_static=sum(r["eligible"] and r["actual_f"]==0 for r in estimates)
    fp=sum(r["eligible"] and r["actual_f"]==0 and r["estimated_f"] is not None for r in estimates)
    lines.append(f"- Falsos positivos estáticos: **{fp}/{n_static}**.")
    for hz in FREQ:
        trials=[r for r in estimates if r["actual_f"]==hz and r["eligible"] and r["cycles"]>=3]
        transient=sum(r["actual_f"]==hz and r["cycles"]<3 for r in estimates)
        lines.append(f'- {hz} Hz: **{sum(r["hit"] is True for r in trials)}/{len(trials)}** aciertos evaluables. '
                     f'{transient} realizaciones cubrieron menos de tres ciclos dipolares.')
    lines += ["","Los resultados por preparación incluyen comparación con ambos controles, autocorrelación, potencia en f y sus armónicos, "
              "y fase de los eventos. Las curvas de supervivencia identifican los intervalos terminales censurados. Los agregados del cuello se definen por distancia entre centros de hasta 1,05 diámetros; sus métricas son geométricas y no miden fuerzas de contacto. "
              "Beverloo y el modelo de trampas sirven como referencias conceptuales. La precisión a 5 µs y la variación entre semillas limitan la interpretación de diferencias pequeñas.",
              "", "[Caudal](MIII-01.png) · [Interrupciones](MIII-02.png) · [Recuperación](MIII-03.png) · [Fase](MIII-04.png) · [Espectros](MIII-05.png)"]
    (out/"INFORME.md").write_text("\n".join(lines)+"\n")


def analyze(manifest=None):
    manifest=campaign.read_csv(PLAN) if manifest is None else manifest
    out=HERE/("preview" if "--preview" in sys.argv else "report")
    out.mkdir(exist_ok=True)
    (out/"events").mkdir(exist_ok=True)
    archived=[r for r in campaign.read_csv(U/"manifest.csv") if r["condition_id"] in {"C0","H10","H20","H30"}]
    formations=[]
    gaps=[]
    phases=[]
    phase_events=[]
    recovery=[]
    estimates=[]
    full_spectra=[]
    autocorr=[]
    flow_windows=[]
    energy=[]
    species=[]
    inter_series=[]
    errors=[]
    representative={}
    for row in archived+manifest:
        if row["status"] not in {"VALID","REUSED","ESCAPE","UNMATCHED"} or not row["result_path"]: continue
        ident=row["planned_run_id"]
        folder=Path(row["result_path"])
        try:
            if row.get("experiment")=="B":
                s,down=intervention(row,out)
                recovery.append(s)
                hz=s["frequency_Hz"]
                if not s["valid_intervention"] or s["outcome"]=="UPPER_ESCAPE":
                    continue
                crossing=crossing_file(folder,ident,out)
                up=[float(r["time_s"])-2 for r in crossing if r["direction"]=="ascendente" and float(r["time_s"])>2+EPS]
                span=s["followup_s"]
                parts=intervals(down,0.,span,s["complete"])
                phases.extend(phase_table(ident,s["block"],s["condition"],"B",hz,0,span,down,up,
                                       [(a,b,c,i==0) for i,(a,b,c) in enumerate(parts)]))
                inter_series.extend(dict(run_id=ident,block=s["block"],condition=s["condition"],start_s=a,end_s=b,
                                          duration_s=b-a,censored=c,preexisting=i==0) for i,(a,b,c) in enumerate(parts))
                if hz:
                    phase_events.extend(dict(run_id=ident,condition=s["condition"],event="recuperación" if i==0 else "descenso",
                                             time_s=t,phase_rad=(4*np.pi*hz*t)%(2*np.pi)) for i,t in enumerate(down))
                continue
            s,g=summarize(row,out)
            peak=float(row.get("magnetic_Bond") or 0)
            hz=float(row.get("field_frequency_Hz") or 0) if row["field_type"]=="periodic" else 0.
            span=s["primary_stop_s"]
            effective=peak*(.5+math.sin(4*math.pi*hz*span)/(8*math.pi*hz*span)) if hz else peak
            s.update(frequency_Hz=hz,dipolar_frequency_Hz=2*hz,nominal_cycle_Bo=peak/2 if hz else peak,
                     effective_Bo=effective,dipolar_cycles=2*hz*span,
                     first_block_first_descents=next((r["first_descents_before"] for r in g if r["primary_age_s"]>=50*TG-EPS),None))
            formations.append(s)
            gaps.extend(g)
            crossing=crossing_file(folder,ident,out)
            down=[float(r["time_s"]) for r in crossing if r["direction"]=="descendente" and float(r["time_s"])<=span+EPS]
            up=[float(r["time_s"]) for r in crossing if r["direction"]=="ascendente" and float(r["time_s"])<=span+EPS]
            for kind in ("1","2"):
                sel=[r for r in crossing if r["species"]==kind and float(r["time_s"])<=span+EPS]
                net=sum(1 if r["direction"]=="descendente" else -1 for r in sel)
                species.append(dict(run_id=ident,condition=s["condition"],species=kind,net=net,
                                    remaining_above=600-net if s["outcome"]!="UPPER_ESCAPE" else None,
                                    median_v_down_m_s=middle([-float(r["vy_m_s"]) for r in sel if r["direction"]=="descendente"])))
            samples=np.loadtxt(folder/"datos/descarga.dat",ndmin=2)
            samples=samples[samples[:,0]<=span+EPS]
            for name,i in (("Ktrans_J",4),("Krot_J",5),("Ug_J",7),("Kstar_cuello",9)):
                energy.append(dict(run_id=ident,condition=s["condition"],observable=name,max=float(samples[:,i].max()),mean=float(samples[:,i].mean())))
            if s["outcome"]=="UPPER_ESCAPE":
                continue
            if hz:
                primary=[(k["start_s"],min(span,k["end_s"]),k["primary_censored"],False) for k in g if k["primary_age_s"]>0]
                phases.extend(phase_table(ident,s["block"],s["condition"],"A",hz,0.,span,down,up,primary))
                follow=[(k["start_s"],k["end_s"],k["censored"],False) for k in g if k["end_s"]>span+EPS]
                if follow:
                    horizon=max(k[1] for k in follow)
                    phases.extend(phase_table(ident,s["block"],s["condition"],"AF",hz,span,horizon,[],[],follow))
                for k in g:
                    if k["duration_s"]>=TG-EPS:
                        for name,t in (("inicio_pausa",k["start_s"]),("recuperación",None if k["censored"] else k["end_s"])):
                            if t is not None: phase_events.append(dict(run_id=ident,condition=s["condition"],event=name,
                                                                        time_s=t,phase_rad=(4*np.pi*hz*t)%(2*np.pi)))
            guess,ps,ac,_,_=blind_frequency(down,span)
            pred,peak_hz,score,df=guess if guess is not None else (None,None,None,None)
            cycles=2*hz*span if hz else 0.
            info=dict(run_id=ident,block=s["block"],condition=s["condition"],actual_f=hz,estimated_f=pred,cycles=cycles,
                      eligible=guess is not None,spectral_spacing_Hz=df,peak_Hz=peak_hz,peak_to_background=score,
                      hit=(pred is not None and abs(2*pred-2*hz)<=df/2+EPS) if hz and cycles>=3 and df else None)
            if ps:
                frequencies=np.array([v["frequency_Hz"] for v in ps])
                for name,multiple in (("f",1),("f2",2),("f4",4),("f6",6)):
                    info[f"power_{name}"]=ps[int(np.argmin(np.abs(frequencies-multiple*hz)))]["power_density"] if hz else None
                if s["condition"] in {"C0","H15","H30","P20_f5","P30_f25"} and s["condition"] not in representative:
                    representative[s["condition"]]=ps
                    full_spectra.extend(dict(run_id=ident,condition=s["condition"],**v) for v in ps)
                autocorr.extend(dict(run_id=ident,condition=s["condition"],**v) for v in ac if v["lag_s"]>=0 and round(v["lag_s"]/.001)%5==0)
            estimates.append(info)
            for width in sorted({.005, .02, *( [1/(2*hz*8),1/(2*hz*16)] if hz else [])}):
                n=int(span/width)
                if not n: continue
                edges=np.r_[np.linspace(0,n*width,n+1),span] if span-n*width>EPS else np.linspace(0,n*width,n+1)
                hs=np.histogram(down,edges)[0]-np.histogram(up,edges)[0]
                flow_windows.extend(dict(run_id=ident,condition=s["condition"],nominal_bin_s=width,start_s=a,end_s=b,net=int(c),net_rate=c/(b-a))
                                    for a,b,c in zip(edges,edges[1:],hs))
        except (OSError,KeyError,ValueError,AttributeError,TypeError,ZeroDivisionError) as exc:
            errors.append(dict(run_id=ident,error=f"{type(exc).__name__}: {exc}"))
    valid=[r for r in formations if r["outcome"]!="UPPER_ESCAPE"]
    rec=[r for r in recovery if r["valid_intervention"] and r["outcome"]!="UPPER_ESCAPE"]
    table,pairs=condition_table(valid,gaps)
    agg=aggregate_phase(phases)
    harm=harmonics(phases)
    intervention_pairs=[]
    branch_index={(r["block"],r["condition"]):r for r in rec}
    for r in rec:
        for ref in ("keep","half","off"):
            c=branch_index.get((r["block"],ref))
            if c is None or c is r or r["prestate_sha256"]!=c["prestate_sha256"]:
                continue
            intervention_pairs.append(dict(block=r["block"],condition=r["condition"],control=ref,
                first_recovered=r["first_recovery_s"] is not None,control_recovered=c["first_recovery_s"] is not None,
                sustained=r["sustained"],control_sustained=c["sustained"],empty=r["complete"],control_empty=c["complete"],
                delay_s=r["first_recovery_s"],control_delay_s=c["first_recovery_s"],
                delay_censored=r["first_censored"],control_delay_censored=c["first_censored"]))
    curves=[]
    gap_groups=defaultdict(list)
    pause_groups=defaultdict(list)
    for g in gaps:
        if g["primary_age_s"]>0 and g["kind"]!="arrest_from_opening":
            gap_groups[g["condition"]].append(g)
        if g["duration_s"]>=TG-EPS:
            pause_groups[g["run_id"]].append(g)
    between_pauses=[]
    for ident,gs in pause_groups.items():
        for threshold in (1,10,50):
            qualifying=[g for g in gs if g["duration_s"]>=threshold*TG-EPS]
            for a,b in zip(qualifying,qualifying[1:]):
                between_pauses.append(dict(run_id=ident,condition=a["condition"],threshold_tg=threshold,
                    first_start_s=a["start_s"],next_start_s=b["start_s"],elapsed_s=b["start_s"]-a["start_s"],
                    first_origin=a["origin"],next_origin=b["origin"]))
    for cond,group in gap_groups.items():
        means=defaultdict(list)
        for g in group:
            if not g["primary_censored"]:
                means[g["run_id"]].append(g["primary_age_s"])
        average={key:statistics.mean(values) for key,values in means.items()}
        for norm in (False,True):
            x,y=survival([(r["primary_age_s"]/(average[r["run_id"]] if norm else TG),r["primary_censored"])
                          for r in group if not norm or r["run_id"] in average])
            curves.extend(dict(condition=cond,scale="media_corrida" if norm else "tg",duration=a,survival=b)
                          for a,b in zip(x,y))
    micro=microscopy(manifest,rec)
    for name,data in (("microestructura_cuello",micro),("condiciones",table),("formacion_por_realizacion",formations),("intervalos_formacion",gaps),
                      ("supervivencia_intervalos",curves),("contrastes_capacidad",pairs),("intervenciones",recovery),
                      ("intervalos_intervencion",inter_series),("pares_intervencion",intervention_pairs),
                      ("entre_pausas",between_pauses),("fase_por_realizacion",phases),("fase_resumen",agg),
                      ("fase_eventos",phase_events),("armonicos_caudal",harm),("estimador_frecuencia",estimates),
                      ("espectros_representativos",full_spectra),("autocorrelacion",autocorr),("caudal_multiescala",flow_windows),
                      ("especies",species),("energias",energy),("errores",errors)):
        csv_out(out/f"{name}.csv",data)
    plots(out,table,pairs,rec,agg,estimates,representative)
    write_report(out,manifest,table,pairs,recovery,agg,harm,estimates,errors)
    print(f"INFORME {out/'INFORME.md'} | {len(valid)} formación incl. controles | {len(rec)} intervención",flush=True)


if __name__=="__main__":
    analyze()
