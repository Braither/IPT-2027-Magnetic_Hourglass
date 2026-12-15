"""Informe emparejado de la campaña M.II, sin ejecutar DEM."""
from bisect import bisect_right
from collections import defaultdict
import json
import math
from pathlib import Path
import statistics
import sys

from overnight import HERE, UNIFORM, D, DT, campaign, csv_out
from analyze import TG, EPS, summarize, survival
from data import frames
import matplotlib.pyplot as plt
import numpy as np

GRADS=(-.30,-.10,.10,.30)
KINDS=("F","HF","S")
COLORS={"F":"#2a638f","HF":"#ae542e","S":"#45806b"}
LABELS={"F":"Fuerza sola","HF":"H20 + fuerza","S":"Espacial"}
METRICS=("active","net_mean","active_85_30","pause_fraction_10")
CONTRASTS={"A":("F","C0"),"B":("HF","H20"),"C":("S","H20"),"D":("S","HF")}


def condition(kind,g):
    return f"{kind}_{'m' if g<0 else 'p'}{round(abs(g)*100):02d}"


def med(x):
    vals=[v for v in x if v is not None]
    return statistics.median(vals) if vals else None


def qtile(x):
    vals=[v for v in x if v is not None]
    return np.quantile(vals,[.25,.75]).tolist() if vals else [None,None]


def read_signal(path):
    return [list(map(float,l.split())) for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]


def enrich(summary,gaps,row,out):
    folder=Path(row["result_path"])
    stop=summary["primary_stop_s"]
    data=read_signal(folder/"datos/descarga.dat")
    events_path=out/"events"/f'{summary["run_id"]}.csv'
    recorded=[r for r in campaign.read_csv(events_path) if r["in_opening"]=="True"]
    events=[r for r in recorded if r["phase"]=="primary"]
    cumulative=[]
    totals={k:0 for k in ("1","2")}
    cursor=0
    endpoint=summary["engine_end_s"]
    times=sorted({0.,stop,endpoint,*(i*.01 for i in range(1,math.floor(endpoint/.01)+1))})
    for t in times:
        while cursor<len(recorded) and float(recorded[cursor]["time_s"])<=t+EPS:
            e=recorded[cursor]
            totals[e["species"]]+=1 if e["direction"]=="descendente" else -1
            cursor+=1
        net=sum(totals.values())
        cumulative.append(dict(run_id=summary["run_id"],block=summary["block"],condition=summary["condition"],
                               time_s=t,phase="primary" if t<=stop+EPS else "followup",
                               magnetic_net=totals["1"],nonmagnetic_net=totals["2"],
                               magnetic_share=totals["1"]/net if net else None))
    active_gaps=[(g["start_s"],min(stop,g["end_s"])) for g in gaps if g["primary_age_s"]>=10*TG-EPS]
    def active_time(a,b):
        return b-a-sum(max(0,min(b,y)-max(a,x)) for x,y in active_gaps)
    w85=next((r[0] for r in data if r[0]<=stop+EPS and r[2]<=1020),None)
    w30=next((r[0] for r in data if r[0]<=stop+EPS and r[2]<=360),None)
    def filtered(group,a,b):
        return [r for r in group if a-EPS<=float(r["time_s"])<=b+EPS
                and not any(x+EPS<float(r["time_s"])<y-EPS for x,y in active_gaps)]
    def count(group):
        return sum(1 if r["direction"]=="descendente" else -1 for r in group)
    sp=[]
    for species in ("1","2"):
        current=[r for r in events if r["species"]==species]
        downs=[r for r in current if r["direction"]=="descendente"]
        window=filtered(current,w85,w30) if w85 is not None and w30 is not None else []
        window_down=[r for r in window if r["direction"]=="descendente"]
        duration=active_time(w85,w30) if w85 is not None and w30 is not None else 0.
        ta=active_time(0.,stop)
        net=count(current)
        above=600-net if summary["outcome"]!="UPPER_ESCAPE" else None
        sp.append(dict(run_id=summary["run_id"],block=summary["block"],condition=summary["condition"],species=species,
                       total_net=net,primary_mean=net/stop,active_mean=count(filtered(current,0.,stop))/ta if ta>EPS else None,
                       mean_85_30=count(window)/duration if duration>EPS else None,remaining_above_from_crossings=above,
                       median_down_v_m_s=med([-float(r["vy_m_s"]) for r in downs]),
                       median_down_v_85_30_m_s=med([-float(r["vy_m_s"]) for r in window_down]),
                       fraction_of_net=net/summary["net"] if summary["net"] else None))
    primary=[r for r in data if r[0]<=stop+EPS]
    energy=[dict(run_id=summary["run_id"],region="global",observable=k,max_J=max(r[i] for r in primary),
                 mean_J=statistics.mean(r[i] for r in primary)) for i,k in ((4,"Ktrans"),(5,"Krot"),(7,"Ug"))]
    first=next((g for g in gaps if g["primary_age_s"]>=50*TG-EPS),None)
    summary.update(first_block_first_descents=first["first_descents_before"] if first else None,
                   first_block_grains_above=first.get("grains_above_at_start") if first else None,
                   n_magnetic_above=sp[0]["remaining_above_from_crossings"],n_nonmagnetic_above=sp[1]["remaining_above_from_crossings"],
                   population_count_residual=summary["primary_above"]-sum(e["remaining_above_from_crossings"] for e in sp)
                   if summary["outcome"]!="UPPER_ESCAPE" else None)
    return sp,energy,cumulative


def ratios(actual,base):
    return actual/base if actual is not None and base not in (None,0) else None


def compare(valid,species):
    by={(r["block"],r["condition"]):r for r in valid}
    spec={(r["block"],r["condition"],r["species"]):r for r in species}
    pairs=[]
    pairs_species=[]
    interaction=[]
    for block in range(1,21):
        for g in GRADS:
            for label,(kind,control_kind) in CONTRASTS.items():
                label_case=condition(kind,g)
                label_control=condition("HF",g) if control_kind=="HF" else control_kind
                a,c=by.get((block,label_case)),by.get((block,label_control))
                if a is None or c is None:
                    continue
                p=dict(block=block,contrast=label,kind=kind,G_T_m=g,actual=label_case,control=label_control,
                       block_at_cut_delta=int(a["blocked_at_cut"])-int(c["blocked_at_cut"]),
                       long_pause_delta=int(a["pauses_50tg"]>0)-int(c["pauses_50tg"]>0))
                for metric in METRICS:
                    p[f"{metric}_ratio"]=ratios(a[metric],c[metric])
                    p[f"{metric}_delta"]=a[metric]-c[metric] if a[metric] is not None and c[metric] is not None else None
                pairs.append(p)
                for k in ("1","2"):
                    x,y=spec.get((block,label_case,k)),spec.get((block,label_control,k))
                    if x is not None and y is not None:
                        pairs_species.append(dict(block=block,contrast=label,kind=kind,G_T_m=g,species=k,
                            **{f"{m}_ratio":ratios(x[m],y[m]) for m in ("primary_mean","active_mean","mean_85_30","median_down_v_m_s","median_down_v_85_30_m_s")},
                            magnetic_share_delta=x["fraction_of_net"]-y["fraction_of_net"]
                            if k=="1" and x["fraction_of_net"] is not None and y["fraction_of_net"] is not None else None))
    pair_index={(r["block"],r["G_T_m"],r["contrast"]):r for r in pairs}
    for block in range(1,21):
        for g in GRADS:
            a,b=(pair_index.get((block,g,x)) for x in ("A","B"))
            if a is None or b is None:
                continue
            item=dict(block=block,G_T_m=g,block_at_cut_delta_difference=b["block_at_cut_delta"]-a["block_at_cut_delta"])
            for k in METRICS:
                for suffix in ("delta","ratio"):
                    m=f"{k}_{suffix}"
                    item[f"{m}_difference"]=b[m]-a[m] if b[m] is not None and a[m] is not None else None
            interaction.append(item)
    return pairs,pairs_species,interaction


def table(valid,gaps,pairs):
    result=[]
    order=["C0","H20"]+[condition(k,g) for k in KINDS for g in GRADS]
    for code in order:
        cases=[r for r in valid if r["condition"]==code]
        identifiers={r["run_id"] for r in cases}
        long=[g for g in gaps if g["run_id"] in identifiers and g["primary_age_s"]>=50*TG-EPS]
        classified=[g for g in long if g["reached_1s"] or not g["censored"]]
        rec=dict(condition=code,n=len(cases),empty=sum(r["complete"] for r in cases),
                 median_discharge_s=med([r["discharge_s"] for r in cases if r["complete"]]),
                 censored=sum(r["discharge_censored"] for r in cases),blocked=sum(r["blocked_at_cut"] for r in cases),
                 opening_arrest=sum(r["arrest_at_opening"] for r in cases),
                 long_pauses=len(long),long_preparations=len({g["run_id"] for g in long}),
                 persistent=sum(g["reached_1s"] for g in classified),persistence_classified=len(classified),
                 persistence_censored=len(long)-len(classified),
                 recovered_before_1s=sum(not g["reached_1s"] for g in classified),
                 followup_first_descent=sum(r["followup_first_descent_s"] is not None for r in cases),
                 sustained=sum(r["followup_sustained"] is True for r in cases),
                 recovery_classification_limited=sum(r["followup_classification_limited"] is True for r in cases),
                 median_remaining_first_block=med([r["first_block_grains_above"] for r in cases]),
                 median_pause_fraction=med([r["pause_fraction_10"] for r in cases]))
        for t in (1,10,50):
            rec[f"pause_{t}tg_cases"]=sum(r[f"pauses_{t}tg"]>0 for r in cases)
        for n in (200,600,1200):
            vals=[r[f"J{n}"] for r in cases if r[f"J{n}"] is not None]
            rec.update({f"J{n}_events":sum(vals),f"J{n}_classified":len(vals),f"J{n}_censored":len(cases)-len(vals),
                        f"J{n}_prob_classified":sum(vals)/len(vals) if vals else None,
                        f"J{n}_lower_bound":sum(vals)/len(cases) if cases else None,
                        f"J{n}_upper_bound":(sum(vals)+len(cases)-len(vals))/len(cases) if cases else None})
        contrasted=[p for p in pairs if p["actual"]==code and p["contrast"]!="D"]
        for k in ("net_mean","active","active_85_30"):
            vals=[p[f"{k}_ratio"] for p in contrasted if p[f"{k}_ratio"] is not None]
            lo,hi=qtile(vals)
            rec.update({f"{k}_n_pairs":len(vals),f"{k}_ratio":med(vals),f"{k}_q25":lo,f"{k}_q75":hi})
        result.append(rec)
    return result


def figure_flow(out,pairs,species):
    fig,axs=plt.subplots(1,2,figsize=(11,4),sharey=True,layout="constrained")
    for ax,metric,title in zip(axs,("active_ratio","net_mean_ratio"),("Caudal activo","Caudal neto medio")):
        ax.axhline(1,color=".6",lw=1)
        for i,kind in enumerate(KINDS):
            points=[]
            for g in GRADS:
                vals=[r[metric] for r in pairs if r["kind"]==kind and r["G_T_m"]==g and r["contrast"]!="D" and r[metric] is not None]
                if vals:
                    x=g+(i-1)*.012
                    ax.scatter([x]*len(vals),vals,s=12,alpha=.19,color=COLORS[kind])
                    points.append((x,med(vals)))
            if points: ax.plot(*zip(*points),marker="o",color=COLORS[kind],label=LABELS[kind])
        ax.set(title=title,xlabel="Gradiente real o equivalente (T/m)",xticks=GRADS)
    axs[0].set_ylabel("Razón respecto al control emparejado")
    if axs[0].lines[1:]: axs[0].legend()
    fig.savefig(out/"01_caudal.png",dpi=175)
    plt.close(fig)
    keys=("mean_85_30_ratio","median_down_v_85_30_m_s_ratio")
    fig,axs=plt.subplots(1,2,figsize=(11,4),sharey=True,layout="constrained")
    for ax,key,title in zip(axs,keys,("Caudal activo por especie","Rapidez vertical de salida")):
        ax.axhline(1,color=".6",lw=1)
        for i,kind in enumerate(KINDS):
            for s,marker in (("1","o"),("2","^")):
                points=[]
                for g in GRADS:
                    vals=[r[key] for r in species if r["kind"]==kind and r["G_T_m"]==g and r["contrast"]!="D" and r["species"]==s and r[key] is not None]
                    if vals:
                        x=g+(i-1)*.014+(-.003 if s=="1" else .003)
                        lo,hi=qtile(vals)
                        ax.vlines(x,lo,hi,color=COLORS[kind],alpha=.55)
                        points.append((x,med(vals)))
                if points:
                    ax.plot(*zip(*points),marker=marker,ls="-" if s=="1" else "--",color=COLORS[kind],
                            label=f'{LABELS[kind]} · {"M" if s=="1" else "NM"}')
        ax.set(title=title,xlabel="Gradiente real o equivalente (T/m)",xticks=GRADS)
    axs[0].set_ylabel("Razón al control, ventana 85–30 %")
    if axs[0].lines[1:]: axs[0].legend(fontsize=8,ncol=2)
    fig.savefig(out/"04_especies.png",dpi=175)
    plt.close(fig)


def figure_pauses(out,table):
    fig,axs=plt.subplots(3,1,figsize=(13,9),layout="constrained")
    x=np.arange(len(table))
    for i,(key,label) in enumerate((("pause_1tg_cases","1 tg"),("pause_10tg_cases","10 tg"),("pause_50tg_cases","50 tg"),("blocked","Bloqueo a 2 s"))):
        pos=x+(i-1.5)*.19
        ys=[r[key]/r["n"] if r["n"] else 0 for r in table]
        axs[0].bar(pos,ys,.18,label=label)
        for a,b,r in zip(pos,ys,table):
            if r["n"]: axs[0].text(a,b+.02,f'{r[key]}/{r["n"]}',rotation=60,ha="center",fontsize=6)
    axs[0].legend(ncol=4,fontsize=8)
    ys=[r["persistent"]/r["persistence_classified"] if r["persistence_classified"] else 0 for r in table]
    axs[1].bar(x,ys,.55,color="#745796")
    for a,b,r in zip(x,ys,table):
        if r["persistence_classified"]: axs[1].text(a,b+.025,f'{r["persistent"]}/{r["persistence_classified"]}',ha="center",fontsize=8)
    for i,n in enumerate((200,600,1200)):
        pos=x+(i-1)*.24
        ys=[1-r[f"J{n}_prob_classified"] if r[f"J{n}_prob_classified"] is not None else 0 for r in table]
        axs[2].bar(pos,ys,.23,label=f"{n} primeros descensos")
        for a,b,r in zip(pos,ys,table):
            den=r[f"J{n}_classified"]
            if den: axs[2].text(a,b+.015,f'{den-r[f"J{n}_events"]}/{den}',rotation=60,ha="center",fontsize=6)
    axs[2].legend(ncol=3,fontsize=8)
    for ax,title in zip(axs,("Preparaciones con pausas en la observación principal","Pausas largas que alcanzaron 1 s",
                              "Supervivencia de la primera avalancha, 1−J entre casos clasificables")):
        ax.set(title=title,xticks=x,xticklabels=[r["condition"] for r in table],ylim=(0,1.25),ylabel="Fracción")
    fig.savefig(out/"02_interrupciones.png",dpi=175)
    plt.close(fig)


def figure_survival(out,gaps):
    chosen=("C0","H20","F_m30","F_p30","HF_m30","HF_p30","S_m30","S_p30")
    fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout="constrained")
    data=[]
    for code in chosen:
        vals=[r for r in gaps if r["condition"]==code and r["primary_age_s"]>0 and r["kind"]!="arrest_from_opening"]
        means=defaultdict(list)
        for r in vals:
            if not r["primary_censored"]: means[r["run_id"]].append(r["primary_age_s"])
        mean={i:statistics.mean(v) for i,v in means.items()}
        for ax,norm in zip(axs,(False,True)):
            items=[(r["primary_age_s"]/(mean[r["run_id"]] if norm else TG),r["primary_censored"])
                   for r in vals if not norm or r["run_id"] in mean]
            if not items: continue
            x,y=survival(items)
            data.extend(dict(condition=code,scale="media_corrida" if norm else "tg",interval=xx,survival=yy) for xx,yy in zip(x,y))
            line,=ax.step(x[1:],np.where(np.array(y[1:])>0,y[1:],np.nan),where="post",label=code)
            marks=sorted({t for t,c in items if c})
            ax.scatter(marks,[y[bisect_right(x,t)-1] for t in marks],marker="+",color=line.get_color(),s=14)
    for ax,title in zip(axs,("Intervalo / tiempo gravitacional","Intervalo / media de intervalos resueltos de la corrida")):
        ax.set(xscale="log",yscale="log",xlabel=title,ylabel="Supervivencia empírica")
        if ax.lines: ax.legend(ncol=2,fontsize=8)
    fig.savefig(out/"03_supervivencia.png",dpi=175)
    plt.close(fig)
    csv_out(out/"curvas_supervivencia.csv",data)


def retain_micro(out,rows,gaps):
    index={r["planned_run_id"]:r for r in rows}
    selected={}
    for g in sorted(gaps,key=lambda r:r["duration_s"],reverse=True):
        if g["run_id"] not in index or g["condition"] in selected or g["primary_age_s"]<50*TG-EPS:
            continue
        selected[g["condition"]]=g
    samples=[]
    for g in selected.values():
        row=index[g["run_id"]]
        p=Path(row["result_path"])
        m=json.loads((p/"run.json").read_text())
        stride=round(m["instrument"]["local_period_s"]/DT)
        kinds={int(r["id"]):r["type"] for r in campaign.read_csv(p/"estados/especies.csv")}
        points={"antes":max(0,g["start_s"]-.02),"durante":g["start_s"]+min(.1,g["duration_s"]/2)}
        if not g["censored"]: points["después"]=g["end_s"]+.02
        wanted={label:round((m["activation_step"]+t/DT)/stride)*stride for label,t in points.items()}
        for step,s in frames(p/"datos/cuello_0p2ms.dump.gz",accept=lambda i:i in wanted.values()):
            for label,target in wanted.items():
                if target==step:
                    for ident,x,y,vx,vy in zip(s["id"],s["x"],s["y"],s["vx"],s["vy"]):
                        samples.append(dict(run_id=g["run_id"],condition=g["condition"],phase=label,
                                            time_s=(step-m["activation_step"])*DT,sample_s=stride*DT,
                                            particle_id=int(ident),species=kinds[int(ident)],x_m=x,y_m=y,vx_m_s=vx,vy_m_s=vy))
    csv_out(out/"muestras_cuello.csv",samples)


def percent(r):
    return "—" if r is None else f"{100*(r-1):+.1f} %"


def write_report(out,rows,summary,pairs,pairs_species,interaction,errors,field_ranges):
    index={r["condition"]:r for r in summary}
    counts=defaultdict(int)
    for r in rows: counts[r["status"]]+=1
    valid_blocks=defaultdict(int)
    for r in rows:
        if r["status"]=="VALID": valid_blocks[(r["stage"],r["block"])]+=1
    valid_total=sum(r["n"] for r in summary if r["condition"] not in ("C0","H20"))
    lines=["# M.II · Gradiente magnético y flujo granular","",
           f"**{valid_total}/240** realizaciones nuevas válidas para comparaciones; **{sum(n==6 for n in valid_blocks.values())}/40** bloques completos por magnitud. "
           f"Controles reutilizados **{index['C0']['n']+index['H20']['n']}/40**. Escapes superiores **{counts['ESCAPE']}**, "
           f"fallos técnicos **{counts['FAILED']}**, cortes por presupuesto **{counts['BUDGET']}** y errores de posproceso **{len(errors)}**.","",
           "La calibración da **B₀ = 22,268 mT**, con fuerzas en el origen de ±0,529 µN y ±1,588 µN para 0,10 y 0,30 T/m. "
           "El gradiente negativo añade fuerza descendente. El positivo añade fuerza ascendente. Para el campo espacial, la fuerza y los momentos se evaluaron en la nube ocupada; la equivalencia de fuerza vertical se fija en el origen.","",
           "| Condición | Válidas | Vaciado a 2 s | Mediana completa (s) | Censura de vaciado | Caudal activo vs. control | Bloqueos al corte | Persistencia ≥1 s |",
           "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in summary:
        t="—" if r["median_discharge_s"] is None else f'{r["median_discharge_s"]:.3f}'
        persistence=f'{r["persistent"]}/{r["persistence_classified"]}' if r["persistence_classified"] else "—"
        lines.append(f'| {r["condition"]} | {r["n"]} | {r["empty"]} | {t} | {r["censored"]} | {percent(r["active_ratio"])} ({r["active_n_pairs"]}) | {r["blocked"]} | {persistence} |')
    lines += ["","[Caudal](01_caudal.png) · [Interrupciones](02_interrupciones.png) · [Intervalos](03_supervivencia.png) · [Especies](04_especies.png)",
              "", "**F** indica fuerza prescrita sobre granos magnéticos, **HF** añade la fuerza a H20, y **S** representa el campo espacial. "
              "Los sufijos m/p indican el signo. Los cambios del caudal son medianas de razones emparejadas. El caudal activo excluye pausas de al menos 10 tiempos gravitacionales. "
              "La ventana 85–30 % exige soporte en ambas realizaciones. Los signos + de la figura de intervalos señalan censura derecha.",
              "", "## Respuestas","",
              "**1. Efecto de cada signo sobre el flujo.**"]
    for kind in KINDS:
        for g in GRADS:
            r=index[condition(kind,g)]
            if r["active_n_pairs"]:
                lines.append(f'- {LABELS[kind]}, {g:+.2f} T/m: caudal activo **{percent(r["active_ratio"])}** y neto medio **{percent(r["net_mean_ratio"])}**, '
                             f'{r["active_n_pairs"]} pares; intervalo intercuartílico activo {percent(r["active_q25"])} a {percent(r["active_q75"])}.')
    lines += ["","**2. Bloqueos e interrupciones.**"]
    for g in GRADS:
        groups=[(LABELS[k],index[condition(k,g)]) for k in KINDS]
        if any(r["n"] for _,r in groups):
            items="; ".join(f'{k} {r["blocked"]}/{r["n"]}' for k,r in groups if r["n"])
            lines.append(f"- {g:+.2f} T/m, bloqueos al corte: {items}.")
    for r in summary:
        if r["median_remaining_first_block"] is not None:
            lines.append(f'- {r["condition"]}: mediana de {r["median_remaining_first_block"]:.0f} granos arriba al comenzar la primera pausa larga.')
    historical=UNIFORM/"report"/"intervals.csv"
    if historical.exists():
        first_h30={}
        for interval in campaign.read_csv(historical):
            if interval["condition"]=="H30" and float(interval["primary_age_s"])>=50*TG-EPS:
                n=interval.get("grains_above_at_start")
                if n not in (None,""):
                    first_h30.setdefault(interval["run_id"],int(n))
        if first_h30:
            lines.append(f"- Como referencia, la primera pausa larga de H30 empezó con una mediana de "
                         f"{statistics.median(first_h30.values()):.0f}/1200 granos arriba ({len(first_h30)} preparaciones).")
    lines += ["","La población al inicio de cada pausa y los J200/J600/J1200, con sus denominadores y censura, se conservan para distinguir cambios de caudal de un mayor riesgo al final de la descarga. "
              "H30 de la campaña uniforme sirve como referencia externa de bloqueos tardíos; esta matriz usa H20 como control dipolar.",
              "", "**3. Interacción entre fuerza y cohesión dipolar.**"]
    for g in GRADS:
        records=[r for r in interaction if r["G_T_m"]==g and r["active_delta_difference"] is not None]
        if records:
            delta=med([r["active_delta_difference"] for r in records])
            pp=med([r["active_ratio_difference"] for r in records])
            lines.append(f"- {g:+.2f} T/m: (HF−H20)−(F−C0) = **{delta:+.1f} granos/s** de caudal activo, "
                         f"o **{100*pp:+.1f} puntos porcentuales** entre contrastes relativos, en {len(records)} bloques.")
    lines += ["","**4. Campo espacial frente a la fuerza equivalente.**"]
    for g in GRADS:
        records=[r for r in pairs if r["contrast"]=="D" and r["G_T_m"]==g and r["active_ratio"] is not None]
        if records:
            lines.append(f'- {g:+.2f} T/m: S frente a HF, activo **{percent(med([r["active_ratio"] for r in records]))}**, '
                         f'neto **{percent(med([r["net_mean_ratio"] for r in records]))}**, '
                         f'cambio neto de bloqueos **{sum(r["block_at_cut_delta"] for r in records):+d}** en {len(records)} pares.')
    for g in GRADS:
        values=[r for r in field_ranges if r["condition"]==condition("S",g)]
        if values:
            bmin=min(float(r["B_T_min"]) for r in values)
            bmax=max(float(r["B_T_max"]) for r in values)
            fmin=min(float(r["Fy_N_min"]) for r in values)
            fmax=max(float(r["Fy_N_max"]) for r in values)
            bomin=min(float(r["Bo_local_min"]) for r in values)
            bomax=max(float(r["Bo_local_max"]) for r in values)
            lines.append(f"- S, {g:+.2f} T/m: rango ocupado muestreado de {1000*bmin:.2f} a {1000*bmax:.2f} mT, "
                         f"Bo local de {bomin:.2f} a {bomax:.2f}, y fuerza vertical de {1e6*fmin:+.3f} a {1e6*fmax:+.3f} µN.")
    lines += ["","**5. Indicios por especie.**"]
    for kind in KINDS:
        for g in GRADS:
            records=[r for r in pairs_species if r["kind"]==kind and r["contrast"]!="D" and r["G_T_m"]==g]
            grouped=[[r for r in records if r["species"]==s and r["mean_85_30_ratio"] is not None] for s in ("1","2")]
            if any(grouped):
                list_text="; ".join(f'{label} {percent(med([r["mean_85_30_ratio"] for r in vals]))} (n={len(vals)})'
                                    for label,vals in zip(("magnética","no magnética"),grouped))
                lines.append(f"- {LABELS[kind]}, {g:+.2f} T/m: {list_text} en la ventana 85–30 %.")
    lines += ["","Las tasas y velocidades por especie permiten evaluar indicios del signo bajo estas condiciones. "
              "La composición acumulada, las energías y los rangos de campo y fuerza quedan en las tablas. "
              "Los contrastes de esta matriz son empíricos; Beverloo y el modelo de trampas se usan como referencias conceptuales."]
    (out/"INFORME.md").write_text("\n".join(lines)+"\n")
    print(f"INFORME {out/'INFORME.md'} | {valid_total} válidas nuevas",flush=True)


def analyze(rows=None):
    rows=rows if rows is not None else campaign.read_csv(HERE/"manifest.csv")
    out=HERE/("preview" if "--preview" in sys.argv else "report")
    out.mkdir(exist_ok=True)
    (out/"events").mkdir(exist_ok=True)
    controls=[r for r in campaign.read_csv(UNIFORM/"manifest.csv") if r["condition_id"] in {"C0","H20"}]
    summaries,species,gaps,energies,errors=[],[],[],[],[]
    field_ranges,regional_energies,cumulative_species=[],[],[]
    for r in controls+rows:
        if r["status"] not in {"VALID","REUSED","ESCAPE"}: continue
        ident=r["planned_run_id"]
        try:
            m,g=summarize(r,out)
            sp,energy,cumulative=enrich(m,g,r,out)
            cumulative_species.extend(cumulative)
            summaries.append(m)
            gaps.extend(g)
            species.extend(sp)
            energies.extend(energy)
            for filename,dest in (("field_ranges.csv",field_ranges),("energy_regions.csv",regional_energies)):
                path=Path(r["result_path"])/"analysis"/filename
                if path.exists():
                    dest.extend(dict(run_id=ident,condition=r["condition_id"],**v) for v in campaign.read_csv(path))
        except (KeyError,ValueError,AttributeError,OSError,ZeroDivisionError) as exc:
            errors.append(dict(run_id=ident,error=f"{type(exc).__name__}: {exc}"))
    valid=[r for r in summaries if r["outcome"]!="UPPER_ESCAPE"]
    valid_ids={r["run_id"] for r in valid}
    pairs,pairs_species,interaction=compare(valid,species)
    conditions=table(valid,gaps,pairs)
    for name,values in (("condiciones",conditions),("realizaciones",summaries),("intervalos",gaps),("especies",species),
                        ("contrastes",pairs),("contrastes_especies",pairs_species),("interaccion",interaction),
                        ("especies_acumulado_10ms",cumulative_species),
                        ("energias_primarias",energies),("energias_regionales",regional_energies),("campo_y_fuerza",field_ranges),
                        ("errores",errors)):
        csv_out(out/f"{name}.csv",values)
    figure_flow(out,pairs,pairs_species)
    figure_pauses(out,conditions)
    figure_survival(out,[g for g in gaps if g["run_id"] in valid_ids])
    retain_micro(out,[r for r in rows if r["status"]=="VALID"],gaps)
    write_report(out,rows,conditions,pairs,pairs_species,interaction,errors,field_ranges)


if __name__=="__main__":
    analyze()
