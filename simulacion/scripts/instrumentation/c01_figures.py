"""Spanish vector and PNG figures for the zero-field campaign."""
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from data import read_csv
from c01_finalize import as_number, empirical_survival


def render(work,runs,p):
    target=work/"figures"
    target.mkdir(exist_ok=True)
    paths=[]
    per=work/"derived/runs"
    openings=sorted({float(r["D_over_d"]) for r in runs})
    colors=dict(zip(openings,plt.get_cmap("tab10").colors))
    handles=[Line2D([0],[0],color=colors[d],label=f"{d:g}") for d in openings]
    ap=[r for r in p["aperture_summary"] if r["basis"]=="downward" and r["threshold_tg"]==50]
    selected=[d for d in openings[::2]]+[openings[-1]]
    tg=float(runs[0]["tg_s"])
    unit=lambda r:float(r["D_over_d"])
    select=lambda rows,d:[r for r in rows if unit(r)==d]

    def finish(fig,code,title,legend=True,note=""):
        fig.suptitle(f"{code}  {title}",fontsize=15,y=.975)
        if legend:
            fig.legend(handles=handles,title="D/d",ncol=10,loc="lower center",
                       bbox_to_anchor=(.5,.018 if not note else .039),fontsize=7.8)
        if note:
            fig.text(.5,.014,note,ha="center",fontsize=8,color="#4d5360")
        fig.tight_layout(rect=(.035,.10,.98,.94),pad=1.5)
        pdf=target/f"{code}.pdf"
        fig.savefig(pdf)
        fig.savefig(target/f"{code}.png",dpi=160)
        paths.append(pdf)
        plt.close(fig)

    def panel(ax,x,y,grid=True):
        ax.set(xlabel=x,ylabel=y)
        if grid:
            ax.grid(alpha=.17)

    def curve(ax, rows, key, quantity, extra_label=None):
        if rows:
            x=np.array([as_number(r[key]) for r in rows])
            y=np.array([as_number(r[quantity]) for r in rows])
            if quantity=="survival":
                start=.8*x[0] if ax.get_xscale()=="log" else 0.
                # On a log axis retain the horizontal pre-event exposure down to the
                # last positive survival value rather than dropping the final event time.
                if ax.get_yscale()=="log" and y[-1]==0 and np.all(y[:-1]>0):
                    y[-1]=y[-2] if len(y)>1 else 1.
                x=np.r_[start,x]
                y=np.r_[1.,y]
            good=np.isfinite(x)&np.isfinite(y)
            if ax.get_xscale()=="log":
                good&=x>0
            if ax.get_yscale()=="log":
                good&=y>0
            if good.any():
                ax.step(x[good],y[good],where="post",color=colors[unit(rows[0])],
                        ls="--" if extra_label else "-",lw=1.25,label=extra_label)

    def over_aperture(ax,key,run_key=None):
        for r in runs:
            v=as_number(r.get(run_key or key))
            if np.isfinite(v) and (run_key or key) in r:
                d=unit(r)
                offset=(int(r["seed"])-2052)*.002 if int(r["seed"])>2040 else -.014
                ax.scatter(d+offset,v,color=colors[d],alpha=.50,s=17)
        values=np.array([as_number(r[key]) for r in ap])
        ax.plot(openings,values,color="#262d3b",lw=1,alpha=.60)
        for d,v in zip(openings,values):
            if np.isfinite(v):
                ax.scatter(d,v,color=colors[d],edgecolor="#252b37",s=34,zorder=4)

    fig,ax=plt.subplots(figsize=(9,5.2))
    for r in runs:
        f=read_csv(per/r["run_id"]/"flow_series.csv")
        ax.step([float(q["time_s"]) for q in f],[int(q["cumulative_net"]) for q in f],
                color=colors[unit(r)],lw=.9,alpha=.65,where="post")
    panel(ax,"Tiempo desde la apertura (s)","Cruces netos acumulados (granos)")
    finish(fig,"G01","Descarga acumulada",note="Cinco trayectorias por abertura. Cada curva termina en su última observación.")

    fig,axes=plt.subplots(2,2,figsize=(11,7),sharey="row")
    for r in runs:
        series=read_csv(per/r["run_id"]/"flow_windows.csv")
        for i,w in enumerate((.1,.2)):
            for mode in ("rectangular","gaussian"):
                rows=[z for z in series if float(z["window_s"])==w and z["estimator"]==mode]
                y=[float(z["q_grains_s"]) for z in rows]
                opts=dict(color=colors[unit(r)],alpha=.31,lw=.75,ls="-" if mode=="rectangular" else ":")
                axes[0,i].plot([float(z["time_s"]) for z in rows],y,**opts)
                axes[1,i].plot([int(z["remaining"])/1200 for z in rows],y,**opts)
    for i,w in enumerate((100,200)):
        axes[0,i].set_title(f"Ventana nominal de {w} ms")
        panel(axes[0,i],"Tiempo (s)","Caudal neto (granos/s)")
        panel(axes[1,i],"Fracción restante","Caudal neto (granos/s)")
        axes[1,i].set_xlim(1,0)
    finish(fig,"G02","Caudal temporal y población restante",note="Línea continua rectangular. Línea punteada gaussiana. Se corrigen los extremos por exposición.")

    fig,ax=plt.subplots(figsize=(8.8,5))
    for r in runs:
        d=unit(r)
        x=d+(int(r["seed"])%5-2)*.005
        event=r["outcome"]=="EXHAUSTED"
        ax.scatter(x,float(r["full_s"] or r["observed_s"]),color=colors[d],marker="o" if event else "^",s=29)
    ax.axhline(2,color=".5",ls=":",lw=.8)
    panel(ax,"D/d","Tiempo observado (s)")
    finish(fig,"G03","Tiempo de descarga",note="Círculo: descarga completa. Triángulo: fin de observación con descarga incompleta.")

    fig,axes=plt.subplots(1,2,figsize=(10,4.7))
    for ax,key,raw,title in zip(axes,("total_flow_grains_s","active_flow_grains_s"),
                    ("mean_flow_grains_s","active_gross_flow_grains_s"),("Caudal neto total","Caudal activo bruto")):
        over_aperture(ax,key,raw)
        panel(ax,"D/d","Caudal (granos/s)")
        ax.set_title(title)
    finish(fig,"G04","Caudal medio y activo",note="El caudal activo usa 50 escalas gravitacionales como umbral de pausa.")

    fig,axes=plt.subplots(2,3,figsize=(12,7),sharey="col")
    intervals=[x for x in p["intervals"] if x["basis"]=="downward" and x["boundary"]=="interior"]
    g=p["intercrossing_survival"]
    for j,scale in enumerate(("linear","linear","log")):
        for i,key in enumerate(("dt_s","dt_tg")):
            ax=axes[i,j]
            ax.set_xscale(scale)
            if j>=1: ax.set_yscale("log")
            for d in openings:
                rows=select(g,d)
                curve(ax,rows,key,"equal_run_survival")
                curve(ax,rows,key,"event_weighted_survival",extra_label="Ponderado por cruce")
                if d in selected:
                    for run in select(runs,d):
                        values=sorted(float(r["duration_s"]) for r in intervals if r["run_id"]==run["run_id"])
                        if values:
                            v=np.asarray(values)
                            y=empirical_survival(v,v)
                            x=v/(tg if i else 1)
                            mask=(y>0 if j>=1 else np.ones(len(y),bool))&(x>0 if j==2 else np.ones(len(y),bool))
                            ax.step(x[mask],y[mask],where="post",color=colors[d],lw=.35,alpha=.20)
            panel(ax,"Intervalo (s)" if i==0 else "Intervalo / escala gravitacional","Supervivencia")
    finish(fig,"G05","Intervalos entre descensos",note="Peso igual por corrida en línea continua. Peso igual por intervalo en línea discontinua. Réplicas finas en aperturas alternas.")

    fig,axes=plt.subplots(1,2,figsize=(10,4.9))
    for ax,threshold in zip(axes,(1,50)):
        for d in openings:
            curve(ax,[x for x in select(p["pause_count_survival"],d) if x["basis"]=="downward" and x["threshold_tg"]==threshold],
                  "k","probability")
        ax.set_title(f"Umbral de {threshold} escalas gravitacionales")
        panel(ax,"Pausas por realización, k","Probabilidad de al menos k pausas")
    finish(fig,"G06","Distribución del número de pausas",note="Exposición hasta descarga completa o fin de observación. Cinco preparaciones por abertura.")

    fig,axes=plt.subplots(1,3,figsize=(12,4.7))
    rv=p["survival"]
    for j,ax in enumerate(axes):
        if j==2: ax.set_xscale("log")
        if j>=1: ax.set_yscale("log")
        for d in openings:
            site=[r for r in select(rv,d) if r["basis"]=="downward" and r["threshold_tg"]==1]
            actual=[r for r in site if r["kind"]=="pause_post_flow"]
            curve(ax,actual,"duration_s","survival")
            curve(ax,[r for r in site if r["kind"]=="pause_resolved_only"],"duration_s","survival",extra_label="Solo resueltas")
            for r in actual:
                if r["censored"] and (j==0 or r["survival"]>0):
                    ax.scatter(r["duration_s"],r["survival"],marker="|",color=colors[d],s=34)
        panel(ax,"Duración (s)","Supervivencia")
    finish(fig,"G07","Supervivencia de pausas internas y terminales",note="Umbral de 1 escala gravitacional. Marcas verticales indican censura. Trazos discontinuos usan solo pausas resueltas.")

    fig,axes=plt.subplots(1,2,figsize=(10,4.9))
    for ax,kind in zip(axes,("avalanche_all","avalanche_opening")):
        ax.set_yscale("log")
        for d in openings:
            basis="first" if kind=="avalanche_opening" else "downward"
            rows=[r for r in select(rv,d) if r["basis"]==basis and r["threshold_tg"]==50 and r["kind"]==kind]
            curve(ax,rows,"duration_s","survival")
            for r in rows:
                if r["censored"] and r["survival"]>0:
                    ax.scatter(r["duration_s"],r["survival"],marker="|",color=colors[d],s=32)
        ax.set_title("Todas las avalanchas" if kind.endswith("all") else "Primera avalancha")
        panel(ax,"Tamaño (descensos)","Supervivencia")
    finish(fig,"G08","Supervivencia del tamaño de avalancha",note="Umbral de 50 escalas gravitacionales. Descarga completa censura el siguiente bloqueo potencial.")

    fig,axes=plt.subplots(2,2,figsize=(10,7))
    for ax,(region,definition,key) in zip(axes.flat,(("system","kinetic","energy_per_grain_mgd"),("system","kinetic","sqrt_energy_mgd"),
                            ("neck","kinetic","sqrt_energy_mgd"),("neck","fluctuation","sqrt_energy_mgd"))):
        for d in openings:
            subset=[r for r in select(p["energy_summary"],d) if r["region"]==region and r["energy_definition"]==definition
                    and r[key] is not None and r["ln_restricted_avalanche_mean"] is not None]
            if subset:
                value=np.mean([r[key] for r in subset])
                ax.scatter(value,subset[0]["ln_restricted_avalanche_mean"],color=colors[d],s=36)
        x="Raíz de energía por grano / mgd" if key.startswith("sqrt") else "Energía por grano / mgd"
        panel(ax,x,"ln (tamaño medio restringido)")
        ax.set_title(("Sistema" if region=="system" else "Cuello")+" · "+("cinética" if definition=="kinetic" else "fluctuaciones"))
    finish(fig,"G09","Avalanchas y escala energética",note="Un punto por abertura. Media de avalancha restringida a 200 granos cuando el riesgo observado lo permite.")

    fig,ax=plt.subplots(figsize=(8.7,4.8))
    for r in ap:
        d=unit(r); prob=r["operational_arrest"]
        ax.errorbar(d,prob,yerr=[[prob-r["arrest_lo"]],[r["arrest_hi"]-prob]],fmt="o",color=colors[d],capsize=3)
    ax.set_ylim(-.07,1.07)
    panel(ax,"D/d","Probabilidad por preparación")
    finish(fig,"G10","Arresto operativo durante la observación",note="Pausa terminal ≥ 50 escalas gravitacionales. Intervalos binomiales exactos al 95% para cinco corridas.")

    fig,ax=plt.subplots(figsize=(8.7,4.8))
    for r in p["pause_metrics"]:
        if r["basis"]=="downward" and float(r["threshold_tg"])==50:
            ax.scatter(unit(r)+(int(r["seed"])%5-2)*.005,float(r["pause_fraction"]),color=colors[unit(r)],alpha=.5,s=19)
    over_aperture(ax,"pause_fraction")
    panel(ax,"D/d","Fracción temporal de pausa")
    finish(fig,"G11","Tiempo detenido por preparación",note="Umbral de 50 escalas gravitacionales. Puntos grandes indican la media por abertura.")

    fig,axes=plt.subplots(1,2,figsize=(10,4.9))
    for d in openings:
        rows=[r for r in select(p["aperture_summary"],d) if r["basis"]=="downward"]
        for ax,key in zip(axes,("pauses_per_1000","operational_arrest")):
            ax.plot([r["threshold_tg"] for r in rows],[r[key] for r in rows],marker=".",color=colors[d],lw=1.1)
            ax.set_xscale("log")
    panel(axes[0],"Umbral / escala gravitacional","Pausas por 1.000 descensos")
    panel(axes[1],"Umbral / escala gravitacional","Probabilidad de arresto")
    finish(fig,"G12","Sensibilidad al umbral de pausa")

    fig,axes=plt.subplots(2,2,figsize=(10,7.2))
    phases=("before","pause","recovery","after")
    for threshold,row_axes in zip((50,10),axes):
        for ax,region in zip(row_axes,("system","neck")):
            for d in openings:
                data=[r for r in select(p["pause_energy"],d) if r["basis"]=="downward" and float(r["threshold_tg"])==threshold
                      and r["region"]==region and r["kinetic_per_grain_mgd"]]
                values=[]
                for phase in phases:
                    means=[]
                    for run in select(runs,d):
                        got=[float(r["kinetic_per_grain_mgd"]) for r in data if r["phase"]==phase and r["run_id"]==run["run_id"]]
                        if got:
                            means.append(float(np.median(got)))
                    values.append(float(np.median(means)) if means else np.nan)
                ax.plot(range(4),values,color=colors[d],marker=".",lw=1.05)
            ax.set_xticks(range(4),["Antes","Pausa","Recup.","Después"])
            ax.set_yscale("log")
            panel(ax,"Fase","Energía cinética por grano / mgd")
            ax.set_title(("Sistema" if region=="system" else "Cuello")+f" · umbral {threshold} t$_g$")
    finish(fig,"G13","Energía alrededor de las pausas",note="Mediana de medianas por corrida. Recuperación y después requieren observación; el archivo da el soporte por fase.")

    fig,axes=plt.subplots(1,3,figsize=(12,4.8))
    for ax,ylabel,log in zip(axes[:2],("Tamaño (granos)","Tamaño (granos, escala log)"),(False,True)):
        for r in ap:
            d=unit(r); lo=r["avalanche_mean_cap_lower"]; hi=r["avalanche_mean_cap_upper"]
            if lo is not None:
                center=r["avalanche_mean_restricted"]
                ax.vlines(d,max(lo,1e-6),hi,color=colors[d],lw=1.25)
                if center is not None:
                    ax.scatter(d,center,color=colors[d],s=24)
        if log: ax.set_yscale("log")
        panel(ax,"D/d",ylabel)
    for r in ap:
        if r["interruptions_per_grain"] is not None:
            axes[2].scatter(unit(r),r["interruptions_per_grain"],color=colors[unit(r)],s=27)
    panel(axes[2],"D/d","Interrupciones por grano")
    finish(fig,"G14","Tamaño de avalancha y frecuencia por grano",note="Media restringida a 200 granos. Las líneas verticales muestran cotas por censura de la muestra.")
    fig,axes=plt.subplots(1,2,figsize=(10,4.6))
    for d in openings:
        data=[r for r in select(p["avalanches"],d) if r["basis"]=="downward" and float(r["threshold_tg"])==50]
        for censored,marker in (("False","o"),("True","^")):
            q=[r for r in data if r["right_censored"]==censored]
            axes[0].scatter([float(r["size"]) for r in q],[float(r["duration_s"]) for r in q],
                            color=colors[d],s=16,alpha=.65,marker=marker)
        for scope,marker in (("system","o"),("neck","s")):
            q=[r["energy_per_grain_mgd"] for r in select(p["energy_summary"],d) if r["energy_definition"]=="kinetic"
               and r["region"]==scope and r["energy_per_grain_mgd"] is not None]
            if q: axes[1].scatter([d]*len(q),q,color=colors[d],s=24,alpha=.65,marker=marker)
    panel(axes[0],"Tamaño (granos)","Duración (s)")
    panel(axes[1],"D/d","Energía cinética activa por grano / mgd")
    finish(fig,"G15","Duración de avalancha y energía por abertura",note="Triángulo: avalancha censurada. En el panel de energía, círculo: sistema y cuadrado: cuello.")

    fig,axes=plt.subplots(2,5,figsize=(13,6),sharex=True,sharey=True)
    for d,ax in zip(openings,axes.flat):
        ax.set(xscale="log",yscale="log",title=f"D/d = {d:g}")
        rows=select(g,d)
        curve(ax,rows,"dt_tg","equal_run_survival")
        for run in select(runs,d):
            values=np.sort([float(r["duration_tg"]) for r in intervals if r["run_id"]==run["run_id"]])
            if len(values):
                y=empirical_survival(values,values)
                mask=(values>0)&(y>0)
                ax.step(values[mask],y[mask],where="post",color=colors[d],lw=.65,alpha=.48)
        valid=[r for r in rows if r["dt_tg"]>0 and r["cluster_lo"] is not None and r["cluster_hi"]>0]
        if valid:
            ax.fill_between([r["dt_tg"] for r in valid],[max(1e-6,r["cluster_lo"]) for r in valid],
                            [r["cluster_hi"] for r in valid],step="post",color=colors[d],alpha=.12)
        panel(ax,"Intervalo / escala gravitacional","Supervivencia")
    finish(fig,"G16","Variabilidad de intervalos entre preparaciones",legend=False,
           note="Curvas finas por realización. Banda de remuestreo por corrida al 95%, orientativa con cinco preparaciones.")
    return paths
