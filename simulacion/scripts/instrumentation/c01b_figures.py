"""Vector figures for C0.1b."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from c01b import OUT,load_data

D=OUT/"derived"
def get(k):return pd.read_csv(D/f"{k}.csv")

def render():
    base=load_data()
    flow,cov,fit,resid,normalized,dist,qs,means,risk,haz,en,aligned,cells=map(get,(
        "flow_decomposition","flow_covariance","beverloo_fits","beverloo_residuals","normalized_intervals",
        "distribution_distances","interval_quantiles","avalanche_restricted_means","avalanche_survival",
        "clogging_hazard","energy_avalanche","aligned_summary","cell_sensitivity"))
    root=OUT/"figures";root.mkdir(exist_ok=True)
    colors=dict(zip(sorted(flow.D_over_d.unique()),plt.get_cmap("tab10").colors))
    q=flow.query("basis=='net' and threshold_tg==50 and rule=='full'")
    h=haz.query("basis=='downward' and threshold_tg==50 and scope=='all'")
    m=means.query("basis=='downward' and threshold_tg==50 and scope=='all'")
    notes=[]
    def setup(n=2,cols=None):
        cols=cols or min(n,3)
        return plt.subplots(int(np.ceil(n/cols)),cols,figsize=(4*cols,3.55*int(np.ceil(n/cols))),squeeze=False)
    def save(fig,code,title,note):
        fig.suptitle(f"{code} · {title}",fontsize=13)
        fig.text(.5,.026,note,ha="center",fontsize=7.7,wrap=True)
        handles=[Line2D([0],[0],color=color,marker="o",label=f"{dd:g}") for dd,color in colors.items()]
        fig.legend(handles=handles,ncol=10,title="D/d",loc="lower center",bbox_to_anchor=(.5,.056),fontsize=7)
        fig.tight_layout(rect=(.015,.135,.985,.93))
        for ext in ("png","pdf"):
            fig.savefig(root/f"{code}.{ext}",dpi=155)
        plt.close(fig)
        notes.append((code,title,note))
    def axes(ax,x,y):
        ax.set(xlabel=x,ylabel=y);ax.grid(alpha=.2)
    def dots(ax,t,key,label,aggregate=True):
        for dd,j in t.groupby("D_over_d"):
            vals=j[key].dropna()
            ax.scatter(np.full(len(vals),dd),vals,color=colors[dd],s=17,alpha=.48)
            if len(vals) and aggregate: ax.scatter(dd,vals.mean(),color=colors[dd],s=40,edgecolor="black",linewidth=.6)
        axes(ax,"D/d",label)
    def ccdf(ax,df,key,log=False):
        if log: ax.set(xscale="log",yscale="log")
        for dd,g in df.groupby("D_over_d"):
            v=np.sort(g[key].dropna())
            if len(v)<2:continue
            grid=np.unique(v)
            per=[np.sort(z[key].dropna()) for _,z in g.groupby("run_id") if z[key].notna().any()]
            s=np.mean([1-np.searchsorted(z,grid,side="right")/len(z) for z in per],axis=0)
            mask=(grid>0)&(s>0) if log else np.ones(len(grid),bool)
            ax.step(grid[mask],s[mask],where="post",color=colors[dd],lw=1)
        axes(ax,key,"Supervivencia")
    f,z=setup()
    for ax,k in zip(z.flat,("total","active")):dots(ax,q,k,"Caudal (granos/s)");ax.set_title(k)
    for dd,j in q.groupby("D_over_d"):
        z.flat[0].scatter(dd,j.active.mean(),marker="+",color=colors[dd],s=45)
    save(f,"B01","Caudal total y activo","Puntos pequeños por preparación. Cruces netos con umbral de 50 t_g. Las cruces en el primer panel marcan la media activa.")
    f,z=setup(4,2)
    dots(z.flat[0],q,"active_fraction","Fracción activa")
    dots(z.flat[1],q.assign(stopped=1-q.active_fraction),"stopped","Fracción detenida")
    dots(z.flat[2],h,"run_arrest_fraction","Arrestos por realización")
    dots(z.flat[3],q,"ratio","Caudal total / caudal activo")
    save(f,"B02","Tiempo activo y arresto operativo","Cinco preparaciones por abertura. La fracción detenida incorpora las pausas terminales en su exposición observada.")
    f,z=setup(4,2)
    sel=resid.query("threshold_tg==50 and min_descents==100 and min_aperture==3.5 and method=='linearized'")
    tg=float(base["run_summary"].tg_s.iloc[0])
    for ax,(kind,j) in zip(z.flat,sel.groupby("observable")):
        for dd,g in j.groupby("D_over_d"):ax.scatter(g.D_over_d,(g.observed*tg)**(2/3),color=colors[dd],s=19)
        p=j.sort_values("D_over_d");ax.plot(p.D_over_d,(p.predicted*tg)**(2/3),color=".3");ax.set_title(kind);axes(ax,"D/d",r"$(Q t_g)^{2/3}$")
    save(f,"B03","Linealización de Beverloo","Exposición mínima de 100 descensos. Los parámetros y las pruebas por exclusión de semilla se guardan en la tabla de ajustes.")
    f,z=setup(4,2)
    j=resid.query("threshold_tg==50 and min_descents==100 and min_aperture==3.5 and method=='direct'")
    for kind,k in j.groupby("observable"):
        for dd,g in k.groupby("D_over_d"):
            z.flat[0].scatter(g.D_over_d,g.observed,color=colors[dd],s=12,alpha=.45)
        k=k.sort_values("D_over_d");z.flat[0].plot(k.D_over_d,k.predicted,lw=.9,label=kind)
    z.flat[0].legend(fontsize=6);axes(z.flat[0],"D/d","Caudal (granos/s)")
    markers=dict(total="o",active="s",Q_count="^",active_segment_rate="D")
    for ax,key in zip(z.flat[1:],("D_over_d","down","active_fraction")):
        for (dd,observable),g in j.groupby(["D_over_d","observable"]):
            ax.scatter(g[key],g.residual,color=colors[dd],s=15,alpha=.55,marker=markers[observable])
        ax.axhline(0,color=".5",lw=.8);axes(ax,key,"Residuo (granos/s)")
    save(f,"B04","Ajuste directo y residuos","La forma de los residuos y su escala se comparan junto con la sensibilidad a la exposición.")
    raw=normalized.query("threshold_tg==50 and scale=='run' and scope=='all'")
    f,z=setup(3)
    for idx,ax in enumerate(z.flat):
        if idx==1:ax.set_yscale("log")
        ccdf(ax,raw,"duration_tg" if idx==2 else "duration_s",idx==2)
    save(f,"B05","Supervivencia de intervalos interiores","Peso igual por realización con intervalos disponibles. Las colas censuradas se guardan aparte.")
    f,z=setup(4,2)
    for ax,(scope,scale) in zip(z.flat,(("all","run"),("active","run"),("collective","run"),("all","opening"))):
        ccdf(ax,normalized.query("threshold_tg==50 and scope==@scope and scale==@scale"),"by_mean",True);ax.set_title(scope+" · "+scale)
    save(f,"B06","Intervalos normalizados por la media","Comparación de intervalos completos, activos y de la ventana colectiva. El promedio puede depender de una cola extrema.")
    f,z=setup(4,2)
    for ax,(scope,key) in zip(z.flat,(("active","by_median"),("active","by_rate"),("collective","by_median"),("collective","by_rate"))):
        ccdf(ax,normalized.query("threshold_tg==50 and scope==@scope and scale=='run'"),key,True);ax.set_title(scope+" · "+key)
    save(f,"B07","Normalización por mediana y caudal activo","Los intervalos se escalan por su mediana o mediante el producto del caudal activo y su duración.")
    f,z=setup()
    for ax,key in zip(z.flat,("KS","wasserstein")):
        j=dist.query("scope=='active' and scale=='run' and threshold_tg==50")
        vals=[j[(j.variable==var)&(j.within==inside)][key] for var in ("duration_tg","by_mean","by_median","by_rate") for inside in (True,False)]
        ax.boxplot(vals);ax.set_xticks(range(1,9),["t_g I","t_g E","μ I","μ E","med I","med E","Q I","Q E"],rotation=35);axes(ax,"I: misma abertura · E: distinta",key)
    save(f,"B08","Distancias entre distribuciones","Las distancias son descriptivas y los pares de realizaciones comparten muestras.")
    f,z=setup()
    for ax,key in zip(z.flat,("duration_tg","by_mean")):
        j=qs.query("scope=='active' and scale=='run' and threshold_tg==50 and variable==@key")
        for prob,g in j.groupby("quantile"):
            med=g.groupby("D_over_d").value.median()
            ax.plot(med.index,med.values,marker=".",label=f"{prob:g}")
        axes(ax,"D/d",key);ax.legend(fontsize=6)
    save(f,"B09","Cuantiles por abertura","Se requieren cinco intervalos esperados por encima del cuantil para mostrar un valor por preparación.")
    f,z=setup(3)
    rr=risk.query("basis=='downward' and threshold_tg==50 and scope=='all'")
    for dd,j in rr.groupby("D_over_d"):
        xx=np.r_[0,j['size']];yy=np.r_[1,j.survival]
        z.flat[0].step(xx,yy,where="post",color=colors[dd]);z.flat[0].step(j['size'],j.geometric,where="post",color=colors[dd],ls=":",alpha=.6)
        j2=j[j.censored>0];z.flat[0].scatter(j2['size'],j2.survival,marker="|",color=colors[dd])
        z.flat[1].step(j['size'],j.at_risk,color=colors[dd],where="pre")
        z.flat[2].scatter(dd,j.censored.sum()/j.n_avalanches.iloc[0],color=colors[dd])
    for ax,y in zip(z.flat,("Supervivencia","Avalanchas en riesgo","Fracción censurada")):axes(ax,"D/d" if ax is z.flat[2] else "Tamaño (granos)",y)
    save(f,"B10","Supervivencia y exposición de avalanchas","Marcas verticales para censura. La referencia geométrica punteada usa el riesgo por grano de cada grupo.")
    f,z=setup(3)
    for cap,j in m.groupby("cap"):
        z.flat[0].plot(j.D_over_d,j.estimate,marker=".",label=cap)
        z.flat[1].plot(j.D_over_d,np.log(j.estimate),marker=".")
    for dd,j in m.groupby("D_over_d"):
        z.flat[2].plot(j.cap,j.estimate,color=colors[dd],marker=".")
        z.flat[2].fill_between(j.cap,j.lower,j.upper,color=colors[dd],alpha=.08)
    z.flat[0].legend(fontsize=6,ncol=2)
    for ax,x,y in zip(z.flat,("D/d","D/d","Límite (granos)"),("Media restringida","Logaritmo de la media","Media restringida")):axes(ax,x,y)
    save(f,"B11","Sensibilidad de la media restringida","Las bandas muestran cotas de censura en la muestra para cada límite.")
    f,z=setup()
    dots(z.flat[0],h,"p","Interrupciones por descenso")
    dots(z.flat[1],h,"log_inverse","−ln del riesgo por grano")
    for p in h.itertuples():
        z.flat[0].vlines(p.D_over_d,p.binomial_lo,p.binomial_hi,color=colors[p.D_over_d],lw=1)
        if p.p==0:z.flat[1].scatter(p.D_over_d,-np.log(p.binomial_hi),marker="^",color=colors[p.D_over_d])
    save(f,"B12","Riesgo por grano","Las barras binomiales describen un modelo de ensayos independientes. Los triángulos marcan límites derivados para cero eventos.")
    f,z=setup()
    for dd,j in rr.groupby("D_over_d"):
        z.flat[0].scatter(j['size'],j.hazard,color=colors[dd],s=18)
        z.flat[1].scatter(j['size'],j.at_risk,color=colors[dd],s=18)
    axes(z.flat[0],"Tamaño (granos)","Riesgo discreto");axes(z.flat[1],"Tamaño (granos)","Avalanchas en riesgo")
    save(f,"B13","Riesgo discreto a lo largo de la avalancha","Tamaño discreto y soporte. Con cinco preparaciones, un solo evento puede dominar un punto.")
    for code,y,title in (("B14","ln_restricted","Tamaño y energía activa"),("B15","log_inverse","Riesgo y energía activa")):
        f,z=setup(4,2)
        for ax,(reg,metric,x) in zip(z.flat,(("system","ktotal_J","sqrt_eps"),("system","ktotal_J","mean"),("neck","kt_J","sqrt_eps"),("neck","kf_J","mean"))):
            j=en.query("scope=='active' and threshold_tg==50 and region==@reg and metric==@metric")
            for cap,aa in j.groupby("cap"):
                if y=="log_inverse" and cap!=1200:continue
                for row in aa.to_dict("records"):
                    ax.scatter(row[x],row[y],color=colors[row['D_over_d']],s=12 if cap!=1200 else 28,alpha=.21 if cap!=1200 else .9,
                               marker="x" if row["all_observed_at_or_above_cap"] else "s" if row["grains_exposed"]<200 else "o")
            axes(ax,"Raíz de E/(mgd)" if x=="sqrt_eps" else "E/(mgd)",y);ax.set_title(reg+" · "+metric)
        save(f,code,title,"Puntos claros para límites menores. Cruces: límite saturado. Cuadrados: menos de 200 descensos expuestos.")
    for code,anchor,title,cut in (("B16","onset","Energía en torno al inicio",50),("B17","recovery","Energía en torno a la recuperación",10)):
        f,z=setup(4,2)
        for ax,(reg,key) in zip(z.flat,(("global_engine","per_grain_mgd"),("neck","kf_J"),("neck","kr_J"),("outlet","net_grains_s"))):
            j=aligned.query("anchor==@anchor and threshold_tg==@cut and region==@reg and boundary in ['interior','terminal']")
            for (dd,out),g in j.groupby(["D_over_d","outcome"]):
                ax.plot(g.bin_center_s,g[key],color=colors[dd],lw=1,ls="--" if out=="right_censored" else "-")
            ax.axvline(0,color=".4",lw=.8);axes(ax,"Tiempo relativo (s)",key)
        save(f,code,title,"La tabla de alineación conserva cada instante nativo y el número de realizaciones y eventos por bin.")
    path=OUT/"event_89ms"
    micro=pd.read_csv(path/"structures.csv");particles=pd.read_csv(path/"particles.csv");edges=pd.read_csv(path/"candidate_contacts.csv")
    import json
    info=json.loads((path/"timing.json").read_text());a,b=info["start_s"],info["end_s"]
    f,z=setup(4,2)
    panels=(("geometric_contacts",micro,"Contactos vecinos"),("velocity_rms_m_s",micro,"Velocidad RMS de conexión"),
            ("net",None,"Descarga neta"),("ktotal_J",None,"Energía cinética del cuello"))
    for ax,(key,table,label) in zip(z.flat,panels):
        if table is not None:
            ax.plot(table.time_s,table[key],color=colors[4.75])
        else:
            for r in base["run_summary"].query("D_over_d==4.75").itertuples():
                rid=r.run_id
                target=str(r.seed)=="2054"
                g=base["flow_series"].query("run_id==@rid") if key=="net" else base["energy_summary"].query("run_id==@rid and region=='neck'")
                elapsed=g.time_s.to_numpy()
                context=base["flow_series"].query("run_id==@rid")
                t0=a if target else float(context.iloc[np.argmin(abs(context.remaining-574))].time_s)
                x=elapsed-t0+a
                ax.plot(x,g.cumulative_net if key=="net" else g[key],lw=1.4 if target else .8,alpha=1 if target else .36,color=colors[4.75])
        ax.axvspan(a,b,alpha=.13,color="#496d98");ax.set_xlim(a-.1,b+.1);axes(ax,"Tiempo del caso objetivo (s)",label)
    save(f,"B18","Pausa de 89,7 ms y controles de población","Las otras cuatro preparaciones se alinean en la población más próxima a 574 granos.")
    f,z=setup(8,4)
    want=[a-.08,a-.025,a,a+.01,(a+b)/2,b-.004,b+.002,b+.06]
    walls=np.loadtxt(path/"wall_segments_m.csv",delimiter=",",skiprows=1).reshape(-1,2,2)
    for ax,t in zip(z.flat,want):
        t=float(micro.time_s.iloc[np.argmin(abs(micro.time_s-t))])
        g=particles[particles.time_s==t].set_index("id")
        ee=edges[edges.time_s==t]
        members=set(str(micro[micro.time_s==t].member_ids.iloc[0]).split())
        for i,row in g.iterrows():
            ax.add_patch(Circle((row.x_m*1e3,row.y_m*1e3),.2875,facecolor=colors[4.75] if str(i) in members else "#b9d3dd",edgecolor=".4",lw=.28))
            if str(i) in members:ax.text(row.x_m*1e3,row.y_m*1e3,str(i),fontsize=4,ha="center")
        for e in ee.itertuples():
            if e.id1 in g.index and e.id2 in g.index:
                xy=g.loc[[e.id1,e.id2],["x_m","y_m"]].to_numpy()*1e3
                ax.plot(*xy.T,color="#7b4731",lw=.45)
        for wall in walls:ax.plot(*(wall*1e3).T,color=".2")
        ax.set(xlim=(-4.1,4.1),ylim=(-1.2,3.25),aspect="equal",title=f"{t:.3f} s",xlabel="x (mm)",ylabel="y (mm)")
    save(f,"B19","Secuencia de posiciones archivadas","Los enlaces se infieren por solapamiento geométrico y la red está limitada a la región local guardada.")
    f,z=setup(6,3)
    for (rule,cut),g in flow.query("basis=='net'").groupby(["rule","threshold_tg"]):
        if cut not in (1,50):continue
        pp=g.groupby("D_over_d").active_fraction.mean()
        z.flat[0].plot(pp.index,pp,marker=".",label=f"{rule} {cut:g}")
    z.flat[0].legend(fontsize=7);axes(z.flat[0],"D/d","Fracción activa")
    for dd,j in cells.query("active==True and region=='neck'").groupby("D_over_d"):
        v=j.groupby("cell_d").fluct_per_grain_mgd.mean()
        z.flat[1].plot(v.index,v,marker=".",color=colors[dd])
    axes(z.flat[1],"Ancho de celda (d)","Energía de fluctuaciones (mgd/grano)")
    for dd,j in cov.query("basis=='net' and rule=='full' and threshold_tg==50").groupby("D_over_d"):
        z.flat[2].scatter(dd,j.covariance,color=colors[dd])
    axes(z.flat[2],"D/d","Covarianza (granos/s)")
    for (obs,method),j in fit.query("threshold_tg==50 and min_aperture==3.5").groupby(["observable","method"]):
        z.flat[3].plot(j.min_descents,j.relative_rmse,marker=".",ls="-" if method=="direct" else "--",label=obs if method=="direct" else None)
    axes(z.flat[3],"Descensos mínimos","Error RMS relativo");z.flat[3].legend(fontsize=6)
    for ax,reg in zip(z.flat[4:],("system","neck")):
        j=en.query("scope=='active' and threshold_tg==50 and region==@reg and cap==1200")
        for metric,g in j.groupby("metric"):
            ax.plot(g.D_over_d,g["mean"],lw=1,marker=".",label=metric)
        ax.set_title(reg)
        axes(ax,"D/d","Energía activa (mgd/grano)")
        ax.legend(fontsize=6)
    save(f,"B20","Sensibilidad de las conclusiones","Incluye el reloj de pausas, el tamaño de celda, la covarianza y la exposición usada para ajustar Beverloo.")
    pd.DataFrame(notes,columns=["figure","title","scope"]).to_csv(OUT/"figure_index.csv",index=False)

if __name__=="__main__":
    render()
