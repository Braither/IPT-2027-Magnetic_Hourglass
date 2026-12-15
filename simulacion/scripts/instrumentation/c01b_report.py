"""Generate the C0.1b report, database and budget comparison."""
from pathlib import Path
import json
import sqlite3
import subprocess
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from c01b import OUT, SOURCE, load_data

D=OUT/"derived"
def get(k):return pd.read_csv(D/f"{k}.csv")


def proposal(r):
    original={3.5:25,4.:30,4.75:25,6.:15}
    alternative={3.5:15,3.75:15,4.:20,4.125:15,4.25:10,4.5:10,4.75:10}
    staged={3.5:10,3.75:10,4.:15,4.125:10,4.25:5,4.75:10}
    rows=[]
    for name,plan in (("original",original),("alternative",alternative),("staged",staged)):
        for d in sorted(r.D_over_d.unique()):
            g=r[r.D_over_d==d]
            n=plan.get(d,0)
            rows.append(dict(plan=name,D_over_d=d,new=n,existing=5,total=5+n,
                    minutes=n*g.wall_s.mean()/60,GB=n*g.storage_bytes.mean()/1e9,observed_mean_s=g.wall_s.mean(),
                    estimate_low_minutes=n*g.wall_s.min()/60,estimate_high_minutes=n*g.wall_s.max()/60))
    z=pd.DataFrame(rows);z.to_csv(OUT/"proposal_costs.csv",index=False)
    lines=["# Propuesta revisada C0.2","","| D/d | Original | Alternativa | Primera fase propuesta |",
           "|---:|---:|---:|---:|"]
    lines.extend(f"| {d:g} | {original.get(d,0)} | {alternative.get(d,0)} | {staged.get(d,0)} |" for d in sorted(r.D_over_d.unique()))
    lines+=["",
           "La propuesta original concentra el contraste extremo e incluye 15 nuevas preparaciones a D/d = 6. La alternativa de 95 corridas mejora la resolución espacial de la transición y conserva 10 réplicas adicionales a D/d = 4,75. El ensanchamiento aporta información sobre probabilidad de arresto y censura cerca de la transición. Una primera fase de 60 asigna 15 a D/d = 4 y cubre los puntos vecinos. Reservaría 35 para los estratos que arrojen mayor incertidumbre o recuperaciones adicionales.",
           "",
           "Usar nuevas parejas de semillas compartidas entre aperturas. El caudal activo de las aberturas amplias tiene soporte en las cinco preparaciones existentes de cada abertura. El tamaño de cola y el riesgo por grano necesitan más arrestos observados en las zonas estrecha y mixta. Para recuperaciones largas, más semillas a 2 s mejoran el conteo de arrestos, mientras que ampliar un horizonte común en un diseño separado aumenta la oportunidad de observar recuperaciones. Aumentar N cambia la población disponible y la distribución observable de tamaños. Un barrido de gravedad con geometría fija sería una prueba separada de la relación energética.",
           "", "## Recursos proyectados", "", "| Diseño | Nuevas | Min de cómputo | GB brutos |", "|---|---:|---:|---:|"]
    for name,j in z.groupby("plan",sort=False):
        lines.append(f"| {name} | {j.new.sum():g} | {j.minutes.sum():.1f} | {j.GB.sum():.2f} |")
    lines+=["","Proyección serial a partir de los costes por abertura en C0.1. El almacenamiento derivado se añade al bruto. Los diseños requieren revisión."]
    (OUT/"PROPOSAL_C02_REVISED.md").write_text("\n".join(lines)+"\n")


def build():
    base=load_data();r=base["run_summary"];proposal(r)
    f=get("flow_decomposition")
    cov=get("flow_covariance").query("threshold_tg==50 and rule=='full' and basis=='net'")
    fit=get("beverloo_fits").query("threshold_tg==50 and min_descents==100 and min_aperture==3.5 and method=='direct'").set_index("observable")
    d=get("distribution_distances").query("threshold_tg==50 and scope=='active' and scale=='run'")
    dist=d.groupby(["variable","within"]).KS.median()
    m=get("avalanche_restricted_means").query("threshold_tg==50 and basis=='downward' and scope=='all'")
    haz=get("clogging_hazard").query("threshold_tg==50 and basis=='downward' and scope=='all'")
    event=OUT/"event_89ms"
    timing=json.loads((event/"timing.json").read_text())
    struct=pd.read_csv(event/"structures.csv")
    a,b=timing["start_s"],timing["end_s"]; subset=struct[(struct.time_s>=a)&(struct.time_s<=b)]
    match=pd.read_csv(event/"matched_population_flow.csv")
    rate=match.iloc[-1].down_rate; peer=match.iloc[:-1]
    assert len(f)==2100 and f.closure.abs().max()<1e-9
    fit_rows=[f"| {k} | {int(v.n_runs)} | {v.C:.4f} | {v.k:.3f} | {v.rmse:.1f} | {100*v.relative_rmse:.2f}% |" for k,v in fit.iterrows()]
    lines=[
      "# C0.1b · Dinámica activa, avalanchas y pausa recuperada", "",
      "Postprocesamiento de las 50 realizaciones archivadas de C0.1. Cinco preparaciones emparejadas por abertura. La base C0.1 se abrió en solo lectura.",
      "", "## 1. ¿Describe Beverloo el flujo activo?", "",
      "| Medida | Corridas | C | k | RMS (granos/s) | RMS relativo |","|---|---:|---:|---:|---:|---:|",
      *fit_rows,"",
      "Ajuste directo de referencia con 100 descensos, rango completo y umbral 50 t_g. La tabla muestra un ajuste empírico condicional al soporte de cruces. La linealización minimiza una pérdida diferente. Los residuos, el umbral, el rango de aberturas y la exclusión de una semilla orientan la validez. La ventana colectiva excluye las realizaciones que quedan fuera de 85–30%.",
      "", "## 2–3. ¿Cuándo dominan las interrupciones y cuánto explican?", "",
      "| D/d | Caudal total medio | Caudal activo medio | Fracción activa media | Covarianza (granos/s) |","|---:|---:|---:|---:|---:|",
      *[f"| {x.D_over_d:g} | {x.total_mean:.1f} | {x.active_mean:.1f} | {x.fraction_mean:.3f} | {x.covariance:.2f} |" for x in cov.itertuples()], "",
      f"Las 2.100 combinaciones cierran la identidad donde existe exposición activa. El mayor residuo absoluto es {f.closure.abs().max():.2e} granos/s. Con pausa completa de 50 t_g, la fracción activa cae a {cov.iloc[0].fraction_mean:.1%} y {cov.iloc[1].fraction_mean:.1%} en D/d = 3,5 y 3,75. La covarianza importa proporcionalmente más allí, donde unas pocas descargas con distinta duración activa dominan el promedio.",
      "", "## 4–5. Escala temporal y colas", "",
      f"Para intervalos activos con umbral 50 t_g, la mediana KS entre aberturas pasa de {dist['duration_tg',False]:.3f} en Δt/t_g a {dist['by_mean',False]:.3f} al normalizar por la media de cada corrida. La referencia entre semillas de la misma abertura para esa normalización es {dist['by_mean',True]:.3f}. Esto respalda una semejanza descriptiva para el grueso de los intervalos en el conjunto con soporte. La media, la mediana y el producto con caudal se comparan por tramo en B05–B09. El soporte de los cuantiles 99 y 99,9 se controla por corrida. Las pausas más largas y las colas terminales se presentan por separado.",
      "", "## 6–7. Avalanchas y riesgo por grano", "",
      "En D/d = 4 y 50 t_g, los tamaños archivados son 306, 363, 784, 1.200 y 1.200 granos. Las medias restringidas son 200 y 770,6 a los dos límites pedidos. Los vaciados contribuyen como censuras a 1.200. B10 compara con un riesgo geométrico constante y B13 muestra los tamaños en riesgo. Cinco realizaciones y pocos eventos dejan amplio margen para dependencia con el tamaño, la población o la energía. Cero interrupciones se representa con una cota del modelo de Bernoulli, aplicable solo bajo su hipótesis de ensayos independientes.",
      "", "## 8–9. Censura, saturación y energía", "",
      f"El límite de 200 granos satura en {int(m.query('cap==200').all_observed_at_or_above_cap.sum())}/10 aberturas y fuerza ln(media) = 5,298 en esos puntos. Las cotas de muestra y el soporte de Kaplan–Meier se muestran a cada límite. Las relaciones con E/(mgd) se separan por región, energía y condición activa. D/d modifica al mismo tiempo la geometría y la energía. El análisis es descriptivo y la energía de barrera requiere una estimación independiente.",
      "", "## 10. Pausa recuperada", "",
      f"Inicio {a:.8f} s, fin {b:.8f} s, población inicial {timing['remaining']}. Se verificaron {timing['over_next_100ms']} descensos posteriores en 100 ms. La descarga fue {timing['full_s']:.5f} s, o {timing['full_s']-(b-a):.5f} s al descontar la pausa, frente a {timing['others_mean_s']:.5f} s en promedio de los otros cuatro casos.",
      f"En la banda de población 514–634, el caso recuperado dio {rate:.0f} granos/s fuera de la pausa frente al rango {peer.down_rate.min():.0f}–{peer.down_rate.max():.0f} granos/s. La red local cruza las dos paredes en {int(subset.geometric_bridge.sum())}/{len(subset)} cuadros durante la pausa. Los contactos son candidatos de solapamiento. El recorte de cuello a 1 ms conserva posiciones, IDs, velocidades y rotación; las fuerzas netas en snapshots globales no identifican las fuerzas por enlace.",
      "", "## 11–12. Observables para magnetismo y siguiente diseño", "",
      "El caudal activo a población comparable y la fracción de tiempo detenido permiten detectar efectos magnéticos distintos. Los complementan el riesgo por grano con exposición, la tasa de recuperación con censura y las energías regionales antes de detenerse. La propuesta C0.2 escalonada concentra nuevas semillas alrededor de la transición y conserva una prueba de recuperación a D/d = 4,75.",
      "", "## Registro de figuras", ""]
    figures=pd.read_csv(OUT/"figure_index.csv")
    lines.extend(f"- **{x.figure} · {x.title}**. {x.scope}" for x in figures.itertuples())
    (OUT/"REPORT.md").write_text("\n".join(lines)+"\n")
    visual=plt.figure(figsize=(11.5,8))
    visual.text(.064,.91,"IPT 2027  |  C0.1b",fontsize=14,color="#235178")
    visual.text(.064,.843,"Flujo activo e interrupciones",fontsize=28,weight="bold")
    bullets=[f"50 realizaciones de C0.1 · 10 aberturas · 20 figuras.",
       f"RMS del ajuste directo de Beverloo: {fit.loc['active','rmse']:.1f} granos/s para flujo activo; {fit.loc['total','rmse']:.1f} para flujo total.",
       "En D/d = 4, media restringida de 200 a L = 200 y 770,6 a L = 1.200.",
       "Pausa recuperada de 89,73 ms. Comparación a población restante parecida y contactos geométricos archivados.",
       "La incertidumbre experimental usa la preparación como unidad. N4 establece sensibilidad numérica observada, con una discrepancia máxima de 7,54% en el caudal colectivo. Las cotas de censura y las variaciones de umbral son consideraciones independientes."]
    y=.745
    for paragraph in bullets:
        wrapped=textwrap.wrap(paragraph,104)
        visual.text(.064,y,"\n".join(wrapped),fontsize=11,va="top",linespacing=1.5)
        y-=.046*len(wrapped)+.025
    val=OUT/"validation";val.mkdir(exist_ok=True)
    visual.savefig(val/"cover.pdf");plt.close(visual)
    subprocess.run(["pdfunite",str(val/"cover.pdf"),*[str(OUT/"figures"/f"{v}.pdf") for v in figures.figure],str(OUT/"REPORT.pdf")],check=True)
    subprocess.run(["pdftoppm","-r","48","-png",str(OUT/"REPORT.pdf"),str(val/"report")],check=True)
    partial=D/"observables.partial.sqlite"
    with sqlite3.connect(partial) as conn:
        for path in sorted(D.glob("*.csv")):
            for j,chunk in enumerate(pd.read_csv(path,chunksize=120000)):
                chunk.to_sql(path.stem,conn,if_exists="append" if j else "replace",index=False)
        assert conn.execute("pragma quick_check").fetchone()==("ok",)
    partial.replace(D/"observables.sqlite")


if __name__=="__main__":build()
