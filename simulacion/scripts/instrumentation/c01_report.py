"""Write the Spanish C0.1 report and a concrete, unlaunched C0.2 proposal."""
from pathlib import Path
import subprocess
import textwrap

import matplotlib.pyplot as plt
import numpy as np

from data import read_csv, write_csv


def presentation_pdf(work, figures, highlights, table):
    fig=plt.figure(figsize=(11.4,8))
    fig.patch.set_facecolor("#fafbfc")
    fig.text(.065,.92,"IPT 2027   |   C0.1",fontsize=13,color="#235178",weight="bold")
    fig.text(.065,.865,"Flujo granular sin campo magnético",fontsize=28,color="#152b44",weight="bold")
    fig.text(.065,.825,"Caracterización empírica de 50 realizaciones DEM",fontsize=14,color="#3c4c62")
    y=.766
    for paragraph in highlights:
        lines=textwrap.wrap(paragraph,103)
        fig.text(.065,y,"\n".join(lines),va="top",fontsize=10.5,color="#222a34",linespacing=1.45)
        y-=.032*len(lines)+.024
    panel=fig.add_axes([.066,.12,.867,max(.29,y-.15)])
    panel.axis("off")
    widget=panel.table(cellText=table,colLabels=("D/d","Vaciaron","Arrestos","Pausas internas/terminales",
                         "Caudal medio (granos/s)"),loc="center",cellLoc="center",colWidths=[.10,.14,.13,.34,.29])
    widget.auto_set_font_size(False)
    widget.set_fontsize(9)
    widget.scale(1,1.18)
    for (row,col),cell in widget.get_celld().items():
        cell.set_edgecolor("#d5dee8")
        cell.set_facecolor("#dbe9f5" if row==0 else "#ffffff" if row%2 else "#eef3f8")
        if row==0: cell.set_text_props(weight="bold",color="#152b44")
    fig.text(.066,.062,"En G01–G16, el color identifica la abertura. Las tablas conservan la cadencia efectiva de los archivos.",
             fontsize=8,color="#495760")
    cover=work/"validation/cover_c01.pdf"
    fig.savefig(cover)
    plt.close(fig)
    out=work/"REPORT.pdf"
    subprocess.run(["pdfunite",str(cover),*map(str,figures),str(out)],check=True)
    info=subprocess.check_output(["pdfinfo",str(out)],text=True)
    assert f"Pages:           {1+len(figures)}" in info or int(next(line.split(":")[1]
        for line in info.splitlines() if line.startswith("Pages:")))==1+len(figures)
    subprocess.run(["pdftoppm","-r","65","-png",str(out),str(work/"validation/report_review")],check=True)


def report(work,runs,products,figures):
    aperture=[r for r in products["aperture_summary"] if r["basis"]=="downward" and r["threshold_tg"]==50]
    rmap={r["D_over_d"]:r for r in aperture}
    complete=sum(r["outcome"]=="EXHAUSTED" for r in runs)
    censored=sum(r["outcome"]=="HORIZON" for r in runs)
    escape=sum(r["outcome"]=="UPPER_ESCAPE" for r in runs)
    minutes=sum(float(r["wall_s"]) for r in runs if r["wall_s"])/60
    size=sum(int(r["storage_bytes"]) for r in runs if r["storage_bytes"])/1e9
    intervals=sum(e["basis"]=="downward" and e["boundary"]=="interior" for e in products["intervals"])
    observed=sum(r["n_resolved"] for r in aperture)
    terminal=sum(r["n_censored"] for r in aperture)
    phases=[e for e in products["pauses"] if e["basis"]=="downward" and float(e["threshold_tg"])==50
            and e["boundary"]=="interior" and e["sustained"]=="True"]
    short_recoveries=[e for e in products["pauses"] if e["basis"]=="downward" and float(e["threshold_tg"])==10
                      and e["boundary"]=="interior" and e["end_state"]=="resumed"]
    table=[[f"{r['D_over_d']:g}",f"{r['n_full']}/5",f"{r['n_arrest']}/5",str(r["n_postflow_pauses"]),
            f"{r['total_flow_grains_s']:.1f}"] for r in aperture]
    text=[
        "# C0.1 · Caracterización estadística del flujo granular sin campo",
        "",
        f"Se analizaron **50 realizaciones**, cinco por abertura. **{complete}** vaciaron el recipiente, **{censored}** alcanzaron el horizonte de 2 s y **{escape}** finalizaron por escape superior. Las 49 simulaciones nuevas sumaron **{minutes:.1f} min** de cálculo y **{size:.2f} GB** de archivos fuente.",
        "",
        f"Se conservaron **{intervals:,} intervalos internos entre descensos**. Con el umbral de 50 escalas gravitacionales hubo **{observed}** recuperaciones internas observadas y **{terminal}** pausas terminales censuradas en el conjunto posterior al primer descenso. **{len(phases)}** recuperaciones cumplieron además el criterio de diez cruces adicionales en los siguientes 100 ms.",
        "",
        "| D/d | Descargas completas | Arrestos operativos | Pausas internas o terminales | Caudal medio (granos/s) |",
        "|---:|---:|---:|---:|---:|",
        *["| "+" | ".join(row)+" |" for row in table],
        "",
        "Los extremos observados de la matriz pasan de arresto en las cinco preparaciones a vaciado en las cinco. Los desenlaces mixtos entre D/d = 4 y 4,5 delimitan la zona de interés para estudiar la transición. Los intervalos binomiales de G10 expresan la incertidumbre con cinco preparaciones por abertura.",
        "",
        *[f"Con el umbral más corto de 10 escalas gravitacionales, la corrida {e['run_id']} registró una pausa interna de {float(e['duration_s'])*1000:.1f} ms y {e['extra_descents_100ms']} descensos adicionales en los siguientes 100 ms."
          for e in short_recoveries],
        "",
        "## Interpretación y alcance",
        "",
        "El bloqueo operativo se define como un intervalo terminal sin descensos de al menos 50 escalas gravitacionales. La categoría depende del umbral y de la duración observada. La censura se mantiene explícita en el análisis de pausas y avalanchas. El efecto del vaciado es terminar la exposición al siguiente bloqueo. Los descensos de una misma realización están correlacionados y los intervalos binomiales usan el número de preparaciones.",
        "",
        "El análisis del caudal usa ventanas de 5 a 200 ms. La ventana rectangular se corrige por la exposición en los bordes. La gaussiana usa desviación estándar igual a la mitad de la ventana nominal y se renormaliza sobre el intervalo observado. Los estimadores de variación y autocorrelación distinguen el tramo colectivo interior del curso completo de descarga.",
        "",
        "La energía de fluctuaciones usa la media instantánea de velocidad ponderada por masa en celdas de 3d ancladas en el orificio. Para eventos se conservó la cadencia nativa de cada trayectoria. La energía elástica reconstruida cubre la contribución normal de Hertz entre granos. Las reacciones de pared y la historia tangencial requieren medición directa. Se mantienen los límites numéricos de N4 para el paso de 5 µs.",
        "",
        "Las gráficas de supervivencia comparan peso por evento y por realización. Se exportan curvas de riesgo por umbral, conteos resueltos y censurados, y medias restringidas de tamaño de avalancha a 200 granos cuando se observa soporte. Las cotas muestrales corresponden al mismo límite. La relación con la escala mgd es descriptiva. La dependencia con la gravedad y la energía de barrera de Nicolas, Garcimartín y Zuriguel quedan para un contraste independiente.",
        "",
        "[Figuras vectoriales](REPORT.pdf) · [Distribución por corrida](derived/run_level_distribution.csv) · [Contrastes pareados](derived/paired_bootstrap.csv) · [Propuesta C0.2](PROPOSAL_C02.md) · [Base consolidada](derived/observables.sqlite)",
    ]
    (work/"REPORT.md").write_text("\n".join(text)+"\n")
    narrow=max(aperture,key=lambda r:(r["operational_arrest"],r["pause_fraction"],-r["D_over_d"]))
    wide=min(aperture,key=lambda r:(r["operational_arrest"],-r["full_probability"],-r["D_over_d"]))
    remaining=[r for r in aperture if r["D_over_d"] not in {narrow["D_over_d"],wide["D_over_d"]}]
    transition=min(remaining,key=lambda r:(abs(r["operational_arrest"]-.5),abs(r["full_probability"]-.5)))
    remaining=[r for r in remaining if r is not transition]
    short={r["D_over_d"]:r for r in products["aperture_summary"] if r["basis"]=="downward" and r["threshold_tg"]==10}
    intermittent=max(remaining,key=lambda r:(short[r["D_over_d"]]["n_resolved"],r["full_probability"],
                                               -r["operational_arrest"],r["pause_fraction"]))
    pick=[("Arresto",narrow),("Transición",transition),("Pausas que se resuelven",intermittent),("Flujo continuo",wide)]
    proposal=[]
    for rank,(role,row) in enumerate(pick):
        extra=(25,30,25,15)[rank]
        rate=row["n_arrest"]/5
        proposal.append(dict(role=role,D_over_d=row["D_over_d"],C01_n=5,C01_arrests=row["n_arrest"],C01_recoveries=row["n_resolved"],
                             C01_recoveries_10tg=short[row["D_over_d"]]["n_resolved"],
                             C01_full=row["n_full"],new_paired_seeds=extra,total_if_approved=extra+5,
                             expected_additional_arrests=round(extra*rate,2),horizon_s=2,approval="PENDING"))
    write_csv(work/"proposal_C02.csv",proposal)
    lines=["# Propuesta C0.2", "",
           "La matriz propone cuatro aperturas según los resultados de C0.1. Las etiquetas indican el motivo de selección. Una abertura se considera de transición solo si los desenlaces de C0.1 muestran una mezcla medible.",
           "", "| Criterio | D/d | Arrestos a 50 t_g | Recuperaciones a 10 t_g | Recuperaciones a 50 t_g | Preparaciones nuevas |", "|---|---:|---:|---:|---:|---:|"]
    lines.extend(f"| {r['role']} | {r['D_over_d']:g} | {r['C01_arrests']}/5 | {r['C01_recoveries_10tg']} | {r['C01_recoveries']} | {r['new_paired_seeds']} |" for r in proposal)
    lines+=["","Compartir parejas de semillas mecánicas 2081–2110 y de asignación 73181–73210, usando los primeros pares de la lista para cada tamaño de muestra. Mantener el horizonte de 2 s para la comparación principal. Los recuentos esperados de arrestos en la tabla CSV son proyecciones descriptivas basadas en cinco corridas. La falta de recuperaciones a 50 t_g impide estimar cuántas réplicas servirían para caracterizar esa cola. Una extensión de observación en un subgrupo requeriría su propio horizonte y evaluación de costes.","",
            "Revisión y autorización pendientes."]
    (work/"PROPOSAL_C02.md").write_text("\n".join(lines)+"\n")
    presentation_pdf(work,figures,[
        f"{complete} descargas completas, {censored} corridas censuradas en 2 s y {escape} escapes superiores. 49 simulaciones nuevas y un control reanalizado.",
        f"{intervals:,} intervalos entre descensos. Con el umbral de 50 escalas gravitacionales se observaron {observed} recuperaciones internas y {terminal} pausas terminales censuradas.",
        "Cinco preparaciones por abertura. Los intervalos de confianza corresponden a realizaciones independientes. Las figuras empíricas conservan la censura de pausas y avalanchas.",
    ],table)
