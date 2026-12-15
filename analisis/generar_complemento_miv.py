"""Complementos científicos del PDF consolidado y auditoría de trayectorias V30."""
import csv
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

DEST = Path(__file__).resolve().parent
WORK = DEST.parent
MIV = WORK / 'campanas/miv'
RESULTS = MIV / 'resultados_miv'
OLD = WORK / 'resultados/sintesis'
DETECT = WORK / 'simulacion/scripts/detectar_cruces.py'
TG = math.sqrt(.000575 / 9.81)
PAUSE = 50 * TG
H, V, C, P, G = '#c45b22', '#087e91', '#34465d', '#8164a2', '#2e8066'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':13,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b9c4ce',
    'axes.grid':True,'grid.alpha':.18,'text.color':'#203349','axes.labelcolor':'#203349',
    'legend.frameon':False,'pdf.fonttype':42})


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def outcome(events, start, end, terminal):
    ordered = [e for e in events if e['direction']=='descendente' and e['time_s']>=start-1e-8]
    times = np.array([max(0, e['time_s']) for e in ordered])
    beginnings, endings = np.r_[0.,times], np.r_[times,end]
    gaps = endings-beginnings
    qualified = gaps>=PAUSE
    qualified[-1] &= terminal
    onset = beginnings[np.argmax(qualified)] if qualified.any() else end
    first = {e['particle_id'] for e in ordered if e['time_s']<=onset+1e-10}
    return float(onset), len(first), bool(qualified.any()), bool(terminal and qualified[-1])


def audit():
    spec = importlib.util.spec_from_file_location('cruces', DETECT)
    detector = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(detector)
    report = []
    for seed in (3303,3304):
        folder = MIV/'runs'/f'long_{seed}_N3600_D6_mono_V30'
        meta = json.loads((folder/'run.json').read_text())
        detector.DT, detector.OPENING = meta['dt_s'], meta['D_m']
        end, t0 = meta['observed_time_s'], meta['settling_time_s']
        radius = meta['D_m']/12
        trace = folder/'datos/franja_10us.dump.gz'
        events, qa = detector.detect(trace, t0, 20)
        assert qa['saltos_de_frames']==0
        inside = [e for e in events if e['in_opening']]
        outside = [e for e in events if not e['in_opening']]
        registered = [e for e in read(folder/'datos/eventos_cruce.csv') if e['in_opening']=='False']
        assert len(outside)==len(registered)==2
        for event, stored in zip(outside,registered):
            assert event['particle_id']==int(stored['particle_id']) and event['direction']==stored['direction']
            assert abs(event['time_s']-float(stored['time_s']))<1e-9
            assert abs(event['x_cross_m']-float(stored['x_cross_m']))<1e-10
        assert outside[0]['particle_id']==outside[1]['particle_id']
        assert [e['direction'] for e in outside]==['ascendente','descendente']
        original = outcome(inside,0,end,True)
        inclusive = outcome(events,0,end,True)
        net = lambda es: sum(1 if e['direction']=='descendente' else -1 for e in es)
        assert net(inside)==net(events)==meta['N']-meta['N_above_neck_at_stop']
        assert original[2:]==inclusive[2:]
        track = []
        pid = outside[0]['particle_id']
        for step, frame in detector.frames(trace):
            t = step*detector.DT-t0
            if t < outside[0]['time_s']-.0001:
                continue
            if t > outside[-1]['time_s']+.0001:
                break
            if pid in frame:
                track.append(frame[pid][:2])
        x,y = np.array(track).T
        assert y.max()>0 and x.max() < -detector.OPENING/2
        # Signed distance to the left wall line: negative on its exterior.
        signed = (x+detector.OPENING/2+y/np.sqrt(3))*np.cos(np.pi/6)
        assert signed.max()<0
        for e in outside:
            report.append(dict(corrida=folder.name, id=pid, direccion=e['direction'],
                t_s=e['time_s'], x_mm=e['x_cross_m']*1000,
                distancia_al_borde_mm=(abs(e['x_cross_m'])-detector.OPENING/2)*1000,
                radio_mm=radius*1000, y_max_bucle_mm=y.max()*1000,
                distancia_firmada_max_recta_pared_mm=signed.max()*1000,
                neto_primario=net(inside), neto_inclusivo=net(events),
                primera_pausa_primaria_s=original[0], primera_pausa_inclusiva_s=inclusive[0],
                primeros_antes_pausa_primario=original[1], primeros_antes_pausa_inclusivo=inclusive[1],
                bloqueo_terminal_primario=original[3], bloqueo_terminal_inclusivo=inclusive[3]))
    return report


def page(number, title, subtitle, foot, shape=(1,2)):
    fig, axes = plt.subplots(*shape, figsize=(12.7,8.8), squeeze=False)
    fig.subplots_adjust(left=.09,right=.96,top=.78,bottom=.20,wspace=.30,hspace=.53)
    fig.text(.055,.945,f'{number}  {title}',fontsize=22,weight='bold')
    fig.text(.055,.897,subtitle,fontsize=11,color='#526276')
    fig.text(.055,.080,foot,fontsize=9.5,color='#465970',linespacing=1.52)
    fig.text(.055,.025,'IPT 2027  /  DEM 2D  /  M.IV  /  Δt = 5 µs  /  t_g = 7,66 ms',fontsize=8,color='#7b8794')
    fig.text(.963,.025,number,ha='right',fontsize=9,color='#526276')
    return fig,axes.ravel()


def steps(ax, points, *, label, color, xmax=None, initial=0, censor=True, **style):
    if not points:
        return
    x,y,c = zip(*points)
    xx,yy = [0,*x],[initial,*y]
    if xmax is not None and xmax>xx[-1]:
        xx.append(xmax)
        yy.append(yy[-1])
    ax.step(xx,yy,where='post',label=label,color=color,lw=2,**style)
    if censor:
        ax.plot([i for i,k in zip(x,c) if k],[j for j,k in zip(y,c) if k],
                '+',color=color,ms=6,linestyle='none')


def group(rows, stage, field, *, dd=6, dist='mono'):
    return [r for r in rows if r['etapa']==stage and r['condition']==field and
            float(r['dd'])==dd and r['dist']==dist]


def draw(pdf, audit_rows):
    runs = read(RESULTS/'validacion_y_corridas.csv')
    intervals = read(RESULTS/'supervivencia_intervalos.csv')
    avalanches = read(RESULTS/'supervivencia_avalancha.csv')
    freq = read(RESULTS/'frecuencias.csv')
    energy = read(RESULTS/'energia_por_poblacion.csv')
    risk = read(RESULTS/'riesgo_por_poblacion.csv')
    archived = read(OLD/'uniforme_condiciones.csv')
    figures = []

    fig, axes = page('04b','Las pausas largas sostienen la cola del flujo',
        'Supervivencia de esperas sin descensos por la abertura · D/d = 6 · N = 1.200',
        'Kaplan–Meier por intervalo. Los signos + marcan pausas abiertas al horizonte. La línea punteada marca 50 t_g.\n'
        'Los intervalos de una misma corrida están correlacionados. Se agrupan las réplicas M.IV monodispersas a N = 1.200.\n'
        'Fuente: M.IV, supervivencia_intervalos.csv y validacion_y_corridas.csv.')
    for ax, prefix in zip(axes,['H','V']):
        for f,col in zip(('C0',prefix+'25',prefix+'30'),(C,P,H if prefix=='H' else V)):
            rs = [r for r in intervals if r['N']=='1200' and float(r['dd'])==6 and r['dist']=='mono' and r['condition']==f]
            points = [(float(r['x'])/TG,float(r['supervivencia_neta']),int(r['censuras'])) for r in rs]
            steps(ax,points,label=f,color=col,initial=1)
        ax.set(xscale='log',yscale='log',xlim=(.008,320),ylim=(.000025,1.25),
            xlabel='Duración del intervalo (t_g)',ylabel='P(intervalo > duración)',
            title='Campo horizontal' if prefix=='H' else 'Campo vertical')
        ax.axvline(50,color='#87939d',ls=':')
        ax.legend(loc='upper right')
    figures.append(fig)

    fig, axes = page('05b','Las primeras pausas llegan tras más descensos al aumentar N',
        'H30 · D/d = 6 · Incidencia acumulada con agotamiento como evento competidor',
        'Evento: primera pausa ≥50 t_g. El agotamiento compite con la pausa y el corte con carga remanente censura a la derecha.\n'
        'El tamaño también cambia la altura de llenado. En el piloto H30, mono y poli tuvieron 3/3 primeras pausas cada uno.\n'
        'Fuente: M.IV, supervivencia_avalancha.csv. N=1.200 usa el bloque estadístico de 12 semillas.')
    for ax, xmax in zip(axes,(1200,6000)):
        for stage,col in zip(('stat','long','large'),(H,V,P)):
            rs = [r for r in avalanches if r['etapa']==stage and r['condition']=='H30' and float(r['dd'])==6]
            n = int(rs[0]['N'])
            points = [(float(r['x']),float(r['incidencia_pausa']),int(r['censuras'])) for r in rs]
            steps(ax,points,label=f'N={n:,} ({rs[0]["en_riesgo"]} corridas)'.replace(',','.'),color=col,xmax=min(n,xmax))
        ax.set(xlim=(0,xmax),ylim=(-.025,1.04),xlabel='Primeros descensos (granos)',
            ylabel='Incidencia de primera pausa',title='Soporte común' if xmax==1200 else 'Descarga hasta N')
        ax.legend(loc='upper left')
    figures.append(fig)

    fig, (ax,bx) = page('07b','Bo y orientación cambian el bloqueo al corte',
        'D/d = 6 · N = 1.200 para Bo y N = 3.600 para la sensibilidad del contraste V30',
        'Bloqueo al corte: carga restante y pausa abierta ≥50 t_g. Bo=20 corresponde a la referencia histórica.\n'
        'V30, N=3.600: cuatro cruces externos en dos corridas forman dos pares de ida y vuelta. Su inclusión conserva\n'
        'el balance, la primera pausa y el desenlace. Fuentes: M.IV, validacion_y_corridas.csv y Auditoria_cruces_V30.csv.')
    for prefix,col in [('H',H),('V',V)]:
        new = [group(runs,'stat',prefix+str(bo)) for bo in (25,30)]
        vals = [(sum(r['bloqueo_al_corte']=='True' for r in g),len(g)) for g in new]
        hist = next(r for r in archived if r['condition']==prefix+'20')
        vals.insert(0,(int(hist['blocked_at_cut']),int(hist['valid'])))
        ax.plot([25,30],[k/n for k,n in vals[1:]],'o-',color=col,label=prefix)
        ax.scatter(20,vals[0][0]/vals[0][1],facecolors='white',edgecolors=col,zorder=4)
        for bo,(k,n) in zip((20,25,30),vals):
            ax.annotate(f'{k}/{n}',(bo,k/n),xytext=(-17 if prefix=='H' and bo==20 else -9 if prefix=='H' else 11,9),
                        textcoords='offset points',ha='center',color=col)
    ax.set(xlim=(18,32),xticks=[20,25,30],ylim=(-.06,1.08),xlabel='Número de Bond',
        ylabel='Fracción con bloqueo al corte',title='Comparación por orientación')
    ax.legend()
    scenario_labels = ['H30','V30\nprincipal','V30\nincluye cruces','V30\nsin 2 corridas']
    h = group(runs,'long','H30')
    v = group(runs,'long','V30')
    affected = {r['corrida'] for r in audit_rows}
    vr = [r for r in v if r['run_id'] not in affected]
    counts = [(sum(r['bloqueo_al_corte']=='True' for r in g),len(g)) for g in (h,v,v,vr)]
    bx.bar(range(4),[k/n for k,n in counts],color=[H,V,V,'#9aa8af'],width=.58)
    for i,(k,n) in enumerate(counts):
        bx.text(i,k/n+.04,f'{k}/{n}',ha='center')
    bx.set(xticks=range(4),xticklabels=scenario_labels,ylim=(0,1.08),
           ylabel='Fracción con bloqueo al corte',title='Sensibilidad en las corridas largas')
    figures.append(fig)

    fig, (ax,bx) = page('11b','El detector acertó en las nueve descargas oscilatorias',
        'P30 · N = 3.600 · detección ciega con el algoritmo archivado en M.III',
        'El detector usa descensos en bins de 1 ms y busca la respuesta a 2f. Las barras muestran ±½ bin en la frecuencia inferida.\n'
        'Aciertos a 1, 5 y 25 Hz: 3/3 por frecuencia. H15 estático: 0/3 falsos positivos. No hubo relleno tras el vaciado.\n'
        'Fuente: M.IV, frecuencias.csv. Tres semillas por condición.')
    for i,hz in enumerate((1,5,25)):
        group_f = [r for r in freq if float(r['f_Hz'])==hz]
        estimated = [float(r['estimada_Hz'])-hz for r in group_f]
        error = [float(r['resolucion_Hz'])/4 for r in group_f]
        ax.errorbar(i+np.linspace(-.16,.16,3),estimated,yerr=error,fmt='o',color=V,capsize=4)
        bx.scatter(i+np.linspace(-.16,.16,3),[float(r['ciclos_Bo']) for r in group_f],color=H)
    ax.axhline(0,color=C,lw=1)
    ax.set(xticks=range(3),xticklabels=['1','5','25'],xlabel='Frecuencia aplicada (Hz)',
           ylabel='Frecuencia estimada − aplicada (Hz)',title='Error de estimación por corrida')
    bx.set(yscale='log',xticks=range(3),xticklabels=['1','5','25'],xlabel='Frecuencia aplicada (Hz)',
           ylabel='Ciclos observados de Bo(t)',title='Exposición antes del fin observado')
    figures.append(fig)

    fig, (ax,bx) = page('12b','La carga restante ayuda a interpretar el bloqueo',
        'H30 · D/d = 6 · energía cinética del cuello y exposición antes de la primera pausa',
        'Energía: mediana por corrida en flujo activo, con ≥10 muestras por estrato. Riesgo descriptivo: primeras pausas\n'
        'por 1.000 primeros descensos expuestos. Se excluyen las corridas del piloto de polidispersidad.\n'
        'El agotamiento, la altura y el escaso n limitan la interpretación. Fuentes: M.IV, energía y riesgo por población.')
    stages = {1200:'stat',3600:'long',6000:'large'}
    for n,col,offset in zip(stages,(H,V,P),(-.15,0,.15)):
        ids = {r['run_id'] for r in group(runs,stages[n],'H30')}
        for i,lo in enumerate((0,.25,.5,.75)):
            es = [float(r['Kcuello_mgd']) for r in energy if r['run_id'] in ids and float(r['poblacion_inf'])==lo]
            rs = [r for r in risk if r['run_id'] in ids and float(r['poblacion_inf'])==lo]
            count = sum(int(r['primera_pausa']) for r in rs)
            exposure = sum(int(r['primeros_en_riesgo']) for r in rs)
            if es:
                ax.scatter(i+offset,np.median(es),color=col,label=f'N={n}' if i==0 else None)
                ax.vlines(i+offset,min(es),max(es),color=col,lw=1.1)
            if exposure:
                bx.bar(i+offset,1000*count/exposure,width=.13,color=col)
                if count:
                    bx.annotate(str(count),(i+offset,1000*count/exposure),
                                xytext=(0,4),textcoords='offset points',ha='center',color=col,fontsize=9)
    for a in (ax,bx):
        a.set(xticks=range(4),xticklabels=['0–25','25–50','50–75','75–100'],
              xlabel='Población restante (% de N)')
    ax.set(ylabel='Energía local (mgd por grano)',title='Energía activa y rango entre corridas')
    ax.legend()
    bx.set(ylabel='Primeras pausas por 1.000 descensos',title='Pausas por exposición y carga')
    bx.margins(y=.22)
    figures.append(fig)

    for fig in figures:
        pdf.savefig(fig)
        plt.close(fig)


def main():
    rows = audit()
    write(DEST/'Auditoria_cruces_V30.csv', rows)
    with tempfile.TemporaryDirectory(prefix='miv-pdf-') as tmp:
        directory = Path(tmp)
        supplements = directory/'complementos.pdf'
        with PdfPages(supplements) as pdf:
            draw(pdf, rows)
        subprocess.run(['pdfseparate',str(OLD/'Analisis_granular.pdf'),str(directory/'original-%d.pdf')],check=True)
        subprocess.run(['pdfseparate',str(supplements),str(directory/'miv-%d.pdf')],check=True)
        sequence = []
        insert = {4:1,5:2,7:3,11:4,12:5}
        for i in range(1,13):
            sequence.append(directory/f'original-{i}.pdf')
            if i in insert:
                sequence.append(directory/f'miv-{insert[i]}.pdf')
        target = DEST/'Analisis_granular_con_MIV.pdf'
        scratch = DEST/'Analisis_granular_con_MIV.tmp.pdf'
        subprocess.run(['pdfunite',*map(str,sequence),str(scratch)],check=True)
        os.replace(scratch,target)


if __name__=='__main__':
    main()
