"""Postproceso de M.IV. Lee las salidas cerradas y escribe únicamente en M.IV."""
from collections import Counter, defaultdict
from datetime import datetime
import csv
import fcntl
import gzip
import json
import math
from pathlib import Path
import re
import sys
import time
from zoneinfo import ZoneInfo

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
from run_miv import BASE, DT, TG, plan, csv_in, dump_rows

sys.path.insert(0, str(BASE / 'temporal_miii'))
from analyze_miii import blind_frequency

OUT = HERE / 'resultados_miv'
BOGOTA = ZoneInfo('America/Bogota')
PAUSE = 50 * TG
COMMON = 1200


def save(name, rows):
    if not rows:
        return
    path = OUT / name
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.with_suffix('.tmp').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    path.with_suffix('.tmp').replace(path)


def get_record(folder):
    file = folder / 'run.json'
    return json.loads(file.read_text()) if file.is_file() else {}


def positions(path, every=1):
    if path.suffix != '.gz':
        yield [{k: float(x[k]) for k in ('x', 'y', 'radius')} for x in dump_rows(path)]
        return
    with gzip.open(path, 'rt') as stream:
        for frame, header in enumerate(stream):
            if header.strip() != 'ITEM: TIMESTEP':
                raise ValueError(f'Cabecera inesperada en {path}')
            stream.readline()
            stream.readline()
            count = int(stream.readline())
            for _ in range(4):
                stream.readline()
            fields = stream.readline().split()[2:]
            rows = [stream.readline().split() for _ in range(count)]
            if frame % every == 0:
                yield [{k: float(x[fields.index(k)]) for k in ('x', 'y', 'radius')} for x in rows]


def overlaps(folder, record):
    bottom = record['D_m'] / 2
    height = record['physical']['hopper_height_m']
    top = bottom + height * math.tan(math.pi / 6)
    segments = [(np.array([sign * bottom, 0]), np.array([sign * top, height])) for sign in (-1, 1)]
    files = [(folder / 'estados/asentado.dump', 1), (folder / 'dumps/final.dump', 1),
             (folder / 'dumps/granos.dump.gz', 1), (folder / 'datos/cuello_0p2ms.dump.gz', 25)]
    for path, every in files:
        if not path.exists():
            continue
        pair_max = wall_max = 0.
        count = 0
        for rows in positions(path, every):
            count += 1
            if not rows:
                continue
            xy = np.array([[row['x'], row['y']] for row in rows])
            radii = np.array([row['radius'] for row in rows])
            pairs = cKDTree(xy).query_pairs(2 * radii.max(), output_type='ndarray')
            if len(pairs):
                i, j = pairs.T
                distance = np.linalg.norm(xy[i] - xy[j], axis=1)
                ratio = (radii[i] + radii[j] - distance) / (2 * np.minimum(radii[i], radii[j]))
                pair_max = max(pair_max, float(ratio.max()))
            for start, stop in segments:
                delta = stop - start
                along = np.clip((xy - start) @ delta / (delta @ delta), 0, 1)
                distance = np.linalg.norm(xy - start - along[:, None] * delta, axis=1)
                wall_max = max(wall_max, float(((radii - distance) / (2 * radii)).max()))
        yield {'run_id': folder.name, 'archivo': path.name, 'cadencia_en_frames': every,
               'frames': count, 'par_max': pair_max, 'pared_max': wall_max}


def physical_metrics(folder, run):
    events = [x for x in csv_in(folder / 'datos/eventos_cruce.csv')
              if x['in_opening'] == 'True' and float(x['time_s']) >= -1e-8]
    downs = np.array([max(0., float(x['time_s'])) for x in events if x['direction'] == 'descendente'])
    first = np.array([max(0., float(x['time_s'])) for x in events
                      if x['direction'] == 'descendente' and x['first_crossing'] == 'True'])
    end = run['observed_time_s']
    n = run['N']
    starts = np.r_[0., downs]
    ends = np.r_[downs, end]
    terminal = run['termination_reason'] == 'HORIZON'
    complete = not terminal
    gaps = ends - starts
    pause_mask = gaps >= PAUSE
    pause_mask[-1] &= terminal
    event = bool(pause_mask.any())
    first_pause = float(starts[np.argmax(pause_mask)]) if event else end
    avalanche = int(np.searchsorted(first, first_pause + 1e-10, side='right'))
    flow = np.loadtxt(folder / 'datos/descarga.dat', ndmin=2)
    field = np.loadtxt(folder / 'datos/campo.dat', ndmin=2)
    target = run['bo'] * (np.cos(2*np.pi*run['f']*field[:, 0])**2 if run['f'] else 1)
    log = (folder / 'logs/lammps.log').read_text()
    settled = np.loadtxt(folder / 'datos/asentamiento.dat', ndmin=2)
    field_settings = re.search(r'^FIELD_ACTIVATED .* Bo_m=(\S+) theta_deg=(\S+)$', log, re.M)
    settings_match = bool(field_settings and
                          float(field_settings[1]) == run['bo'] and float(field_settings[2]) == run['theta'])
    solvers = set(re.findall(r'^Loop time of .* on (\d+) procs', log, re.M))
    one_thread = 'using 1 OpenMP thread(s) per MPI task' in log and solvers == {'1'}
    dt_match = bool(re.search(r'^timestep 5e-06$', log, re.M)) and run['dt_s'] == DT
    sampled_field_times = np.unique(np.round(field[:, 0], 10))
    field_expected = .0001 if run['f'] else .001
    max_field_step = float(np.diff(sampled_field_times).max()) if len(sampled_field_times)>1 else None
    production_finite = bool(np.isfinite(flow).all() and np.isfinite(settled).all())
    numeric_error = bool(re.search(r'^ERROR|^WARNING.*(?:Lost atoms|Non-numeric|NaN)', log, re.M|re.I))
    if np.any(flow[:, 4:6] < 0):
        production_finite = False
    det = json.loads((folder / 'datos/detector.json').read_text())
    dangerous = sum(int(x) for x in re.findall(r'^Dangerous builds = (\d+)', log, re.M))
    net = sum(1 if x['direction'] == 'descendente' else -1 for x in events)
    exposure_start = float(downs[0]) if len(downs) else end
    active = (flow[:, 0] >= exposure_start) & (flow[:, 0] <= first_pause) & (flow[:, 8] > 0)
    for lo, hi, duration in zip(starts, ends, gaps):
        if duration >= 10 * TG:
            active &= ~((flow[:, 0] > lo) & (flow[:, 0] < hi))
    energy = []
    for lower, upper in zip((0., .25, .5, .75), (.25, .5, .75, 1.)):
        load = flow[:, 2] / n
        select = active & (load > lower) & (load <= upper)
        if select.sum() >= 10:
            energy.append(dict(run_id=folder.name, N=n, condition=run['condition'], dd=run['dd'],
                               dist=run['dist'], poblacion_inf=lower, poblacion_sup=upper,
                               muestras=int(select.sum()), Kcuello_mgd=float(flow[select, 9].mean()),
                               Ktrans_J_por_presente=float(np.mean(flow[select, 4]/flow[select, 1])),
                               Krot_J_por_presente=float(np.mean(flow[select, 5]/flow[select, 1]))))
    exposures = []
    stop = avalanche
    time_index = max(0, np.searchsorted(flow[:, 0], first_pause + 1e-10, side='right')-1)
    end_load = flow[time_index, 2] / n
    # Exposure follows the measured population at each first descent, including recrossings.
    indices = np.clip(np.searchsorted(flow[:, 0], first[:stop], side='right')-1, 0, len(flow)-1)
    at_risk = flow[indices, 2] / n
    for lower, upper in zip((0., .25, .5, .75), (.25, .5, .75, 1.)):
        exposures.append(dict(run_id=folder.name, N=n, condition=run['condition'], dd=run['dd'],
                              dist=run['dist'], poblacion_inf=lower, poblacion_sup=upper,
                              primeros_en_riesgo=int(((at_risk>lower)&(at_risk<=upper)).sum()),
                              primera_pausa=int(event and lower < end_load <= upper)))
    metrics = dict(run_id=folder.name, etapa=run['stage'], N=n, dd=run['dd'], dist=run['dist'],
                   condition=run['condition'], seed=run['seed'], vaciado=complete,
                   bloqueo_al_corte=bool(terminal and pause_mask[-1]), primera_pausa=event, avalancha=avalanche,
                   censura='evento' if event else 'vaciado_competidor' if complete else 'horizonte',
                   tiempo_s=end, restantes=run['N_above_neck_at_stop'], poblacion_frac_primera_pausa=end_load if event else None,
                   down=len(downs), up=len(events)-len(downs), primeros=len(first), net=net,
                   error_balance=run['N_present_at_stop']+run['N_removed']-n,
                   error_cruces=net-(n-run['N_above_neck_at_stop']), saltos_frames=det['saltos_de_frames'],
                   cruces_fuera=det['anomalias_fuera'], max_desplazamiento_100us_m=det['cota_desplazamiento_muestreada_m'],
                   dangerous_builds=dangerous, error_Bo=float(np.max(np.abs(field[:,1]-target))),
                   campo_cadencia_s=max_field_step,
                   campo_cadencia_correcta=max_field_step is not None and
                   math.isclose(max_field_step, field_expected, abs_tol=1e-9),
                   campo_configuracion_correcta=settings_match, paso_correcto=dt_match,
                   monohilo=one_thread, datos_finitos=production_finite, error_numerico_log=numeric_error,
                   Kstar_asentado_final=float(settled[-1, 2]),
                   Kstar_asentado_max=float(settled[:, 2].max()),
                   K_J_max=float((flow[:, 4]+flow[:, 5]).max()),
                   flujo_activo=run['active_flux'], Kcuello_mgd=run['mean_neck_Kstar'])
    gap_rows = [dict(run_id=folder.name, N=n, dd=run['dd'], dist=run['dist'], condition=run['condition'],
                     inicio_s=float(lo), duracion_s=float(d), censurado=bool(i==len(gaps)-1 and terminal))
                for i,(lo,d) in enumerate(zip(starts,gaps)) if d>0 and (i<len(gaps)-1 or terminal)]
    frequency = None
    if run['stage'] == 'time':
        guess, _, _, _, _ = blind_frequency(downs, end)
        predicted, peak, score, spacing = guess if guess is not None else (None, None, None, None)
        hz = run['f']
        cycles = 2*hz*end
        phase = np.exp(4j*np.pi*hz*downs).mean() if hz and len(downs) else None
        frequency = dict(run_id=folder.name, condition=run['condition'], seed=run['seed'], f_Hz=hz,
                         estimada_Hz=predicted, pico_Hz=peak, razon_fondo=score, resolucion_Hz=spacing,
                         ciclos_Bo=cycles, elegible=guess is not None and (not hz or cycles>=3),
                         acierto=bool(predicted is not None and abs(2*(predicted-hz))<=spacing/2+1e-8)
                         if hz and cycles>=3 and spacing else None,
                         falso_positivo=predicted is not None if not hz and guess else None,
                         fase_media_rad=float(np.angle(phase)) if phase is not None else None,
                         concentracion_fase=float(abs(phase)) if phase is not None else None)
    return metrics, energy, exposures, gap_rows, frequency


def survival(observations, limit):
    """Product-limit net survival and cumulative incidence with depletion competing."""
    at_risk = len(observations)
    net_survival = overall = 1.
    incidence = depleted_incidence = restricted = previous = 0.
    counts = defaultdict(Counter)
    for value, outcome in observations:
        counts[value][outcome] += 1
    records = []
    for value, count in sorted(counts.items()):
        if value > limit:
            break
        restricted += (value-previous)*net_survival
        event, depleted, censored = count['evento'], count['vaciado_competidor'], count['horizonte']
        incidence += overall*event/at_risk
        depleted_incidence += overall*depleted/at_risk
        net_survival *= 1-event/at_risk
        overall *= 1-(event+depleted)/at_risk
        records.append(dict(x=value, en_riesgo=at_risk, eventos=event, vaciados=depleted, censuras=censored,
                            supervivencia_neta=net_survival, incidencia_pausa=incidence,
                            incidencia_vaciado=depleted_incidence))
        at_risk -= event+depleted+censored
        previous = value
    restricted += (limit-previous)*net_survival
    return records, restricted, incidence


def median(values):
    data = [x for x in values if x is not None]
    return float(np.median(data)) if data else None


def number(value, digits=3):
    return '—' if value is None else f'{value:.{digits}f}'


def analyze(final):
    OUT.mkdir(exist_ok=True)
    metrics, checks, energy, gaps, exposures, frequencies, inventory, archives = ([] for _ in range(8))
    cache_file = OUT / 'solapamientos.csv'
    cached = defaultdict(list)
    if cache_file.exists():
        for row in csv_in(cache_file):
            cached[row['run_id']].append(row)
    for expected in plan():
        ident = expected['run_id']
        folder = HERE / 'runs' / ident
        record = get_record(folder)
        status = record.get('status', 'QUEUED')
        error = record.get('error', '')
        if status in {'RUNNING','STARTED'} and final:
            status = 'INTERRUPTED'
        if status == 'BUDGET' or (status == 'FAILED' and error.startswith('TimeoutExpired:')):
            status = 'TECHNICAL_TIMEOUT'
        inventory.append(dict(run_id=ident, etapa=expected['stage'], estado=status, error=error))
        if status != 'VALID':
            continue
        metric, e, risk, g, f = physical_metrics(folder, record)
        metrics.append(metric)
        energy.extend(e)
        exposures.extend(risk)
        gaps.extend(g)
        if f is not None:
            frequencies.append(f)
        checks.extend(cached[ident] or overlaps(folder, record))
    for folder in sorted((HERE/'interrupted').iterdir()):
        if folder.is_dir():
            archives.append(dict(archivo=folder.name, run_id=get_record(folder).get('run_id', ''),
                                 estado='INTERRUPTED'))
    groups = defaultdict(list)
    for row in metrics:
        groups[(row['etapa'],row['N'],row['dd'],row['dist'],row['condition'])].append(row)
    curves, interval_curves, summary = [], [], []
    gap_groups = defaultdict(list)
    for g in gaps:
        gap_groups[(g['N'],g['dd'],g['dist'],g['condition'])].append(g)
    for (n, dd, dist, cond), rows in sorted(gap_groups.items()):
        km, _, _ = survival([(r['duracion_s'], 'horizonte' if r['censurado'] else 'evento') for r in rows],
                            max(r['duracion_s'] for r in rows))
        interval_curves.extend(dict(N=n, dd=dd, dist=dist, condition=cond, **r) for r in km)
    for (stage,n,dd,dist,cond), rows in sorted(groups.items()):
        key = dict(etapa=stage,N=n,dd=dd,dist=dist,condition=cond)
        obs = [(r['avalancha'],r['censura']) for r in rows]
        km, _, _ = survival(obs, max(r['avalancha'] for r in rows))
        curves.extend(dict(**key, **r) for r in km)
        limit = min(COMMON, max(r['avalancha'] for r in rows))
        _, rmst, incidence = survival(obs, limit)
        summary.append(dict(**key, n=len(rows), vaciados=sum(r['vaciado'] for r in rows),
                            pausas=sum(r['primera_pausa'] for r in rows),
                            bloqueos=sum(r['bloqueo_al_corte'] for r in rows), soporte_granos=limit,
                            media_restringida_granos=rmst, incidencia_primera_pausa=incidence,
                            flujo_activo_mediano=median(r['flujo_activo'] for r in rows),
                            energia_cuello_mediana=median(r['Kcuello_mgd'] for r in rows)))
    paired = []
    for stage in ('poly','stat','long','large'):
        blocks = defaultdict(dict)
        for r in metrics:
            if r['etapa']==stage:
                blocks[(r['seed'],r['N'],r['dd'])][(r['dist'],r['condition'])] = r
        for (seed,n,dd), pairs in sorted(blocks.items()):
            contrasts = [(('mono',c),('poly',c)) for c in ('C0','H25','H30')] if stage=='poly' else [
                (('mono','H25'),('mono','H30')), (('mono','V25'),('mono','V30')),
                (('mono','H25'),('mono','V25')), (('mono','H30'),('mono','V30'))]
            for a,b in contrasts:
                if a not in pairs or b not in pairs:
                    continue
                x,y = pairs[a],pairs[b]
                paired.append(dict(etapa=stage,seed=seed,N=n,dd=dd,referencia=' '.join(a),contraste=' '.join(b),
                                   pausa_ref=x['primera_pausa'],pausa_contraste=y['primera_pausa'],
                                   bloqueo_ref=x['bloqueo_al_corte'],bloqueo_contraste=y['bloqueo_al_corte'],
                                   delta_restantes=y['restantes']-x['restantes'],
                                   delta_flujo_activo=y['flujo_activo']-x['flujo_activo']
                                   if x['flujo_activo'] is not None and y['flujo_activo'] is not None else None))
    for name, rows in [('inventario.csv',inventory),('intentos_interrumpidos.csv',archives),
                       ('validacion_y_corridas.csv',metrics),('solapamientos.csv',checks),
                       ('energia_por_poblacion.csv',energy),('riesgo_por_poblacion.csv',exposures),
                       ('supervivencia_avalancha.csv',curves),('supervivencia_intervalos.csv',interval_curves),
                       ('contrastes_emparejados.csv',paired),('frecuencias.csv',frequencies),
                       ('condiciones.csv',summary)]:
        save(name,rows)
    report(final, inventory, archives, metrics, checks, summary, paired, frequencies, energy, exposures)


def report(final, inventory, archives, metrics, checks, summary, paired, frequencies, energy, exposures):
    count = Counter(x['estado'] for x in inventory)
    now = datetime.now(BOGOTA).strftime('%Y-%m-%d %H:%M:%S')
    budget = json.loads((HERE/'budget.json').read_text())
    deadline = datetime.fromtimestamp(budget['deadline_epoch'], BOGOTA).strftime('%H:%M:%S')
    lines = ['# IPT 2027 · Campaña M.IV', '',
             f'{"Informe de cierre" if final else "Informe de progreso"} · {now} (Bogotá). '
             f'Vencimiento original a las {deadline}.', '',
             '## Ejecución y control de calidad', '',
             f'De 128 realizaciones, {count["VALID"]} válidas, {count["QUEUED"]} en cola, '
             f'{count["RUNNING"]+count["STARTED"]} activas, {count["INTERRUPTED"]} interrumpidas, '
             f'{count["TECHNICAL_TIMEOUT"]} con vencimiento técnico, {count["FAILED"]} fallidas y '
             f'{count["ESCAPE"]} con escape superior. Hay {len(archives)} intentos archivados, '
             'contados por separado de las realizaciones.', '',
             'La reanudación conservó las seis salidas válidas y el presupuesto original. '
             'Se usa Python 3.12.14 del entorno ipt-mag con NumPy 2.5.3 y SciPy 1.18.1. '
             'La caché original y los antecedentes del proyecto respaldan la elección del entorno, '
             'aunque los registros M.IV no conservan la ruta exacta del intérprete anterior.', '']
    for stage in ('poly','long','stat','time','large'):
        states = Counter(x['estado'] for x in inventory if x['etapa']==stage)
        lines.append(f'- {stage} · '+', '.join(f'{n} {s}' for s,n in sorted(states.items())))
    lines += ['', 'El ejecutor verifica IDs, tipos, radios, masas, balance y el registro del campo. '
              'El posproceso vuelve a contar cruces y verifica el balance, los saltos de frames y la diferencia de Bo. '
              'La prueba de dos dipolos polidispersos de Bo 30 reprodujo la fuerza teórica con cierre cero. '
              'La comparación con campo registrado y el ensayo de fuerza son comprobaciones complementarias.', '']
    flagged = sum(bool(r['error_balance'] or r['error_cruces'] or r['dangerous_builds'] or
                       r['saltos_frames'] or r['cruces_fuera'] or r['error_Bo']>1e-8 or
                       r['error_numerico_log'] or not all(r[k] for k in
                       ('campo_cadencia_correcta','campo_configuracion_correcta','paso_correcto',
                        'monohilo','datos_finitos'))) for r in metrics)
    lines += [f'Corridas con incidencias en esas verificaciones o avisos de construcción de vecinos · {flagged}.']
    for group, selected in [('Polidispersas', {r['run_id'] for r in metrics if r['dist']=='poly'}),
                            ('Bo 25–30 y periódicas', {r['run_id'] for r in metrics if r['condition'] not in {'C0','H15'}})]:
        rows = [r for r in checks if r['run_id'] in selected]
        if rows:
            lines.append(f'{group} · máximo muestreado entre partículas {max(float(r["par_max"]) for r in rows):.3%}, '
                         f'contra pared inclinada {max(float(r["pared_max"]) for r in rows):.3%}.')
    lines += ['Se inspeccionan los estados asentado y final, los cuadros globales disponibles y el cuello a 5 ms. '
              'Los máximos muestreados dan cotas inferiores de los máximos instantáneos. '
              'La convergencia a un paso menor queda pendiente.','',
              '## Supervivencia y carga · láminas 04, 05 y 12','',
              'Un primer intervalo sin descenso de al menos 50 t_g cuenta como evento, incluida una espera inicial '
              'que alcance el umbral. Un intervalo aún abierto se censura a la derecha para el análisis de su duración. '
              'El agotamiento compite con la primera pausa. El horizonte con carga restante censura si no hubo pausa. '
              'La tabla de curvas incluye Kaplan–Meier neta y la incidencia acumulada con agotamiento competidor. '
              'La media restringida de cada condición usa como máximo 1.200 granos y declara su soporte efectivo. '
              'La supervivencia de intervalos es descriptiva y los intervalos de una corrida están correlacionados.', '',
              '| Etapa | N | D/d | Distribución | Campo | Válidas | Vaciados | Primera pausa | Bloqueo al corte |',
              '|---|---:|---:|---|---|---:|---:|---:|---:|']
    for r in summary:
        lines.append(f'| {r["etapa"]} | {r["N"]} | {r["dd"]} | {r["dist"]} | {r["condition"]} | {r["n"]} | '
                     f'{r["vaciados"]} | {r["pausas"]} | {r["bloqueos"]} |')
    sizes = sorted({r['N'] for r in metrics if r['dd']==6 and r['condition']=='H30' and r['dist']=='mono'})
    h30_rows = [r for r in metrics if r['N'] in sizes and r['dd']==6 and
                r['condition']=='H30' and r['dist']=='mono']
    support = min([COMMON] + [max(r['avalancha'] for r in h30_rows if r['N']==n) for n in sizes])
    for n in sizes:
        rows = [r for r in metrics if r['N']==n and r['dd']==6 and r['condition']=='H30' and r['dist']=='mono']
        obs = [(r['avalancha'],r['censura']) for r in rows]
        _, restricted, incidence = survival(obs, support)
        lines += ['', f'H30, D/d=6, N={n} · {sum(r["primera_pausa"] for r in rows)}/{len(rows)} '
                  f'alcanzaron una primera pausa de 50 t_g. Mediana de granos observados antes de la pausa o el corte '
                  f'{number(median(r["avalancha"] for r in rows),0)}. Con soporte común de {support} granos, '
                  f'la incidencia acumulada fue {incidence:.1%} y la media neta restringida {restricted:.0f} granos.']
    lines += ['', 'La altura de llenado cambia con N. La comparación a población relativa común y el contraste '
              'entre 1.200 y N granos ayudan a evaluar la saturación de la lámina 12. Un horizonte, una abertura '
              'o un agotamiento distintos limitan el contraste directo de proporciones.', '',
              '## Distribución, transición y orientación · láminas 05 y 07', '']
    contrasts = defaultdict(list)
    for p in paired:
        contrasts[(p['etapa'],p['dd'],p['referencia'],p['contraste'])].append(p)
    for (stage,dd,a,b), rows in sorted(contrasts.items()):
        if stage=='poly' or stage in {'stat','long','large'}:
            lines.append(f'- {stage}, D/d={dd}, {a} frente a {b} · {len(rows)} pares, '
                         f'{sum(p["pausa_ref"] for p in rows)} frente a {sum(p["pausa_contraste"] for p in rows)} '
                         f'primeras pausas y cambio mediano de caudal activo '
                         f'{number(median(p["delta_flujo_activo"] for p in rows),1)} granos/s. Diferencia mediana '
                         f'de población restante {number(median(p["delta_restantes"] for p in rows),0)} granos.')
    baseline = csv_in(HERE.parent/'analisis_20261210_final/uniforme_condiciones.csv')
    for field in ('H20','V20','H30','V30'):
        r = next(x for x in baseline if x['condition']==field)
        lines.append(f'- Referencia histórica {field} · {r["blocked_at_cut"]}/{r["valid"]} bloqueos al corte.')
    lines += ['', 'La referencia de Bo=20 proviene de la campaña anterior. La inferencia acerca de la transición '
              'depende de las réplicas de Bo=25 y Bo=30 por orientación y de la comparabilidad entre protocolos.', '',
              '## Frecuencia y fase · lámina 11', '']
    if frequencies:
        controls = [r for r in frequencies if r['f_Hz']==0 and r['elegible']]
        lines.append(f'H15 estático · {sum(r["falso_positivo"] for r in controls)}/{len(controls)} falsos positivos elegibles.')
        for hz in (1,5,25):
            rows = [r for r in frequencies if r['f_Hz']==hz]
            eligible = [r for r in rows if r['elegible']]
            lines.append(f'- {hz} Hz · {len(rows)} series, {len(eligible)} elegibles, '
                         f'{sum(bool(r["acierto"]) for r in eligible)} aciertos, '
                         f'{number(median(r["ciclos_Bo"] for r in rows),1)} ciclos de Bo medianos observados.')
    else:
        lines.append('Al corte todavía faltan realizaciones temporales válidas para evaluar el detector.')
    lines += ['', 'Se aplica el detector ciego archivado en M.III, con bins de 1 ms y evaluación en 2f. '
              'Se informa la exposición observada, sin completar el horizonte con ceros tras el vaciado. '
              'La fase media de cruces es descriptiva.','',
              '## Energía y población · lámina 12','',
              'Las tablas por corrida usan muestras activas antes de la primera pausa de 50 t_g y omiten esperas de '
              '10 t_g o más. Se estratifica por cuartos de población relativa. El riesgo se resume como primeras pausas '
              'y primeros descensos expuestos por estrato, con las corridas como unidades experimentales. '
              'La energía del cuello se expresa en unidades de mgd. Las energías globales de traslación y rotación '
              'se informan por partícula presente. Estas asociaciones son descriptivas, con posible confusión '
              'por campo, geometría y altura.', '']
    for n in sizes:
        for lo, hi in zip((0.,.25,.5,.75),(.25,.5,.75,1.)):
            rows = [r for r in energy if r['N']==n and r['dd']==6 and r['dist']=='mono' and
                    r['condition']=='H30' and r['poblacion_inf']==lo]
            risk = [r for r in exposures if r['N']==n and r['dd']==6 and r['dist']=='mono' and
                    r['condition']=='H30' and r['poblacion_inf']==lo]
            events = sum(r['primera_pausa'] for r in risk)
            exposed = sum(r['primeros_en_riesgo'] for r in risk)
            if rows or events or exposed:
                lines.append(f'- H30, N={n}, carga {lo:.0%}–{hi:.0%} · {events} primeras pausas, '
                             f'{exposed} primeros descensos expuestos, K del cuello mediana '
                             f'{number(median(r["Kcuello_mgd"] for r in rows))} mgd ({len(rows)} corridas).')
    lines += ['', '## Archivos', '',
              '- Inventario y archivos de intentos en `resultados_miv/`.',
              '- Curvas de supervivencia, incidencia, contrastes emparejados y validación numérica en la misma carpeta.',
              '- El protocolo y las ideas del modelo de trampas se conservan en `PLAN.md`.','']
    path = HERE / 'INFORME_MIV.md'
    path.with_suffix('.tmp').write_text('\n'.join(lines))
    path.with_suffix('.tmp').replace(path)


def locked():
    with (HERE/'runner.lock').open('r') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return True
        return False


if __name__ == '__main__':
    watch = '--vigilar' in sys.argv
    previous = None
    while True:
        active = locked()
        statuses = tuple(get_record(HERE/'runs'/r['run_id']).get('status') for r in plan())
        if statuses != previous or not active:
            analyze(final=not active)
            print(datetime.now(BOGOTA).isoformat(), Counter(statuses), 'activo:', active, flush=True)
            previous = statuses
        if not watch or not active:
            break
        time.sleep(45)
