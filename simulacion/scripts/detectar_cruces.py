#!/usr/bin/env python3
"""Detecta cruces interpolados en dumps localizados, sin alterar la dinámica."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / 'resultados' / 'paso3_cruces'
DT = 2e-7
OPENING = 0.005


def frames(path):
    """Lee frames incluso si la región está vacía."""
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as f:
        while True:
            header = f.readline()
            if not header:
                return
            if header.strip() != 'ITEM: TIMESTEP':
                raise ValueError(f'Encabezado inesperado en {path}: {header}')
            step = int(f.readline())
            if f.readline().strip() != 'ITEM: NUMBER OF ATOMS':
                raise ValueError('Falta cantidad de átomos')
            n = int(f.readline())
            for _ in range(4):
                f.readline()
            fields = f.readline().split()[2:]
            if fields != ['id', 'x', 'y', 'vx', 'vy']:
                raise ValueError(f'Columnas inesperadas: {fields}')
            frame = {}
            for _ in range(n):
                row = f.readline().split()
                particle_id = int(row[0])
                if particle_id in frame:
                    raise ValueError('ID repetido en el mismo frame')
                frame[particle_id] = np.array([float(v) for v in row[1:]])
            yield step, frame


def detect(path, t0, every, subsample=1):
    previous = {}
    previous_step = None
    events = []
    frames_count = missing_steps = 0
    vmax = 0.0
    for step, current in frames(path):
        if step % (every*subsample):
            continue
        if step == previous_step:
            continue
        if previous_step is not None and step - previous_step != every*subsample:
            missing_steps += 1
        frames_count += 1
        for ident, values in current.items():
            vmax = max(vmax, abs(values[3]))
            if ident not in previous or step-previous_step != every*subsample:
                continue
            before = previous[ident]
            y0, y1 = before[1], values[1]
            if y0 > 0 and y1 <= 0:
                direction = 'descendente'
            elif y0 <= 0 and y1 > 0:
                direction = 'ascendente'
            else:
                continue
            alpha = y0 / (y0-y1)
            crossing = before + alpha*(values-before)
            events.append({'time_s': (previous_step+alpha*(step-previous_step))*DT-t0,
                           'particle_id': ident, 'direction': direction,
                           'x_cross_m': float(crossing[0]), 'vx_m_s': float(crossing[2]),
                           'vy_m_s': float(crossing[3]), 'in_opening': bool(abs(crossing[0]) <= OPENING/2)})
        previous_step, previous = step, current
    events.sort(key=lambda e: (e['time_s'], e['particle_id'], e['direction']))
    seen = set()
    for number, e in enumerate(events, 1):
        first = e['direction'] == 'descendente' and e['in_opening'] and e['particle_id'] not in seen
        if first:
            seen.add(e['particle_id'])
        e['event_id'] = number
        e['first_crossing'] = first
    return events, {'frames': frames_count, 'saltos_de_frames': missing_steps,
                    'max_abs_vy_m_s': vmax, 'paso_muestreo_s': every*subsample*DT,
                    'cota_desplazamiento_muestreada_m': vmax*every*subsample*DT}


def write_csv(path, rows, columns):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)


def validate(folder, t0):
    start = time.perf_counter()
    fine, mf = detect(folder/'datos/franja_1us_prueba.dump', t0, 5)
    low, ml = detect(folder/'datos/franja_1us_prueba.dump', t0, 5, 10)
    actual, ma = detect(folder/'datos/franja_10us.dump', t0, 50)
    def keys(events):
        counts = {}
        result = {}
        for e in events:
            key = (e['particle_id'], e['direction'])
            counts[key] = counts.get(key, 0)+1
            result[(*key, counts[key])] = e
        return result
    a, b, direct = keys(fine), keys(low), keys(actual)
    shared = a.keys() & b.keys()
    errors = [abs(a[k]['time_s']-b[k]['time_s']) for k in shared]
    direct_errors = [abs(direct[k]['time_s']-b[k]['time_s']) for k in direct.keys() & b.keys()]
    comparison = {'alta_eventos': len(fine), 'baja_eventos': len(low),
                  'alta_sin_baja': len(a.keys()-b.keys()),
                  'baja_sin_alta': len(b.keys()-a.keys()),
                  'alta_descendentes': sum(e['direction']=='descendente' for e in fine),
                  'alta_ascendentes': sum(e['direction']=='ascendente' for e in fine),
                  'baja_descendentes': sum(e['direction']=='descendente' for e in low),
                  'baja_ascendentes': sum(e['direction']=='ascendente' for e in low),
                  'error_tiempo_max_s': max(errors, default=0),
                  'error_tiempo_medio_s': float(np.mean(errors)) if errors else None,
                  'ids_descendentes_faltantes': sorted({k[0] for k in a.keys()-b.keys() if k[1]=='descendente'}),
                  'dump_10us_eventos': len(actual),
                  'coincidencia_dump_10us': bool(direct.keys() == b.keys() and max(direct_errors, default=0) < 1e-12),
                  'error_directo_10us_max_s': float(max(direct_errors, default=0)),
                  'bytes_1us': (folder/'datos/franja_1us_prueba.dump').stat().st_size,
                  'bytes_10us': (folder/'datos/franja_10us.dump').stat().st_size,
                  'alta': mf, 'baja': ml, 'directa': ma,
                  'tiempo_procesamiento_s': time.perf_counter()-start}
    (folder/'datos/validacion_detector.json').write_text(json.dumps(comparison, indent=2))
    print(json.dumps(comparison, indent=2))
    return comparison


def main():
    global DT, OPENING
    parser = argparse.ArgumentParser()
    parser.add_argument('--validacion', action='store_true')
    parser.add_argument('--carpeta', type=Path, default=ROOT, help='Directorio de resultados de la corrida')
    parser.add_argument('--dt', type=float, help='Paso de integración en segundos (por defecto, run.json)')
    parser.add_argument('--D', type=float, help='Ancho geométrico del orificio en metros (por defecto, run.json)')
    parser.add_argument('--pasos-registro', type=int, help='Pasos entre frames (por defecto, run.json)')
    args = parser.parse_args()
    folder = args.carpeta/'validacion' if args.validacion else args.carpeta
    run_path = folder/'run.json'
    run = json.loads(run_path.read_text()) if run_path.is_file() else {}
    dt = args.dt if args.dt is not None else float(run.get('dt_s', DT))
    opening = args.D if args.D is not None else float(run.get('D_m', OPENING))
    if not math.isfinite(dt) or not math.isfinite(opening) or dt <= 0 or opening <= 0:
        parser.error('dt y D deben ser positivos y finitos')
    every = args.pasos_registro
    if every is None:
        interval = run.get('crossing_interval_s')
        every = round(float(interval)/dt) if interval is not None else 50
    if every <= 0:
        parser.error('pasos-registro debe ser positivo')
    DT, OPENING = dt, opening
    settle = np.loadtxt(folder/'datos/asentamiento.dat', comments='#', ndmin=2)
    t0 = float(settle[-1, 0])
    if args.validacion:
        check = validate(folder, t0)
        if (check['alta_eventos'] == 0 or check['alta_sin_baja'] or
                check['baja_sin_alta'] or not check['coincidencia_dump_10us'] or
                check['error_tiempo_max_s'] > 1e-6 or
                check['alta']['saltos_de_frames'] or check['baja']['saltos_de_frames']):
            raise SystemExit('Validación temporal no superada; no iniciar la corrida completa')
        return
    start = time.perf_counter()
    path = folder/'datos/franja_10us.dump'
    if not path.exists():
        path = folder/'datos/franja_10us.dump.gz'
    events, metadata = detect(path, t0, every)
    columns = ['event_id','time_s','particle_id','direction','first_crossing','x_cross_m','vx_m_s','vy_m_s','in_opening']
    write_csv(folder/'datos/eventos_cruce.csv', events, columns)
    first = [e for e in events if e['first_crossing']]
    write_csv(folder/'datos/primeros_cruces.csv', first, columns)
    metadata.update({'apertura_s': t0, 'eventos': len(events), 'primeros': len(first),
                     'descendentes': sum(e['direction']=='descendente' and e['in_opening'] for e in events),
                     'ascendentes': sum(e['direction']=='ascendente' and e['in_opening'] for e in events),
                     'anomalias_fuera': sum(not e['in_opening'] for e in events),
                     'tiempo_procesamiento_s': time.perf_counter()-start})
    (folder/'datos/detector.json').write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata, indent=2))


if __name__ == '__main__':
    main()
