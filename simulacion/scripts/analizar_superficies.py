#!/usr/bin/env python3
"""Diagnostica la referencia con superficies finitas; reutiliza el lector DEM."""
import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.stats import linregress
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from analizar_referencia import frames, overlap

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent / 'experimentos/scripts'))
from plots_style import apply_paper_style

BASE = ROOT / 'resultados' / 'referencia_2d_E50MPa'
OLD = ROOT / 'resultados' / 'referencia_2d'
D = 0.0005
G = 9.81
M = 7870 * math.pi * D**3 / 6
N0 = 1200


def segments(path):
    lines = path.read_text().split('Lines\n', 1)[1].strip().splitlines()
    return np.array([[float(x) for x in line.split()[3:7]] for line in lines])


def wall_overlap(p, walls):
    xy = np.column_stack((p['x'], p['y']))
    all_contacts = []
    for x1, y1, x2, y2 in walls:
        start = np.array([x1, y1])
        direction = np.array([x2-x1, y2-y1])
        u = np.clip((xy-start) @ direction / np.dot(direction, direction), 0, 1)
        closest = start + u[:, None]*direction
        delta = p['radius'] - np.linalg.norm(xy-closest, axis=1)
        all_contacts.extend((delta[delta > 0] / D).tolist())
    return np.asarray(all_contacts)


def unique_times(a):
    _, indices = np.unique(a[::-1, 0], return_index=True)
    return a[np.sort(len(a)-1-indices)]


def stats(a):
    if not len(a):
        return [float('nan')]*4
    return [a.mean(), *np.percentile(a, [95, 99]), a.max()]


def main():
    apply_paper_style()
    matplotlib.rcParams['font.serif'] = ['DejaVu Serif']
    settle = unique_times(np.loadtxt(BASE/'datos/asentamiento.dat', comments='#', ndmin=2))
    flow = unique_times(np.loadtxt(BASE/'datos/descarga.dat', comments='#', ndmin=2))
    oldflow = unique_times(np.loadtxt(OLD/'dt_5e-7/datos/descarga.dat', comments='#', ndmin=2))
    wall = segments(BASE/'geometria/tolva.line')
    opened = settle[-1, 0]
    masks = (flow[:, 2] <= .85*N0) & (flow[:, 2] >= .30*N0)
    x, y = flow[masks, 0], N0-flow[masks, 2]
    fit = linregress(x, y)
    mid = (x[0]+x[-1])/2
    halves = [linregress(x[sel], y[sel]).slope for sel in (x <= mid, x >= mid)]
    residual = y - (fit.intercept+fit.slope*x)
    np.savetxt(BASE/'datos/ajuste.csv', np.column_stack((x,y,residual)), delimiter=',', header='t_s,N_neto,residuo', comments='')
    samples = {'settle_grain': [], 'settle_wall': [], 'flow_grain': [], 'flow_wall': []}
    max_z = max_vz = 0.0
    escaped = 0
    first = None
    for index, (step, p) in enumerate(frames(BASE/'dumps/granos.dump')):
        if first is None:
            first = p
        if index % 5:
            continue
        phase = 'settle' if step*2e-7 <= opened else 'flow'
        gg, _ = overlap(p)
        samples[phase+'_grain'].extend(gg)
        samples[phase+'_wall'].extend(wall_overlap(p, wall))
        max_z = max(max_z, np.max(np.abs(p['z'])))
        max_vz = max(max_vz, np.max(np.abs(p['vz'])))
        yv, xv = p['y'], p['x']
        valid = (yv >= 0) & (yv <= .030)
        escaped += int(np.sum(valid & (np.abs(xv) > .0025 + yv*math.tan(math.pi/6))))
    arrays = {k: np.asarray(v) for k,v in samples.items()}
    np.savez_compressed(BASE/'datos/solapamientos_muestras.npz', **arrays)
    initial_gg, _ = overlap(first)
    initial_wall = wall_overlap(first, wall)
    before = np.load(OLD/'solapamientos_muestras.npz')
    old_grain = before['dt_5e-7__descarga__grano-grano']
    old_wall = before['dt_5e-7__descarga__grano-pared']
    results = {
        'asentamiento_s': opened, 'altura_inicial_m': settle[0,5],
        'altura_final_m': settle[-1,5], 'N_inicial': len(first['id']),
        'ids_iniciales_unicos': len(set(first['id'])),
        'masa_inicial_kg': first['mass'].sum(),
        'inicial_solapamientos_granos': len(initial_gg),
        'inicial_solapamientos_pared': len(initial_wall),
        'max_z_m': max_z, 'max_vz_m_s': max_vz,
        'centros_fuera_tolva_muestras': escaped,
        'error_balance_max_granos': np.max(np.abs(N0-flow[:,1]-flow[:,3])),
        'tiempo_descarga_ultimo_s': flow[-1,0], 'N_sobre_ultimo': flow[-1,2],
        'intervalo_ajuste_s': f'{x[0]:.8g} {x[-1]:.8g}',
        'N_ajuste': len(x), 'Q_n_granos_s': fit.slope,
        'Q_n_error_ols': fit.stderr, 'Q_m_kg_s': M*fit.slope,
        'Q_adimensional': fit.slope*math.sqrt(D/G),
        'Q_mitades_granos_s': ' '.join(map(str, halves)),
        'r2': fit.rvalue**2, 'residuo_rms_granos': np.sqrt(np.mean(residual**2)),
    }
    for key, array in arrays.items():
        results[key+'_mean_p95_p99_max'] = ' '.join(f'{v:.9g}' for v in stats(array))
    with (BASE/'resumen.csv').open('w', newline='') as f:
        w=csv.writer(f); w.writerow(['metrica','valor']); w.writerows(results.items())
    print('\n'.join(f'{k}: {v}' for k,v in results.items()))
    out=BASE/'figuras'
    fig,ax=plt.subplots(figsize=(7,4)); ax.plot(settle[:,0],settle[:,2]); ax.axhline(1e-4,color='r',ls='--',label='umbral'); ax.axvline(opened,color='k',ls=':',label='apertura'); ax.set(xlabel='Tiempo [s]',ylabel=r'$K^*$',yscale='log'); ax.legend(); fig.tight_layout(); fig.savefig(out/'asentamiento.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4)); ax.plot(oldflow[:,0],N0-oldflow[:,2],label='5 MPa, paredes discretas'); ax.plot(flow[:,0],N0-flow[:,2],label='50 MPa, paredes continuas'); ax.axvline(0,color='k',ls=':'); ax.set(xlabel='Tiempo desde apertura [s]',ylabel='Balance neto [granos]'); ax.legend(); fig.tight_layout(); fig.savefig(out/'balance_comparacion.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4))
    for data,label in ((oldflow,'5 MPa / discreta'),(flow,'50 MPa / continua')):
        width=round(.01/np.median(np.diff(data[:,0])))
        t=(data[width:,0]+data[:-width,0])/2
        q=(data[:-width,2]-data[width:,2])/(data[width:,0]-data[:-width,0])
        ax.plot(t,q,label=label)
        filename='caudal_5MPa.csv' if '5 MPa' in label else 'caudal_50MPa.csv'
        np.savetxt(BASE/'datos'/filename,np.column_stack((t,q)),delimiter=',',header='t_s,Q_neto_ventana_10ms_granos_s',comments='')
    ax.set(xlabel='Tiempo desde apertura [s]',ylabel='Caudal neto [granos/s]'); ax.legend(); fig.tight_layout(); fig.savefig(out/'caudal_comparacion.png',dpi=180); plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10,4));
    for ax,old,new,title in [(axs[0],old_grain,arrays['flow_grain'],'Grano–grano'),(axs[1],old_wall,arrays['flow_wall'],'Grano–pared')]:
        bins=np.linspace(0,max(np.percentile(old,99.9),np.percentile(new,99.9)),70); ax.hist(old,bins=bins,density=True,histtype='step',label='5 MPa / discreta'); ax.hist(new,bins=bins,density=True,histtype='step',label='50 MPa / continua'); ax.set(xlabel=r'$\delta/d$',ylabel='Densidad',title=title); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out/'solapamientos_comparacion.png',dpi=180); plt.close(fig)
    fig,axs=plt.subplots(2,1,sharex=True,figsize=(7,6)); axs[0].plot(x,y,label='datos'); axs[0].plot(x,fit.intercept+fit.slope*x,'--',label='ajuste'); axs[0].legend(); axs[0].set_ylabel('Balance neto [granos]'); axs[1].plot(x,residual); axs[1].set(xlabel='Tiempo desde apertura [s]',ylabel='Residuo [granos]'); fig.tight_layout(); fig.savefig(out/'ajuste_residuos.png',dpi=180); plt.close(fig)


if __name__ == '__main__':
    main()
