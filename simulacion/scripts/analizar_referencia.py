#!/usr/bin/env python3
"""Analisis reproducible de la referencia; sin identificar cruces por ID."""
from pathlib import Path
import csv
import math
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import linregress
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent / "experimentos/scripts"))
from plots_style import apply_paper_style

BASE = ROOT / "resultados" / "referencia_2d"
D = 0.0005
G = 9.81
M = 7870 * np.pi * D**3 / 6
N0 = 1200


def frames(path):
    with path.open() as f:
        while f.readline():
            step = int(f.readline())
            f.readline()
            n = int(f.readline())
            for _ in range(4):
                f.readline()
            columns = f.readline().split()[2:]
            data = np.array([[float(v) for v in f.readline().split()] for _ in range(n)])
            yield step, {name: data[:, i] for i, name in enumerate(columns)}


def overlap(particles, walls=None):
    xy = np.column_stack((particles['x'], particles['y']))
    radius = particles['radius']
    tree = cKDTree(xy)
    pairs = tree.query_pairs(2 * radius.max(), output_type='ndarray')
    if len(pairs):
        dist = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
        delta = radius[pairs[:, 0]] + radius[pairs[:, 1]] - dist
        gg = delta[delta > 0] / D
    else:
        gg = np.array([])
    gw = np.array([])
    if walls is not None:
        wxy = np.column_stack((walls['x'], walls['y']))
        wtree = cKDTree(wxy)
        neighbours = tree.query_ball_tree(wtree, radius.max() + walls['radius'].max())
        vals = []
        for i, near in enumerate(neighbours):
            for j in near:
                gap = radius[i] + walls['radius'][j] - np.linalg.norm(xy[i] - wxy[j])
                if gap > 0:
                    vals.append(gap / D)
        gw = np.asarray(vals)
    return gg, gw


def main():
    apply_paper_style()
    matplotlib.rcParams['font.serif'] = ['DejaVu Serif']
    figdir = BASE / 'figuras'
    figdir.mkdir(exist_ok=True)
    runs = {}
    for tag in ('dt_1e-6', 'dt_5e-7'):
        folder = BASE / tag
        settle = np.loadtxt(folder / 'datos' / 'asentamiento.dat', comments='#', ndmin=2)
        flow = np.loadtxt(folder / 'datos' / 'descarga.dat', comments='#', ndmin=2)
        # LAMMPS repite la muestra inicial al entrar en cada bloque `run`.
        # Conservar la ultima, que incorpora las eliminaciones del colector.
        _, reverse_indices = np.unique(flow[::-1, 0], return_index=True)
        flow = flow[np.sort(len(flow)-1-reverse_indices)]
        runs[tag] = (settle, flow)
    tstart = max(float(x[1][0, 0]) for x in runs.values())
    tend = min(float(x[1][-1, 0]) for x in runs.values())
    # Ventana reproducible basada en la fraccion descargada de ambas corridas.
    candidates = []
    for settle, f in runs.values():
        mask = (f[:, 0] >= tstart) & (f[:, 0] <= tend) & (f[:, 2] <= .85*N0) & (f[:, 2] >= .30*N0)
        if mask.sum() >= 5:
            candidates.append((f[mask, 0][0], f[mask, 0][-1]))
    if len(candidates) != 2:
        raise RuntimeError('No existe una ventana colectiva comparable; no se ajusta el caudal')
    lo = max(x[0] for x in candidates)
    hi = min(x[1] for x in candidates)
    if hi <= lo:
        raise RuntimeError('Las ventanas de flujo no se superponen')
    summaries = []
    residual_fig, axs = plt.subplots(2, 1, sharex=True, figsize=(7, 6))
    comparison, axcomp = plt.subplots(figsize=(7, 4))
    overlaps = {}
    qvalues = {}
    for tag, (settle, f) in runs.items():
        mask = (f[:, 0] >= lo) & (f[:, 0] <= hi)
        x, y = f[mask, 0], N0-f[mask, 2]
        fit = linregress(x, y)
        qvalues[tag] = fit.slope
        residual = y-(fit.slope*x+fit.intercept)
        np.savetxt(BASE/tag/'datos'/'ajuste_residuos.csv', np.column_stack((x,y,residual)), delimiter=',', header='t_s,N_net,residuo_granos', comments='')
        axs[0].plot(x, y, label=tag)
        axs[0].plot(x, fit.slope*x+fit.intercept, '--')
        axs[1].plot(x, residual, label=tag)
        axcomp.plot(f[:, 0], N0-f[:, 2], label=tag)
        wall = next(frames(folder_for(tag)/'dumps'/'paredes.dump'))[1]
        opens = settle[-1, 0]
        phase = {'asentamiento': [[], []], 'descarga': [[], []]}
        initial = None
        max_z = 0.0
        max_vz = 0.0
        for idx, (step, p) in enumerate(frames(folder_for(tag)/'dumps'/'granos.dump')):
            if idx == 0:
                initial = p
            max_z = max(max_z, np.max(np.abs(p['z'])))
            max_vz = max(max_vz, np.max(np.abs(p['vz'])))
            if idx % 5:
                continue
            time = step * (1e-6 if tag == 'dt_1e-6' else 5e-7)
            key = 'asentamiento' if time <= opens else 'descarga'
            gg, gw = overlap(p, wall)
            phase[key][0].extend(gg)
            phase[key][1].extend(gw)
        if initial is None or len(set(initial['id'])) != N0:
            raise RuntimeError(f'IDs iniciales invalidos en {tag}')
        initial_gg, initial_gw = overlap(initial, wall)
        outside = np.sum(np.abs(initial['x']) > .0025 + initial['y']*math.tan(math.pi/6) - D/(2*math.cos(math.pi/6)))
        for phase_name, (gg, gw) in phase.items():
            for kind, values in [('grano-grano', gg), ('grano-pared', gw)]:
                arr = np.asarray(values)
                overlaps[(tag, phase_name, kind)] = arr
                if len(arr):
                    summaries.append(dict(corrida=tag,metrica=f'{phase_name}_{kind}_delta_mean_p95_p99_max',valor=' '.join(f'{v:.9g}' for v in [arr.mean(),*np.percentile(arr,[95,99]),arr.max()]),unidad='delta/d'))
        values = {'t_asentamiento_s':settle[-1,0], 'Q_granos_s':fit.slope, 'error_OLS_granos_s':fit.stderr, 'Q_m_kg_s':M*fit.slope, 'Q_adimensional':fit.slope*math.sqrt(D/G), 'R2':fit.rvalue**2, 'N_ajuste':len(x), 't_inicio_ajuste_s':lo, 't_fin_ajuste_s':hi, 'residuo_rms_granos':np.sqrt(np.mean(residual**2)), 'balance_max_granos':np.max(np.abs(N0-f[:,1]-f[:,3])), 'inicial_solapamientos_grano_grano':len(initial_gg), 'inicial_solapamientos_grano_pared':len(initial_gw), 'inicial_fuera_limite_centro':outside, 'altura_inicial_m':settle[0,5], 'altura_asentada_m':settle[-1,5]}
        values.update({'max_abs_z_m': max_z, 'max_abs_vz_m_s': max_vz,
                       'masa_inicial_kg': initial['mass'].sum(),
                       'velocidad_inicial_max_m_s': np.max(np.hypot(initial['vx'], initial['vy'])),
                       'omega_inicial_max_rad_s': np.max(np.abs(initial['omegaz']))})
        # Caudal en ventanas de 10 ms: diagnostico, no conteo de primeros cruces.
        width = max(1, round(0.01 / np.median(np.diff(f[:,0]))))
        local_t = (f[width:,0] + f[:-width,0])/2
        local_q = (f[:-width,2] - f[width:,2]) / (f[width:,0] - f[:-width,0])
        np.savetxt(BASE/tag/'datos'/'caudal_ventana.csv', np.column_stack((local_t,local_q)), delimiter=',', header='t_s,Q_neto_granos_s', comments='')
        fig, ax=plt.subplots(figsize=(7,4)); ax.plot(local_t,local_q); ax.axvspan(lo,hi,color='0.8',alpha=.5,label='ventana del ajuste'); ax.set(xlabel='Tiempo desde apertura [s]',ylabel='Caudal neto [granos/s]'); ax.legend(); fig.tight_layout(); fig.savefig(figdir/f'caudal_{tag}.png',dpi=180); plt.close(fig)
        summaries.extend(dict(corrida=tag,metrica=k,valor=v,unidad='') for k,v in values.items())
        print(tag, values)
        for name,col,ylabel in [('energia',2,r'$K^*$'),('altura',5,'Altura máxima [m]')]:
            fig, ax=plt.subplots(figsize=(7,4)); ax.plot(settle[:,0],settle[:,col]); ax.axvline(opens,color='k',ls='--',label='apertura'); ax.set(xlabel='Tiempo [s]',ylabel=ylabel); ax.legend(); fig.tight_layout(); fig.savefig(figdir/f'{name}_{tag}.png',dpi=180); plt.close(fig)
        fig, ax=plt.subplots(figsize=(7,4)); ax.plot(f[:,0],f[:,2]); ax.axvline(0,color='k',ls='--',label='apertura'); ax.set(xlabel='Tiempo desde apertura [s]',ylabel='Granos sobre el cuello'); ax.legend(); fig.tight_layout(); fig.savefig(figdir/f'restantes_{tag}.png',dpi=180); plt.close(fig)
    axs[0].set_ylabel('Balance neto [granos]'); axs[0].legend(); axs[1].set(xlabel='Tiempo desde apertura [s]',ylabel='Residuo [granos]'); residual_fig.tight_layout(); residual_fig.savefig(figdir/'ajuste_residuos.png',dpi=180)
    axcomp.set(xlabel='Tiempo desde apertura [s]',ylabel='Balance neto [granos]'); axcomp.axvline(0,color='k',ls='--'); axcomp.legend(); comparison.tight_layout(); comparison.savefig(figdir/'comparacion_balance.png',dpi=180)
    fig, ax=plt.subplots(figsize=(7,4))
    np.savez_compressed(BASE/'solapamientos_muestras.npz', **{'__'.join(k): v for k,v in overlaps.items()})
    for key, a in overlaps.items():
        if len(a) and key[2] == 'grano-grano':
            ax.hist(a,bins=80,histtype='step',density=True,label=' / '.join(key))
    ax.set(xlabel=r'Solapamiento relativo $\delta/d$',ylabel='Densidad'); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(figdir/'solapamientos.png',dpi=180)
    with (BASE/'resumen.csv').open('w',newline='') as f:
        summaries.append(dict(corrida='comparacion',metrica='epsilon_Q',valor=abs(qvalues['dt_1e-6']-qvalues['dt_5e-7'])/abs(qvalues['dt_5e-7']),unidad=''))
        w=csv.DictWriter(f,fieldnames=['corrida','metrica','valor','unidad']); w.writeheader(); w.writerows(summaries)


def folder_for(tag):
    return BASE / tag


if __name__ == '__main__':
    main()
