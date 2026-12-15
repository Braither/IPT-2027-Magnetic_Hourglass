#!/usr/bin/env python3
"""Instrumentos independientes de cruces y caudal; unidades SI.

Los frames son (paso, {id: (x,y,vx,vy)}); no se presupone que el centro
deba estar a un radio de los extremos del orificio: las paredes inclinadas
pueden permitir solapamiento elástico. Se informa la geometría sin filtrar.
"""
from __future__ import annotations

import math


def detectar(frames, dt, apertura, ancho, marcas=None, diametro=None, pasos_registro=None):
    """Eventos interpolados, tiempo absoluto y relativo; no inventa trayectorias."""
    if dt <= 0 or ancho <= 0 or (diametro is not None and diametro <= 0):
        raise ValueError('dt, ancho y diámetro deben ser positivos')
    if pasos_registro is not None and pasos_registro <= 0:
        raise ValueError('pasos_registro debe ser positivo')
    prev_step, prev, seen, counts, events = None, {}, set(), {}, []
    for step, current in frames:
        if prev_step is not None and step <= prev_step:
            raise ValueError('Los pasos deben ser estrictamente crecientes')
        if prev_step is not None and pasos_registro is not None and step-prev_step != pasos_registro:
            raise ValueError(f'Frame ausente: diferencia {step-prev_step}, esperada {pasos_registro}')
        if prev_step is not None:
            for ident in current.keys() & prev.keys():
                a, b = prev[ident], current[ident]
                if a[1] > 0 >= b[1]:
                    direction = 'descendente'
                elif a[1] <= 0 < b[1]:
                    direction = 'ascendente'
                else:
                    continue
                u = a[1] / (a[1] - b[1])
                x, _, vx, vy = (v + u*(w-v) for v, w in zip(a, b))
                step_cross = prev_step + u*(step-prev_step)
                inside = abs(x) <= ancho/2
                # Esta bandera es solo una aproximación para bordes verticales.
                clearance = None if diametro is None else abs(x) <= (ancho-diametro)/2
                first = direction == 'descendente' and inside and ident not in seen
                if first:
                    seen.add(ident)
                events.append(dict(particle_id=ident, magnetic_mark=(marcas or {}).get(ident),
                    step_cross=step_cross, time_absolute_s=step_cross*dt,
                    time_s=step_cross*dt-apertura, x_cross_m=x, vx_m_s=vx, vy_m_s=vy,
                    direction=direction, first_crossing=first, in_opening=inside,
                    vertical_edge_clearance=clearance, previous_crossings=counts.get(ident, 0)))
                counts[ident] = counts.get(ident, 0) + 1
        prev_step, prev = step, current
    events.sort(key=lambda e: (e['time_s'], e['particle_id']))
    return events


def cinemática(events, start, end):
    """Primeros descensos en [start,end); los ceros se reportan, no se descartan."""
    if end <= start:
        raise ValueError('ventana inválida')
    chosen = [e for e in events if e['first_crossing'] and start <= e['time_s'] < end]
    speeds = [abs(e['vy_m_s']) for e in chosen]
    q = len(chosen)/(end-start)
    zero = sum(v == 0 for v in speeds)
    if not speeds:
        return dict(n=len(speeds), Q_count=q, v_h=None, lambda_eff=None,
                    rms_vertical=None, rms_total=None, zero_vy=zero)
    rms_vertical = math.sqrt(sum(v*v for v in speeds)/len(speeds))
    rms_total = math.sqrt(sum(e['vx_m_s']**2+e['vy_m_s']**2 for e in chosen)/len(speeds))
    if zero:
        return dict(n=len(speeds), Q_count=q, v_h=None, lambda_eff=None,
                    rms_vertical=rms_vertical, rms_total=rms_total, zero_vy=zero)
    inv = sum(1/v for v in speeds)
    return dict(n=len(speeds), Q_count=q, v_h=len(speeds)/inv,
        lambda_eff=inv/(end-start), rms_vertical=rms_vertical, rms_total=rms_total, zero_vy=0)


def caudal(times, t, width, causal=False, kernel=False):
    """Ventana centrada/causal o kernel gaussiano; sin corrección de borde."""
    if width <= 0:
        raise ValueError('ancho debe ser positivo')
    if kernel:
        return sum(math.exp(-0.5*((t-x)/width)**2) * (2 if causal else 1)
                   for x in times if not causal or x <= t)/(width*math.sqrt(2*math.pi))
    lo, hi = (t-width, t) if causal else (t-width/2, t+width/2)
    return sum(lo <= x < hi for x in times)/width


def intervalos(times):
    times = sorted(times)
    return [(a, b, b-a) for a, b in zip(times, times[1:])]
