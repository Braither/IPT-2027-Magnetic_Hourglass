#!/usr/bin/env python3
"""Genera segmentos GRANSURF y una malla visual OBJ a escala SI."""
import argparse
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--D', type=float, default=0.005)
    parser.add_argument('--H', type=float, default=0.030)
    parser.add_argument('--angulo', type=float, default=30.0)
    parser.add_argument('--salida', type=Path, required=True)
    args = parser.parse_args()
    if args.D <= 0 or args.H <= 0 or not 0 < args.angulo < 90:
        parser.error('D y H deben ser positivos; el ángulo debe estar entre 0 y 90 grados')
    args.salida.mkdir(parents=True, exist_ok=True)
    r = args.D / 2
    outer = r + args.H * math.tan(math.radians(args.angulo))
    # Izquierda: extremo superior -> inferior; derecha: inferior -> superior.
    vertices = [(-outer, args.H), (-r, 0.0), (r, 0.0), (outer, args.H)]
    fmt = lambda p: f'{p[0]:.17g} {p[1]:.17g}'
    line = ('Tolva: dos segmentos finitos en metros\n\n2 lines\n\nLines\n\n'
            f'1 1 1 {fmt(vertices[0])} {fmt(vertices[1])}\n'
            f'2 2 1 {fmt(vertices[2])} {fmt(vertices[3])}\n')
    (args.salida / 'tolva.line').write_text(line)
    # OBJ triangular: cinta de 4 µm centrada en cada segmento físico.
    # Solo se usa para visualizar; no se importa a LAMMPS.
    obj = ['# Geometria visual en metros: ancho 4e-6 m, centrada en paredes']
    for a, b in ((vertices[0], vertices[1]), (vertices[2], vertices[3])):
        dx, dy = b[0]-a[0], b[1]-a[1]
        norm = math.hypot(dx, dy)
        nx, ny = -dy/norm*2e-6, dx/norm*2e-6
        for x, y in ((a[0]+nx,a[1]+ny), (a[0]-nx,a[1]-ny),
                     (b[0]+nx,b[1]+ny), (b[0]-nx,b[1]-ny)):
            obj.append(f'v {x:.17g} {y:.17g} 0')
    obj.extend(['f 1 2 3', 'f 2 4 3', 'f 5 6 7', 'f 6 8 7'])
    (args.salida / 'tolva.obj').write_text('\n'.join(obj) + '\n')
    print(f'D={args.D:g} m, H={args.H:g} m, ángulo={args.angulo:g}°; vértices={vertices}')


if __name__ == '__main__':
    main()
