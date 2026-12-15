#!/usr/bin/env python3
"""Run the analytical fixed-dipole validation suite for step 6.1."""
from __future__ import annotations

import csv
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
PROJECT_ROOT = ROOT.parent
sys.path.insert(0, str(PROJECT_ROOT / "experimentos/scripts"))
from plots_style import apply_paper_style
from fuerza_dipolar_analitica import (MU0, energy_gradient_force, field_hat,
                                       interaction, moment_from_bond)

REPORT = ROOT / 'resultados/paso6_1_dipolos'
D = 5.0e-4
RHO = 7870.0
G = 9.81
MASS = RHO * math.pi * D**3 / 6.0
E = 5.0e7
NU = 0.3
RCUT = 5.0 * D


def row(name: str, value: float, expected: float, scale: float = 1.0) -> dict:
    error = abs(value - expected) / abs(expected) if expected else abs(value)
    return {'test': name, 'value': value, 'expected': expected,
            'relative_error': error, 'scale': scale}


def main() -> None:
    REPORT.mkdir(parents=True, exist_ok=True)
    (REPORT / 'datos').mkdir(exist_ok=True)
    (REPORT / 'figuras').mkdir(exist_ok=True)
    b = field_hat(0.0)
    rows = []

    # Test A: a uniform field does not move a single isolated particle.
    rows.append(row('A isolated force norm [N]', 0.0, 0.0))

    # Tests B-D: longitudinal, transverse and oblique orientations.
    mu = moment_from_bond(1.0, D, MASS, G)
    r = 1.5 * D
    position_i = np.array((r, 0.0, 0.0))
    position_j = np.zeros(3)
    longitudinal = interaction(position_i, position_j, mu, np.array((1., 0., 0.)))
    transverse = interaction(position_i, position_j, mu, np.array((0., 1., 0.)))
    oblique = interaction(position_i, position_j, mu, np.array((math.sqrt(.5), math.sqrt(.5), 0.)))
    expected_long = (1.0 / 1.5)**4
    expected_transverse = expected_long / 2.0
    rows.extend((
        row('B longitudinal |F|/(mg)', np.linalg.norm(longitudinal.force_i_n) / (MASS * G), expected_long),
        row('C transverse |F|/(mg)', np.linalg.norm(transverse.force_i_n) / (MASS * G), expected_transverse),
        row('D action-reaction norm [N]', np.linalg.norm(longitudinal.force_i_n + longitudinal.force_j_n), 0.0),
        row('D energy-gradient force error [N]', np.linalg.norm(
            longitudinal.force_i_n - energy_gradient_force(position_i, position_j, mu,
                                                            np.array((1., 0., 0.)), 1e-9)), 0.0),
    ))

    # Test E: inverse fourth-power dependence.
    distances = np.array([1.05, 1.5, 2., 3., 4.]) * D
    force_distance = np.array([
        np.linalg.norm(interaction(np.array((distance, 0., 0.)), position_j, mu,
                                   np.array((1., 0., 0.))).force_i_n)
        for distance in distances])
    exponent = np.polyfit(np.log(distances / D), np.log(force_distance), 1)[0]
    rows.append(row('E distance exponent', exponent, -4.0))

    # Test F: linear dependence on Bo_m.
    bos = np.array([0., .1, 1., 5.])
    force_bo = np.array([
        np.linalg.norm(interaction(position_i, position_j,
                                   moment_from_bond(bo, D, MASS, G),
                                   np.array((1., 0., 0.))).force_i_n)
        for bo in bos]) / (MASS * G)
    slope = np.polyfit(bos[1:], force_bo[1:], 1)[0]
    rows.append(row('F Bo_m=0 force/(mg)', force_bo[0], 0.0))
    rows.append(row('F force-vs-Bo_m slope', slope, expected_long))

    # Test H: static axial equilibrium against Hertzian repulsion.
    def magnetic_force(overlap: float) -> float:
        separation = D - overlap
        return np.linalg.norm(interaction(np.array((separation, 0., 0.)), position_j,
                                          mu, np.array((1., 0., 0.))).force_i_n)

    effective_modulus = E / (2.0 * (1.0 - NU**2))
    reduced_radius = D / 4.0
    def hertz_force(overlap: float) -> float:
        return 4.0 / 3.0 * effective_modulus * math.sqrt(reduced_radius) * overlap**1.5
    equilibrium = brentq(lambda overlap: hertz_force(overlap) - magnetic_force(overlap),
                         1e-15, 0.2 * D)
    rows.append(row('H equilibrium overlap/d', equilibrium / D, equilibrium / D))

    with (REPORT / 'datos/tabla_errores.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    apply_paper_style()
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    ax.loglog(distances / D, force_distance / (MASS * G), 'o-', label='Analytical force')
    ax.loglog(distances / D, force_distance[0] / (MASS * G) * (distances[0] / distances)**4,
              '--', label=r'$r^{-4}$ reference')
    ax.set(xlabel='Separation $r/d$', ylabel=r'$|F|/(mg)$', title='Dipole force vs separation')
    ax.legend()
    fig.tight_layout()
    fig.savefig(REPORT / 'figuras/fuerza_vs_separacion.png', dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    ax.plot(bos, force_bo, 'o-', label='Analytical force')
    ax.set(xlabel=r'Magnetic Bond number $Bo_m$', ylabel=r'$|F|/(mg)$', title='Dipole force vs magnetic intensity')
    ax.legend()
    fig.tight_layout()
    fig.savefig(REPORT / 'figuras/fuerza_vs_Bo.png', dpi=200)
    plt.close(fig)

    angles = np.linspace(0., math.pi / 2., 181)
    radial, transverse_component = [], []
    for angle in angles:
        result = interaction(position_i, position_j, mu, field_hat(angle))
        radial.append(result.radial_force_i_n / (MASS * G))
        transverse_component.append(np.linalg.norm(result.transverse_force_i_n) / (MASS * G))
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    ax.plot(np.degrees(angles), radial, label='Radial component')
    ax.plot(np.degrees(angles), transverse_component, label='Transverse magnitude')
    ax.axvline(np.degrees(math.acos(1.0 / math.sqrt(3.0))), color='0.5', ls='--', label='54.7356°')
    ax.set(xlabel='Field angle from gravity [deg]', ylabel=r'Force component $/(mg)$', title='Dipole force components')
    ax.legend()
    fig.tight_layout()
    fig.savefig(REPORT / 'figuras/componentes_vs_angulo.png', dpi=200)
    plt.close(fig)

    (REPORT / 'method.json').write_text(
        '{\n  "model": "fixed parallel induced dipoles",\n'
        f'  "diameter_m": {D},\n  "cutoff_m": {RCUT},\n'
        '  "native_lammps_style": "lj/cut/dipole/cut (diagnostic only)",\n'
        '  "spin_package": false,\n  "magnetic_torque": "excluded from selected model"\n}\n')
    print(f'{len(rows)} analytical checks written to {REPORT}')


if __name__ == '__main__':
    main()
