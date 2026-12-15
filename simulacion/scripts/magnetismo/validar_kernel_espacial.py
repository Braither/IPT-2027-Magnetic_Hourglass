#!/usr/bin/env python3
"""Analytical/finite-difference and LAMMPS run-0 checks for spatial dipoles."""
from __future__ import annotations

import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
WORKSPACE = ROOT.parent
PLUGIN = ROOT / "plugins/magnetic_dipole_spatial/build-release/magnetic_dipole_spatial.dylib"
MIX_PLUGIN = ROOT / "plugins/magnetic_dipole_mix/build-release/magnetic_dipole_mix.dylib"
INPUT = ROOT / "plugins/magnetic_dipole_spatial/test_static.in"
MIX_INPUT = ROOT / "plugins/magnetic_dipole_spatial/test_uniform_mix.in"
LMP = WORKSPACE / "motor/lmp"
OUT = ROOT / "resultados/paso7_5_2/validacion"
D, RHO, GRAV, C = 5e-4, 7870., 9.81, 1e-7
M = RHO * math.pi * D**3 / 6
ALPHA = 3 * (math.pi * D**3 / 6) / (4 * math.pi * C)


def field(x, y, g, b0):
    return (b0 + g*y, g*x)


def b_origin(bo):
    return math.sqrt((bo*M*GRAV*D**4/6) / (C*ALPHA**2))


def energy(positions, marks, bo, g):
    b0 = b_origin(bo)
    mu = [tuple(a*ALPHA*v for v in field(*p, g, b0)) for p, a in zip(positions, marks)]
    ext = -0.5*ALPHA*sum(a*sum(v*v for v in field(*p, g, b0)) for p, a in zip(positions, marks))
    dx = positions[0][0]-positions[1][0]
    dy = positions[0][1]-positions[1][1]
    rsq = dx*dx+dy*dy
    if rsq >= (7.5*D)**2:
        return ext
    qi, qj = mu[0][0]*dx+mu[0][1]*dy, mu[1][0]*dx+mu[1][1]*dy
    dot = sum(a*b for a, b in zip(*mu))
    return ext+C/rsq**1.5*(dot-3*qi*qj/rsq)


def force_fd(pos, marks, bo, g, h):
    forces = []
    for i in range(2):
        components = []
        for k in range(2):
            plus = [list(v) for v in pos]
            minus = [list(v) for v in pos]
            plus[i][k] += h
            minus[i][k] -= h
            components.append(-(energy(plus, marks, bo, g)-energy(minus, marks, bo, g))/(2*h))
        forces.append(components)
    return forces


def run_static(name, pos, types, factor2, bo, g):
    output = OUT / f"{name}.dump"
    args = [str(LMP), "-screen", "none", "-log", str(OUT/f"{name}.log"), "-in", str(INPUT)]
    values = dict(plugin=PLUGIN.relative_to(WORKSPACE), out=output.relative_to(WORKSPACE), x1=pos[0][0], y1=pos[0][1],
                  x2=pos[1][0], y2=pos[1][1], t1=types[0], t2=types[1],
                  factor2=factor2, bo=bo, gradient=g)
    for key, value in values.items():
        args.extend(("-var", key, str(value)))
    result = subprocess.run(args, cwd=WORKSPACE, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{name}: {result.stderr}\n{result.stdout}\n{(OUT/f'{name}.log').read_text()[-3000:]}")
    log = (OUT/f"{name}.log").read_text()
    match = re.search(r"TEST_ENERGY\s+([\d.eE+-]+)", log)
    if not match:
        raise RuntimeError(f"missing energy {name}")
    lines = output.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("ITEM: ATOMS"))
    columns = lines[start].split()[2:]
    atoms = [dict(zip(columns, lines[start+k].split())) for k in (1, 2)]
    return float(match.group(1)), [[float(atom[k]) for k in ("fx", "fy")] for atom in atoms], atoms


def compare_old_plugin(pos, spatial_u, spatial_f):
    output = OUT / "uniform_old_mix.dump"
    args = [str(LMP), "-screen", "none", "-log", str(OUT/"uniform_old_mix.log"),
            "-in", str(MIX_INPUT), "-var", "plugin", str(MIX_PLUGIN.relative_to(WORKSPACE)),
            "-var", "out", str(output.relative_to(WORKSPACE)),
            "-var", "x1", str(pos[0][0]), "-var", "y1", str(pos[0][1]),
            "-var", "x2", str(pos[1][0]), "-var", "y2", str(pos[1][1])]
    result = subprocess.run(args, cwd=WORKSPACE, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError((OUT/"uniform_old_mix.log").read_text()[-3000:])
    log = (OUT/"uniform_old_mix.log").read_text()
    old_u = float(re.search(r"TEST_ENERGY\s+([\d.eE+-]+)", log).group(1))
    lines = output.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("ITEM: ATOMS"))
    cols = lines[start].split()[2:]
    atoms = [dict(zip(cols, lines[start+k].split())) for k in (1, 2)]
    old_f = [[float(atom[k]) for k in ("fx", "fy")] for atom in atoms]
    for i in range(2):
        for k in range(2):
            if not math.isclose(old_f[i][k], spatial_f[i][k], rel_tol=1e-12, abs_tol=1e-17):
                raise AssertionError(("G0 force mismatch", old_f, spatial_f))
    external_constant = -ALPHA*b_origin(10)**2  # two magnetic grains
    if not math.isclose(old_u+external_constant, spatial_u, rel_tol=1e-12, abs_tol=1e-18):
        raise AssertionError(("G0 energy mismatch", old_u+external_constant, spatial_u))
    print("PASS uniform limit vs magnetic/dipole/mix (force and energy after constant U_ext)")


def check(name, pos, types, factor2, bo, g):
    marks = [1 if typ == 1 else factor2 for typ in types]
    u, f, atoms = run_static(name, pos, types, factor2, bo, g)
    u_ref = energy(pos, marks, bo, g)
    if not math.isclose(u, u_ref, rel_tol=1e-9, abs_tol=1e-19):
        raise AssertionError((name, "energy", u, u_ref))
    for h in (D*1e-5, D*2e-6, D*4e-7):
        fd = force_fd(pos, marks, bo, g, h)
        for i in range(2):
            for k in range(2):
                if not math.isclose(f[i][k], fd[i][k], rel_tol=3e-5, abs_tol=2e-12):
                    raise AssertionError((name, "force", h, i, k, f[i][k], fd[i][k]))
    if any(abs(float(a[k])) > 1e-20 for a in atoms for k in ("fz", "tqx", "tqy", "tqz")):
        raise AssertionError((name, "out-of-plane force or torque", atoms))
    if g == 0 and any(not math.isclose(f[0][k], -f[1][k], rel_tol=1e-10, abs_tol=1e-18) for k in range(2)):
        raise AssertionError((name, "action-reaction", f))
    if types == (1, 2) and factor2 == 0:
        if any(abs(v) > 1e-18 for v in f[1]):
            raise AssertionError((name, "direct force on normal grain", f))
    return u, f


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    positions = ((0.00037, 0.00041), (-0.00026, 0.00016))
    cases = [
        ("mm_up", positions, (1, 1), 0., 10., 0.1),
        ("mm_down", positions, (1, 1), 0., 10., -0.1),
        ("unequal_up", positions, (1, 2), 0.4, 10., 0.1),
        ("unequal_down", positions, (1, 2), 0.4, 10., -0.1),
        ("mn", positions, (1, 2), 0., 10., 0.1),
        ("nn", positions, (2, 2), 0., 10., -0.1),
        ("single_up", ((0.00013, 0.), (0.012, 0.)), (1, 2), 0., 10., 0.1),
        ("single_down", ((0.00013, 0.), (0.012, 0.)), (1, 2), 0., 10., -0.1),
        ("uniform", positions, (1, 1), 0., 10., 0.),
    ]
    for case in cases:
        u, f = check(*case)
        print(f"PASS {case[0]} U={u:.8e} F1=({f[0][0]:.8e},{f[0][1]:.8e})")
        if case[0] == "uniform":
            compare_old_plugin(positions, u, f)
    for g in (-0.1, 0.1):
        pos = [[v for v in p] for p in positions]
        _, f, _ = run_static(f"translate_{g:+.1f}", pos, (1, 1), 0., 10., g)
        h = D*1e-6
        for k in range(2):
            plus = [[p[j]+(h if j == k else 0) for j in range(2)] for p in pos]
            minus = [[p[j]-(h if j == k else 0) for j in range(2)] for p in pos]
            derivative = -(energy(plus, (1, 1), 10., g)-energy(minus, (1, 1), 10., g))/(2*h)
            assert math.isclose(f[0][k]+f[1][k], derivative, rel_tol=1e-5, abs_tol=1e-12)
        print(f"PASS joint translation G={g:+.1f}")
    print(f"alpha={ALPHA:.12e} B0={b_origin(10):.12e} bgrad_origin={-ALPHA*0.1*b_origin(10)/(M*GRAV):.9f}")


if __name__ == "__main__":
    main()
