#!/usr/bin/env python3
"""Direct LAMMPS checks A--G against the independent fixed-dipole reference."""
from __future__ import annotations

import csv
import argparse
import math
from pathlib import Path
import re
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WORKSPACE = ROOT.parent
sys.path.insert(0, str(WORKSPACE / "experimentos/scripts"))
from plots_style import apply_paper_style
from fuerza_dipolar_analitica import field_hat, interaction, moment_from_bond

LMP = WORKSPACE / "motor/lmp"
PLUGIN = "simulacion/plugins/magnetic_dipole_fixed/build/magnetic_dipole_fixed.dylib"
INPUT = "simulacion/inputs/magnetismo/par_estatico_plugin.in"
OUT = ROOT / "resultados/paso6_1_dipolos/implementacion_2026"
D = 0.0005
M = 5.150903e-7
G = 9.81
MG = M*G
RTOL = 1e-4
F_ATOL = 1e-14
E_ATOL = 1e-17


def one_case(name: str, bo: float, theta: float, x2: float, y2: float,
             n: int = 2, cut: float = 5*D) -> tuple[np.ndarray, float, np.ndarray]:
    dump = OUT / "dumps" / f"{name}.dump"
    plugin_arg = str(PLUGIN.relative_to(WORKSPACE)) if PLUGIN.is_relative_to(WORKSPACE) else str(PLUGIN)
    cmd = [str(LMP), "-log", "none", "-in", INPUT,
           "-var", "plugin", plugin_arg, "-var", "out", str(dump.relative_to(WORKSPACE)),
           "-var", "Bo", str(bo), "-var", "theta", str(theta),
           "-var", "cut", str(cut), "-var", "x2", str(x2),
           "-var", "y2", str(y2), "-var", "N", str(n)]
    run = subprocess.run(cmd, cwd=WORKSPACE, capture_output=True, text=True, check=False)
    if run.returncode:
        raise RuntimeError(f"{name}: LAMMPS failed:\n{run.stdout}\n{run.stderr}")
    match = re.search(r"MAGNETIC_PE\s+([-+\deE.]+)", run.stdout)
    if not match:
        raise RuntimeError(f"{name}: no potential energy in LAMMPS output")
    lines = dump.read_text().splitlines()
    header = lines.index(next(line for line in lines if line.startswith("ITEM: ATOMS")))
    atoms = np.array([[float(v) for v in line.split()] for line in lines[header+1:]], dtype=float)
    atoms = atoms[np.argsort(atoms[:, 0])]
    return atoms[:, 4:7], float(match.group(1)), atoms[:, 7:10]


def main() -> None:
    global PLUGIN, OUT
    parser = argparse.ArgumentParser(description="Validate the fixed-dipole plugin against analytic forces.")
    parser.add_argument("--plugin", type=Path, default=PLUGIN,
                        help="plugin library to validate (defaults to the production build)")
    parser.add_argument("--out", type=Path, default=OUT,
                        help="output directory for validation results")
    args = parser.parse_args()
    PLUGIN, OUT = args.plugin.resolve(), args.out.resolve()
    (OUT / "dumps").mkdir(parents=True, exist_ok=True)
    (OUT / "figuras").mkdir(exist_ok=True)
    checks: list[dict[str, object]] = []

    def check(name: str, measured: float, expected: float, atol: float) -> None:
        ok = math.isclose(measured, expected, rel_tol=RTOL, abs_tol=atol)
        checks.append(dict(test=name, lammps=measured, theory=expected,
                           absolute_error=abs(measured-expected), passed=ok))
        if not ok:
            print(f"FAIL {name}: {measured:.12g} != {expected:.12g}")

    f, e, tq = one_case("A_isolated", 1, 0, 0, 0, n=1)
    check("A isolated |F| [N]", float(np.linalg.norm(f)), 0, F_ATOL)
    check("A isolated |torque| [N m]", float(np.linalg.norm(tq)), 0, F_ATOL*D)

    cases = [("B_longitudinal", 1, 0, 0, 1.5*D),
             ("C_transverse", 1, math.pi/2, 0, 1.5*D),
             ("D_oblique", 1, math.pi/4, 0, 1.5*D),
             ("D_magic", 1, math.acos(1/math.sqrt(3)), 0, 1.5*D)]
    for name, bo, theta, x, y in cases:
        f, e, tq = one_case(name, bo, theta, x, y)
        ref = interaction(np.zeros(3), np.array([x, y, 0]),
                          moment_from_bond(bo, D, M, G), field_hat(theta))
        for a, axis in enumerate("xyz"):
            check(f"{name} F1{axis} [N]", f[0, a], ref.force_i_n[a], F_ATOL)
            check(f"{name} F2{axis} [N]", f[1, a], ref.force_j_n[a], F_ATOL)
        check(f"{name} U [J]", e, ref.energy_j, E_ATOL)
        check(f"{name} |torque| [N m]", float(np.linalg.norm(tq)), 0, F_ATOL*D)
        if name == "B_longitudinal":
            check("B |F|/(mg)", float(np.linalg.norm(f[0])/MG), 0.19753086419753085, 1e-10)
        if name == "C_transverse":
            check("C |F|/(mg)", float(np.linalg.norm(f[0])/MG), 0.09876543209876543, 1e-10)
        if name == "D_oblique":
            separation = np.array([x, y, 0])/math.hypot(x, y)
            transverse = f[0] - np.dot(f[0], separation)*separation
            check("D oblique transverse nonzero [N]", float(np.linalg.norm(transverse)),
                  float(np.linalg.norm(ref.transverse_force_i_n)), F_ATOL)
        if name == "D_magic":
            check("D magic radial [N]", float(np.dot(f[0], [0, -1, 0])), 0, F_ATOL)

    distances = np.array([1.05, 1.5, 2, 3, 4])*D
    force_norms = []
    for k, r in enumerate(distances):
        f, e, _ = one_case(f"E_distance_{k}", 1, 0, 0, r)
        force_norms.append(float(np.linalg.norm(f[0])))
    exponent = np.polyfit(np.log(distances/D), np.log(force_norms), 1)[0]
    check("E exponent", float(exponent), -4, 1e-8)
    for name, r in [("E_below_cut", 4.999*D), ("E_at_cut", 5*D), ("E_above_cut", 5.001*D)]:
        f, e, _ = one_case(name, 1, 0, 0, r)
        if r >= 5*D:
            check(name+" |F| [N]", float(np.linalg.norm(f)), 0, F_ATOL)
            check(name+" U [J]", e, 0, E_ATOL)
        else:
            ref = interaction(np.zeros(3), np.array([0, r, 0]),
                              moment_from_bond(1, D, M, G), field_hat(0))
            check(name+" |F| [N]", float(np.linalg.norm(f[0])),
                  float(np.linalg.norm(ref.force_i_n)), F_ATOL)
    bos = [0, .1, 1, 5]
    bo_forces = []
    for bo in bos:
        f, e, _ = one_case(f"F_bo_{bo}", bo, 0, 0, 1.5*D)
        bo_forces.append(float(np.linalg.norm(f[0])/MG))
        check(f"F Bo={bo} |F|/(mg)", bo_forces[-1], bo*0.19753086419753085, 1e-10)

    path = OUT / "tabla_lammps_teoria.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks[0]))
        writer.writeheader()
        writer.writerows(checks)
    apply_paper_style()
    fig, ax = plt.subplots()
    ax.loglog(distances/D, np.array(force_norms)/MG, "o", label="LAMMPS")
    xx = np.linspace(distances[0]/D, distances[-1]/D, 100)
    ax.loglog(xx, xx**-4, label=r"Theory $r^{-4}$")
    ax.set(xlabel=r"Separation $r/d$", ylabel=r"Force $|F|/(mg)$")
    ax.legend()
    fig.savefig(OUT / "figuras/force_vs_separation.pdf")
    plt.close(fig)
    print(f"A--G: {sum(bool(row['passed']) for row in checks)}/{len(checks)} checks passed; {path}")
    if not all(bool(row["passed"]) for row in checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
