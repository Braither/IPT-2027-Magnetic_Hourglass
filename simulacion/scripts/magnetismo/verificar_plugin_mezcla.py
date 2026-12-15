#!/usr/bin/env python3
"""Compare mix-plugin force/energy increments to the analytic 3-D dipole kernel."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "simulacion/resultados/paso7_3/validacion_pares"
D = 0.0005
MASS = 5.150903e-7
G = 9.81
CUTOFF = 7.5 * D
THETA = 0.0


def read_dump(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text().splitlines()
    atom_line = next(i for i, line in enumerate(lines) if line.startswith("ITEM: ATOMS "))
    columns = lines[atom_line].split()[2:]
    return columns, np.loadtxt(lines[atom_line + 1:], ndmin=2)


def analytic_increment(columns: list[str], data: np.ndarray, factors: tuple[float, float], bo: float) -> tuple[np.ndarray, float]:
    col = {name: i for i, name in enumerate(columns)}
    ids = data[:, col["id"]].astype(int)
    types = data[:, col["type"]].astype(int)
    pos = data[:, [col["x"], col["y"], col["z"]]]
    force = np.zeros_like(pos)
    energy = 0.0
    cm = 0.5 * bo * MASS * G * D**4
    b = np.array([0.0, -1.0, 0.0])
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            scale_factor = factors[types[i] - 1] * factors[types[j] - 1]
            if scale_factor == 0.0 or bo == 0.0:
                continue
            s = pos[i] - pos[j]
            rsq = float(s @ s)
            if rsq >= CUTOFF**2:
                continue
            q = float(b @ s)
            invr = 1.0 / np.sqrt(rsq)
            fij = scale_factor * cm * invr**5 * ((1.0 - 5.0*q*q/rsq)*s + 2.0*q*b)
            force[i] += fij
            force[j] -= fij
            energy += scale_factor * cm * invr**3 * (1.0 - 3.0*q*q/rsq) / 3.0
    return force, energy


def last_thermo_energy(path: Path) -> float:
    return thermo_energies(path)[-1]


def thermo_energies(path: Path) -> list[float]:
    values = []
    for line in path.read_text().splitlines():
        match = re.match(r"^\s*20\s+([-+0-9.eE]+)\s*$", line)
        if match:
            values.append(float(match.group(1)))
    if not values:
        raise ValueError(f"Expected thermo energies in {path}")
    return values


def check_case(name: str, factors: tuple[float, float], bo: float) -> dict[str, float | str]:
    columns_off, off = read_dump(RESULTS / f"{name}_off.dump")
    columns_on, on = read_dump(RESULTS / f"{name}_on.dump")
    if columns_off != columns_on or not np.array_equal(off[:, 0:2], on[:, 0:2]):
        raise AssertionError(f"Particle identity/type mismatch in {name}")
    col = {key: i for i, key in enumerate(columns_on)}
    for key in ("x", "y", "z", "vx", "vy", "vz", "omegaz"):
        if not np.array_equal(off[:, col[key]], on[:, col[key]]):
            raise AssertionError(f"State changed across pair_coeff activation in {name}: {key}")
    expected_f, expected_u = analytic_increment(columns_on, on, factors, bo)
    observed_f = on[:, [col["fx"], col["fy"], col["fz"]]] - off[:, [col["fx"], col["fy"], col["fz"]]]
    error = float(np.max(np.abs(observed_f - expected_f)))
    fscale = max(float(np.max(np.abs(expected_f))), 1e-30)
    if error > 2e-10 * fscale + 2e-13:
        raise AssertionError(f"Force mismatch in {name}: max_abs={error:g}, scale={fscale:g}")
    torque_change = float(np.max(np.abs(on[:, [col["tqx"], col["tqy"], col["tqz"]]] -
                                              off[:, [col["tqx"], col["tqy"], col["tqz"]]])))
    if torque_change > 1e-18:
        raise AssertionError(f"Magnetic activation changed mechanical torque in {name}: {torque_change:g}")
    energy = last_thermo_energy(RESULTS / f"{name}.log")
    if not np.isclose(energy, expected_u, rtol=1e-9, atol=1e-17):
        raise AssertionError(f"Energy mismatch in {name}: LAMMPS={energy:g}, analytic={expected_u:g}")
    normal_contact_torque = float(np.max(np.abs(off[:, col["tqz"]])))
    if normal_contact_torque == 0.0:
        raise AssertionError(f"Tangential contact did not generate mechanical torque in {name}")
    off_by_id = {int(row[col["id"]]): row for row in off}
    contact_normal_forces = {
        f"{i}-{j}": float(abs(off_by_id[i][col["fx"]]))
        for i, j in ((7, 8), (9, 10), (11, 12))
    }
    if any(force <= 1e-8 for force in contact_normal_forces.values()):
        raise AssertionError(f"Mechanical normal contact missing for one type pair in {name}: {contact_normal_forces}")
    return {"case": name, "max_force_error_N": error, "expected_force_scale_N": fscale,
            "energy_LAMMPS_J": energy, "energy_analytic_J": expected_u,
            "torque_change_Nm": torque_change, "mechanical_torque_present_Nm": normal_contact_torque,
            "mechanical_contact_normal_force_N": contact_normal_forces}


def main() -> None:
    cases = (("f10", (1.0, 0.0), 10.0), ("f11", (1.0, 1.0), 10.0),
             ("f00", (0.0, 0.0), 10.0), ("Bo0", (1.0, 0.0), 0.0))
    for name, factors, bo in cases:
        print(check_case(name, factors, bo))
    columns_off, off = read_dump(RESULTS / "fullmag_off.dump")
    columns_old, old = read_dump(RESULTS / "fullmag_fixed.dump")
    columns_mix, mix = read_dump(RESULTS / "fullmag_mix.dump")
    if columns_off != columns_old or columns_old != columns_mix:
        raise AssertionError("Full-magnetic comparison dump schemas differ")
    col = {key: i for i, key in enumerate(columns_mix)}
    if not (np.array_equal(off[:, :2], old[:, :2]) and np.array_equal(old[:, :2], mix[:, :2])):
        raise AssertionError("Full-magnetic comparison IDs/types differ")
    for name in ("x", "y", "z", "vx", "vy", "vz", "omegaz"):
        if not (np.array_equal(off[:, col[name]], old[:, col[name]]) and
                np.array_equal(old[:, col[name]], mix[:, col[name]])):
            raise AssertionError(f"Full-magnetic comparison states differ: {name}")
    force_columns = [col["fx"], col["fy"], col["fz"]]
    torque_columns = [col["tqx"], col["tqy"], col["tqz"]]
    old_increment = old[:, force_columns] - off[:, force_columns]
    mix_increment = mix[:, force_columns] - off[:, force_columns]
    force_error = float(np.max(np.abs(old_increment - mix_increment)))
    if force_error > 1e-18:
        raise AssertionError(f"Full-magnetic force differs from original plugin: {force_error:g} N")
    torque_error = float(np.max(np.abs(old[:, torque_columns] - mix[:, torque_columns])))
    if torque_error > 1e-18:
        raise AssertionError(f"Full-magnetic torque differs from original plugin: {torque_error:g} N m")
    energies = thermo_energies(RESULTS / "fullmag.log")
    if len(energies) < 3 or energies[-1] != energies[-2]:
        raise AssertionError(f"Full-magnetic pair energies differ: {energies}")
    print({"comparison": "original fixed vs mix factors 1,1", "max_force_difference_N": force_error,
           "max_torque_difference_Nm": torque_error,
           "energy_original_J": energies[-2], "energy_mix_J": energies[-1]})


if __name__ == "__main__":
    main()
