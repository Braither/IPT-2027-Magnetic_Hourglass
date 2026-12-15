"""Reference fixed-dipole interaction used by the magnetic diagnostics.

The moments are externally imposed and parallel to ``field_hat``.  This
module is deliberately independent of LAMMPS so that force, energy, action
and reaction can be tested without copying simulation output into the theory.
All quantities are SI unless a function explicitly returns a dimensionless
quantity.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

MU0 = 4.0 * math.pi * 1.0e-7


@dataclass(frozen=True)
class DipoleInteraction:
    energy_j: float
    force_i_n: np.ndarray
    force_j_n: np.ndarray
    radial_force_i_n: float
    transverse_force_i_n: np.ndarray
    separation_m: float
    cosine: float


def field_hat(theta_b_rad: float) -> np.ndarray:
    """Return b=(sin(theta), -cos(theta), 0), measured from gravity."""
    return np.array((math.sin(theta_b_rad), -math.cos(theta_b_rad), 0.0), dtype=float)


def moment_from_bond(bo_m: float, diameter_m: float, mass_kg: float,
                     gravity_m_s2: float) -> float:
    """Convert axial magnetic Bond number into magnetic moment A m^2."""
    if bo_m < 0.0:
        raise ValueError("Bo_m must be non-negative")
    return math.sqrt(2.0 * math.pi * diameter_m**4 * mass_kg
                     * gravity_m_s2 * bo_m / (3.0 * MU0))


def interaction(position_i_m: np.ndarray, position_j_m: np.ndarray,
                moment_a_m2: float, field_direction: np.ndarray) -> DipoleInteraction:
    """Evaluate energy and force on i for two equal, fixed parallel dipoles."""
    ri = np.asarray(position_i_m, dtype=float)
    rj = np.asarray(position_j_m, dtype=float)
    b = np.asarray(field_direction, dtype=float)
    separation_vector = ri - rj
    separation = float(np.linalg.norm(separation_vector))
    if separation <= 0.0:
        raise ValueError("Dipoles must have non-zero separation")
    b_norm = float(np.linalg.norm(b))
    if not math.isclose(b_norm, 1.0, rel_tol=1e-13, abs_tol=1e-15):
        raise ValueError("field_direction must be a unit vector")
    rhat = separation_vector / separation
    cosine = float(np.dot(b, rhat))
    prefactor = MU0 * moment_a_m2**2 / (4.0 * math.pi)
    energy = prefactor * (1.0 - 3.0 * cosine**2) / separation**3
    force_scale = 3.0 * prefactor / separation**4
    force_i = force_scale * ((1.0 - 5.0 * cosine**2) * rhat + 2.0 * cosine * b)
    force_j = -force_i
    radial = float(np.dot(force_i, rhat))
    transverse = force_i - radial * rhat
    return DipoleInteraction(energy, force_i, force_j, radial, transverse,
                             separation, cosine)


def dimensionless_force(bo_m: float, diameter_m: float, separation_m: float,
                        field_direction: np.ndarray,
                        rhat: np.ndarray) -> np.ndarray:
    """Return F_i/(m g) for a prescribed unit separation direction."""
    b = np.asarray(field_direction, dtype=float)
    rh = np.asarray(rhat, dtype=float)
    cosine = float(np.dot(b, rh))
    return (bo_m / 2.0) * (diameter_m / separation_m)**4 * (
        (1.0 - 5.0 * cosine**2) * rh + 2.0 * cosine * b)


def energy_gradient_force(position_i_m: np.ndarray, position_j_m: np.ndarray,
                          moment_a_m2: float, field_direction: np.ndarray,
                          step_m: float) -> np.ndarray:
    """Finite-difference check of F_i=-grad_{r_i} U."""
    center = np.asarray(position_i_m, dtype=float)
    force = np.zeros(3)
    for axis in range(3):
        delta = np.zeros(3)
        delta[axis] = step_m
        plus = interaction(center + delta, position_j_m, moment_a_m2, field_direction).energy_j
        minus = interaction(center - delta, position_j_m, moment_a_m2, field_direction).energy_j
        force[axis] = -(plus - minus) / (2.0 * step_m)
    return force
