"""Fit the ring magnet's axial dipole field to the measured field profile."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

from plots_style import ACCENT_COLORS, apply_paper_style

FIGURES = Path(__file__).resolve().parent.parent / "figures"

MU0 = 4 * np.pi * 1e-7
FIELD_ERROR_G = 0.1
DISTANCE_ERROR_CM = 0.05

# Distances are measured from the magnet centre; use field magnitudes.
DISTANCE_CM = np.array(
    [9.50, 9.75, 10.00, 10.25, 10.75, 11.25, 12.25, 13.25, 14.25, 15.25]
)
FIELD_G = np.array([18.4, 17.7, 16.2, 14.9, 13.2, 11.5, 9.2, 7.3, 5.7, 4.4])

INNER_RADIUS_M = 1.30e-2
OUTER_RADIUS_M = 2.75e-2
THICKNESS_M = 1.32e-2
VOLUME_M3 = np.pi * (OUTER_RADIUS_M**2 - INNER_RADIUS_M**2) * THICKNESS_M

distance_m = DISTANCE_CM / 100
field_t = FIELD_G * 1e-4
field_error_t = FIELD_ERROR_G * 1e-4
distance_error_m = DISTANCE_ERROR_CM / 100

# On the dipole axis, B = mu0 M / (2 pi r^3). Iterate the weights to
# include both field uncertainty and the propagated distance uncertainty.
dipole_factor = MU0 / (2 * np.pi * distance_m**3)
effective_error_t = np.full_like(field_t, field_error_t)
for _ in range(20):
    weights = 1 / effective_error_t**2
    moment_am2 = np.sum(weights * dipole_factor * field_t) / np.sum(
        weights * dipole_factor**2
    )
    moment_error_am2 = 1 / np.sqrt(np.sum(weights * dipole_factor**2))
    fitted_field_t = moment_am2 * dipole_factor
    effective_error_t = np.sqrt(
        field_error_t**2
        + (3 * fitted_field_t * distance_error_m / distance_m) ** 2
    )

fitted_field_g = fitted_field_t * 1e4
rmse_g = np.sqrt(np.mean((fitted_field_g - FIELD_G) ** 2))
remanence_t = MU0 * moment_am2 / VOLUME_M3
remanence_error_t = MU0 * moment_error_am2 / VOLUME_M3

# Log-linear fit with free exponent, reported as a diagnostic of the field profile.
design = np.column_stack(
    [np.ones_like(DISTANCE_CM), np.log(10 / DISTANCE_CM)]
)
log_field = np.log(FIELD_G)
log_sigma = np.sqrt(
    (FIELD_ERROR_G / FIELD_G) ** 2
    + (3 * DISTANCE_ERROR_CM / DISTANCE_CM) ** 2
)
weights = 1 / log_sigma**2
covariance = np.linalg.inv(design.T @ (weights[:, None] * design))
free_fit = covariance @ design.T @ (weights * log_field)
free_exponent = free_fit[1]
free_exponent_error = np.sqrt(covariance[1, 1])
free_field_at_10_cm = np.exp(free_fit[0])

print(
    f"M_ring = ({moment_am2:.4f} +/- {moment_error_am2:.4f}) A m^2"
)
print(
    f"B_r = ({remanence_t:.5f} +/- {remanence_error_t:.5f}) T "
    "(uniform-magnetization estimate)"
)
print(
    f"Free power-law exponent p = {free_exponent:.3f} "
    f"+/- {free_exponent_error:.3f}"
)
print(f"Free-fit |B(10 cm)| = {free_field_at_10_cm:.3f} G")
print(f"Dipole-fit RMSE = {rmse_g:.3f} G")

apply_paper_style()
curve_cm = np.linspace(9.3, 15.5, 500)
curve_m = curve_cm / 100
curve_field_g = MU0 * moment_am2 / (2 * np.pi * curve_m**3) * 1e4

fig, ax = plt.subplots(figsize=(7.4, 4.8))
ax.errorbar(
    DISTANCE_CM,
    FIELD_G,
    xerr=DISTANCE_ERROR_CM,
    yerr=FIELD_ERROR_G,
    fmt="o",
    color=ACCENT_COLORS[0],
    ecolor=ACCENT_COLORS[0],
    capsize=2.5,
    markersize=4.5,
    label="Measurements",
    zorder=3,
)
ax.plot(
    curve_cm,
    curve_field_g,
    color=ACCENT_COLORS[1],
    linewidth=2,
    label="Dipolar fit ($p=3$)",
)
ax.text(
    0.38,
    0.96,
    (
        rf"$M_{{\mathrm{{ring}}}}=({moment_am2:.3f}\pm{moment_error_am2:.3f})"
        r"\ \mathrm{A\,m^2}$"
        "\n"
        rf"$B_r=({remanence_t:.4f}\pm{remanence_error_t:.4f})"
        r"\ \mathrm{T}$"
        "\n"
        rf"$p_{{\mathrm{{libre}}}}={free_exponent:.2f}\pm{free_exponent_error:.2f}$"
    ),
    transform=ax.transAxes,
    va="top",
    bbox={"facecolor": "white", "edgecolor": "0.8", "alpha": 0.92},
)
ax.set(
    xlabel="Axial distance from magnet centre, $z$ (cm)",
    ylabel="Axial field magnitude, $|B_z|$ (G)",
    title="Axial characterization of the ring magnet",
    xlim=(9.2, 15.6),
    ylim=(0, 20.5),
)
ax.legend(loc="upper right", frameon=False)
fig.tight_layout()
fig.savefig(FIGURES / "caracterizacion_iman_ajuste.png", dpi=600)
fig.savefig(FIGURES / "caracterizacion_iman.png", dpi=600)
print("Saved caracterizacion_iman_ajuste.png and caracterizacion_iman.png")
