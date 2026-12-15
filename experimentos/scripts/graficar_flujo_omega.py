"""Plot illustrative relative-flow curves for the modified Beverloo model.

The absolute omega cannot be assigned without B0 for the grains. Curves are
therefore parameterized by lambda = omega * B0(B_ref), the dimensionless
magnetic coupling at the reference field.
"""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

from plots_style import ACCENT_COLORS, apply_paper_style

FIGURES = Path(__file__).resolve().parent.parent / "figures"

MU0 = 4 * np.pi * 1e-7
DIPOLE_MOMENT_AM2 = 8.10464108598883
R_REF_CM = 10.0
R_MIN_CM = 10.0
R_MAX_CM = 15.0
LAMBDAS = (0.0, 0.25, 0.50, 0.75, 0.90)

apply_paper_style()


def field_dipole_gauss(r_cm):
    """Axial dipole-field magnitude in gauss for r measured from the centre."""
    r_m = np.asarray(r_cm) / 100
    return MU0 * DIPOLE_MOMENT_AM2 / (2 * np.pi * r_m**3) * 1e4


r_ref_b = float(field_dipole_gauss(R_REF_CM))
r_cm = np.linspace(R_MIN_CM, R_MAX_CM, 500)
b_g = field_dipole_gauss(r_cm)
b_ratio_sq = (b_g / r_ref_b) ** 2

fig, (ax_r, ax_b) = plt.subplots(1, 2, figsize=(11, 4.6))
colors = [ACCENT_COLORS[i % len(ACCENT_COLORS)] for i in range(len(LAMBDAS))]

for lam, color in zip(LAMBDAS, colors):
    q_ratio = np.sqrt(np.maximum(0, 1 - lam * b_ratio_sq))
    label = rf"$\lambda = \omega B_0(B_{{\rm ref}}) = {lam:.2f}$"
    ax_r.plot(r_cm, q_ratio, color=color, label=label)

    order = np.argsort(b_g)
    ax_b.plot(b_g[order], q_ratio[order], color=color, label=label)

for ax in (ax_r, ax_b):
    ax.axhline(1, color="gray", linestyle="-.", linewidth=1)
    ax.set_ylim(0, 1.04)
    ax.legend(frameon=False, fontsize=8)

ax_r.set_xlabel("Axial distance from magnet centre, $r$ (cm)")
ax_r.set_ylabel("Relative mass flow rate, $Q/Q_0$")
ax_r.set_title("Relative flow vs. distance")
ax_r.text(
    0.04, 0.05, rf"Dipole field; $B_{{\rm ref}}={r_ref_b:.2f}$ G at $r_{{\rm ref}}={R_REF_CM:.0f}$ cm",
    transform=ax_r.transAxes, fontsize=8,
)

ax_b.set_xlabel("Local magnetic-field magnitude, $B$ (G)")
ax_b.set_ylabel("Relative mass flow rate, $Q/Q_0$")
ax_b.set_title("Relative flow vs. magnetic field")

fig.suptitle(r"Modified Beverloo model: $Q/Q_0=\sqrt{1-\omega B_0(B)}$")
fig.tight_layout()
fig.savefig(FIGURES / "flujo_relativo_omega.png", dpi=600)
print(f"Saved flujo_relativo_omega.png; B_ref = {r_ref_b:.3f} G")
print("Curves show lambda = omega * B0(B_ref), not absolute omega.")
