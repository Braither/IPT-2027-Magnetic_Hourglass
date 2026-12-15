"""Plot discharge times and inferred relative flow versus distance."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

from plots_style import ACCENT_COLORS, apply_paper_style

ROOT = Path(__file__).resolve().parent.parent
FIGURES = ROOT / "figures"
DATA = ROOT / "data"

DISTANCE_CM = np.array(
    [9.35, 9.50, 9.75, 10.00, 10.25, 10.75, 11.25, 12.25, 13.25, 14.25, 15.25]
)
TIMES_S = [
    [65.768, 65.989, 66.797],
    [63.090, 63.291, 62.967],
    [61.857, 62.157, 62.290],
    [61.791, 61.957, 61.957],
    [59.759, 59.758, 59.824],
    [59.759, 59.457, 59.424],
    [59.469, 59.337, 59.219],
    [59.003, 58.870, 58.869],
    [58.936, 58.786, 58.769],
    [59.069, 59.036, 59.053],
    [59.337, 59.231, 59.220],
]
T0_S = 58.5
DISTANCE_ERROR_CM = 0.5
TIME_ERROR_S = 1.0

TIME_MEAN_S = np.array([np.mean(row) for row in TIMES_S])
TIME_SEM_S = np.array(
    [np.std(row, ddof=1) / np.sqrt(len(row)) for row in TIMES_S]
)
TIME_ERROR_MEAN_S = np.sqrt(
    TIME_SEM_S**2
    + np.array([TIME_ERROR_S**2 / len(row) for row in TIMES_S])
)
RELATIVE_FLOW = T0_S / TIME_MEAN_S
FLOW_ERROR = RELATIVE_FLOW * np.sqrt(
    (TIME_ERROR_S / T0_S)**2
    + (TIME_ERROR_MEAN_S / TIME_MEAN_S)**2
)

apply_paper_style()

fig, ax = plt.subplots(figsize=(7.8, 5.0))
ax.errorbar(
    DISTANCE_CM,
    TIME_MEAN_S,
    xerr=DISTANCE_ERROR_CM,
    yerr=TIME_ERROR_MEAN_S,
    fmt="o",
    ms=5.5,
    capsize=3,
    color=ACCENT_COLORS[0],
    ecolor=ACCENT_COLORS[0],
    markerfacecolor="white",
    label="Mean discharge time",
)
ax.axhline(
    T0_S,
    color=ACCENT_COLORS[1],
    linestyle="--",
    linewidth=1.8,
    label=r"No-magnet reference ($t_0=58.5$ s)",
)
ax.set(
    xlabel="Distance from magnet centre to orifice, $z$ (cm)",
    ylabel="Full-discharge time (s)",
    title="Measured discharge time versus distance",
)
ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.98), frameon=False)
fig.tight_layout()
fig.savefig(FIGURES / "tiempos_descarga.png", dpi=600)

fig, ax = plt.subplots(figsize=(7.8, 5.0))
ax.axhline(
    1,
    color="0.45",
    linestyle="-.",
    linewidth=1.4,
    label=r"No-magnet reference ($Q_{\mathrm{rel}}=1$)",
)
ax.errorbar(
    DISTANCE_CM,
    RELATIVE_FLOW,
    xerr=DISTANCE_ERROR_CM,
    yerr=FLOW_ERROR,
    fmt="o",
    ms=5.5,
    capsize=3,
    color=ACCENT_COLORS[0],
    ecolor=ACCENT_COLORS[0],
    markerfacecolor="white",
    label=r"$Q_{\mathrm{rel}}=t_0/\bar t$",
)
ax.axvspan(9.30, 9.40, color="#d9d9d9", alpha=0.55)
ax.text(
    9.35,
    0.875,
    r"Approximate blocking region",
    ha="center",
    va="bottom",
    fontsize=8,
)
ax.set(
    xlabel="Distance from magnet centre to orifice, $z$ (cm)",
    ylabel=r"Relative flow $Q_{\mathrm{rel}}=t_0/\bar t$",
    title="Relative flow versus distance",
    ylim=(0.86, 1.02),
)
ax.legend(loc="lower right", frameon=False)
fig.tight_layout()
fig.savefig(FIGURES / "flujo_relativo.png", dpi=600)

np.savetxt(
    DATA / "mediciones_tiempos_flujo.csv",
    np.column_stack((DISTANCE_CM, TIME_MEAN_S, TIME_ERROR_MEAN_S,
                     RELATIVE_FLOW, FLOW_ERROR)),
    delimiter=",",
    header="distance_cm,time_mean_s,time_mean_error_s,relative_flow,relative_flow_error",
    comments="",
)

print("Saved tiempos_descarga.png")
print("Saved flujo_relativo.png")
print("Saved mediciones_tiempos_flujo.csv")
