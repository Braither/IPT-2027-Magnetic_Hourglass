"""Fit the modified Beverloo relative-flow model to the supplied measurements."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

from plots_style import ACCENT_COLORS, apply_paper_style

FIGURES = Path(__file__).resolve().parent.parent / "figures"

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
CONTROL_TIME_S = 58.5
CONTROL_ERROR_S = 1.0
TIME_ERROR_S = 1.0
DISTANCE_ERROR_CM = 0.5
Z_REF_CM = DISTANCE_CM.min()

TIME_MEAN_S = np.array([np.mean(row) for row in TIMES_S])
TIME_SEM_S = np.array(
    [np.std(row, ddof=1) / np.sqrt(len(row)) for row in TIMES_S]
)
Q_REL = CONTROL_TIME_S / TIME_MEAN_S
TIME_MEAN_ERROR_S = np.sqrt(
    TIME_SEM_S**2
    + np.array([TIME_ERROR_S**2 / len(row) for row in TIMES_S])
)
Q_ERROR = Q_REL * np.sqrt(
    (CONTROL_ERROR_S / CONTROL_TIME_S) ** 2
    + (TIME_MEAN_ERROR_S / TIME_MEAN_S) ** 2
)


def sigmoid(value):
    return 1 / (1 + np.exp(-np.clip(value, -40, 40)))


def decode_free(parameters):
    """Decode bounded amplitudes, exponents, and fitted control time."""
    amplitude_kinematic = 0.999999 * sigmoid(parameters[0])
    amplitude_cohesive = 0.999999 * sigmoid(parameters[1])
    exponent_kinematic = 0.01 + 39.99 * sigmoid(parameters[2])
    exponent_cohesive = 0.01 + 39.99 * sigmoid(parameters[3])
    control_time = 50 + 16 * sigmoid(parameters[4])
    return (
        amplitude_kinematic,
        amplitude_cohesive,
        exponent_kinematic,
        exponent_cohesive,
        control_time,
    )


def model(distance_cm, parameters):
    a_kinematic, a_cohesive, n, m = parameters[:4]
    ratio = Z_REF_CM / np.asarray(distance_cm)
    return np.sqrt(np.maximum(0, 1 - a_kinematic * ratio**n)) * (
        np.maximum(0, 1 - a_cohesive * ratio**m)
    ) ** 2.5


def nelder_mead(objective, initial, step=0.6, max_iterations=2500):
    initial = np.asarray(initial, dtype=float)
    dimension = len(initial)
    simplex = [initial.copy()]
    for axis in range(dimension):
        vertex = initial.copy()
        vertex[axis] += step
        simplex.append(vertex)
    simplex = np.asarray(simplex)
    values = np.asarray([objective(vertex) for vertex in simplex])

    for _ in range(max_iterations):
        order = np.argsort(values)
        simplex = simplex[order]
        values = values[order]
        if (
            np.max(np.abs(simplex[1:] - simplex[0])) < 1e-8
            and np.max(np.abs(values[1:] - values[0])) < 1e-10
        ):
            break

        centroid = simplex[:-1].mean(axis=0)
        reflected = centroid + (centroid - simplex[-1])
        reflected_value = objective(reflected)
        if values[0] <= reflected_value < values[-2]:
            simplex[-1], values[-1] = reflected, reflected_value
            continue
        if reflected_value < values[0]:
            expanded = centroid + 2 * (reflected - centroid)
            expanded_value = objective(expanded)
            if expanded_value < reflected_value:
                simplex[-1], values[-1] = expanded, expanded_value
            else:
                simplex[-1], values[-1] = reflected, reflected_value
            continue

        contracted = centroid + 0.5 * (
            (reflected if reflected_value < values[-1] else simplex[-1])
            - centroid
        )
        contracted_value = objective(contracted)
        if contracted_value < min(reflected_value, values[-1]):
            simplex[-1], values[-1] = contracted, contracted_value
            continue
        simplex[1:] = simplex[0] + 0.5 * (simplex[1:] - simplex[0])
        values = np.asarray([objective(vertex) for vertex in simplex])

    best = int(np.argmin(values))
    return simplex[best], values[best]


def logit(value):
    return np.log(value / (1 - value))


def fit_free_exponents():
    time_sigma = TIME_MEAN_ERROR_S

    def objective(parameters):
        a_kinematic, a_cohesive, n, m, control_time = decode_free(parameters)
        fit_parameters = (a_kinematic, a_cohesive, n, m)
        q_fit = model(DISTANCE_CM, fit_parameters)
        predicted_time = control_time / q_fit
        step = 1e-3
        q_plus = model(DISTANCE_CM + step, fit_parameters)
        q_minus = model(DISTANCE_CM - step, fit_parameters)
        dt_dz = -control_time * (q_plus - q_minus) / (
            2 * step * q_fit**2
        )
        effective_time_sigma = np.sqrt(
            time_sigma**2 + (dt_dz * DISTANCE_ERROR_CM) ** 2
        )
        time_cost = np.sum(
            ((TIME_MEAN_S - predicted_time) / effective_time_sigma) ** 2
        )
        control_cost = ((control_time - CONTROL_TIME_S) / CONTROL_ERROR_S) ** 2
        return time_cost + control_cost

    best = None
    starts = (0.01, 0.1, 0.4)
    exponents = (0.2, 1, 5, 15, 30)
    control_starts = (57, 58, 59)
    for a0 in starts:
        for b0 in starts:
            for n0 in exponents:
                for m0 in exponents:
                    for control0 in control_starts:
                        initial = [
                            logit(a0),
                            logit(b0),
                            logit((n0 - 0.01) / 39.99),
                            logit((m0 - 0.01) / 39.99),
                            logit((control0 - 50) / 16),
                        ]
                        candidate, cost = nelder_mead(
                            objective, initial, max_iterations=3500
                        )
                        if best is None or cost < best[0]:
                            best = (cost, decode_free(candidate))
    return best


def fit_dipolar_exponents():
    """Fit amplitudes and control time with theoretical exponents n=7, m=6."""
    ratio = Z_REF_CM / DISTANCE_CM

    def decode(parameters):
        return (
            0.999999 * sigmoid(parameters[0]),
            0.999999 * sigmoid(parameters[1]),
            50 + 16 * sigmoid(parameters[2]),
        )

    def objective(parameters):
        amplitude_a, amplitude_b, control_time = decode(parameters)
        q_fit = np.sqrt(1 - amplitude_a * ratio**7) * (
            1 - amplitude_b * ratio**6
        ) ** 2.5
        predicted_time = control_time / q_fit
        step = 1e-3
        ratio_plus = Z_REF_CM / (DISTANCE_CM + step)
        ratio_minus = Z_REF_CM / (DISTANCE_CM - step)
        q_plus = np.sqrt(1 - amplitude_a * ratio_plus**7) * (
            1 - amplitude_b * ratio_plus**6
        ) ** 2.5
        q_plus = np.sqrt(np.maximum(0, 1 - amplitude_a * ratio_plus**7)) * (
            np.maximum(0, 1 - amplitude_b * ratio_plus**6)
        ) ** 2.5
        q_minus = np.sqrt(np.maximum(0, 1 - amplitude_a * ratio_minus**7)) * (
            np.maximum(0, 1 - amplitude_b * ratio_minus**6)
        ) ** 2.5
        dt_dz = -control_time * (q_plus - q_minus) / (2 * step * q_fit**2)
        effective_time_sigma = np.sqrt(
            TIME_MEAN_ERROR_S**2
            + (dt_dz * DISTANCE_ERROR_CM) ** 2
        )
        time_cost = np.sum(
            ((TIME_MEAN_S - predicted_time) / effective_time_sigma) ** 2
        )
        return time_cost + ((control_time - CONTROL_TIME_S) / CONTROL_ERROR_S) ** 2

    best = None
    for a0 in (0.03, 0.15, 0.4):
        for b0 in (0.002, 0.05, 0.3):
            for control0 in (57, 58, 59):
                candidate, cost = nelder_mead(
                    objective,
                    [logit(a0), logit(b0), logit((control0 - 50) / 16)],
                    step=0.8,
                )
                if best is None or cost < best[0]:
                    best = (cost, *decode(candidate))
    return best


free_objective, free_parameters = fit_free_exponents()
dipolar_objective, dipolar_a, dipolar_b, dipolar_control = fit_dipolar_exponents()
a_kinematic, a_cohesive, n_fit, m_fit, fitted_control_time = free_parameters
free_curve_parameters = free_parameters[:4]
free_rmse = np.sqrt(
    np.mean((model(DISTANCE_CM, free_curve_parameters) - Q_REL) ** 2)
)
dipolar_curve_parameters = (dipolar_a, dipolar_b, 7, 6)
dipolar_rmse = np.sqrt(
    np.mean((model(DISTANCE_CM, dipolar_curve_parameters) - Q_REL) ** 2)
)

print(
    f"Control time prior: {CONTROL_TIME_S:.1f} +/- {CONTROL_ERROR_S:.1f} s; "
    f"fitted t0={fitted_control_time:.3f} s"
)
print(
    f"Distance uncertainty: +/-{DISTANCE_ERROR_CM:.1f} cm; "
    "timing uncertainty: 1.0 s per measurement"
)
print(f"Free fit amplitudes at z_ref={Z_REF_CM:.2f} cm:")
print(f"  A_kinematic={a_kinematic:.6f}, n={n_fit:.4f}")
print(f"  A_cohesive={a_cohesive:.6g}, m={m_fit:.4f}")
print(f"  relative-flow RMSE={free_rmse:.6f}; objective={free_objective:.3f}")
print(f"Dipolar exponents n=7, m=6: A={dipolar_a:.6f}, "
      f"B={dipolar_b:.6g}, t0={dipolar_control:.3f} s, "
      f"RMSE={dipolar_rmse:.6f}; objective={dipolar_objective:.3f}")

apply_paper_style()
curve_cm = np.linspace(Z_REF_CM, DISTANCE_CM.max(), 700)
curve_ratio = Z_REF_CM / curve_cm
free_curve = model(curve_cm, free_curve_parameters)
dipolar_curve = model(curve_cm, dipolar_curve_parameters)

fig, ax = plt.subplots(figsize=(7.4, 4.8))
ax.errorbar(
    DISTANCE_CM,
    Q_REL,
    xerr=DISTANCE_ERROR_CM,
    yerr=Q_ERROR,
    fmt="o",
    ms=4.5,
    capsize=2,
    color=ACCENT_COLORS[1],
    ecolor=ACCENT_COLORS[1],
    markerfacecolor="white",
    label="Data ($t_0/\\bar{t}$)",
    zorder=3,
)
ax.plot(
    curve_cm,
    free_curve,
    color=ACCENT_COLORS[0],
    linewidth=2,
    label="Fit: free exponents",
)
ax.plot(
    curve_cm,
    dipolar_curve,
    color=ACCENT_COLORS[2],
    linestyle="--",
    linewidth=1.8,
    label="Dipolar exponents ($n=7, m=6$)",
)
ax.axhline(1, color="0.5", linestyle=":", linewidth=1)
ax.text(
    0.04,
    0.95,
    (
        rf"$A_1={a_kinematic:.3f},\ n={n_fit:.2f}$"
        "\n"
        rf"$A_2={a_cohesive:.3g},\ m={m_fit:.1f}$"
        "\n"
        rf"$t_0={fitted_control_time:.2f}\,\mathrm{{s}}$"
    ),
    transform=ax.transAxes,
    va="top",
    bbox={"facecolor": "white", "edgecolor": "0.8", "alpha": 0.93},
)
ax.set(
    xlabel="Distance from magnet centre to orifice, $z$ (cm)",
    ylabel="Relative flow $Q_{rel}=t_0/\\bar{t}$",
    title="Relative-flow fit with free exponents",
    xlim=(8.7, 15.8),
    ylim=(0.84, 1.04),
)
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig(FIGURES / "ajuste_flujo_relativo_exponentes_libres.png", dpi=600)
print("Saved ajuste_flujo_relativo_exponentes_libres.png")

critical_distance_cm = 9.2
limit_curve = (1 - (critical_distance_cm / curve_cm) ** 6) ** 2.5
fig_limit, ax_limit = plt.subplots(figsize=(7.4, 4.8))
ax_limit.plot(
    curve_cm,
    limit_curve,
    color=ACCENT_COLORS[0],
    linewidth=2,
    label=r"Limiting case: $[1-(z_c/z)^6]^{5/2}$",
)
ax_limit.errorbar(
    DISTANCE_CM,
    Q_REL,
    xerr=DISTANCE_ERROR_CM,
    yerr=Q_ERROR,
    fmt="o",
    ms=4.5,
    capsize=2,
    color=ACCENT_COLORS[1],
    ecolor=ACCENT_COLORS[1],
    markerfacecolor="white",
    label="Data ($t_0/\\bar{t}$)",
    zorder=3,
)
ax_limit.axvline(
    critical_distance_cm,
    color="0.5",
    linestyle=":",
    linewidth=1,
    label=r"$z_c=9.2\,\mathrm{cm}$",
)
ax_limit.axhline(1, color="0.65", linestyle="--", linewidth=0.9)
ax_limit.set(
    xlabel="Distance from magnet centre to orifice, $z$ (cm)",
    ylabel="Relative flow $Q_{rel}=t_0/\\bar{t}$",
    title="Limiting case and updated data",
    xlim=(8.6, 15.8),
    ylim=(-0.03, 1.08),
)
ax_limit.legend(loc="lower right", fontsize=8)
fig_limit.tight_layout()
fig_limit.savefig(FIGURES / "comparacion_flujo_limite_experimental_zc_9_2cm.png", dpi=600)
print("Saved comparacion_flujo_limite_experimental_zc_9_2cm.png")
