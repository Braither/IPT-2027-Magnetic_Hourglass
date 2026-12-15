#!/usr/bin/env python3
"""
plot_style.py

Reusable styling module to reproduce scientific publication-quality figures
(astroparticle physics style):
    - Serif typography (LaTeX / Computer Modern style)
    - Clean white background, crisp axes (thin black spines)
    - Main panel + ratio panel ("ratio to <reference>") underneath
    - Primary particle coloring scheme (blue = Fe, red = p)
    - Hadronic interaction model linestyles (solid / dotted / dashed)
    - Dash-dot reference line at ratio = 1.0

Typical usage:

    from paper_plot_style import (
        MODEL_LINESTYLES,
        PARTICLE_COLORS,
        apply_paper_style,
        make_ratio_figure,
    )

    apply_paper_style()
    fig, ax_main, ax_ratio = make_ratio_figure()
    ...

Based on reference plots comparing Sibyll 2.1 / QGSJet-II.04 / EPOS-LHC
(N_mu vs primary energy).
"""

import matplotlib as mpl
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------
# PALETTES AND STYLES
# --------------------------------------------------------------------------

# Color scheme by primary particle species -- plain red/blue (NOT
# pastel, unlike SEASON_COLORS/MODEL_COLORS below: species color needs
# to read clearly even against several other dashed/pastel lines on the
# same axes, e.g. the CORSIKA-vs-MCEq comparison).
PARTICLE_COLORS = {
    "Fe": "blue",
    "p": "red",
}

# Color scheme by season, used everywhere April/August/January are
# plotted together (spectrum, footprint, fluctuations, FIXHEI, first-
# interaction height, ...). NOT used by atmosphere_temperature.py's
# MONTH_COLORS, which is deliberately kept at January=yellow/April=green/
# August=blue to match Stef's thesis Fig. 2.1 -- that one figure is a
# direct visual comparison against the thesis, not a general seasonal
# color code, so it stays outside this scheme on purpose.
# Color scheme by hadronic model, for plots comparing SIBYLL 2.3e /
# QGSJet-III / EPOS-LHC-R (currently distinguished only by linestyle +
# marker shape in fluctuation_statistics.py's _assign_model_styles --
# this is the color half, for when those plots get updated to also
# color-code by model instead of/in addition to by species). Lookups
# should match case-insensitively on a name prefix (see
# fluctuation_statistics.py's model-name parsing), same convention as
# the rest of this project's model-name handling.
MODEL_COLORS = {
    "SIBYLL 2.3e": "#D4A017",   # burnt/darkened yellow -- plain pastel yellow
                                 # (#FFF176) is nearly invisible on white
    "QGSJet-III": "#81C784",    # pastel green
    "EPOS-LHC-R": "#F48FB1",    # pastel magenta
}

# Month -> (linestyle, marker). SINGLE SOURCE OF TRUTH: both
# fluctuation_statistics.py and footprint_containment_plots.py read this,
# so a month cannot look like one thing in one figure and another thing
# elsewhere.
#
# It is written out explicitly rather than taken from a style cycle on
# purpose. Before 2026-09-08 the fluctuation plots derived it from a
# cycle indexed by SERIES, so the shape a month got depended on how many
# primaries happened to be plotted, and the radius plots hardcoded a
# different answer. Two figures, same month, different marker.
#
# The shapes below are the ones the fluctuation plots have always shown
# (Stef's reference, 2026-09-08): April circle, August triangle up,
# January triangle down.
SEASON_STYLE = {
    "April":   ("-", "o"),
    "August":  ("-.", "^"),
    "January": ((0, (5, 1)), "v"),
}

SEASON_COLORS = {
    "April": "#B39DDB",     # pastel purple
    "August": "#4DD0E1",    # pastel cyan
    "January": "#FFB74D",   # pastel orange
}

# Accent palette for plots NOT categorized by primary species, e.g., convergence
# curves SE(c)/c vs. n with multiple energy datasets (3/30/300 PeV) on the
# same axes. Using PARTICLE_COLORS there would be misleading as color would
# encode energy rather than primary particle identity.
ACCENT_COLORS = [
    "#1d4e89",  # navy
    "#7b2d00",  # rust
    "#c8a84b",  # gold
    "#2a9d8f",  # teal
]

# Linestyles by high-energy hadronic interaction model. Extend this dictionary as needed.
# Keys are normalized (lowercase, no separators) and queried via
# get_model_linestyle()/get_model_label(), ensuring compatibility whether the
# CSV inputs read "SIBYLL23E", "Sibyll-2.3e", or "sibyll_23e".
MODEL_LINESTYLES = {
    "sibyll21": "-",
    "sibyll23d": "-",
    "sibyll23e": "-",
    "qgsjetii04": ":",
    "qgsjetiii": ":",
    "eposlhc": "--",
    "eposlhcr": "--",
}

# Publication-grade labels for plot legends.
MODEL_LABELS = {
    "sibyll21": "Sibyll 2.1",
    "sibyll23d": "Sibyll 2.3d",
    "sibyll23e": "Sibyll 2.3e",
    "qgsjetii04": "QGSJet-II.04",
    "qgsjetiii": "QGSJet-III",
    "eposlhc": "EPOS-LHC",
    "eposlhcr": "EPOS-LHC R",
}

# Labels for low-energy hadronic interaction models (e.g., UrQMD vs. FLUKA).
LOW_ENERGY_MODEL_LABELS = {
    "urqmd": "UrQMD",
    "fluka": "FLUKA",
    "gheisha": "GHEISHA",
}


def _normalize_model_name(model: str) -> str:
    """Converts to lowercase and strips separators, e.g., 'SIBYLL-2.3e' -> 'sibyll23e'.

    Strips spaces too. Found missing (tests/test_paper_plot_style.py,
    2026-09) because this project's OWN canonical model names --
    MODELS = ("SIBYLL 2.3e", "QGSJet-III", "EPOS-LHC-R") in
    model_season_grid.py -- use a space, not a dash, for SIBYLL. Without
    stripping it, get_model_label("SIBYLL 2.3e") silently fell through to
    the "unrecognized model" default instead of matching, and three
    separate call sites had grown their own `.replace(" ", "")` in front
    of the call to route around it. Fixed here instead of in each caller."""
    return (str(model).lower().replace("-", "").replace("_", "")
           .replace(".", "").replace(" ", ""))


def get_model_linestyle(model: str) -> str:
    """Returns the line style for `model`, defaulting to '-' if unregistered."""
    return MODEL_LINESTYLES.get(_normalize_model_name(model), "-")


def get_model_label(model: str) -> str:
    """Returns the formatted label for `model`, defaulting to the raw string."""
    return MODEL_LABELS.get(_normalize_model_name(model), model)


def apply_paper_style():
    """
    Configures global matplotlib rcParams so all generated plots default to this style.
    Call once at the entry point of your script or notebook.
    """
    mpl.rcParams.update({
        # Serif font mimicking LaTeX/Computer Modern without requiring a native
        # TeX installation (mathtext.fontset='cm' renders Computer Modern math).
        # Set mpl.rcParams['text.usetex'] = True if full TeX compilation is desired.
        "font.family": "serif",
        "font.serif": ["cmr10", "Computer Modern Roman", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True,

        # Background and spine formatting.
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.edgecolor": "black",
        "axes.linewidth": 1.0,

        # Standard publication typography scaling.
        "font.size": 11,
        "axes.labelsize": 12,
        "legend.fontsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,

        # Ticks directed inward on all four edges.
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,

        "axes.grid": False,

        "lines.linewidth": 1.4,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "none",
        "legend.framealpha": 1.0,

        # Render options.
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def make_ratio_figure(figsize=(6, 5.5), height_ratios=(3, 1)):
    """
    Creates a dual-panel figure (main plot + ratio panel) sharing the X-axis
    with zero vertical spacing. Returns (fig, ax_main, ax_ratio).
    """
    fig, (ax_main, ax_ratio) = plt.subplots(
        nrows=2,
        ncols=1,
        sharex=True,
        figsize=figsize,
        gridspec_kw={"height_ratios": height_ratios, "hspace": 0.0},
    )

    ax_main.set_xscale("log")
    ax_main.set_yscale("log")
    ax_ratio.set_xscale("log")

    # Hide tick labels on upper panel X-axis.
    ax_main.tick_params(labelbottom=False)

    # Unitary ratio reference line.
    ax_ratio.axhline(1.0, color="gray", linestyle="-.", linewidth=1.0, zorder=1)

    return fig, ax_main, ax_ratio


def plot_model_curve(ax, energy, values, model, particle, label=None, **kwargs):
    """
    Plots a curve (energy vs. observable) mapping particle species to color
    and hadronic model to line style.

    - ax: target matplotlib axes.
    - energy, values: data arrays.
    - model: key in MODEL_LINESTYLES (e.g., "sibyll23e").
    - particle: key in PARTICLE_COLORS (e.g., "p" or "Fe").
    - label: explicit label string for legend if provided.
    """
    color = PARTICLE_COLORS.get(particle, "black")
    linestyle = get_model_linestyle(model)
    return ax.plot(
        energy,
        values,
        color=color,
        linestyle=linestyle,
        label=label,
        **kwargs,
    )


def make_model_legend_handles(models):
    """
    Generates black legend handles encoding LINE STYLE (hadronic model)
    for dual-legend figures.
    """
    from matplotlib.lines import Line2D

    return [
        Line2D(
            [0],
            [0],
            color="black",
            linestyle=get_model_linestyle(m),
            label=get_model_label(m),
        )
        for m in models
    ]


def make_particle_legend_handles(particles=("Fe", "p")):
    """
    Generates legend handles encoding COLOR (primary particle species)
    for dual-legend figures.
    """
    from matplotlib.lines import Line2D

    return [
        Line2D([0], [0], color=PARTICLE_COLORS.get(p, "black"), label=p)
        for p in particles
    ]


if __name__ == "__main__":
    # ---------------------------------------------------------------------
    # DEMO: Generates a reference test figure using synthetic data
    # ---------------------------------------------------------------------
    import numpy as np

    apply_paper_style()

    energy = np.logspace(6, 8, 50)  # GeV

    example_data = {
        "sibyll23e": {
            "p": 60 * (energy / 1e6) ** 0.9,
            "Fe": 130 * (energy / 1e6) ** 0.88,
        },
        "qgsjetII04": {
            "p": 63 * (energy / 1e6) ** 0.9,
            "Fe": 140 * (energy / 1e6) ** 0.88,
        },
        "epos-lhc": {
            "p": 58 * (energy / 1e6) ** 0.91,
            "Fe": 120 * (energy / 1e6) ** 0.89,
        },
    }

    reference_model = "sibyll23e"

    fig, ax_main, ax_ratio = make_ratio_figure()

    for model, particles in example_data.items():
        for particle, values in particles.items():
            plot_model_curve(ax_main, energy, values, model, particle)

    for model, particles in example_data.items():
        if model == reference_model:
            continue
        for particle, values in particles.items():
            ref_values = example_data[reference_model][particle]
            ratio = np.array(values) / np.array(ref_values)
            plot_model_curve(ax_ratio, energy, ratio, model, particle)

    ax_main.legend(
        handles=make_model_legend_handles(example_data), loc="upper left"
    )
    ax_ratio.legend(handles=make_particle_legend_handles(), loc="center right")

    ax_main.set_ylabel(r"$\langle N_\mu \rangle\ (E_\mu > 500\ \mathrm{GeV})$")
    ax_ratio.set_ylabel(f"Ratio to\n{get_model_label(reference_model)}")
    ax_ratio.set_xlabel(r"$E\ /\ \mathrm{GeV}$")

    fig.align_ylabels([ax_main, ax_ratio])
    fig.savefig("paper_style_demo.png")
    print("Demo figure saved to 'paper_style_demo.png'.")