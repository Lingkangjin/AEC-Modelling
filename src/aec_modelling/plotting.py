"""Optional matplotlib helpers (install with ``pip install aec-modelling[plot]``).

Call :func:`use_style` once before plotting to get the figure style used in the
README and the documentation (Times New Roman text, STIX maths, inward ticks).
"""

from __future__ import annotations

import numpy as np

#: Colours of the voltage contributions, shared with the project website.
TERM_COLORS = {"rev": "#2f5d8a", "act": "#c08a1e", "ohm": "#3c8c6e", "tn": "#263238"}

#: Colour ramp for temperature: cold (blue) to hot (red).
COLD, HOT = "#3b6fb6", "#b8402c"

#: Default colour cycle for categorical series.
CYCLE = ["#3b5ba5", "#a2402b", "#2e7d5b", "#7a4e9c", "#c08a1e", "#4a5a60"]

_SERIF = [
    "Times New Roman",
    "Times",
    "Nimbus Roman",
    "Nimbus Roman No9 L",
    "STIXGeneral",
    "DejaVu Serif",
]


def _plt():
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:  # pragma: no cover
        raise ImportError("Plotting requires matplotlib: pip install 'aec-modelling[plot]'") from e
    return plt


def use_style(font: str = "Times New Roman", size: float = 11.0) -> None:
    """Apply the publication style used for the figures of this package.

    Text uses ``font`` (Times New Roman by default, with Times-like fallbacks
    on systems that lack it) and maths uses the matching STIX fonts.
    """
    plt = _plt()
    from cycler import cycler

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": [font, *[f for f in _SERIF if f != font]],
            "mathtext.fontset": "stix",
            "font.size": size,
            "axes.titlesize": size + 0.5,
            "axes.labelsize": size,
            "legend.fontsize": size - 1.5,
            "legend.title_fontsize": size - 1,
            "xtick.labelsize": size - 1,
            "ytick.labelsize": size - 1,
            "axes.linewidth": 0.8,
            "axes.edgecolor": "#263238",
            "axes.labelcolor": "#263238",
            "axes.titleweight": "normal",
            "axes.prop_cycle": cycler(color=CYCLE),
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "xtick.major.size": 4,
            "ytick.major.size": 4,
            "xtick.minor.size": 2,
            "ytick.minor.size": 2,
            "xtick.color": "#263238",
            "ytick.color": "#263238",
            "grid.color": "#d6dcdb",
            "grid.linewidth": 0.6,
            "lines.linewidth": 1.6,
            "lines.markersize": 5,
            "legend.frameon": False,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 200,
        }
    )


def temperature_colors(n: int) -> list:
    """``n`` colours from cold (blue) to hot (red), for series ordered by temperature."""
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("aec_temperature", [COLD, "#7d5a8c", HOT])
    return [cmap(x) for x in (np.linspace(0, 1, n) if n > 1 else [0.0])]


def plot_fit(fit, data, calibration=None, ax=None, j=None, title=None):
    """Measured points vs. fitted polarisation curves, one colour per temperature.

    When ``data`` holds several pressures, each pressure gets its own line style
    and marker, and the model is evaluated at that pressure.

    Parameters
    ----------
    fit : FitResult
    data : DataFrame
        Full dataset (validation points, drawn as circles).
    calibration : DataFrame, optional
        Subset used for calibration (drawn as open squares).
    """
    plt = _plt()
    ax = ax or plt.subplots(figsize=(6, 4.5))[1]
    j = np.linspace(max(1.0, data["j"].min() * 0.5), data["j"].max() * 1.1, 200) if j is None else j
    w = float(data["w"].median()) if "w" in data else None
    pressures = sorted(data["P"].unique()) if "P" in data else [None]
    multi_p = len(pressures) > 1
    temps = sorted(data["T"].unique())
    colors = dict(zip(temps, temperature_colors(len(temps))))
    styles = ["-", "--", ":", "-."]
    markers = ["o", "^", "D", "v"]

    for k, P in enumerate(pressures):
        sub = data if P is None else data[data["P"] == P]
        for T, grp in sub.groupby("T"):
            c = colors[T]
            label = f"{T - 273.15:.1f} °C" + (f", {P:g} bar" if multi_p else "")
            ax.scatter(
                grp["j"],
                grp["V"],
                color=c,
                s=18,
                marker=markers[k % 4],
                alpha=0.85,
                linewidths=0,
                zorder=3,
            )
            ax.plot(j, fit.model.voltage(j, T, P, w), color=c, ls=styles[k % 4], label=label)
    if calibration is not None:
        ax.scatter(
            calibration["j"],
            calibration["V"],
            marker="s",
            s=55,
            facecolors="none",
            edgecolors=TERM_COLORS["tn"],
            linewidths=0.9,
            zorder=4,
            label="calibration points",
        )
    ax.set_xlabel(r"Current density $j$ [mA cm$^{-2}$]")
    ax.set_ylabel(r"Cell voltage $V_\mathrm{cell}$ [V]")
    ax.set_title(title or f"$R^2$ = {fit.evaluate(data)['r2'].iloc[0]:.3f}")
    ax.grid(True)
    ax.legend(loc="upper left", fontsize="small")
    return ax


def plot_overpotentials(model, j, T, ax=None, P=None, w=None):
    """Stacked area plot of reversible, activation and ohmic contributions."""
    plt = _plt()
    ax = ax or plt.subplots(figsize=(6, 4.5))[1]
    df = model.overpotentials(j, T, P, w)
    ax.stackplot(
        df["j"],
        df["V_rev"],
        df["V_act"],
        df["V_ohm"],
        labels=[r"$V_\mathrm{rev}$", r"$V_\mathrm{act}$", r"$V_\mathrm{ohm}$"],
        colors=[TERM_COLORS["rev"], TERM_COLORS["act"], TERM_COLORS["ohm"]],
        alpha=0.9,
        linewidth=0,
    )
    ax.plot(df["j"], df["V_tn"], ls="--", lw=1, color=TERM_COLORS["tn"], label=r"$V_\mathrm{tn}$")
    ax.set_xlabel(r"Current density $j$ [mA cm$^{-2}$]")
    ax.set_ylabel("Voltage [V]")
    ax.set_title(f"Voltage breakdown at {T - 273.15:.0f} °C")
    ax.set_xlim(df["j"].min(), df["j"].max())
    ax.set_ylim(0, None)
    ax.legend(loc="lower right", **({"reverse": True} if _legend_reverse() else {}))
    return ax


def _legend_reverse() -> bool:
    """``Axes.legend(reverse=...)`` exists from matplotlib 3.7."""
    import matplotlib

    major, minor = (int(x) for x in matplotlib.__version__.split(".")[:2])
    return (major, minor) >= (3, 7)
