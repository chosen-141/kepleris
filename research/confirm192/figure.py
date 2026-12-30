"""Cross-instrument evidence for the fixed 33.339248-day test."""

from photometry import D, clocks
import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "kepler192",
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.edgecolor": "#d2dade",
        "text.color": "#163040",
        "axes.labelcolor": "#394e5e",
        "xtick.color": "#3e5260",
        "ytick.color": "#1d3c4e",
        "axes.spines.left": False,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
    }
)
blue = "#156d88"
orange = "#ba4c25"
dark = "#163040"
gray = "#6b7d86"
teal = "#008577"


def table(name):
    return pd.read_csv(D / (name + ".csv"))


def axis(ax, title, labels, extent, xticks):
    ax.set_title(title, loc="left", fontweight="bold", size=13, pad=18, color=dark)
    y = np.arange(len(labels))[::-1]
    ax.set_ylim(-0.64, len(labels) - 0.35)
    ax.set_yticks(y, labels)
    ax.tick_params(axis="y", length=0, pad=9)
    ax.tick_params(axis="x", length=3)
    ax.set_xlim(*extent)
    ax.set_xticks(xticks)
    ax.xaxis.grid(True, color="#e8edef", lw=1)
    ax.axvline(0, color="#728995", lw=1)
    return y


def point(ax, x, y, se, color, unfilled=False):
    ax.errorbar(
        x,
        y,
        xerr=se,
        capsize=3,
        elinewidth=1.65,
        marker="o",
        mfc="white" if unfilled else color,
        mec=color,
        mew=1.45,
        color=color,
        ms=6,
        zorder=4,
        ls="none",
    )


def main():
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.6))
    fig.subplots_adjust(
        left=0.15, right=0.97, bottom=0.135, top=0.785, hspace=0.61, wspace=0.65
    )
    fig.text(
        0.035,
        0.937,
        "Kepler-192  /  Testing a faint 33.339-day signal",
        weight="bold",
        size=21,
    )
    fig.text(
        0.035,
        0.89,
        "The faint companion contributes little in calibrated pixel fits. The remaining data cannot establish a transit.",
        color=gray,
        size=12,
    )
    x = clocks["B"][-1]
    ax = axes[0, 0]
    y = axis(
        ax,
        "A    Loss assigned to the faint star",
        [
            "All pixels",
            "Aperture only",
            "Empirical image",
            "No pointing fit",
            "Gaia position¹",
        ],
        (-70, 125),
        [-50, 0, 50, 100],
    )
    ax.axvline(x, ls="--", lw=1.25, color=orange)
    ax.text(x, 4.32, "92 ppm", color=orange, ha="center", size=9)
    v = table("source_scores").query("signal=='B' and component=='companion_orth'")
    point(ax, v.depth.values, y[:4], v.off_se.values, blue)
    r = table("crosscheck").query("signal=='B' and component=='companion_orth'").iloc[0]
    point(ax, r["mean"], y[4], r.off_sd, teal)
    ax.set_xlabel("Loss in aperture flux (ppm)")
    ax = axes[0, 1]
    y = axis(
        ax,
        "B    Short-cadence checks",
        ["Orbit 17", "Orbit 20", "Orbit 22", "Orbit 28", "All omitted"],
        (-435, 335),
        [-400, -200, 0, 200],
    )
    ax.axvline(x, ls="--", lw=1.25, color=orange)
    v = table("sc_matched").query("signal=='B'")
    point(ax, v.out.values, y[:4], v.null_sd.values, blue)
    r = table("sc_test").query("signal=='B' and subset=='omitted'").iloc[0]
    point(ax, r["mean"], y[4], r.off_sd, teal)
    ax.set_xlabel("Depth outside retained long cadences (ppm)")
    ax = axes[1, 0]
    y = axis(
        ax,
        "C    Independent TESS photometry",
        ["Trial A", "Trial B", "Trial C", "Planet b", "Planet c", "Planet d"],
        (-790, 2240),
        [-500, 0, 500, 1000, 1500, 2000],
    )
    v = table("fixed_scores").query("dataset=='preferred'")
    point(ax, v.depth.values, y, v.emp_se.values, blue)
    ax.scatter(
        [clocks[k][-1] for k in v.target], y, c=orange, marker="D", s=25, zorder=6
    )
    ax.set_xlabel("TESS depth versus Kepler reference ◆ (ppm)")
    ax = axes[1, 1]
    y = axis(
        ax,
        "D    What could TESS detect?",
        ["Trial A", "Trial B", "Trial C", "Planet b", "Planet c", "Planet d"],
        (-3, 104),
        [0, 25, 50, 75, 100],
    )
    z = table("recovery").groupby("target", sort=False)
    for h, (k, g) in zip(y, z):
        probs = 100 * g.power_p99.values
        ax.plot([probs[0], probs[-1]], [h, h], color="#c5d8df", lw=2)
        ax.scatter(probs[0], h, c=blue, s=43, zorder=4)
        ax.scatter(
            probs[-1],
            h,
            s=39,
            facecolors="white",
            edgecolors=gray,
            linewidths=1.5,
            zorder=4,
        )
    ax.set_xlabel("Recovery at 1% threshold (%)    ● Reference    ○ 2,000 ppm")
    fig.text(
        0.035,
        0.048,
        "Bars show one empirical noise scale. Dashed lines show the Kepler fit.  ¹ The Gaia check uses disjoint training and blank windows.",
        size=10,
        color=gray,
    )
    fig.savefig(D / "evidence.svg", metadata={"Date": None})
    from data import C

    fig.savefig(C / "evidence.png", dpi=85)


if __name__ == "__main__":
    main()
