"""Regenerate all figures directly from the archived derived tables."""

from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import os

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

D = Path(os.environ.get("DYNAMICS", os.environ.get("D", "cache")))
tea = "#00796F"
gold = "#C66430"
blue = "#31648F"
grey = "#607889"
ink = "#122B40"
light = "#D9E6ED"
muted = "#91A8B4"
mpl.rcParams.update(
    {
        "font.size": 10.5,
        "font.family": "DejaVu Sans",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.edgecolor": light,
        "axes.labelcolor": ink,
        "axes.labelpad": 7,
        "xtick.color": grey,
        "ytick.color": grey,
        "text.color": ink,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "svg.fonttype": "none",
        "svg.hashsalt": "kepleris-synodic",
    }
)


def read(n):
    return pd.read_csv(n + ".csv")


def canvas(name, head, sub, small=False):
    fig, axes = plt.subplots(1 if small else 2, 2, figsize=(12, 5.6 if small else 9.6))
    fig.subplots_adjust(
        left=0.088,
        right=0.965,
        bottom=0.19 if small else 0.113,
        top=0.695 if small else 0.818,
        hspace=0.63,
        wspace=0.28,
    )
    fig.text(
        0.043,
        0.95 if small else 0.964,
        "KEPLERIS    /    " + name.upper(),
        fontweight="bold",
        color=tea,
        fontsize=10,
    )
    fig.text(0.043, 0.88 if small else 0.912, head, fontsize=21, fontweight="bold")
    fig.text(0.043, 0.821 if small else 0.873, sub, fontsize=11.5, color=grey)
    for ax in axes.ravel():
        ax.grid(axis="y", color=light, lw=0.75)
        ax.set_axisbelow(True)
        ax.tick_params(pad=5)
    return fig, axes.ravel()


def title(ax, txt):
    ax.set_title(txt, loc="left", fontsize=13.5, fontweight="bold", pad=12)


def save(fig, name, note):
    fig.text(0.043, 0.026, note, fontsize=9.7, color=grey)
    fig.savefig(name + ".svg", metadata={"Date": None})
    if D.exists():
        fig.savefig(D / (name + ".png"), dpi=115)
    plt.close(fig)


def sampling():
    fig, axes = canvas(
        "Detector timing",
        "When two catalogs time the same transit",
        "Subtracting the two measurements cancels the true event time. Their difference tracks the detector sampling phase.",
    )
    allcs = pd.concat([read("clocks_a"), read("clocks_b")])
    models = read("models").set_index("koi")
    for ax, k in zip(axes, [2.01, 13.01]):
        g = allcs[allcs.koi == k].copy()
        m = models.loc[k]
        title(ax, m["name"] + "   ·   " + str(len(g)) + " shared transits")
        ax.axhline(0, color=muted, lw=0.8)
        t = np.linspace(0, 1, 230)
        f = m.trained_sin_s * np.sin(2 * np.pi * t) + m.trained_cos_s * np.cos(
            2 * np.pi * t
        )
        ax.plot(t, f, color=tea, lw=2.8, label="Early fit")
        # Late labels use expected event times at the catalog period.
        # Reconstruct split membership from the early/later chronological order.
        n = int(read("transfer").query("koi==@k").late.iloc[0])
        b = g.sort_values("epoch").tail(n)
        x = b.groupby(np.floor(b.phase * 14)).agg(
            x=("phase", "mean"), delta=("delta_s", "mean"), e=("delta_s", "sem")
        )
        ax.errorbar(
            x.x,
            x.delta,
            yerr=x.e,
            fmt="o",
            mec="white",
            mfc=gold,
            ms=7,
            ecolor=gold,
            elinewidth=1.1,
            label="Later means",
        )
        ax.set(
            xlim=(0, 1),
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xlabel="Fractional cadence at transit center",
            ylabel="Rowe − Holczer  (seconds)",
        )
        ax.set_ylim(-36, 36)
        ax.legend(ncol=2, fontsize=9.3, loc="upper center", frameon=False)
    ax = axes[2]
    title(ax, "Kepler’s orbital motion matters")
    z = read("bary_grid")
    for k in models[models.screen].index:
        ax.plot(z.scale, z["K" + str(k)], color=muted, lw=0.9, alpha=0.55)
    ax.axvline(1, color=grey, ls="--", lw=0.9)
    ax.plot(z.scale, z["mean"], color=tea, lw=3)
    ax.scatter(
        [0, 1], [0.466257, 0.671966], s=50, facecolor=gold, edgecolor="white", zorder=4
    )
    ax.annotate(
        "Mean of nine",
        xy=(1.08, 0.66),
        xytext=(1.63, 0.79),
        color=tea,
        fontsize=10,
        weight="bold",
        arrowprops={"arrowstyle": "-", "color": tea},
    )
    ax.set(
        xlabel="Light travel correction scale  (1 = measured)",
        ylabel="Later weighted error power removed",
        xlim=(-1, 3),
        ylim=(-0.4, 0.9),
        yticks=[-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8],
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax = axes[3]
    title(ax, "Prediction on later events")
    v = read("transfer").query("screen").sort_values("disagreement_late_before_s")
    pos = np.arange(len(v))
    a, b = v.disagreement_late_before_s, v.disagreement_late_after_s
    ax.hlines(pos, b, a, color=light, lw=4)
    ax.scatter(a, pos, facecolor=gold, label="Original", s=42)
    ax.scatter(b, pos, facecolor=tea, label="Residual", s=42)
    ax.set(
        yticks=pos,
        yticklabels=[n.replace("Kepler-", "K-") for n in v.name],
        xlim=(0, 34),
        ylim=(-0.7, 10.35),
        xlabel="Unweighted RMS difference  (seconds)",
    )
    ax.legend(loc="upper center", ncol=2, fontsize=9.2, frameon=False)
    save(
        fig,
        "sampling",
        "Profiles use bins of later observations and errors of their means. Both reductions use the same photons.   •   Rowe et al. 2015 and Holczer et al. 2016",
    )


def pulsator():
    fig, axes = canvas(
        "KOI-972   /   KIC 11013201",
        "Separating stellar oscillations from transit timing",
        "The 7.82-day candidate persists after subtraction of the pulsations. The apparent 37-day timing signal largely disappears.",
    )
    d = read("folds")
    s = read("shapes").query("method=='main'").set_index("koi")
    for ax, k, name in zip(
        axes,
        [972.01, 972.02],
        ["TOI-4588 b   ·   13.119 days", "KOI-972.02   ·   7.822 days"],
    ):
        title(ax, name)
        x = d[d.koi == k]
        v = s.loc[k]
        ax.axhline(0, color=muted, lw=0.8)
        ax.errorbar(
            x.hours,
            x.clean,
            yerr=x.se,
            fmt="o",
            mfc="white",
            mec=tea,
            ms=5,
            ecolor=tea,
            elinewidth=1.1,
        )
        ax.plot(x.hours, x.model, color=ink, lw=2)
        ax.set(
            xlabel="Hours from fitted transit center",
            ylabel="Relative flux  (ppm)",
            xlim=(-7, 7),
            ylim=(-445, 95) if k == 972.01 else (-62, 28),
        )
        ax.text(
            0.5,
            0.90,
            f"{int(v.n)} events   /   {v.depth:.1f} ± {v.depth_se:.1f} ppm",
            transform=ax.transAxes,
            ha="center",
            color=grey,
        )
    ax = axes[2]
    title(ax, "Timing signal at a 37.01-day alias")
    v = (
        read("koi972_response")
        .set_index("series")
        .loc[["hol", "rowe", "raw_fit", "synthetic_fit", "clean_fit"]]
    )
    cols = [grey, grey, blue, gold, tea]
    ax.axvline(0, c=muted, lw=1)
    for j, (row, c) in enumerate(zip(v.itertuples(), cols)):
        ax.errorbar(row.sine_min, 4 - j, xerr=row.sig_sin, fmt="o", c=c, lw=2.5, ms=7)
    ax.set(
        xlim=(-21, 4),
        ylim=(-0.5, 4.5),
        yticks=np.arange(5),
        yticklabels=["Cleaned", "Simulated", "Raw", "Rowe", "Holczer"],
        xlabel="Signed sine coefficient  (minutes)",
    )
    ax = axes[3]
    title(ax, "Testing a 5:3 interaction")
    g = read("pair_11013201")
    z = g.iloc[1:].sort_values("days")
    ax.plot(z.days, z.power, color=blue, lw=1.45)
    ax.axvline(372.53, color=grey, ls="--", lw=1)
    ax.scatter(g.days.iloc[0], g.power.iloc[0], color=gold, s=48, zorder=5)
    ax.annotate(
        "414.57-day beat",
        xy=(414.57, 12),
        xytext=(495, 14.5),
        fontsize=10,
        color=gold,
        arrowprops={"arrowstyle": "-", "color": gold},
    )
    ax.text(
        362,
        5,
        "Kepler year",
        rotation=90,
        color=grey,
        ha="right",
        va="center",
        fontsize=9,
    )
    ax.set(
        xlim=(95, 800),
        ylim=(0, 16),
        xlabel="Trial modulation period  (days)",
        ylabel="Opposite-phase timing power",
    )
    save(
        fig,
        "pulsator",
        "The simulated series adds measured stellar pulsations to a perfectly periodic transit.   •   The 5:3 association weakens after fitting the Kepler year.",
    )


def survey():
    fig, axes = canvas(
        "Adjacent transiting planets",
        "Where the predicted timing signal appears",
        "Scores are averaged within each host. The two reductions overlap and their evidence cannot be counted twice.",
        True,
    )
    p = read("population").query("model=='base' and field=='score'")
    for ax, group, heading in zip(
        axes,
        [["all", "tagged", "untagged"], ["tight", "no_H17", "H17_robust"]],
        ["Main comparisons", "Sensitivity checks"],
    ):
        title(ax, heading)
        ax.axvline(0, c=muted, lw=1)
        for name, col, dy in [("hol", tea, 0.11), ("rowe", gold, -0.11)]:
            v = p[p.timings == name].set_index("group").loc[group]
            ax.errorbar(
                v["mean"],
                2 - np.arange(3) + dy,
                xerr=np.vstack((v["mean"] - v.lo, v.hi - v["mean"])),
                fmt="o",
                color=col,
                ms=6,
                lw=2,
                label="Holczer" if name == "hol" else "Rowe",
            )
        labels = (
            ["All", "Tagged", "Untagged"]
            if group[0] == "all"
            else ["Tight cuts", "No H17", "Robust H17"]
        )
        ax.set(
            yticks=[2, 1, 0],
            yticklabels=labels,
            ylim=(-0.5, 2.7),
            xlabel="Mean signed score with 95% host bootstrap interval",
        )
        ax.legend(loc="upper right", ncol=2, frameon=False, fontsize=9.4)
    save(
        fig,
        "neighbors",
        "H17 refers to Hadden & Lithwick (2017). Catalog tags are incomplete indicators of published measurements.   •   These scores are not masses.",
    )


if __name__ == "__main__":
    sampling()
    pulsator()
    survey()
