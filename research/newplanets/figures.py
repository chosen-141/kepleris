"""Editable vector figures reconstructed only from the compact measurement tables."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from acquire import HERE

navy = "#15334a"
gray = "#50667b"
teal = "#007875"
burnt = "#b94c1d"
blue = "#50529b"
muted = "#dae4eb"
mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "K192",
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": navy,
        "axes.labelcolor": gray,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.titlecolor": navy,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.titleweight": "bold",
        "axes.labelpad": 7.0,
    }
)


def style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=muted, lw=0.65)
    ax.axhline(0, color="#8397a5", lw=0.85, zorder=1)


def save(fig, file):
    fig.savefig(HERE / f"{file}.svg", metadata={"Date": None})
    plt.close(fig)


def profiles():
    F, A = plt.subplots(
        2, 3, figsize=(12.6, 7.25), gridspec_kw={"height_ratios": [1.16, 1]}
    )
    F.subplots_adjust(
        left=0.085, right=0.98, bottom=0.17, top=0.765, hspace=0.53, wspace=0.17
    )
    F.text(
        0.06,
        0.927,
        "Kepler-192   /   Three ways to align the dimmings",
        fontsize=19,
        weight="bold",
    )
    F.text(
        0.06,
        0.874,
        "A used five reserved quarters. B and C were selected after combining the whole mission.",
        color=gray,
        fontsize=12,
    )
    D = pd.read_csv(HERE / "morph192.csv")
    T = pd.read_csv(HERE / "fits192.csv")
    for i, (label, col) in enumerate(zip("ABC", [teal, burnt, blue])):
        r = T[(T.signal == label) & (T.fit == "fixed")].iloc[0]
        ax = A[0, i]
        style(ax)
        g = D[D.trial == label]
        ax.set_title(
            f"{label}     {r.days:.5f} days", color=col, loc="left", pad=8, fontsize=13
        )
        ax.axvspan(-r.hours / 2, r.hours / 2, color=col, alpha=0.095, lw=0)
        ax.errorbar(
            g.hours,
            -g.depth,
            yerr=g.se,
            color=col,
            fmt="o",
            ms=4.3,
            elinewidth=0.85,
            mew=0,
        )
        w = 9 if i < 2 else 5
        ax.set(
            xlim=(-w, w),
            xticks=np.linspace(-w + 1, w - 1, 5),
            xlabel="Hours from prediction",
            ylim=(-310, 240),
            yticks=[-300, -200, -100, 0, 100, 200],
        )
        if i == 0:
            ax.set_ylabel("Relative flux (ppm)")
        else:
            ax.set_yticklabels([])
        E = pd.read_csv(HERE / f"influence{label}.csv")
        a = A[1, i]
        style(a)
        y = E.num / np.sqrt(E.den)
        for m, mark in [(E.check, "D"), (~E.check, "o")]:
            a.scatter(
                E.cycle[m],
                y[m],
                color=col if mark == "o" else "white",
                s=27,
                edgecolor=col,
                linewidth=1.2,
                marker=mark,
                zorder=3,
            )
        a.set(
            xlim=(-1, 45),
            ylim=(-1.7, 4.3),
            yticks=[-1, 0, 1, 2, 3, 4],
            xlabel="Orbit count",
        )
        a.set_title(
            f"{(y > 0).sum()} of {len(y)} events dimmer",
            loc="left",
            color=col,
            fontsize=11,
            pad=8,
        )
        if i == 0:
            a.set_ylabel("Event depth / white error")
        else:
            a.set_yticklabels([])
    F.text(
        0.06,
        0.064,
        "Top   •   Local straight-line detrending, one standard error per bin. Shading marks the original test window.",
        color=gray,
        fontsize=10,
    )
    F.text(
        0.06,
        0.029,
        "Bottom   •   Fixed trapezoid fits include partial windows. Open diamonds mark Q3, Q6, Q9, Q12 and Q15.",
        color=gray,
        fontsize=10,
    )
    save(F, "profiles192")


def times():
    from harmonics82 import REFERENCE, calculate, design, e, t, x, y

    F, (a, b) = plt.subplots(
        1, 2, figsize=(12.6, 5.65), gridspec_kw={"width_ratios": [1, 1.8]}
    )
    F.subplots_adjust(left=0.105, right=0.975, bottom=0.23, top=0.705, wspace=0.34)
    F.text(
        0.057,
        0.908,
        "Kepler-82   /   An exception in the transit timing data",
        fontsize=19,
        weight="bold",
    )
    F.text(
        0.057,
        0.843,
        "Nine of the ten strongest pairs vary in opposite directions at the predicted beat frequency.",
        color=gray,
        fontsize=12,
    )
    T = pd.read_csv(HERE / "timing.csv").iloc[:10].iloc[::-1]
    a.barh(
        np.arange(10),
        T.cosine,
        height=0.64,
        color=np.where(T.kic == 7366258, burnt, teal),
    )
    a.axvline(0, color=gray, lw=0.8)
    a.set(
        yticks=np.arange(10),
        yticklabels=T.kic.astype(str),
        xticks=[-1, -0.5, 0, 0.5, 1],
        xlim=(-1.06, 1.02),
        xlabel="Cosine of phase difference",
    )
    a.text(
        0.51,
        6,
        "Kepler-82",
        color=burnt,
        ha="left",
        va="center",
        fontsize=8.5,
        weight="bold",
    )
    a.set_title("Pair comparison by KIC", loc="left", pad=14)
    style(b)
    b.errorbar(
        t, y, yerr=e, ms=4.5, fmt="o", color=navy, elinewidth=1, label="Timing data"
    )
    for harmonics, s, c, marker in [
        ([], "Pair beat only", gray, "_"),
        ([1, 2, 3], "With 75.732 d harmonics", burnt, "x"),
    ]:
        H = design(x, 1 / REFERENCE, "fixed", harmonics)
        _, residual, _ = calculate(y, np.ones(len(t), bool), H)
        b.plot(t, y - residual, marker, ms=7.5, mew=1.5, color=c, label=s)
    b.set(xlabel="Predicted transit date (BKJD)", ylabel="Timing residual (minutes)")
    b.set_title("Kepler-82 c   /   26 transit times", loc="left", pad=14)
    b.legend(
        frameon=False,
        ncol=3,
        fontsize=9,
        loc="lower left",
        bbox_to_anchor=(-0.03, -0.34),
        columnspacing=0.8,
        handletextpad=0.25,
    )
    F.text(
        0.057,
        0.041,
        "The known exterior planet improves the fit at these dates. Forecasts trained only on the first 17 transits deteriorate.",
        color=gray,
        fontsize=10.3,
    )
    save(F, "timing82")


if __name__ == "__main__":
    profiles()
    times()
