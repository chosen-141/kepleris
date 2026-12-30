"""Regenerate publication figures using only release tables."""

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ink = "#152d47"
blue = "#1663a3"
teal = "#00766d"
orange = "#b94722"
muted = "#4c657a"
bar = "#a3baca"
mpl.rcParams.update(
    {
        "font.size": 10,
        "svg.fonttype": "none",
        "svg.hashsalt": "Kepler100",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#aabfcc",
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
        "text.color": ink,
        "axes.labelcolor": muted,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.titlelocation": "left",
        "axes.titlepad": 12,
        "axes.titlesize": 11,
        "axes.labelpad": 7,
        "legend.frameon": False,
    }
)


def save(f, n):
    f.savefig(n + ".svg", metadata={"Date": None})
    if os.getenv("PREV"):
        f.savefig(Path(os.environ["PREV"]) / (n + ".png"), dpi=100)
    plt.close(f)


def base(f, x, h, sub):
    f.text(x, 0.949, h, weight="bold", fontsize=17)
    f.text(x, 0.906, sub, color=muted, fontsize=10.5)


def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#deeaef", linewidth=0.7)
    ax.tick_params(axis="y", length=0)


def evidence():
    f = plt.figure(figsize=(12, 8.3))
    base(
        f,
        0.075,
        "One dip in the light of Kepler-100",
        "KIC 6521045    /    Kepler quarter 4    /    BKJD 389.3235    /    The source remains unresolved.",
    )
    a = f.add_axes([0.075, 0.55, 0.512, 0.257])
    b = f.add_axes([0.684, 0.55, 0.289, 0.257])
    c = f.add_axes([0.075, 0.13, 0.423, 0.246])
    d = f.add_axes([0.632, 0.13, 0.341, 0.246])
    C = pd.read_csv("cadences.csv").query("kic==6521045 and outside==1 and flag==0")
    t = (C.bk.values - 389.3235) * 24
    H = 14.712228
    good = abs(t) < 1.8 * H
    t = t[good]
    C = C.iloc[good]
    y = C[["pdc", "sap"]].to_numpy()

    def profile(t):
        x = t / H
        w = 0.5 / 30

        def A(v):
            a = np.minimum(0.5, np.abs(v))
            return np.sign(v) * (a - 0.5 * np.maximum(0, a - 0.465) ** 2 / 0.035)

        return (A(x + w) - A(x - w)) / (2 * w)

    mat = np.column_stack([t * 0 + 1, t, t * t, profile(t)])
    pars = np.linalg.lstsq(mat, y, rcond=None)[0]
    u = np.linspace(-24, 24, 513)
    a.axvspan(-H / 2, H / 2, color="#e7f3f2")
    for i, (name, col) in enumerate([("Corrected", teal), ("Aperture", blue)]):
        off = -525 * i
        z = -(y[:, i] - mat[:, :3] @ pars[:3, i]) + off
        a.plot(t, z, ".", ms=4.2, color=col, alpha=0.85)
        a.plot(u, -profile(u) * pars[-1, i] + off, color=ink, lw=1.55)
        a.text(-23, off - 215, name, weight="bold", color=col, fontsize=9)
        a.text(-23, off - 304, f"{pars[-1, i]:.0f} ppm", color=ink, fontsize=9)
    a.set(
        xlim=(-24, 24),
        ylim=(-1000, 180),
        xticks=np.arange(-24, 25, 6),
        yticks=[-825, -525, -300, 0],
        yticklabels=["−300", "0", "−300", "0"],
        ylabel="Relative flux (ppm, offset)",
        xlabel="Hours from event center",
    )
    a.set_title("A     Two extractions of the same exposures")
    b.set_title("B     Test at the known RV period")
    r = pd.read_csv("repeats.csv").query('model=="Kepler-100 e"')
    b.axhline(0, color=bar, lw=1)
    b.axhline(r.loc[r.cycle == 0, "pdc"].iloc[0], color=orange, ls="--", lw=1)
    colors = np.where(r.cycle == 0, orange, blue)
    b.scatter(r.cycle, r.pdc, s=27, c=colors)
    b.text(0.05, 0.93, "60.888588 days", transform=b.transAxes, color=muted, fontsize=9)
    b.set(
        xlabel="Orbit relative to the dip",
        ylabel="Local depth (ppm)",
        ylim=(-90, 320),
        xticks=[-4, 0, 4, 8, 12, 16, 20],
        yticks=[-50, 0, 100, 200, 300],
    )
    grid(b)
    c.set_title("C     The inferred depth changes with the baseline")
    R = pd.read_csv("baselines.csv").query("kic==6521045")
    for name, label, col, marker in [
        ("linear", "Linear", orange, "s"),
        ("quad", "Quadratic", blue, "o"),
        ("all", "Quadratic + pointing and field", teal, "^"),
    ]:
        r = R[R.model == name]
        c.errorbar(
            r.width,
            r.pdc,
            yerr=r.pdc_se,
            fmt=marker + "-",
            ms=5,
            color=col,
            label=label,
            lw=1.3,
            capsize=2,
        )
    c.set(
        xticks=[1.8, 2.4, 4, 7],
        ylim=(-65, 397),
        ylabel="Corrected loss (ppm)",
        xlabel="Baseline half-width in event durations",
    )
    grid(c)
    c.legend(loc="upper right", fontsize=8.4)
    d.set_title("D     If the event is a transit on this star")
    z = pd.read_csv("conditional.csv")
    labels = ["Circular", "Circular, 1/P", "Eccentric", "Eccentric, 1/P"]
    rows = z[(z.N == z.N.max()) & (z.kernel == "M32") & (z.prior != "short")]
    for i, r in enumerate(rows.itertuples()):
        d.plot(
            [r.period16, r.period84],
            [3 - i] * 2,
            color=blue,
            lw=3,
            solid_capstyle="round",
        )
        d.scatter([r.period50], [3 - i], color=ink, s=33, zorder=3)
    d.set(
        xlim=(430, 3180),
        ylim=(-0.6, 3.6),
        yticks=[3, 2, 1, 0],
        yticklabels=labels,
        xlabel="Conditional period (days, 16th to 84th percentile)",
        xticks=[500, 1000, 1500, 2000, 2500, 3000],
    )
    grid(d)
    f.text(
        0.075,
        0.035,
        "A–C use local baseline fits. B checks the specific phase of the dip. D uses two period priors and correlated noise. No repeat was established.",
        color=muted,
        fontsize=9.4,
    )
    save(f, "evidence")


def alias_figure():
    f = plt.figure(figsize=(12, 5.6))
    base(
        f,
        0.07,
        "Can a Kepler data gap conceal another transit?",
        "Neighboring stars provide timing proxies for the candidates in Hansen & Dittmann (2026). These diagrams show sampling only.",
    )
    a = f.add_axes([0.07, 0.265, 0.41, 0.49])
    b = f.add_axes([0.589, 0.265, 0.38, 0.49])
    a.set_title("A     Kepler-1897.02    /    342.136-day alias")
    b.set_title("B     Kepler-1811.02    /    515.903-day alias")
    y = pd.read_csv("edge_cadences.csv")
    r = y[(y.period == 342.136) & (y.cycle == -3) & (y.source == 3548044)]
    t = (r.bk - 223.697) * 24
    x = np.linspace(-9, 9, 500)
    a.plot(x, np.clip((0.5 - abs(x / 11.47)) / 0.1, 0, 1), color=blue, lw=2)
    a.axvspan(-5.735, 5.735, color="#eef5fa", zorder=-2)
    for u in t:
        a.plot(
            [u, u],
            [-0.18, -0.04],
            lw=1.4,
            color=orange if abs(u) < (11.47 + 0.49) / 2 else muted,
            clip_on=True,
        )
    a.annotate(
        "Five partial or full\nexposure overlaps",
        xy=(4.43, -0.08),
        xytext=(0.8, 0.25),
        color=orange,
        fontsize=9,
        arrowprops={"arrowstyle": "->", "color": orange},
    )
    a.text(-8.6, 1.15, "Sampling proxy    /    KIC 3548044", color=muted, fontsize=9)
    a.set(
        ylim=(-0.26, 1.33),
        xlim=(-9, 9),
        xlabel="Hours from predicted center at BKJD 223.697",
        yticks=[0, 0.5, 1],
        xticks=np.arange(-9, 10, 3),
        ylabel="Relative transit depth",
    )
    v = pd.read_csv("gaps.csv").query(
        'kic==5005121 and policy=="allSAP" and contact=="quoted" and start<530'
    )
    b.axvspan(515.803, 516.003, color="#c9e9e4")
    for i, r in enumerate(v.itertuples()):
        b.plot([r.start, r.stop], [i, i], lw=6, solid_capstyle="butt", color=teal)
    b.axvline(515.903, color=ink, ls="--", lw=1)
    b.text(515.903, 2.56, "Table 9 range", ha="center", fontsize=9, color=ink)
    b.set(
        ylim=(-0.7, 3.1),
        yticks=range(len(v)),
        yticklabels=["KIC " + str(n) for n in v.source],
        xlabel="Period hidden in all available aperture exposures (days)",
        xlim=(515.74, 516.116),
        xticks=[515.8, 515.9, 516, 516.1],
    )
    b.ticklabel_format(axis="x", useOffset=False)
    b.tick_params(axis="y", length=0)
    f.text(
        0.07,
        0.093,
        "A    Vertical ticks mark exposure centers. The published 11.47 h duration exceeds the gap. The outer contact points carry less information.",
        fontsize=9.2,
        color=muted,
    )
    f.text(
        0.07,
        0.048,
        "B    The table lists an earlier window than the 544-day value in the text. Direct target photometry is needed to check both results.",
        fontsize=9.2,
        color=muted,
    )
    save(f, "windows")


def recovery():
    f = plt.figure(figsize=(11.9, 5.6))
    base(
        f,
        0.069,
        "What gets through the single-event filter?",
        "All percentages and counts use 148 systems. Each test adds one artificial model to the actual observations of each system.",
    )
    a = f.add_axes([0.069, 0.23, 0.35, 0.48])
    b = f.add_axes([0.616, 0.23, 0.347, 0.48])
    a.set_title("A     Long-period transit recovery")
    b.set_title("B     Same timing, different light-curve shapes")
    u = pd.read_csv("benchmark.csv").query('kind=="inject"')
    for col, label, color, m in [
        ("flags", "Initial flag", blue, "o"),
        ("clean", "After shape tests", teal, "s"),
    ]:
        v = u[col].gt(0).groupby(u.radius).mean()
        a.plot(v.index, 100 * v.values, marker=m, color=color, lw=2, label=label)
    a.set(
        xlabel="Injected radius (Earth radii)",
        ylabel="Recovered systems (%)",
        ylim=(0, 100),
        xticks=[2, 3, 4, 6],
    )
    a.legend(loc="lower right", fontsize=9)
    grid(a)
    d = pd.read_csv("stress.csv").groupby("kind")[["flag", "clean"]].sum()
    order = ["planet", "rectangle", "triangle", "spsd", "flare"]
    y = np.arange(len(order))[::-1]
    a0 = d.loc[order, "flag"].values
    a1 = d.loc[order, "clean"].values
    b.barh(y, a0, color="#cedfe8", height=0.59, label="Initial")
    b.barh(y, a1, color=teal, height=0.59, label="After shape tests")
    for i, u, v in zip(y, a0, a1):
        b.text(max(u + 3, 25), i, f"{v} of {u}", va="center", fontsize=9)
    b.set(
        yticks=y,
        yticklabels=[
            "Transit",
            "Rectangular loss",
            "Triangle",
            "Decaying step",
            "Flare",
        ],
        xlim=(0, 178),
        xticks=[0, 37, 74, 111, 148],
        xlabel="Systems flagged before and after shape tests",
    )
    b.tick_params(axis="y", length=0)
    f.text(
        0.069,
        0.073,
        "A    A random orbital phase can fall outside the observing window. B    Labels give survivors out of initially flagged systems.",
        fontsize=9.4,
        color=muted,
    )
    f.text(
        0.069,
        0.029,
        "The filter rejects all tested flares and decaying steps. A rectangular sensitivity loss can still resemble a planetary transit.",
        fontsize=9.4,
        color=muted,
    )
    save(f, "recovery")


if __name__ == "__main__":
    evidence()
    alias_figure()
    recovery()
