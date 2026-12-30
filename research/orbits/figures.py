"""Render the public summary plots, using derived data only."""

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
from pathlib import Path

import matplotlib.pyplot as plt

mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "KOI972",
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "axes.labelcolor": "#34425a",
        "text.color": "#182844",
        "xtick.color": "#435571",
        "ytick.color": "#435571",
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)
navy = "#152947"
teal = "#087965"
amber = "#ac4618"
blue = "#296696"


def write(fig, name):
    fig.savefig(name + ".svg", metadata={"Date": None})
    plt.close(fig)
    assert Path(name + ".svg").stat().st_size < 140000


def graph(ax, title):
    ax.set_title(title, fontsize=11, fontweight="bold", loc="left", pad=9)
    ax.grid(axis="y", color="#dce3eb", lw=0.65)
    ax.set_axisbelow(True)


def fold():
    f = pd.read_csv("folded.csv").query("koi==972.02")
    d = (
        pd.read_csv("vetoes.csv")
        .query("test=='target' and method=='main'")
        .set_index("cadence")
    )
    fig = plt.figure(figsize=(11.5, 6.85))
    fig.text(
        0.068,
        0.927,
        "Does the 7.82-day signal recur in TESS?",
        fontsize=21,
        fontweight="bold",
    )
    fig.text(
        0.068,
        0.878,
        "KOI-972.02   /   Frozen Kepler ephemeris   /   The Kepler data overlap. TESS samples later, independent events.",
        fontsize=10.5,
        color="#526683",
    )
    axes = fig.subplots(3, 1, sharex=True)
    fig.subplots_adjust(left=0.085, right=0.77, top=0.785, bottom=0.16, hspace=0.51)
    for idx, (ax, tag, label, color) in enumerate(
        zip(
            axes,
            ["LC", "SC", "TESS"],
            ["Kepler long cadence", "Kepler short cadence", "TESS two-minute cadence"],
            [teal, teal, blue],
        )
    ):
        frame = f[f.cadence == tag]
        r = d.loc[tag]
        graph(ax, label)
        ax.axvspan(-2.8129, 2.8129, color="#ebf0f4", zorder=0)
        ax.axhline(0, color="#8896a7", lw=0.8)
        ax.errorbar(
            frame.hr,
            frame["mean"],
            frame["sem"],
            fmt="o",
            color=color,
            ms=3.4,
            elinewidth=0.9,
            alpha=0.95,
        )
        ax.set_xlim(-7.5, 7.5)
        ax.set_ylim((-176, 155) if idx == 2 else (-60, 41))
        ax.set_xticks(np.arange(-6, 7, 2))
        ax.set_ylabel("Flux (ppm)", fontsize=9)
        ax.text(
            1.04,
            0.73,
            f"{int(r.n)} events",
            transform=ax.transAxes,
            fontsize=10.5,
            color="#526683",
        )
        ax.text(
            1.04,
            0.36,
            f"{r.depth:.1f} ± {r.group_se:.1f} ppm",
            transform=ax.transAxes,
            color=color,
            fontsize=13,
            fontweight="bold",
        )
        ax.text(
            1.04,
            0.05,
            "Depth at fixed phase",
            transform=ax.transAxes,
            fontsize=9,
            color="#526683",
        )
    axes[-1].set_xlabel("Hours from predicted center")
    fig.text(
        0.068,
        0.025,
        "Points show 20-minute mean residuals after local line removal. Bars use event scatter. Depth errors group by quarter or sector.",
        fontsize=9.4,
        color="#526683",
    )
    write(fig, "holdout")


def audit():
    fig = plt.figure(figsize=(11.5, 6.4))
    fig.text(0.065, 0.919, "Checks on KOI-972.02", fontsize=21, fontweight="bold")
    fig.text(
        0.065,
        0.865,
        "The TESS dip depends on processing. Kepler pixels disfavor the nearest listed Gaia source along the measured axis.",
        fontsize=10.5,
        color="#526683",
    )
    gs = fig.add_gridspec(
        2, 2, left=0.11, right=0.965, top=0.742, bottom=0.17, hspace=0.82, wspace=0.44
    )
    ax = fig.add_subplot(gs[0, 0])
    graph(ax, "A   TESS at fixed Kepler phase")
    f = pd.read_csv("vetoes.csv").query(
        "cadence=='TESS' and test=='target' and method!='injected'"
    )
    vals = list(zip(f.depth, f.group_se))
    loc = pd.read_csv("independent.csv")
    vals += list(zip(loc.depth, loc.sector_se))
    for y, (v, e) in enumerate(vals):
        ax.errorbar(
            v, 4 - y, xerr=e, color=blue if y < 3 else amber, fmt="o", ms=5, capsize=3
        )
    ax.axvline(0, color="#8293a8", lw=1)
    ax.set_yticks(
        np.arange(5),
        ["Local quad.", "Local line", "Unmasked", "Aperture", "Main"],
        fontsize=9,
    )
    ax.set_xlim(-5, 95)
    ax.set_ylim(-0.6, 4.6)
    ax.set_xlabel("Depth (ppm)")
    ax = fig.add_subplot(gs[0, 1])
    graph(ax, "B   TESS offset-phase control")
    r = pd.read_csv("shams.csv").query("method=='main' and koi==972.02")
    ax.hist(r.depth, bins=np.arange(-45, 64, 6), color="#8bbac7", edgecolor="white")
    ax.axvline(vals[0][0], color=amber, lw=2)
    ax.text(0.84, 0.81, "Actual phase", transform=ax.transAxes, color=amber, ha="right")
    ax.set_xlabel("Depth (ppm)")
    ax.set_ylabel("Offsets")
    ax = fig.add_subplot(gs[1, 0])
    graph(ax, "C   Kepler eclipse tests")
    r = (
        pd.read_csv("vetoes.csv")
        .query("method=='main' and cadence=='LC'")
        .set_index("test")
    )
    keys = ["odd", "even", "half", "first", "last"]
    for j, k in enumerate(keys):
        v = r.loc[k]
        ax.errorbar(
            v.depth, 4 - j, xerr=v.group_se, fmt="o", color=teal, capsize=3, ms=5
        )
    ax.axvline(0, color="#8293a8", lw=1)
    ax.set_yticks(
        np.arange(5), ["Late", "Early", "Half phase", "Even", "Odd"], fontsize=9
    )
    ax.set_xlim(-5, 50)
    ax.set_ylim(-0.6, 4.6)
    ax.set_xlabel("Long-cadence depth (ppm)")
    ax = fig.add_subplot(gs[1, 1])
    graph(ax, "D   One-dimensional location")
    d = pd.read_csv("localization.csv").query("fit=='all' and train=='difference'")
    p = pd.read_csv("pixel_response.csv").query("source_id==2119765376478022272")
    for i, k in enumerate(["all", "core"]):
        x = d[d["mask"] == k].iloc[0]
        r = p[p["mask"] == k].displacement
        ax.plot([x.q025, x.q975], [i, i], color=teal, lw=3)
        ax.plot([x.center], [i], "o", color=teal, ms=6)
        ax.plot([r.min(), r.max()], [i, i], color=amber, lw=4)
        ax.plot(r, [i] * 3, "s", color=amber, ms=4)
    ax.axvline(0, color="#8293a8", lw=0.8, ls="--")
    ax.set_yticks([0, 1], ["Full stamp", "Aperture"], fontsize=9)
    ax.set_ylim(-0.42, 1.8)
    ax.set_xlim(-0.55, 2.05)
    ax.text(0.19, 0.83, "Observed", transform=ax.transAxes, color=teal, ha="center")
    ax.text(0.79, 0.83, "Gaia model", transform=ax.transAxes, color=amber, ha="center")
    ax.set_xlabel("Offset from primary (detector columns)")
    fig.text(
        0.065,
        0.035,
        "A and C use grouped standard errors. B uses overlapping trials. D shows 95% bootstrap intervals and three Gaussian widths.",
        fontsize=9.4,
        color="#526683",
    )
    write(fig, "checks")


if __name__ == "__main__":
    fold()
    audit()
