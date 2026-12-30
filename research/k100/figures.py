"""Generate vector figures from the released tables."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from pathlib import Path
import os

ink = "#152d44"
faint = "#547189"
green = "#007469"
red = "#c14921"
bg = "#f4f6f8"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 11,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": faint,
        "ytick.color": faint,
        "axes.edgecolor": "#adbbc6",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "svg.fonttype": "none",
        "svg.hashsalt": "kepler100",
    }
)


def grid(title, subtitle):
    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    fig.subplots_adjust(
        left=0.083, right=0.975, top=0.826, bottom=0.105, hspace=0.49, wspace=0.23
    )
    fig.text(0.06, 0.946, title, fontsize=19, fontweight="bold")
    fig.text(0.06, 0.906, subtitle, fontsize=11, color=faint)
    for a in ax.flat:
        a.grid(axis="y", color="#e2e8ee", lw=0.8)
        a.set_axisbelow(True)
        a.tick_params(length=3)
        a.yaxis.set_major_locator(MaxNLocator(5))
    return fig, ax.ravel()


def save(fig, name, capt):
    fig.text(0.06, 0.016, capt, fontsize=9, color=faint)
    fig.savefig(name + ".svg", metadata={"Date": None})
    scratch = Path(os.environ.get("K100", "/tmp"))
    fig.savefig(scratch / (name + ".png"), dpi=95)


def title(ax, s):
    ax.set_title(s, loc="left", fontweight="bold", pad=11)


def k100():
    fig, (a, b, c, d) = grid(
        "Kepler-100  /  The missing light follows one detector column",
        "The short-cadence dip survives a fresh extraction. Its spatial pattern resembles a much larger step four days earlier.",
    )
    z = pd.read_csv("step_series.csv")
    title(a, "A   The initial drop and recovery")
    a.plot(z.t, z.total / 1000 - 1000, lw=1, color=ink)
    a.axvspan(389.028, 389.616, color=red, alpha=0.17, lw=0)
    a.annotate(
        "385.23 BKJD",
        (385.23, 0),
        (385.9, 2.8),
        arrowprops=dict(arrowstyle="->", color=faint),
        color=faint,
    )
    a.text(389.32, 1.1, "Q4 dip", color=red, ha="center")
    a.set(xlabel="Time (BKJD)", ylabel="Aperture (parts per thousand)")
    title(b, "B   Resolved in one-minute measurements")
    x = pd.read_csv("sc10.csv")
    h = (x.t - 389.3217) * 24
    b.plot(h, x.y, ".", ms=4, color=faint)
    b.plot(h, x.model, color=red, lw=2)
    b.axvline((389.29939 - 389.3217) * 24, color=ink, ls="--", lw=1)
    b.text(0.52, 0.90, "Wheel event", transform=b.transAxes, fontsize=9)
    b.set(
        xlabel="Hours from 389.3217 BKJD", ylabel="Detrended flux (ppm)", xlim=(-15, 15)
    )
    title(c, "C   Light outside the central column")
    z = pd.read_csv("column_series.csv")
    t = (z.t - 389.319) * 24
    c.plot(t, z.wing, "o", mec="none", ms=4.5, color=green, label="Measured")
    c.plot(t, -125 * z.box, color=red, lw=2, label="If the star dimmed")
    c.axhline(0, color=ink, lw=0.6)
    c.set(
        xlabel="Hours from 389.319 BKJD",
        ylabel="Flux (ppm of aperture)",
        xlim=(-15, 15),
        ylim=(-215, 215),
    )
    c.legend(loc="lower center", ncol=2, frameon=False, fontsize=9)
    title(d, "D   Compare 316 known transits")
    r = pd.read_csv("real_transits.csv")
    for k, col in [("b", "#8da9be"), ("c", green), ("d", "#4d66a0")]:
        g = r[r.name == "Kepler-100 " + k]
        d.plot(g.total, g.residual, ".", ms=4, color=col, label=k)
    d.plot([312.34], [-97.10], "o", ms=8, color=red)
    d.text(296, -99, "Q4 dip", ha="right", color=red)
    d.axhline(0, color=ink, lw=0.6)
    d.set(
        xlim=(-70, 365),
        ylim=(-120, 116),
        xlabel="Aperture loss (ppm)",
        ylabel="Wing loss minus expected (ppm)",
    )
    d.legend(frameon=False, ncol=3, loc="lower left", handlelength=0.6)
    save(
        fig,
        "evidence",
        "MAST  •  KIC 6521045  •  B shows ten-minute averages  •  C and D use long exposures and a local fit with pointing terms. Time samples are correlated.",
    )


def gaps():
    fig, (a, b, c, d) = grid(
        "What Kepler actually sampled",
        "A five-cadence test for Kepler-1897.02, two empty windows for Kepler-1811.02 and a check on Kepler-199.",
    )
    x = pd.read_csv("shoulder_data.csv")
    for ax, lab, caption in [
        (a, "Q13", "A   Kepler-1897.02  /  measured event"),
        (b, "Q2", "B   342.136 days  /  three cycles earlier"),
    ]:
        title(ax, caption)
        z = x[x.quarter == lab]
        ax.axvspan(-11.47 / 2, 11.47 / 2, color=green, alpha=0.10, lw=0)
        ax.axhline(0, color=ink, lw=0.6)
        ax.plot(z.hours, z.residual_ppm, ".", color=faint, ms=5)
        if lab == "Q2":
            t = z[abs(z.hours) < (11.47 + 0.491) / 2]
            ax.plot(t.hours, t.residual_ppm, "o", mec="none", color=red, ms=5)
            ax.text(0, -2400, "Gap", color=faint, ha="center")
        ax.set(
            xlim=(-12, 12),
            ylim=(-4500, 3400),
            xlabel="Hours from predicted midpoint",
            ylabel="PDCSAP flux (ppm)",
        )
    title(c, "C   Kepler-1811.02  /  no overlap at 515.903 days")
    x = pd.read_csv("aliases.csv").query("kic==5005121 and period==515.903")
    for r in x.itertuples():
        y = 3 - r.cycle
        c.plot(
            24 * np.array([r.before - r.epoch, r.after - r.epoch]),
            [y, y],
            "-|",
            color=faint,
            lw=2,
            ms=16,
        )
        c.plot([-5.02, 5.02], [y, y], color=green, lw=8, solid_capstyle="butt")
    c.axvline(0, lw=0.6, ls="--", color=faint)
    c.set(
        xlim=(-119, 63), ylim=(0.4, 2.65), xlabel="Hours relative to predicted midpoint"
    )
    c.set_yticks([2, 1], ["Cycle 1", "Cycle 2"])
    c.text(
        0.05,
        0.90,
        "Grey = gap      Green = putative transit",
        fontsize=9,
        transform=c.transAxes,
    )
    title(d, "D   Kepler-199  /  a gap-sensitive dip at 1127.13")
    z = pd.read_csv("alias199_data.csv").query("1127<epoch<1128")
    for lab, col in [("SAP", green), ("PDC", red)]:
        m = z[z.flux == lab]
        d.plot(m.day * 24, m.ppm, ".-", ms=4, lw=1, color=col, label=lab)
    d.legend(loc="lower right", frameon=False, ncol=2)
    d.set(xlabel="Hours from 1127.1303 BKJD", ylabel="Relative flux (ppm)")
    save(
        fig,
        "aliases",
        "MAST  •  A and B show the 11.47-hour contact interval  •  C shows surrounding exposures  •  D tests a 336.997-day alias of the published pair.",
    )


if __name__ == "__main__":
    k100()
    gaps()
