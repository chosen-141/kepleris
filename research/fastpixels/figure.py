"""Reproduce the detector and finite-cap diagnostic with archived summary tables."""

import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from columns import R, P
from cap import project

ink = "#152947"
gray = "#5a6c81"
teal = "#008b82"
red = "#b64323"
blue = "#3563a9"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "svg.fonttype": "none",
        "svg.hashsalt": "cap-v3",
        "font.size": 10,
        "text.color": ink,
        "axes.edgecolor": "#bfccd9",
        "axes.labelcolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)


def finite(t, p):
    i = np.radians(p.inc)
    lat = np.radians(p.lat)
    mu = np.sin(lat) * np.cos(i) + np.cos(lat) * np.sin(i) * np.cos(
        2 * np.pi * (t - 148 - p["shift"]) / P
    )
    v = project(mu, np.radians(p.radius), p.u, 64)
    f = p.slow_fraction
    d = (1 - f) * np.exp(-(t - 148) / p.tau1) + f * np.exp(-(t - 148) / p.tau2)
    c = p.flash_pred / (
        p.flash_projection * ((1 - f) * np.exp(148 / p.tau1) + f * np.exp(148 / p.tau2))
    )
    return v * d * c + p.base + p.slope * (t - 500) / 500


def run():
    dp = pd.read_csv(R / "profile.csv").query("cadence_s==20")
    amps = (
        pd.read_csv(R / "columns.csv")
        .query("cadence_s==20 and cycle==0")
        .set_index("column")
    )
    g = pd.read_csv(R / "fits.csv")
    cp = (
        pd.read_csv(R / "caps.csv")
        .query("omit<0 and T_ref==9000 and inc==45 and u>0")
        .iloc[0]
    )
    fig, ax = plt.subplots(2, 3, figsize=(11, 6.8))
    fig.subplots_adjust(
        left=0.086, right=0.984, top=0.78, bottom=0.11, wspace=0.23, hspace=0.62
    )
    fig.text(
        0.055,
        0.943,
        "TIC 206556679    /    TESS SECTOR 104   •   20 s CADENCE",
        color=teal,
        fontsize=10,
        weight="bold",
    )
    fig.text(
        0.055,
        0.881,
        "Both detector columns trace the same fading sequence",
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.055, 0.821, "Aperture flux by detector column", fontsize=12, weight="bold"
    )
    fig.text(
        0.055, 0.430, "Competing fits to corrected flux", fontsize=12, weight="bold"
    )

    def legend(y, l):
        fig.legend(
            [Line2D([], [], color=c, ls=s, lw=2) for c, s, _ in l],
            [a for _, _, a in l],
            loc="center right",
            bbox_to_anchor=(0.985, y),
            frameon=False,
            ncol=len(l),
            handlelength=2.1,
            columnspacing=1.55,
        )

    legend(0.83, [(teal, "-", "Column 853"), (red, "--", "Column 854")])
    legend(
        0.44,
        [
            (gray, "-", "Data"),
            (blue, "--", "One decay"),
            (red, "-", "Two decays, finite cap"),
        ],
    )
    for k in range(3):
        a, b = ax[:, k]
        center = 148 + k * P
        x = dp["min"] - center
        idx = x.abs() <= 158
        for col, key, clr, ls in [
            ("col853", "left", teal, "-"),
            ("col854", "right", red, "--"),
        ]:
            base = amps.loc[key, "base"]
            a.plot(x[idx], 100 * (dp[col][idx] / base - 1), lw=1.9, color=clr, ls=ls)
        a.text(
            0.015,
            0.88,
            "ABC"[k],
            color=ink,
            fontsize=13,
            weight="bold",
            transform=a.transAxes,
        )
        h = g[g.cycle == k]
        xt = h["min"] - center
        b.plot(xt, 100 * h.y, lw=1, color=gray, marker=".", ms=3, alpha=0.88)
        b.plot(xt, 100 * h.one_limb, color=blue, ls="--", lw=1.85)
        b.plot(xt, 100 * finite(h["min"].values, cp), color=red, lw=2.0)
        for j in [a, b]:
            j.axvline(0, color="#a9b7c7", lw=0.9, ls=":", zorder=0)
            j.grid(axis="y", color="#e5ecf3", lw=0.7)
            j.set_axisbelow(True)
            j.set_xticks([-120, -60, 0, 60, 120])
            j.tick_params(labelsize=9)
            j.set_xlim(-155, 155)
    ax[0, 0].set_ylabel("From local level  (%)")
    ax[1, 0].set_ylabel("From sector median  (%)")
    fig.text(
        0.52,
        0.029,
        "Minutes from 148 + k × 373.387 min after the first flash   •   k = 0, 1, 2",
        ha="center",
        color=gray,
    )
    fig.savefig(R / "detector.svg", metadata={"Date": None})
    if len(sys.argv) > 1:
        fig.savefig(sys.argv[1], dpi=100)


if __name__ == "__main__":
    run()
