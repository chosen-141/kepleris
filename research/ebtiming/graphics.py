"""Two clocks on KIC 11295026, with an explicitly held-out final interval."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from gaia_orbit import shape, fit, target

mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "11295026",
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "text.color": "#13354a",
        "axes.labelcolor": "#13354a",
        "xtick.color": "#3a5466",
        "ytick.color": "#3a5466",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)
ink, teal, orange, light = "#123c55", "#0b7770", "#b75125", "#fdf0df"


def make():
    f = pd.read_csv("weekly.csv")
    t = f.bjd_minus_2400000.to_numpy()
    early = t < 56010
    o = pd.read_csv("orbit.csv").iloc[0]
    fig = plt.figure(figsize=(11.1, 7.5), layout="constrained")
    gs = fig.add_gridspec(3, 2, height_ratios=[0.92, 1.13, 1.10])
    a = fig.add_subplot(gs[0, :])
    b = fig.add_subplot(gs[1, :])
    c = fig.add_subplot(gs[2, 0])
    d = fig.add_subplot(gs[2, 1])

    def L(x):
        return np.column_stack([np.ones(len(x)), (x - 55500) / 365.25])

    def H(x):
        return np.column_stack([L(x), shape(x, o)])

    for u in (a, b):
        u.axvspan(56010, 56400, color=light)
        u.set_xlim(54935, 56400)
        u.set_xticks(np.arange(55000, 56401, 200))
        u.axhline(0, color="#b0c3c8", lw=0.85)
    for lab, col in [("primary", ink), ("secondary", orange)]:
        y = f[lab].to_numpy()
        a.plot(t, y - L(t) @ fit(L(t), y), c=col, lw=1.25, label=lab.capitalize())
    a.set_title(
        "A    The two eclipse times often shift in opposite directions",
        loc="left",
        weight="bold",
        fontsize=12,
    )
    a.set_ylabel("Timing residual (s)")
    a.legend(ncol=2, loc="upper left", frameon=False, fontsize=9)
    a.set_ylim(-430, 510)
    a.set_xticklabels([])
    y = f.average.to_numpy()
    beta = fit(H(t[early]), y[early])
    obs = y - L(t) @ beta[:2]
    x = np.linspace(54940, 56400, 810)
    b.scatter(t[early], obs[early], color=teal, s=10, alpha=0.8, label="First 150 bins")
    b.scatter(
        t[~early], obs[~early], color=orange, s=11, alpha=0.85, label="Later 54 bins"
    )
    b.plot(x, shape(x, o) * beta[-1], lw=2.1, c=ink, label="Gaia shape")
    b.set_title(
        "B    Averaging both eclipses reveals a 500-day variation",
        loc="left",
        weight="bold",
        fontsize=12,
    )
    b.set_xlabel("Barycentric Julian date − 2,400,000")
    b.set_ylabel("Timing residual (s)")
    b.legend(loc="upper left", ncol=3, frameon=False, fontsize=9)
    b.set_ylim(-230, 140)
    g = pd.read_csv("screen.csv").dropna(subset=["r_common"])
    cut = g.KIC != target
    c.hist(abs(g[cut].r_common), bins=np.linspace(0, 1, 41), color=teal)
    c.axvline(abs(g[~cut].r_common.iloc[0]), color=orange, lw=2)
    c.text(
        0.88,
        0.84,
        "KIC 11295026",
        ha="right",
        transform=c.transAxes,
        color=orange,
        weight="bold",
    )
    c.set(
        xlabel="Absolute correlation with the same Gaia orbit",
        ylabel="Other binaries",
        xlim=(0, 1),
    )
    c.set_title(
        "C    Comparison with 973 other stars", loc="left", weight="bold", fontsize=11
    )
    q = pd.read_csv("physical_scales.csv").query('model=="gaia_sign70"')
    q = q[q.quantity.str.startswith("m3_solar_at_")]
    grid = q.quantity.str.split("_").str[-1].astype(float)
    d.fill_between(
        grid, q.p05, q.p95, color="#d4ece8", lw=0, label="5th–95th percentiles"
    )
    d.plot(grid, q.nominal, color=teal, marker="o", lw=1.6, label="Central solution")
    d.set(
        xlabel="Assumed binary mass (solar masses)",
        ylabel="Third mass (solar masses)",
        xticks=grid,
    )
    d.legend(frameon=False, fontsize=8, loc="upper left")
    d.set_title(
        "D    If the time shifts reflect orbital motion",
        loc="left",
        weight="bold",
        fontsize=11,
    )
    for ax in (a, b, c, d):
        ax.grid(axis="y", alpha=0.19)
        ax.set_axisbelow(True)
    fig.savefig("geometry.svg", metadata={"Date": None})


if __name__ == "__main__":
    make()
