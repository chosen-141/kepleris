"""Plot directly measured raw-pixel scores and profile. See README for units."""

from locate import neighbors, project, QUARTERS, OUT
from joint import saved
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


def draw(cache):
    plt.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "2437884",
            "font.size": 9,
            "axes.spines.right": False,
            "axes.spines.top": False,
        }
    )
    cmap = LinearSegmentedColormap.from_list(
        "map", ["#17243a", "#125664", "#38a492", "#f8dda7"]
    )
    _, z, g = neighbors()
    data = saved(cache, "raw")
    fig, ax = plt.subplots(1, 3, figsize=(10.7, 3.35), layout="constrained")
    x = np.arange(-5.0, 5.01, 0.25)
    E, N = np.meshgrid(x, x)
    xy = np.column_stack([E.ravel(), N.ravel()])
    fits = pd.read_csv(OUT / "joint.csv").query('method=="raw"')
    for a, ph, name in [(ax[0], 0.0, "Primary"), (ax[1], 0.5, "Half phase")]:
        scores = []
        for q in QUARTERS:
            d, k, w = data[q, ph]
            scores.append(w @ project(d, xy, z).T)
        s = np.concatenate(scores).mean(0).reshape(E.shape)
        a.contourf(E, N, s / s.max(), np.linspace(-0.4, 1, 12), cmap=cmap, extend="min")
        a.scatter(
            g.east, g.north, marker="o", s=38, edgecolor="white", facecolor="none", lw=1
        )
        a.scatter(0, 0, s=85, marker="+", color="black", lw=1.45)
        p = fits[fits.phase == ph].iloc[0]
        a.scatter(
            p.east,
            p.north,
            s=24,
            marker="D",
            color="#ac2317",
            edgecolor="white",
            lw=0.7,
        )
        a.set(xlim=(-5, 5), ylim=(-5, 5), aspect="equal", xlabel="East offset (arcsec)")
        a.set_title(
            name + "   /   " + str(p.events) + " windows", loc="left", fontsize=11
        )
    ax[0].set_ylabel("North offset (arcsec)")
    a = ax[2]
    profile = pd.read_csv(OUT / "profile.csv")
    for m, color in [("raw", "#086e74"), ("residual", "#bc543a")]:
        vals = profile[(profile.method == m) & (abs(profile.phase - 0.5) < 0.043)]
        a.errorbar(
            vals.phase,
            vals["mean"],
            yerr=vals["sem"],
            color=color,
            fmt=".-",
            markersize=6,
            capsize=2,
            label=m,
            lw=1.0,
        )
    a.axhline(0, color="#758181", lw=0.8)
    a.axvline(0.5, color="#758181", lw=0.8, ls="--")
    a.set(
        xlabel="Orbital phase",
        ylabel="Fraction of primary loss",
        xticks=[0.46, 0.48, 0.5, 0.52, 0.54],
    )
    a.set_title("Secondary profile", loc="left", fontsize=11)
    a.legend(frameon=False, fontsize=8, loc="upper left")
    fig.savefig(OUT / "signal.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
