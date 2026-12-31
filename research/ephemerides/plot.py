"""Plot the published-curvature test in seconds with fitting interval clearly labelled."""

from pathlib import Path
import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "kepleris-clocks",
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#b4c4c9",
        "font.size": 10,
        "text.color": "#183349",
        "axes.labelcolor": "#183349",
        "xtick.color": "#183349",
        "ytick.color": "#183349",
    }
)
p = pd.read_csv("predictions.csv")
fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.5))
fig.subplots_adjust(left=0.08, bottom=0.24, wspace=0.28, top=0.73, right=0.965)
fig.text(
    0.08,
    0.90,
    "Which timing predictions survive the gap between missions?",
    fontsize=17,
    weight="bold",
)
fig.text(
    0.08,
    0.835,
    "Both predictions use Kepler to set the epoch and period. Each point then uses one TESS sector.",
    fontsize=11,
    color="#476177",
)
for ax, name, model, color in zip(
    axes,
    ["TrES-2 b", "HAT-P-7 b"],
    ["Constant decay rate", "Delay from stellar motion"],
    ["#b3452e", "#067c76"],
):
    d = p[(p.name == name) & (p.variant == "pdc")].sort_values("bkjd")
    u = np.arange(len(d))
    ax.axhline(0, ls="--", color="#869ba7", lw=1.6, label="Constant period")
    ax.plot(u, d.prediction, ls="-", lw=1.8, marker="d", ms=4.7, c=color, label=model)
    ax.errorbar(
        u,
        d.offset,
        yerr=d.error,
        ls="none",
        c="#173b63",
        capsize=3,
        fmt="o",
        mfc="#173b63",
        ms=5.4,
        label="Measured delay",
    )
    ax.set_xticks(u, d.file.str[1:])
    ax.set_title(name, weight="bold", fontsize=13, loc="left")
    ax.set_xlabel("TESS sector (spacing is categorical)", labelpad=9)
    ax.set_ylabel("Observed or predicted delay (s)")
    ax.grid(axis="y", color="#e6edf1", lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
    ax.set_ylim((-104, 88) if name.startswith("T") else (-34, 430))
    ax.legend(
        loc="lower left" if name.startswith("T") else "upper left",
        fontsize=8.8,
        frameon=True,
        framealpha=0.93,
        edgecolor="none",
    )
fig.text(
    0.08,
    0.075,
    "Negative means early. Bars show local measurement errors. Model and ephemeris uncertainty are excluded.",
    fontsize=9.8,
    color="#476177",
)
fig.savefig("transfer.svg", metadata={"Date": None})
p = Path("transfer.svg")
p.write_text("\n".join(l.rstrip() for l in p.read_text().splitlines()) + "\n")
if os.environ.get("W"):
    fig.savefig(Path(os.environ["W"]) / "transfer.png", dpi=104)
