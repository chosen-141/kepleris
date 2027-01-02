"""Evidence strip using only released hourly image differences and OGLE bins."""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path


def plot():
    plt.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "kepleris8817",
            "font.size": 10,
            "text.color": "#142e41",
            "axes.labelcolor": "#365264",
            "xtick.color": "#365264",
            "ytick.color": "#365264",
        }
    )
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.85), sharex=True)
    d = pd.read_csv("kernelbins.csv")
    for a, s, date in zip(
        axs, [2, 39, 0], ["September 2018", "June 2021", "March 2024"]
    ):
        if s:
            v = d[d.sector == s]
            a.scatter(
                v.dt,
                v.loss,
                s=20,
                color="#056b7d",
                edgecolor="white",
                linewidth=0.5,
                zorder=3,
            )
            g = {2: (0.1243, 1.6035), 39: (0.5421, 1.5664)}[s]
            a.axvspan(*g, color="#dde6ec", zorder=0)
            a.text(
                np.mean(g),
                36,
                "gap",
                ha="center",
                va="center",
                color="#536c7e",
                fontsize=9,
            )
            a.set(
                ylim=(-18, 45),
                yticks=[-10, 0, 10, 20, 30, 40],
                ylabel="Flux loss (electrons per second)",
            )
            lab = f"TESS  ·  Sector {s}"
        else:
            v = pd.read_csv("event_bins.csv")
            for band, col, mark in [("I", "#056b7d", "o"), ("V", "#a44922", "D")]:
                b = v[v.band == band]
                a.errorbar(
                    b.time - 10381.591732,
                    b.loss * 1000,
                    b.err * 1000,
                    fmt=mark,
                    ms=4.5,
                    color=col,
                    lw=0.8,
                    label=band,
                )
            a.set(ylim=(-12, 103), ylabel="Dimming (millimagnitudes)")
            a.legend(
                loc="upper left",
                ncol=2,
                frameon=False,
                handletextpad=0.15,
                columnspacing=0.6,
            )
            lab = "OGLE  ·  I and V"
        a.axhline(0, color="#76909d", lw=0.8)
        a.set_title(
            date + "\n" + lab, loc="left", fontweight="bold", fontsize=12, pad=12
        )
        a.set(
            xlim=(-3.4, 3.4), xticks=np.arange(-3, 4), xlabel="Days from trial center"
        )
        a.grid(axis="y", color="#d8e2e6", lw=0.55)
        a.set_axisbelow(True)
        a.tick_params(length=0, pad=5)
        a.spines[:].set_visible(False)
    fig.tight_layout(w_pad=1.8, pad=1.15)
    fig.savefig("spacing.svg", metadata={"Date": None})
    plt.close(fig)
    h = Path("../../docs/windows.html")
    assert "SPACING_GRAPHIC" in h.read_text()
    svg = (
        "\n".join(l.rstrip() for l in Path("spacing.svg").read_text().splitlines())
        + "\n"
    )
    Path("spacing.svg").write_text(svg)
    svg = svg[svg.index("<svg ") :].replace(
        "<svg ",
        '<svg style="width:100%;height:auto;min-width:690px" role="img" aria-label="Dimming before the two TESS gaps compared to the OGLE event" ',
        1,
    )
    h.write_text(h.read_text().replace("SPACING_GRAPHIC", svg))


if __name__ == "__main__":
    plot()
