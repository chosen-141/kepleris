"""Static survey figures from the compact public tables."""

from series import ROOT
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import argparse

ink, teal, rust, plum, muted = "#16324b", "#037a76", "#ba4b24", "#675298", "#536d7f"
plt.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "three-crests",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
        "axes.edgecolor": "#a6bcc5",
        "axes.labelcolor": ink,
        "axes.titlecolor": ink,
        "text.color": ink,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "legend.frameon": False,
        "legend.fontsize": 9,
    }
)


def data(name):
    return pd.read_csv(ROOT / f"{name}.csv")


def save(fig, title, out):
    for a in fig.axes:
        a.grid(axis="y", alpha=0.17)
        a.tick_params(direction="out", length=3)
    fig.savefig(ROOT / f"{title}.svg", metadata={"Date": None})
    if out:
        fig.savefig(out / f"{title}.png", dpi=100)
    plt.close(fig)


def sequence(out):
    fig = plt.figure(figsize=(11.2, 7.25), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=(1, 1.05))
    a = fig.add_subplot(gs[0, :])
    b = fig.add_subplot(gs[1, 0])
    c = fig.add_subplot(gs[1, 1])
    d = data("profile")
    period = data("rotation").iloc[2].period_min
    for nm, label, color in [
        ("pdc20", "20-second corrected light", teal),
        ("sap120", "2-minute aperture light", ink),
    ]:
        t = d[nm + "_dt"]
        y = d[nm + "_flux"] + 1
        y = y / y[t.between(-120, -15)].median() - 1
        a.plot(t / 60, y * 100, c=color, lw=1.7, label=label)
    for j, (tag, color) in enumerate(zip("ABC", (teal, rust, plum))):
        shift = (148 + period * j) / 60
        a.axvline(shift, ls=":", lw=1.3, c=color, zorder=0, alpha=0.8)
        a.text(shift + 0.42, [236, 72, 45][j], tag, c=color, weight="bold", fontsize=14)
    a.annotate(
        "Initial flash",
        xy=(0, 56),
        xytext=(-1.15, 153),
        arrowprops=dict(arrowstyle="->", color=muted, lw=1),
    )
    a.set(
        xlim=(-1.5, 19.75),
        ylim=(-15, 280),
        xlabel="Hours since BTJD 4183.99055",
        ylabel="Excess above local baseline (%)",
        xticks=np.arange(0, 20, 2),
        title="TIC 206556679   /   Three broad crests after the initial flash",
    )
    a.legend(loc="upper right")
    a.text(
        9.8,
        148,
        "Measured outside the event\nOne rotation-like cycle ≈ 373.4 min",
        color=muted,
    )
    g = data("phase_data").query('cadence_s==20 and reduction=="pdc"')
    for j, (tag, color) in enumerate(zip("ABC", (teal, rust, plum))):
        a0 = g[g.cycle == j]
        y = a0.y.values
        phase = (a0.bin + 0.5) / 24 - 0.5
        b.plot(
            phase,
            (y - y.min()) / np.ptp(y),
            color=color,
            lw=1.7,
            marker="o",
            ms=3,
            label=tag,
        )
    b.set(
        title="Similar shapes at successive cycles",
        xlabel="Cycle relative to the predicted center",
        ylabel="Scaled flux",
        ylim=(-0.08, 1.24),
        xlim=(-0.5, 0.5),
    )
    b.legend(ncol=3, loc="upper left")
    g = data("replicate").query('method=="y"')
    colors = [teal, rust, plum, ink]
    for shift, (tag, a0), cc in zip(
        [-0.045, -0.015, 0.015, 0.045], g.groupby(["cadence_s", "reduction"]), colors
    ):
        ratios = a0.ratio.to_numpy()
        c.scatter(
            np.arange(3) + shift,
            [1, *ratios],
            color=cc,
            label=f"{tag[0]} s {tag[1].upper()}",
            s=29,
            zorder=3,
        )
    ratio = g.iloc[0].ratio
    c.plot([0, 1, 2], [1, ratio, ratio**2], ls="--", c=muted, lw=1.3)
    c.set_yscale("log")
    c.set(
        title="The third crest exceeds a simple forecast",
        xlabel="Crest",
        ylabel="First-harmonic amplitude / A",
        ylim=(0.006, 1.6),
        xlim=(-0.2, 2.3),
        xticks=[0, 1, 2],
        xticklabels=list("ABC"),
    )
    c.legend(
        loc="upper right", ncol=2, handletextpad=0.1, columnspacing=0.8, fontsize=8.7
    )
    c.annotate(
        "3.25 × prediction",
        xy=(2, 0.0327),
        xytext=(1.3, 0.125),
        arrowprops=dict(arrowstyle="->", color=muted),
    )
    c.annotate(
        "Constant exponential fading",
        xy=(1.96, 0.011),
        xytext=(-0.1, 0.0085),
        color=muted,
        arrowprops=dict(arrowstyle="->", color=muted),
    )
    save(fig, "crests", out)


def bursts(out):
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 3.8), layout="constrained")
    d = data("rapid")
    for ax, tic in zip(axs, [206556679, 67649023]):
        q = d[d.tic == tic]
        for cad, color, marker in [(20, teal, "o"), (120, rust, "s")]:
            u = q[q.cadence_s == cad]
            ax.plot(
                u.minutes,
                100 * u.pdc,
                color=color,
                lw=1.5,
                marker=marker,
                ms=4,
                label=f"{cad} s",
            )
        ax.set(
            title=f"TIC {tic}   /   BTJD {q.btjd.iloc[0]:.5f}",
            xlim=(-3, 6),
            xlabel="Minutes from peak",
            ylabel="Corrected excess (%)",
        )
        ax.legend()
    save(fig, "impulses", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--png", type=Path)
    a = p.parse_args()
    sequence(a.png)
    bursts(a.png)
