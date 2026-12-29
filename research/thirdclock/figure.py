"""A common display of Gaia visit weights and independent Kepler evidence."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from fetch import HERE

navy = "#18364f"
gray = "#50677b"
teal = "#007a73"
rust = "#b84a18"
mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "thirdclock",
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
        "axes.labelpad": 7,
    }
)


def make():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5))
    fig.subplots_adjust(left=0.088, bottom=0.24, top=0.69, right=0.965, wspace=0.32)
    fig.text(
        0.04,
        0.89,
        "Which period explains the deep Gaia observation?",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.04,
        0.813,
        "Gaia DR3 2129761101110003200    /    KIC 11455484 and neighboring aperture KIC 11455491",
        fontsize=11.5,
        color=gray,
    )
    D = pd.read_csv(HERE / "epochs.csv")
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.75, color="#dce6eb")
        ax.axhline(0, lw=0.95, color="#8b9fae")
    a.set_title("Gaia near predicted Kepler eclipses", loc="left", fontsize=12, pad=12)
    for coord, sign, col, label, marker, width in [
        ("primary_h", 0.97, teal, "Primary", "o", 6.252),
        ("secondary_h", 0.89, rust, "Secondary", "D", 6.115),
    ]:
        z = D[abs(D[coord]) <= 11]
        a.errorbar(
            z[coord],
            100 * (z.FG / 2351.4052 - 1),
            yerr=z.e_FG * 100 / 2351.4052,
            fmt=marker,
            color=col,
            ms=6,
            lw=1,
            label=label,
        )
        a.plot(
            [-width / 2, width / 2],
            [sign, sign],
            color=col,
            lw=3,
            transform=a.get_xaxis_transform(),
        )
    a.set(
        xlim=(-11, 11),
        ylim=(-19, 5),
        xlabel="Hours from predicted center",
        ylabel="Relative G flux (%)",
    )
    a.legend(frameon=False, fontsize=9, loc="lower left", bbox_to_anchor=(0, 0.1))
    a.text(0.74, -16.4, "+18 min", ha="left", va="center", weight="bold", color=teal)
    b.set_title("Kepler Q17 at the Gaia period", loc="left", fontsize=12, pad=12)
    F = pd.read_csv(HERE / "fold.csv")
    b.errorbar(
        F.phase, -F.depth, yerr=F["sem"], fmt="o", ms=4, color=navy, elinewidth=0.9
    )
    t = np.linspace(-0.49, 0.49, 600)
    b.plot(
        t,
        -150 * np.exp(-0.5 * (t / 0.0119759245) ** 2),
        ls="--",
        color=rust,
        lw=1.7,
        label="Illustrative 150 ppm eclipse",
    )
    b.set(
        xlabel="Phase from Gaia primary at 0.84954 d",
        ylabel="Relative flux (ppm)",
        xlim=(-0.5, 0.5),
    )
    b.legend(frameon=False, loc="lower left", fontsize=9)
    fig.text(
        0.04,
        0.061,
        "Left bars mark catalog durations. Right points exclude known Kepler eclipses. Error bars show formal errors at left and bin errors at right.",
        fontsize=9,
        color=gray,
    )
    return fig


if __name__ == "__main__":
    make().savefig(HERE / "test.svg", metadata={"Date": None})
