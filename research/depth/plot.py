"""Render a comparison graphic from the derived tables."""

from summary import *
import matplotlib.pyplot as plt


def make():
    y = table("years")
    x = pd.concat([table(k) for k in ["space", "middle", "extra"]])
    x = x[x.error >= 0.1]
    fig, axes = plt.subplots(3, 2, figsize=(10, 8))
    plt.rcParams["svg.fonttype"] = "none"
    for i, name in enumerate(["01166", "29543", "32192"]):
        n = "OGLE-LMC-ECL-" + name
        a, b = axes[i]
        g = y[
            (y.name == n)
            & (y.year < 100)
            & (y.band == "4I")
            & (y.info1 > 0.1)
            & (y.info2 > 0.1)
        ]
        for f, e, c, l, m in [
            ("primary", "e1", "#225b91", "Primary", "o"),
            ("secondary", "e2", "#bd5315", "Secondary", "D"),
        ]:
            a.errorbar(
                2000 + (g.t - 1545) / 365.25,
                100 * g[f],
                100 * g[e],
                fmt=m,
                color=c,
                label=l,
                ms=4,
                lw=1,
            )
        a.set_title(n, loc="left", weight="bold", fontsize=11)
        a.set_ylabel("Flux lost (%)")
        a.set_xlim(2009, 2026)
        if i == 0:
            a.legend(frameon=False, fontsize=9)
        h = x[x.name == n]
        b.errorbar(
            2000 + (h.t - 1545) / 365.25,
            h.response,
            h.error,
            fmt="o",
            color="#11776a",
            ms=4,
            lw=1,
        )
        b.set_xlim(2018, 2026.6)
        b.set_ylabel("TESS signal (e⁻/s)")
        b.set_title(
            ["No clear signal", "Increasing signal", "Decline after the OGLE peak"][i],
            loc="left",
            fontsize=11,
        )
        for ax in [a, b]:
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.grid(axis="y", color="#dee6ec")
            ax.set_axisbelow(True)
            ax.tick_params(length=0, pad=5, labelsize=9)
            ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=5))
    fig.tight_layout(h_pad=2, w_pad=3)
    fig.savefig("comparison.svg", metadata={"Date": None})


if __name__ == "__main__":
    make()
