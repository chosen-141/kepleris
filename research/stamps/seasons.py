"""Use the spacecraft's quarterly roll cycle as a diagnostic for changes in measured depth."""

import pandas as pd
import numpy as np


def main():
    Q = (
        pd.read_csv("../oscillations/quarters.csv")
        .query("kepid==5395645")
        .sort_values("q")
    )
    first, last = Q["first"].values, Q["last"].values
    edges = 0.5 * (last[:-1] + first[1:])
    A = pd.read_csv("transit_events.csv")
    T, P = pd.read_csv("transit_fit.csv").value[:2]
    A["q"] = 1 + np.searchsorted(edges, T + P * (A.c + A.phase))
    A["orientation"] = (A.q - 1) % 4 + 1
    G = (
        A.groupby(["phase", "orientation", "q"])
        .depth.agg(["size", "mean", "sem", "median"])
        .reset_index()
    )
    G.to_csv("seasonal.csv", index=False, float_format="%.8g")
    print(G[G.phase == 0].round(3))
    print(A.groupby(["phase", "orientation"]).depth.agg(["mean", "sem", "size"]))
    # Permute four quarterly means separately within each complete 4-quarter cycle.
    from itertools import permutations, product

    perms = list(permutations(range(4)))
    index = np.array([[(0, 1, 2, 3), *tail] for tail in product(perms, repeat=3)])
    rows = []
    for ph, g in G.groupby("phase"):
        for name in ("mean", "median"):
            x = g.sort_values("q")[name].values[:16].reshape(4, 4)

            def score(X):
                return np.std(X.mean(axis=-2), axis=-1)

            sh = np.take_along_axis(x[None, :, :], index, axis=-1)
            n = int((score(sh) >= score(x) - 1e-10).sum())
            predict = []
            for k in range(4):
                temp = np.delete(x, k, axis=0)
                pred = temp.mean(axis=0)
                predict.append(
                    [np.sum((x[k] - pred) ** 2), np.sum((x[k] - pred.mean()) ** 2)]
                )
            fit, null = np.sum(predict, axis=0)
            rows.append([ph, name, score(x), n, len(sh), n / len(sh), 1 - fit / null])
    F = pd.DataFrame(
        rows,
        columns=[
            "phase",
            "summary",
            "spread",
            "as_large",
            "total",
            "permutation_fraction",
            "year_held_out_mse_reduction",
        ],
    )
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "roll",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "font.size": 11,
        }
    )
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(10.5, 3.75), layout="constrained", width_ratios=(2, 1)
    )
    for o, color in enumerate(["#08635c", "#bb4728", "#2479a7", "#865777"], start=1):
        g = G[(G.phase == 0) & (G.orientation == o)]
        a.errorbar(
            g.q,
            g["mean"],
            g["sem"],
            color=color,
            fmt="o-",
            lw=1.3,
            capsize=3,
            label="Q" + str(o) + " roll",
        )
    a.set(
        xticks=range(1, 18),
        xlabel="Kepler quarter",
        ylabel="IRIS eclipse loss  × 1,000",
        ylim=(0, 5.4),
    )
    a.legend(ncol=4, frameon=False, fontsize=9, loc="lower center")
    a.set_title(
        "A   A repeating depth pattern", loc="left", fontweight="bold", color="#173750"
    )
    f = pd.read_csv("transit_pixel/raw_quarters.csv").query("phase==0")
    b.errorbar(np.arange(5), f.loss, f["sem"], color="#184464", fmt="o", capsize=4)
    b.set(
        xticks=range(5),
        xticklabels=["Q" + str(i) for i in f.q],
        ylabel="Local loss  (electrons/s)",
        ylim=(0, 14),
        xlim=(-0.6, 4.6),
    )
    b.set_title("B   Raw pixel check", loc="left", fontweight="bold", color="#173750")
    for ax in (a, b):
        ax.grid(axis="y", alpha=0.18)
    fig.savefig("roll.svg", metadata={"Date": None})
    print(F)
    F.to_csv("season_tests.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
