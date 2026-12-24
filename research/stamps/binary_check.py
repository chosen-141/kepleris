"""Alias, eclipse shape, timing stability and intensity tests in the V31 direction."""

import numpy as np, pandas as pd
from scipy.optimize import least_squares
from dipfit import raw, group, template


def aliases():
    a = pd.read_csv("residuals.csv")
    print(a.groupby("polarity").repeat.sum())
    b = a.loc[a.repeat & a.polarity.eq("dip")].merge(
        pd.read_csv("iris_spectra.csv")[["kic", "f1"]]
    )
    x, y = b.p / b.published, b.p * b.f1
    b["known_multiple"] = np.round(x * 2) / 2
    b["f1_multiple"] = np.round(y)
    b["pub_match"] = (abs(x - b.known_multiple) < 0.001) & b.known_multiple.between(
        0.5, 20
    )
    b["f1_match"] = (abs(y - b.f1_multiple) < 0.002) & b.f1_multiple.between(1, 20)
    print(b.loc[~(b.pub_match | b.f1_match), ["kic", "p", "published", "f1"]])
    b[
        [
            "kic",
            "p",
            "published",
            "f1",
            "known_multiple",
            "f1_multiple",
            "pub_match",
            "f1_match",
        ]
    ].to_csv("transit_aliases.csv", index=False)
    c = pd.read_csv("iris_receipts.csv").set_index("kic")
    a, b = c.loc[2436988], c.loc[2437060]
    print(3600 * np.hypot((a.ra - b.ra) * np.cos(np.radians(a.dec)), a.dec - b.dec))


def clock():
    t, y = raw()
    T, P, dh, th, *_ = pd.read_csv("transit_fit.csv").value
    d, tau = dh / 24, th / 24

    def solve(data):
        c, x, v = data.T

        def fun(p):
            return p[0] * template(x - p[1], d, tau) + p[2] - v

        return least_squares(
            fun,
            [1, 0, 0],
            loss="soft_l1",
            f_scale=1.5,
            bounds=([0, -0.035, -1], [10, 0.035, 1]),
        ).x

    results = []
    for phase in (0, 0.5):
        data = group(t, y, T, P, phase)
        data = data[abs(data[:, 1]) < 0.105]
        labels = np.floor(data[:, 0] / 27).astype(int)
        subsets = [("all", labels >= 0), ("early", labels < 8), ("late", labels >= 8)]
        if not phase:
            subsets.extend((str(k), labels == k) for k in np.unique(labels))
        for key, m in subsets:
            D = data[m]
            blocks = D[:, 0] // (3 if key.isdigit() else 12)
            estimates = np.array([solve(D[blocks != k]) for k in np.unique(blocks)])
            s = estimates.std(0) * np.sqrt(len(estimates) - 1)
            z = solve(D)
            results.append(
                [
                    phase,
                    key,
                    len(np.unique(D[:, 0])),
                    np.mean(D[:, 0]),
                    z[0],
                    s[0],
                    z[1] * 1440,
                    s[1] * 1440,
                ]
            )
    F = pd.DataFrame(
        results,
        columns=[
            "phase",
            "block",
            "n",
            "cycle",
            "height",
            "err",
            "minutes",
            "minutes_err",
        ],
    )
    print(F.round(3))
    F.to_csv("transit_clock.csv", index=False, float_format="%.9g")


def plot():
    import matplotlib as mpl, matplotlib.pyplot as plt

    mpl.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "v31",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "text.color": "#173750",
            "axes.labelcolor": "#173750",
            "axes.edgecolor": "#9cb3c4",
            "xtick.color": "#35576a",
            "ytick.color": "#35576a",
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.8), layout="constrained")
    C = pd.read_csv("transit_clock.csv")
    V = pd.read_csv("transit_profile.csv")
    T, P, dh, th, *_ = pd.read_csv("transit_fit.csv").value
    teal, ink, orange = "#087c76", "#18374d", "#b74a23"
    for a, (phase, g), label, color in zip(
        ax[0],
        V.groupby("phase"),
        ["A   Primary eclipse", "B   Half an orbit later"],
        [teal, orange],
    ):
        a.errorbar(24 * g.dt, -g["mean"], g.se, fmt=".", ms=7, lw=1, color=color)
        x = np.linspace(-0.12, 0.12, 301)
        h = C.loc[(C.phase == phase) & (C.block == "all")].iloc[0]
        a.plot(
            x * 24,
            -h.height * template(x - h.minutes / 1440, dh / 24, th / 24),
            color=ink,
        )
        a.set(xlabel="Hours from predicted center", ylabel="IRIS change  × 1,000")
        a.set_title(label, loc="left", weight="bold")
    b, a = ax[1]
    g = pd.read_csv("transit_scan.csv")
    b.plot(g.phase, g.ratio, color=teal, lw=1.3)
    b.scatter(0.5, g[g.phase == 0.5].ratio, color=orange, s=34, zorder=4)
    b.set(xlabel="Phase of trial eclipse", ylabel="Fitted loss / block error")
    b.set_title("C   Search away from primary", loc="left", weight="bold")
    g = pd.read_csv("modulation.csv").iloc[1:]
    a.scatter(g.bkjd, g.best_period, s=25 + 150 * g.power, c=teal)
    a.axhline(P, color=orange, ls="--", label="Eclipse period")
    a.axhline(3.2316443, color=ink, ls=":", label="Out-of-eclipse peak")
    a.set(
        xlabel="Kepler time  (BKJD)",
        ylabel="Strongest period  (days)",
        ylim=(3.1, 3.49),
    )
    a.legend(ncol=2, loc="upper left", fontsize=9, frameon=False)
    a.set_title("D   After masking both eclipses", loc="left", weight="bold")
    for a in ax.flat:
        a.grid(axis="y", alpha=0.17)
    for a in ax.flat[:3]:
        a.axhline(0, color=ink, alpha=0.25, lw=0.8)
    fig.savefig("binary.svg", metadata={"Date": None})


if __name__ == "__main__":
    aliases()
    clock()
    plot()
