"""Build an offline-capable evidence viewer and an SVG of the two OGLE events."""

from pathlib import Path
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def table(key):
    return pd.read_csv(key + ".csv")


def build():
    v = table("additional").query('status=="ok"')
    test = table("independent")
    a = table("event_bins")
    p = table("shape").iloc[0]
    b = table("residual64")

    def data(d, columns):
        return d[columns.split()].round(6).values.tolist()

    stars = []
    for name, g in v.groupby("name"):
        t = test[test.name == name].set_index("test")
        stars.append(
            dict(
                name=name,
                raw=float(t.loc["plain", "slope"]),
                adjusted=float(t.loc["mode", "slope"]),
                stable=bool(t.loc["mode", "robust"]),
                sectors=data(g, "t sector response error aperture apError"),
            )
        )
    d = dict(
        stars=stars,
        main=data(a[a.band == "I"], "time loss err"),
        other=data(a[a.band == "V"], "time loss err"),
        short=data(b, "time signal aperture"),
    )
    output = (
        Path("viewer.template")
        .read_text()
        .replace("PAYLOAD", json.dumps(d, allow_nan=False, separators=(",", ":")))
    )
    Path("../../docs/windows.html").write_text(output)
    plt.rcParams.update(
        {"svg.fonttype": "none", "font.size": 10, "svg.hashsalt": "kepleris8817"}
    )
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.35))
    v = a[a.band == "I"]
    w = a[a.band == "V"]
    ax[0].errorbar(
        v.time - 10381.5,
        v.loss * 1000,
        yerr=v.err * 1000,
        fmt="o",
        ms=4,
        color="#21618a",
        label="OGLE I",
    )
    ax[0].scatter(
        w.time - 10381.5,
        w.loss * 1000,
        marker="D",
        s=32,
        color="#b64d1a",
        label="OGLE V",
        zorder=4,
    )
    ax[0].set(
        ylabel="Dimming (millimagnitudes)",
        xlabel="Days from HJD 2460381.5",
        xlim=(-3.1, 3.1),
    )
    ax[0].set_title("March 2024  ·  OGLE", loc="left", fontweight="bold")
    ax[1].plot(
        (b.time - 10046.5) * 24,
        b.signal,
        "o-",
        ms=3,
        lw=1,
        color="#21618a",
        label="Weighted",
    )
    ax[1].plot(
        (b.time - 10046.5) * 24,
        b.aperture,
        ".-",
        ms=3,
        lw=0.8,
        color="#b64d1a",
        label="Aperture",
    )
    ax[1].axvspan(-0.522, 1.22, color="#86b9a9", alpha=0.26, label="OGLE recovery")
    ax[1].set(
        ylabel="Residual loss (electrons per second)",
        xlabel="Hours from HJD 2460046.5",
        xlim=(-12, 12),
    )
    ax[1].set_title("April 2023  ·  TESS sector 64", loc="left", fontweight="bold")
    for a in ax:
        a.spines[["top", "left", "right"]].set_visible(False)
        a.tick_params(length=0, pad=4)
        a.grid(axis="y", color="#d9e2e8", lw=0.7)
        a.set_axisbelow(True)
        a.legend(
            frameon=False,
            fontsize=9,
            ncol=3,
            loc="upper left",
            bbox_to_anchor=(-0.02, -0.18),
        )
    fig.tight_layout(w_pad=2)
    fig.savefig("events.svg", metadata={"Date": None})


if __name__ == "__main__":
    build()
    from comparison import plot

    for f in ["events.svg"]:
        path = Path(f)
        path.write_text(
            "\n".join(l.rstrip() for l in path.read_text().splitlines()) + "\n"
        )
    plot()
