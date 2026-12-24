"""Make linked publication and browser figures directly from the tables and time series."""

from timing import load, root
import pandas as pd, numpy as np, json
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "stamps",
        "font.family": "DejaVu Sans",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#bbc9d4",
        "axes.labelcolor": "#394d60",
        "xtick.color": "#506780",
        "ytick.color": "#506780",
        "text.color": "#183648",
        "font.size": 10,
        "axes.titleweight": "bold",
    }
)
navy = "#16475f"
teal = "#008478"
orange = "#cc6426"
blue = "#355fc9"


def write(fig, title):
    fig.savefig(title + ".svg", metadata={"Date": None}, bbox_inches="tight")
    fig.savefig(root / (title + ".png"), dpi=105, bbox_inches="tight")
    plt.close(fig)


def render():
    S = pd.read_csv(
        "candidates.csv", dtype={"published_gaia": str, "alternative_gaia": str}
    )
    G = pd.read_csv("gaia.csv", dtype={"source_id": str}).set_index("source_id")
    V = pd.read_csv("validation.csv")
    names = ["V522 Lyr", "V691 Lyr", "09831_9", "07483_9", "KIC 2569880"]
    notes = [
        "Conflicting positions",
        "Gaia recovers the period",
        "2007 position agrees",
        "2007 position agrees",
        "No secure second ID",
    ]
    rows = []
    fig, axs = plt.subplots(
        5,
        3,
        figsize=(12.4, 12.4),
        gridspec_kw={
            "width_ratios": [1.35, 1.05, 2.35],
            "wspace": 0.24,
            "hspace": 0.52,
        },
    )
    fig.text(0.125, 0.956, "Where does the light change?", fontsize=22, weight="bold")
    fig.text(
        0.125,
        0.928,
        "NGC 6791 field    /    Gaia positions and Kepler variable light    /    1 arcsecond = 1/3,600 degree",
        color="#526778",
        fontsize=11,
    )
    fig.text(0.125, 0.899, "Reference and period", weight="bold")
    fig.text(0.356, 0.899, "Sky offset (arcsec)", weight="bold")
    fig.text(0.56, 0.899, "IRIS light curve by folded phase", weight="bold")
    for m, p in enumerate(S.itertuples()):
        info, ax, fold = axs[m]
        g = G.loc[p.published_gaia]
        ref = (
            np.array([g.ra, g.dec])
            - 6.5 * np.nan_to_num([g.pmra / np.cos(np.deg2rad(g.dec)), g.pmdec]) / 3.6e6
        )
        base = (ref - [290.22, 37.77]) * [3600 * np.cos(np.deg2rad(37.77)), 3600]
        components = V[V.label == p.label]
        dx = components.east.to_numpy() - base[0]
        dy = components.north.to_numpy() - base[1]
        alt = None
        if pd.notna(p.alternative_gaia):
            s = G.loc[p.alternative_gaia]
            z = ([s.ra, s.dec] - ref) * [
                3600 * np.cos(np.deg2rad(37.77)),
                3600,
            ] - 6.5 * np.nan_to_num([s.pmra, s.pmdec]) / 1000
            alt = np.round(z, 4).tolist()
        info.axis("off")
        info.text(
            0,
            0.91,
            p.label,
            transform=info.transAxes,
            color=teal,
            fontsize=10,
            weight="bold",
        )
        info.text(
            0, 0.68, names[m], transform=info.transAxes, fontsize=14, weight="bold"
        )
        info.text(
            0,
            0.49,
            "KIC " + str(p.kic) if m < 4 else "Unresolved source",
            transform=info.transAxes,
            color="#506780",
        )
        info.text(
            0, 0.27, f"{p.trial_period_d:.7f} d", transform=info.transAxes, fontsize=12
        )
        info.text(
            0, 0.05, notes[m], transform=info.transAxes, color="#506780", fontsize=9
        )
        for j in range(-2, 3):
            ax.axhline(j, color="#e7ebef", lw=0.65, zorder=-2)
            ax.axvline(j, color="#e7ebef", lw=0.65, zorder=-2)
        ax.scatter(0, 0, marker="x", s=98, color=orange, lw=2)
        if alt:
            ax.scatter(*alt, s=210, facecolors="none", edgecolors=blue, lw=1.5)
        ax.scatter(dx, dy, color=teal, s=26, alpha=0.86, edgecolor="white", lw=0.4)
        ax.set_aspect("equal")
        ax.set(xlim=(2.7, -2.7), ylim=(-2.5, 2.5), xticks=[2, 0, -2], yticks=[-2, 0, 2])
        t, y, _ = load(p.kic)
        phase = ((t - 850) / p.trial_period_d) % 1
        ix = (phase * 80).astype(int)
        z = np.array([np.median(y[ix == k]) for k in range(80)]) * 1000
        bins = (np.arange(80) + 0.5) / 80
        fold.axhline(0, color="#d8e0eb")
        fold.plot(bins, z, "o-", color=navy, lw=1.3, ms=2.3)
        fold.set(xlim=(0, 1), xticks=[0, 0.25, 0.5, 0.75, 1])
        fold.yaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
        if m == 4:
            fold.set_xlabel("Cycle from BKJD 850")
        rows.append(
            dict(
                id=p.label,
                name=names[m],
                kic=str(p.kic),
                period=round(p.trial_period_d, 9),
                pub=p.published_gaia,
                other=p.alternative_gaia if alt else None,
                dx=dx.round(4).tolist(),
                dy=dy.round(4).tolist(),
                alt=alt,
                q=components.q.tolist(),
                fold=z.round(4).tolist(),
                status=notes[m],
            )
        )
    fig.text(0.125, 0.045, "×  Published Gaia star", color=orange, weight="bold")
    fig.text(0.32, 0.045, "○  Alternative star", color=blue, weight="bold")
    fig.text(0.49, 0.045, "●  Quarterly centers", color=teal, weight="bold")
    fig.text(
        0.125,
        0.021,
        "North up, east left. Offsets use the 2009.5 reference positions. Each dot on a light curve is a phase-bin median in 0.001 IRIS flux units.",
        fontsize=9,
    )
    write(fig, "directions")
    Path("../../docs/centers.json").write_text(
        json.dumps(rows, separators=(",", ":")) + "\n"
    )


def site():
    d = pd.read_csv("direct.csv")
    v = pd.read_csv("validation.csv").query('label=="6791-42"')
    g = pd.read_csv("gaia.csv").query('label=="6791-42"').iloc[0]
    U = pd.read_csv("circle.csv")
    fig, axs = plt.subplots(
        2, 2, figsize=(11.8, 8.2), gridspec_kw={"hspace": 0.42, "wspace": 0.31}
    )
    fig.text(
        0.123,
        0.97,
        "KIC 2569880    /    A repeating offset",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.124,
        0.93,
        "Five quarters of Kepler data and an independent imaging check",
        fontsize=11,
        color="#577080",
    )
    sky, loss, ang, vis = axs.ravel()
    sky.set_title("A   Location of missing light", loc="left")
    for i, co in [(0, teal), (1, blue)]:
        A = d[d.parity == i]
        sky.scatter(
            A.east,
            A.north,
            marker=["o", "^"][i],
            s=42,
            color=co,
            label=["Deeper", "Shallower"][i],
        )
        loss.plot(range(5), A.core_loss, "-", marker=["o", "^"][i], color=co, lw=1.3)
    sky.scatter(0, 0, color=orange, s=110, marker="x", lw=2, label="Catalog")
    sky.set(
        xlim=(1.95, -0.35),
        ylim=(-0.25, 1.77),
        xlabel="East (arcsec)",
        ylabel="North (arcsec)",
    )
    sky.legend(frameon=False, loc="lower left", ncols=3, fontsize=8, handlelength=1)
    loss.set_title("B   Alternating depths", loc="left")
    loss.set(
        xticks=range(5),
        xticklabels=["Q1", "Q2", "Q3", "Q4", "Q13"],
        ylabel="Mean core loss (electrons / s)",
        ylim=(4.7, 8.5),
    )
    loss.text(0.03, 0.89, "1,316 usable windows", transform=loss.transAxes, color=navy)
    ang.set_title("C   Pan-STARRS residual at fixed radius", loc="left")
    a = U.angle.to_numpy()
    u = (a + 180) % 360 - 180
    ii = u.argsort()
    for col, label, co in [
        ("control_95", "95th percentile", orange),
        ("control_50", "Field median", "#8a9caf"),
        ("target", "Target", navy),
    ]:
        ang.plot(u[ii], U[col].values[ii], color=co, label=label, lw=1.7)
    ang.axvline(0, color=teal, ls=":", lw=1.4)
    ang.set(
        xlabel="Rotation from Kepler direction (degrees)",
        ylabel="Relative contrast",
        xlim=(-180, 180),
        xticks=[-180, -90, 0, 90, 180],
    )
    ang.legend(
        frameon=True,
        edgecolor="none",
        facecolor="white",
        framealpha=0.93,
        fontsize=8,
        loc="upper right",
    )
    vis.set_title("D   Pan-STARRS visits", loc="left")
    V = pd.read_csv("epochs.csv").query("keep==True")
    vis.axvspan(0.44, 0.56, color="#d7eee7")
    for b, col in zip("grizy", ["#346c41", orange, blue, navy, "#8658ab"]):
        W = V[V.b == b]
        vis.scatter(W.phase, 100 * W.resid, color=col, s=21, label=b)
    vis.set(
        xlabel="Phase of the twice-per-orbit signal",
        ylabel="Residual / star (%)",
        xlim=(0, 1),
    )
    vis.legend(frameon=False, ncols=5, fontsize=8, handlelength=1, loc="upper right")
    fig.text(
        0.125,
        0.004,
        "The directional excess warrants follow-up. Individual ground-based visits do not establish an eclipse in the shaded window.",
        fontsize=10,
    )
    write(fig, "offset")


if __name__ == "__main__":
    render()
    site()
