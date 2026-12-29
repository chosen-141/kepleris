"""Draw the archival images, independent phase curve and failure tests."""

from predict import *
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import map_coordinates

ink = "#16324d"
green = "#037c70"
rust = "#b94223"
muted = "#557188"
palette = ["#244d9f", "#b14627", "#087669", "#72548f"]
mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "svg.hashsalt": "KIC2569880",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a5b6c1",
        "axes.labelcolor": ink,
        "xtick.color": muted,
        "ytick.color": muted,
        "text.color": ink,
        "axes.titlecolor": ink,
        "axes.titleweight": "bold",
    }
)


def image(p):
    with fits.open(cache / (p.frame + ".fits")) as F:
        w = WCS(F[4].header, F)
        h = F[4].data
        y, x = np.mgrid[0:143, 0:143]
        dx = (71 - x) / 32
        dy = (y - 71) / 32
        u, v = w.all_world2pix((gx + dx / sx), (gy + dy / 3600), 0)
        pix = map_coordinates(h, [v, u], order=1)
        return np.arcsinh(
            (pix - np.median(pix)) / (4 * np.median(abs(pix - np.median(pix))))
        )


def main():
    H = pd.read_csv("hst.csv")
    M = np.load(cache / "maps.npz")
    D = load()
    fig = plt.figure(figsize=(11, 8.6))
    gs = fig.add_gridspec(
        3,
        3,
        left=0.08,
        right=0.98,
        bottom=0.083,
        top=0.935,
        wspace=0.23,
        hspace=0.52,
        height_ratios=[1.4, 0.86, 0.86],
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(3)]
    for i, (a, title) in enumerate(
        zip(
            axes,
            [
                "A   Hubble   /   2013",
                "B   Hubble   /   2022",
                "C   Eclipse signal   /   CFHT",
            ],
        )
    ):
        if i < 2:
            a.imshow(
                image(H.iloc[i]),
                extent=[2.234, -2.234, -2.234, 2.234],
                vmin=-0.3,
                vmax=5.4,
                origin="lower",
                interpolation="none",
                cmap="inferno",
            )
        else:
            a.imshow(
                M["griz_band"],
                origin="lower",
                extent=[-2.525, 2.525, -2.525, 2.525],
                interpolation="none",
                cmap="magma",
                vmin=-0.0007,
            )
            a.plot(0, 0, "+", color="white", ms=13, mew=1.3)
        a.add_patch(
            plt.Circle(
                ((ra - gx) * sx, (dec - gy) * 3600),
                0.32,
                fc="none",
                edgecolor="#50fff0",
                lw=1.45,
            )
        )
        a.plot([1.88, 0.88], [-1.76] * 2, "w-", lw=2)
        a.text(1.38, -1.53, "1″", color="white", ha="center")
        a.set_title(title, loc="left", pad=9, fontsize=12)
        a.set(
            xlim=(2.22, -2.22),
            ylim=(-2.22, 2.22),
            xticks=[2, 1, 0, -1, -2],
            yticks=[2, 1, 0, -1, -2],
        )
        a.set_xlabel("East offset  (arcsec)")
        if i == 0:
            a.set_ylabel("North offset  (arcsec)")
        else:
            a.tick_params(labelleft=False)
    amp = pd.read_csv("amplitudes.csv").set_index("filter")
    a = fig.add_subplot(gs[1:, :2])
    phase_grid = np.arange(0, 1.00001, 0.001)
    for b, color in zip("griz", palette):
        p = amp.loc[b]
        v = D[D.b == b]
        a.scatter(
            v.q,
            100 * v.contrast,
            label=b + "   " + str(len(v)),
            s=33,
            edgecolor="white",
            lw=0.55,
            color=color,
            zorder=3,
        )
        a.plot(
            phase_grid,
            100 * (p.maximum - p.amplitude * np.interp(phase_grid, X, Y, period=1)),
            color=color,
            lw=1.6,
        )
    a.set(
        xlim=(0, 1),
        ylim=(0.46, 3.58),
        xticks=np.arange(0, 1.01, 0.125),
        xlabel="Orbital phase   ·   0.513232 days",
        ylabel="Faint star / bright star   (%)",
    )
    a.set_title("D   Resolved ground photometry at Kepler phases", loc="left", pad=10)
    a.legend(
        ncol=4,
        frameon=False,
        loc="lower center",
        fontsize=9,
        handletextpad=0.1,
        columnspacing=1.4,
    )
    a.grid(alpha=0.2)
    b = fig.add_subplot(gs[1, 2])
    c = fig.add_subplot(gs[2, 2])
    r = pd.read_csv("angles.csv")
    theta = (r.angle + 180) % 360 - 180
    m = np.argsort(theta)
    b.plot(theta.iloc[m], 100 * r.loss.iloc[m], color=green, lw=1.7)
    b.scatter(0, 100 * r.loss.iloc[0], color=rust, s=34, zorder=3)
    b.set(
        xlim=(-180, 180),
        xticks=[-180, -90, 0, 90, 180],
        xlabel="Angle from prediction  (deg)",
        ylabel="Loss  (%)",
    )
    b.set_title("E   Test around the star", loc="left")
    z = pd.read_csv("controls.csv")
    c.scatter(100 * z.constant, 100 * z.planted, s=18, color=green)
    c.axvline(1.056, ls="--", color=rust, lw=1.25)
    c.set(
        xlim=(-1.25, 1.25),
        ylim=(-0.2, 2.15),
        xlabel="Constant injection  (%)",
        ylabel="Eclipsing injection  (%)",
    )
    c.set_title("F   Field-star controls", loc="left")
    for ax in (b, c):
        ax.grid(alpha=0.2)
    fig.savefig("evidence.svg", metadata={"Date": None}, dpi=80)
    fig.savefig(cache / "evidence.png", dpi=95)
    plt.close(fig)
    # Project the residuals onto the equatorial grid to provide offline atlas data.
    import json

    A = {
        "period": 1 / R.f_ref,
        "star": [float(gx), float(gy)],
        "pred": [(ra - gx) * sx, (dec - gy) * 3600],
        "orbital_phase": list(X),
        "loss": list(np.round(Y, 5)),
        "curves": {
            b: {
                "baseline": round(amp.loc[b].maximum * 100, 5),
                "depth": round(amp.loc[b].amplitude * 100, 5),
                "points": [
                    [round(r.q, 6), round(100 * r.contrast, 5), r.id, round(r.bk, 5)]
                    for r in D[D.b == b].itertuples()
                ],
            }
            for b in "griz"
        },
        "offset": H[["frame", "east", "north", "to_kepler", "phase"]].to_dict(
            orient="records"
        ),
        "map": np.round(1e5 * M["griz_band"]).astype(int).tolist(),
    }
    Path("atlas.json").write_text(json.dumps(A, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
