"""Check nearby known Kepler EB positions for period aliases. Uses cached data only."""
from pathlib import Path
import argparse
from io import StringIO
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, search_around_sky
import astropy.units as u


def cross(cache, output):
    stars = pd.read_csv(output / "catalog_rank.csv").merge(pd.read_csv(cache / "pairs.csv"))
    raw = (cache / "check1").read_text().split("#Table", 2)[1].splitlines()
    rows = [line for line in raw[1:] if line.strip() and not line.startswith("#") and "\t" in line]
    eb = pd.read_csv(StringIO("\n".join(rows[:1]+rows[3:])), sep="\t")
    for col in ["KIC", "_RA", "_DE", "Per"]:
        eb[col] = pd.to_numeric(eb[col], errors="coerce")
    eb = eb.dropna(subset=["KIC", "_RA", "_DE", "Per"])
    print(f"{len(eb)} catalogue entries with position and period")
    i, j, sep, _ = search_around_sky(SkyCoord(stars.ra, stars.dec, unit="deg"),
                                    SkyCoord(eb._RA, eb._DE, unit="deg"), 20*u.arcsec)
    result = []
    for n, e, offset in zip(i, j, sep.arcsec):
        source, match = stars.iloc[n], eb.iloc[e]
        if source.kepid == match.KIC:
            continue
        for alias in [.5, 1., 2., 3., 4.]:
            f = alias / match.Per
            if all(abs(source[f"frequency_{s}"] - f) <= 1 / source[f"span_{s}"] for s in "ab"):
                result.append([source.kepid, int(match.KIC), round(offset, 3), match.Per, alias])
    print(f"{len(i)} close pairs including self. {len(result)} off-target harmonic matches.")
    data = pd.DataFrame(result, columns=["kepid","nearby_kic","sep_arcsec","eb_period_d","frequency_factor"])
    data.to_csv(output / "catalog_neighbors.csv", index=False)
    if not data.empty:
        draw(cache, output, data, eb, stars)


def draw(cache, output, data, eb, stars):
    """Fold the archived apertures using independent catalog ephemerides."""
    import matplotlib.pyplot as plt
    from .catalog_light import load_curve
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "KEPLERIS",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(len(data), 1, figsize=(7, 2.2*len(data)), squeeze=False,
                             layout="constrained")
    for ax, row in zip(axes[:, 0], data.itertuples()):
        target = stars.loc[stars.kepid.eq(row.kepid)].iloc[0]
        match = eb.loc[(eb.KIC == row.nearby_kic) & (eb.Per == row.eb_period_d)].iloc[0]
        # Kirk BJD0 = BJD - 2400000. Kepler BKJD = BJD - 2454833.
        epoch = float(match.BJD0) - 54833
        x = np.arange(80)/80 - .25
        for q, color in [(int(target.q_a), "#126485"), (int(target.q_b), "#bf4b14")]:
            (t, flux, *_), _ = load_curve(cache, row.kepid, q)
            phase = ((t - epoch) / match.Per + .25) % 1 - .25
            bins = np.floor((phase + .25)*80)
            y = np.array([np.median(flux[bins == i]) if np.any(bins == i) else np.nan
                          for i in range(80)])
            y = 100*(y/np.median(flux) - 1)
            ax.plot(x + .00625, y, lw=1.8, color=color, label=f"Q{q}")
            print(row.kepid, q, "minimum phase", x[np.nanargmin(y)] + .00625)
        ax.set(xlim=(-.25, .75), ylabel="Flux change (%)", xticks=[-.25, 0, .25, .5, .75])
        ax.set_title(f"KIC {row.kepid}   /   binary {row.nearby_kic}  •  {match.Per:.7f} d",
                     fontsize=11, loc="left", color="#19364a")
        ax.grid(axis="x", color="#bccad1", lw=.6)
    axes[0, 0].legend(loc="lower right", ncol=2, frameon=False)
    axes[-1, 0].set_xlabel("Orbital phase of neighboring binary")
    fig.savefig(output / "catalog_blends.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("research"))
    args = parser.parse_args()
    cross(args.cache, args.output)
