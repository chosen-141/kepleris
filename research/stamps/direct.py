"""Difference unfiltered pipeline FLUX during alternate eclipses and matched flanking times."""

from astrometry import *
from ephemeris import cases


class Direct(Mosaic):
    @lru_cache(4)
    def data(self, i):
        file = next(root.glob(f"kplr{i}-{stamp[self.q]}*.gz"))
        with fits.open(io.BytesIO(gzip.decompress(file.read_bytes()))) as h:
            d = h[1].data
            t = d["TIME"]
            valid = (d["QUALITY"] & ~(128 | 8192) == 0) & np.isfinite(t)
            return (
                d["CADENCENO"][valid].astype(int),
                t[valid].astype(float),
                d["FLUX"][valid].astype("f4"),
            )


def raw():
    E = pd.read_csv("frequencies.csv").query("k==2").set_index("label")
    G = pd.read_csv("gaia.csv", dtype={"source_id": str}).set_index("source_id")
    rows = []
    label = "6791-42"
    target = G.loc["2051294629893394176"]
    f = E.loc[label].f_ref
    for p in pd.read_csv("validation.csv").query("label==@label").itertuples():
        M = Direct("6791", p.q)
        D = np.load(root / f"{label}_{p.q}.npz")
        t, A, X, Y, good = M.cut(p.x, p.y, 3)
        yy = np.floor((t - 850) * f * 2).astype(int)
        series = []
        for k in np.unique(yy):
            # Strong 2f term is close to cosine with negative excursions at 0.25 and 0.75.
            tc = 850 + (0.25 + k * 0.5) / f
            b = t - tc
            u = np.where(abs(b) < 0.015)[0]
            l = np.where((b > -0.095) & (b < -0.045))[0]
            r = np.where((b > 0.045) & (b < 0.095))[0]
            if len(l) < 2 or len(r) < 2 or len(u) < 1:
                continue
            frac = (b[u].mean() - b[l].mean()) / (b[r].mean() - b[l].mean())
            delta = (1 - frac) * A[l].mean(0) + frac * A[r].mean(0) - A[u].mean(0)
            if np.isfinite(delta).all():
                series.append((k, delta))
        K, S = zip(*series)
        S = np.array(S)
        for subset in [0, 1, 2]:
            B = S[np.array(K) % 2 == subset] if subset != 2 else S
            med = np.median(B, axis=0)
            mad = 1.483 * np.median(abs(B - med), axis=0)
            diff = np.mean(np.clip(B, med - 4 * mad, med + 4 * mad), axis=0)
            x, y, w, e = psf(X, Y, diff, good)
            z = (plate(x, y) @ D["beta"])[0]
            epoch = 2009 + (t.mean() + 1) / 365.25 - 2016
            ref = (
                sky_to_xy(target.ra, target.dec)[0]
                + epoch * np.array([target.pmra, target.pmdec]) / 1e3
            )
            u, v = z - ref
            h = (X - p.x) ** 2 + (Y - p.y) ** 2 <= 4
            seriesflux = B[:, h].sum(axis=1)
            rows.append(
                [
                    p.q,
                    subset,
                    len(B),
                    u,
                    v,
                    np.hypot(u, v),
                    w,
                    e,
                    diff[h].sum(),
                    np.median(seriesflux),
                    np.mean(seriesflux > 0),
                ]
            )
        M.data.cache_clear()
    pd.DataFrame(
        rows,
        columns=[
            "q",
            "parity",
            "events",
            "east",
            "north",
            "offset",
            "width",
            "shape_error",
            "core_loss",
            "median_loss",
            "fraction_positive",
        ],
    ).to_csv("direct.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    raw()
