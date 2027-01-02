"""Targeted attempts to falsify the sampling and shared-frame explanations."""

from event import *


def missing():
    n = "OGLE-LMC-ECL-01166"
    r = catalog().loc[n]
    t, m, s = series(n)
    u, k = witness(n)
    u = u[u >= 6800]
    z = match(u, t)
    h = pd.read_csv("../depth/visibility_trials.csv").iloc[0]
    p = phi(u, r)
    f = phi(t, r)
    out = []
    for cut in [0.05, 0.08, 0.1]:
        w1 = h.width1 * np.sqrt(2 * np.log(h.depth1 / cut))
        w2 = h.width2 * np.sqrt(2 * np.log(h.depth2 / cut))
        on = (dist(p, h.ph1) < w1) | (dist(p, h.ph2) < w2)
        a = (on & z).sum()
        b = (~on & z).sum()
        pv = fisher_exact(
            [[a, sum(on) - a], [b, sum(~on) - b]], alternative="less"
        ).pvalue
        out.append([cut, k, sum(on), a, sum(~on), b, pv, w1 * 2, w2 * 2])
    pd.DataFrame(
        out,
        columns="threshold references expectedEclipse recordedEclipse expectedRest recordedRest pLoss fullWidth1 fullWidth2".split(),
    ).to_csv("completeness.csv", index=False)


def local():
    # Use a common 3-night matched contrast for every eclipsing or ellipsoidal source in the field
    r = catalog().loc[target]
    rows = []
    subcat = catalog()[catalog().field.fillna("").str.startswith("LMC510.")]
    for a in subcat.itertuples():
        t, m, s = series(a.Index)
        j = abs(t - 10381.55) < 32
        if j.sum() < 90:
            continue
        t, m = t[j], m[j]
        side = abs(t - 10381.55) > 3
        if side.sum() < 50:
            continue
        std = 1.4826 * np.median(abs(m[side] - np.median(m[side])))
        y = m - np.median(m[side])
        daily = [y[np.floor(t) == d] for d in [10379, 10380, 10381, 10382, 10383]]
        if min(map(len, daily)) < 4:
            continue
        l, c, b, e, g = [np.median(x) for x in daily]
        # score requires a quiet day on each side and dimming on all three central nights
        rank = (min(c, b, e) - max(abs(l), abs(g))) / max(0.005, std)
        rows.append(
            [
                a.Index,
                np.hypot((a.ra - r.ra) * np.cos(np.radians(r.dec)), a.dec - r.dec)
                * 3600,
                a.I,
                std,
                l,
                c,
                b,
                e,
                g,
                rank,
            ]
        )
    z = pd.DataFrame(
        rows,
        columns="name arcsec I scatter before first middle last after score".split(),
    ).sort_values("score", ascending=False)
    z.to_csv(C / "framepool.csv", index=False)
    z.head(30).to_csv("field_top.csv", index=False, float_format="%.6g")
    print(len(z), sum(z.arcsec < 300), sum(z.I < 16), z.head(3).round(4))


def gaia():
    r = catalog().loc[target]
    a = pd.read_csv(C / "check8817_1", dtype={"source_id": str})
    a["sep"] = 3600 * np.hypot((a.ra - r.ra) * np.cos(np.radians(r.dec)), a.dec - r.dec)
    a = a.sort_values("sep")
    a["fluxRatio"] = 10 ** (-0.4 * (a.phot_g_mean_mag - a.iloc[0].phot_g_mean_mag))
    a.to_csv("neighbours.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    missing()
    local()
    gaia()
