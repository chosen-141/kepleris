"""Complement sinusoidal selection with a blind, two-polarity search for brief repeating excursions."""

from localize import *
from scipy.ndimage import uniform_filter1d
from astropy.timeseries import BoxLeastSquares


def seeds(fn):
    D = np.load(fn)
    t = D["t"]
    R = D["res"]
    F = gaussian_filter(R, (0, 0.68, 0.68), mode="constant")
    n, ny, nx = F.shape
    X = F.reshape(n, -1)
    # Difference between central 1, 2 or 4 hours and nearby 14 hours.
    scores = []
    for k in (2, 4, 8):
        y = uniform_filter1d(X, k, axis=0) - uniform_filter1d(X, 28, axis=0)
        y -= np.median(y, axis=0)
        y /= np.maximum(1.0e-6, 1.483 * np.median(abs(y), axis=0))
        polar = []
        for sign in [-1, 1]:
            H = sign * y
            for _ in range(3):
                j = H.argmax(0)
                best = H[j, np.arange(len(j))]
                H[
                    (j[:, None] + np.arange(-16, 17)).clip(0, n - 1),
                    np.arange(len(j))[:, None],
                ] = -np.inf
            polar.append(best.reshape(ny, nx))
        scores.append(polar)
    peaks = np.max(scores, axis=0)
    out = []
    for sign, s in zip([-1, 1], peaks):
        h = fits.Header.fromstring(str(D["header"]))
        for y, x in zip(*np.where((s == maximum_filter(s, size=5)) & (s >= 5.4))):
            out.append(
                dict(
                    tile=int(D["info"][0]),
                    x=x + h["CRVAL1P"],
                    y=y + h["CRVAL2P"],
                    sign=sign,
                    third=s[y, x],
                )
            )
    return out


def box(t, y, sign=-1):
    z = -sign * y
    # Detrend on 12-hour baseline with edge padding.
    z = z - uniform_filter1d(z, 25)
    z /= max(1e-8, 1.483 * np.median(abs(z - np.median(z))))
    B = BoxLeastSquares(t, z)
    trial = B.power(
        1 / np.arange(4, 0.075, -0.0005),
        [0.041, 0.082, 0.123, 0.164],
        oversample=4,
        objective="snr",
    )
    j = np.argmax(trial.power)
    p = trial.period[j]
    d = trial.duration[j]
    e = trial.transit_time[j]
    stat = B.compute_stats(p, d, e)
    lk = stat["per_transit_log_likelihood"]
    cnt = stat["per_transit_count"]
    return dict(
        period=p,
        duration=d,
        epoch=e,
        snr=trial.power[j],
        depth=trial.depth[j],
        nevents=int((cnt >= 2).sum()),
        fraction=lk.max() / max(1.0, lk.sum()),
        odd=stat["depth_odd"][0],
        even=stat["depth_even"][0],
        half=stat["depth_half"][0],
    )


def scanfield(field):
    M = Mosaic(field, 1)
    allseeds = []
    for *_, fn in M.tiles.values():
        allseeds += seeds(fn)
    S = pd.DataFrame(allseeds)
    S.to_csv(root / (field + "seeds.csv"), index=False)
    print(field, len(S), flush=True)
    if (root / (field + "gaia")).exists():
        align(M, gaia(field))
    rows = []
    for s in S.itertuples():
        c = M.cut(s.x, s.y)
        r = box(c[0], phot(c, s.x, s.y), s.sign)
        ra, dec = M.sky(s.x, s.y)
        rows.append({**s._asdict(), **r, "ra": ra, "dec": dec})
    if rows:
        R = pd.DataFrame(rows)
        cross(R, vsx(field), field, "v", ["Name", "Type", "Period"])
        R.to_csv(root / (field + "boxes.csv"), index=False)


if __name__ == "__main__":
    for field in ["6791", "6819"]:
        scanfield(field)
