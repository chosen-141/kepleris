"""Blind annular fits and orbital-phase controls for independent ground-based imaging."""

from psphot import *
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.utils import iers
import astropy.units as u
from scipy.ndimage import spline_filter
from scipy.optimize import minimize


def gridscan():
    Y, X = np.mgrid[-13:14, -13:14]
    region = X**2 + Y**2 <= 10**2
    bands = []
    profiles = []
    estimates = []
    for b in "grizy":
        data = np.load(root / f"psall{b}.npz")
        whole = np.load(root / f"psmap{b}.npz")
        T = whole["T"]
        A = data["A"]
        ref = data["ref"]
        ok = data["good"]
        dx, dy = whole["dx"], whole["dy"]
        # Leave test stars out of their own template by cross-fitting on alternate groups.
        rows = []
        sa = []

        def profile(T):
            gy, gx = np.gradient(T)
            design = np.array([T, gx, gy, np.ones_like(X), X, Y])[:, region].T
            kernel = spline_filter(T)
            q = np.linalg.qr(design)[0]

            def project(x, y):
                h = map_coordinates(
                    kernel,
                    [Y[region] - y + 13, X[region] - x + 13],
                    order=3,
                    prefilter=False,
                )
                h -= q @ (q.T @ h)
                return h / np.linalg.norm(h)

            return project

        # Scan the full circle, without fixing an angle. Project out the primary before matching.
        a = np.arange(120) * np.pi / 60
        for m, mask in enumerate([np.arange(len(A)) % 2 == j for j in [0, 1]]):
            Z = np.median(A[ref & ~mask], axis=0)
            calc = profile(Z)
            W = np.array(
                [
                    calc(x, y)
                    for x, y in zip(
                        dx * np.cos(a) - dy * np.sin(a), dx * np.sin(a) + dy * np.cos(a)
                    )
                ]
            )
            test = np.flatnonzero((ok | (np.arange(len(A)) == 0)) & mask)
            U = A[test][:, region] @ W.T
            for j, r in zip(test, U):
                rows.append([j, *r])
        R = np.array(sorted(rows))
        idx = R[:, 0].astype(int)
        ids = pd.read_csv(
            root / f"ctrl{b}.csv", dtype={"source_id": str}
        ).source_id.values[idx]
        U = R[:, 1:]
        baseline = np.median(U[1:], axis=0)
        sd = 1.483 * np.median(abs(U[1:] - baseline), axis=0)
        scores = (U - baseline) / sd
        profiles.append(pd.DataFrame({"source_id": ids, "b": b, "score": scores[:, 0]}))
        # Unconstrained location within the annulus for a positive second source.
        calc = profile(T)
        z = A[0, region]

        def obj(u):
            return -z @ calc(*u)

        yy, xx = np.mgrid[-9:10, -9:10]
        valid = (np.hypot(xx, yy) >= 4) & (np.hypot(xx, yy) <= 9)
        best = min(zip(xx[valid], yy[valid]), key=obj)
        opt = minimize(
            obj,
            best,
            method="SLSQP",
            bounds=[(-9, 9), (-9, 9)],
            constraints=[
                {"type": "ineq", "fun": lambda xy: np.linalg.norm(xy) - 4},
                {"type": "ineq", "fun": lambda xy: 9 - np.linalg.norm(xy)},
            ],
        )
        u, v = opt.x
        estimates.append(
            [
                b,
                u,
                v,
                float(dx),
                float(dy),
                np.hypot(dx - u, dy - v) * 0.25,
                scores[0, 0],
                sum(scores[1:, 0] >= scores[0, 0]),
                len(ids) - 1,
            ]
        )
        bands.append(pd.DataFrame(U, index=ids).assign(band=b))
        np.savez(root / f"site{b}.npz", xy=opt.x)
    pd.DataFrame(
        estimates,
        columns=[
            "band",
            "u",
            "v",
            "dx",
            "dy",
            "separation_as",
            "target_score",
            "as_high",
            "n",
        ],
    ).to_csv("free.csv", index=False, float_format="%.6f")
    H = (
        pd.concat(profiles)
        .pivot(index="source_id", columns="b", values="score")
        .dropna()
    )
    H["median"] = H.median(axis=1)
    H.sort_values("median", ascending=False).to_csv("crossfit.csv", float_format="%.6f")
    # Use raw directional contrast anchored to a common robust noise scale per filter.
    common = H.index
    images = []
    for B in bands:
        Z = B.loc[common].drop(columns="band").to_numpy()
        med = np.median(Z, axis=0)
        images.append((Z - med) / np.median(abs(Z - med)))
    V = np.median(images, axis=0)
    J = common.get_loc("2051294629893394176")
    print(
        "controls",
        len(H) - 1,
        "angle",
        V[J].argmax() * 3,
        "simultaneous controls",
        sum(V.max(1) >= V[J, 0]) - 1,
    )
    pd.DataFrame(
        dict(
            angle=np.arange(120) * 3,
            target=V[J],
            control_50=np.median(np.delete(V, J, axis=0), axis=0),
            control_95=np.percentile(np.delete(V, J, axis=0), 95, axis=0),
        )
    ).to_csv("circle.csv", index=False, float_format="%.6f")


def checktime():
    iers.conf.auto_download = False
    D = pd.read_csv("ps_visits.csv")
    loc = EarthLocation.from_geodetic(-156.257, 20.708, 3055)
    t = Time(D.mjd.values, scale="utc", format="mjd", location=loc)
    c = SkyCoord(290.217616834, 37.857683969, unit="deg")
    bk = (t.tdb + t.light_travel_time(c)).jd - 2454833
    R = pd.read_csv("frequencies.csv").query('label=="6791-42" and k==2').iloc[0]
    D["bk"] = bk
    D["phase"] = ((bk - 850) * 2 * R.f_ref + R.phase_at_850) % 1
    D["mid"] = abs(D.phase - 0.5) < 0.06
    D["keep"] = (D.width < 7) & (D.rms < 0.14) & (D.scale < 0.08)
    D.to_csv("epochs.csv", index=False, float_format="%.10g")
    print(D.groupby(["keep", "mid"]).resid.agg(["size", "median"]))


if __name__ == "__main__":
    gridscan()
    checktime()
