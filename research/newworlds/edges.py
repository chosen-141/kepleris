"""Measure profile dilation with empirical templates at native and matched resolution."""

from measure import *
from exact import exact
from trends import trend
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline


def process(E, m, flux, coarse, control):
    D = targets.loc[13.01].koi_duration * 60
    store = []
    for seg, t, x, y, d, s in E:
        x = x * D
        z = y[:, flux]
        if control is not None:
            width = (172 if m == "K" else 178) + control * (
                t - (850 if m == "K" else 4800)
            ) / 365.25
            z = exact(x, d * D, [0, width, 15.0, 4500, 0.2])
        if coarse:
            ok = x[14:] - x[:-14] < 28.5
            z = np.convolve(z, np.ones(15) / 15, mode="valid")[ok]
            x = x[7:-7][ok]
        out = abs(x) > 132
        inner = abs(x) < 50
        if out.sum() < 5 or inner.sum() < 2:
            continue
        A = np.column_stack([np.ones(len(x)), x, x * x])
        u = z - A @ np.linalg.lstsq(A[out], z[out], rcond=None)[0]
        if np.median(u[inner]) < 1300:
            continue
        store.append((seg, t, x, u / np.median(u[inner]), z))
    X = np.concatenate([s[2] for s in store])
    U = np.concatenate([s[3] for s in store])
    # Build an asymmetric data-driven template, independent for each mission.
    g = np.arange(-355, 356, 2)
    i = np.clip(np.round((X - g[0]) / 2).astype(int), 0, len(g) - 1)

    def smooth(z):
        return gaussian_filter1d(np.bincount(i, z, minlength=len(g)), 1.45)

    v = smooth(np.clip(U, -0.5, 1.5)) / np.maximum(1e-8, smooth(np.ones_like(U)))
    v[abs(g) > 140] = 0
    T = CubicSpline(g, v)
    out = []
    for seg in sorted(set(s[0] for s in store)):
        times = []
        data = []
        for q, t, x, u, z in store:
            if q != seg:
                continue
            tau = T(x)
            j = -T(x, 1)
            k = j * np.sign(x) / 2
            A = np.column_stack([tau, j, k, z])
            Q = np.linalg.qr(
                np.column_stack([np.ones(len(x)), x, x * x]), mode="reduced"
            )[0]
            data.append(A - Q @ (Q.T @ A))
            times.append(t)
        if len(data) < 2:
            continue
        Z = np.vstack(data)
        F = Z[:, :3]
        y = Z[:, 3]
        w = np.ones(len(y))
        for _ in range(4):
            vec = np.linalg.lstsq(F * w[:, None], y * w, rcond=None)[0]
            r = y - F @ vec
            sig = 1.4826 * np.median(abs(r))
            w = np.minimum(1, np.sqrt(3 * sig / np.maximum(1e-6, abs(r))))
        err = (
            np.linalg.inv(F.T @ (F * w[:, None] ** 2)) * sig**2 * (15 if coarse else 1)
        )
        out.append(
            dict(
                segment=seg,
                mission=m,
                flux=["SAP", "PDC"][flux],
                coarse=coarse,
                control=control if control is not None else "observed",
                t=np.mean(times),
                n=len(data),
                width=vec[2] / vec[0],
                shift=vec[1] / vec[0],
                ewidth=np.sqrt(err[2, 2]) / abs(vec[0]),
                eshift=np.sqrt(err[1, 1]) / abs(vec[0]),
            )
        )
    return pd.DataFrame(out)


def run():
    allrows = []
    rates = []
    for m in "KT":
        E = events(13.01, m)
        for coarse in [False, True] if m == "T" else [False]:
            for f, a in [(1, None), (0, None), (1, 0.0), (1, 0.56)]:
                u = process(E, m, f, coarse, a)
                allrows.append(u)
                for name in ["width", "shift"]:
                    r = trend(u, name, m == "K")
                    rates.append(
                        {
                            **u.iloc[0][
                                ["mission", "coarse", "flux", "control"]
                            ].to_dict(),
                            "name": name,
                            **r,
                        }
                    )
                print(m, coarse, f, a, rates[-2]["slope"], rates[-2]["err"], flush=True)
    pd.concat(allrows).to_csv("edges.csv", index=False, float_format="%.10g")
    pd.DataFrame(rates).to_csv("edge_rates.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
