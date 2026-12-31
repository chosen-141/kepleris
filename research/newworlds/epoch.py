"""Individual and joint TESS event shape constraints under Kepler ramp and curvature."""

from measure import *


def grid(events, pr, flux):
    r = targets.loc[pr.koi]
    D = r.koi_duration * 60
    width = np.arange(0.6 * pr.width, 1.75 * pr.width, 5.0)
    shift = np.arange(-100, 101, 4.0)
    W, H = np.meshgrid(width, shift, indexing="ij")
    Y = []
    A = []
    inds = [0]
    for seg, t, x, u, dt, s in events:
        y = u[:, flux]
        y = np.clip(y, np.median(y) - 5 * s, np.median(y) + 5 * s)
        Q = np.linalg.qr(np.column_stack([np.ones(len(x)), x, x * x]), mode="reduced")[
            0
        ]
        y = (y - Q @ (Q.T @ y)) / s
        M = shape(
            x[:, None], dt, [H.ravel() / D, W.ravel() / D, pr.ramp / D, 1.0, pr.curve]
        )
        M = (M - Q @ (Q.T @ M)) / s
        A.append(M)
        Y.append(y)
        inds.append(inds[-1] + len(x))
    X = np.vstack(A)
    y = np.hstack(Y)
    norm = np.linalg.norm(X, axis=0)

    def fit(y):
        sn = (X.T @ y) / norm
        i = np.argmax(sn)
        depth = sn[i] / norm[i]
        return i, depth, sn[i]

    i, depth, score = fit(y)
    model = X[:, i] * depth
    noise = y - model
    rng = np.random.default_rng(5401)
    K = 800
    yy = model[:, None] + np.vstack(
        [
            np.roll(e, 0)[
                (np.arange(len(e))[:, None] + rng.integers(0, len(e), K)) % len(e)
            ]
            for e in np.split(noise, inds[1:-1])
        ]
    )
    scores = (X.T @ yy) / norm[:, None]
    ix = scores.argmax(axis=0)
    hb = H.ravel()[ix]
    wb = W.ravel()[ix]
    db = scores.max(axis=0) / norm[ix]
    out = dict(
        koi=pr.koi,
        flux=["SAP", "PDC"][flux],
        sector=events[0][0] if len(events) == 1 else 0,
        n=len(events),
        score=score,
        t0=np.mean([e[1] for e in events]),
    )
    for key, m, arr in [
        ("shift", H.ravel()[i], hb),
        ("width", W.ravel()[i], wb),
        ("depth", depth, db),
    ]:
        out[key] = m
        for q in [2.5, 16, 84, 97.5]:
            out[key + str(q)] = np.percentile(arr, q)
    out["edge"] = np.mean((abs(hb) == 100) | (wb == width.min()) | (wb == width.max()))
    return out


def run():
    z = pd.read_csv("profiles.csv")
    out = []
    for k in [319.01, 103.01, 872.01]:
        pr = z[(z.koi == k) & (z.flux == "PDC")].iloc[0]
        r = targets.loc[k]
        u = r.koi_time0bk + np.arange(0, 500) * r.koi_period
        E = events(k, "T", window=2.6, custom=u)
        for sub in [E] + [[e] for e in E]:
            for flux in [1, 0]:
                row = grid(sub, pr, flux)
                out.append(row)
        print(k, len(out), flush=True)
    pd.DataFrame(out).to_csv("epoch.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    run()
