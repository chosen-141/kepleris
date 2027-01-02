from inspect_data import *
from scipy.optimize import least_squares
from multiprocessing import Pool


def gauss(p, a, w):
    x = ((p - a + 0.5) % 1 - 0.5) / w
    return np.exp(-0.5 * x * x)


def design(p, h):
    a, c, w, v = h
    return np.column_stack(
        [
            np.ones(len(p)),
            np.cos(2 * np.pi * p),
            np.sin(2 * np.pi * p),
            np.cos(4 * np.pi * p),
            np.sin(4 * np.pi * p),
            -gauss(p, a, w),
            -gauss(p, c, v),
        ]
    )


def shape(p, f, s, h):
    # variable projection, robust reweighting in second pass
    a, c = h[:2]
    wt = np.ones(len(f))
    for _ in range(2):

        def obj(q):
            x = design(p, q) * wt[:, None]
            y = f * wt
            return x @ np.linalg.lstsq(x, y, rcond=None)[0] - y

        h = least_squares(
            obj,
            h,
            bounds=(
                [a - 0.04, c - 0.04, 0.009, 0.009],
                [a + 0.04, c + 0.04, 0.080, 0.080],
            ),
            ftol=1e-6,
            max_nfev=35,
        ).x
        res = obj(h) / wt
        wt = np.minimum(
            1,
            4
            * max(0.004, np.median(s), np.median(abs(res)) * 1.48)
            / np.maximum(abs(res), 1e-8),
        )
    return h


def fit(p, f, s, h):
    x = design(p, h)
    wt = np.ones(len(f))
    for _ in range(3):
        A = np.linalg.pinv(x * wt[:, None]) * wt
        b = A @ f
        res = f - x @ b
        sig = max(np.median(s), 0.003, np.median(abs(res)) * 1.48)
        wt = np.minimum(1, 4 * sig / np.maximum(abs(res), 1e-8))
    err = np.sqrt(A**2 @ np.maximum(sig**2, res**2))
    return b, err, sig


def process(r):
    from types import SimpleNamespace

    r = SimpleNamespace(**r)
    t, p, f, s = phot(r, "4I")
    h = shape(p, f, s, [r.a, r.c, 0.042, 0.042])
    rows = []
    for j in np.array_split(np.arange(len(t)), 3):
        b, e, sig = fit(p[j], f[j], s[j], h)
        q = shape(p[j], f[j], s[j], h)
        b2, e2, _ = fit(p[j], f[j], s[j], q)
        rows.append(
            [
                r.name,
                len(j),
                np.median(t[j]),
                *h,
                *b,
                *e[-2:],
                sig,
                *q,
                *b2[-2:],
                *e2[-2:],
            ]
        )
    return rows


def merged_data():
    d = sample().join(pd.read_csv(C / "matched.csv").set_index("name"), rsuffix="m")
    return d[
        (d.score > 2.3) | (d["rank"] > 3) | d.jur | d.note.str.contains("transient")
    ].copy()


if __name__ == "__main__":
    d = merged_data()
    print(len(d), flush=True)
    rows = []
    with Pool(3) as pool:
        for y in pool.imap(process, d.reset_index().to_dict("records"), chunksize=6):
            rows.extend(y)
    pd.DataFrame(
        rows,
        columns="name n t a c w v base cos1 sin1 cos2 sin2 d1 d2 e1 e2 sig A C W V D1 D2 E1 E2".split(),
    ).to_csv(C / "gauss.csv", index=False)
