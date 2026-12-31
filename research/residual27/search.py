import numpy as np, pandas as pd, ctypes, os
from pathlib import Path

root = Path(os.environ.get("NEWPLANETS", "/workspace/scratch/newplanets"))


def targets():
    return pd.read_csv(root / "koi.csv", low_memory=False)


def clean(k, d, width=1.5, mask=1.20):
    t, y, a, q = np.load(root / f"{k}.npz")["X"]
    good = np.ones(len(t), bool)
    for r in d.itertuples():
        P = r.koi_period
        good &= abs((t - r.koi_time0bk + P / 2) % P - P / 2) > max(
            0.08, r.koi_duration / 24 * mask
        )
    rows = []
    for j in np.unique(q):
        ix = good & (q == j)
        if ix.sum() < 100:
            continue
        Y = np.column_stack([y[ix], a[ix]])
        Y = Y / np.median(Y, axis=0) * 1e6
        z = (
            pd.DataFrame(Y, index=pd.to_timedelta(t[ix], unit="D"))
            .rolling(pd.Timedelta(days=width), center=True, min_periods=15)
            .median()
            .values
            - Y
        )
        noise = np.nanmedian(abs(z), axis=0) * 1.4826
        z = np.clip(z, -5 * noise, 5 * noise)
        z -= np.nanmean(z, axis=0)
        r = np.column_stack([t[ix], q[ix], z, np.tile(noise, (sum(ix), 1))])
        rows.append(r[np.isfinite(r).all(1)])
    return np.vstack(rows).T


def main():
    lib = ctypes.CDLL("./fold.so").search
    pt = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.argtypes = [ctypes.c_int, pt, pt, ctypes.c_double, ctypes.c_int, pt, pt]
    lib.restype = None
    c = targets()
    rows = []
    for path in sorted(root.glob("[0-9]*.npz")):
        k = int(path.stem)
        d = c[c.kepid == k]
        if not len(d):
            continue
        t, q, y, a, s, g = clean(k, d)
        use = t < 1090
        if sum(use) < 5000:
            continue
        dt = 0.040867
        idx = np.rint((t[use] - 100) / dt).astype(int)
        v = np.bincount(idx, weights=y[use] / s[use])
        w = np.bincount(idx).astype(float)
        anchors = []
        for P in d.koi_period:
            for ratio in [2, 1.5, 4 / 3, 1.25, 0.5, 2 / 3, 0.75, 0.8]:
                if 3 < P * ratio < 70 and min(abs(d.koi_period / P / ratio - 1)) > 0.01:
                    anchors.append(P * ratio)
        if not anchors:
            continue
        p = np.unique(
            np.round(np.outer(anchors, np.arange(-142, 143) * 0.000035 + 1).ravel(), 8)
        )
        out = np.zeros((len(p), 6))
        lib(len(v), v, w, dt, len(p), p, out)
        for off, sign in [(0, 1), (3, -1)]:
            keep = []
            for i in np.argsort(-out[:, off]):
                if any(abs(p[i] / z - 1) < 0.001 for z in keep):
                    continue
                keep.append(p[i])
                z, epoch, H = out[i, off : off + 3]
                rows.append(
                    [
                        k,
                        len(t),
                        sum(use),
                        len(p),
                        sign,
                        len(keep),
                        p[i],
                        100 + epoch,
                        H,
                        z,
                    ]
                )
                if len(keep) == 4:
                    break
        print(k, len(p), flush=True)
        pd.DataFrame(
            rows,
            columns="kic n train periods sign rank period epoch duration score".split(),
        ).to_csv("seeds.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    main()
