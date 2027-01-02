"""Force the first OGLE recurrence alias into TESS data. Additional dates only calibrate noise."""

from event import *


def load(s):
    x = np.load(C / f"w08817_{s}.npz")
    t = x["M"][:, 0]
    m = x["M"][:, 1:]
    r = x["R"]
    sky = np.median(m[:, r > 2.6], axis=1)
    y = m - sky[:, None]
    a = np.median(abs(y - np.median(y, axis=0)), axis=1)
    ok = a < 4 * np.median(a)
    y = y[ok]
    t = t[ok]
    edge = y[:, r > 2.6]
    edge -= np.median(edge, axis=0)
    pc = np.linalg.svd(edge, full_matrices=False)[0][:, :4]
    psf = np.exp(-0.5 * (r / 0.77) ** 2)
    psf /= sum(psf)
    w = psf / (psf @ psf)
    ap = (r < 1.65).astype(float)
    return t, y, pc, w, ap, psf, r


def measure(data, c):
    t, y, pc, w, ap, psf, r = data
    a = t - c
    j = abs(a) < 3.7
    if min(sum(abs(a) < 0.75), sum((a < -1.5) & j), sum((a > 1.5) & j)) < 12:
        return
    d = a[j]
    h = profile(d, 0, 0, 0.913, 0.316, 0.219, 1)
    x = np.column_stack((np.ones(len(d)), d, pc[j], -h))
    A = np.linalg.pinv(x)
    v = A[-1]
    b = A @ y[j]
    image = b[-1]
    residual = y[j] - x @ b
    g = np.floor(2 * (d + 4)).astype(int)

    def err(weights):
        return np.linalg.norm(np.bincount(g, v * (residual @ weights))) * 1.12

    # response to a dip of 8 e-/s in hourly pixel medians using a nominal PRF
    inj = (v @ (y[j] - 8 * h[:, None] * psf)) @ ap - image @ ap
    return [
        sum(abs(a) < 0.75),
        image @ w,
        err(w),
        image @ ap,
        err(ap),
        inj,
        r[image.argmax()],
    ]


def run():
    c0 = pd.read_csv("shape.csv").iloc[0].center
    z = pd.read_csv("allowed.csv").iloc[0]
    p = (z.lower + z.upper) / 2
    ans = []
    control = []
    for s in pd.read_csv("tesslog.csv").query('status=="ok"').sector:
        data = load(s)
        t = data[0]
        cycle = round((np.mean(t) - c0) / p)
        center = c0 + p * cycle
        r = measure(data, center)
        if r:
            ans.append([s, center, cycle, *r])
        for c in np.arange(min(t) + 2.2, max(t) - 2.2, 0.35):
            a = measure(data, c)
            if a:
                control.append([s, c, *a])
    cols = "n signal se aperture apSe recovered peak".split()
    x = pd.DataFrame(ans, columns=["sector", "t", "cycle", *cols])
    l = pd.DataFrame(control, columns=["sector", "t", *cols])
    l.to_csv(C / "windowTess.csv", index=False)
    z = l.groupby("sector").agg(
        count=("signal", "size"),
        median=("signal", "median"),
        noise=("signal", "std"),
        apNoise=("aperture", "std"),
        maximum=("signal", "max"),
        minSignal=("signal", "min"),
        recovered=("recovered", "median"),
    )
    z.to_csv("sky_noise.csv", float_format="%.6g")
    x = x.join(z[["noise", "apNoise"]], on="sector")
    print(x.round(3).to_string(index=False))
    print("controls", len(l))
    x.to_csv("sky_test.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
