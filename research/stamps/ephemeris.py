"""Linear carrier refinement allowing each IRIS segment its own amplitude and baseline."""

from timing import *

cases = {"02": 2570289, "06": 2435971, "29": 2438148, "39": 2437760, "42": 2569880}


def phase(t, y, f):
    # Fit four harmonics in one pass so the strong first harmonic cannot leak into the fundamental.
    q = np.floor((t - 131) / 36).astype(int)
    pieces = []
    for n in np.unique(q):
        use = q == n
        if use.sum() < 510:
            continue
        tt = t[use]
        z = y[use]
        X = 2 * np.pi * f * np.outer(tt - 850, np.arange(1, 5))
        B = np.column_stack([np.ones(len(z)), np.cos(X), np.sin(X)])
        c = np.linalg.lstsq(B, z, rcond=None)[0]
        C = c[1:5] - 1j * c[5:]
        for i, v in enumerate(C):
            pieces.append([tt.mean(), i + 1, abs(v), np.angle(v) / (2 * np.pi)])
    return pd.DataFrame(pieces, columns=["t", "k", "amplitude", "phase"])


def refine_clock(R, k):
    a = R[R.k == k]
    mu = np.angle(np.exp(2j * np.pi * a.phase).mean()) / (2 * np.pi)
    delta = (a.phase - mu + 0.5) % 1 - 0.5
    x = a.t - 850
    fit = np.polyfit(x, delta, 1)
    res = delta - np.polyval(fit, x)
    # Delete one contiguous 3-segment group, a ~quarter block, at a time.
    block = ((a.t - 131) // 108).astype(int)
    slopes = []
    for b in np.unique(block):
        ok = block != b
        slopes.append(np.polyfit(x[ok], delta[ok], 1)[0])
    err = np.std(slopes) * np.sqrt(len(slopes) - 1)
    return (
        fit[0] / k,
        err / k,
        res.std(),
        mu + fit[1],
        a.amplitude.median(),
        abs(np.exp(2j * np.pi * delta).mean()),
    )


def main():
    T = paper()
    rows = []
    allphase = []
    for label, kic in cases.items():
        t, y, j = load(kic)
        p = T[T.kic == str(kic)].period.iloc[0]
        f0 = 1 / p if label != "39" else 2.2877
        a = phase(t, y, f0)
        df = refine_clock(a, 2)[0]
        f = f0 + df
        a = phase(t, y, f)
        a.insert(0, "label", "6791-" + label)
        allphase.append(a)
        for k in range(1, 5):
            df, u, s, ph, amp, coh = refine_clock(a, k)
            rows.append(
                dict(
                    label="6791-" + label,
                    kic=kic,
                    k=k,
                    n=len(a) // 4,
                    seed=f0,
                    f_ref=f,
                    period=1 / (f + df),
                    err_day=u / (f + df) ** 2,
                    phase_sd=s,
                    phase_at_850=ph,
                    median_amp=amp,
                    coherence=coh,
                )
            )
    pd.DataFrame(rows).to_csv("frequencies.csv", index=False, float_format="%.12g")
    pd.concat(allphase).to_csv("phases.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
