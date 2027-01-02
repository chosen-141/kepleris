"""Historical eclipse centres without using the 2024 event to set the epoch."""

from event import *
from scipy.stats import spearmanr


def old(jack=None, power=2):
    t, m, e = prep(target)
    j = t < 6500
    if jack is not None:
        j &= np.floor((t - 5100) / 365.25) != jack
    t, m, e = t[j], m[j], e[j]
    iv = t > 5100
    # Use the OGLE III period and epoch with independent eclipse locations
    h = t - 3561.8833
    phase = h / 5.960601

    def evaluate(q):
        base1, base2, p, c, d, w, v, amp, bmp, rate = q
        a = h / p
        return np.where(iv, base2, base1) + np.maximum(0, 1 - rate * h / 3652.5) * (
            amp * np.exp(-0.5 * (dist(a, c) / w) ** power)
            + bmp * np.exp(-0.5 * (dist(a, d) / v) ** power)
        )

    lo = [14.72, 14.70, 5.9601, -0.04, 0.24, 0.003, 0.003, 0.02, 0.02, 0]
    hi = [14.82, 14.80, 5.9611, 0.04, 0.47, 0.06, 0.06, 0.30, 0.30, 2.5]

    def fn(q):
        return (m - evaluate(q)) / np.maximum(0.007, e)

    q0 = [14.765, 14.743, 5.960601, 0, 0.34, 0.014, 0.014, 0.1, 0.1, 1.4]
    # choose physically separated minima via the deepest folded primary
    y = np.arange(200) / 200
    phases = phase[m > 14.83] % 1
    a = np.array([np.sum(dist(phases, b) < 0.018) for b in y])
    ix = a.argmax()
    c = y[ix]
    d = y[(a * (dist(y, c) > 0.17)).argmax()]
    lo[3:5] = [c - 0.035, d - 0.035]
    hi[3:5] = [c + 0.035, d + 0.035]
    q0[3:5] = [c, d]
    z = least_squares(fn, q0, bounds=(lo, hi), loss="soft_l1", max_nfev=150)
    b1, b2, p, c, d, w, v, amp, bmp, r = z.x
    mid = 10381.591732
    u = (mid - 3561.8833) / p
    return [
        power,
        jack if jack is not None else -100,
        p,
        c % 1,
        d % 1,
        w,
        v,
        amp,
        bmp,
        r,
        p * min(dist(u, c), dist(u, d)),
        z.cost,
        z.success,
    ]


if __name__ == "__main__":
    a = pd.DataFrame(
        [old(j, power) for power in [2, 3] for j in [None, *range(-8, 4)]],
        columns="exponent omit P c1 c2 width1 width2 amplitude1 amplitude2 rate offsetDays cost success".split(),
    )
    a.to_csv("binary.csv", index=False)
    print(a[a.omit == -100].round(6).to_string(index=False))
    print(a.offsetDays.describe())
