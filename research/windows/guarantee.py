"""Upper bounds on empty arcs and k-spacings across a continuous frequency range."""

from census import *


def guarantee(t, period, frac=0.01, step=0.0004, ks=(1, 2, 3, 5, 8, 10)):
    # Phase distances relative to the midpoint move <= step/4 per datum.
    u = t - (t.min() + t.max()) / 2
    n = int(np.ceil(2 * frac * np.ptp(u) / (step * period)))
    df = 2 * frac / (period * n)
    bound = df * np.ptp(u) / 2 + 1e-9
    gaps = np.zeros(len(ks))
    witness = np.zeros(len(ks))
    for i in range(0, n, 256):
        freq = (1 - frac) / period + df * (np.arange(i, min(n, i + 256)) + 0.5)
        p = np.sort((freq[:, None] * u) % 1, axis=1)
        ext = np.hstack([p, p[:, : max(ks)] + 1])
        for j, k in enumerate(ks):
            q = np.max(ext[:, k : k + len(t)] - p, axis=1)
            if max(q) > gaps[j]:
                gaps[j] = max(q)
                witness[j] = freq[q.argmax()]
    return [
        [
            len(t),
            period,
            frac,
            n,
            k,
            g,
            g + bound,
            w,
            24 * period * (g + bound) / (1 - frac),
        ]
        for k, g, w in zip(ks, gaps, witness)
    ]


if __name__ == "__main__":
    a = "OGLE-LMC-ECL-01166"
    t = series(a)[0]
    p = catalog().loc[a].P
    out = [
        row
        for frac in [0.0001, 0.001, 0.01]
        for row in guarantee(t[t >= 6800], p, frac)
    ]
    d = pd.DataFrame(
        out,
        columns="n period fraction intervals k sampledGap upperGap witnessFreq hours".split(),
    )
    print(d.round(5).to_string(index=False))
    d.to_csv("coverage.csv", index=False)
