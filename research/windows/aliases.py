"""Joint search over viable masks, with sector-wise time-shift negative controls."""

from tess import load, measure
from event import *


def run():
    c0 = pd.read_csv("shape.csv").iloc[0].center
    a = pd.read_csv("allowed.csv").query("band=='4I' and halfCore==0.75 and lower<1200")
    # spacing is at most 0.025 d, independent of the TESS values
    trial = []
    for z in a.itertuples():
        high = min(z.upper, 1200)
        n = int(np.ceil((high - z.lower) / 0.025))
        trial.extend(
            [(z.Index, z.lower + (i + 0.5) * (high - z.lower) / n) for i in range(n)]
        )
    p = np.array([w for _, w in trial])
    rng = np.random.default_rng(202403)
    N = 10000
    jobs = []
    out = []
    count = np.zeros(len(trial))
    for s in pd.read_csv("tesslog.csv").query("status=='ok'").sector:
        data = load(s)
        t = data[0]
        k = np.rint((np.mean(t) - c0) / p)
        centers = c0 + p * k
        # regular grid of measured template responses. Only match within 0.026 d.
        arr = []
        for c in np.arange(min(t) + 1.5, max(t) - 1.5, 0.05):
            r = measure(data, c)
            if r:
                arr.append([c, r[1], r[3], r[-1]])
        if len(arr) < 10:
            continue
        arr = np.array(arr)
        j = np.searchsorted(arr[:, 0], centers).clip(1, len(arr) - 1)
        j -= abs(arr[j, 0] - centers) > abs(arr[j - 1, 0] - centers)
        idx = np.flatnonzero(abs(arr[j, 0] - centers) < 0.02501)
        if not len(idx):
            continue
        j = j[idx]
        for i, m in zip(idx, j):
            out.append([i, s, k[i], centers[i], *arr[m]])
        y = arr[:, 1:3]
        w = (y - y.mean(0)) / y.std(0)
        count[idx] += 1
        # Roll over valid times only, preserving paired filters within a sector.
        jobs.append((s, idx, j, w, np.r_[0, rng.integers(0, len(arr), N - 1)]))
    valid = count >= 2
    assert valid.any()
    top = []
    for start in range(0, N, 100):
        v = np.zeros((100, len(p), 2))
        for s, ix, j, w, offset in jobs:
            v[:, ix, :] += w[(j + offset[start : start + 100, None]) % len(w)]
        score = np.min(v, axis=2) / np.sqrt(count.clip(min=1))
        if start == 0:
            obs = score[0].copy()
        top.extend(np.max(score[:, valid], axis=1))
    a = pd.DataFrame(trial, columns=["window", "period"])
    a["n"] = count.astype(int)
    a["score"] = obs
    a["tail"] = (N - np.searchsorted(np.sort(top), obs)) / N
    a.loc[~valid, ["score", "tail"]] = np.nan
    a["grid"] = a.index
    z = a[valid].sort_values("score", ascending=False).drop_duplicates("window")
    z.to_csv("alias_peaks.csv", index=False, float_format="%.10g")
    b = pd.DataFrame(
        out,
        columns="grid sector cycle expected measured weighted aperture peakOffset".split(),
    )
    b[b.grid.isin(z.grid)].to_csv(
        "alias_evidence.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(
        [
            [
                len(a),
                a.window.nunique(),
                sum(count > 0),
                sum(valid),
                len(z),
                len(jobs),
                N,
                sum(top >= np.max(obs[valid])),
            ]
        ],
        columns="trials intervals oneOrMore twoOrMore intervalsTwo sectors panels asStrong".split(),
    ).to_csv("alias_trials.csv", index=False)
    print(pd.read_csv("alias_trials.csv"))
    print(z.head())
    print(b[b.grid.isin(z.grid.head(3))])


if __name__ == "__main__":
    run()
