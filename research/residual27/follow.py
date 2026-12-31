"""Evaluate four independent periods per sign in later data. Compare identical tests at displaced phases."""

from search import *


def measure(data, row, shift):
    t, q, p, a, s, g = data
    P, H, E = row.period, row.duration, row.epoch
    order = np.argsort(t)
    t = t[order]
    n = np.arange(np.floor((t[0] - E) / P) - 1, np.ceil((t[-1] - E) / P) + 1)
    centers = E + P * (n[None, :] + shift[:, None])
    lo, li, ri, hi = np.searchsorted(
        t, centers[None, :, :] + H * np.array([-1.5, -0.5, 0.5, 1.5])[:, None, None]
    )
    valid = (
        ((ri - li) >= 0.62 * H / 0.0204335)
        & ((li - lo) >= 0.54 * H / 0.0204335)
        & ((hi - ri) >= 0.54 * H / 0.0204335)
    )

    def test(y):
        z = np.r_[0.0, np.cumsum(y[order])]
        return np.where(
            valid,
            row.sign
            * (
                (z[ri] - z[li]) / np.maximum(1, ri - li)
                - 0.5
                * (
                    (z[li] - z[lo]) / np.maximum(1, li - lo)
                    + (z[hi] - z[ri]) / np.maximum(1, hi - ri)
                )
            ),
            np.nan,
        )

    values = test(p)
    sap = test(a)
    count = valid.sum(axis=1)
    score = np.nansum(values, axis=1) / np.maximum(
        1e-8, np.linalg.norm(np.nan_to_num(values), axis=1)
    )
    good = count >= max(3, 0.7 * count[0])
    phase = (score[good] >= score[0]).sum() / good.sum() if good.sum() else np.nan
    z = values[0, valid[0]]
    raw = sap[0, valid[0]]
    if not len(z):
        return [0] + [np.nan] * 7, []
    stats = [
        len(z),
        z.mean(),
        np.median(z),
        raw.mean(),
        np.mean(z > 0),
        score[0],
        phase,
        np.max(z) / np.linalg.norm(z),
    ]
    return stats, list(zip(centers[0, valid[0]], z, raw))


def run():
    c = targets()
    rows = []
    events = []
    for k, d in pd.read_csv("seeds.csv").groupby("kic"):
        data = clean(k, c[c.kepid == k])
        for a in d.itertuples():
            estimates = []
            for when, use in [("train", data[0] < 1090), ("late", data[0] >= 1090)]:
                if sum(use) == 0:
                    continue
                shifts = (
                    np.array([0.0])
                    if when == "train"
                    else np.r_[
                        0,
                        np.linspace(
                            2 * a.duration / a.period,
                            1 - 2 * a.duration / a.period,
                            511,
                        ),
                    ]
                )
                u, v = measure(data[:, use], a, shifts)
                estimates.extend(u)
                if when == "late":
                    events.extend([[k, a.sign, a.rank, *q] for q in v])
            if len(estimates) == 16:
                rows.append(
                    [k, a.sign, a.rank, a.period, a.epoch, a.duration, *estimates]
                )
    cols = "kic sign rank period epoch duration".split() + [
        f"{when}_{col}"
        for when in ["train", "late"]
        for col in "n depth median sap fraction stat phase largest".split()
    ]
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv("checks.csv", index=False, float_format="%.8g")
    z = df[
        (df.train_n >= 8) & (df.late_n >= 4) & (df.train_depth > 0) & (df.train_sap > 0)
    ].sort_values("late_stat", ascending=False)
    print(z.head(10).round(4).to_string(index=False))
    print(z.groupby("sign").late_phase.agg(["size", "min", "median"]), flush=True)
    ev = pd.DataFrame(events, columns="kic sign rank t pdc sap".split())
    ev.merge(z.head(10)[["kic", "sign", "rank"]]).to_csv(
        "events.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    run()
