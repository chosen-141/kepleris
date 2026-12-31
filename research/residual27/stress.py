"""Compare the highest displaced-phase scores with alternate filters and catalogued signals."""

from follow import *


def run():
    c = targets()
    tc = pd.read_csv(
        root / "tce.csv", usecols=["kepid", "tce_period", "tce_time0bk", "tce_duration"]
    )
    q = pd.read_csv("checks.csv")
    z = q[
        (q.train_n >= 8) & (q.late_n >= 4) & (q.train_depth > 0) & (q.train_sap > 0)
    ].sort_values("late_stat", ascending=False)
    y = pd.concat([z[z.sign == s].head(6) for s in [1, -1]]).drop_duplicates()
    y = y.drop(columns=["period", "epoch", "duration"]).merge(
        pd.read_csv("seeds.csv")[
            ["kic", "sign", "rank", "period", "epoch", "duration"]
        ],
        on=["kic", "sign", "rank"],
    )
    rows = []
    for k, u in y.groupby("kic"):
        d = c[c.kepid == k]
        tce = tc[tc.kepid == k]
        for width, mask in [(1.5, 1.2), (0.9, 1.2), (2.5, 1.2), (1.5, 2.0)]:
            data = clean(k, d, width, mask)
            for r in u.itertuples():
                u1, events = measure(
                    data[:, data[0] >= 1090],
                    r,
                    np.r_[
                        0,
                        np.linspace(
                            2 * r.duration / r.period,
                            1 - 2 * r.duration / r.period,
                            511,
                        ),
                    ],
                )
                g = np.array(events)
                frac = np.nan
                if len(g) and len(tce):
                    matches = [
                        abs(
                            (g[:, 0] - a.tce_time0bk + a.tce_period / 2) % a.tce_period
                            - a.tce_period / 2
                        )
                        < 0.5 * (r.duration + a.tce_duration / 24)
                        for a in tce.itertuples()
                    ]
                    frac = np.max(np.mean(matches, axis=1))
                nearest = (
                    tce.iloc[np.argmin(abs(tce.tce_period / r.period - 1))].tce_period
                    if len(tce)
                    else np.nan
                )
                rows.append(
                    [k, r.sign, r.rank, r.period, width, mask, nearest, frac, *u1]
                )
    v = pd.DataFrame(
        rows,
        columns="kic sign rank period width mask nearest_tce frac n depth median sap fraction stat phase largest".split(),
    )
    v.to_csv("stress.csv", index=False, float_format="%.9g")
    print(v.round(4).to_string(index=False))


if __name__ == "__main__":
    run()
