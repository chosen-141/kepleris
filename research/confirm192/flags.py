"""Which long-cadence quality flags coincide with short-cadence measurements?"""

from scnull import *


def tag():
    sc = get_series(pd.read_pickle(C / "photometry.pkl"))
    flags = []
    events = []
    focus = pd.read_csv(D / "sc_matched.csv")
    for q, g in sc.groupby("group"):
        path = sorted(C.glob("*_llc.fits"))[q - 1]
        with fits.open(path) as f:
            assert f[0].header["QUARTER"] == q
            d = f[1].data
            valid = np.isfinite(d["TIME"])
            tt = d["TIME"][valid].astype(float)
            qq = d["SAP_QUALITY"][valid].astype(int)
            cad = d["CADENCENO"][valid].astype(int)
            t = g.t.values
            j = tt.searchsorted(t).clip(1, len(tt) - 1)
            j -= np.abs(tt[j] - t) > np.abs(tt[j - 1] - t)
            flag = qq[j]
            flag[np.abs(tt[j] - t) > 0.52 * 0.020433] = -1
            out = g.outside.values
            y = g.y.values
            hp = y - median_filter(y, 151)
            ok = allow(t, what="ABCbcd")
            for key in np.unique(flag):
                sel = (flag == key) & ok
                if not sel.any():
                    continue
                # Per-day blocks, not 1-minute samples, set the uncertainty of the blank-level mean.
                z = pd.Series(hp[sel]).groupby(np.floor(t[sel])).agg(["size", "sum"])
                mu = z["sum"].sum() / z["size"].sum()
                se = np.sqrt(np.sum((z["sum"] - mu * z["size"]) ** 2)) / z["size"].sum()
                flags.append(
                    dict(
                        q=q,
                        quality=key,
                        off_n=sel.sum(),
                        days=len(z),
                        sc_outside=(out & sel).sum(),
                        mean_highpass=mu,
                        block_se=se,
                    )
                )
            for event in focus[focus.q == q].itertuples():
                p, e, h, d = clocks[event.signal]
                dt = t - event.center
                template = pulse(dt, h, np.median(g.step))
                sel = (template > 0) & out & allow(t, event.signal)
                for ii in np.unique(j[sel]):
                    m = sel & (j == ii)
                    events.append(
                        dict(
                            signal=event.signal,
                            q=q,
                            orbit=event.orbit,
                            cadence=cad[ii],
                            quality=flag[m][0],
                            n=m.sum(),
                            dt_hours=dt[m].mean() * 24,
                            template=template[m].mean(),
                            hp=hp[m].mean(),
                        )
                    )
    pd.DataFrame(flags).to_csv(D / "quality.csv", index=False, float_format="%.9g")
    z = pd.DataFrame(events)
    z.to_csv(D / "sc_flagged.csv", index=False, float_format="%.9g")
    print(z[z.signal == "B"].to_string(index=False))
    print(pd.DataFrame(flags).query("off_n>100").to_string(index=False))


if __name__ == "__main__":
    tag()
