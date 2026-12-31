"""Timing checks on the two consecutive KOI-319.01 events."""

from measure import *
from astropy.io import fits


def main():
    k = 319.01
    r = targets.loc[k]
    g = pd.read_csv("epoch.csv")
    g = g[(g.sector > 0) & (g.koi == k)]
    u = r.koi_time0bk + np.arange(500) * r.koi_period
    pr = pd.read_csv("profiles.csv")
    pr = pr[(pr.koi == k) & (pr.flux == "PDC")].iloc[0]
    fix = (pr.ramp / (60 * r.koi_duration), pr.curve)
    data = []
    for w in [1.9, 2.6, 3.1]:
        for e in events(k, "T", window=w, custom=u):
            a = inv[
                (inv.kic == r.kepid) & (inv.segment == e[0]) & (inv.mission == "T")
            ].iloc[0]
            h = fits.getheader(V / a.file, 1)
            h0 = fits.getheader(V / a.file)
            assert (
                h["BJDREFI"] == 2457000
                and h["TIMESYS"] == "TDB"
                and h0["TICID"] == 159303995
            )
            for flux in [1, 0]:
                label = ["SAP", "PDC"][flux]
                if e[0] not in set(g.sector):
                    print(
                        "additional",
                        e[0],
                        w,
                        fitshape([e], k, flux, degree=2, fix=fix),
                        flush=True,
                    )
                    continue
                rec = g[(g.sector == e[0]) & (g.flux == label)].iloc[0]
                for degree in [1, 2, 3]:
                    z = fitshape([e], k, flux, degree=degree, fix=fix)
                    data.append(
                        dict(
                            sector=e[0],
                            flux=label,
                            window=w,
                            degree=degree,
                            bjd_fit=z["t"] + 2454833 + z["shift"] / 1440,
                            bjd_grid=rec.t0 + 2454833 + rec["shift"] / 1440,
                            bjd16=rec.t0 + 2454833 + rec.shift16 / 1440,
                            bjd84=rec.t0 + 2454833 + rec.shift84 / 1440,
                            crowd=h["CROWDSAP"],
                            **z,
                        )
                    )
    x = pd.DataFrame(data)
    x.to_csv("timing.csv", index=False, float_format="%.14g")
    print(
        x.groupby(["sector", "flux"])[["shift", "width", "bjd_grid", "crowd"]]
        .agg(["min", "max"])
        .round(4)
    )
    print(x.groupby(["sector", "flux"]).size())


if __name__ == "__main__":
    main()
