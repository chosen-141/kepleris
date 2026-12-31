"""Keep every valid cadence, with explicit source and quality cuts."""

from screen import *
from astropy.io import fits

tics = {
    9941662: 158324245,
    3323887: 120571842,
    2444412: 137316027,
    7109675: 158992508,
    8684730: 159303995,
}


def run():
    files = pd.read_csv("files.csv")
    obs = []
    out = []
    for r in files[files.file.str.endswith("fits")].itertuples():
        f = V / r.file
        assert digest(f) == r.sha256
        with fits.open(f, memmap=False) as hd:
            h = hd[0].header
            d = hd[1].data
            kepler = f.name.startswith("k")
            if kepler:
                k = h["KEPLERID"]
                g = h["QUARTER"]
                t = d["TIME"]
                quality = d["SAP_QUALITY"]
            else:
                k = next(i for i, a in tics.items() if a == h["TICID"])
                g = h["SECTOR"]
                t = d["TIME"] + 2167.0
                quality = d["QUALITY"]
            sap = d["SAP_FLUX"].astype(float)
            pdc = d["PDCSAP_FLUX"].astype(float)
            keep = (quality == 0) & np.isfinite(t + sap + pdc) & (sap > 0) & (pdc > 0)
            if sum(keep) < 30:
                continue
            ua = sap[keep]
            ub = pdc[keep]
            values = np.column_stack(
                [
                    t[keep],
                    1e6 * (1 - ua / np.median(ua)),
                    1e6 * (1 - ub / np.median(ub)),
                ]
            )
            key = str(k) + "_" + ("K" if kepler else "T") + "_" + str(g)
            np.save(V / (key + ".npy"), values)
            obs.append(
                dict(
                    file=r.file,
                    key=key,
                    kic=k,
                    mission="K" if kepler else "T",
                    segment=g,
                    start=values[0, 0],
                    stop=values[-1, 0],
                    raw=len(t),
                    n=sum(keep),
                    dt=np.median(np.diff(values[:, 0])),
                    noise=1.048 * np.median(abs(np.diff(values[:, 2]))),
                )
            )
    a = pd.DataFrame(obs)
    assert a.key.is_unique
    a.to_csv("inventory.csv", index=False, float_format="%.12g")
    print(a.groupby(["mission", "kic"]).agg({"n": ["sum", "size"], "noise": "mean"}))
    m, t = inputs()
    s = pd.read_csv("screen0.csv").head(6)
    x = t[t.KOI.isin(s.koi)].copy()
    cols = ["KOI", "N", "time", "O-C", "TDV", "TPV", "e_TDV", "e_TPV", "Out", "Over"]
    x[cols].to_csv(V / "hol.csv", index=False)
    m.loc[
        s.koi,
        [
            "koi_period",
            "koi_time0bk",
            "koi_duration",
            "koi_depth",
            "kepid",
            "koi_kepmag",
            "ra",
            "dec",
        ],
    ].to_csv("targets.csv")


if __name__ == "__main__":
    run()
