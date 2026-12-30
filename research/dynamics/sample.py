"""Form the timed-neighbor sample independently of fitted amplitudes."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from obtain import D, read


def frame(name, cols):
    # VizieR emitted two rows for units and rules.
    with (D / name).open() as f:
        start = next(i for i, s in enumerate(f) if s.startswith("KOI\t"))
    g = pd.read_csv(
        D / name,
        skiprows=[*range(start), start + 1, start + 2],
        sep="\t",
        usecols=cols,
        na_values=["", " ", "  "],
    )
    return g


def readtimings(which):
    if which == "hol":
        x = frame("times", ["KOI", "N", "tn", "O-C", "e_O-C", "f_O-C", "Over", "Out"])
        n = len(x)
        x = x[(x.Out == 0) & (x.Over == 0) & (x["f_O-C"] != "*")].copy()
        x = x.rename(columns={"O-C": "y", "e_O-C": "e"})
    else:
        x = frame("rowe2", ["KOI", "n", "tn", "TTVn", "e_TTVn"])
        n = len(x)
        x = x.rename(columns={"TTVn": "y", "e_TTVn": "e", "n": "N"})
        x["e"] *= 1440
        x["y"] *= 1440
    x = x[
        (x.e > 0) & np.isfinite(x.y + x.e + x.tn) & (abs(x.y) < 1440) & (x.e < 1440)
    ].copy()
    x["t"] = x.tn + 67.0
    return n, x[["KOI", "N", "t", "y", "e"]]


def catalogs():
    k = pd.read_csv(D / "koi.csv", low_memory=False)
    k["KOI"] = k.kepoi_name.str[1:].astype(float)
    k = k[
        ~k.koi_disposition.eq("FALSE POSITIVE")
        & k.koi_period.gt(0.25)
        & k.koi_duration.gt(0)
    ].copy()
    k = k[k.kepid.duplicated(keep=False)].copy()
    h = read("htt")
    for n in ["KOI", "Per", "T0", "Dur", "KIC"]:
        h[n] = pd.to_numeric(h[n], errors="coerce")
    m = pd.read_csv(D / "masses", low_memory=False)
    h17 = read("h17m")
    h17["Name"] = h17.Name.str.strip()
    h17 = h17.set_index("Name")
    t = read("ofir1").KOI.astype(float)
    mrot = read("mcrot")
    mrot["KIC"] = mrot.KIC.astype(int)
    mrot = mrot.set_index("KIC")
    b = k.merge(
        h[["KOI", "KIC", "Per", "V", "T0", "Dur"]],
        on="KOI",
        how="left",
        validate="one_to_one",
    )
    b["p"] = b.koi_period
    b["t0"] = b.koi_time0bk
    b["h"] = b.koi_duration / 24.0
    b["ms"] = b.koi_smass
    b["rp"] = b.koi_prad
    b["vs"] = b.V == "V"
    b["Ofir"] = b.KOI.isin(t)
    b["Hadden"] = b.kepler_name.isin(h17.index)
    b["rot"] = b.kepid.map(pd.to_numeric(mrot.Prot, errors="coerce"))
    b["Md"] = b.kepler_name.map(pd.to_numeric(h17.Md, errors="coerce"))
    b["robust"] = b.kepler_name.map(h17.R) == "1"
    b["ps_TTV"] = b.kepler_name.isin(m[m.ttv_flag == 1].pl_name)
    b["ps_mass"] = b.kepler_name.isin(m[m.pl_bmasse.notna()].pl_name)
    b["hot"] = b.vs | b.Ofir | b.Hadden | b.ps_TTV
    b["prior"] = b.hot | b.ps_mass
    b["old"] = b.groupby("kepid").prior.transform("max")
    b["class"] = np.where(b.koi_disposition.eq("CONFIRMED"), "P", "C")
    b["stable"] = b["class"].eq("P").groupby(b.kepid).transform("min")
    return b


def sample(which, b, raw=None):
    if raw is None:
        raw = readtimings(which)
    number, x = raw
    cuts = {"raw": int(number), "clean": len(x), "clean_labels": x.KOI.nunique()}
    x = x[x.KOI.isin(b.KOI)]
    cuts["multi_rows"] = len(x)
    cuts["multi_KOI"] = x.KOI.nunique()
    obs = {}
    for k, g in x.groupby("KOI"):
        t, n, y, e = g[["t", "N", "y", "e"]].to_numpy().T
        if len(t) < 8:
            continue
        # Rowe's tabulated tn follows a linear ephemeris despite the column label.
        fit = np.polyfit(n, t, 1)
        p, epoch = fit
        omc = t - np.polyval(fit, n)
        d = b[b.KOI == k].iloc[0]
        if (abs(p / d.p - 1) > 0.002) or abs(
            ((epoch - d.t0) / p + 0.5) % 1 - 0.5
        ) > 0.13:
            continue
        r = np.median(abs(y - np.median(y))) * 1.4826
        keep = (abs(y - np.median(y)) <= 8 * max(r, np.median(e))) & (
            e <= 10 * np.median(e)
        )
        if keep.sum() < 8:
            continue
        obs[k] = (t[keep], y[keep], e[keep], p, epoch, max(abs(omc)) * 1440)
    cuts["valid_KOI"] = len(obs)
    cuts["valid_rows"] = sum(len(z[0]) for z in obs.values())
    cuts["max_t_linear_res_min"] = max(z[-1] for z in obs.values())
    cuts["med_t_linear_res_min"] = float(np.median([z[-1] for z in obs.values()]))
    return obs, cuts


def sets():
    b = catalogs()
    savecols = [
        "kepid",
        "KOI",
        "p",
        "t0",
        "h",
        "ms",
        "rp",
        "ra",
        "dec",
        "rot",
        "kepler_name",
        "class",
        "vs",
        "Ofir",
        "Hadden",
        "Md",
        "robust",
        "ps_TTV",
        "ps_mass",
        "hot",
        "prior",
        "old",
        "stable",
    ]
    b[savecols].to_csv(D / "multis.csv", index=False, float_format="%.12g")
    out = {}
    for name in ["hol", "rowe"]:
        o, c = sample(name, b)
        print(name, c)
        out[name] = c
        np.savez(
            D / f"{name}.npz", **{str(k): np.column_stack(v[:3]) for k, v in o.items()}
        )
    Path("inventory.json").write_text(json.dumps(out, indent=2) + "\n")


def getset(tag="hol"):
    return pd.read_csv(D / "multis.csv"), np.load(D / f"{tag}.npz")


if __name__ == "__main__":
    sets()
