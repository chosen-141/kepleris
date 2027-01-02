"""Compare separate TESS sector groups in count rate, without using fitted OGLE amplitudes."""

from validate import *


def summarize():
    maps = np.load(C / "diff_maps.npz")
    s = pd.read_csv("space.csv")
    d = pd.read_csv("targets.csv").set_index("name")
    v = pd.read_csv("validation.csv")
    rows = []
    for n, z in s.groupby("name"):
        z = z.sort_values("sector")
        if len(z) != 6:
            continue
        sign = np.sign(d.loc[n].dd1)
        w = z.iloc[:3]
        y = z.iloc[3:]
        if np.median(y.t) - np.median(w.t) < 730:
            continue
        vals = []
        for a, e in [("response", "error"), ("aperture", "apError")]:
            means = []
            for block in [w, y]:
                x = block[a].to_numpy()
                avg = x.mean()
                error = max(np.linalg.norm(block[e]) / 3, x.std(ddof=1) / np.sqrt(3))
                means.extend([avg, error])
            change = means[2] - means[0]
            vals.extend([*means, change * sign / np.hypot(means[1], means[3])])
        # equate map weights within an epoch. Resample to sky-centred radial bins.
        images = []
        for sec in z.sector:
            im, ix, iy, err = maps[n + "_" + str(sec)]
            rad = np.hypot(ix, iy)
            images.append(
                [im[rad < 1.25].mean(), im[(rad >= 1.75) & (rad < 2.6)].mean()]
            )
        contrast = np.mean(images, axis=0)
        peak = z.peakRadius.median()
        delta = sign * (y.response.to_numpy()[:, None] - w.response.to_numpy())
        rows.append(
            [
                n,
                sign,
                w.t.mean(),
                y.t.mean(),
                *vals,
                peak,
                *contrast,
                (delta > 0).sum(),
                v[(v.band == "4V") & (v.name == n)].strict.item(),
            ]
        )
    z = pd.DataFrame(
        rows,
        columns="name expected tEarly tLate early seEarly late seLate signedZ apEarly aeEarly apLate aeLate apZ peakRadius core ring pairWins strictV".split(),
    )
    z["localized"] = (
        (z.peakRadius < 1.5)
        & (z.core > z.ring)
        & (z.early + z.late > 3 * np.hypot(z.seEarly, z.seLate))
    )
    z.to_csv("space_check.csv", index=False, float_format="%.6g")
    print(
        z[
            [
                "name",
                "early",
                "late",
                "signedZ",
                "apZ",
                "pairWins",
                "strictV",
                "localized",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    summarize()
