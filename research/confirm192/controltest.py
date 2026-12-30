"""At the same cadences and on the same channels, would other stars show the same dips?"""

from timing import *
from data import rows, hashlib
import sys


def extract(f):
    cache = C / "prep"
    cache.mkdir(exist_ok=True)
    intermediate = cache / (f.stem + ".npz")
    if not intermediate.exists():
        with fits.open(f, memmap=False) as hd:
            kid = hd[0].header["KEPLERID"]
            assert kid == int(f.name[4:13])
            q = hd[0].header["QUARTER"]
            channel = hd[0].header["CHANNEL"]
            table = hd[1].data
            t = table["TIME"].astype(float)
            vals = np.column_stack([table["PDCSAP_FLUX"], table["SAP_FLUX"]]).astype(
                float
            )
            ok = (table["SAP_QUALITY"] == 0) & np.isfinite(t) & np.isfinite(vals).all(1)
            vals = vals[ok]
            cad = table["CADENCENO"][ok].astype(int)
            y = (vals / np.median(vals, axis=0) - 1) * 1e6
            # Local residual veto mirrors photometry.py. Pixel periods refer to the same exposure IDs.
            res = y[:, 0] - median_filter(y[:, 0], 13, mode="nearest")
            keep = np.abs(res) < max(7 * mad(res), 1800)
            np.savez(
                intermediate,
                kid=kid,
                q=q,
                channel=channel,
                t=t[ok][keep],
                cad=cad[keep],
                y=y[keep],
            )
    with np.load(intermediate) as a:
        return [int(a[k]) for k in ("kid", "q", "channel")] + [
            a[k] for k in ("t", "cad", "y")
        ]


def measure(y, t, k, q):
    ok = np.isfinite(y).all(axis=1) & allow(t, k)
    z = y[ok]
    if len(z) < 30:
        return []
    seg = Segment("llc", q, t[ok], z, deltas(z[:, 0]), np.median(np.diff(t)))
    return [v for v in epochs(seg, k, details=True) if v["keep"]]


def weights(v):
    a = np.array([[z["depth"], z["alt_depth"], z["se"]] for z in v])
    n = len(a)
    if not n:
        return 0, np.nan, np.nan, np.nan, np.nan
    y, alt, s = a.T
    w = s**-2
    d = np.average(y, weights=w)
    return (
        n,
        d,
        np.average(alt, weights=w),
        1 / np.sqrt(w.sum()),
        np.sqrt(np.sum(w**2 * (y - d) ** 2)) * np.sqrt(n / max(n - 1, 1)) / w.sum(),
    )


def main():
    controls = pd.read_csv(D / "controls.csv").set_index("kepid")
    if "replay" in sys.argv:
        table = pd.concat(
            [pd.read_csv(path) for path in sorted((D / "inputs").glob("control*.csv"))]
        )
    else:
        table = pd.read_csv(C / "control_paths.csv")
    files = [
        C / "nearby" / name for name in table.file if (C / "nearby" / name).is_file()
    ]
    if "prepare" in sys.argv:
        for f in files:
            extract(f)
        print(len(files), "prepared")
        return
    if "replay" in sys.argv:
        permitted = {
            r["file"]
            for path in sorted((D / "inputs").glob("control*.csv"))
            for r in rows(path)
        }
        files = [p for p in files if p.name in permitted]
        assert len(files) == len(permitted)
    else:
        # Freeze only stars for which at least twelve quarters were available.
        from collections import Counter

        counts = Counter(f.name[4:13] for f in files)
        files = [f for f in files if counts[f.name[4:13]] >= 12]
    ref = {r[1]: r for r in map(extract, sorted(C.glob("*_llc.fits")))}
    curves = {q: {} for q in ref}
    record = []
    for f in files:
        kid, q, channel, t, ids, y = extract(f)
        _, _, expected, t0, i0, orig = ref[q]
        ind = np.searchsorted(ids, i0)
        good = (ind < len(ids)) & (ids[np.minimum(ind, len(ids) - 1)] == i0)
        matched = np.full_like(orig, np.nan)
        matched[good] = y[ind[good]]
        same = channel == expected
        curves[q][kid] = (matched, same, controls.loc[kid, "kind"])
        record.append(
            dict(
                file=f.name,
                kic=kid,
                quarter=q,
                channel=channel,
                same_channel=same,
                used=len(t),
                coincident=good.sum(),
                sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
        )
    products = pd.DataFrame(record)
    (D / "inputs").mkdir(exist_ok=True)
    for i in range(0, len(products), 480):
        products.iloc[i : i + 480].to_csv(
            D / "inputs" / f"control{i // 480}.csv", index=False
        )
    print(
        "control stars",
        products.kic.nunique(),
        "files",
        len(products),
        "data",
        products.used.sum(),
        "overlap same channel",
        products.query("same_channel").coincident.sum(),
    )
    singles = []
    stack = []
    coverage = []
    measurements = []
    for q, (_, _, _, t, ids, target) in ref.items():
        for kid, (matched, same, kind) in curves[q].items():
            if not same:
                continue
            for trial in "ABC":
                for z in measure(matched, t, trial, q):
                    measurements.append((kid, kind, trial, z))
        for group in ("near", "matched", "both"):
            matched = [
                value[0]
                for value in curves[q].values()
                if value[1] and (group == value[2] or group == "both")
            ]
            if len(matched) < 3:
                continue
            v = np.stack(matched)
            support = np.sum(np.isfinite(v[:, :, 0]), axis=0)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                # Remove long trends before combining stars with different intrinsic modulation.
                for source in v:
                    for col in source.T:
                        keep = np.isfinite(col)
                        if keep.sum() > 100:
                            col[keep] -= median_filter(
                                col[keep], size=73, mode="reflect"
                            )
                common = np.nanmedian(v, axis=0)
            common[support < max(3, 0.4 * len(v))] = np.nan
            coverage.append(
                dict(
                    group=group,
                    q=q,
                    sources=len(v),
                    supported=np.isfinite(common[:, 0]).sum(),
                    total=len(t),
                )
            )
            for k in "ABCbcd":
                for tag, flux in [
                    ("median", common),
                    ("target_shared", target + common * 0),
                    ("target_minus_median", target - common),
                ]:
                    for z in measure(flux, t, k, q):
                        stack.append((group, tag, k, z))
    for key in ("singles", "stack"):
        cohorts = measurements if key == "singles" else stack
        index = sorted(set((i, j, k) for i, j, k, z in cohorts))
        report = []
        for i, j, k in index:
            a = [z for h, m, t, z in cohorts if (h, m, t) == (i, j, k)]
            n, d, alt, formal, se = weights(a)
            report.append(
                dict(
                    group=i,
                    series=j,
                    signal=k,
                    events=n,
                    mean=d,
                    sap=alt,
                    formal=formal,
                    event_se=se,
                    ratio=d / se if se > 0 else np.nan,
                )
            )
        pd.DataFrame(report).to_csv(
            D / ("controls_" + key + ".csv"), index=False, float_format="%.10g"
        )
    pd.DataFrame(coverage).to_csv(D / "controls_coverage.csv", index=False)


if __name__ == "__main__":
    main()
