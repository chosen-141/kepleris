"""Other target pixel cutouts, an alias sanity check, and source audit."""

from survey import *
from astropy.io import fits


def pixels():
    rows = []
    for f in sorted(CACHE.glob("kplr*_lpd-targ.fits.gz")):
        k = int(f.name[4:13])
        if k == 6521045:
            continue
        e, h = {4067925: (223.697, 0.47792), 8874090: (171.4803, 0.6130095)}.get(
            k, (389.319, 0.591)
        )
        with fits.open(f) as hd:
            d = hd[1].data
            t = d["TIME"].astype(float)
            a = (hd[2].data & 2) > 0
            z = d["FLUX"].astype(float)[:, a]
            x, y = np.indices(a.shape)[::-1]
            good = np.isfinite(t + z.sum(1)) & ((d["QUALITY"] & ~8320) == 0)
            col = x[a][np.nanargmax(np.nanmedian(z[good], axis=0))]
            wing = x[a] != col
            pt = np.column_stack([d["POS_CORR1"], d["POS_CORR2"]])
            valid = good & np.isfinite(pt.sum(1))
            for half in [0.77, 1.18, 1.52]:
                for pointing in (False, True):
                    m = valid & (abs(t - e) < half)
                    v = t[m] - e
                    X = np.column_stack([np.ones(len(v)), v, v * v])
                    if pointing:
                        X = np.column_stack([X, pt[m]])
                    b = profile(t[m], e, h, DT, 0.025)
                    u = b - X @ np.linalg.lstsq(X, b, rcond=None)[0]
                    f0 = np.nanmedian(z[m], axis=0)
                    frac = f0[wing].sum() / f0.sum()
                    vals = -1e6 * (u @ z[m]) / (u @ u) / f0.sum()
                    rows.append(
                        [
                            k,
                            e,
                            half,
                            pointing,
                            hd[0].header["CHANNEL"],
                            len(v),
                            b.sum(),
                            frac,
                            vals.sum(),
                            vals[wing].sum(),
                            vals[wing].sum() - frac * vals.sum(),
                        ]
                    )
    pd.DataFrame(
        rows,
        columns="kic epoch half pointing channel n template_sum wingfrac total wing discrepancy".split(),
    ).to_csv("other_pixels.csv", index=False, float_format="%.8g")


def k199():
    t, s, p, q = read(5113822)
    m = np.isfinite(t + p + s) & ((q.astype(int) & ~8320) == 0)
    t, s, p = t[m], s[m], p[m]
    rows = []
    points = []
    for e in 453.137 + np.arange(4) * (1464.127 - 453.137) / 3:
        for label, Y in [("SAP", s), ("PDC", p)]:
            for rad in [0.42, 0.48, 0.6, 0.8, 1.15]:
                i = abs(t - e) < rad
                u = t[i] - e
                yy = 1e6 * (Y[i] / np.median(Y[i]) - 1)
                b = profile(t[i], e, 12.75 / 24, DT, 0.06)
                if rad == 0.8:
                    points.extend([[e, label, j, k] for j, k in zip(u, yy)])
                for deg in (1, 2):
                    A = np.polynomial.polynomial.polyvander(u, deg)
                    r = b - A @ np.linalg.lstsq(A, b, rcond=None)[0]
                    D = -(r @ yy) / (r @ r)
                    dof = len(u) - deg - 2
                    err = np.std(
                        yy + D * b - A @ np.linalg.lstsq(A, yy + D * b, rcond=None)[0],
                        ddof=deg + 2,
                    ) / np.sqrt(r @ r)
                    rows.append(
                        [
                            e,
                            label,
                            rad,
                            deg,
                            (u < -0.28).sum(),
                            (u > 0.28).sum(),
                            D,
                            err,
                        ]
                    )
    pd.DataFrame(
        rows, columns="epoch flux half deg before after depth err".split()
    ).to_csv("alias199.csv", index=False, float_format="%.9g")
    pd.DataFrame(points, columns="epoch flux day ppm".split()).to_csv(
        "alias199_data.csv", index=False, float_format="%.9g"
    )


def extra():
    links = []
    for f in sorted(CACHE.glob("oa[0-6]")):
        for rec in json.loads(f.read_text())["results"]:
            links.append([f.name, rec["title"], rec["doi"], rec["publication_year"]])
    pd.DataFrame(links, columns="query title doi year".split()).to_csv(
        "literature.csv", index=False
    )


def inventory():
    rows = []
    for path in ["sources", "additional", "supplement", "beyond", "prf", "field"]:
        data = pd.read_csv(path + ".csv")
        for a in data.itertuples():
            if a.sha256 == "failed":
                continue
            n = a.file
            f = CACHE / n
            if getattr(a, "origin", "new") == "previous":
                f = search(n)
            assert digest(f) == a.sha256
            if not ("fits" in n):
                continue
            with fits.open(f) as h:
                k = h[0].header.get("KEPLERID", 0)
                if n == "prf.fits":
                    kind = "PRF"
                    k = 6521045
                elif "s" in n and n[0].isdigit() and not n.startswith("kplr"):
                    k = int(n.split("s")[0])
                    kind = "TESS"
                elif n.endswith(".gz"):
                    kind = "SC_pixels" if n == "spix.fits.gz" else "LC_pixels"
                elif n.endswith("_llc.fits"):
                    kind = "LC"
                else:
                    kind = "SC"
                rows.append(
                    [
                        n,
                        k,
                        kind,
                        0 if kind == "PRF" else len(h[1].data),
                        f.stat().st_size,
                        a.sha256,
                        path,
                    ]
                )
    x = pd.DataFrame(rows, columns="file kic kind rows bytes sha256 source".split())
    x.to_csv("inventory.csv", index=False)
    print(
        x.groupby("kind").agg(
            files=("file", "size"), n=("rows", "sum"), bytes=("bytes", "sum")
        )
    )


if __name__ == "__main__":
    pixels()
    k199()
    extra()
    inventory()
