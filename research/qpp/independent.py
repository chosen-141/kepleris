"""Detector, background and event-window checks. The two cadences share exposures."""

from giant import *
from astropy import constants as c
from astropy.io import fits
from series import C
import hashlib
import sys
import requests


def comparison(base):
    field = pd.read_csv(C / "cohort.csv")
    target = path_for(base, None, False, 104)

    def geometry(file):
        h = fits.getheader(file)
        return h["CAMERA"], h["CCD"]

    wanted = geometry(target)
    rec = []
    for r in field.itertuples():
        if "s0104" not in r.search:
            continue
        fn = base / r.search
        if geometry(fn) != wanted:
            continue
        H = select(read(fn))
        t = (H[:, 0] - T0) * 1440
        prior = (t >= -180) & (t < -15)
        for label, A, B in [
            ("first", -3, 4),
            ("A", 90, 170),
            ("B", 475, 575),
            ("C", 855, 945),
        ]:
            use = (t >= A) & (t < B)
            if use.sum() < 2 or prior.sum() < 35:
                continue
            ratio = (
                np.median(H[use, 1:4], axis=0) / np.median(H[prior, 1:4], axis=0) - 1
            )
            shift = np.linalg.norm(
                np.median(H[use, 6:8], axis=0) - np.median(H[prior, 6:8], axis=0)
            )
            rec.append([r.tic, *wanted, label, prior.sum(), use.sum(), *ratio, shift])
    D = table(
        rec, "tic camera ccd stage before inside pdc sap bkg movement_px", "detector"
    )
    print(D.query("tic==206556679").round(5))
    print(
        D.query("tic!=206556679")
        .groupby("stage")
        .pdc.agg(["min", "max", "median", "size"])
    )


def echo_area(cache):
    P = pd.read_csv(ROOT / "rotation.csv").iloc[2].period_min
    rows = []
    for cad in [20, 120]:
        for reduction in ["pdc", "sap"]:
            t, y, b, z = np.load(cache / f"corrected{cad}_{reduction}.npy").T
            for method in ["local", "phase", "linear"]:
                for wid in (70.0, 100.0, 130.0):
                    for j in range(3):
                        center = 148 + P * j
                        if method == "phase":
                            Y = (1 + y) / (1 + b) - 1
                        elif method == "local":
                            Y = (1 + y) / (
                                1 + np.median(y[(t >= -120) & (t < -15)])
                            ) - 1
                        else:
                            ref = (t < -15) & (t >= -120) | (t >= 1085) & (t <= 1180)
                            Y = (1 + y) / (
                                1 + np.polyval(np.polyfit(t[ref], y[ref], 1), t)
                            ) - 1
                        use = abs(t - center) < wid
                        # Subtract a per-cycle reference from both adjacent troughs.
                        left = (t - center < -145) & (t - center >= -176)
                        right = (t - center > 145) & (t - center <= 176)
                        left &= (t < -8) | (t > 12)
                        right &= (t < -8) | (t > 12)
                        ref = np.interp(
                            t,
                            [center - 160, center + 160],
                            [np.median(Y[left]), np.median(Y[right])],
                        )
                        relief = np.mean(Y[use] - ref[use])
                        rows.append(
                            [cad, reduction, method, wid, j, np.mean(Y[use]), relief]
                        )
    R = table(
        rows, "cadence_s reduction baseline half_width_min cycle mean relief", "trough"
    )
    H = R.pivot_table(
        index=["cadence_s", "reduction", "baseline", "half_width_min"],
        columns="cycle",
        values="relief",
    )
    print(
        "Trough-relative C vs single envelope",
        (H[0] * H[2] / H[1] ** 2).agg(["min", "max"]),
    )


def energy(data):
    path = ROOT.parent / "energy"
    sys.path.insert(0, str(path))
    from calibrate import surface

    public = pd.read_csv(path / "calibrations.csv")
    data.mkdir(parents=True, exist_ok=True)
    for f in public.itertuples():
        if f.file not in ("vega.fits", "tess.txt"):
            continue
        p = data / f.file
        if not p.exists():
            response = requests.get(f.url, timeout=65)
            response.raise_for_status()
            p.write_bytes(response.content)
        assert hashlib.sha256(p.read_bytes()).hexdigest() == f.sha256
    v = fits.getdata(data / "vega.fits")
    x, r = np.loadtxt(data / "tess.txt", delimiter=",", skiprows=7, unpack=True)
    aa = x * 10
    vega = np.interp(aa, v["WAVELENGTH"], v["FLUX"])

    def band(f):
        return np.trapezoid(f * r * x, aa)

    star = pd.read_csv(C / "cohort.csv").set_index("tic").loc[TIC]
    flux = (
        4
        * np.pi
        * (1000 / star.plx * c.pc.cgs.value) ** 2
        * band(vega)
        * 10 ** (-0.4 * star.Tmag)
    )
    alt = 4 * np.pi * (star.rad * c.R_sun.cgs.value) ** 2 * band(surface(aa, star.Teff))
    energies = []
    for temp in [6000, 9000, 12000, 15000]:
        m = c.sigma_sb.cgs.value * temp**4 / band(surface(aa, temp))
        for a in (
            pd.read_csv(ROOT / "crests.csv")
            .query('stage=="all" and reduction=="pdc"')
            .itertuples()
        ):
            energies.append(
                [
                    temp,
                    a.cadence_s,
                    a.baseline,
                    a.ed_s,
                    a.ed_s * m * flux,
                    a.ed_s * m * alt,
                ]
            )
    F = table(
        energies, "flare_k cadence_s baseline ed_s vega_erg stellar_erg", "energy"
    )
    print(F.query("flare_k==9000"))
    print("grid", F[["vega_erg", "stellar_erg"]].agg(["min", "max"]))


def rapid(cache, base):
    short = pd.read_csv(ROOT / "short.csv")
    rec = []
    bank = []
    group = pd.read_csv(C / "cohort.csv").set_index("tic")
    # Compare two-minute dilution to the mean of the 20 s aperture measurements.
    for r in short.itertuples():
        nm = group.loc[r.tic, "search" if r.sector in (104, 108) else "check"]
        A = read(cache / nm.replace("s_lc.fits", "a_fast-lc.fits"))
        a = select(A)
        b = select(read(base / nm))
        p = (a[:, 0] - r.btjd) * 1440
        q = (b[:, 0] - r.btjd) * 1440
        k = np.flatnonzero(abs(q) < 3.2)
        if not len(k):
            continue
        j = k[b[k, 1].argmax()]
        i = np.argmin(abs(p))
        w = abs(p - q[j]) < 1.0
        for ref in [30, 60, 90]:
            h1 = (p >= -ref) & (p < -10)
            h2 = (q >= -ref) & (q < -10)
            y1 = a[:, 1:3] / np.median(a[h1, 1:3], axis=0) - 1
            y2 = b[:, 1:3] / np.median(b[h2, 1:3], axis=0) - 1
            rec.append(
                [
                    r.tic,
                    r.sector,
                    r.btjd,
                    r.prior,
                    ref,
                    *y1[i],
                    *y2[j],
                    w.sum(),
                    *y1[w].mean(0),
                    np.max(np.diff(p[abs(p) < 2.2])) * 60,
                ]
            )
            if ref == 60:
                for t, y, cad in [(p, y1, 20), (q, y2, 120)]:
                    for v, z in zip(t[abs(t) < 6.1], y[abs(t) < 6.1]):
                        bank.append([r.tic, r.sector, r.btjd, cad, v, *z])
    R = table(
        rec,
        "tic sector btjd previous reference fast_pdc fast_sap slow_pdc slow_sap count paired_pdc paired_sap maximum_gap_s",
        "dilution",
    )
    print(R[R.reference == 60].round(5).to_string(index=False))
    table(bank, "tic sector btjd cadence_s minutes pdc sap", "rapid")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("calibration", type=Path)
    a = p.parse_args()
    comparison(a.base)
    echo_area(a.cache)
    energy(a.calibration)
    rapid(a.cache, a.base)
