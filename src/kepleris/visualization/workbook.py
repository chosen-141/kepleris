"""Regenerate the teaching extracts. Contains spoilers for the blind exercises."""
import argparse
import csv
from pathlib import Path

import numpy as np
from astropy.io import fits

# letter, TIC, BTJD origin, hours, minutes per bin, peak vertical axis in ppm
SAMPLES = [
    ("A", 469882717, 1329, 24, 20, 3200),
    ("B", 38508792, 1343, 4, 2, 8000),
    ("C", 92631388, 1343, 4, 2, 8000),
]


def extract(path, tic, start, hours, minutes):
    """Keep clean cadences, centre each product independently and bin in time."""
    with fits.open(path) as product:
        head = product[0].header
        if (head["TICID"], head["SECTOR"]) != (tic, 1):
            raise ValueError("Unexpected product")
        d = product[1].data
        t = (d["TIME"] - start) * 24
        flux = np.array([d["PDCSAP_FLUX"], d["SAP_FLUX"]], dtype=float)
        ok = (d["QUALITY"] == 0) & (t >= 0) & (t < hours) & np.isfinite(flux).all(axis=0)
        # Keep the last eight hours of A out of both fitting and normalization.
        reference = ok & (t < 16)
        ppm = 1e6 * (flux[:, ok] / np.median(flux[:, reference], axis=1)[:, None] - 1)
        time = t[ok]
    if minutes == 2:
        return np.column_stack([time, ppm.T, np.ones_like(time)])
    bins = np.floor(time * 60 / minutes).astype(int)
    rows = []
    for idx in np.unique(bins):
        use = bins == idx
        rows.append([np.median(time[use]), *np.median(ppm[:, use], axis=1), use.sum()])
    return np.array(rows)


def export(out, label, points, lo, hi, limit):
    with (out / f"{label}.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["hour", "corrected_ppm", "aperture_ppm", "cadences"])
        for t, y, z, n in points:
            writer.writerow([f"{t:.5f}", round(y), round(z), int(n)])
    if np.max(abs(points[:, 1])) >= limit:
        raise ValueError("Plot would clip data")
    tags = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 780 295" '
        'font-family="sans-serif" font-size="14" fill="#173457">',
        f'<title>Sample {label}, corrected flux change in parts per million versus hour</title>',
        '<rect width="780" height="295" fill="#f5f8fa"/>',
        f'<text x="24" y="29" font-weight="bold">{label}   /   Flux change (ppm)</text>',
        '<text x="756" y="29" text-anchor="end">TESS   ·   Sector 1</text>',
    ]
    for i in range(9):
        x = 76 + 84 * i
        v = lo + (hi - lo) * i / 8
        tags += [f'<path d="M{x} 49v188" stroke="#dce6ec"/>',
                 f'<text x="{x}" y="258" text-anchor="middle">{v:g}</text>']
    for i in range(5):
        y = 49 + i * 47
        value = round(limit * (2-i) / 2)
        stroke = "#8096a8" if value == 0 else "#ccd9e2"
        tags += [f'<path d="M76 {y}h672" stroke="{stroke}"/>',
                 f'<text x="65" y="{y+5}" text-anchor="end">{value}</text>']
    dots = "".join(f"M{76+672*(t-lo)/(hi-lo):.1f} {143-94*y/limit:.1f}h.01"
                   for t, y in points[:, :2])
    tags += [f'<path d="{dots}" stroke="#007674" stroke-width="6" stroke-linecap="round"/>',
             '<text x="412" y="283" text-anchor="middle">Elapsed hours</text>', '</svg>']
    (out / f"{label}.svg").write_text("\n".join(tags) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--output", type=Path, default=Path("research/exercises"))
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    for label, tic, start, hours, minutes, limit in SAMPLES:
        path = args.cache / f"tess2018206045859-s0001-{tic:016d}-0120-s_lc.fits"
        rows = extract(path, tic, start, hours, minutes)
        export(args.output, label, rows[rows[:, 0] < 16], 0, min(hours, 16), limit)
        if label == "A":
            export(args.output, "A-check", rows[rows[:, 0] >= 16], 16, 24, limit)


if __name__ == "__main__":
    main()
