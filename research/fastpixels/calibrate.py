"""Verify first moment closure on available SPOC pixel products."""

from pathlib import Path
import sys
import pandas as pd
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parent


def run(base):
    rows = []
    sources = pd.concat(
        [
            pd.read_csv(ROOT.parent / "coolstars" / f)
            for f in ("receipts.csv", "extension/receipts.csv")
        ]
    )
    for r in (
        sources[sources.filename.str.endswith("_tp.fits")]
        .drop_duplicates("filename")
        .itertuples()
    ):
        fn = base / r.filename
        lc = base / r.filename.replace("_tp.fits", "_lc.fits")
        if not lc.exists():
            print("Not paired", r.filename)
            continue
        with fits.open(fn) as h, fits.open(lc) as l:
            pix = h[1].data
            a = l[1].data
            mask = h[2].data
            origins = np.array([h[2].header["CRVAL1P"], h[2].header["CRVAL2P"]])
            y, x = np.indices(mask.shape)
            x += origins[0]
            y += origins[1]
            F = a["SAP_FLUX"].astype(float)
            U = a["MOM_CENTR1"]
            V = a["MOM_CENTR2"]
            good = (a["QUALITY"] == 0) & np.isfinite(F + U + V) & (F > 0)
            image = pix["FLUX"][good].astype(float)
            assert np.array_equal(a["CADENCENO"], pix["CADENCENO"])
            for bit in [2, 8, 10]:
                J = (mask & bit) > 0
                if not J.any():
                    continue
                f = image[:, J]
                p = f.sum(1)
                diff = (p - F[good]) / F[good]
                err = np.hypot(f @ x[J] / p - U[good], f @ y[J] / p - V[good])
                rows.append(
                    [
                        h[0].header["TICID"],
                        h[0].header["SECTOR"],
                        bit,
                        J.sum(),
                        len(f),
                        np.nanmedian(abs(diff)),
                        np.nanmedian(err),
                        np.nanpercentile(err, 99),
                        np.nanmax(err),
                    ]
                )
    G = pd.DataFrame(
        rows,
        columns="tic sector mask pixels n flux_med position_med position_99 position_max".split(),
    )
    print(G.to_string(index=False))
    G.to_csv(ROOT / "calibration.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
