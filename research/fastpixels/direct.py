"""When a target pixel stamp becomes available, compute direct difference images.

Run only against paired calibrated SPOC stamps and their cadence-matched light curves.
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from columns import EPOCH, files


def image(lc, tp, sector, step):
    assert sector in EPOCH
    with fits.open(lc) as l, fits.open(tp) as h:
        H = h[1].data
        L = l[1].data
        assert l[0].header["TICID"] == h[0].header["TICID"]
        assert h[0].header["SECTOR"] == l[0].header["SECTOR"] == sector
        assert np.array_equal(L["CADENCENO"], H["CADENCENO"])
        m = h[2].data
        g = (
            (H["QUALITY"] == 0)
            & (L["QUALITY"] == 0)
            & np.isfinite(L["TIME"] + L["SAP_FLUX"] + L["MOM_CENTR1"])
        )
        t = (L["TIME"][g] - EPOCH[sector]) * 1440
        f = H["FLUX"][g].astype("f8")
        y, x = np.indices(m.shape)
        y += h[2].header["CRVAL2P"]
        x += h[2].header["CRVAL1P"]
        mask = (m & 2) > 0
        for col in np.unique(x[mask]):
            if np.unique(x[mask]).size == 2:
                other = np.unique(x[mask]).sum() - col
                true = f[:, mask & (x == col)].sum(1)
                derived = (
                    L["SAP_FLUX"][g] * (L["MOM_CENTR1"][g] - other) / (col - other)
                )
                assert np.nanmax(abs((true - derived) / L["SAP_FLUX"][g])) < 2.0e-5
        windows = (
            [("flash", -2, 5), ("A", 60, 180), ("B", 450, 590), ("C", 820, 960)]
            if sector == 104
            else [("peak", -step / 100, step / 100), ("tail", 1, 4.5)]
        )
        b = (t >= -120) & (t < -12) if sector == 104 else (t >= -40) & (t < -4)
        rows = []
        for w, lo, hi in windows:
            a = (t >= lo) & (t < hi)
            if not a.any() or not b.any():
                continue
            d = f[a].mean(axis=0) - f[b].mean(axis=0)
            for i, j in np.argwhere(np.isfinite(d)):
                rows.append(
                    [
                        sector,
                        step,
                        w,
                        a.sum(),
                        b.sum(),
                        x[i, j],
                        y[i, j],
                        mask[i, j],
                        d[i, j],
                    ]
                )
    return rows


def run(base, fast, cache):
    rows = []
    for sec, step, lc in files(base, fast):
        tp = cache / lc.name.replace("_lc.", "_tp.").replace("-lc.", "-tp.")
        if tp.exists():
            rows.extend(image(lc, tp, sec, step))
    if rows:
        pd.DataFrame(
            rows, columns="sector step window n nref x y aperture difference".split()
        ).to_csv(cache / "direct.csv", index=False)
    else:
        print("No paired target stamps available.")


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
