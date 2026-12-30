"""Compare the Kepler-100 event with reaction-wheel desaturation windows."""

import numpy as np
import pandas as pd
from astropy.io import fits
from acquire import search
from scan import DT, distance, load, load_catalog, products
from revisit import shape


def main():
    k = 6521045
    g, tt = load_catalog()
    X = load(k, True)
    t, y, s, q, cx, cy, b, dx, dy, c = X
    m = distance(t, g[k], tt) > 1
    rows = []
    cuts = []
    ticks = []
    for item in products(k):
        with fits.open(search(item.split(",")[0]), memmap=False) as hd:
            d = hd[1].data
            quarter = int(hd[0].header["QUARTER"])
            for a, z, flag in zip(d["CADENCENO"], d["TIME"], d["SAP_QUALITY"]):
                if flag & 32 and np.isfinite(z):
                    ticks.append([quarter, int(a), z, int(flag)])
    event = next(row[2] for row in ticks if row[1] == 13721)
    shift = 389.3235 - event
    h = 30 * DT
    for quarter, cad, tp, flag in ticks:
        e = tp + shift
        x = (t - e) / h
        for guard in [0, 1, 2, 3, 4, 5] if cad == 13721 else [0]:
            use = (q == quarter) & m & (abs(x) < 1.8) & (abs(t - tp) > guard / 24)
            a = x[use]
            central = (abs(a) < 0.5).sum()
            if not guard and (
                central < 17 or min((a < -0.7).sum(), (a > 0.7).sum()) < 12
            ):
                continue
            Z = X[1:3, use]
            f = (1 - Z / np.median(Z, axis=1)[:, None]).T * 1.0e6
            mat = np.column_stack([a * 0 + 1, a, a * a, shape(a, h, 0.035)])
            proj = np.linalg.pinv(mat)
            beta = proj @ f
            infl = proj[-1, :, None] * (f - mat @ beta)
            block = c[use] // 6
            err = np.sqrt(
                np.sum(
                    [np.sum(infl[block == i], axis=0) ** 2 for i in np.unique(block)],
                    axis=0,
                )
            )
            row = [quarter, cad, tp, flag, e, guard, len(a), central, *beta[-1], *err]
            if not guard:
                rows.append(row)
            if cad == 13721:
                cuts.append(row)
    cols = "q cadence bk flag epoch guard_h n core pdc sap se_pdc se_sap".split()
    pd.DataFrame(rows, columns=cols).to_csv(
        "desats.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(cuts, columns=cols).to_csv(
        "removed.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(ticks, columns="q cadence bk flag".split()).to_csv(
        "wheel.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    main()
