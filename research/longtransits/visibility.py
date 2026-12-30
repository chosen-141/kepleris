"""How much of a barely hidden transit could be observed at the edge of a data gap?"""

import numpy as np
import pandas as pd

from acquire import ROOT, plan
from morphology import trapezoid
from scan import DT
from windows import constants, proximal, readtimes


def run():
    detail = []
    out = []
    for k, files in plan([4067925, 5005121]).items():
        sources = proximal(k, files)
        if (ROOT / f"{k}.receipt").exists():
            sources = [(k, files)] + sources
        epoch, h, de, dh = constants[k]
        for source, fn in sources:
            t, s, p, q, cad = readtimes(fn)
            aliases = (
                [(333.025, 0.005), (342.136, 0.004), (559.418, 0.142)]
                if k == 4067925
                else [(515.903, 0.100), (544.377, 0.233)]
            )
            for P, dP in aliases:
                idx = np.array(
                    [n for n in range(-4, 5) if n and 115 < epoch + P * n < 1605]
                )
                u = epoch + P * idx
                for n, center in zip(idx, u):
                    for i in np.where((abs(t - center) < 0.50) & np.isfinite(s))[0]:
                        detail.append(
                            [
                                k,
                                source,
                                P,
                                n,
                                int(cad[i]),
                                t[i],
                                int(q[i]),
                                int(np.isfinite(p[i])),
                            ]
                        )
                for policy, mask in [
                    ("good", np.isfinite(p + s) & (q == 0)),
                    ("allSAP", np.isfinite(s)),
                ]:
                    T = t[mask]
                    summary = []
                    for a in [-1, 0, 1]:
                        for b in [-1, 0, 1]:
                            for c in [-1, 0, 1]:
                                y = epoch + de * a + (P + b * dP) * idx
                                H = (h + dh * c) / 24
                                count = 0
                                eq = 0
                                peak = 0
                                for center in y:
                                    i, j = np.searchsorted(
                                        T,
                                        [center - (H + DT) / 2, center + (H + DT) / 2],
                                    )
                                    if j == i:
                                        continue
                                    shape = trapezoid((T[i:j] - center) / H, H / DT)
                                    count += len(shape)
                                    eq += np.sum(shape * shape)
                                    peak = max(peak, shape.max())
                                summary.append([count, eq, peak])
                    S = np.array(summary)
                    out.append(
                        [
                            k,
                            source,
                            policy,
                            P,
                            dP,
                            *S[13],
                            (S[:, 0] == 0).sum(),
                            *S.min(axis=0),
                            *S.max(axis=0),
                        ]
                    )
    pd.DataFrame(
        detail, columns="kic source period cycle cadence bk flag pdc".split()
    ).to_csv("edge_cadences.csv", index=False, float_format="%.12g")
    pd.DataFrame(
        out,
        columns="kic source policy period dP n eff peak hidden27 min_n min_eff min_peak max_n max_eff max_peak".split(),
    ).to_csv("coverage.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
