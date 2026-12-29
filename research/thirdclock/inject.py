"""How deep a rapid Gaussian Eclipse would have been apparent in the one available quarter?"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from check import HERE, delta, model


def run(root):
    name = next(
        r.file
        for r in pd.read_csv(HERE / "inputs.csv").itertuples()
        if r.sha256 != "failed" and r.file.endswith(".fits")
    )
    with fits.open(root / name, memmap=False) as f:
        d = f[1].data
        X = np.array(
            [d[col].astype(float) for col in ("TIME", "PDCSAP_FLUX", "SAP_FLUX")]
        )
        valid = (d["SAP_QUALITY"] == 0) & np.isfinite(X.sum(axis=0))
        t, y, _ = X[:, valid]
    m = pd.read_csv(root / "model").iloc[0]
    T = pd.read_csv(HERE / "tces.csv")
    u, v = T.iloc[:2].itertuples(index=False)
    p = u.tce_period
    good = (abs(delta(t, p, u.tce_time0bk)) > u.tce_duration / 24) & (
        abs(delta(t, p, v.tce_time0bk)) > v.tce_duration / 24
    )
    tt = t[good]
    y = y[good]
    g = Time(2454833, tt, format="jd", scale="tdb").tcb.jd - 2455197.5
    phase = np.arange(256) / 256
    weights = model(g[None, :], m, 1, phase[:, None, None], 0.02043365)
    X = weights - weights.mean(axis=1, keepdims=True)
    denom = (X**2).sum(1)
    U = X / np.sqrt(denom[:, None])
    # Additive fractional loss in the faint contaminant, expressed in aperture ppm.
    rows = []
    for peak in [0, 50, 100, 150, 200]:
        Y = y[:, None] * (1 - peak * weights[::4].T * 1e-6)
        med = (
            pd.DataFrame(Y, index=pd.to_timedelta(tt, unit="d"))
            .rolling(pd.Timedelta(days=1.5), center=True, min_periods=7)
            .median()
            .values
        )
        Q = (1 - Y / med) * 1e6
        scores = U @ Q
        jj = np.arange(64)
        beta = scores[jj * 4, jj] / np.sqrt(denom[jj * 4])
        best = scores.argmax(axis=0)
        distance = abs(delta(phase[best], 1.0, phase[jj * 4]))
        recovered = distance < 0.02
        rows.append(
            [
                peak,
                64,
                np.median(beta),
                np.quantile(beta, 0.1),
                np.quantile(beta, 0.9),
                beta[0],
                np.sum(recovered),
            ]
        )
    A = pd.DataFrame(
        rows,
        columns=["ppm", "phases", "median", "lo10", "hi90", "nominal", "recovered"],
    )
    print(A.to_string(index=False))
    A.to_csv(HERE / "injections.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
