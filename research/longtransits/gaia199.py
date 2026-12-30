"""Gaia scene audit around the published Kepler-199 pair."""

import numpy as np
import pandas as pd
from acquire import PRE, ROOT, fetch, digest


def main():
    r = pd.read_csv("extra_sources.csv").query('file=="5113822.gaia"').iloc[0]
    f = ROOT / r.file
    assert fetch((f, r.url)) and digest(f) == r.sha256
    df = pd.read_csv(f, dtype={"source_id": str})
    host = df[df.source_id == "2076391669999950720"].iloc[0]
    stars = pd.read_csv(PRE / "stellar")
    tce = pd.read_csv(PRE / "tce.csv", low_memory=False)

    def sep(ra, dec, a, b):
        return np.hypot((ra - a) * np.cos(np.deg2rad(b)), dec - b) * 3600

    df["arcsec"] = sep(df.ra, df.dec, host.ra, host.dec)
    s = stars[sep(stars.ra, stars.dec, host.ra, host.dec) < 90]
    rows = []
    for v in df.sort_values("arcsec").itertuples():
        z = sep(s.ra, s.dec, v.ra, v.dec)
        j = s.loc[z.idxmin()]
        same = z.min() < 0.5
        k = int(j.kepid) if same else 0
        matched = tce[tce.kepid == k]
        g = 10 ** (-0.4 * (v.phot_g_mean_mag - host.phot_g_mean_mag))
        target = v.source_id == host.source_id
        depth = (2.74 / (0.927 * 109.1)) ** 2 * 1.0e6
        # Two stars admitted through the aperture. Throughput ratios are hypotheses.
        needed = [
            depth * (1 + g * alpha) / (g * alpha) if not target else depth
            for alpha in [1, 0.1, 0.01]
        ]
        rows.append(
            [
                v.source_id,
                v.arcsec,
                v.phot_g_mean_mag,
                v.ruwe,
                v.parallax,
                v.phot_variable_flag,
                k,
                z.min(),
                g,
                *needed,
                len(matched),
            ]
        )
    pd.DataFrame(
        rows,
        columns="gaia arcsec G ruwe parallax variable kic nearest_kic_arcsec relative_flux ppm_equal ppm_tenth ppm_hundredth tces".split(),
    ).to_csv("scene199.csv", index=False, float_format="%.9g")
    v = tce[tce.kepid == 5113809].iloc[0]
    clocks = []
    for bk in [453.137, 1464.127]:
        nearest = (
            v.tce_time0bk + np.rint((bk - v.tce_time0bk) / v.tce_period) * v.tce_period
        )
        clocks.append(
            [
                5113809,
                bk,
                v.tce_time0bk,
                v.tce_period,
                v.tce_depth,
                v.tce_duration,
                nearest,
                (bk - nearest) * 24,
            ]
        )
    pd.DataFrame(
        clocks, columns="kic center epoch period depth hours near offset_h".split()
    ).to_csv("clock199.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
