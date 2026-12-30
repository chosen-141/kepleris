"""Event diagnostics for every retained residual BLS peak and its reflected control."""

import numpy as np
import pandas as pd

from individual import DT
from photometry import spec
from pulsator import whiten
from waveform import residual


def probe(data, row):
    t, y, m, _, _e, q, _c, o, _ps = data
    r = (y - m) * row.sign
    keep = o & (
        abs(r - np.median(r[o])) < 7 * np.median(abs(r[o] - np.median(r[o]))) * 1.4826
    )
    p, h, a = row.period, row.duration / 24, row.epoch
    N = np.rint((t - a) / p).astype(int)
    x = t - (a + N * p)
    j = np.flatnonzero(keep & (abs(x) < 1.5 * h))
    values = []
    quarters = []
    for ix in np.split(j, np.flatnonzero(np.diff(N[j]) != 0) + 1):
        if not len(ix):
            continue
        z = x[ix]
        mid = abs(z) < h / 2
        if min(sum(mid), sum(z < -0.5 * h), sum(z > 0.5 * h)) < max(2, 0.52 * h / DT):
            continue
        Z = np.column_stack((np.ones_like(z), z))
        F = residual(Z, mid.astype(float))
        values.append(-F @ r[ix] / (F @ F))
        quarters.append(q[ix[0]])
    d = np.array(values)
    if len(d) < 2:
        return {"used": len(d)}
    qa = np.array(quarters)
    early = d[qa <= 8]
    late = d[qa > 8]
    return {
        "used": len(d),
        "support_clean": sum(d > 0),
        "local": np.mean(d),
        "local_se": np.std(d, ddof=1) / np.sqrt(len(d)),
        "med": np.median(d),
        "n1": len(early),
        "n2": len(late),
        "first": np.mean(early) if len(early) else np.nan,
        "last": np.mean(late) if len(late) else np.nan,
    }


def spectrum(data):
    t, y, m, _, _e, _q, _c, o, _ps = data
    keep = o & (abs(y - m) < 260)
    f, a = spec(t[keep], (y - m)[keep])
    return f, a


def main():
    peaks = pd.read_csv("extra_peaks.csv")
    out = []
    specrows = []
    for kic, df in peaks.groupby("kic"):
        for name, kw in [
            ("main", {}),
            ("SAP", {"source": "SAP_FLUX"}),
            ("more", {"days": 18, "n": 24, "drift": 12}),
        ]:
            if name == "more" and kic != 11013201:
                continue
            data = whiten(kic, **kw)
            if kic == 11013201:
                f, a = spectrum(data)
                specrows.extend(
                    {"model": name, "frequency_d": nu, "semi_ppm": amp}
                    for nu, amp in zip(f, a)
                )
                print(name, list(zip(f[:5].round(6), a[:5].round(2))), flush=True)
            for row in df.itertuples():
                g = probe(data, row)
                g.update(
                    kic=kic,
                    period=row.period,
                    epoch=row.epoch,
                    mask=name,
                    sign=row.sign,
                    formal=row.formal,
                )
                if kic == 11013201:
                    j, k = np.unravel_index(
                        np.argmin(
                            abs(f[:, None] - np.arange(1, 20)[None, :] / row.period)
                        ),
                        (len(f), 19),
                    )
                    g.update(
                        harmonic=k + 1,
                        frequency=f[j],
                        cycles=abs(f[j] - (k + 1) / row.period) * np.ptp(data[0]),
                    )
                out.append(g)
    d = pd.DataFrame(out)
    d.to_csv("extra_vet.csv", index=False, float_format="%.8g")
    pd.DataFrame(specrows).to_csv(
        "residual_power.csv", index=False, float_format="%.8g"
    )
    print(
        d[(d["mask"] == "main") & ((d.period < 30) | (d.used >= 4))][
            [
                "kic",
                "period",
                "sign",
                "used",
                "local",
                "local_se",
                "first",
                "last",
                "frequency",
                "harmonic",
                "cycles",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
