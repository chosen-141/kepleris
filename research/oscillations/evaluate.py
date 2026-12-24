"""Quarter-level tests of fixed combination frequencies in Kepler photometry.

Only Q2 and Q11 (Q12 for 9848000) were used to choose the target frequencies.
Separate the parent-mode measurement and the test of a combination term in time.
"""
from __future__ import annotations

import argparse
import io
import hashlib
from pathlib import Path
from urllib.request import urlopen

from astropy.io import fits
import numpy as np
import pandas as pd

BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/"
DATES = ("2009166043257 2009259160929 2009350155506 2010078095331 2010174085026 "
         "2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 "
         "2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 "
         "2013098041711 2013131215648").split()
# Fixed from the pilot spectra, in cycles per day. Parent indices are fixed.
TARGETS = {5395645: (.53741, .33346, .60130),
           5545866: (.472975, .45399, .4992),
           5567130: (.57358, .80575, .45131),
           9848000: (.58460, .51134, .656)}
ABSENT = {5545866: [6, 10, 14], 9848000: [7, 11, 15]}


def retrieve(k, q, cache, existing, fetch):
    code = f"{k:09}"
    name = f"kplr{code}-{DATES[q-1]}_llc.fits"
    path = existing/name if (existing/name).exists() else cache/name
    if not path.exists() and fetch:
        with urlopen(BASE+f"{code[:4]}/{code}/{name}", timeout=90) as response:
            raw = response.read()
        with fits.open(io.BytesIO(raw)) as hdus:
            if hdus[0].header["KEPLERID"] != k or hdus[0].header["QUARTER"] != q:
                raise ValueError("wrong product")
            _ = hdus[1].data["SAP_QUALITY"]
        path.write_bytes(raw)
    return path


def read(k, q, path):
    with fits.open(path, memmap=False) as hdus:
        hdr = hdus[0].header
        if hdr["KEPLERID"] != k or hdr["QUARTER"] != q:
            raise ValueError("wrong product")
        d = hdus[1].data
        a = np.array([d[key] for key in ["TIME", "PDCSAP_FLUX", "SAP_FLUX",
                                         "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2"]], float)
        ok = (d["SAP_QUALITY"] == 0) & np.isfinite(a).all(axis=0)
        t, y, s, b, c1, c2 = a[:, ok]
        if len(t) < 200:
            raise ValueError("insufficient coverage")
        Y = np.column_stack([y/np.median(y)-1, s/np.median(s)-1, b, c1, c2])
        meta = dict(kepid=k, q=q, channel=hdr["CHANNEL"], n=len(t),
                    first=t[0], last=t[-1], sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        return t, Y, meta


def design(t, freq):
    angle = 2*np.pi*np.outer(t, freq)
    x = (t-t.mean()) / np.ptp(t)
    return np.column_stack([np.ones(len(t)), x, x*x, x*x*x, np.cos(angle), np.sin(angle)])


def fit(t, Y, anchors):
    a, b, c = anchors
    full = [a, b, c, 2*a, 2*b, a+b]
    X = design(t, full)
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    z = beta[4:10] - 1j*beta[10:]
    base = np.delete(X, [9, 15], axis=1)
    target = X[:, [9, 15]]
    # Project out all nuisance terms for the sum-frequency contrast.
    Q = np.linalg.qr(base, mode="reduced")[0]
    B = target - Q @ (Q.T @ target)
    res = Y - Q @ (Q.T @ Y)
    improvement = np.sum((B @ beta[[9, 15]])**2, axis=0) / np.sum(res**2, axis=0)
    return z, improvement, B, res


def assess(t, Y, anchors):
    z, improvement, B, res = fit(t, Y, anchors)
    phase = np.angle(z[5]/(z[0]*z[1]))
    fields = dict(a_pct=abs(z[0,0])*100, b_pct=abs(z[1,0])*100,
                  sum_pct=abs(z[5,0])*100, sap_sum_pct=abs(z[5,1])*100,
                  closure=phase[0], sap_closure=phase[1], pdc_gain=improvement[0],
                  sap_gain=improvement[1], bkg_gain=improvement[2],
                  centroid_gain=max(improvement[3:]))
    first = t < t[0]+np.ptp(t)/2
    if min(first.sum(), (~first).sum()) < 300:
        return fields, None
    early, _, _, _ = fit(t[first], Y[first], anchors)
    # Neither the second-half parent amplitudes nor the second-half sum amplitude
    # contribute to the prediction. The test residual is projected on nuisance terms.
    _, _, B, res = fit(t[~first], Y[~first], anchors)
    return fields, (early[0]*early[1], B, res, z, early[5])


def summarize(k, rows, workings):
    pilot = [q for q in workings if rows[q]["role"] == "pilot"]
    hold = [q for q in workings if rows[q]["role"] == "test"]
    if len(pilot) != 2 or len(hold) < 4:
        raise ValueError("Incomplete pilot or insufficient test quarters")
    z = np.array([workings[q][3] for q in pilot])
    x = z[:,0]*z[:,1]
    gain = np.sum(np.conj(x)*z[:,5], axis=0)/np.sum(abs(x)**2, axis=0)
    # Pilot gain predicts a complex sum amplitude from two first-half amplitudes.
    values = []
    for q in hold:
        parent, B, res, _, _ = workings[q]
        pred = gain[:2]*parent[:2]
        field = np.array([pred.real, -pred.imag])
        expected = B @ field
        baseline = np.sum(res[:,:2]**2, axis=0)
        delta = 1-np.sum((res[:,:2]-expected)**2, axis=0)/baseline
        rows[q].update(predict_gain=delta[0], sap_predict_gain=delta[1])
        values.append(delta)
    values = np.array(values)
    # Quarter-level phases under the null of independence and rotational symmetry.
    phase = np.array([rows[q]["closure"] for q in hold])
    circular = np.exp(1j*(phase-np.angle(gain[0])))
    test = circular.real.mean()
    rng = np.random.default_rng(427)
    null = np.cos(rng.uniform(-np.pi, np.pi, size=(50000,len(hold)))).mean(axis=1)
    nominal = (1+(null>=test).sum())/(1+len(null))
    return dict(kepid=k, f1=TARGETS[k][0], f2=TARGETS[k][1], f3=TARGETS[k][2],
                pilot_phase=np.angle(gain[0]), pilot_factor=abs(gain[0]), n_test=len(hold),
                closure_R=abs(circular.mean()), mean_cos=test, phase_tail=nominal,
                times_four=min(1., 4*nominal), positive=int((values[:,0]>0).sum()),
                sap_positive=int((values[:,1]>0).sum()), median_gain=np.median(values[:,0]),
                median_sap_gain=np.median(values[:,1]))


def main(cache, existing, out, fetch):
    cache.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    results, summaries = [], []
    for k, freq in TARGETS.items():
        rows, workings = {}, {}
        for q in range(1, 18):
            if q in ABSENT.get(k, []):
                continue
            path = retrieve(k, q, cache, existing, fetch)
            t, Y, meta = read(k, q, path)
            pilot = q in {2, 12 if k == 9848000 else 11}
            role = "pilot" if pilot else ("test" if np.ptp(t) >= 60 else "short")
            metrics, working = assess(t, Y, freq)
            if working is None:
                role = "sparse"
            if role in ["pilot", "test"]:
                workings[q] = working
            rows[q] = dict(**meta, role=role, **metrics)
        summaries.append(summarize(k, rows, workings))
        results.extend(rows.values())
    pd.DataFrame(results).round(8).to_csv(out/"quarters.csv",index=False)
    summary = pd.DataFrame(summaries).round(8)
    summary.to_csv(out/"summary.csv",index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--existing", type=Path, help="Reuse pilot files here")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing public Kepler products")
    a = parser.parse_args()
    main(a.cache, a.existing or a.cache, a.output, a.fetch)
