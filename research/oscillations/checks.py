"""Kepler day-scale systematics and fixed-tone benchmark for sum predictions."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from astropy.io import fits
from evaluate import TARGETS, retrieve, read, fit, assess

KIC = 5395645
NEIGHBORS = [5395681, 5395896, 5395378, 5395873]


def compare(cache, existing, out, fetch):
    records = []
    for q in range(1,18):
        channel = None
        for k in [KIC] + NEIGHBORS:
            path = retrieve(k,q,cache,existing,fetch)
            t, Y, meta = read(k,q,path)
            channel = meta["channel"] if channel is None else channel
            with fits.open(path,memmap=False) as hdus:
                d = hdus[1].data
                flagged = d["TIME"][(d["SAP_QUALITY"] & 32) > 0]
                flagged = flagged[np.isfinite(flagged)]
                keep = np.all(np.abs(t[:,None]-flagged[None,:]) > .30,axis=1)
            z, _, _, _ = fit(t,Y,TARGETS[KIC])
            alt, _, _, _ = fit(t[keep],Y[keep],TARGETS[KIC])
            records.append(dict(**meta, same_channel=channel==meta["channel"], desat=len(flagged),
                                retained=keep.sum(), b_pct=abs(z[1,0])*100, b_clean_pct=abs(alt[1,0])*100,
                                b_sap_pct=abs(z[1,1])*100, sum_pct=abs(z[5,0])*100,
                                sum_clean_pct=abs(alt[5,0])*100))
    table = pd.DataFrame(records)
    table.round(7).to_csv(out/"controls.csv",index=False)
    print(table.groupby("kepid")[["same_channel","b_pct","b_clean_pct","sum_pct"]].agg(["min","median","max"]))


def contrast(cache, existing, out):
    results = []
    quarters = pd.read_csv(out/"quarters.csv")
    for k, freq in TARGETS.items():
        pilot, test, direct = [], [], []
        for row in quarters[quarters.kepid==k].itertuples():
            if row.role not in ["pilot", "test"]:
                continue
            t, Y, _ = read(k,row.q,retrieve(k,row.q,cache,existing,False))
            _, (early, B, res, z, early_sum) = assess(t,Y,freq)
            if row.role == "pilot":
                pilot.append(z[:,0])
            else:
                test.append((early[0], B, res[:,0]))
                direct.append(early_sum[0])
        Z = np.array(pilot)
        parent = Z[:,0]*Z[:,1]
        factor = np.vdot(parent,Z[:,5])/np.vdot(parent,parent)
        coherent = Z[:,5].mean()
        predictions = np.array([early*factor for early, _, _ in test])

        def scores(pred):
            out = []
            for z, (_, B, resid) in zip(pred,test):
                diff = resid - B @ [z.real, -z.imag]
                out.append(1-np.dot(diff,diff)/np.dot(resid,resid))
            return np.array(out)
        actual = scores(predictions)
        fixed = scores(np.full(len(test), coherent))
        persistence = scores(direct)
        lags = np.array([scores(np.roll(predictions,offset)).mean() for offset in range(1,len(test))])
        results.append(dict(kepid=k,n=len(test),mean_gain=actual.mean(),mean_fixed=fixed.mean(),
                            mean_direct=persistence.mean(), beats_direct=int((actual>persistence).sum()),
                            beats_fixed=int((actual>fixed).sum()), max_shifted=lags.max(),
                            shifts_at_least_actual=int((lags>=actual.mean()).sum())))
    summary = pd.DataFrame(results)
    print(summary.to_string(index=False))
    summary.round(7).to_csv(out/"benchmark.csv",index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--existing",type=Path)
    parser.add_argument("--output",type=Path,default=Path(__file__).parent)
    parser.add_argument("--fetch",action="store_true")
    a = parser.parse_args()
    compare(a.cache, a.existing or a.cache, a.output, a.fetch)
    contrast(a.cache, a.existing or a.cache, a.output)
