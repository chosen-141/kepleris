"""A conditional line-frequency audit of KIC 7515679 using Kepler and TESS."""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

P = 5.546085013
ORBIT = 1/P
EPOCH = 133.503296
ROOT = Path(__file__).parent


def data(directory, tess=False):
    """Quality-zero samples outside primary transit, time in days from conjunction."""
    pattern = "tess*158555987*lc.fits" if tess else "kplr007515679-*llc.fits"
    rows = []
    for path in sorted(directory.glob(pattern)):
        with fits.open(path,memmap=False) as h:
            d = h[1].data
            q = h[0].header["SECTOR" if tess else "QUARTER"]
            assert h[0].header["TICID" if tess else "KEPLERID"] == (158555987 if tess else 7515679)
            t = d["TIME"].astype(float) + (2167 if tess else 0)
            y = np.column_stack([d[k] for k in ("PDCSAP_FLUX","SAP_FLUX")]).astype(float)
            good = d["QUALITY" if tess else "SAP_QUALITY"] == 0
            good &= np.isfinite(y).all(axis=1) & np.isfinite(t)
            good &= abs((t-EPOCH+P/2)%P-P/2) > .12
            t, y = t[good], y[good]
            y = 1e6*(y/np.median(y,axis=0)-1)
            base = np.vander((t-t.mean())/np.ptp(t),4)
            y -= base @ np.linalg.lstsq(base,y,rcond=None)[0]
            rows.append(np.column_stack([t-EPOCH, y, np.full(len(t),q)]))
    return np.vstack(rows)


def basis(t, freq):
    angle = np.outer(t, 2*np.pi*freq)
    return np.column_stack((np.ones(len(t)), np.cos(angle), np.sin(angle)))


def projection(X, y):
    return np.linalg.solve(X.T @ X, X.T @ y)


def discover(t,y,n=40):
    """Select additional peaks from Kepler PDCSAP residuals with joint amplitude refits."""
    freq = np.array([ORBIT, 2*ORBIT, 3*ORBIT, .35882])
    X = basis(t,freq)
    gram = X.T @ X
    cross = X.T @ y
    for _ in range(n):
        residual = y - X @ np.linalg.solve(gram, cross)
        ls = LombScargle(t,residual)
        grid, power = ls.autopower(minimum_frequency=.03,maximum_frequency=3.3,
                                   samples_per_peak=8, method="fast")
        seed = grid[np.nanargmax(power)]
        selected = minimize_scalar(lambda f: -ls.power(f,method="cython"),
                                   bounds=(seed-.00013,seed+.00013),method="bounded",
                                   options={"xatol":1e-10}).x
        extra = basis(t,np.array([selected]))[:,1:]
        gram = np.block([[gram, X.T@extra],[extra.T@X, extra.T@extra]])
        cross = np.r_[cross,extra.T@y]
        X = np.column_stack((X,extra))
        freq = np.append(freq,selected)
    return freq


def joint(t,y,freq):
    """Jacobian for the line amplitudes and fitted frequency coordinates only."""
    X = basis(t,freq)
    beta = projection(X,y)
    n = len(freq)
    residual = y-X@beta
    derivative = (2*np.pi*(t-t.mean())[:,None] / np.ptp(t)) * (
        X[:,4:n+1]*beta[n+4:] - X[:,n+4:]*beta[4:n+1])
    return np.column_stack((X,derivative)), residual


def refine(t,y,segment,seeds):
    """Joint Gauss-Newton step and approximate delete-quarter frequency shifts."""
    f = seeds.copy()
    for _ in range(8):
        X, residual = joint(t,y,f)
        step = projection(X,residual)[1+2*len(f):]/np.ptp(t)
        f[3:] += np.clip(step,-.00006,.00006)
        if np.max(abs(step)) < 1e-9:
            break
    X, residual = joint(t,y,f)
    gram = X.T@X
    cross = X.T@residual
    loo = []
    for q in np.unique(segment):
        Xq = X[segment==q]
        delta = np.linalg.solve(gram-Xq.T@Xq, cross-Xq.T@residual[segment==q])
        loo.append(np.r_[np.zeros(3),delta[1+2*len(f):]/np.ptp(t)])
    return f, np.array(loo)


def phasors(table, freq):
    t, y, s, q = table.T
    # Accumulate in blocks so a TESS run does not require a large design matrix.
    X = basis(t[:1],freq)
    gram = np.zeros((X.shape[1],X.shape[1]))
    xy = np.zeros((X.shape[1],2))
    for start in range(0,len(t),4096):
        sl = slice(start,start+4096)
        X = basis(t[sl],freq)
        gram += X.T@X
        xy += X.T@table[sl,1:3]
    beta = np.linalg.solve(gram,xy)
    return beta[1:1+len(freq)] - 1j*beta[1+len(freq):]


def jackknife(delta):
    n = len(delta)
    return np.std(delta,axis=0)*np.sqrt(n-1)


def relations(f, loo):
    records = []
    for target in (0,1,3,4):
        for i in range(4,len(f)):
            for j in range(4,len(f)):
                if target in (i,j):
                    continue
                for sign in (-1,1):
                    if sign==1 and j<i:
                        continue
                    diff = f[i]+sign*f[j]-f[target]
                    if abs(diff) < .00068:
                        delta = loo[:,i]+sign*loo[:,j]-loo[:,target]
                        records.append(dict(target=target,i=i,j=j,sign=sign,
                                            delta=diff,se=jackknife(delta)))
    return pd.DataFrame(records).sort_values(["target","delta"],key=abs)


def run(cache, tess, out):
    out.mkdir(exist_ok=True,parents=True)
    K,T = data(cache), data(tess,True)
    t, y, _, q = K.T
    seeds = discover(t,y)
    f, loo = refine(t,y,q,seeds)
    side = 4*ORBIT-f[3]
    probes = np.r_[f,side,f[3]/2,1/5.5904352,2/5.5904352]
    coeff = dict(kepler=phasors(K,probes),tess=phasors(T,probes),
                 early=phasors(K[q<=9],probes),late=phasors(K[q>=10],probes))
    table = pd.DataFrame(dict(freq=probes,se=np.r_[jackknife(loo),[np.nan]*4]))
    for name, z in coeff.items():
        table[name+"_amp"] = abs(z[:,0])
        table[name+"_phase"] = np.angle(z[:,0])
        table[name+"_sap_amp"] = abs(z[:,1])
    table.to_csv(out/"lines.csv",index_label="id",float_format="%.10g")
    rel = relations(f,loo)
    rel.to_csv(out/"pairs.csv",index=False,float_format="%.10g")
    print("retained",len(K),len(T),"Rayleigh",1/np.ptp(t))
    print(table.iloc[np.r_[0:9,44:48]].round(7).to_string())
    print(rel.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kepler",type=Path)
    parser.add_argument("tess",type=Path)
    parser.add_argument("--output",type=Path,default=ROOT)
    a = parser.parse_args()
    run(a.kepler,a.tess,a.output)
