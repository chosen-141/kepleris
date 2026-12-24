"""Check symmetric products and first long-cadence aliases in a shorter exposure stream."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from modes import ROOT,data,phasors,basis


def run(cache,tess,out):
    f = pd.read_csv(out/"lines.csv").freq.to_numpy()
    K,T = data(cache),data(tess,True)
    pairs = [(35,16,3),(31,33,0),(16,20,4),(5,6,4)]
    plus = np.array([f[i]+f[j] if k in (0,3) else abs(f[i]-f[j]) for i,j,k in pairs])
    all_freq = np.r_[f,plus]
    rows=[]
    for label,table in [("Kepler",K),("TESS",T)]:
        z = phasors(table,all_freq)[:,0]
        for p,(i,j,k) in enumerate(pairs):
            sibling = abs(z[len(f)+p])
            amp = abs(z[k])
            rows.append(dict(mission=label,i=i,j=j,k=k,sibling=plus[p],
                             sibling_ppm=sibling,target_ppm=amp,ratio=sibling/amp))
    frame = pd.DataFrame(rows)
    frame.to_csv(out/"siblings.csv",index=False,float_format="%.9g")
    print(frame.to_string(index=False))
    # Use median Kepler LC spacing and allow ±0.02/d for annual structure,
    # cadence approximation and frequency uncertainty. No Kepler alias fit.
    sampling = 1/np.median(np.diff(K[:,0]))
    residual = T[:,1].copy()
    for start in range(0,len(T),4096):
        s = slice(start,start+4096)
        residual[s] -= basis(T[s,0],all_freq)[:,1:]@np.r_[z.real,-z.imag]
    ls = LombScargle(T[:,0],residual)
    rows = []
    for i in (0,1,3,4,16,35):
        for sign in (-1,1):
            fc = sampling+sign*f[i]
            grid = fc+np.arange(-.02,.02005,.0001)
            power = ls.power(grid,method="fast")
            best = grid[np.argmax(power)]
            amp = np.linalg.norm(ls.model_parameters(best)[1:])
            atten = abs(np.sinc(best/sampling))
            rows.append(dict(id=i,sampling=sampling,centre=fc,peak=best,
                             tess_resid_ppm=amp,LC_atten=atten,equiv_ppm=amp*atten))
    frame = pd.DataFrame(rows)
    frame.to_csv(out/"aliases.csv",index=False,float_format="%.9g")
    print(frame.round(5).to_string(index=False))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kepler",type=Path)
    ap.add_argument("tess",type=Path)
    ap.add_argument("--output",type=Path,default=ROOT)
    a=ap.parse_args()
    run(a.kepler,a.tess,a.output)
