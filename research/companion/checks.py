"""Post-selection controls for mode combinations and leakage."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from modes import ROOT, ORBIT, P, data, phasors, refine, basis, projection

TRIPLES = [(35,16,-1,3),(16,20,1,4),(31,33,-1,0),(5,6,1,4)]


def combinations(K,T,f,output):
    rows=[]
    for label, table in [("Kepler",K),("Q0-9",K[K[:,3]<=9]),("Q10-17",K[K[:,3]>9]),("TESS",T)]:
        z=phasors(table,f)[:,0]
        if label.startswith("Q"):
            ff,loo=refine(table[:,0],table[:,1],table[:,3],f[:44])
        else:
            ff=f
        for i,j,s,k in TRIPLES:
            delta=ff[i]+s*ff[j]-ff[k]
            angle=np.angle(z[i]*z[j]**s/z[k])
            rows.append(dict(sample=label,i=i,j=j,sign=s,target=k,
                             phase_at_fixed_freq=angle,detuning=delta if label!="TESS" else np.nan,
                             amp_i=abs(z[i]),amp_j=abs(z[j]),amp_target=abs(z[k])))
    frame=pd.DataFrame(rows)
    frame.to_csv(output/"combinations.csv",index=False,float_format="%.9g")
    print(frame.to_string(index=False),flush=True)


def local_density(f, output):
    # Search half-width = the inverse full baseline. Hold all selected frequencies
    # fixed. Shift the putative target over nearby unrelated frequencies to count
    # how often its coincidence quality can be matched by any line pair.
    rng=np.random.default_rng(1517)
    rows=[]
    for idx in (0,1,3,4):
        a=np.delete(f[:44],idx if idx>=4 else 0)
        a=a[4 if idx>=4 else 3:]
        i,j=np.triu_indices(len(a),k=1)
        pairs=np.sort(np.r_[a[i]+a[j],np.abs(a[i]-a[j]),2*a])
        tol=.00068
        for width in [.02,.05,.10]:
            probes=f[idx]+np.r_[0,rng.uniform(-width,width,10000)]
            left=np.searchsorted(pairs,probes-tol)
            right=np.searchsorted(pairs,probes+tol)
            count=right-left
            near=np.searchsorted(pairs,probes).clip(1,len(pairs)-1)
            dist=np.minimum(abs(pairs[near]-probes),abs(pairs[near-1]-probes))
            rows.append(dict(id=idx,width=width,observed=count[0],
                             pseudo_median=np.median(count[1:]),pseudo_equal_or_more=np.mean(count[1:]>=count[0]),
                             nearest=dist[0],pseudo_as_close=np.mean(dist[1:]<=dist[0]),
                             pseudo_within_2em5=np.mean(dist[1:]<=.00002)))
    d=pd.DataFrame(rows)
    d.to_csv(output/"density.csv",index=False,float_format="%.9g")
    print(d.to_string(index=False),flush=True)


def leakage(K,f,output):
    t,y,s,q=K.T
    z=phasors(K,f)[:,0]
    intrinsic=basis(t,f[4:44])[:,1:]@np.r_[z[4:44].real,-z[4:44].imag]
    rows=[]
    for width in [.12,.16,.22]:
        for secondary in [False,True]:
            good=abs((t+P/2)%P-P/2) > width
            if secondary:
                good &= abs((t%P)-P/2) > width
            coeff=phasors(K[good],f)[:,0]
            for j in (0,1,3,44):
                a=projection(basis(t[good],f[[j]]),intrinsic[good])
                rows.append(dict(id=j,width=width,secondary=secondary,n=good.sum(),
                                 fitted_ppm=abs(coeff[j]),cos_ppm=coeff[j].real,
                                 sin_ppm=-coeff[j].imag,isolated_leak_ppm=np.hypot(*a[1:])))
    df=pd.DataFrame(rows)
    df.to_csv(output/"leakage.csv",index=False,float_format="%.9g")
    print(df.groupby("id")[["fitted_ppm","isolated_leak_ppm"]].agg(["min","max"]))


def sector_check(T,f,output):
    # TESS angle uncertainty by leave-one-sector-out, including correlated noise
    # within a sector but not accounting for frequency selection.
    z=phasors(T,f)[:,0]
    sections=np.unique(T[:,3])
    rows=[]
    for sector in sections:
        h=phasors(T[T[:,3]!=sector],f)[:,0]
        for i in (0,1,3,4,16,20,35):
            rows.append(dict(omit=sector,id=i,amp=abs(h[i]),phase=np.angle(h[i]),
                             change=np.angle(h[i]/z[i])))
    df=pd.DataFrame(rows)
    df.to_csv(output/"tess.csv",index=False,float_format="%.8g")
    print(df.groupby("id")[["amp","change"]].agg(["min","max"]))


if __name__=="__main__":
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument("kepler",type=Path)
    opt.add_argument("tess",type=Path)
    opt.add_argument("--output",type=Path,default=ROOT)
    a=opt.parse_args()
    f=pd.read_csv(a.output/"lines.csv").freq.to_numpy()
    K,T=data(a.kepler),data(a.tess,True)
    local_density(f,a.output)
    leakage(K,f,a.output)
    combinations(K,T,f,a.output)
    sector_check(T,f,a.output)
