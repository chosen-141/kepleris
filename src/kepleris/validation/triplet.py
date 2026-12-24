"""Post-selection stress test of equally spaced peaks in TIC 231090784."""
import argparse, itertools, json, hashlib, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from kepleris.validation.focus import good
from kepleris.anomalies.catalog import cached

PIETRAS='https://content.cld.iop.org/journals/0004-637X/935/2/143/revision2/apjac8352.tar.gz'

def eligible(t):
    parts=np.split(t,np.flatnonzero(np.diff(t)>.01)+1)
    return np.concatenate([a[60:-60] for a in parts if len(a)>=150])

def mismatch(a):
    # Last dimension lists times in chronological order.
    indices=np.array(list(itertools.combinations(range(a.shape[-1]),3)))
    i,j,k=indices.T
    return np.min(np.abs(a[...,i]-2*a[...,j]+a[...,k]),axis=-1)*1440

def simulate(t,n,rng,draws):
    # Condition on pulse counts, gap mask and approximate peak exclusion.
    out=[]
    while sum(map(len,out))<draws:
        a=np.sort(rng.choice(t,(draws,n)),axis=1)
        out.append(a[(np.diff(a,axis=1)>=.10).all(axis=1)])
    return mismatch(np.concatenate(out)[:draws])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path)
    root=p.parse_args().cache
    pulses=pd.read_csv('research/focus/pulses.csv')
    archive=cached(PIETRAS,root/'flare3.tar.gz')
    with tarfile.open(archive) as f:
        lines=f.extractfile('datafile.txt').readlines()
    prior=[(int(l[11:13]),float(l[14:23])) for l in lines if l[:10].strip()==b'231090784']
    rng=np.random.default_rng(217)
    n=100000
    best=np.full(n,np.inf)
    record={}
    for sector,g in pulses.groupby('sector'):
        if len(g)<3:
            continue
        file=next(root.glob(f'*s{sector:04d}*231090784*_lc.fits'))
        d=fits.getdata(file,1)
        t=d['TIME'][good(d)]
        obs=mismatch(g.btjd.to_numpy())
        null=simulate(eligible(t),len(g),rng,n)
        best=np.minimum(best,null)
        record[int(sector)]=dict(pulses=len(g),min_mismatch_minutes=obs,within=int((null<=obs).sum()))
    t0,t1,t2=pulses.query('sector==97').btjd.values[:3]
    step=(t2-t0)/2
    rows=[]
    for file in sorted(root.glob('*231090784*_lc.fits')):
        d=fits.getdata(file,1)
        m=good(d)
        t=d['TIME'][m]
        sector=fits.getheader(file)['SECTOR']
        for k in range(int(np.ceil((t.min()-t0)/step)),int(np.floor((t.max()-t0)/step))+1):
            mid=t0+k*step
            on=abs(t-mid)<.01
            side=(abs(t-mid)>.025)&(abs(t-mid)<.07)
            r=dict(sector=sector,cycle=k,btjd=mid,core=on.sum(),side=side.sum())
            if on.sum()>=6 and side.sum()>=20:
                for col in ('PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2'):
                    x=d[col][m].astype(float)
                    base=np.median(x[side])
                    if col.endswith('FLUX'):
                        r[col+'_max_pct']=100*(x[on].max()/base-1)
                        r[col+'_median_pct']=100*(np.median(x[on])/base-1)
                    else:
                        r[col+'_delta']=np.median(x[on])-base
            rows.append(r)
    frame=pd.DataFrame(rows)
    frame.to_csv('results/predictions.csv',index=False,float_format='%.9g')
    threshold=min(v['min_mismatch_minutes'] for v in record.values())
    result=dict(period_days=step,epoch=t0,sectors=record,draws=n,any_sector_as_close=int((best<=threshold).sum()),
                pietras_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),prior_matches_10min=[
                    dict(sector=int(r.sector),peak=r.btjd,prior=peak) for r in pulses.itertuples() for s,peak in prior
                    if r.sector==s and abs(peak-r.btjd)<10/1440])
    print(result)
    print(frame.query('sector==97').round(4).to_string(index=False))
    Path('results/triplet.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    main()
