"""Exploratory moving-block null. Compare full-grid maxima on selected curves."""
import argparse,json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from kepleris.transits.oscillators import clean
from kepleris.transits.boxes import search
from kepleris.preprocessing.curves import read,binflux,flatten

def paired(df):
    good=df[df['flags'].fillna('')=='']
    pairs=good.merge(good,on='id',suffixes=('_a','_b'))
    return pairs[(pairs.segment_a<pairs.segment_b)&(abs(pairs.period_a/pairs.period_b-1)<.002)]

def permutation(z,block,rng):
    pieces=np.split(z,np.arange(block,len(z),block))
    return np.concatenate([pieces[i] for i in rng.permutation(len(pieces))])

def worker(args):
    path,draws,seed,root=args
    out=root/'nulls'/(path.name+'.json')
    if out.exists():
        return
    meta,a=read(path)
    t=a[0]
    if path.name.startswith('tess'):
        t,z=binflux(t,flatten(t,a[1]))
        grid=(3500,.65,12,(1,2,3,4.5),4)
    else:
        z,_=clean(a)
        grid=(6000,1,40,(1.5,2.5,4,6),4)
    ok=np.isfinite(z)
    t,z=t[ok],z[ok]
    observed=search(t,z,*grid)[0]
    rng=np.random.default_rng(seed)
    block=round(.5/np.median(np.diff(t)))
    sims=[search(t,permutation(z,block,rng),*grid)[0]['snr'] for _ in range(draws)]
    hits=int(np.sum(sims>=observed['snr']))
    row=dict(id=meta['id'],segment=meta['segment'],draws=draws,seed=seed,block=block,
             max_snr=observed['snr'],null95=np.percentile(sims,95),exceed=hits,p=(1+hits)/(1+draws))
    out.write_text(json.dumps(row))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--draws',type=int,default=199)
    p.add_argument('--workers',type=int,default=3)
    args=p.parse_args()
    root=args.root
    (root/'nulls').mkdir(exist_ok=True)
    pairs=paired(pd.read_csv(root/'long.csv'))
    files=[root/'catalog'/q for q in list(pairs.file_a)+list(pairs.file_b)]
    files+=list((root/'data').glob('*0031870361*fits'))
    with ProcessPoolExecutor(args.workers) as pool:
        for i,_ in enumerate(pool.map(worker,[(f,args.draws,421+i,root) for i,f in enumerate(files)])):
            print(i,flush=True)
    d=pd.DataFrame([json.loads((root/'nulls'/(f.name+'.json')).read_text()) for f in files])
    d['bonferroni_review']=np.minimum(1,len(d)*d.p)
    d['bonferroni_all']=np.minimum(1,(len(pd.read_csv(root/'survey.csv'))+len(pd.read_csv(root/'long.csv')))*d.p)
    d.to_csv('results/nulls.csv',index=False,float_format='%.8g')
if __name__=='__main__':
    main()
