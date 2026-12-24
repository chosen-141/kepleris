"""Search independently prewhitened Kepler quarters, with no masking of KOIs."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse,json,time
import pandas as pd
import numpy as np
from kepleris.transits.survey import whiten
from kepleris.transits.boxes import search,phase
from kepleris.preprocessing.curves import read,flatten,mad
from kepleris.validation.events import diagnostics,issues

def clean(a):
    t,f=a[:2]
    y=flatten(t,f)
    return whiten(t,y,8)

def scan(args):
    file,root,cfg=args
    dest=root/'long'/(file.name+'.json')
    if dest.exists():
        return
    try:
        meta,a=read(file)
    except ValueError as exc:
        return str(exc)
    t=a[0]
    z,fs=clean(a)
    peak,_=search(t,z,6000,1.0,40,(1.5,2.5,4,6),4)
    freq=1/peak['period']
    df=.0004
    fit,_=search(t,z,101,1/(freq+df),1/(freq-df),(1,1.5,2,2.5,3,4,5,6),6)
    fit['contrast']=peak['contrast']
    checks=diagnostics(a,z,fit,np.ones(len(t),bool))
    ph=phase(t,fit['period'],fit['epoch'])/fit['period']
    out=(abs(ph)>fit['duration']/24/fit['period'])&np.isfinite(z)
    bins=np.linspace(-.5,.5,41)
    means=np.histogram(ph[out],bins,weights=z[out])[0]/np.maximum(1,np.histogram(ph[out],bins)[0])
    row=dict(**meta,file=file.name,**fit,**checks,sinusoids=len(fs),oot_range=np.ptp(means)/fit['depth'])
    row['flags']=issues(row,cfg['review'])
    tmp=dest.with_suffix('.tmp')
    tmp.write_text(json.dumps(row,default=float))
    tmp.replace(dest)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--workers',type=int,default=3)
    args=p.parse_args()
    root=args.root
    cfg=json.loads(Path('configs/survey.json').read_text())
    files=sorted((root/'catalog').glob('*_llc.fits'))
    (root/'long').mkdir(exist_ok=True)
    start=time.monotonic()
    with ProcessPoolExecutor(args.workers) as pool:
        for i,error in enumerate(pool.map(scan,((f,root,cfg) for f in files))):
            if i%50==0 or error:
                print(json.dumps(dict(i=i,seconds=time.monotonic()-start,error=error)),flush=True)
    rows=[json.loads(f.read_text()) for f in sorted((root/'long').glob('*.json'))]
    pd.DataFrame(rows).to_csv(root/'long.csv',index=False)
if __name__=='__main__':
    main()
