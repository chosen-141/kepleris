"""Blind and residual BLS, isolated event search, ephemeris diagnostics and checkpoints."""
import argparse,json,time,warnings,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from kepleris.preprocessing.curves import read,flatten,mad,binflux
from kepleris.crossmatching.ephemerides import lookup,outside
from kepleris.transits.boxes import search,phase,refine
from kepleris.validation.events import diagnostics,issues

def extremes(t,y):
    result={}
    for sign,label in [(1,'bright'),(-1,'dim')]:
        scores=[]
        for width in (1/24,3/24,6/24):
            n=max(2,round(width/np.median(np.diff(t))))
            means=np.convolve(sign*y,np.ones(n)/n,'valid')
            means[(t[n-1:]-t[:len(means)])>1.2*width]=np.nan
            i=np.nanargmax(means)
            scale=mad(means) or np.nanstd(means)
            scores.append((means[i]/max(scale,.01),t[i+n//2],means[i],24*width))
        result.update({label+'_'+k:v for k,v in zip(['score','time','ppm','hours'],max(scores))})
    return result

def whiten(t,y,n):
    z=y.copy()
    freqs=[]
    for _ in range(n):
        ok=np.isfinite(z)
        sigma=max(mad(z),1e-6)
        ls=LombScargle(t[ok],np.clip(z[ok],-4*sigma,4*sigma))
        f,power=ls.autopower(minimum_frequency=.3,maximum_frequency=12,samples_per_peak=8)
        i=np.argmax(power)
        if power[i]<.025:
            break
        freqs.append(f[i])
        z-=ls.model(t,f[i])
    return z,freqs

def measure(args):
    path,root,cfg=args
    dest=root/'scan'/(path.name+'.json')
    if dest.exists():
        return
    try:
        meta,a=read(path)
        meta.update(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        t,f=a[:2]
        y=flatten(t,f)
        tess=meta['id'].startswith('TIC')
        ng=cfg['tess_grid' if tess else 'kepler_grid']
        known=lookup(meta['id'],root)
        meta['matches']=' | '.join(str(r['name'])+' '+str(r['status']) for r in known)
        meta.update(extremes(t,y),noise=mad(np.diff(y))/np.sqrt(2))
        rows=[]
        for stage in ('blind','residual'):
            if stage=='blind':
                keep=np.ones(len(t),bool)
                z=y
                freqs=[]
            else:
                keep=outside(t,known)
                if not known:
                    keep &= np.abs(phase(t,peak['period'],peak['epoch']))>.75*peak['duration']/24
                if keep.mean()<.5:
                    break
                z,freqs=whiten(t,np.where(keep,y,np.nan),6)
            x,b=binflux(t,z) if tess else (t,z)
            coarse,_=search(x,b,ng)
            peak=refine(x,b,coarse,ng)
            peak["contrast"]=coarse["contrast"]
            checks=diagnostics(a,z,peak,keep)
            matched=[str(r['name']) for r in known if abs(r['period']/peak['period']-1)<.01]
            row=dict(**meta,**peak,**checks,stage=stage,period_match=' '.join(matched),
                     masked=int((~keep).sum()),sinusoids=len(freqs))
            row['flags']=issues(row,cfg['review'])
            rows.append(row)
        tmp=dest.with_suffix('.tmp')
        tmp.write_text(json.dumps(rows,default=float))
        tmp.replace(dest)
    except Exception as exc:
        return (path.name,str(exc))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--workers',type=int,default=3)
    args=p.parse_args()
    root=args.root
    cfg=json.loads(Path('configs/survey.json').read_text())
    files=sorted((root/'data').glob('*lc.fits'))+sorted((root/'catalog').glob('*_llc.fits'))
    (root/'scan').mkdir(exist_ok=True)
    start=time.monotonic()
    with ProcessPoolExecutor(args.workers) as pool:
        for i,error in enumerate(pool.map(measure,((f,root,cfg) for f in files))):
            if i%25==0 or error:
                print(json.dumps(dict(i=i,seconds=time.monotonic()-start,error=error)),flush=True)
    rows=[r for path in sorted((root/'scan').glob('*.json')) for r in json.loads(path.read_text())]
    pd.DataFrame(rows).to_csv(root/'survey.csv',index=False)
if __name__=='__main__':
    main()
