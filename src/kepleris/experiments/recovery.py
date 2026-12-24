"""Paired blind period-recovery tests on real TESS backgrounds."""
import argparse,json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from kepleris.preprocessing.curves import read,flatten,binflux
from kepleris.transits.boxes import phase,search

def trial(args):
    i,path,seed=args
    rng=np.random.default_rng(seed+i)
    meta,(t,y,*_)=read(path)
    p=np.exp(rng.uniform(np.log(.85),np.log(8)))
    dur=(p/3)**(1/3)*rng.uniform(1.65,3.3)/24
    e=t.min()+p*rng.random()
    depth=[250,500,1000,2000][i%4]
    shape=np.clip((.5-np.abs(phase(t,p,e))/dur)/.16,0,1)
    flux=y*(1-depth*1e-6*shape)
    row=dict(trial=i,tic=meta['id'],period=p,epoch=e,depth=depth,hours=24*dur)
    a,b=flatten(t,flux,.6),flatten(t,flux,1.5)
    for name,signal in [('global',1e6*(flux/np.median(flux)-1)),('median',a),('ensemble',.5*(a+b))]:
        x,z=binflux(t,signal,15)
        peak,_=search(x,z,1800,.8,8.5,(1.25,2.5,4),3)
        row[name]=peak['period']
        row[name+'_ok']=int(abs(row[name]/p-1)<.01)
    return row

def main():
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path)
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    cfg=json.loads(Path('configs/survey.json').read_text())
    stars=Path('configs/backgrounds.txt').read_text().split()
    out=args.cache/'trials'
    out.mkdir(exist_ok=True)
    start=time.perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        for j in range(0,cfg['injections'],cfg['trials_per_batch']):
            path=out/f'{j}.csv'
            if not path.exists():
                todo=[(i,args.cache/stars[(i//4)%len(stars)],cfg['seed']) for i in range(j,min(cfg['injections'],j+cfg['trials_per_batch']))]
                frame=pd.DataFrame(pool.map(trial,todo))
                frame.to_csv(path.with_suffix('.tmp'),index=False)
                path.with_suffix('.tmp').replace(path)
                print(j,len(frame),time.perf_counter()-start,flush=True)
    df=pd.concat(pd.read_csv(q) for q in out.glob('*.csv')).sort_values('trial')
    assert list(df.trial)==list(range(cfg['injections']))
    df.to_csv('results/injections.csv',index=False,float_format='%.8g')
    print(df.groupby('depth')[['global_ok','median_ok','ensemble_ok']].sum())
if __name__=='__main__':
    main()
