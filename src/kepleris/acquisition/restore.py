"""Retrieve the exact usable survey files, verifying each against the original digest."""
from pathlib import Path
import argparse,hashlib,json
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from kepleris.acquisition.tess import MAST
from kepleris.anomalies.catalog import cached
from kepleris.anomalies.catalog_light import BASE,product

def restore(job):
    path,url,expected=job
    try:
        got=cached(url,path)
        if hashlib.sha256(got.read_bytes()).hexdigest()!=expected:
            raise ValueError('release digest differs')
        return (path.name,'ok')
    except (OSError,ValueError) as e:
        return (path.name,str(e))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--tess-only',action='store_true')
    args=p.parse_args()
    jobs=[]
    for r in pd.read_csv('results/products.csv').itertuples():
        if r.id.startswith('TIC'):
            jobs.append((args.root/'data'/r.file,MAST+r.file,r.sha256))
        elif not args.tess_only:
            jobs.append((args.root/'catalog'/r.file,BASE+product(int(r.id.split()[1]),r.segment),r.sha256))
    with ThreadPoolExecutor(args.workers) as pool:
        outcome=pd.DataFrame(pool.map(restore,jobs),columns=['file','status'])
    outcome.to_csv(args.root/'restore.csv',index=False)
    print(outcome.status.value_counts())
    if not (outcome.status=='ok').all():
        raise SystemExit('Check restore.csv for changed or missing files before proceeding.')
if __name__=='__main__':
    main()
