"""Download validated SPOC products from the Sector 1 inventory, without running shell input."""
import argparse, concurrent.futures, hashlib, json, random, re, time
from pathlib import Path
from io import BytesIO
from astropy.io import fits
import pandas as pd
import requests

TOI="https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+*+from+toi&format=csv"
SCRIPT="https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_1_lc.sh"
MAST="https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/"
FOCUS={144048277,231090784,369715879}

def inventory(root):
    for name,url in [('sector.sh',SCRIPT),('toi.csv',TOI)]:
        path=root/name
        if not path.exists():
            r=requests.get(url,timeout=90)
            r.raise_for_status()
            path.write_bytes(r.content)
    names=re.findall(r'-o (tess\d+-s0001-\d+-\d+-s_lc.fits)',(root/'sector.sh').read_text())
    products={int(f.split('-')[2]):f for f in names}
    if not products:
        raise ValueError("empty manifest")
    known=set(pd.read_csv(root/'toi.csv').tid)
    rng=random.Random(450)
    ids=rng.sample(list(products),len(products))
    return [products[i] for i in sorted(ids,key=lambda i:i not in known) if i not in FOCUS]

def fetch(root,name):
    path=root/name
    if path.exists():
        return None
    for retry in range(3):
        try:
            r=requests.get(MAST+name,timeout=35)
            if r.status_code==429:
                time.sleep(int(r.headers.get("Retry-After",60)))
                continue
            r.raise_for_status()
            with fits.open(BytesIO(r.content)) as f:
                assert f[0].header['TICID']==int(name.split('-')[2]) and f[0].header['SECTOR']==1
                assert 'PDCSAP_FLUX' in f[1].columns.names and len(f[1].data)>1000
                if 'CHECKSUM' in f[1].header and f[1].verify_checksum()!=1:
                    raise ValueError("bad checksum")
            tmp=path.with_suffix('.part')
            tmp.write_bytes(r.content)
            tmp.replace(path)
            return dict(name=name,sha256=hashlib.sha256(r.content).hexdigest(),size=len(r.content))
        except Exception as e:
            error=str(e)
            time.sleep(2**retry)
    return dict(name=name,error=locals().get('error','rate limited'))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path)
    p.add_argument('--limit',type=int,default=500)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    root=args.cache
    root.mkdir(exist_ok=True,parents=True)
    todo=inventory(root)[:args.limit]
    (root/'plan.txt').write_text('\n'.join(todo)+'\n')
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool, (root/'download.jsonl').open('a') as out:
        for i,row in enumerate(pool.map(lambda name:fetch(root,name),todo)):
            if row:
                print(json.dumps(row),file=out,flush=True)
            if i%100==0:
                print(time.time(),i,row,flush=True)
if __name__=='__main__':
    main()
