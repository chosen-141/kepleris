"""Select low-noise multiple systems before looking at the new light curves."""
from acquire import *
import json,time
if __name__=='__main__':
    src=root.parent/'catalog'/'stellar'
    if not src.exists():
        src=root/'stellar'
        fetch(('stellar',json.loads(Path('research/catalog_metrics.json').read_text())['sources'][0]['url']))
    s=pd.read_csv(src)
    d=pd.read_csv(root/'koi.csv',low_memory=False)
    g=d[~d.koi_disposition.eq('FALSE POSITIVE')].groupby('kepid').agg(n=('kepid','size'),r=('koi_prad','max'),p=('koi_period','min'))
    f=s.merge(g,on='kepid').query('n>=3 & r<8 & dutycycle>0.78 & dataspan>1350 & logg>4 & p>0.7').sort_values('rrmscdpp03p0').head(32)
    m=root.parent/'catalog'/'manifest.gz'
    if not m.exists(): m=root/'manifest.gz'
    with gzip.open(m,'rt') as h:
        paths={l.strip()[2:] for l in h if l.endswith('_llc.fits\n')}
    keys=set(f.kepid)
    wanted=sorted((p for p in paths if p.startswith('lightcurves/') and p.split('/')[2].isdigit() and int(p.split('/')[2]) in keys),key=lambda p:(list(f.kepid).index(int(p.split('/')[2])),p))
    print(len(wanted),flush=True)
    ls=[]
    with cf.ThreadPoolExecutor(4) as ex:
        for i in range(0,len(wanted),16):
            rows=list(ex.map(fetch,[(Path(p).name,base+p) for p in wanted[i:i+16]]))
            ls+=rows
            pd.DataFrame(ls,columns=['file','url','sha256','bytes']).to_csv(Path(__file__).parent/'systems.csv',index=False)
            print(i,sum(bool(r[-1]) for r in ls),flush=True)
            if not any(r[-1] for r in rows): break
