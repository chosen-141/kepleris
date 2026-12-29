"""Follow the nearest Gaia object for independent survey samples."""
from target import *
def collect():
    a=[]
    for j in range(4):
        if not (C/f'gaia{j}').exists():continue
        g=pd.read_csv(C/f'gaia{j}',dtype={'source_id':str})
        for r in pd.read_csv('locations.csv').itertuples():
            d=3600*np.hypot((g.ra-r.ra)*np.cos(np.radians(r.dec)),g.dec-r.dec)
            if d.min()>2:continue
            h=g.iloc[d.argmin()]
            period=1/h.frequency if pd.notna(h.frequency) else np.nan
            t=np.minimum(abs(np.array([.25,1/3,.5,1,2,3,4])*r.p1/period-1),abs(np.array([.25,1/3,.5,1,2,3,4])*r.p2/period-1))
            a.append([r.k1,r.k2,r.p1,r.p2,h.source_id,h.ra,h.dec,d.min(),d.nsmallest(2).iloc[-1],h.phot_g_mean_mag,h.best_class_name,period,t.min()])
    return pd.DataFrame(a,columns='k1 k2 p1 p2 source ra dec sep second G kind period fractional'.split()).sort_values('k1')
def more():
    g=collect()
    url={}
    for h in g.itertuples():
        if not pd.isna(h.kind):
            url[f'g{h.source}']=f'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/epphot&Source={h.source}&-out.all'
    ids=[5308419,5308387,5866104,5866099]
    for i in ids:
        f=str(i).zfill(9)
        for s in ['2009259160929','2012004120508','2012179063303']:
            name=f'kplr{f}-{s}_llc.fits'
            url[name]=f'https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/{f[:4]}/{f}/{name}'
    return url
def ext(p):
    n,u=p
    if not n.startswith('g'):return get(p)
    try:
        r=requests.get(u,timeout=35)
        print(n,r.status_code,len(r.content),flush=True)
        if r.ok and b'#Table' in r.content:
            (C/n).write_bytes(r.content);return True
    except Exception as ex:print(str(ex)[:45])
    return False
if __name__=='__main__':
    for i in range(14):
        todo=[it for it in more().items() if not (C/it[0]).exists()]
        if not todo:break
        with ThreadPoolExecutor(3) as pool:
            test=todo[:2]+[todo[(i+3)%len(todo)]]
            if any(list(pool.map(ext,list(dict(test).items())))):
                list(pool.map(ext,[x for x in todo if x not in test]))
        time.sleep(43)
