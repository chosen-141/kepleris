"""Archive targeted TESS photometry for the highest ranked disk residuals."""
from reduce import *
from obtain import urlencode,fetch,ThreadPoolExecutor
import json
def path(n):return 'G'+n.split('-')[-1]
def url(r,s=None):
    n=path(r.Index);opts=dict(ra=round(r.ra,7),dec=round(r.dec,7))
    base='https://mast.stsci.edu/tesscut/api/v0.1/'
    if s is None:return n+'-sectors',base+'sector?'+urlencode(opts)
    return n+f'-s{s}.fits',base+'astrocut?'+urlencode(dict(**opts,sector=s,x=9,y=9,units='px'))
def get(job):
    r,s=job
    key=url(r,s);f=V/key[0];stat=f.with_suffix('.summary')
    if stat.exists():return
    if not fetch(key):return
    with fits.open(f)as h:
        y=h[1].data['FLUX']
        z=(len(y),np.nanmedian(y[:,4,4]),np.nanmedian(y),np.nanmedian(h[1].data['FLUX_ERR']))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ra,dec=WCS(h[2].header).all_pix2world(*np.indices((9,9)).reshape(2,-1)[::-1],0)
            x=(ra-h[0].header['RA_OBJ'])*np.cos(np.deg2rad(r.dec))*3600
            y=(dec-h[0].header['DEC_OBJ'])*3600
    if z[1]>1 and z[2]>1 and z[3]>.1:
        g=prep(f)
        if g is not None:
            t,Y,sig,M,Z,dx,dy=g
            # Store pixels as low-precision residuals only.
            np.savez_compressed(f.with_suffix('.npz'),t=t,Y=Y.astype('f4'),s=sig,x=x,y=y,M=M.astype('f2'))
    stat.write_text(','.join(map(str,z)))
    f.unlink()
if __name__=='__main__':
    rows=list(pd.read_csv('second.csv',index_col=0).head(20).itertuples())
    jobs=[]
    with ThreadPoolExecutor(3)as pool:
        list(pool.map(fetch,[url(r) for r in rows]))
        for r in rows:
            f=V/url(r)[0]
            if not f.exists():continue
            ss=sorted(set(int(x['sector'])for x in json.loads(f.read_bytes())['results']))
            print(path(r.Index),ss,flush=True)
            jobs.append([(r,s)for s in ss])
        list(pool.map(get,[a[i] for i in range(200)for a in jobs if i<len(a)]))
