from smctest import *
import locate
import obtain
sols=pd.read_csv('../priority/photometry.csv')
def smcmodel(n,t):
    star=catalog().loc[code(n)]
    r=sols[(sols.name==code(n))&(sols.subset=='pre')&(sols.k==2)&(sols.model=='free')].iloc[0]
    return ((t-star.E)/star.P)[:,None]-phases(t,r),np.array([r.wp,r.wq]),np.array([1.,r.dq/r.dp])
if __name__=='__main__':
    q=pd.read_csv('smcquality.csv')
    locate.model=smcmodel
    locate.approved=lambda:{(r['name'],r.sector) for _,r in q.iterrows()if r.usable}
    # Refresh only for the spatial diagnostic. Require matching time series.
    import hashlib
    h={x.split('\t')[0]:x.split('\t')[-1]for x in (V/'used.tsv').read_text().splitlines()}
    obtain.D=V;provenance=[]
    a=[]
    for n in targets:
        for name,url in obtain.cuts(n):
            p=V/name
            if not p.with_suffix('.npz').exists():continue
            if not p.exists():
                import requests,io,zipfile
                z=zipfile.ZipFile(io.BytesIO(requests.get(url,timeout=90).content))
                b=z.read(next(x for x in z.namelist() if x.endswith('.fits')))
                p.write_bytes(b)
            # Dynamic headers can change. Verify every retained time and reduced aperture.
            t,Y,*_=prep(p)
            d=np.load(p.with_suffix('.npz'))
            assert np.array_equal(t,d['t']) and np.allclose(Y,d['Y'],atol=2.e-5)
            provenance.append((name,hashlib.sha256(p.read_bytes()).hexdigest(),np.max(abs(Y-d['Y']))))
        g=locate.extract_maps(n)
        if len(g)>3:a.extend(locate.analyze(n,g))
        print(n,len(g),flush=True)
    pd.DataFrame(provenance,columns=['file','refreshed_hash','maxdiff']).to_csv('refresh.csv',index=False)
    pd.DataFrame(a,columns=pd.read_csv('positions.csv').columns).to_csv('mapsmc.csv',index=False,float_format='%.7g')
