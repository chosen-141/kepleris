"""Explore early MACHO observations for SMC fields without using them to fit timing."""
from backwards import *
from vault import H,acquire,pd
from archive_fetch import fetch
from concurrent.futures import ThreadPoolExecutor
import hashlib
def match(pair):
    n,k=pair
    f='m%d.gz'%k
    url='https://macho.nci.org.au/macho_stars/DumpStar_%d.txt.gz'%k
    try:p,url=fetch((f,url))
    except Exception as exc:
        print(exc)
        return pd.DataFrame([dict(name=n,field=k,sep=np.nan,url=url,hash=str(exc))])
    r=catalog().loc[n]
    matched=[]
    for a in pd.read_csv(p,sep=';',header=None,usecols=range(5),names=['field','tile','seq','ra','dec'],chunksize=30000):
        def angle(s):
            x=s.str.split(':',expand=True).astype(float)
            return x[0]+np.where(x[0]<0,-1,1)*(x[1]/60+x[2]/3600)
        a['sep']=3600*np.hypot((15*angle(a.ra)-r.ra)*np.cos(np.radians(r.dec)),angle(a.dec)-r.dec)
        matched.append(a.nsmallest(4,'sep'))
    z=pd.concat(matched).nsmallest(4,'sep')
    z['name']=n
    z['url']=url
    z['hash']=hashlib.sha256(p.read_bytes()).hexdigest()
    print(z.iloc[:,:7].to_string(index=False),flush=True)
    return z
if __name__=='__main__':
    todo=[('OGLE-SMC-ECL-'+n,k) for n,k in [('02828',207),('03437',203),('01775',212)]]
    with ThreadPoolExecutor(2) as pool:
        a=pd.concat(pool.map(match,todo))
        a.to_csv('smc_positions.csv',index=False,float_format='%.9g')
        jobs=[(r.name,f'{int(r.field)}.{int(r.tile)}.{int(r.seq)}')for r in a.groupby('name').head(1).itertuples() if r.sep<1.5]
        d=pd.DataFrame(pool.map(acquire,jobs),columns='name file url size hash status'.split())
        d.to_csv('smc_files.csv',index=False)
        print(d)
    main('smc_files.csv','smc_check.csv')
    import baseline
    baseline.run('smc_files.csv','smc_seasons.csv')
