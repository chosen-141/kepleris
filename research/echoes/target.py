from pairs import *
import os,requests,hashlib,time,gzip
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode
C=Path(os.environ.get('ECHOES','cache'))
C.mkdir(exist_ok=True,parents=True)
def pos(folder):
    ev=pd.read_csv(Path(folder)/'tce.csv',low_memory=False).set_index(['kepid','tce_plnt_num'])
    a=pd.read_csv('pairs.csv')
    v=a.query('0<se1<0.5 and 0<se2<0.5 and apart<0.8 and to11>1.5 and to22>1.5').drop_duplicates(['k1','k2'])
    rows=[]
    for r in v.itertuples():
        loc=[]
        for i,n in [(r.k1,r.n1),(r.k2,r.n2)]:
            t=ev.loc[(i,n)]
            loc.append((t.ra+t.tce_dikco_mra/(3600*np.cos(np.radians(t.dec))),t.dec+t.tce_dikco_mdec/3600))
        rows.append([r.k1,r.k2,*np.mean(loc,axis=0),r.p1,r.p2,r.apart,r.eb1,r.eb2])
    x=pd.DataFrame(rows,columns='k1 k2 ra dec p1 p2 apart eb1 eb2'.split())
    x.to_csv('locations.csv',index=False,float_format='%.11g')
    return x
def urls(D):
    x=pd.read_csv('locations.csv')
    u={}
    for j,a in enumerate(np.array_split(x.index,4)):
        fields=' OR '.join([f"1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',{r.ra:.7f},{r.dec:.7f},0.005))" for r in x.loc[a].itertuples()])
        q="SELECT s.source_id,s.ra,s.dec,s.pmra,s.pmdec,s.phot_g_mean_mag,s.bp_rp,s.parallax,s.ruwe,s.phot_variable_flag,v.best_class_name,b.frequency FROM gaiadr3.gaia_source s LEFT JOIN gaiadr3.vari_classifier_result v ON v.source_id=s.source_id LEFT JOIN gaiadr3.vari_eclipsing_binary b ON s.source_id=b.source_id WHERE "+fields
        u[f'gaia{j}']='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    for r in x.iloc[:8].itertuples():
        u[f'ztf{r.k1}']='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?'+urlencode(dict(POS=f'CIRCLE {r.ra:.7f} {r.dec:.7f} 0.001',FORMAT='csv'))
    for j,k in enumerate(['"KOI-3977" Kepler','"KIC 3245661"','"KIC 3245638"','"KOI-6271" Kepler','"KOI-3745" eclipses','"KOI-2041" Kepler']):
        u[f'lit{j}']='https://api.openalex.org/works?'+urlencode({'search':k,'per-page':30,'select':'doi,title,publication_year'})
    for i in [3245661,3245638,2438062,2438070,5024414,5024482,5467102,5467126]:
        f=str(i).zfill(9)
        for s in ['2009259160929','2012004120508']:
            name=f'kplr{f}-{s}_llc.fits'
            u[name]=f'https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/{f[:4]}/{f}/{name}'
    return u
def get(pair):
    n,u=pair
    if (C/n).exists():return True
    try:
        r=requests.get(u,timeout=45)
        print(n,r.status_code,len(r.content),r.content[:42],flush=True)
        if r.ok and r.content[:5] in [b'SIMPL',b'sourc',b'oid,e',b'{"met',b'oid,f',b'oid, ']:
            (C/n).write_bytes(r.content);return True
        if r.ok and n.startswith('ztf') and b'mag' in r.content[:450]:
            (C/n).write_bytes(r.content);return True
    except Exception as ex:print(str(ex)[:65])
    return False
if __name__=='__main__':
    D=Path(sys.argv[1]);pos(D);u=urls(D)
    for i in range(12):
        todo=[it for it in u.items() if not (C/it[0]).exists()]
        if not todo:break
        with ThreadPoolExecutor(3) as pool:
            test=todo[:2]+[todo[(i*3+3)%len(todo)]]
            if any(list(pool.map(get,test))):
                list(pool.map(get,[x for x in todo if x not in test]))
        time.sleep(48)
