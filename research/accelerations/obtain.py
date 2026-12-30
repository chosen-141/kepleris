from common import *
from targets import code
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
import requests,hashlib,zipfile,io,time
D=Path(os.getenv('A','external'));D.mkdir(exist_ok=True)
focus='S09446 L45447 L30241 L17185 L21066 S09564 L08694 L14016 L06746 S09803 L28913 L30421'.split()
def urls(v):
    a=catalog().loc[code(v)]
    ra,dec=round(a.ra,7),round(a.dec,7)
    yield v+'-sectors','https://mast.stsci.edu/tesscut/api/v0.1/sector?'+urlencode(dict(ra=ra,dec=dec))
    query=f"SELECT TOP 400 source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,phot_variable_flag,has_epoch_photometry,non_single_star FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.012)) ORDER BY phot_g_mean_mag"
    yield v+'-gaia','https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
    for i,host in enumerate(['vizier.cfa.harvard.edu','vizier.cds.unistra.fr']):
        if i:continue
        for s,cat in [('vsx','B/vsx/vsx'),('ga','I/355/gaiadr3'),('asas','II/366/catalog'),('var','I/358/veb')]:
            yield v+'-'+s,'https://'+host+'/viz-bin/asu-tsv?'+urlencode({'-source':cat,'-c':f'{ra} {dec:+}','-c.rs':10,'-out.all':'','-out.max':50})
    query=f"select top 30 main_id,ra,dec,otype,nbref from basic where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},0.002))"
    for k,host in enumerate(['simbad.cfa.harvard.edu','simbad.cds.unistra.fr']):
        yield v+'-sim'+str(k),f'https://{host}/simbad/sim-tap/sync?'+urlencode(dict(request='doQuery',lang='ADQL',format='csv',query=query))
def fetch(pair):
    n,url=pair
    f=D/n
    if f.exists():return True
    try:
        r=requests.get(url,timeout=85)
        b=r.content
        print(n,r.status_code,len(b),b[:32],flush=True)
        if r.ok and not b.lstrip().startswith(b'<') and len(b):
            if n.endswith('fits'):
                z=zipfile.ZipFile(io.BytesIO(b))
                b=z.read(next(x for x in z.namelist() if x.endswith('.fits')))
                if not b.startswith(b'SIMPLE'):return False
            f.write_bytes(b)
            with open(D/'used.tsv','a')as h:print(n,url,len(b),hashlib.sha256(b).hexdigest(),sep='\t',file=h)
            return True
    except Exception as e:print(n,str(e)[:130],flush=True)
    return False
def cuts(v,n=0):
    p=D/(v+'-sectors')
    if not p.exists():return
    a=catalog().loc[code(v)]
    secs=sorted(set(int(x['sector']) for x in json.loads(p.read_bytes())['results']))
    for s in secs[:n or None]:
        yield v+f'-s{s}.fits','https://mast.stsci.edu/tesscut/api/v0.1/astrocut?'+urlencode(dict(ra=round(a.ra,7),dec=round(a.dec,7),sector=s,x=9,y=9,units='px'))
if __name__=='__main__':
    with ThreadPoolExecutor(3)as p:
        if 'cuts'in sys.argv:
            jobs=[list(cuts(k)) for k in (sys.argv[2:] or focus[:3])]
            list(p.map(fetch,[x[j] for j in range(150) for x in jobs if j<len(x)]))
        else:list(p.map(fetch,[r for v in (sys.argv[1:] or focus) for r in urls(v)]))
