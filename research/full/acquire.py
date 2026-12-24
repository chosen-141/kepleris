"""Retrieve mission-wide Kepler photometry, pixels and independent catalogue tables."""
import requests,sys,hashlib,gzip,concurrent.futures as cf
from pathlib import Path
from urllib.parse import urlencode
import pandas as pd
root=Path(sys.argv[1])
root.mkdir(parents=True,exist_ok=True)
base="https://stpubdata.s3.amazonaws.com/kepler/public/"
tap="https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query="
gaia="https://gea.esac.esa.int/tap-server/tap/sync?"
def fetch(item):
    name,url=item
    dest=root/name
    try:
        if not dest.exists():
            r=requests.get(url,timeout=65)
            r.raise_for_status()
            if name.endswith('.gz'): assert r.content.startswith(b'\x1f\x8b')
            if name.endswith('.fits'): assert r.content.startswith(b'SIMPLE')
            if name.endswith('.csv'): assert b'<' not in r.content[:50]
            dest.write_bytes(r.content)
        return name,url,hashlib.sha256(dest.read_bytes()).hexdigest(),dest.stat().st_size
    except Exception as e:
        print(name,str(e)[:60],flush=True)
        return name,url,'failed',0
def pool(jobs,output):
    with cf.ThreadPoolExecutor(4) as ex:
        a=pd.DataFrame(ex.map(fetch,jobs.items()),columns=['file','url','sha256','bytes'])
        print(len(a),(a.bytes>0).sum())
        a.to_csv(Path(__file__).parent/output,index=False)
if __name__=='__main__':
    jobs={'tce.csv':tap+"select+*+from+q1_q17_dr25_tce",'ps.csv':tap+"select+*+from+ps+where+pl_name='Kepler-1517+b'",'koi.csv':tap+'select+*+from+cumulative'}
    stars={7515679:(287.80722,43.188782),7879404:(287.12534,43.601151)}
    for k,(ra,de) in stars.items():
        jobs[f'gaia{k}.csv']=gaia+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f"SELECT s.source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,parallax,ruwe,phot_variable_flag,teff_gspphot,logg_gspphot,distance_gspphot FROM gaiadr3.gaia_source s WHERE 1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',{ra},{de},0.006))"))
    manifest=root.parent/'catalog'/'manifest.gz'
    if not manifest.exists():
        manifest=root/'manifest.gz'
        fetch(('manifest.gz',base+'manifest.txt.gz'))
    with gzip.open(manifest,'rt') as f:
        for l in f:
            if not l.endswith(('_llc.fits\n','_lpd-targ.fits.gz\n')):continue
            path=l.strip()[2:]
            if '/007515679/' in l or ('_lpd-' in l and any(f'/{k:09}/' in l for k in (7879404,7432476,8906045,8916492)) and any(s in l for s in ('2009259160929','2012004120508'))):
                jobs[Path(path).name]=base+path
    pool(jobs,'sources.csv')
