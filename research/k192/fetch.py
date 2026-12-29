"""Kepler-192 direct mission pixel files, contextual Gaia and literature search."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,requests,hashlib,time,json
from urllib.parse import urlencode
root=Path(os.environ.get('K192','cache'))
root.mkdir(parents=True,exist_ok=True)
S3="https://stpubdata.s3.amazonaws.com/kepler/public/"
files=[a.strip() for a in Path('pixels.txt').read_text().splitlines()]
Q="SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,parallax,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',287.91791,45.592869,0.025))"
urls={x.split('/')[-1]:S3+x for x in files}
urls['gaia']="https://gea.esac.esa.int/tap-server/tap/sync?"+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=Q))
for i,q in enumerate(['"Kepler-192" "37.78"','"Kepler-192 e"','"9146018" Kepler planets','"KOI-584" planet transit','"K00584" Kepler planet candidate','"Kepler-192" transit search','"Kepler-192" "37.77"','"Kepler-192" "37.8"','"Kepler-192" "33.34"','"Kepler-192" "33.339"','"KOI-584" "33.34"','"9146018" "33.34"','"Kepler-192" "transit timing"','"KOI 584" additional transits']):
    urls[f'lit{i}']='https://api.openalex.org/works?'+urlencode({'search':q,'per-page':30,'select':'doi,title,publication_year'})
urls['vsx']='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'B/vsx/vsx','-c':'287.91791 +45.592869','-c.rs':100,'-out.max':30})
urls['exofop']='https://exofop.ipac.caltech.edu/tess/target.php?id=158626833&json'
def get(item):
    name,url=item
    p=root/name
    if p.exists():return True
    try:
        r=requests.get(url,timeout=55)
        print(name,r.status_code,len(r.content),r.content[:60],flush=True)
        if r.ok and (not name.endswith('gz') or r.content[:2]==b'\x1f\x8b'):
            p.write_bytes(r.content);return True
    except Exception as e:print(name,str(e)[:70],flush=True)
    return False
if __name__=='__main__':
    for j in range(5):
        items=[x for x in urls.items() if not (root/x[0]).exists()]
        if not items:break
        if j>0:time.sleep([0,35,80,120,180][j])
        with ThreadPoolExecutor(3) as pool:
            if not any(pool.map(get,items[:3])): continue
            list(pool.map(get,items[3:]))
