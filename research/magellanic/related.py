"""Fetch relevant comparison tables from CDS VizieR."""
from common import *
import requests,time,hashlib
from concurrent.futures import ThreadPoolExecutor
def fetch(tab):
    key=tab.replace('/','_')
    url='https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source='+tab+'&-out.all&-out.max=500000'
    path=C/key
    if path.exists():return
    try:
        r=requests.get(url,timeout=65)
        print(key,r.status_code,len(r.content),r.content[:50],flush=True)
        if r.ok and b'#RESOURCE' in r.content:path.write_bytes(r.content)
    except Exception as e:print(key,str(e)[:70])
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:list(pool.map(fetch,sys.argv[1:] or ['J/A+A/630/A128','J/A+A/640/A33','J/MNRAS/472/2241']))
