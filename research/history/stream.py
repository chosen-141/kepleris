"""Fetch original MACHO field dumps and stream the exact MACHO tile rows."""
from concurrent.futures import ThreadPoolExecutor
import requests,os,gzip,pathlib,sys,hashlib
H=pathlib.Path(os.environ['H'])
H.mkdir(exist_ok=True,parents=True)
base='https://macho.nci.org.au/'
warsaw='https://www.astrouw.edu.pl/ogle/ogle2/var_stars/smc/ecl/'
def cut(code):
    f,t,s=code.split('.')
    url=f'{base}macho_photometry/F_{f}/F_{f}.{t}.gz'
    p=H/(code+'.txt')
    if not p.exists():
        start=b';'+code.replace('.',';').encode()+b';'
        with requests.get(url,stream=True,timeout=90) as r:
            r.raise_for_status()
            with gzip.GzipFile(fileobj=r.raw) as stream:
                raw=b''.join(line for line in stream if line.startswith(start))
        assert raw
        p.write_bytes(raw)
    print(p,len(p.read_bytes().splitlines()),flush=True)
    return p,url
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(cut,sys.argv[1:]))
