"""Download and verify the survey archives, then index them with the C++ reader."""
from common import *
import requests, hashlib, subprocess, time
def path(k):
    d,g,f=k.split('_',2)
    return f"https://www.astrouw.edu.pl/ogle/{'ogle4/OCVS' if g=='4' else 'ogle3/OIII-CVS'}/{d}/ecl/"+f
def sha(f):
    with f.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def files():
    for d in ['smc','lmc']:
        for g in ['4','3']:
            for f in ['README','ident.dat','remarks.txt','ecl.dat','phot.tar.gz']+(['ell.dat'] if g=='4' else []):
                yield d+'_'+g+'_'+f
    yield 'lmc_4_paper.pdf'
def run():
    if '--manifest' in sys.argv:
        pd.DataFrame([(k,path(k),(C/k).stat().st_size,sha(C/k)) for k in files()],columns=['file','url','bytes','sha256']).to_csv('sources.csv',index=False)
        return
    for r in pd.read_csv('sources.csv').itertuples():
        p=C/r.file
        if not p.exists():
            tmp=C/(r.file+'.partial')
            with requests.get(r.url,stream=True,timeout=150) as u:
                u.raise_for_status()
                with tmp.open('wb') as o:
                    for b in u.iter_content(262144):o.write(b)
            if sha(tmp)!=r.sha256:raise ValueError('Archive changed. Check '+str(tmp))
            tmp.rename(p)
        if sha(p)!=r.sha256:raise ValueError('Checksum changed '+str(p))
        if r.file.endswith('tar.gz'):
            base=C/r.file.replace('_phot.tar.gz','')
            if not base.with_suffix('.bin').exists():
                subprocess.run([str((C/'unpack').resolve()),p,base],check=True)
    prep()
if __name__=='__main__':run()
