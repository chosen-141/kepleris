import hashlib,os,requests,subprocess,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
cache=Path(os.environ['V'])
base='https://www.astrouw.edu.pl/ogle/ogle4/OCVS/'
def get(key):
    cloud,f=key.split('_',1)
    url=base+cloud+'/ecl/'+f
    path=cache/key
    tar=f.endswith('.gz')
    if Path(str(path)+'.done').exists():return
    try:
        with requests.get(url,timeout=160,stream=True) as req:
            print(key,req.status_code,req.headers.get('Content-Length'),flush=True)
            req.raise_for_status()
            h=hashlib.sha256();n=0
            if tar:
                pr=subprocess.Popen([cache/'unpack','/dev/stdin',path],stdin=subprocess.PIPE)
                out=pr.stdin
            else:out=path.open('wb')
            with out:
                for data in req.iter_content(262144):
                    h.update(data);n+=len(data);out.write(data)
            if tar and pr.wait()!=0:raise ValueError('bad archive')
            with open(cache/'input.tsv','a')as g:print(key,url,n,h.hexdigest(),file=g,sep='\t')
            Path(str(path)+'.done').touch()
            print(key,'complete',n,flush=True)
    except Exception as e:print(key,str(e),flush=True)
if __name__=='__main__':
    subprocess.run(['g++','-std=c++17','-O3','../magellanic/unpack.cpp','-lz','-o',cache/'unpack'],check=True)
    with ThreadPoolExecutor(3)as p:list(p.map(get,sys.argv[1:]or[c+'_'+f for c in ['gd','blg'] for f in ['README','ecl.dat','ell.dat','ident.dat','remarks.txt','phot_ogle2.tar.gz']]+['gd_phot_ogle3.tar.gz','gd_phot_ogle4.tar.gz']))
