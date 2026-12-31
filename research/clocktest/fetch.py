"""Fetch OGLE light curves by published ID. Rate limited, persistent, independent of outcome."""
import os,time,sys,hashlib,requests,gzip,io,csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd,numpy as np
X=Path(os.environ['X']);W=Path(os.environ['W']);V=Path(os.environ['V'])
def get(job):
    n,b=job
    src='https://www.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/phot_ogle4/'+b+'/'+n+'.dat'
    p=X/(n+'-'+b+'.gz')
    try:
        if p.is_file():body=gzip.decompress(p.read_bytes())
        elif (q:=W/(n+'-'+b+'.dat')).exists():body=q.read_bytes()
        elif b=='I' and (q:=V/(n+'.dat')).exists():body=q.read_bytes()
        else:
            time.sleep(.25)
            r=requests.get(src,timeout=50)
            if r.status_code!=200:return [n,b,src,r.status_code,0,0,'']
            body=r.content
        a=np.loadtxt(io.BytesIO(body),ndmin=2)
        if a.shape[1]!=3 or a[:,0].min()<2450000:raise ValueError
        if not p.is_file():p.write_bytes(gzip.compress(body))
        return [n,b,src,200,len(body),len(a),hashlib.sha256(body).hexdigest()]
    except Exception as ex:return [n,b,src,type(ex).__name__,0,0,'']
def download(names,tag,b='I'):
    rows=[];p=(X if tag=='inputs' else Path('.'))/(tag+'.csv')
    with ThreadPoolExecutor(3)as pool:
        for k in range(0,len(names),12):
            rows+=list(pool.map(get,[(n,b)for n in names[k:k+12]]))
            d=pd.DataFrame(rows,columns='name band url status size count hash'.split())
            d.to_csv(p,index=False)
            if k%60==0:print(tag,len(rows),sum(d['count']>0),d['count'].sum(),flush=True)
            if len(rows)>=24 and all(r[3] in (429,503) for r in rows[-24:]):break
    print(d.status.value_counts(),flush=True)
def read(n,b='I'):
    p=X/(n+'-'+b+'.gz')
    t,m,s=np.loadtxt(p).T
    j=(s>0)&(s<=.3)&(m>9)&(m<25)
    return t[j]-2450000,m[j],s[j]
if __name__=='__main__':
    d=pd.read_csv(X/'solutions.csv')
    names=d[d.delta<.0002].sort_values(['list','sP2']).name.tolist()
    download(names,'inputs')
