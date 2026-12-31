"""Collect newer bulge seasons and a separate passband for out-of-sample comparisons."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os,numpy as np,requests,hashlib,pandas as pd,sys
W=Path(os.environ['W']);V=Path(os.environ['V'])
root='https://www.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/phot_ogle4/'
def get(job):
    name,band=job
    p=W/(name+'-'+band+'.dat');url=root+band+'/'+name+'.dat'
    if band=='I' and (V/(name+'.dat')).exists():p=V/(name+'.dat')
    try:
        if p.exists():b=p.read_bytes()
        else:
            r=requests.get(url,timeout=45)
            if r.status_code!=200:return name,band,url,r.status_code,0,0,''
            b=r.content
        from io import BytesIO
        d=np.loadtxt(BytesIO(b),ndmin=2)
        if d.shape[1]!=3 or np.min(d[:,0])<2450000:raise ValueError
        if not p.exists():p.write_bytes(b)
        return name,band,url,200,len(b),len(d),hashlib.sha256(b).hexdigest()
    except Exception as e:return name,band,url,type(e).__name__,0,0,''
def data(name,band='I'):
    p=W/(name+'-'+band+'.dat')
    if band=='I' and (V/(name+'.dat')).exists():p=V/(name+'.dat')
    if not p.exists():return [np.array([])]*3
    t,y,e=np.loadtxt(p,ndmin=2).T
    j=(y>9)&(y<25)&(e>0)&(e<=.3)
    return t[j]-2450000,y[j],e[j]
if __name__=='__main__':
    a=pd.read_csv('blg3_top.csv').head(75)
    with ThreadPoolExecutor(3) as pool:
        rows=list(pool.map(get,[(n,b)for n in a.name for b in ['I','V']]))
    q=pd.DataFrame(rows,columns='name band url status bytes points sha256'.split())
    q.to_csv('follow.csv',index=False)
    print(q.groupby('band')[['points','bytes']].sum(),q.status.value_counts())
