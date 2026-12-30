"""OGLE-IV/III identifiers, compact 0.864-second time ticks and independent series."""
import os, numpy as np,pandas as pd,sys,json
from pathlib import Path
from functools import lru_cache
C=Path(os.environ.get('OG','cache'))
C.mkdir(exist_ok=True,parents=True)
def coord(t):
    h,m,s=map(float,t.split(':'));return (-1 if '-' in t else 1)*(abs(h)+m/60+s/3600)
def prep():
    for cloud in ('lmc','smc'):
        pre=cloud+'_4_'
        old=cloud+'_3_'
        m={}
        for s in (C/(old+'ident.dat')).read_text().splitlines():
            p=s.split()
            if len(p)>=3:m[p[1]+'.'+p[2]]=p[0]
        ref={}
        for s in (C/(pre+'ident.dat')).read_text().splitlines():
            name,b,ra,dec=s.split()[:4]
            ref[name]=[b,coord(ra)*15,coord(dec),s[49:65].strip(),m.get(s[66:81].strip(),'')]
        notes={}
        for s in (C/(pre+'remarks.txt')).read_text().splitlines():
            if s.startswith('OGLE'):notes[s.split()[0]]=s[19:].strip()
        r=[]
        for suffix in ['ecl.dat','ell.dat']:
            for s in (C/(pre+suffix)).read_text().splitlines():
                p=s.split();name=p[0]
                def fl(x):
                    try:return float(x)
                    except:return np.nan
                r.append([name,*ref[name],*map(fl,p[1:7]),notes.get(name,'')])
        a=pd.DataFrame(r,columns='name subtype ra dec field old I V P E D1 D2 note'.split())
        a['E']-=2450000
        a['old']=a.old.fillna('')
        a.to_csv(C/(cloud+'.csv'),index=False)
        print(cloud,len(a),a.P.isna().sum(),(a.old!='').sum())
@lru_cache(1)
def catalog():
    z=pd.concat([pd.read_csv(C/(k+'.csv')) for k in ['lmc','smc']])
    z.note=z.note.fillna('')
    return z.set_index('name')
@lru_cache(8)
def get(k):
    a=pd.read_csv(C/(k+'.csv'))
    assert not a.duplicated(['name','band']).any()
    f=np.memmap(C/(k+'.bin'),mode='r',dtype=[('t','<i4'),('m','<i2'),('s','<i2')])
    assert len(f)==a.n.sum()
    return {(r.name,r.band):(r.start,r.n) for r in a.itertuples()},f
def series(name,sample='4I'):
    v,b=sample
    if v=='3':name=catalog().loc[name].old
    if pd.isna(name) or not name:return [np.array([])]*3
    ix,f=get(name[5:8].lower()+'_'+v)
    i,n=ix.get((name,b),(0,0));d=f[i:i+n]
    t=d['t']*1e-5;y=d['m']*.001;s=d['s']*.001
    j=(s>0)&(s<=.3)&(y>9)&(y<25)
    if np.any(np.diff(t)<0):j=np.argsort(t)[j[np.argsort(t)]]
    return t[j],y[j],s[j]
if __name__=='__main__':prep()
def merged(suffix):
    return pd.concat([pd.read_csv(C/(k+'_'+suffix+'.csv')) for k in ['lmc','smc']]).set_index("name").join(catalog())
def extra():
    return pd.read_csv(C/'extra.csv').set_index('name').join(catalog())
