from pathlib import Path
import os,numpy as np,pandas as pd,sys
from functools import lru_cache
from numba import njit
V=Path(os.environ['V'])
@lru_cache(None)
def cat(field):
    both=[]
    for kind in ['ecl','ell']:
        d=pd.read_csv(V/(field+'_'+kind+'.dat'),sep=r'\s+',names='name I V P E A B'.split(),na_values=['-'])
        d['E']-=2450000;both.append(d)
    a=pd.concat(both,ignore_index=True).set_index('name')
    return a
def extra(field,names):
    notes={s.split()[0]:s.split(None,1)[1].strip() for s in (V/(field+'_remarks.txt')).read_text(errors='replace').splitlines() if s.startswith('OGLE') and len(s.split())>1}
    def coord(z):
        h,m,s=map(float,z.split(':'));return (-1 if z.startswith('-') else 1)*(abs(h)+m/60+s/3600)
    r=[]
    with open(V/(field+'_ident.dat'))as f:
        for l in f:
            if l[:len(field)+16].strip() not in names:continue
            n,k,ra,dec=l.split()[:4]
            r.append([n,k,15*coord(ra),coord(dec),notes.get(n,''),l[98+len(field)-2:].strip()])
    return pd.DataFrame(r,columns='name type ra dec remark designation'.split()).set_index('name')
def path(field,v):return str(V/(field+f'_phot_ogle{v}.tar.gz'))
def raw(field,v):
    return np.memmap(path(field,v)+'.bin',mode='r',dtype=[('t','<i4'),('m','<i2'),('s','<i2')])
def load(field,v):
    return pd.read_csv(path(field,v)+'.csv')
@lru_cache(6)
def info(field,v):
    a=load(field,v)
    return a.set_index(['band','name']),raw(field,v)
def curve(n,v,band='I'):
    field=n.split('-')[1].lower()
    q,x=info(field,v)
    if (band,n)not in q.index:return (np.array([]),)*3
    a=q.loc[(band,n)];z=x[int(a.start):int(a.start+a.n)]
    y=z['m']*.001;s=z['s']*.001;t=z['t']*1.e-5
    j=(s>0)&(s<=.30)&(y>9)&(y<25)
    return t[j],y[j],s[j]
@njit(cache=True)
def scan(data,starts,count,period,epoch):
    out=np.zeros((len(count),20))
    for i in range(len(count)):
        P=period[i];E=epoch[i]
        if not np.isfinite(P+E) or P<=0:continue
        a=data[starts[i]:starts[i]+count[i]]
        for part in range(2):
            n=0;ys=np.empty(len(a));es=np.empty(len(a));ts=np.empty(len(a))
            for u in a:
                if u['s']<=0 or u['s']>300 or u['m']<=9000 or u['m']>=25000:continue
                if (u['t']<900000000)!=(part==0):continue
                ys[n]=u['m']*.001;ts[n]=u['t']*.00001;es[n]=u['s']*.001;n+=1
            j=part*10;out[i,j]=n
            if n<15:continue
            q=np.sort(ys[:n]);m=q[n//2];sig=np.median(es[:n])
            # Bound single outliers, centered around the observed distribution.
            clip=max(5*sig,1.6*(q[int(.95*n)]-q[int(.05*n)]))
            z=cc=ss=cs=c=s=y=yc=ysn=yy=tt=0.
            for k in range(n):
                a1=(ts[k]-E)*(4*np.pi/P);u=np.cos(a1);v=np.sin(a1)
                w=1/(1+(es[k]/sig)**2);l=max(-clip,min(clip,ys[k]-m))
                z+=w;c+=w*u;s+=w*v;cc+=w*u*u;ss+=w*v*v;cs+=w*u*v
                y+=w*l;yc+=w*l*u;ysn+=w*l*v;yy+=w*l*l;tt+=ts[k]
            cc-=c*c/z;ss-=s*s/z;cs-=c*s/z;yc-=y*c/z;ysn-=y*s/z
            det=cc*ss-cs*cs
            if det<.03*z*z:continue
            b=(yc*ss-ysn*cs)/det;d=(ysn*cc-yc*cs)/det
            var=(yy-y*y/z)/z;res=max(1.e-6,var-(yc*b+ysn*d)/z)
            out[i,j+1]=tt/n;out[i,j+2]=m;out[i,j+3]=sig
            out[i,j+4]=np.sqrt(max(0.,var));out[i,j+5]=q[int(.95*n)]-q[int(.05*n)]
            out[i,j+6]=np.hypot(b,d);out[i,j+7]=np.arctan2(d,b)/(4*np.pi)
            out[i,j+8]=np.sqrt(2*res/n);out[i,j+9]=np.sqrt(res)
    return out
def run(field,v):
    a=load(field,v);b=cat(field).reindex(a.name)
    assert b.index.is_unique or not a.duplicated(['band','name']).any()
    data=raw(field,v)
    print(field,v,len(a),a.n.sum(),len(data),b.P.isna().sum(),flush=True)
    assert len(data)==a.n.sum()
    x=scan(data,a.start.values,a.n.values,b.P.values,b.E.values)
    np.save(str(V/f'{field}{v}'),x)
    print('accepted',int(x[:,0].sum()+x[:,10].sum()),'rows',sum((x[:,0]+x[:,10])>=2),'halves',sum(x[:,6]>0),sum(x[:,16]>0),flush=True)
def diag(field,v):
    a=load(field,v)
    b=pd.DataFrame(np.load(V/f'{field}{v}.npy'),columns=[k+u for u in ['0','1']for k in 'n t m err rms range amp ph se resid'.split()])
    return pd.concat([a[['name','band']],b],axis=1)
if __name__=='__main__':
    import time
    for label in sys.argv[1:]:
        f,v=label[:-1],int(label[-1])
        while not Path(path(f,v)+'.done').exists():time.sleep(4)
        run(f,v)
