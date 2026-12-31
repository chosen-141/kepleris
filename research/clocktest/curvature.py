"""Contrasts that remove an arbitrary quadratic from measured BLG-200302 shifts."""
import numpy as np,pandas as pd
from substellar import chord
rng=np.random.default_rng(7843)
def contrast(t,y,m2):
    x=(t-7700)/2000
    D=np.array([np.ones_like(x),x,m2])
    w=np.stack([(-1)**i*np.linalg.det(np.delete(D,i,axis=1).transpose(2,0,1)) for i in range(4)])
    w/=np.abs(w).sum(0)
    assert np.max(abs((w[None]*D).sum(axis=1)))<1.e-8
    return np.sum(w*y,axis=0)
def calc(t,y,p):
    a=[np.where((t>=lo)&(t<hi))[0] for lo,hi in [(5300,6400),(8200,9000),(9700,10600)]]
    b=[np.where((t>=lo)&(t<hi))[0] for lo,hi in [(5300,6000),(6300,7400),(8100,9000),(9700,10600)]]
    if not all(len(i)>0 for i in a+b):return
    c=chord(*[np.array([z[i].mean() for i in a]) for z in [t,y]])
    ids=[np.column_stack([i,rng.choice(i,(len(i),4000))])for i in b]
    tv,yv,pv,m2=[[z[i].mean(0) for i in ids]for z in (t,y,p,((t-7700)/2000)**2)]
    x=contrast(np.array(tv),np.array(yv),m2)
    return [c,*(len(i)for i in b),x[0],*np.quantile(x[1:],[.025,.975]),contrast(np.array(tv),np.array(pv),m2)[0]]
rows=[]
d=pd.read_csv('delay.csv')
for (K,w,h),g in d[d.err<70].groupby(['K','width','half']):
    z=calc(g.day.values,g.delay.values,g.pred.values)
    if z:rows.append(['shape',K,w,h,*z])
a=pd.read_csv('harmonics.csv')
for h,g in a.groupby('h'):
    z=calc(g.day.values,g.observed.values,g.pred.values)
    if z:rows.append(['order',h,182.625,-1,*z])
g=pd.read_csv('paired.csv')
rows.append(['paired',12,182.625,-1,*calc(g.day.values,g.observed.values,g.model.values)])
q=pd.DataFrame(rows,columns='method K width half chord n1 n2 n3 n4 contrast lo hi pred'.split())
q.to_csv('contrast.csv',index=False,float_format='%.9g')
print(q.tail(6).round(2))
