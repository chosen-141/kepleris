"""Does the OGLE-only phase of the weaker subharmonic repeat in TESS?"""
from clocks import components,harmonics
import pandas as pd
import numpy as np
from scipy.optimize import minimize_scalar

def design(t,f,g):
    t=t-8000.
    return np.column_stack([np.ones(len(t)),harmonics(t,f,10),harmonics(t,g,4),harmonics(t,g/2,1)])

def measure(r):
    a=list(components(r.name)); f=r.f
    # Locate the local OGLE peak before estimating the two phase vectors.
    t,y,w=map(np.concatenate,zip(*[x[1:] for x in a if x[0][0]=='I']))
    def loss(g):
        X=design(t,f,g)
        X=np.column_stack([X,np.arange(len(t))<len(a[0][1])])
        beta=np.linalg.lstsq(X*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0]
        return np.sum((y-X@beta)**2*w)
    g=minimize_scalar(loss,method='bounded',bounds=(r.g4-.00006,r.g4+.00006),options={'xatol':1e-10}).x
    for label,t,y,w in [('OGLE',t,y,w)]+a:
        X=design(t,f,g)
        if label=='OGLE':X=np.column_stack([X,np.arange(len(t))<len(a[0][1])])
        w0=w.copy()
        for k in range(3):
            B=np.linalg.pinv((X.T*w)@X)@(X.T*w)
            beta=B@y
            res=y-X@beta
            w=w0*np.minimum(1.,5*np.median(abs(res))/np.maximum(abs(res),1e-9))
        inds=[29,30]
        vec=beta[inds];amp=np.linalg.norm(beta[[21,25]])
        if label=='OGLE':unit=vec/np.linalg.norm(vec)
        signed=unit@vec
        phase=np.angle((vec[0]+1j*vec[1])/(unit[0]+1j*unit[1]))/(2*np.pi)
        for size in [2,5]:
            group=np.unique(np.floor(t/size),return_inverse=True)[1]
            influence=np.bincount(group,(unit@B[inds])*res)
            se=np.linalg.norm(influence)
            yield [r.name,label,len(t),size,g,2/g,amp,signed,se,signed/amp,signed/se,phase,len(influence),*unit]
if __name__=='__main__':
    c=pd.read_csv('second.csv')
    c=c[c.name.str.endswith(('001749','000259'))]
    assert set(c.name.str[-6:])=={'001749','000259'}
    rows=[v for r in c.itertuples()for v in measure(r)]
    df=pd.DataFrame(rows,columns='name obs n block freq double_period amplitude projected err ratio score phase_offset groups unit_cos unit_sin'.split())
    df.to_csv('octave.csv',index=False,float_format='%.10g')
    print(df[df.block==2][['name','obs','double_period','ratio','score','phase_offset']].round(6).to_string(index=False))
