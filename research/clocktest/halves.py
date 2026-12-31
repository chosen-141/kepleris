"""Learn a frequency on one eclipse and compare same and reversed delays on the other."""
from robustness import scan
import pandas as pd
import numpy as np

def solve(d,P):
    t,y,s=[d[k].values for k in ['day','phase','err']]
    y=y*P*86400
    s=s*P*86400
    _,fit,_=scan(t,y,s,1,False)
    f,c=fit(y[:,None])
    return f[0],c[0,2:]

def compare(d,P,f,c):
    t,y,s=[d[k].values for k in ['day','phase','err']]
    y=y*P*86400
    s=s*P*86400
    phi=2*np.pi*(t-6500)*f
    predicted=np.column_stack([np.cos(phi),np.sin(phi)])@c
    Z=np.column_stack([t*0+1,(t-6500)/3652.5])
    w=1/np.hypot(s,np.median(s))
    block=np.floor((t-100)/365.25)
    residuals=[]
    for sign in (0,1,-1):
        dy=y-sign*predicted
        errors=np.empty(len(t))
        for k in np.unique(block):
            train=block!=k
            beta=np.linalg.lstsq(Z[train]*w[train,None],dy[train]*w[train],rcond=None)[0]
            errors[~train]=dy[~train]-Z[~train]@beta
        residuals.append(np.median(abs(errors)))
    coef=np.linalg.lstsq(np.column_stack([Z,predicted])*w[:,None],y*w,rcond=None)[0]
    return [len(d),len(np.unique(block)),*residuals,coef[-1]]

def run():
    d=pd.read_csv('cloud_shifts.csv')
    out=[]
    for m in pd.read_csv('cloud_models.csv').query("model=='cycle'").itertuples():
        a=d[d.name==m.name]
        for j in [0,1]:
            train=a[a.half==j]
            test=a[a.half==1-j]
            if min(len(train),len(test))<8:continue
            f,c=solve(train,m.P)
            out.append([m.name,j,len(train),1/f,np.linalg.norm(c),*compare(test,m.P,f,c)])
    q=pd.DataFrame(out,columns='name train_half n_train period amp n_test years steady common opposite slope'.split())
    q.to_csv('halves.csv',float_format='%.9g',index=False)
    print(q.round(3).to_string(index=False))
if __name__=='__main__':run()
