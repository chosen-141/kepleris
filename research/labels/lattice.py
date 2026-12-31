"""Test simultaneous consistency with the printed decimal precision, in seconds."""
from audit import data
import numpy as np
from scipy.optimize import linprog
import csv

def limit(x,y,k):
    X=np.vander((x-x.mean())/np.ptp(x),k+1)
    baseline=np.linalg.lstsq(X,y,rcond=None)[0]
    d=(y-X@baseline)*86400
    A=np.column_stack([np.vstack([X,-X]),-np.ones(2*len(x))])
    fit=linprog(np.r_[np.zeros(X.shape[1]),1],A_ub=A,b_ub=np.r_[d,-d],bounds=(None,None))
    if not fit.success:raise ValueError(fit.message)
    return fit.fun

def joint(x,t,a,b,table):
    # Three intervals for the same unrounded timestamp must intersect.
    u=(x-x.mean())/np.ptp(x)
    X=np.vander(u,2);Z=np.vander(u,3)
    A=np.column_stack([X,np.zeros_like(Z)])
    B=np.column_stack([np.zeros_like(X),Z])
    h=4.32;v=.432 if table==4 else 4.32;w=.432
    M=np.vstack([A/(h+v),B/(h+w),(A-B)/(v+w)])
    y=np.r_[(t-a)/(h+v),(t-b)/(h+w),(b-a)/(v+w)]
    r=86400*(y-M@np.linalg.lstsq(M,y,rcond=None)[0])
    C=np.column_stack([np.vstack([M,-M]),-np.ones(2*len(y))])
    opt=linprog(np.r_[np.zeros(M.shape[1]),1],A_ub=C,b_ub=np.r_[r,-r],bounds=(None,None))
    if not opt.success:raise ValueError(opt.message)
    return opt.fun

def run():
    raw=[]
    with open('flags.csv') as f:
        changes={(int(u['table']),int(u['line'])):float(u['shift1'])for u in csv.DictReader(f)}
    for table in (4,5):
        for n,rows in data(table).items():
            r,t,x,a,b=np.array(rows).T
            z=x+np.array([changes.get((table,int(i)),0)for i in r])
            e=[limit(q,t-y,d)for q in [x,z]for d,y in [(1,a),(2,b)]]
            e.extend([joint(q,t,a,b,table) for q in [x,z]])
            raw.append([table,n,len(x),*[round(u,7)for u in e]])
    with open('precision.csv','w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow('table id n before1_s before2_s after1_s after2_s bound_factor_before bound_factor_after'.split());w.writerows(raw)
if __name__=='__main__':run()
