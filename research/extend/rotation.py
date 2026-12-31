"""Refit OGLE and older archival fluxes with a common evolving orbital geometry."""
import sys
sys.path.insert(0,'../history')
from backtest import data,cat,clean,zval
from disks import visible,get,gap
from external import baseline
import numpy as np,pandas as pd
from scipy.optimize import least_squares
def study(n,omit=None):
    r=pd.read_csv('../next/disks.csv')
    r=r[(r.name==n)&(r.stage=='all')&(r.variant=='default')&(r.fixed==0)].iloc[0]
    seed=zval(r)
    c=cat(n)
    old=[]
    for band,t,y,e in data(n):
        t,y,w=clean(t,y,e)
        if n=='S02454' and band!='OGLE2_Idia':continue
        if len(t)<50:continue
        if omit is not None:
            j=np.floor(t/500)!=omit
            t,y,w=t[j],y[j],w[j]
        old.append((band,t,y,np.sqrt(w)))
    t,p,y,s,a=get(n)
    j=(a!=2)&((np.floor(t/500)!=omit) if omit is not None else True);t,p,y,s,a=t[j],p[j],y[j],s[j],a[j]
    X=np.column_stack([a==0,a==1,baseline(p)])
    W=1/np.hypot(.01,np.maximum(.004,s))
    D=np.linalg.pinv(W[:,None]*X)*W
    for mode in ['joint','halfweight','phase','quadratic','uniform','red_only','blue_only']:
        if omit is not None and mode!='joint':continue
        if n=='S02454'and mode.endswith('only'):continue
        groups=[b for b in old if not(mode=='red_only'and b[0]=='MACHO_B' or mode=='blue_only'and b[0]=='MACHO_R')]
        z0=np.r_[seed,0.]
        lim=.35 if mode!='uniform' else 0.
        ix=list(range(9))+([9]if mode=='quadratic'else [10]if mode=='phase'else [])
        lo=np.array([-.15,-.028,.008,seed[3]-.8,seed[4]*.65,65,.15,.02,.02,-.0003,-.12])
        hi=np.array([.15,.028,.55,seed[3]+.8,seed[4]*1.45,89.9,.65,1.3,1.3,.0003,.12])
        def residual(x,show=False):
            z=z0.copy();z[ix]=x
            f=y-visible(t,p,z[:10],r.ratio,lim)
            values=[W*(f-X@(D@f))]
            rms=[np.std(values[0]/W)]
            for band,u,v,w in groups:
                h=visible(u,((u-c.E)/c.P+z[10])%1,z[:10],r.ratio,lim)
                avg=lambda v:np.average(v,weights=w*w)
                h-=avg(h);v=v-avg(v)
                k=np.clip(avg(v*h)/max(avg(h*h),1e-9),.1,3.)
                rms.append(np.std(v-k*h))
                values.append(w*(v-k*h)*(.5 if mode=='halfweight' else 1.))
            return (z,rms) if show else np.concatenate(values)
        q=least_squares(residual,z0[ix],bounds=(lo[ix],hi[ix]),x_scale='jac',loss='soft_l1',f_scale=2.,ftol=2e-7,max_nfev=80)
        z,rms=residual(q.x,True)
        clock=gap(np.array([8971.,10076.,10849.,11700.,12400.]),6000,z[2],np.degrees(z[3]),z[4],z[5])
        yield [n,mode,'+'.join(u[0] for u in groups),len(t),sum(len(u[1])for u in groups),q.success,sum(abs(q.active_mask)),q.cost,*z,*rms,*([np.nan]*(3-len(rms))),*clock]
if __name__=='__main__':
    rows=[]
    for n in ['L07352','L14013','S02454']:
        for row in study(n):
            rows.append(row)
            q=pd.DataFrame(rows,columns='name mode archives n_ogle n_old success bounds cost b a e w U i R A B quad shift rms_ogle rms_old1 rms_old2 gap8971 gap10076 gap10849 gap11700 gap12400'.split())
            q.to_csv('combined.csv',index=False,float_format='%.10g')
            print(n,row[1],row[5],row[6],np.round([row[12],row[18],*row[19:22],row[-2]],6),flush=True)
